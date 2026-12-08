import multiprocessing as mp
import os
import shutil
import time
import warnings

import numpy as np
from astropy.table import Table, vstack
from scipy.special import logsumexp

import lephare as lp

__all__ = [
    "object_types",
    "process",
    "chunk_processing",
    "all_chi_models",
    "table_to_data",
    "calculate_offsets_from_input",
    "load_sed_list",
]

object_types = ["STAR", "GAL", "QSO"]


def process(
    config,
    input_table,
    col_names=None,
    standard_names=False,
    filename=None,
    write_outputs=False,
    mw_ebv=None,
):
    """Run all required steps to produce photometric redshift estimates

    Parameters
    ==========
    config : dict of lephare.keyword
        The configuration for the run
    input_table : astropy.table.Table
        The input table which must satisfy column name requirements depending
        on other optional inputs.
    col_names : list
        Input catalogue column names. We will use ordering to determine meaning
    standard_names : bool
        If true we assume standard names.
    filename : str
        Output file name for the output catalogue.
    write_outputs : bool
        Whether to write the output spectra, PDF, and ascii file if specified
        in the config. By default these are not written to save space.
    mw_ebv: np.array or None
        Array of Milky Way E(B-V) values for each object in the input catalogue. This
        will be override by the global MW EBV value if set in the config.

    Returns
    =======
    output : astropy.table.Table
        The output table.
    photozlist : list of lephare.onesource
        List of lephare onesource objects.
    """
    # ensure that all values in the keymap are keyword objects
    config = lp.all_types_to_keymap(config)

    # Extract the standard information from astropy table
    id, flux, flux_err, context, zspec, string_data = table_to_data(
        config, input_table, col_names=col_names, standard_names=standard_names
    )
    ng = len(id)
    n_filters = len(config["FILTER_LIST"].value.split(","))
    print(f"Processing {ng} objects with {n_filters} bands")

    # Check that the number of MW EBV given in argument match the number of sources in the table
    mw_ebv_arg = mw_ebv is not None
    if mw_ebv_arg:
        warnings.warn("Milky Way E(B-V) values provided to process. Do not consider the MW external file.")
        if len(mw_ebv) != ng:
            raise ValueError(
                f"Length of mw_ebv {len(mw_ebv)} provide to process does not match number of objects {ng}."
            )

    # initialize the photoz run
    photz = lp.PhotoZ(config)

    # Function to initialise one source
    def create_and_prep_source(i):
        obj = lp.onesource(i, photz.gridz)
        obj.readsource(str(id[i]), flux[i], flux_err[i], context[i], zspec[i], str(string_data[i]))
        if mw_ebv_arg:
            obj.mw_ebv = mw_ebv[i]
        photz.prep_data(obj)
        return obj

    # Define the list of sources to run the photoz and adaptation
    photozlist = []
    adaptlist = []
    for i in range(ng):
        one_obj = create_and_prep_source(i)
        photozlist.append(one_obj)
        # Add the source in the list only if it satisfies the autoadapt selection criteria
        if (
            photz.belong_autoadapt(one_obj)
            and ("AUTO_ADAPT" in config)
            and config["AUTO_ADAPT"].split_bool("NO", 1)[0]
        ):
            # Need to recreate the source to have independant objects
            adaptlist.append(create_and_prep_source(i))

    if not mw_ebv_arg:
        # Read the EBV from an external file, if not given in argument
        photz.read_mw_ebv(photozlist)
        photz.read_mw_ebv(adaptlist)

    # compute the offset, depending on the option in the code (AUTO_ADAPT, or APPLY_SYSSHIFT)
    a0 = photz.compute_offsets(adaptlist)
    offsets = ",".join(np.array(a0).astype(str))
    offsets = "# Offsets added to the modeled magnitudes (or substracted to the observed): " + offsets + "\n"
    print(offsets)

    # Perform the main run
    photz.run_photoz(photozlist, a0)
    # Write outputs if requested
    if write_outputs:
        photz.write_outputs(photozlist)
    output = photz.build_output_tables(photozlist, para_out=None, filename=filename)
    # Return the table and all the onesource objects
    return output, photozlist


def calculate_offsets_from_input(
    config,
    input_table,
    col_names=None,
    standard_names=False,
    mw_ebv=None,
):
    """Calculate the zero point offsets for objects with spectroscopic redshifts

    We want to have this available as an independent method so that it can be
    called as a training stage prior to running at scale.

    Parameters
    ==========
    config : dict of lephare.keyword
        The configuration for the run
    input_table : astropy.table.Table
        The input table which must satisfy column name requirements depending
        on other optional inputs.
    col_names : list
        Input catalogue column names. We will use ordering to determine meaning
    standard_names : bool
        If true we assume standard names.
    mw_ebv: np.array or None
        Array of Milky Way E(B-V) values for each object in the input catalogue. This
        will be override by the global MW EBV value if set in the config.

    Returns
    =======
    a0 : np.array
        Offsets a0
    """
    config = lp.all_types_to_keymap(config)
    id, flux, flux_err, context, zspec, string_data = table_to_data(
        config, input_table, col_names=col_names, standard_names=standard_names
    )
    ng = len(id)
    n_filters = len(config["FILTER_LIST"].value.split(","))
    print(f"Processing {ng} objects with {n_filters} bands")

    # Check that the number of MW EBV given in argument match the number of sources in the table
    mw_ebv_arg = mw_ebv is not None
    if mw_ebv_arg:
        warnings.warn("Milky Way E(B-V) values provided to process. Do not consider the MW external file.")
        if len(mw_ebv) != ng:
            raise ValueError(
                f"Length of mw_ebv {len(mw_ebv)} provide to process does not match number of objects {ng}."
            )

    photz = lp.PhotoZ(config)

    # Loop over all ng galaxies!
    adaptlist = []
    for i in range(ng):
        one_obj = lp.onesource(i, photz.gridz)
        one_obj.readsource(str(id[i]), flux[i], flux_err[i], context[i], zspec[i], str(string_data[i]))
        if mw_ebv_arg:
            one_obj.mw_ebv = mw_ebv[i]
        photz.prep_data(one_obj)
        if photz.belong_autoadapt(one_obj):
            adaptlist.append(one_obj)

    if not mw_ebv_arg:
        # Read the EBV from an external file, if not given in argument
        photz.read_mw_ebv(adaptlist)

    a0 = photz.compute_offsets(adaptlist)
    offsets = ",".join(np.array(a0).astype(str))
    offsets = "Offsets from auto-adapt: " + offsets + "\n"
    print(offsets)
    return a0


def table_to_data(config, input_table, col_names=None, standard_names=False):
    """Take an astropy table and return the arrays required for a run.

    We assume that either the columns are in the standard LePHARE order or
    that the user provides the colnames in the standard order or they
    use a standard naming convention and set the standard_names=True

    The column names are id, f_filtername, ferr_filtername (for all filters)
    and context, zspec, string_input.

    Parameters
    ==========
    config : dict of lephare.keyword
        The config keymap. We need this to know if we have magnitudes or
        fluxes and to get the filter names.
    input_table : astropy.table.Table
        The input catalogue.
    col_names : list of str
        The column names in the default order.
    standard_names : bool
        If this is set we assume a standard column naming convention.

    Returns
    =======
    id : np.array
        The object ids
    flux : np.array
        The object fluxes or magnitudes
    flux_err : np.array
        The flux or magnitude errors
    context : np.array
        The context determining flux usage
    zspec : np.array
        The spectroscopic redshifts.
    string_input : np.array
        Additional notes as a string.
    """
    config = lp.all_types_to_keymap(config)
    n_filters = len(config["FILTER_LIST"].value.split(","))
    if col_names is not None:
        print("Using user defined column names based on ordering.")
        assert len(input_table.colnames) == 2 * n_filters + 4

    elif standard_names:
        print(
            "Using standard column names id, f_filtername,ferr_filtername,... context, zspec, string_input."
        )
        col_names = ["id"]
        for f in config["FILTER_LIST"].value.split(","):
            col_names += [f"f_{f}"]
            col_names += [f"ferr_{f}"]
        col_names += ["context"]
        col_names += ["zspec"]
        col_names += ["string_input"]
    else:
        cat_fmt = config.get("CAT_FMT", lp.keyword("CAT_FMT", "MEME"))
        print(f"Using user columns from input table assuming they are in the standard {cat_fmt.value} order.")
        assert len(input_table.colnames) == 2 * n_filters + 4
        col_names = list(np.full(2 * n_filters + 4, ""))
        col_names[0] = input_table.colnames[0]
        if cat_fmt.value == "MEME":
            col_names[1 : 2 * n_filters : 2] = input_table.colnames[1 : 2 * n_filters : 2]
            col_names[2 : 2 * n_filters + 1 : 2] = input_table.colnames[2 : 2 * n_filters + 1 : 2]
        elif cat_fmt.value == "MMEE":
            col_names[1 : 2 * n_filters : 2] = input_table.colnames[1 : n_filters + 1]
            col_names[2 : 2 * n_filters + 1 : 2] = input_table.colnames[n_filters + 1 : 2 * n_filters + 1]
        col_names[-3] = input_table.colnames[-3]
        col_names[-2] = input_table.colnames[-2]
        col_names[-1] = input_table.colnames[-1]
        # print(col_names)

    assert len(col_names) == 2 * n_filters + 4
    id = [str(i) for i in input_table[col_names[0]]]
    flux = input_table[col_names[1 : 2 * n_filters : 2]]
    flux = np.array([np.array(flux[c]) for c in flux.colnames])
    flux = flux.T
    flux_err = input_table[col_names[2 : 2 * n_filters + 1 : 2]]
    flux_err = np.array([np.array(flux_err[c]) for c in flux_err.colnames])
    flux_err = flux_err.T
    context = input_table[col_names[-3]]
    zspec = input_table[col_names[-2]]
    string_data = input_table[col_names[-1]]

    # Perform basic checks on table
    # Replace nans with -99

    mask = np.isnan(flux)
    mask |= np.isnan(flux_err)
    flux[mask] = -99.0
    flux_err[mask] = -99.0
    return id, flux, flux_err, context, zspec, string_data


def load_sed_list(path_to_list, object_type, absolute_paths=False):
    """Take a sed list and move it with the sed files to the work directory.

    We want to be able to load SED lists from other sources. These may use
    absolute paths or relative to the list file. They must adopt the lepahre
    standard which is relative to the sed/$TYPE/ directory

    Parameters
    ==========
    path_to_list : str
        The path to the SED list file. This can be absolute or relative.
    object_type : {'STAR', 'GAL', 'QSO'}
        The type of object. Must be one of "STAR", "GAL", or "QSO".
    absolute_paths : bool
        Set to True if list of absolute paths and not relative to list file

    Returns
    =======
        new_config_val : str
            The location of the new list file with respect to current
            LEPHAREWORK directory. This is the value to set in the config.
    """
    # The type must by one of the three lephare standards
    assert object_type in object_types
    # The original file must exist
    assert os.path.isfile(path_to_list)

    # Set folder and file names.
    name = path_to_list.split("/")[-1].split(".")[0]
    old_dir = os.path.dirname(path_to_list)
    new_dir = f"{lp.dm.lephare_dir}/sed/{object_type}/{name}"
    new_list_file = f"{new_dir}/{name}.list"
    # Create the config value that needs to be passed to lephare.
    new_config_val = f"sed/{object_type}/{name}"
    if os.path.exists(new_list_file):
        print(
            f"List file already exists at {new_list_file}\n"
            "The SEDs may already have been loaded to the work directory."
        )
        return new_config_val

    # Get the list of sed files.
    with open(path_to_list, "r") as f:
        lines = f.readlines()
    sed_files = []
    for line in lines:
        # Ignore commented files
        if line.strip()[0] != "#":
            sed_files.append(line.replace("\n", ""))

    # Make the folder to hold the seds.
    assert not os.path.isdir(new_dir)
    print(
        f"Creating new sed directory at {new_dir}.\n" "Attempting to copy sed files and list files in place."
    )
    os.makedirs(new_dir)

    # Make the new list of files with paths from the type folder
    new_list = ""
    for sed_file in sed_files:
        new_file = f"{sed_file.split('/')[-1]}"
        new_list += f"{name}/{new_file}\n"
        # Copy files
        if absolute_paths:
            shutil.copyfile(sed_file, f"{new_dir}/{new_file}")
        else:
            shutil.copyfile(f"{old_dir}/{sed_file.split('/')[-1]}", f"{new_dir}/{new_file}")

    # Open the list file for writing and add all the seds
    with open(new_list_file, "w") as file:
        # Define the data to be written
        file.write(new_list)
    return new_config_val


# Exit code used by a chunk_processing worker when it runs out of memory (MemoryError).
_OOM_EXIT_CODE = 3
# Allowed modes of the chunk_processing keywords all_chi_gal, all_chi_qso and all_chi_star
_ALL_CHI_MODES = {"GAL": ("all", "marginal"), "QSO": ("all", "marginal"), "STAR": ("all",)}


def _read_doc(path):
    """Keywords of a LePHARE library .doc file: {keyword: rest of the line}."""
    doc = {}
    with open(path) as f:
        for line in f:
            parts = line.split(None, 1)
            if parts:
                doc[parts[0]] = parts[1].strip() if len(parts) > 1 else ""
    return doc


def all_chi_models(config, object_type):
    """Parameters of the models of one class, in the order of the chi2 kept with
    ALL_CHI_<object_type> (onesource.all_chi_gal, all_chi_qso, all_chi_star).

    Parameters
    ==========
    config : dict
        The configuration of the run (its ZPHOTLIB libraries are read).
    object_type : {'GAL', 'QSO', 'STAR'}
        The class of the models.

    Returns
    =======
    models : astropy.table.Table
        One row per model: LIB_INDEX (index in PhotoZ.fullLib), LIB_NAME (library of
        ZPHOTLIB), NUMMOD (number of the SED in its list, counted over all the libraries
        of the class), SED (SED file), Z, EBV, EXTLAW_ID, EXTLAW (extinction law file)
        and AGE.
    """
    config = lp.all_types_to_keymap(config)
    photz = lp.PhotoZ(config)
    is_type = {"GAL": "is_gal", "QSO": "is_qso", "STAR": "is_star"}[object_type]
    lib = [(i, s) for i, s in enumerate(photz.fullLib) if getattr(s, is_type)()]
    models = Table()
    models["LIB_INDEX"] = [i for i, s in lib]
    models["NUMMOD"] = [s.nummod for i, s in lib]
    models["Z"] = [s.red for i, s in lib]
    models["EBV"] = [s.ebv for i, s in lib]
    models["EXTLAW_ID"] = [s.extlawId for i, s in lib]
    models["AGE"] = [s.age for i, s in lib]
    del photz, lib

    # SED files and extinction laws from the doc files of the libraries (lib_mag -> lib_bin).
    # The libraries are read in the reverse order of ZPHOTLIB, and NUMMOD continues from
    # one library of the class to the next.
    work = os.environ["LEPHAREWORK"]
    lib_name = np.full(len(models), "", dtype=object)
    sed = np.full(len(models), "", dtype=object)
    extlaw = np.full(len(models), "", dtype=object)
    offset = 0
    for name in reversed(config["ZPHOTLIB"].value.split(",")):
        doc = _read_doc(f"{work}/lib_mag/{name.strip()}.doc")
        if doc["LIB_TYPE"][0].upper() != object_type[0]:
            continue
        bin_doc = _read_doc(f"{work}/lib_bin/{doc['LIB_NAME']}.doc")
        files = {int(v.split()[0]): v.split()[-1] for k, v in bin_doc.items() if k.startswith("MOD_")}
        # No extinction is applied to the stars
        laws = doc.get("EXTINC_LAW", "NONE").split(",") if object_type != "STAR" else []
        for k, nummod in enumerate(models["NUMMOD"]):
            if nummod - offset in files:
                lib_name[k] = name.strip()
                sed[k] = files[nummod - offset]
                ext_id = models["EXTLAW_ID"][k]
                extlaw[k] = laws[ext_id] if 0 <= ext_id < len(laws) else "NONE"
        offset += max(files)
    models["LIB_NAME"] = lib_name.astype(str)
    models["SED"] = sed.astype(str)
    models["EXTLAW"] = extlaw.astype(str)
    return models


def _marginal_chi2(chi2, z, block_size=1000):
    """Effective chi2 per redshift: -2 ln mean_models exp(-chi2/2), over the models at each z.

    Returns the grid of redshifts and the (n_sources, n_z) float32 array."""
    z_grid, inverse = np.unique(z, return_inverse=True)
    order = np.argsort(inverse, kind="stable")
    bounds = np.searchsorted(inverse[order], np.arange(len(z_grid) + 1))
    out = np.empty((len(chi2), len(z_grid)), dtype=np.float32)
    for b in range(0, len(chi2), block_size):
        block = -0.5 * chi2[b : b + block_size, order].astype(np.float64)
        for j in range(len(z_grid)):
            part = block[:, bounds[j] : bounds[j + 1]]
            out[b : b + block_size, j] = -2 * (logsumexp(part, axis=1) - np.log(part.shape[1]))
    return z_grid, out


def _all_chi_dir(save_dir, object_type, mode):
    return f"{save_dir}/all_chi_{object_type.lower()}_{mode}"


def _write_all_chi_models(config, all_chi, save_dir, fmt):
    """Write the models of each requested class in <all_chi dir>/models.<fmt> (run in a subprocess)."""
    for object_type, mode in all_chi.items():
        folder = _all_chi_dir(save_dir, object_type, mode)
        models = all_chi_models(config, object_type)
        models.write(f"{folder}/models.{fmt}", overwrite=True, format=fmt)
        if mode == "marginal":
            z_grid, counts = np.unique(models["Z"], return_counts=True)
            Table({"Z": z_grid, "N_MODELS": counts}).write(
                f"{folder}/z_grid.{fmt}", overwrite=True, format=fmt
            )


def _run_chunk(config, sub_cat, col_names, path, fmt, write_outputs, max_memory_gb, all_chi, save_dir):
    """Run LePHARE on one chunk and write the results. Executed in a fresh subprocess,
    so that all the memory used by LePHARE is given back to the OS when it exits."""
    if max_memory_gb is not None:
        import resource

        limit = int(max_memory_gb * 1024**3)
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    try:
        result, srclist = process(config, sub_cat, col_names=col_names, write_outputs=write_outputs)
    except Exception as e:
        # LePHARE sometimes re-raises a MemoryError as another exception: walk the chain.
        err = e
        while err is not None:
            if isinstance(err, MemoryError):
                print(f"MemoryError in LePHARE subprocess ({type(e).__name__}).", flush=True)
                os._exit(_OOM_EXIT_CODE)
            err = err.__cause__ or err.__context__
        raise
    result.write(path, overwrite=True, format=fmt)

    # chi2 of all the models, same rows as the main output
    name = os.path.basename(path)
    for object_type, mode in all_chi.items():
        folder = _all_chi_dir(save_dir, object_type, mode)
        attr = f"all_chi_{object_type.lower()}"
        chi2 = np.stack([getattr(src, attr) for src in srclist])
        table = Table({"IDENT": result["IDENT"]})
        if mode == "all":
            table["CHI2"] = chi2
        else:
            z = Table.read(f"{folder}/models.{fmt}", format=fmt)["Z"]
            table["CHI2_Z"] = _marginal_chi2(chi2, z)[1]
        del chi2
        table.write(f"{folder}/{name}", overwrite=True, format=fmt)
        del table


def _process_range(ctx, config, cat_in, col_names, left, right, stem, save_dir, all_chi, **kwargs):
    """Process rows [left, right) in a subprocess. If the subprocess dies from lack of memory,
    the range is split in two halves (written as <stem>_a, <stem>_b) and retried.
    Returns the list of written files, in row order."""
    fmt = kwargs["fmt"]
    path = f"{stem}.{fmt}"
    name = os.path.basename(path)
    all_paths = [path] + [f"{_all_chi_dir(save_dir, t, m)}/{name}" for t, m in all_chi.items()]
    if not kwargs["overwrite"] and all(os.path.exists(p) for p in all_paths):
        print(f"{path} already exists, skipping rows [{left},{right - 1}].")
        return [path]

    print(f"Processing rows [{left},{right - 1}].")
    sub_cat = cat_in[left:right]
    if col_names is not None:
        sub_cat = sub_cat[col_names]  # only send the useful columns to the subprocess
    p = ctx.Process(
        target=_run_chunk,
        args=(
            config,
            sub_cat,
            col_names,
            path,
            fmt,
            kwargs["write_outputs"],
            kwargs["max_memory_gb"],
            all_chi,
            save_dir,
        ),
    )
    p.start()
    p.join()
    del sub_cat

    if p.exitcode == 0:
        return [path]

    # Negative exit code = killed by a signal (-9: OOM killer, -6: abort, e.g. bad_alloc in OpenMP)
    out_of_memory = p.exitcode < 0 or p.exitcode == _OOM_EXIT_CODE
    n = right - left
    if not out_of_memory:
        raise RuntimeError(
            f"LePHARE failed on rows [{left},{right - 1}] (exit code {p.exitcode}). See the traceback above."
        )
    if n // 2 < kwargs["min_chunk_size"]:
        raise RuntimeError(
            f"Out of memory on rows [{left},{right - 1}] (exit code {p.exitcode}) and the chunk cannot "
            f"be split below min_chunk_size={kwargs['min_chunk_size']}."
        )

    print(f"Out of memory on rows [{left},{right - 1}] (exit code {p.exitcode}): retrying in two halves.")
    for old in all_paths:  # stale files from a previous run, replaced by the two halves
        if os.path.exists(old):
            os.remove(old)
    mid = left + n // 2
    return _process_range(
        ctx, config, cat_in, col_names, left, mid, f"{stem}_a", save_dir, all_chi, **kwargs
    ) + (_process_range(ctx, config, cat_in, col_names, mid, right, f"{stem}_b", save_dir, all_chi, **kwargs))


def chunk_processing(
    config,
    cat_in,
    col_names,
    save_dir,
    chunk_size=50000,
    overwrite=True,
    format="fits",
    write_outputs=False,
    return_results=False,
    max_memory_gb=None,
    min_chunk_size=1000,
    all_chi_gal=None,
    all_chi_qso=None,
    all_chi_star=None,
):
    """Run process over `cat_in` by chunks, each chunk in its own subprocess, and write
    one file per chunk in `save_dir` (chunk_<i>.<format>).

    Parameters
    ==========
    config : dict
        The configuration for the run (values as str or lephare.keyword).
    cat_in : astropy.table.Table
        Input catalogue.
    col_names : list of str
        Input column names, in the LePHARE order (see process).
    save_dir : str
        Directory where the chunk files are written.
    chunk_size : int
        Number of rows per chunk.
    overwrite : bool
        If False, chunks whose output files already exist are skipped (to resume a run).
    format : str
        Format of the output files (astropy format name, e.g. 'fits' or 'parquet').
    write_outputs : bool
        Passed to process.
    return_results : bool
        If True, read back all the chunk files once everything has run and return them
        as a single astropy Table.
    max_memory_gb : float or None
        Virtual memory limit (in GB) of each subprocess. When reached, the chunk fails
        cleanly and is split in two instead of making the machine swap. Leave some margin:
        virtual memory is larger than the resident memory.
    min_chunk_size : int
        A chunk that runs out of memory is split in halves, but never below this size.
    all_chi_gal, all_chi_qso : None, "all" or "marginal"
        Also write the chi2 of the GAL (QSO) models, one row per source, in the same order as
        the main output: <save_dir>/all_chi_<gal|qso>_<mode>/chunk_<i>.<format>, with the column
        IDENT and
        - "all": CHI2, the chi2 of every model. The models (SED file, redshift, E(B-V),
          extinction law, ...) are described row by row in models.<format> of the same folder
          (see all_chi_models). Beware of the size: 4 bytes per model and per source.
        - "marginal": CHI2_Z, the effective chi2 at each redshift of z_grid.<format>,
          -2 ln mean exp(-chi2/2) over all the models at this redshift (listed in
          models.<format>). Rejected models (chi2 = 1e9) count as a null likelihood:
          CHI2_Z ~ 1e9 when all the models at this redshift are rejected.
    all_chi_star : None or "all"
        Same as all_chi_gal for the STAR models (each star SED is independent: no marginal).

    Returns
    =======
    astropy.table.Table or None
        The concatenated main results if `return_results` is True, None otherwise.
    """
    all_chi = {}
    for object_type, mode in (("GAL", all_chi_gal), ("QSO", all_chi_qso), ("STAR", all_chi_star)):
        if mode is None:
            continue
        if mode not in _ALL_CHI_MODES[object_type]:
            raise ValueError(
                f"all_chi_{object_type.lower()} must be None or one of {_ALL_CHI_MODES[object_type]}, "
                f"not {mode!r}."
            )
        all_chi[object_type] = mode

    # Plain strings, to send the config to the subprocesses. ALL_CHI_* only keep the chi2
    # in memory for the requested classes.
    config = {k: (v.value if isinstance(v, lp.keyword) else v) for k, v in config.items()}
    for object_type in ("GAL", "QSO", "STAR"):
        config[f"ALL_CHI_{object_type}"] = "YES" if object_type in all_chi else "NO"

    os.makedirs(save_dir, exist_ok=True)
    # "spawn" (not "fork"): forking a process where OpenMP is already initialised can hang.
    ctx = mp.get_context("spawn")
    if all_chi:
        for object_type, mode in all_chi.items():
            os.makedirs(_all_chi_dir(save_dir, object_type, mode), exist_ok=True)
        p = ctx.Process(target=_write_all_chi_models, args=(config, all_chi, save_dir, format))
        p.start()
        p.join()
        if p.exitcode != 0:
            raise RuntimeError("Failed to write the tables of the models of all_chi_*.")

    n_rows = len(cat_in)
    n_chunks = (n_rows + chunk_size - 1) // chunk_size
    print(f"Processing LePHARE over {n_chunks} chunks of size {chunk_size}.")

    kwargs = dict(
        fmt=format,
        overwrite=overwrite,
        write_outputs=write_outputs,
        max_memory_gb=max_memory_gb,
        min_chunk_size=min_chunk_size,
    )
    paths = []
    t_start = time.time()
    for i in range(n_chunks):
        left, right = i * chunk_size, min((i + 1) * chunk_size, n_rows)
        t0 = time.time()
        paths += _process_range(
            ctx, config, cat_in, col_names, left, right, f"{save_dir}/chunk_{i}", save_dir, all_chi, **kwargs
        )
        if i == 0:
            print(f"Estimated time: {(time.time() - t0) * n_chunks:.0f} s")
    print(f"Done in {time.time() - t_start:.0f} s.")

    if return_results:
        return vstack([Table.read(p, format=format) for p in paths])
