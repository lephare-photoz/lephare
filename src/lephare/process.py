import os
import shutil
import warnings

import numpy as np

import lephare as lp

__all__ = ["object_types", "process", "table_to_data", "calculate_offsets_from_input", "load_sed_list"]

object_types = ["STAR", "GAL", "QSO"]


def process(
    config,
    input_table,
    col_names=None,
    standard_names=False,
    filename=None,
    write_outputs=False,
    mw_ebv=None,
    prior_weights=None,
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
    prior_weights : np.array or None
        One prior weight per template of the PhotoZ fullLib built from this
        config, applied in the fit as a chi2 penalty of -2 ln(weight). A zero
        weight rejects the template. If None, no prior weights are applied.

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
    if prior_weights is not None:
        photz.set_prior_weights(np.asarray(prior_weights, dtype=float))
        photz.apply_prior = True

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
    output = photz.build_output_tables(photozlist, para_out=photz.outpara, filename=filename)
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
