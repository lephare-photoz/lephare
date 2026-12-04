import os
import shutil

import lephare as lp
import numpy as np
import pytest
from astropy.table import Table


def test_empty_srclist():
    config = lp.default_cosmos_config.copy()
    filters = config["FILTER_LIST"].split(",")
    # Construct an empty table matching table_to_data format
    cols = {"id": np.array([], dtype=int)}
    for f in filters:
        cols[f"f_{f}"] = np.array([], dtype=float)
        cols[f"ferr_{f}"] = np.array([], dtype=float)
        cols["context"] = np.array([], dtype=int)
        cols["zspec"] = np.array([], dtype=float)
        cols["string_input"] = np.array([], dtype=str)

    t = Table(cols)
    lp.process(config, t, standard_names=True)


def test_process(test_data_dir: str):
    test_dir = os.path.abspath(os.path.dirname(__file__))
    os.environ["LEPHAREDIR"] = os.path.join(test_dir, "../data")
    os.environ["LEPHAREWORK"] = os.path.join(test_dir, "../tmp")
    # Read the config file.
    config_file = os.path.join(test_data_dir, "examples/COSMOS.para")
    config = lp.read_config(config_file)
    # Run preparation tasks.
    lp.prepare(config)
    # Read the test input catalogue
    input_file = os.path.join(test_data_dir, "examples/COSMOS_first100specz.fits")
    input = Table.read(input_file)
    test_string = "te s"  # Test with spaces
    input["string_input"][0] = test_string
    # Make a reduced column set for the minimal test
    reduced_cols = []
    for c in input.colnames:
        if not c.startswith("f"):
            reduced_cols.append(c)
        elif "IB527" in c:
            reduced_cols.append(c)
        elif "IB679" in c:
            reduced_cols.append(c)
    output, photozlist = lp.process(config, input[reduced_cols], write_outputs=False)
    # Check one of the outputs (results are terrible with just one filter and sparse z grid)
    assert output["Z_BEST"][0] == pytest.approx(3.5878, abs=1.0e-3)
    assert len(photozlist[0].pdfmap[11].xaxis) == 51
    pdfs = np.array([photozlist[i].pdfmap[11].vPDF for i in np.arange(len(photozlist))])
    assert np.sum(pdfs) == pytest.approx(1001.3718)
    assert output["STRING_INPUT"][0] == test_string
    # Check AUTO_ADAPT
    config["AUTO_ADAPT"] = "YES"
    output, photozlist = lp.process(config, input[reduced_cols], write_outputs=True)

    assert ~(output["Z_BEST"][0] == pytest.approx(3.5877994546919934))
    assert os.path.isfile("zphot.out")
    assert output["IDENT"][0] == str(input["id"][0])

    a0 = lp.calculate_offsets_from_input(config, input[reduced_cols])
    assert len(a0) == 2

    # Test table formatting
    id, flux, flux_err, context, zspec, string_data = lp.table_to_data(
        config, input[reduced_cols], col_names=reduced_cols, standard_names=False
    )
    assert len(zspec) == 100
    config["FILTER_LIST"] = "cosmos/IB527.lowres,cosmos/IB679.lowres"
    config = lp.all_types_to_keymap(config)
    id, flux, flux_err, context, zspec, string_data = lp.table_to_data(
        config, input[reduced_cols], standard_names=True
    )
    assert len(zspec) == 100


def test_table_to_data_meme_mmme(test_data_dir):
    # Test that we can load tables in MEME and MMEE formats
    config = lp.default_cosmos_config.copy()
    config["FILTER_LIST"] = "DUMMY1,DUMMY2"
    input_table = Table()
    input_table["id"] = [1, 2, 3]
    input_table["f1"] = [10, 20, 30]
    input_table["f2"] = [0.1, 0.2, 0.3]
    input_table["f1_err"] = [1, 2, 3]
    input_table["f2_err"] = [0.01, 0.02, 0.03]
    input_table["context"] = [0, 0, 0]
    input_table["zspec"] = [0.1, 0.2, 0.3]
    input_table["string_input"] = ["a", "b", "c"]
    config["CAT_FMT"] = "MMEE"
    id, flux, flux_err, context, zspec, string_data = lp.table_to_data(
        config,
        input_table=input_table,
    )
    assert np.array_equal(id, [str(i) for i in input_table["id"]])
    assert np.array_equal(flux, np.array([input_table["f1"], input_table["f2"]]).T)

    # get current column order
    cols = list(input_table.colnames)

    # swap columns at index 2 and 3 (i.e. 3rd and 4th)
    cols[2], cols[3] = cols[3], cols[2]
    config["CAT_FMT"] = "MEME"
    id, flux, flux_err, context, zspec, string_data = lp.table_to_data(
        config,
        input_table=input_table[cols],
    )
    assert np.array_equal(id, [str(i) for i in input_table["id"]])
    assert np.array_equal(flux, np.array([input_table["f1"], input_table["f2"]]).T)


def test_load_sed_list(test_data_dir):
    test_dir = os.path.abspath(os.path.dirname(__file__))
    # Move one of the example sed folders
    _ = shutil.copytree(
        os.path.join(test_dir, "../data/sed/QSO"), os.path.join(test_dir, "../tmp/seds"), dirs_exist_ok=True
    )
    lp.load_sed_list(os.path.join(test_dir, "../tmp/seds/ONE_SED.list"), "QSO")
    # Check the list is there
    assert os.path.exists(os.path.join(test_dir, "../data/sed/QSO/ONE_SED/ONE_SED.list"))
    # Check the sed is there
    assert os.path.exists(os.path.join(test_dir, "../data/sed/QSO/ONE_SED/o5v.sed.ext"))

    # Check it can run even if the file is already there
    lp.load_sed_list(os.path.join(test_dir, "../tmp/seds/ONE_SED.list"), "QSO")
    # Check absolute paths
    with open(os.path.join(test_dir, "../tmp/seds/ONE_SED_ABS.list"), "w") as file:
        file.write(os.path.join(test_dir, "../tmp/seds/o5v.sed.ext"))
    lp.load_sed_list(os.path.join(test_dir, "../tmp/seds/ONE_SED_ABS.list"), "QSO", absolute_paths=True)
    # Clear the copied folders
    shutil.rmtree(os.path.join(test_dir, "../tmp/seds"))
    shutil.rmtree(os.path.join(test_dir, "../data/sed/QSO/ONE_SED"))

def test_process_table_follows_para_out(test_data_dir, tmp_path, monkeypatch):
    """lp.process returns the PARA_OUT columns, in the same order as the ascii catalogue."""
    test_dir = os.path.abspath(os.path.dirname(__file__))
    monkeypatch.setenv("LEPHAREDIR", os.path.join(test_dir, "../data"))
    monkeypatch.setenv("LEPHAREWORK", os.path.join(test_dir, "../tmp"))
    config = lp.read_config(os.path.join(test_data_dir, "examples/COSMOS.para"))
    # A short PARA_OUT, with scalar keywords only (one ascii column each)
    expected = ["IDENT", "Z_BEST", "Z_MED", "CHI_BEST", "MOD_BEST", "EBV_BEST"]
    para = tmp_path / "short.para"
    para.write_text("\n".join(expected) + "\n")
    config["PARA_OUT"] = str(para)
    config["CAT_OUT"] = str(tmp_path / "zphot.out")
    config["PDZ_OUT"] = "NONE"
    lp.prepare(config)

    input = Table.read(os.path.join(test_data_dir, "examples/COSMOS_first100specz.fits"))
    cols = [c for c in input.colnames if not c.startswith("f") or "IB527" in c or "IB679" in c]
    output, _ = lp.process(config, input[cols][:5], write_outputs=True)

    # The returned table: the PARA_OUT keywords, followed only by the PDF_ columns of PDZ_TYPE
    assert [c for c in output.colnames if not c.startswith("PDF_")] == expected
    assert "Z_FLAG" not in output.colnames

    # The ascii catalogue written by the C++ code has the same columns, in the same order
    with open(tmp_path / "zphot.out") as f:
        header = [line for line in f if line.startswith("#")]
    i = [k for k, line in enumerate(header) if line.startswith("# Format:")][0]
    fmt = header[i + 1].split()[1:]  # drop the leading '#'
    assert fmt[0::2] == expected
    assert [int(n) for n in fmt[1::2]] == list(range(1, len(expected) + 1))
    data = np.loadtxt(tmp_path / "zphot.out", ndmin=2)
    assert data.shape == (5, len(expected))
    assert np.allclose(data[:, 1], output["Z_BEST"], atol=1.0e-3)  # ascii rounding
    
