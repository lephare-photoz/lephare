"""Functional regression tests for input photometry handling and fitting."""

import os

import numpy as np
import pytest

import lephare as lp
from lephare import default_cosmos_config

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../data")
FILTERS = ",".join(f"lsst/total_{b}.pb" for b in "ugrizy")


def ab2flux(mag):
    return 10 ** (-0.4 * (np.array(mag) + 48.6))


@pytest.fixture
def conf(tmp_path, monkeypatch):
    """Minimal configuration using only local tests/data files."""
    monkeypatch.setenv("LEPHAREDIR", DATA)
    monkeypatch.setenv("LEPHAREWORK", str(tmp_path))
    for d in ("filt", "lib_bin", "lib_mag"):
        (tmp_path / d).mkdir()
    lam = np.geomspace(90, 1.0e6, 3000)
    np.savetxt(
        tmp_path / "red.sed",
        np.c_[lam, 1e-9 * (1 + 4 * (lam > 4000)) * (lam > 912) * (lam / 5000) ** -1],
    )
    np.savetxt(tmp_path / "blue.sed", np.c_[lam, 1e-9 * (lam > 912) * (lam / 5000) ** -2])
    np.savetxt(tmp_path / "flat.sed", np.c_[lam, 1e-9 * (lam > 1215) * (lam / 5000) ** -1.5])
    lists = {"GAL": ["red.sed", "blue.sed"], "QSO": ["flat.sed"], "STAR": ["blue.sed"]}
    for typ, names in lists.items():
        (tmp_path / f"{typ}.list").write_text("".join(f"{tmp_path / n}\n" for n in names))
    c = dict(default_cosmos_config)
    c.update(
        {
            **{f"{t}_SED": str(tmp_path / f"{t}.list") for t in lists},
            "FILTER_REP": f"{DATA}/filt",
            "FILTER_LIST": FILTERS,
            "FILTER_CALIB": "0",
            "FILTER_FILE": "f",
            "Z_STEP": "0.1,0,3",
            "EB_V": "0.,0.2",
            "EXTINC_LAW": "SB_calzetti.dat",
            "MOD_EXTINC": "1,99",
            "EM_LINES": "NO",
            "EM_DISPERSION": "1.",
            "ERR_SCALE": "0.",
            "ERR_FACTOR": "1.",
            "MAG_ABS": "0,0",
            "MAG_ABS_QSO": "0,0",
            "MABS_METHOD": "0",
            "RF_COLORS": "-1",
            "Z_INTERP": "NO",
            "PDZ_OUT": "NONE",
            "RM_DISCREPANT_BD": "1.e9",
            "ZPHOTLIB": "CE_COSMOS,QSO_COSMOS,STAR_COSMOS",
            "EXT_MW_CURVE": "CARDELLI",
            "MW_GLOBAL_EBV": "-1",
            "PARA_OUT": "NONE",
        }
    )
    return c


def run_source(conf, flux, err, zs=-99.0, **kwargs):
    c = {**conf, **kwargs}
    photz = lp.PhotoZ(lp.all_types_to_keymap(c))
    src = lp.onesource(0, photz.gridz)
    src.readsource("0", list(flux), list(err), 0, zs, "")
    photz.prep_data(src)
    photz.run_photoz([src], [0.0] * 6)
    return photz, src


def model_flux(conf, typ=lp.GalSED, nummod=1, z=1.0, ebv=0.0, mag=22.0):
    """Flux of one template of the library, normalised in i."""
    photz = lp.PhotoZ(lp.all_types_to_keymap(conf))
    sed = next(
        s
        for s in photz.fullLib
        if isinstance(s, typ) and s.nummod == nummod and abs(s.red - z) < 1e-6 and s.ebv == ebv
    )
    return ab2flux(np.array(sed.mag) - sed.mag[3] + mag)


def test_upper_limits(conf):
    lp.prepare(conf)
    f = model_flux(conf)
    err = 0.03 * f
    # Limit 100 times below the only solution: model violating the limit must be rejected.
    f1, e1 = f.copy(), err.copy()
    f1[4], e1[4] = f[4] / 100, -1.0e-40
    _, src = run_source(conf, f1, e1)
    assert src.nbul == 1
    assert src.indmin[0] < 0 or ab2flux(src.magm[4]) <= f1[4] * 1.01
    # Non-constraining limit plus a negative flux in another band must not reject valid solutions.
    f2, e2 = f.copy(), err.copy()
    f2[4], e2[4] = 10 * f[4], -1.0e-40
    e2[0] = 2 * f[0]
    f2[0] = -0.1 * e2[0]
    _, src = run_source(conf, f2, e2)
    assert src.zmin[0] == pytest.approx(1.0)
    assert src.chimin[0] < 1


def test_vega_magnitudes(conf):
    lp.prepare(conf)
    photz = lp.PhotoZ(lp.all_types_to_keymap(conf))
    # Vega is at m_Vega = 0 in every band.
    vega = lp.SED("Vega")
    vega.read(os.path.join(DATA, "vega/VegaLCB.sed"))
    expected = vega.compute_fluxes(photz.allFilters)
    src = lp.onesource(0, photz.gridz)
    src.readsource("0", [0.0] * 6, [0.05] * 6, 0, -99.0, "")
    src.convertFlux("VEGA", photz.allFilters)
    assert src.ab == pytest.approx(expected, rel=1e-4, abs=0)

    # End-to-end fit with CAT_MAG VEGA matches the same photometry in AB.
    f = model_flux(conf)
    ab_mags = -2.5 * np.log10(f) - 48.6
    abcor = np.array([flt.abcorr() for flt in photz.allFilters])
    vega_mags = ab_mags - abcor
    _, src_vega = run_source(conf, vega_mags, [0.03] * 6, INP_TYPE="M", CAT_MAG="VEGA")
    assert src_vega.zmin[0] == pytest.approx(1.0)
    assert src_vega.chimin[0] < 1e-3


def test_ascii_library_vega_magnitudes(conf, tmp_path):
    c_ab = {**conf, "LIB_ASCII": "YES", "MAGTYPE": "AB", "Z_STEP": "0.5,0,1", "EB_V": "0."}
    lp.prepare(c_ab)
    photz = lp.PhotoZ(lp.all_types_to_keymap(c_ab))
    abcor = np.array([flt.abcorr() for flt in photz.allFilters])
    libs = [("CE_COSMOS.dat", 8), ("QSO_COSMOS.dat", 6), ("STAR_COSMOS.dat", 2)]
    m_ab = {name: np.loadtxt(tmp_path / "lib_mag" / name, ndmin=2)[0, col : col + 6] for name, col in libs}

    c_vega = {**c_ab, "MAGTYPE": "VEGA"}
    lp.prepare(c_vega)
    for name, col in libs:
        m_vega = np.loadtxt(tmp_path / "lib_mag" / name, ndmin=2)[0, col : col + 6]
        # m_AB = m_VEGA + ABcor => m_VEGA - m_AB = -ABcor
        assert m_vega - m_ab[name] == pytest.approx(-abcor, abs=1e-3)


def test_nz_prior_negative_flux(conf):
    lp.prepare(conf)
    f = model_flux(conf)
    f1, e1 = f.copy(), 0.03 * f
    e1[3] = 10 * f[3]
    f1[3] = -0.1 * e1[3]
    _, ref_noprior = run_source(conf, f1, e1, NZ_PRIOR="-1")
    _, ref_band5 = run_source(conf, f1, e1, NZ_PRIOR="5")
    # Single prior band with negative flux: skip prior rather than returning NaN chi2.
    _, src = run_source(conf, f1, e1, NZ_PRIOR="4")
    assert src.indmin[0] >= 0
    assert src.zmin[0] == pytest.approx(ref_noprior.zmin[0])
    assert src.chimin[0] == pytest.approx(ref_noprior.chimin[0])
    # Two prior bands: fall back to the second band when the first has negative flux.
    _, src2 = run_source(conf, f1, e1, NZ_PRIOR="4,5")
    assert src2.indmin[0] >= 0
    assert src2.zmin[0] == pytest.approx(ref_band5.zmin[0])
    assert src2.chimin[0] == pytest.approx(ref_band5.chimin[0])


@pytest.mark.parametrize("cat_fmt", ["MEME", "MMEE"])
def test_nan_in_catalogue(conf, tmp_path, cat_fmt):
    lp.prepare(conf)
    f = model_flux(conf)
    err = 0.03 * f

    def fmt_line(idx, f_ovr=None, e_ovr=None, zs_str="0.7", note="note"):
        fvals = [f"{x:.5e}" for x in f]
        evals = [f"{e:.5e}" for e in err]
        if f_ovr is not None:
            for k, v in f_ovr.items():
                fvals[k] = v
        if e_ovr is not None:
            for k, v in e_ovr.items():
                evals[k] = v
        if cat_fmt == "MEME":
            phot = " ".join(f"{a} {b}" for a, b in zip(fvals, evals))
        else:
            phot = " ".join(fvals) + " " + " ".join(evals)
        return f"{idx} {phot} 0 {zs_str} {note}\n"

    lines = [
        fmt_line(1, f_ovr={1: "nan"}, e_ovr={1: "nan"}, zs_str="0.7", note="note"),
        fmt_line(2, f_ovr={1: "1.0D-28"}, zs_str="0.7", note="note_fortran"),
        fmt_line(3, f_ovr={1: "--"}, e_ovr={1: "6.6e-31"}, zs_str="0.7", note="note_dash"),
        fmt_line(4, zs_str="nan", note="note_nan_zs"),
    ]
    cat = tmp_path / f"cat_{cat_fmt}.in"
    cat.write_text("".join(lines))
    photz = lp.PhotoZ(lp.all_types_to_keymap({**conf, "CAT_IN": str(cat), "CAT_FMT": cat_fmt}))
    src_nan, src_fortran, src_dash, src_nan_zs = photz.read_photoz_sources()

    assert list(src_nan.busnorma) == [1, 0, 1, 1, 1, 1]
    assert src_nan.zs == pytest.approx(0.7)
    assert src_nan.ab[2] == pytest.approx(f[2], rel=1e-4, abs=0)
    assert "note" in src_nan.str_inp

    # Non-numeric / partially parsed tokens must be treated as NaN and discarded.
    assert list(src_fortran.busnorma) == [1, 0, 1, 1, 1, 1]
    assert src_fortran.zs == pytest.approx(0.7)
    assert "note_fortran" in src_fortran.str_inp

    assert list(src_dash.busnorma) == [1, 0, 1, 1, 1, 1]
    assert src_dash.zs == pytest.approx(0.7)
    assert "note_dash" in src_dash.str_inp

    # nan spec-z must keep the default undefined value and preserve the rest of the line.
    assert list(src_nan_zs.busnorma) == [1, 1, 1, 1, 1, 1]
    assert src_nan_zs.zs == pytest.approx(-99.9)
    assert "note_nan_zs" in src_nan_zs.str_inp

    photz_zfix = lp.PhotoZ(
        lp.all_types_to_keymap({**conf, "CAT_IN": str(cat), "CAT_FMT": cat_fmt, "ZFIX": "YES"})
    )
    src_zfix = photz_zfix.read_photoz_sources()[3]
    photz_zfix.run_photoz([src_zfix], [0.0] * 6)
    assert src_zfix.zmin[0] == pytest.approx(-99.9)


def test_zero_error_band_rejected(conf):
    lp.prepare(conf)
    f = model_flux(conf)
    err = 0.03 * f
    err[1] = 0.0
    _, src = run_source(conf, f, err)
    assert src.nbused == 5
    assert src.zmin[0] == pytest.approx(1.0)
