"""Invariants of the input photometry and of the fit.

These tests hold no reference value. They compare two runs which must agree, or
check a bound which must hold, whatever the format of the input catalogue.
"""

import os

import lephare as lp
import numpy as np
import pytest

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../data")
NBAND = 6
ALL_BANDS = 2**NBAND - 1
# Departure from the template in each band, so that the best chi2 is not 0
WIGGLE = 1 + 0.03 * np.array([1, -1, 0.5, -0.5, 1, -1])
# Conversion factor between relative flux errors and magnitude errors in LePHARE
MAG_ERR = 1.086


def ab2flux(mag):
    return 10 ** (-0.4 * (np.asarray(mag) + 48.6))


def flux2ab(flux):
    return -2.5 * np.log10(flux) - 48.6


@pytest.fixture(scope="module")
def conf(tmp_path_factory):
    """Configuration and libraries built once from three synthetic SEDs, without any download."""
    work = tmp_path_factory.mktemp("invariants")
    for sub in ("filt", "lib_bin", "lib_mag"):
        (work / sub).mkdir()
    lam = np.geomspace(90, 1.0e6, 3000)
    seds = {
        "red": 1e-9 * (1 + 4 * (lam > 4000)) * (lam > 912) * (lam / 5000) ** -1,
        "blue": 1e-9 * (lam > 912) * (lam / 5000) ** -2,
        "flat": 1e-9 * (lam > 1215) * (lam / 5000) ** -1.5,
    }
    for name, flux in seds.items():
        np.savetxt(work / f"{name}.sed", np.c_[lam, flux])
    config = dict(lp.default_cosmos_config)
    for typ, names in {"GAL": ["red", "blue"], "QSO": ["flat"], "STAR": ["blue"]}.items():
        (work / f"{typ}.list").write_text("".join(f"{work / name}.sed\n" for name in names))
        config[f"{typ}_SED"] = str(work / f"{typ}.list")
    config.update(
        {
            "FILTER_REP": f"{DATA}/filt",
            "FILTER_LIST": ",".join(f"lsst/total_{b}.pb" for b in "ugrizy"),
            "FILTER_CALIB": "0",
            "FILTER_FILE": "filters_invariants",
            "Z_STEP": "0.1,0,3",
            "EB_V": "0.,0.2",
            "EXTINC_LAW": "SB_calzetti.dat",
            "MOD_EXTINC": "1,99",
            "EM_LINES": "NO",
            "EM_DISPERSION": "1.",
            "LIB_ASCII": "NO",
            "ERR_SCALE": "0.",
            "ERR_FACTOR": "1.",
            "INP_TYPE": "F",
            "CAT_MAG": "AB",
            "CAT_TYPE": "LONG",
            "GLB_CONTEXT": "-1",
            "FORB_CONTEXT": "-1",
            "MAG_ABS": "0,0",
            "MAG_ABS_QSO": "0,0",
            "MABS_METHOD": "0",
            "RF_COLORS": "-1",
            "Z_INTERP": "NO",
            "NZ_PRIOR": "-1",
            "PDZ_OUT": "NONE",
            "RM_DISCREPANT_BD": "1.e9",
            "ZPHOTLIB": "CE_COSMOS,QSO_COSMOS,STAR_COSMOS",
            "MW_GLOBAL_EBV": "-1",
            "PARA_OUT": "NONE",
        }
    )
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("LEPHAREDIR", DATA)
        mp.setenv("LEPHAREWORK", str(work))
        lp.prepare(config)
        yield config


@pytest.fixture(scope="module")
def source(conf):
    """Flux and error of a galaxy at z=1, close to the first template."""
    photz = lp.PhotoZ(lp.all_types_to_keymap(conf))
    sed = next(
        s
        for s in photz.fullLib
        if isinstance(s, lp.GalSED) and s.nummod == 1 and abs(s.red - 1) < 1e-6 and s.ebv == 0
    )
    flux = ab2flux(np.array(sed.mag) - sed.mag[3] + 22.0) * WIGGLE
    return flux, 0.03 * flux


def fit(conf, values, errors, context=ALL_BANDS, **options):
    """Run the fit for one source, and return it with the library."""
    photz = lp.PhotoZ(lp.all_types_to_keymap({**conf, **options}))
    src = lp.onesource(0, photz.gridz)
    src.readsource("0", list(values), list(errors), context, -99.0, "")
    photz.prep_data(src)
    photz.run_photoz([src], [0.0] * NBAND)
    return src, photz


def assert_same_fit(src, ref, rel=1e-6):
    assert ref.indmin[0] >= 0, "the reference fit has failed"
    assert src.indmin[0] == ref.indmin[0]
    assert src.zmin[0] == pytest.approx(ref.zmin[0])
    assert src.dmmin[0] == pytest.approx(ref.dmmin[0], rel=rel)
    assert src.chimin[0] == pytest.approx(ref.chimin[0], rel=rel)


@pytest.mark.parametrize("system", ["AB", "VEGA"])
def test_magnitudes_and_fluxes_give_the_same_fit(conf, source, system):
    flux, err = source
    ref, photz = fit(conf, flux, err)
    assert ref.chimin[0] > 0.1
    mag = flux2ab(flux)
    if system == "VEGA":  # m_AB = m_VEGA + ABcor
        mag = mag - np.array([flt.abcorr() for flt in photz.allFilters])
    src, _ = fit(conf, mag, MAG_ERR * err / flux, INP_TYPE="M", CAT_MAG=system)
    # ABcor is stored with a few digits in the filter file
    assert_same_fit(src, ref, rel=1e-2)


UNUSABLE = [(-99.0, -99.0), (np.nan, np.nan), (np.nan, None), (None, np.nan), (None, np.inf)]


@pytest.mark.parametrize(
    "flux_code, err_code, err_scale",
    [(*code, err_scale) for code in UNUSABLE for err_scale in ("0.", "0.02")]
    # ERR_SCALE > 0 turns a null error into a valid one
    + [(None, 0.0, "0.")],
)
def test_unusable_band_is_ignored(conf, source, flux_code, err_code, err_scale):
    """Every way to declare a band as unusable is equivalent to removing it from the context.
    None means that the valid value is kept."""
    flux, err = source
    band = 1
    ref, _ = fit(conf, flux, err, context=ALL_BANDS - 2**band, ERR_SCALE=err_scale)
    flux, err = flux.copy(), err.copy()
    if flux_code is not None:
        flux[band] = flux_code
    if err_code is not None:
        err[band] = err_code
    src, _ = fit(conf, flux, err, ERR_SCALE=err_scale)
    assert src.nbused == ref.nbused == NBAND - 1
    assert_same_fit(src, ref)


@pytest.mark.parametrize("bad_band", [None, 1])
@pytest.mark.parametrize("cat_fmt", ["MEME", "MMEE"])
def test_ascii_and_python_inputs_are_equivalent(conf, source, tmp_path, cat_fmt, bad_band):
    flux, err = (np.array([float(f"{x:.6e}") for x in values]) for values in source)
    if bad_band is not None:
        flux[bad_band] = err[bad_band] = np.nan
    columns = np.c_[flux, err].ravel() if cat_fmt == "MEME" else np.r_[flux, err]
    catalogue = tmp_path / "cat.in"
    catalogue.write_text("7 " + " ".join(f"{x:.6e}" for x in columns) + f" {ALL_BANDS} 0.7 some note\n")
    options = {"CAT_IN": str(catalogue), "CAT_FMT": cat_fmt}
    photz = lp.PhotoZ(lp.all_types_to_keymap({**conf, **options}))
    (from_ascii,) = photz.read_photoz_sources()

    from_python = lp.onesource(0, photz.gridz)
    from_python.readsource("7", list(flux), list(err), ALL_BANDS, 0.7, "some note")
    photz.prep_data(from_python)

    assert from_ascii.spec == from_python.spec
    assert from_ascii.ab == pytest.approx(from_python.ab, rel=1e-9, abs=0)
    assert from_ascii.sab == pytest.approx(from_python.sab, rel=1e-9, abs=0)
    assert list(from_ascii.busnorma) == list(from_python.busnorma)
    assert from_ascii.cont == from_python.cont
    assert from_ascii.zs == pytest.approx(from_python.zs)
    assert from_ascii.str_inp.strip() == from_python.str_inp.strip()


@pytest.mark.parametrize("ratio", [0.01, 0.5, 0.9, 0.99, 1.01, 2.0, 100.0])
def test_best_model_respects_upper_limits(conf, source, ratio):
    """ratio: upper limit over the flux of the best model fitted without this band."""
    flux, err = (x.copy() for x in source)
    band = 0
    ref, photz = fit(conf, flux, err, context=ALL_BANDS - 2**band)
    model = ref.dmmin[0] * ab2flux(photz.fullLib[ref.indmin[0]].mag[band])
    flux[band], err[band] = ratio * model, -1.0
    src, photz = fit(conf, flux, err)
    assert src.nbul == 1
    if ratio > 1:
        assert_same_fit(src, ref)
    else:
        assert src.chimin[0] > ref.chimin[0]
        if src.indmin[0] >= 0:
            best = src.dmmin[0] * ab2flux(photz.fullLib[src.indmin[0]].mag[band])
            assert best <= flux[band]


def test_loose_upper_limit_with_a_negative_flux(conf, source):
    """An upper limit far above the models changes nothing, even if another band has a negative flux."""
    flux, err = (x.copy() for x in source)
    err[0] = 2 * flux[0]
    flux[0] = -0.1 * err[0]
    limit = 4
    ref, _ = fit(conf, flux, err, context=ALL_BANDS - 2**limit)
    flux[limit], err[limit] = 1000 * flux[limit], -1.0
    src, _ = fit(conf, flux, err)
    assert src.nbul == 1
    assert_same_fit(src, ref)


def test_vega_has_a_null_magnitude_on_input(conf):
    photz = lp.PhotoZ(lp.all_types_to_keymap(conf))
    vega = lp.SED("Vega")
    vega.read(os.path.join(DATA, "vega/VegaLCB.sed"))
    src = lp.onesource(0, photz.gridz)
    src.readsource("0", [0.0] * NBAND, [0.05] * NBAND, 0, -99.0, "")
    src.convertFlux("VEGA", photz.allFilters)
    assert src.ab == pytest.approx(vega.compute_fluxes(photz.allFilters), rel=1e-3, abs=0)


def test_vega_magnitudes_in_the_ascii_library(conf, tmp_path, monkeypatch):
    """m_VEGA = m_AB - ABcor for the three types of templates."""
    monkeypatch.setenv("LEPHAREWORK", str(tmp_path))
    # Column of the first magnitude in the ascii library of each type
    first_mag = {"CE_COSMOS": 8, "QSO_COSMOS": 6, "STAR_COSMOS": 2}
    mags = {}
    for system in ("AB", "VEGA"):
        for sub in ("filt", "lib_bin", "lib_mag"):
            (tmp_path / sub).mkdir(exist_ok=True)
        config = {**conf, "LIB_ASCII": "YES", "MAGTYPE": system, "Z_STEP": "0.5,0,1", "EB_V": "0."}
        lp.prepare(config)
        for lib, col in first_mag.items():
            table = np.loadtxt(tmp_path / "lib_mag" / f"{lib}.dat", ndmin=2)
            mags[system, lib] = table[:, col : col + NBAND]
    photz = lp.PhotoZ(lp.all_types_to_keymap(config))
    abcor = np.array([flt.abcorr() for flt in photz.allFilters])
    for lib in first_mag:
        observed = (mags["AB", lib] < 90).all(axis=1)
        assert observed.any()
        assert np.allclose((mags["AB", lib] - mags["VEGA", lib])[observed], abcor, atol=1e-3)


@pytest.mark.parametrize("nz_prior", ["4", "4,5"])
@pytest.mark.parametrize("snr", [3.0, 0.1, 0.0, -0.1, -3.0])
def test_nz_prior_never_loses_a_source(conf, source, snr, nz_prior):
    """snr: signal-to-noise ratio in the band used by the prior (i, the 4th one)."""
    flux, err = (x.copy() for x in source)
    err[3] = 10 * flux[3]
    flux[3] = snr * err[3]
    src, _ = fit(conf, flux, err, NZ_PRIOR=nz_prior)
    assert src.indmin[0] >= 0
    assert np.isfinite(src.chimin[0])
    assert src.chimin[0] < 1e8
