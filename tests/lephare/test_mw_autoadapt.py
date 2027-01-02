"""Functional regression tests for Milky Way extinction and auto-adapt."""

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


def run_source(conf, flux, err, zs=-99.0, mw_ebv=None, **kwargs):
    c = {**conf, **kwargs}
    photz = lp.PhotoZ(lp.all_types_to_keymap(c))
    src = lp.onesource(0, photz.gridz)
    src.readsource("0", list(flux), list(err), 0, zs, "")
    if mw_ebv is not None:
        src.mw_ebv = mw_ebv
    photz.prep_data(src)
    photz.run_photoz([src], [0.0] * len(flux))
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


def test_galametz_cardelli_rv(conf):
    lp.prepare({**conf, "APPLY_MW_EXTINCTION": "GALAMETZ"})
    f = model_flux({**conf, "APPLY_MW_EXTINCTION": "GALAMETZ"})
    photz_cl, _ = run_source(conf, f, 0.03 * f, APPLY_MW_EXTINCTION="CLASSIC", MW_GLOBAL_EBV="0.1")
    k_classic = np.array(photz_cl.mw_classic_extinction_values)
    red = f * 10 ** (-0.4 * 0.1 * k_classic)
    photz_gal, src = run_source(conf, red, 0.03 * red, APPLY_MW_EXTINCTION="GALAMETZ", mw_ebv=0.1)
    assert np.array(photz_gal.reddening[src.indmin[0]]) == pytest.approx(k_classic, rel=0.1)


def test_mw_global_ebv_zero_uses_per_source(conf, tmp_path):
    lp.prepare(conf)
    f = model_flux(conf)
    photz_cl, _ = run_source(conf, f, 0.03 * f, APPLY_MW_EXTINCTION="CLASSIC", MW_GLOBAL_EBV="0.1")
    k_classic = np.array(photz_cl.mw_classic_extinction_values)
    red = f * 10 ** (-0.4 * 0.1 * k_classic)
    # MW_GLOBAL_EBV 0 must fall back to per-source mw_ebv / MW_EBV_FILE.
    _, src0 = run_source(conf, red, 0.03 * red, APPLY_MW_EXTINCTION="CLASSIC", MW_GLOBAL_EBV="0", mw_ebv=0.1)
    assert src0.ab == pytest.approx(f, rel=1e-3, abs=0)

    ebv_file = tmp_path / "mw_ebv.dat"
    ebv_file.write_text("0 0.1\n")
    c_file = {
        **conf,
        "APPLY_MW_EXTINCTION": "CLASSIC",
        "MW_GLOBAL_EBV": "0",
        "MW_EBV_FILE": str(ebv_file),
    }
    photz_f = lp.PhotoZ(lp.all_types_to_keymap(c_file))
    src_f = lp.onesource(0, photz_f.gridz)
    src_f.readsource("0", list(red), list(0.03 * red), 0, -99.0, "")
    photz_f.read_mw_ebv([src_f])
    photz_f.prep_data(src_f)
    photz_f.run_photoz([src_f], [0.0] * 6)
    assert src_f.ab == pytest.approx(f, rel=1e-3, abs=0)


def test_galametz_global_ebv_mabs(conf):
    lp.prepare({**conf, "APPLY_MW_EXTINCTION": "GALAMETZ", "EXT_MW_CURVE": "MW_seaton.dat"})
    c_gal = {**conf, "APPLY_MW_EXTINCTION": "GALAMETZ", "EXT_MW_CURVE": "MW_seaton.dat"}
    f = model_flux(c_gal)
    photz_cl, _ = run_source(
        conf,
        f,
        0.03 * f,
        APPLY_MW_EXTINCTION="CLASSIC",
        EXT_MW_CURVE="MW_seaton.dat",
        MW_GLOBAL_EBV="0.1",
    )
    k_classic = np.array(photz_cl.mw_classic_extinction_values)
    red = f * 10 ** (-0.4 * 0.1 * k_classic)
    _, per_src = run_source(c_gal, red, 0.03 * red, mw_ebv=0.1)
    _, glob = run_source(c_gal, red, 0.03 * red, MW_GLOBAL_EBV="0.1")
    assert glob.mabs == pytest.approx(per_src.mabs, abs=0.01)


def test_autoadapt_classic_mw(conf):
    lp.prepare(conf)
    lib = lp.PhotoZ(lp.all_types_to_keymap(conf)).fullLib
    seds = [s for s in lib if isinstance(s, lp.GalSED) and 0.2 < s.red < 1.5]
    c = {
        **conf,
        "APPLY_MW_EXTINCTION": "CLASSIC",
        "MW_GLOBAL_EBV": "0.1",
        "AUTO_ADAPT": "YES",
        "ADAPT_LIM": "10,30",
    }
    photz = lp.PhotoZ(lp.all_types_to_keymap(c))
    k = np.array(photz.mw_classic_extinction_values)
    srcs = []
    for s in seds:
        f = ab2flux(np.array(s.mag) - s.mag[3] + 21 + 0.1 * k)
        src = lp.onesource(0, photz.gridz)
        src.readsource("0", list(f), list(0.03 * f), 0, s.red, "")
        photz.prep_data(src)
        srcs.append(src)
    assert photz.compute_offsets(srcs) == pytest.approx([0.0] * 6, abs=0.02)


def test_classic_mw_filter_outside_curve(conf, tmp_path):
    box24 = tmp_path / "box24.pb"
    lam = np.linspace(200000, 270000, 50)
    np.savetxt(box24, np.c_[lam, np.ones(50)])
    flts = ",".join([f"{DATA}/filt/lsst/total_{b}.pb" for b in "ugrizy"] + [str(box24)])
    c = {
        **conf,
        "FILTER_LIST": flts,
        "FILTER_FILE": "f7",
        "EXT_MW_CURVE": "MW_seaton.dat",
    }
    lp.prepare(c)
    f = model_flux(c)
    photz, src = run_source(
        c,
        f,
        0.03 * f,
        APPLY_MW_EXTINCTION="CLASSIC",
        MW_GLOBAL_EBV="0.02",
    )
    assert photz.mw_classic_extinction_values[-1] == pytest.approx(0.0)
    assert src.ab[-1] == pytest.approx(f[-1], rel=1e-4, abs=0)
    assert src.zmin[0] == pytest.approx(1.0)


def test_magnitudes_between_grid_points(conf):
    """Best-fit magnitudes and auto-adapt offsets stay accurate off the redshift grid."""
    c_fine = {**conf, "Z_STEP": "0.002,0,0.4", "EB_V": "0."}
    lp.prepare(c_fine)
    fluxes = {z: model_flux(c_fine, z=z, mag=20.0) for z in (0.02, 0.06, 0.14, 0.25)}
    adapt_zs = [round(float(z) / 0.002) * 0.002 for z in np.linspace(0.12, 0.38, 20)]
    adapt_fluxes = [(z, model_flux(c_fine, z=z, mag=20.0)) for z in adapt_zs]
    c_coarse = {**conf, "Z_STEP": "0.1,0,0.4", "EB_V": "0."}
    lp.prepare(c_coarse)
    for z, f in fluxes.items():
        _, src = run_source(c_coarse, f, 0.03 * f, zs=z, ZFIX="YES")
        assert np.mean(np.array(src.magm) - np.array(src.mab)) == pytest.approx(0.0, abs=0.1)

    # Z_METHOD MED with median z below dz must also rescale dmmin[0] to consiz.
    f_low = fluxes[0.02]
    _, src_med = run_source(c_coarse, f_low, 0.03 * f_low, Z_METHOD="MED")
    assert 0 < src_med.zgmed[0] < 0.1
    assert np.mean(np.array(src_med.magm) - np.array(src_med.mab)) == pytest.approx(0.0, abs=0.1)

    # Off-grid redshifts in AUTO_ADAPT with dz=0.1 should not introduce a systematic offset.
    c_adapt = {**c_coarse, "AUTO_ADAPT": "YES", "ADAPT_BAND": "4", "ADAPT_LIM": "10,25"}
    photz = lp.PhotoZ(lp.all_types_to_keymap(c_adapt))
    srcs = []
    for z, f in adapt_fluxes:
        src = lp.onesource(0, photz.gridz)
        src.readsource("0", list(f), list(0.03 * f), 0, z, "")
        photz.prep_data(src)
        srcs.append(src)
    assert photz.compute_offsets(srcs) == pytest.approx([0.0] * 6, abs=0.05)
