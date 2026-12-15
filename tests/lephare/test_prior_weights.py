import os

import lephare as lp
import numpy as np
import pytest


@pytest.fixture(scope="module")
def photz_and_source():
    test_dir = os.path.abspath(os.path.dirname(__file__))
    os.environ["LEPHAREDIR"] = os.path.join(test_dir, "../data")
    os.environ["LEPHAREWORK"] = os.path.join(test_dir, "../tmp")

    config = lp.read_config(os.path.expandvars("$LEPHAREDIR/examples/COSMOS.para"))
    fltstr = "lsst/total_u.pb,lsst/total_g.pb,lsst/total_r.pb,lsst/total_i.pb,lsst/total_z.pb,lsst/total_y.pb"
    config.update(
        {
            "VERBOSE": "NO",
            "FILTER_LIST": fltstr,
            "FILTER_FILE": "filters_lsst",
            "STAR_SED": "$LEPHAREDIR/sed/STAR/STAR_MOD_ALL.list",
            "QSO_SED": "$LEPHAREDIR/sed/QSO/SALVATO09/AGN_MOD.list",
            "GAL_SED": "$LEPHAREDIR/sed/GAL/COSMOS_SED/COSMOS_MOD.list",
            "LIB_ASCII": "YES",
            "AUTO_ADAPT": "NO",
            "Z_STEP": "0.05,0,1",
            "ZFIX": "NO",
            "EB_V": "0.,0.1,0.2,0.3",
            "MOD_EXTINC": "0,100",
            "ADD_EMLINES": "0,0",
            "EM_DISPERSION": "1.",
            "ERR_SCALE": " 0.0",
            "ERR_FACTOR": " 1.",
            "Z_INTERP": "NO",
            "MAG_ABS": "-24,-5",
            "MAG_REF": "2",
            "MABS_METHOD": "0",
            "MABS_CONTEXT": "0",
        }
    )
    lp.prepare(config)
    photz = lp.PhotoZ(lp.all_types_to_keymap(config))

    src = lp.onesource(101, photz.gridz)
    src.readsource(
        "65",
        [30.9393, 29.4864, 28.102, 27.1517, 26.8568, 26.6285],
        [0.01, 0.01, 0.01, 0.01, 0.01, 0.01],
        0,
        0.65,
        "test",
    )
    src.convertFlux("AB", photz.allFilters)
    photz.prep_data(src)
    a0 = photz.compute_offsets([])
    return photz, src, a0


def fit(photz, src, a0):
    photz.fit(src, a0)
    return src.zmin[0], list(src.chimin)


def test_prior_off_by_default(photz_and_source):
    photz, _, _ = photz_and_source
    assert photz.apply_prior is False
    assert len(photz.prior_weights) == 0
    with pytest.raises(ValueError):
        photz.apply_prior = True


def test_invalid_weights(photz_and_source):
    photz, _, _ = photz_and_source
    n = len(photz.fullLib)
    with pytest.raises(ValueError):
        photz.set_prior_weights(np.ones(n - 1))
    with pytest.raises(ValueError):
        photz.set_prior_weights(np.full(n, -1.0))
    with pytest.raises(ValueError):
        photz.set_prior_weights(np.full(n, np.nan))


def test_prior_weights(photz_and_source):
    photz, src, a0 = photz_and_source
    n = len(photz.fullLib)
    z_off, chi_off = fit(photz, src, a0)
    assert z_off == pytest.approx(0.65)

    # Unit weights do not change the fit
    photz.set_prior_weights(np.ones(n))
    photz.apply_prior = True
    assert fit(photz, src, a0) == (z_off, chi_off)

    # A constant weight shifts every chi2 by -2 ln(weight)
    photz.set_prior_weights(np.full(n, 0.5))
    _, chi = fit(photz, src, a0)
    np.testing.assert_allclose(chi, np.array(chi_off) - 2 * np.log(0.5))

    # Zero weights reject templates: only allow the galaxies at z=0.3
    red = np.array([sed.red for sed in photz.fullLib])
    gal = np.array([sed.is_gal() for sed in photz.fullLib])
    weights = np.where(~gal | np.isclose(red, 0.3), 1.0, 0.0)
    photz.set_prior_weights(weights)
    z, _ = fit(photz, src, a0)
    assert z == pytest.approx(0.3)
    assert list(photz.prior_weights) == list(weights)

    # Weights are kept but not applied once switched off
    photz.apply_prior = False
    assert fit(photz, src, a0) == (z_off, chi_off)
    assert len(photz.prior_weights) == n
