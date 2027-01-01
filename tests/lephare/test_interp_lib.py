import os

import lephare as lp
import numpy as np
import pytest

FILTERS = ",".join(f"lsst/total_{band}.pb" for band in "ugrizy")
H0, OM0, L0 = 70, 0.3, 0.7


def _build_photoz(z_step, em_dispersion, name):
    """PhotoZ object with ZFIX=YES on a galaxy library in the LSST bands"""
    test_dir = os.path.abspath(os.path.dirname(__file__))
    os.environ["LEPHAREDIR"] = os.path.join(test_dir, "../data")
    os.environ["LEPHAREWORK"] = os.path.join(test_dir, "../tmp")

    config = lp.read_config(os.path.expandvars("$LEPHAREDIR/examples/COSMOS.para"))
    config.update(
        {
            "VERBOSE": "NO",
            "FILTER_LIST": FILTERS,
            "FILTER_CALIB": "0",
            "TRANS_TYPE": "1",
            "FILTER_FILE": f"filters_{name}",
            "GAL_SED": "$LEPHAREDIR/sed/GAL/COSMOS_SED/COSMOS_MOD.list",
            "GAL_LIB": f"LIB_{name}",
            "GAL_LIB_IN": f"LIB_{name}",
            "GAL_LIB_OUT": f"MAG_{name}",
            "ZPHOTLIB": f"MAG_{name}",
            "LIB_ASCII": "NO",
            "AUTO_ADAPT": "NO",
            "Z_STEP": z_step,
            "COSMOLOGY": f"{H0},{OM0},{L0}",
            "ZFIX": "YES",
            "Z_INTERP": "NO",
            "EB_V": "0.",
            "EM_LINES": "EMP_UV",
            "EM_DISPERSION": em_dispersion,
            "ADD_EMLINES": "0,100",
            "ADD_DUSTEM": "NO",
            "ERR_SCALE": "0.0",
            "ERR_FACTOR": "1.",
            "MAG_ABS": "0,0",
            "MAG_REF": "2",
            "MABS_METHOD": "0",
            "MABS_CONTEXT": "0",
        }
    )
    keymap = lp.all_types_to_keymap(config)
    lp.data_retrieval.get_auxiliary_data(
        keymap=keymap, additional_files=["sed/GAL/BETHERMIN12/BETHERMIN12_MOD.list"]
    )
    lp.prepare(keymap, star_config=None, gal_config={}, qso_config=None)
    return lp.PhotoZ(keymap)


def _fit_template(photz, index, zs):
    """Fit, at the redshift zs, a source with the exact colours of a template"""
    flux = np.array(photz.flux[index])
    # bands without any flux: tiny flux, compatible with 0
    err = np.full(flux.size, 0.01 * flux.max())
    src = lp.onesource(0, photz.gridz)
    src.readsource("0", list(flux), list(err), 0, zs, "")
    photz.prep_data(src)
    photz.fit(src, [0.0] * flux.size)
    photz.fit_uncertainties(src)
    photz.physical_parameters(src)
    return src


def _kcorr(photz, index):
    """k-correction of a template, from its magnitudes"""
    sed = photz.fullLib[index]
    sed_z0 = photz.fullLib[sed.index_z0]
    return np.array(sed.mag) - np.array(sed_z0.mag) - lp.cosmo(H0, OM0, L0).distMod(sed.red)


@pytest.mark.parametrize("side", [-1, 1])
def test_dropout_does_not_stop_interpolation(side):
    """A band without flux should not change the interpolation in other bands"""
    photz = _build_photoz("0.1,3.4,4.0", "1.", "dropout")

    # template without flux in u, at the best fit redshift and at its neighbour
    def is_dropout(i):
        mags = [np.array(photz.fullLib[j].mag) for j in (i, i + side)]
        return all(m[0] > 90 and np.all(m[1:] < 90) for m in mags)

    candidates = [i for i, sed in enumerate(photz.fullLib) if abs(sed.red - 3.7) < 1e-6 and is_dropout(i)]
    assert len(candidates) > 0

    for index in candidates:
        src = _fit_template(photz, index, 3.7 + side * 0.04)
        best = src.indmin[0]
        assert src.consiz == pytest.approx(3.7 + side * 0.04)
        if not is_dropout(best):
            continue
        expected = 0.6 * _kcorr(photz, best) + 0.4 * _kcorr(photz, best + side)
        np.testing.assert_allclose(src.kap[1:], expected[1:], atol=1e-6)
        # magnitude kept undefined in u
        assert src.magm[0] > 90


def test_no_extrapolation_from_another_template():
    """Below the redshift grid, the previous template in the library should not
    be used, even if it differs only by the emission line fraction"""
    photz = _build_photoz("0.1,0,1", "0.5,2.", "extrapol")
    rest_frame = [i for i, sed in enumerate(photz.fullLib) if sed.red == 0]
    nb_same_model = 0
    for index in rest_frame:
        # invalid spectroscopic redshift
        src = _fit_template(photz, index, -99.0)
        best = src.indmin[0]
        assert photz.fullLib[best].red == 0
        if best > 0 and photz.fullLib[best - 1].nummod == photz.fullLib[best].nummod:
            nb_same_model += 1
        # k-correction is null by definition for a rest-frame template
        np.testing.assert_allclose(src.kap, 0.0, atol=1e-6)
    # the case of interest has been tested
    assert nb_same_model > 0
