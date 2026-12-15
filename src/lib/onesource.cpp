/*

  05/05/2015
  Implementation of the functions of the onesource class

*/

#include "onesource.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>   // print output file
#include <iomanip>   // std::set precision, et al.
#include <iostream>  // print standard file
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#include "PDF.h"
#include "SED.h"
#include "globals.h"

using namespace std;

void onesource::readsource(const string& identifier, const vector<double> vals,
                           const vector<double> err_vals,
                           const long context = 0, const double z_spec = -99.9,
                           const string additional_input = " ") {
  spec = identifier;
  if (vals.size() != err_vals.size()) {
    throw invalid_argument("vals and err_vals do not have the same dimension");
  }
  ab = vals;
  sab = err_vals;
  zs = z_spec;
  cont = context;
  str_inp = additional_input;
}

/*
Set the priors on the redshift min-max, E(B-V) min-max, mass min-max, abs mag
min-max+filter
*/
void onesource::setPriors(const array<double, 2> magabsB,
                          const array<double, 2> magabsF) {
  // Prior on the abs mag range for galaxies
  priorLib[0] = magabsB[0];
  priorLib[1] = magabsF[0];

  // Prior on the abs mag range for AGN
  priorLib[2] = magabsB[1];
  priorLib[3] = magabsF[1];
}

/*
 DEFINE THE FILTERS WHICH SHOULD BE USED IN THE FIT
*/
void onesource::fltUsed(const long gbcont, const long contforb) {
  vector<int> bused;
  busnorma.clear();
  busul.clear();
  // Replace the context by the global context if defined
  if (gbcont >= 0) cont = gbcont;

  int nf = 0;
  nbul = 0;
  nbused = 0;
  // Loop over the photometry, ab and sab are guaranteed to be
  // of the same side, which is  equal to the number of considered filters.
  for (int k = 0; k < ab.size(); k++) {
    // Define if the band should be used based on the context
    if (cont <= 0) {
      // if context=0 or badly define, use all bands
      bused.push_back(1);
    } else {
      // define if the band should be used or not, based on the context
      bused.push_back(CHECK_CONTEXT_BIT(cont, k));
    }

    // reject band if forbiden context defined
    if (contforb > 0 && CHECK_CONTEXT_BIT(contforb, k) == 1) bused[k] = 0;

    // reject band if error and flux lower than 0
    if (sab[k] < 0 && ab[k] < 0) bused[k] = 0;

    // reject band if the flux or the error is undefined (NaN or inf), so that
    // the fit never has to handle them. Same treatment as error=0 below.
    if (!std::isfinite(ab[k]) || !std::isfinite(sab[k])) {
      bused[k] = 0;
      ab[k] = -99.9;
      sab[k] = -99.9;
    }

    // reject band if error=0. Not possible to include in the chi2
    // LCOV_EXCL_START
    if (sab[k] == 0) {
      bused[k] = 0;
      ab[k] = -99.9;
      sab[k] = -99.9;
    }
    // LCOV_EXCL_STOP

    // Initialise the mask used for normalisation at the same value than bused
    busnorma.push_back(bused[k]);
    // reject the band for the normalisation if upper-limit sab<0
    if (sab[k] < 0) busnorma[k] = 0;

    // Initialise the mask used to test upper-limits. No upper-limits first
    busul.push_back(0);
    // reject the band for the normalisation if upper-limit sab<0
    if (bused[k] == 1 && sab[k] < 0) busul[k] = 1;

    // Count the band which should be use in the fit and save the new context
    if (bused[k] == 1) {
      nbused++;
      new_cont += pow(2, k);
    }

    // Count the bands used in the normalisation
    if (busnorma[k] == 1) nf++;
    // Count the bands used as upper-limits
    if (busul[k] == 1) nbul++;
  }
  if (nf == 0 && verbose)
    cout << "WARNING: No scaling --> No z " << spec << endl;  // LCOV_EXCL_LINE
}

/*
 DEFINE THE FILTERS WHICH SHOULD BE USED IN THE FIR FIT
*/
// LCOV_EXCL_START
void onesource::fltUsedIR(const long fir_cont, const long fir_scale,
                          vector<flt> allFilters, const double fir_lmin) {
  busfir.clear();
  bscfir.clear();

  // Loop over the photometry, ab and sab are guaranteed to be
  // of the same side, which is  equal to the number of considered filters.
  for (int k = 0; k < ab.size(); k++) {
    // Define if the band should be used based on the context
    if (fir_cont <= 0) {
      // if context=0 or badly define, use all bands
      busfir.push_back(1);
    } else {
      // define if the band should be used or not, based on the context
      busfir.push_back(CHECK_CONTEXT_BIT(fir_cont, k));
    }

    // reject band if error and flux lower than 0
    if (sab[k] < 0 && ab[k] < 0) busfir[k] = 0;

    // reject the band below the define FIR minimum wavelength
    if (allFilters[k].lmean / (1 + consiz) < fir_lmin) busfir[k] = 0;

    // Bands used for the scaling
    bscfir.push_back(busfir[k]);  // same for scaling as the fit
    if (busfir[k] == 1 && fir_scale > 0)
      bscfir[k] = (CHECK_CONTEXT_BIT(fir_scale, k));
  }
}
// LCOV_EXCL_STOP

/*
 CONVERT THE MAG INTO FLUX IF NECESSARY
*/
// LCOV_EXCL_START
void onesource::convertFlux(const string& catmag,
                            const vector<flt> allFilters) {
  size_t imagm = allFilters.size();
  // If both magnitude and error are negative, flux/err are invalid
  // It is possible to have a negative error for upper-limits
  for (size_t k = 0; k < allFilters.size(); k++) {
    if (ab[k] < 0 && sab[k] < 0) {
      ab[k] = INVALID_FLUX;
      sab[k] = INVALID_FLUX;
    }
  }

  // #pragma GCC ivdep forces the compiler to not check for aliasing, as it
  // cannot determine that there is none here
  if (catmag[0] == 'V') {  // Vega magnitudes
#pragma GCC ivdep
    for (size_t k = 0; k < allFilters.size(); k++) {
      if (ab[k] != INVALID_FLUX) ab[k] = mag2flux(ab[k], allFilters[k].ab);
    }
  } else {
#pragma GCC ivdep
    for (size_t k = 0; k < imagm; k++) {
      if (ab[k] != INVALID_FLUX) ab[k] = mag2flux(ab[k]);  // AB magnitudes
    }
  }
  // convert error from mag to flux
#pragma GCC ivdep
  for (size_t k = 0; k < imagm; k++) {
    if (ab[k] != INVALID_FLUX) sab[k] = ab[k] * sab[k] / 1.086;
  }
  return;
}
// LCOV_EXCL_STOP

/*
 CONVERT THE FLUX INTO MAG
*/
void onesource::convertMag() {
  mab.clear();
  msab.clear();

  // Loop over each filter
  for (size_t k = 0; k < ab.size(); k++) {
    // Case with everything positive
    if (ab[k] > 0 && sab[k] >= 0) {
      msab.push_back(1.086 * sab[k] / ab[k]);  // Error on the mag
      mab.push_back(flux2mag(ab[k]));          // AB magnitudes

      // Case with an upper-limit
    } else if (ab[k] > 0 && sab[k] < 0) {
      msab.push_back(-1);              // Error on the mag
      mab.push_back(flux2mag(ab[k]));  // AB magnitudes

      // case with negative flux
    } else {
      msab.push_back(HIGH_MAG);  // Error on the mag
      mab.push_back(HIGH_MAG);   // AB magnitudes
    }
  }

  return;
}

/*
 KEEP ORIGINAL MAGNITUDE
*/
void onesource::keepOri() {
  ab_ori = ab;
  sab_ori = sab;
  mab_ori = mab;
  return;
}

/*
 MODIFY THE OBSERVED MAGNITUDES WITH THE VALUE A0
*/
void onesource::adapt_mag(const vector<double>& a0) {
  double corr;
  // Loop over each filter
  for (size_t k = 0; k < ab.size(); k++) {
    // Define the correction to be applied to the observed magnitudes (same
    // convention as before)
    corr = a0[k];
    // Observed magnitudes and flux with the correction
    // apply the offset a0, in mag. Offset of +2.5 mag multiplies the flux by 10
    // Convention inverted: it's like applying the offset to the model (or to
    // the data but sign inverted)
    if (ab_ori[k] > 0 || sab_ori[k] > 0) {
      ab[k] = ab_ori[k] * pow(10., 0.4 * corr);
      sab[k] = sab_ori[k] * pow(10., 0.4 * corr);
    }
    if (ab[k] > 0)
      mab[k] = flux2mag(ab[k]);
    else
      mab[k] = HIGH_MAG;
  }
  return;
}

/*
 Apply the MW dust correction with a classic method (no model dependency)
 to the observed flux, error
*/
void onesource::correct_classic_mw(const vector<double>& Alamb_corr,
                                   const double mw_global_ebv) {
  // Initialise by the individual MW EBV if positive
  double ebv = this->mw_ebv > 0 ? this->mw_ebv : 0.;
  // Replace by the global ebv when exist.
  // So, the global EBV overwrite all others
  ebv = mw_global_ebv >= 0 ? mw_global_ebv : ebv;
  // Don't do anything if ebv=0
  if (ebv == 0.) return;

  // Loop over each filter
  for (size_t k = 0; k < ab.size(); k++) {
    // Define the MW dust correction
    double corr = pow(10., 0.4 * Alamb_corr[k] * ebv);
    // Apply the correction to the flux and associated error
    ab[k] *= corr;
    // note: corr>0 so if sab negative, it stays so.
    sab[k] *= corr;
  }

  // change also the associated magnitudes
  this->convertMag();

  return;
}

/*
 Apply the MW dust correction with the galametz method (model dependency)
 to the observed flux, error
*/
void onesource::correct_galametz_mw(const vector<vector<double>>& reddening) {
  if (indmin[0] < 0 || this->mw_ebv <= 0) return;

  // Take the reddening at the template position which minimize chi2
  vector<double> sed_reddening_correction = reddening[indmin[0]];

  // Loop over each filter
  for (size_t k = 0; k < ab.size(); k++) {
    // Define the correction to be applied to the observed fluxes
    double corr = pow(10., 0.4 * sed_reddening_correction[k] * this->mw_ebv);
    ab[k] = ab[k] * corr;
    sab[k] *= corr;
  }

  // change also the associated magnitudes
  this->convertMag();

  return;
}

/*
 SUBSTRACT THE STELLAR COMPONENT TO THE FIR OBSERVED FLUXES
*/
void onesource::subtract_stellar_component(const bool substar,
                                           vector<flt> allFilters) {
  double fluxMod;

  // Initalize with the observed fluxes and uncertainties
  for (size_t k = 0; k < ab.size(); k++) {
    abIR.push_back(ab[k]);
    sabIR.push_back(sab[k]);
  }

  // If the option to remove the stellar component is yes
  if (substar) {
    // Loop over each filter
    for (size_t k = 0; k < ab.size(); k++) {
      // Substract the predicted flux to the observed ones, only for
      // lambda_rf<250000 angstrom. Stellar continuum don't contribute
      // at larger wavelength
      if (busfir[k] == 1 && magm[k] > 0 && ab[k] > 0 &&
          allFilters[k].lmean / (1 + consiz) < 250000.) {
        fluxMod = mag2flux(magm[k]);

        // Check that the observed flux is larger than the predicted one
        if (((ab[k] - fluxMod) >= 0) && sab[k] > 0) {
          abIR[k] = ab[k] - fluxMod;
          sabIR[k] = sqrt(pow(sab[k], 2.) + pow(fluxMod, 2.));
        } else if (((ab[k] - fluxMod) < 0) && sab[k] > 0) {
          abIR[k] = sab[k];
          sabIR[k] = sqrt(pow(sab[k], 2.) + pow(fluxMod, 2.));
        } else {
          busfir[k] = 0;
          bscfir[k] = 0;
        }
      }
    }
  }

  return;
}

/*
 RESCALE THE UNCERTAINTIES IN FLUX
*/
void onesource::rescale_flux_errors(const vector<double> min_err,
                                    const vector<double> fac_err) {
  size_t imagm = ab.size();
  // check if the number of filters in min_err corresponds to the expected one
  if ((size_t)imagm == min_err.size() || min_err.size() == 1) {
    for (size_t k = 0; k < imagm; k++) {
      if (sab[k] >= 0 && ab[k] != 0.) {
        sab[k] = 1.086 * sab[k] / ab[k];
        if (min_err.size() > 1) {
          sab[k] = sqrt(sab[k] * sab[k] + min_err[k] * min_err[k]);
        } else {
          sab[k] = sqrt(sab[k] * sab[k] + min_err[0] * min_err[0]);
        }
        // Put abs(ab[k]) if negative flux
        sab[k] = abs(ab[k]) * sab[k] / 1.086;
      }
    }
  } else {
    cout << " Can not add error in quadrature: dimension of min_err " << imagm
         << " " << min_err.size() << endl;
  }

  // multiply all the errors in flux by a common factor
  // check if the number of filters in fac_err corresponds to the expected one
  if ((size_t)imagm == fac_err.size() || fac_err.size() == 1) {
    for (size_t k = 0; k < imagm; k++) {
      if (fac_err.size() > 1) {
        if (sab[k] > 0) sab[k] = sab[k] * fac_err[k];
      } else {
        if (sab[k] > 0) sab[k] = sab[k] * fac_err[0];
      }
    }
  } else {
    cout << " Can not add error in quadrature: dimension of fac_err " << imagm
         << " " << fac_err.size() << endl;
  }

  return;
}

/*
 redden the modeled fluxes according to the galactic E(B-V) value
 of the considered galaxy, and the SED
*/
vector<vector<double>> onesource::redden_flux(
    const vector<vector<double>>& flux,
    const vector<vector<double>>& reddening) const {
  vector<vector<double>> out;
  redden_flux_into(flux, reddening, out);
  return out;
}

/*
 In-place variant: the result is written into `out`, whose storage is reused
 when it already has the right shape. This avoids allocating and freeing one
 std::vector per template for every object. Results are identical to the
 allocating variant.
*/
void onesource::redden_flux_into(const vector<vector<double>>& flux,
                                 const vector<vector<double>>& reddening,
                                 vector<vector<double>>& out) const {
  const size_t nRows = flux.size();
  const size_t nCols = flux.empty() ? 0 : flux[0].size();

  if (out.size() != nRows) out.resize(nRows);
  // Do the correction only when MW E(B-V) is positive
  const bool apply = this->mw_ebv > 0;

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (size_t i = 0; i < nRows; ++i) {
    if (out[i].size() != nCols) out[i].resize(nCols);
    const double* f = flux[i].data();
    const double* r = reddening[i].data();
    double* o = out[i].data();
    if (apply) {
      for (size_t k = 0; k < nCols; ++k) {
        // Divide to redden times to deredden
        o[k] = f[k] / pow(10.0, r[k] * this->mw_ebv * 0.4);
      }
    } else {
      for (size_t k = 0; k < nCols; ++k) o[k] = f[k];
    }
  }
}

/*
 Principal function of the code with the fitting procedure
 */
void onesource::fit(SEDlight& lightLib, const vector<vector<double>>& flux,
                    const vector<size_t>& va, const array<int, 2>& bp,
                    const bool restrict) {
  int number_threads = 1, thread_id = 0;
  size_t imagm = ab.size();

  // Reinitialise the chi2 for each library because the fit could be run several
  // times on the same source
  for (int k = 0; k < 3; k++) chimin[k] = HIGH_CHI2;

    // Do a local minimisation per thread (store chi2 and index)
    // Catch first the number of threads
#ifdef _OPENMP
  number_threads = omp_get_max_threads();
#endif
  vector<vector<double>> chi2_vals(number_threads,
                                   vector<double>(3, HIGH_CHI2));
  vector<vector<int>> chi2_idx(number_threads, vector<int>(3, -1));

  // Compute some quantities linked to ab and sab to save computational time in
  // the fit. invsab = busnorma / sab busnorma here ensures that all the
  // precomputed values will be 0 if busnorma=0 (aka not to be used in fit)
  vector<double> s2nSq(imagm, 0.0), invsab(imagm, 0.0), invsabSq(imagm, 0.0),
      abinvsabSq(imagm, 0.0);
  for (size_t i = 0; i < imagm; i++) {
    invsab[i] = busnorma[i] * 1.0 / sab[i];
  }
  for (size_t i = 0; i < imagm; i++) {
    invsabSq[i] = invsab[i] * invsab[i];
    s2nSq[i] = ab[i] * invsab[i] * ab[i] * invsab[i];
  }
  for (size_t i = 0; i < imagm; i++) {
    abinvsabSq[i] = ab[i] * invsabSq[i];
  }

  // Already check the priors
  bool mabsGALprior = (priorLib[0] < 0 && priorLib[1] < 0);
  bool mabsAGNprior = (priorLib[2] < 0 && priorLib[3] < 0);
  // Log-free form of the absolute-magnitude rejection. With
  // abs_mag = mag0 - 2.5*log10(dm) and dm > 0:
  //   abs_mag <= lo  <=>  dm >= 10^(0.4*mag0) * 10^(-0.4*lo)
  //   abs_mag >= hi  <=>  dm <= 10^(0.4*mag0) * 10^(-0.4*hi)
  // 10^(0.4*mag0) is precomputed per template (SEDlight::smag0), the four
  // factors below once per call. Entries [0]/[1]: galaxies, [2]/[3]: AGN.
  const double mabs_lo_gal = std::pow(10., -0.4 * priorLib[0]);
  const double mabs_hi_gal = std::pow(10., -0.4 * priorLib[1]);
  const double mabs_lo_agn = std::pow(10., -0.4 * priorLib[2]);
  const double mabs_hi_agn = std::pow(10., -0.4 * priorLib[3]);
  // Source-dependent part of the N(z) prior, computed once for all templates
  const bool use_nzprior = bp[0] >= 0;
  const NzPriorSetup nzp = use_nzprior ? nzprior_setup(bp) : NzPriorSetup();
  // Per-template prior weights set from Python, as a chi2 penalty. Null when
  // the prior is off, so the only cost then is one predictable branch.
  const double* chi2prior =
      lightLib.chi2prior.empty() ? nullptr : lightLib.chi2prior.data();

#ifdef _OPENMP
  // double start = omp_get_wtime();
#pragma omp parallel shared(lightLib)                                     \
    firstprivate(s2nSq, invsab, invsabSq, abinvsabSq, imagm, nbul, busul, \
                     priorLib, number_threads, thread_id)
  {
    // Catch the name of the local thread in the parrallelisation
    thread_id = omp_get_thread_num();
#endif

    // Compute normalisation and chi2
#pragma omp for schedule(static)
    for (size_t v = 0; v < va.size(); v++) {
      // index to be considered because of ZFIX=YES
      size_t i = va[v];

      // Measurement of scaling factor dm only with (fobs>flim), dchi2/ddm = 0
      // In the same pass, accumulate sum (ab/sab)^2 over the bands used for
      // this template, so that chi2 can be derived without a second loop:
      //   chi2 = sum (ab/sab - dm*flux/sab)^2
      //        = s2nsum - 2*dm*avmago + dm^2*avmagt
      double avmago = 0., avmagt = 0., s2nsum = 0.;
      double dmloc = -999.;
      for (size_t k = 0; k < imagm; k++) {
        // Not use negative  predicted flux (restrict RF lambda range): the
        // band is then dropped from both the normalisation and the chi2
        const bool use = !(flux[i][k] < 0 && restrict);
        const double fluxin = use ? flux[i][k] : 0.;

        avmago += fluxin * abinvsabSq[k];
        avmagt += fluxin * fluxin * invsabSq[k];
        s2nsum += use ? s2nSq[k] : 0.;
      }
      // Normalisation
      if (avmagt > 0) dmloc = avmago / avmagt;

      // Measurement of chi^2. A slightly negative value can only come from
      // round-off when the model fits the data exactly: set it to 0. A NaN
      // fails the test and is kept (std::max(0., NaN) would return 0).
      double chi2loc = s2nsum + dmloc * (dmloc * avmagt - 2. * avmago);
      if (chi2loc < 0.) chi2loc = 0.;

      // Upper-limits. Check first if some bands have upper-limits, before
      // applying the condition
      if (nbul > 0) {
        for (size_t k = 0; k < imagm; k++) {
          if ((dmloc * busul[k] * flux[i][k]) > ab[k] && busnorma[k] == 1)
            chi2loc = HIGH_CHI2;
        }
      }

      // Model rejection based on prior
      double reds = lightLib.red[i];
      int libtype = lightLib.nlib[i];
      // Abs mag rejection
      // Abs Magnitude from model @ z=0 for rejection for galaxies and AGN
      if ((mabsGALprior && libtype == 0) || (mabsAGNprior && libtype == 1)) {
        // Absolute magnitude in the babs filter, renormalized by the scaling
        // (the z=0 convention is already included in mag0), tested without
        // log10. dm == 0 is rejected (abs_mag = +inf); dm < 0, NaN or the
        // "no normalisation" flag -999 give a NaN abs_mag and were never
        // rejected: the dm >= 0 guard preserves that.
        if (dmloc >= 0) {
          const double s0 = lightLib.smag0[i];
          if (libtype == 0) {
            if (dmloc >= s0 * mabs_lo_gal || dmloc <= s0 * mabs_hi_gal)
              chi2loc = HIGH_CHI2;
          } else {
            if (dmloc >= s0 * mabs_lo_agn || dmloc <= s0 * mabs_hi_agn)
              chi2loc = HIGH_CHI2;
          }
        }
      }
      // Prior N(z)
      if (use_nzprior && libtype == 0) {
        double pweight =
            nzprior_eval(nzp, lightLib.luv[i], lightLib.lnir[i], reds);
        chi2loc = chi2loc - 2. * log(pweight);
      }
      // Prior weights. Skipped for rejected templates, so that a weight > 1
      // (negative penalty) cannot bring them back below HIGH_CHI2.
      if (chi2prior && chi2loc < HIGH_CHI2) chi2loc += chi2prior[i];

      // keep track of the minimum chi2 for each object type, over the threads
      if (chi2loc < HIGH_CHI2) {
        object_type type = lightLib.nlib[i];
        if (chi2_vals[thread_id][type] > chi2loc) {
          chi2_vals[thread_id][type] = chi2loc;
          chi2_idx[thread_id][type] = lightLib.index[i];
        }
      }

      // Write the chi2
      lightLib.chi2[i] = chi2loc;
      lightLib.dm[i] = dmloc;
    }

#ifdef _OPENMP
  }
  // double end = omp_get_wtime();
  // cout << endl << "Times to run the OpenMP fit in sec: " <<  end-start
  // <<endl;
#endif

  // Find the minimum chi2 for each redshift step by collapsing the threads
  // for the 3 types (0 gal, 1 AGN, 2 stars)
  for (int k = 0; k < 3; k++) {
    for (int j = 0; j < number_threads; j++) {
      // Minimum over the full redshift range for the galaxies
      if (chimin[k] > chi2_vals[j][k]) {
        chimin[k] = chi2_vals[j][k];
        indmin[k] = chi2_idx[j][k];
      }
    }
  }

  // Store the minimum redshift, dm, model for each type
  for (int k = 0; k < 3; k++) {
    if (indmin[k] >= 0) {
      zmin[k] = lightLib.red[indmin[k]];
      dmmin[k] = lightLib.dm[indmin[k]];
      imasmin[k] = lightLib.nummod[indmin[k]];
    }
  }

  return;
}

void onesource::compute_best_fit_physical_quantities(vector<SED*>& fulllib) {
  // Best fit values for GAL physical parameters
  if (indmin[0] >= 0 && dmmin[0] > 0) {
    auto best_gal_sed = fulllib[indmin[0]];
    double tmp1 = dmmin[0];
    double tmp2 = tmp1 / Lsol;
    // Be sure that the mass is defined
    if (best_gal_sed->mass > 0) {
      results["MASS_BEST"] = LOG10D(best_gal_sed->mass * tmp1);
      results["SFR_BEST"] = LOG10D(best_gal_sed->sfr * tmp1);
      results["SSFR_BEST"] = LOG10D(best_gal_sed->sfr / best_gal_sed->mass);
      results["LDUST_BEST"] = best_gal_sed->ltir + LOG10D(tmp1);
    }
    double age = best_gal_sed->age;
    results["AGE_BEST"] = (age != INVALID_PHYS) ? LOG10D(age) : INVALID_PHYS;
    results["EBV_BEST"] = best_gal_sed->ebv;
    // Add +1 to have the first dust attenuation curve starting at 1 in the
    // output
    results["EXTLAW_BEST"] = best_gal_sed->extlawId + 1;
    results["LUM_NUV_BEST"] =
        best_gal_sed->luv + LOG10D(3.e18 * 400 / pow(2300, 2) * tmp2);
    results["LUM_R_BEST"] =
        best_gal_sed->lopt + LOG10D(3.e18 * 1000 / pow(6000, 2) * tmp2);
    results["LUM_K_BEST"] =
        best_gal_sed->lnir + LOG10D(3.e18 * 2000 / pow(22000, 2) * tmp2);
  }
  return;
}

/*
  Use prior info on N(z) as a function of magnitude (Iband) and of the type.
  The part depending only on the source is computed in nzprior_setup(), once
  per fit; the part depending on the template in nzprior_eval().
*/
namespace {
// Parameters of P(z|T,m0) for the 4 types (E/S0, Sbc, Scd, Irr)
constexpr double nz_zot[4] = {0.45181, 0.16560, 0.21072, 0.20418};
constexpr double nz_kt[4] = {0.13677, 0.12983, 0.14008, 0.13773};
constexpr double nz_alpt0[4] = {3.33078, 1.42815, 1.58310, 1.34500};
// Normalisation of the probability function
// pcal=exp(gammln(1.0/alpt0(mod)+1.0))
constexpr double nz_pcal0[4] = {0.89744, 0.90868, 0.89747, 0.91760};
// P(T|m0)
constexpr double nz_ktf[4] = {0.47165, 0.30663, 0.12715, -0.34437};
constexpr double nz_ft[4] = {0.43199, 0.07995, 0.31162, 0.21220};
}  // namespace

onesource::NzPriorSetup onesource::nzprior_setup(const array<int, 2> bp) const {
  NzPriorSetup s;
  // Apparent magnitude in i band, if possible
  if (busnorma[bp[0]] == 1) {
    s.mi = flux2mag(ab[bp[0]]);
  } else if (busnorma[bp[1]] == 1) {
    s.mi = flux2mag(ab[bp[1]]);
  } else {
    return s;
  }
  s.has_mi = true;

  // Quantities only needed when the prior is actually computed (I >= 20)
  if (s.mi >= 20.) {
    for (int mod = 0; mod < 4; mod++) {
      s.zmax[mod] = nz_zot[mod] + nz_kt[mod] * (s.mi - 20);
      s.rapp[mod] = nz_ft[mod] * exp(-nz_ktf[mod] * (s.mi - 20.0));
      s.pcal[mod] =
          pow(s.zmax[mod], nz_alpt0[mod] + 1) / nz_alpt0[mod] * nz_pcal0[mod];
    }
    // Ratio for each type
    s.rappSum = nz_ft[0] * exp(-nz_ktf[0] * (s.mi - 20.0)) +
                nz_ft[1] * exp(-nz_ktf[1] * (s.mi - 20.0)) +
                nz_ft[2] * exp(-nz_ktf[2] * (s.mi - 20.0)) +
                nz_ft[3] * exp(-nz_ktf[3] * (s.mi - 20.0));
  }
  return s;
}

double onesource::nzprior_eval(const NzPriorSetup& s, const double luv,
                               const double lnir, const double reds) {
  if (!s.has_mi) return 1.;

  // Bright case I<20, no solution above 1, don't compute the prior
  if (s.mi < 20.) return reds > 1 ? 0. : 1.;
  // Bright case I<22, no solution above 2, but compute the prior
  if (s.mi < 22. && reds > 2) return 0.;

  // Define the NUV-R rest-frame color corrected for dust-extinction
  const double nuvk = -2.5 * (luv - lnir);

  // Select the type: 0 E/S0, 1 Sbc, 2 Scd, 3 Irr
  // (colors of the PHOTO_230506 El/Sbc/Scd templates)
  int mod;
  if (nuvk > 4.25)
    mod = 0;
  else if (nuvk > 3.19 && nuvk < 4.25)
    mod = 1;
  else if (nuvk > 1.9 && nuvk < 3.19)
    mod = 2;
  else
    mod = 3;

  // P(z|T,m0)
  const double alpt0 = nz_alpt0[mod];
  const double pz = pow(reds, alpt0) * exp(-pow((reds / s.zmax[mod]), alpt0));

  // Final value
  return pz / s.pcal[mod] * s.rapp[mod] / s.rappSum;
}

double onesource::nzprior(const double luv, const double lnir,
                          const double reds, const array<int, 2> bp) {
  return nzprior_eval(nzprior_setup(bp), luv, lnir, reds);
}

/*
 Check for discrepant band
 Test if some bands can be removed to improve the chi2, as long as the chi2
 remains above a threshold Done over all libraries
*/
void onesource::rm_discrepant(SEDlight& lightLib,
                              const vector<vector<double>>& flux,
                              const vector<size_t>& va, const array<int, 2> bp,
                              double thresholdChi2, const bool restrict) {
  size_t imagm = busnorma.size();
  double newmin, improvedChi2;
  // Start with the best chi2 among the libraries
  improvedChi2 = min({chimin[0], chimin[1], chimin[2]});
  double oldchi2 = improvedChi2;

  // Number of bands removed
  int nbRemoved = 0;
  // As long as the chi2 is above the treshold, and that the code didn't remove
  // more than 3 bands
  while (improvedChi2 > thresholdChi2 && nbRemoved < 2) {
    int flDis = -99;
    // Remove every bands one by one
    for (size_t k = 0; k < imagm; k++) {
      if (busnorma[k] == 1) {
        // Turn the filt off and redo the fit
        busnorma[k] = 0;
        this->fit(lightLib, flux, va, bp, restrict);
        newmin = min({chimin[0], chimin[1], chimin[2]});
        // if the chi2 has been improved, keep the best chi2, and keep the
        // disable band index
        if (improvedChi2 > newmin) {
          improvedChi2 = newmin;
          flDis = k;
        }
        busnorma[k] = 1;  // Turn the filt back on
      }
    }
    if (flDis >= 0) {
      // redo the fit without the disable band
      busnorma[flDis] = 0;
      this->fit(lightLib, flux, va, bp, restrict);
      newmin = min({chimin[0], chimin[1], chimin[2]});
      // One band has been removed in the fit
      nbused--;
      cout << "Source " << spec << " // Band " << (flDis + 1)
           << " removed to improve the chi2, with old and new chi2 " << oldchi2
           << " " << newmin << endl;
      nbRemoved++;
    } else
      break;
  }
  return;
}

/*
 Compute the chi2 for the IR library
*/
void onesource::fitIR(vector<SED*>& fulllibIR,
                      const vector<vector<double>>& fluxIR,
                      const vector<size_t>& va, const string fit_frsc,
                      cosmo lcdm) {
  int number_threads = 1, thread_id = 0;
// Do a local minimisation per thread (store chi2 and index)
// Catch first the number of threads
#ifdef _OPENMP
  number_threads = omp_get_max_threads();
#endif
  vector<double> locChi2(number_threads, HIGH_CHI2);
  vector<int> locInd(number_threads, -1);

  // Quantities identical for all templates: the distance modulus of the
  // source
  const double distmod_obs = lcdm.distMod(consiz);
  // the number of bands used for the scaling
  const int nbuscaIR = accumulate(bscfir.begin(), bscfir.end(), 0);
  // the number of bands used for the fit
  const int nbusIR = accumulate(busfir.begin(), busfir.end(), 0);

  // Compute some quantities linked to ab and sab to save computational time in
  // the fit. No need to do it every step
  vector<double> s2n, invsab, invsabSq, abinvsabSq;
  for (int k = 0; k < abIR.size(); k++) {
    s2n.push_back(abIR[k] / sabIR[k]);
    invsab.push_back(1. / sabIR[k]);
    invsabSq.push_back(1. / sabIR[k] / sabIR[k]);
    abinvsabSq.push_back(abIR[k] / sabIR[k] / sabIR[k]);
  }

// parrallellize over each SED
#ifdef _OPENMP
// double start = omp_get_wtime();
#pragma omp parallel firstprivate(lcdm, thread_id) shared(fulllibIR)
  {
    // Catch the name of the local thread in the parrallelisation
    thread_id = omp_get_thread_num();
#endif
    // distMod(z) is a numerical integral: evaluate it once per distinct
    // redshift of the templates rather than once per template
    std::unordered_map<double, double> distmod_of_z;

#pragma omp for schedule(static)
    for (size_t v = 0; v < va.size(); v++) {
      size_t i = va[v];
      SED* sed = fulllibIR[i];
      auto dm_it = distmod_of_z.find(sed->red);
      if (dm_it == distmod_of_z.end())
        dm_it = distmod_of_z.emplace(sed->red, lcdm.distMod(sed->red)).first;
      const double dmcor = pow(10., (0.4 * (dm_it->second - distmod_obs)));

      // normalization
      // Measurement of scaling factor dm only with (fobs>flim), dchi2/ddm = 0
      double avmago = 0.0, avmagt = 0.0, dmloc = -99.0;
      const auto& fluxes = fluxIR[i];
      for (int k = 0; k < fluxes.size(); k++) {
        double fluxin = fluxes[k];
        avmago += fluxin * dmcor * bscfir[k] * abinvsabSq[k];
        avmagt += fluxin * fluxin * dmcor * dmcor * bscfir[k] * invsabSq[k];
      }
      // Check that the normalisation should be computed (the scaling
      // should be free)
      if (nbuscaIR < 1) {
        if (verbose)
          cout << "WARNING: No scaling in IR " << spec << " " << nbusIR << " "
               << endl;
      } else {
        dmloc = avmago / avmagt;
      }
      // If one band or no free scale, use directly the scaling from the
      // template to find the best fit template
      double dmEff = dmloc;
      if (nbuscaIR <= 1 || fit_frsc[0] == 'n' || fit_frsc[0] == 'N')
        dmEff = 1.0;

      double chi2loc = 0;
      // Measurement of chi^2
      if (nbusIR > 0) {
        for (int k = 0; k < fluxes.size(); k++) {
          double inter = (s2n[k] - (dmEff * fluxes[k] * dmcor * invsab[k]));
          chi2loc += busfir[k] * inter * inter;
        }
      } else {
        // no bands available in FIR
        chi2loc = HIGH_CHI2;
      }
      // keep track of the minimum chi2 for each object type, over the threads
      if (locChi2[thread_id] > chi2loc) {
        locChi2[thread_id] = chi2loc;
        locInd[thread_id] = sed->index;
      }

      // Associate results to the SED
      sed->dm = dmEff;
      sed->chi2 = chi2loc;
    }

#ifdef _OPENMP
  }
// double end = omp_get_wtime();
// cout << endl << "Times to run the OpenMP code in sec: " <<  end-start <<endl;
#endif

  // Find the minimum chi2 and corresponding index
  for (int j = 0; j < number_threads; j++) {
    if (chiminIR > locChi2[j]) {
      chiminIR = locChi2[j];
      indminIR = locInd[j];
    }
  }

  if (indminIR >= 0) {
    zminIR = fulllibIR[indminIR]->red;
    dmminIR = fulllibIR[indminIR]->dm;
    imasminIR = fulllibIR[indminIR]->nummod;
    results["LUM_TIR_BEST"] = fulllibIR[indminIR]->ltir + log10(dmminIR);
  }

  return;
}

/*
 Generate PDF marginalized over several parameters
 based on the chi2 stored in the SED class
*/
void onesource::generatePDF(SEDlight& lightLib, const vector<size_t>& va,
                            const bool colAnalysis, const bool zfix) {
  // dimension of the redshift grid for the PDF
  int dimzg = pdfmap[9].size();
  // catch first the number of threads
  int number_threads = 1, thread_id = 0;
#ifdef _OPENMP
  number_threads = omp_get_max_threads();
#endif
  // Do a local minimisation per thread (store chi2 and index) dim 1: type, dim
  // 2: thread, 3: index of the redshift grid
  vector<vector<vector<double>>> locChi2(
      number_threads,
      vector<vector<double>>(3, vector<double>(dimzg, HIGH_CHI2)));
  vector<vector<vector<int>>> locInd(
      number_threads, vector<vector<int>>(3, vector<int>(dimzg, -1)));

  // to create the marginalized PDF
  int pos = 0;
  double col1 = -999., col2 = -999.;
  SED* rfSED;
  double prob;
  // need to convert into 1 dimension array for openMP reduction
  // 0:["MASS"] / 1:["SFR"] / 2:["SSFR"] / 3:["LDUST"] / 4:["LIR"] / 5:["AGE"] /
  // 6:["COL1"] / 7:["COL2"] / 8:["MREF"]/ 9:["MIN_ZG"] / 10:["MIN_ZQ"] /
  // 11:["BAY_ZG"] / 12:["BAY_ZQ"]
  vector<double> PDFzloc(pdfmap[11].size(), 0.0);
  vector<double> PDFzqloc(pdfmap[12].size(), 0.0);
  vector<double> PDFmassloc(pdfmap[0].size(), 0.0);
  vector<double> PDFSFRloc(pdfmap[1].size(), 0.0);
  vector<double> PDFsSFRloc(pdfmap[2].size(), 0.0);
  vector<double> PDFAgeloc(pdfmap[5].size(), 0.0);
  vector<double> PDFLdustloc(pdfmap[3].size(), 0.0);
  vector<double> PDFcol1loc(pdfmap[6].size(), 0.0);
  vector<double> PDFcol2loc(pdfmap[7].size(), 0.0);
  vector<double> PDFmrefloc(pdfmap[8].size(), 0.0);

  // Prepare direct references for all variables stored inside slow containers
  auto& pdfmass = pdfmap[0];
  auto& pdfsfr = pdfmap[1];
  auto& pdfssfr = pdfmap[2];
  auto& pdfldust = pdfmap[3];
  auto& pdfage = pdfmap[5];
  auto& pdfcol1 = pdfmap[6];
  auto& pdfcol2 = pdfmap[7];
  auto& pdfmref = pdfmap[8];
  auto& pdfminzg = pdfmap[9];
  auto& pdfminzq = pdfmap[10];
  auto& pdfbayzg = pdfmap[11];
  auto& pdfbayzq = pdfmap[12];

  // parrallellize over each SED
#ifdef _OPENMP
  // double start = omp_get_wtime();
#pragma omp parallel private(pos, col1, col2, rfSED, prob) firstprivate( \
        thread_id, dimzg, number_threads) shared(locChi2, locInd, lightLib)
  {
// We need to define the vector reduction we want, which is elementwise addition
#pragma omp declare reduction(                                  \
        vec_double_plus : std::vector<double> : std::transform( \
                omp_out.begin(), omp_out.end(), omp_in.begin(), \
                    omp_out.begin(), std::plus<double>()))      \
    initializer(omp_priv = omp_orig)

    // Catch the name of the local thread in the parallelisation
    thread_id = omp_get_thread_num();
#pragma omp for schedule(static, 10000)                                       \
    reduction(vec_double_plus : PDFzloc, PDFzqloc, PDFmassloc, PDFSFRloc,     \
                  PDFsSFRloc, PDFAgeloc, PDFLdustloc, PDFcol1loc, PDFcol2loc, \
                  PDFmrefloc) nowait
#endif
    // Loop over all SEDs, which is parallelized
    for (size_t i = 0; i < va.size(); i++) {
      size_t il = va[i];
      // Check that the model has a defined probability
      if (lightLib.chi2[il] < HIGH_CHI2) {
        object_type nlibloc = lightLib.nlib[il];

        // Marginalization for the galaxies
        if (nlibloc == object_type::GAL) {
          // probability exp(-chi2/2), but multiplied by a common factor
          // exp(-chi2_min/2) for the same object Since the the PDF is
          // normalized later, this factor vanishes. It allows to compute
          // probabities with chi2>>1000 (not feasible with double type)
          prob = exp(-0.5 * (lightLib.chi2[il] - chimin[0]));
          // photo-z PDF of galaxies
          // Sum the proba to marginalize
          pos = pdfbayzg.index(lightLib.red[il]);
          PDFzloc[pos] += prob;

          // If able to determine a normalisation and get a the mass (assume
          // that the other are feasible in this case)
          double lgdmloc = LOG10D(lightLib.dm[il]);
          double lgmassloc = lightLib.lgmass[il];
          if (lgdmloc > -100 && lgmassloc > -100) {
            // 0:["MASS"] / 1:["SFR"] / 2:["SSFR"] / 3:["LDUST"] / 4:["LIR"] /
            // 5:["AGE"] / 6:["COL1"] / 7:["COL2"] / 8:["MREF"]/ 9:["MIN_ZG"] /
            // 10:["MIN_ZQ"] / 11:["BAY_ZG"] / 12:["BAY_ZQ"] stellar mass PDF of
            // galaxies
            pos = pdfmass.index(lgdmloc + lgmassloc);
            PDFmassloc[pos] += prob;

            // SFR PDF of galaxies
            pos = pdfsfr.index(lightLib.lgsfr[il] + lgdmloc);
            PDFSFRloc[pos] += prob;

            // sSFR PDF of galaxies
            pos = pdfssfr.index(lightLib.lgssfr[il]);
            PDFsSFRloc[pos] += prob;

            // Age PDF of galaxies
            pos = pdfage.index(lightLib.lgage[il]);
            PDFAgeloc[pos] += prob;

            // Ldust PDF of galaxies, ltir already in log
            if (lightLib.ltir[il] >= 0) {
              pos = pdfldust.index(lightLib.ltir[il] + lgdmloc);
              PDFLdustloc[pos] += prob;
            }
          }

          // Only if we need an analysis of the colors
          if (colAnalysis) {
            // First rest-frame color
            col1 = lightLib.colRF[il][0];
            pos = pdfcol1.index(col1);
            PDFcol1loc[pos] += prob;

            // Second rest-frame color
            col2 = lightLib.colRF[il][1];
            pos = pdfcol2.index(col2);
            PDFcol2loc[pos] += prob;

            // Reference absolute magnitude
            pos = pdfmref.index(lightLib.colRF[il][2] - 2.5 * lgdmloc);
            PDFmrefloc[pos] += prob;
          }

          // marginalization for the QSO
        } else if (nlibloc == object_type::QSO) {
          prob = exp(-0.5 * (lightLib.chi2[il] - chimin[1]));

          // photo-z PDF of QSO
          pos = pdfbayzq.index(lightLib.red[il]);
          PDFzqloc[pos] += prob;
        }
      }
    }

    // case with free redshift
    if (!zfix) {
      // Generate the PDF(z) from the chi2 stored in each SED
      // based on the chi2 stored in the SED class
      // parallelised loop over the library
#pragma omp for schedule(static, 10000)
      for (size_t i = 0; i < va.size(); i++) {
        size_t il = va[i];
        // Index of the considered redshift into the PDF
        double chi2loc = lightLib.chi2[il];
        if (chi2loc < HIGH_CHI2) {
          // 11: BAYZG
          int poszloc = pdfbayzg.index(lightLib.red[il]);
          object_type nlibloc = lightLib.nlib[il];
          int indloc = lightLib.index[il];
          // If local minimum inside the thread, store the new minimum for the
          // thread
          if (locChi2[thread_id][nlibloc][poszloc] > chi2loc) {
            locChi2[thread_id][nlibloc][poszloc] = chi2loc;
            locInd[thread_id][nlibloc][poszloc] = indloc;
          }
        }
      }

      // Find the minimum for each redshift step by collapsing the threads
#pragma omp for
      for (int i = 0; i < dimzg; i++) {
        for (int j = 0; j < number_threads; j++) {
          // 0:["MASS"] / 1:["SFR"] / 2:["SSFR"] / 3:["LDUST"] / 4:["LIR"] /
          // 5:["AGE"] / 6:["COL1"] / 7:["COL2"] / 8:["MREF"]/ 9:["MIN_ZG"] /
          // 10:["MIN_ZQ"] / 11:["BAY_ZG"] / 11:["BAY_ZQ"] look for the new
          // minimum among the threads / Galaxies
          // No critical section needed: each redshift index i is handled by a
          // single thread of this worksharing loop, and locChi2/locInd are
          // complete (implicit barrier at the end of the previous omp for).
          {
            if (pdfminzg.chi2[i] > locChi2[j][0][i]) {
              pdfminzg.chi2[i] = locChi2[j][0][i];
              pdfminzg.ind[i] = locInd[j][0][i];
            }
            // look for the new minimum among the threads / AGN
            if (pdfminzq.chi2[i] > locChi2[j][1][i]) {
              pdfminzq.chi2[i] = locChi2[j][1][i];
              pdfminzq.ind[i] = locInd[j][1][i];
            }
          }
        }
      }
    }

#ifdef _OPENMP
  }
  // double end = omp_get_wtime();
  // cout << endl << "Times to run the OpenMP code in sec: " <<  end-start
  // <<endl;
#endif

  // 0:["MASS"] / 1:["SFR"] / 2:["SSFR"] / 3:["LDUST"] / 4:["LIR"] / 5:["AGE"] /
  // 6:["COL1"] / 7:["COL2"] / 8:["MREF"]/ 9:["MIN_ZG"] / 10:["MIN_ZQ"] /
  // 11:["BAY_ZG"] / 12:["BAY_ZQ"] Put back 1 dimension array into PDF objects
  pdfbayzg.vPDF = PDFzloc;
  pdfbayzq.vPDF = PDFzqloc;
  pdfmass.vPDF = PDFmassloc;
  pdfsfr.vPDF = PDFSFRloc;
  pdfssfr.vPDF = PDFsSFRloc;
  pdfage.vPDF = PDFAgeloc;
  pdfldust.vPDF = PDFLdustloc;
  pdfcol1.vPDF = PDFcol1loc;
  pdfcol2.vPDF = PDFcol2loc;
  pdfmref.vPDF = PDFmrefloc;

  // Normalize the PDF

  for (const auto& key : {11, 12, 0, 1, 2, 5, 3, 6, 7, 8})
    pdfmap[key].normalization();

  // Convert minimum chi2 at a given redshift into proba
  //  9:["MIN_ZG"] / 10:["MIN_ZQ"]
  pdfminzg.chi2toPDF();
  pdfminzq.chi2toPDF();

  return;
}

/*
 Generate PDF marginalized over LIR
 based on the chi2 stored in the SED class
*/
void onesource::generatePDF_IR(const vector<SED*>& fulllib,
                               const vector<size_t>& va) {
  // 4:["LIR"]
  double PDFlirloc[pdfmap[4].size()];
  for (size_t i = 0; i < pdfmap[4].size(); ++i) PDFlirloc[i] = 0.0;

// parrallellize over each SED
#ifdef _OPENMP
// double start = omp_get_wtime();
#pragma omp parallel
  {
#pragma omp for reduction(+ : PDFlirloc)
#endif
    // Loop over all SEDs, which is parallelized
    for (size_t i = 0; i < va.size(); i++) {
      size_t il = va[i];
      const SED* sed = fulllib[il];

      // Check that the model has a defined probability
      if (sed->chi2 >= 0 && sed->chi2 < HIGH_CHI2) {
        // If able to determine a normalisation
        if (sed->dm > 0) {
          // LIR PDF of galaxies, ltir already in log
          if (sed->ltir > 0) {
            // Index of the considered library age into the PDF
            int pos = pdfmap[4].index(sed->ltir + log10(sed->dm));
            double prob = exp(-0.5 * (sed->chi2 - chiminIR));
            // Sum the proba to marginalize
            PDFlirloc[pos] += prob;
          }
        }
      }
    }

#ifdef _OPENMP
  }
// double end = omp_get_wtime();
// cout << endl << "Times to run the OpenMP code in sec: " <<  end-start <<endl;
#endif

  for (size_t k = 0; k < pdfmap[4].size(); k++)
    pdfmap[4].vPDF[k] = PDFlirloc[k];

  // Normalize the PDF
  pdfmap[4].normalization();

  return;
}

/*
Compute the mode and the associated uncertainties based on the marginalized
error
 */
void onesource::compute_zflag(const FlagParams& params) {
  auto it = pdfmap.find(11);
  if (it == pdfmap.end()) {
    zflag = ZFLAG_INVALID;
    zflag_info = ZFlagResult();
    return;
  }
  zflag_info = it->second.quality_flag(params);
  zflag = zflag_info.flag;
}

void onesource::mode() {
  // First element of zgmode is the mode of the marginalized PDF
  // Use the parabolic interpolation for galaxies and QSO
  zgmode.push_back(pdfmap[11].improve_extremum(false).first);
  zqmode.push_back(pdfmap[12].improve_extremum(false).first);

  // Define the confidence levels
  double confLev[3] = {68, 90, 99};

  // Add the uncertainties, lower and upper for 68%, 90% and 99%
  pair<double, double> interv;
  for (size_t k = 0; k < 3; k++) {
    // For galaxies
    interv = pdfmap[11].credible_interval(confLev[k], zgmode[0]);
    zgmode.push_back(interv.first);
    zgmode.push_back(interv.second);
    // For QSO
    interv = pdfmap[12].credible_interval(confLev[k], zqmode[0]);
    zqmode.push_back(interv.first);
    zqmode.push_back(interv.second);
  }
}

/*
 write the output file
*/
void onesource::write_out(ofstream& stout, const vector<string>& outkeywords) {
  // Loop over each keyword
  for (const string& outkey : outkeywords) {
    // If a match a found, write the value into the stream
    if (outkey == "IDENT")
      stout << setw(15) << std::fixed << setprecision(0) << spec << " ";

    // GALAXY
    stout.unsetf(ios::fixed);  // There is a problem with Z_BEST: for rare
                               // pathological galaxies is =-1.e9
    if (outkey == "Z_BEST")
      stout << setw(16) << setprecision(4) << zgmin[0] << " ";
    stout.setf(ios::fixed, ios::floatfield);
    stout.precision(4);  // set float format and the n. of decimal digits
    if (outkey == "Z_BEST68_LOW") stout << setw(12) << zgmin[1] << " ";
    if (outkey == "Z_BEST68_HIGH") stout << setw(12) << zgmin[2] << " ";
    if (outkey == "Z_BEST90_LOW") stout << setw(12) << zgmin[3] << " ";
    if (outkey == "Z_BEST90_HIGH") stout << setw(12) << zgmin[4] << " ";
    if (outkey == "Z_BEST99_LOW") stout << setw(12) << zgmin[5] << " ";
    if (outkey == "Z_BEST99_HIGH") stout << setw(12) << zgmin[6] << " ";

    // median of the PDF. Keep old naming possible.
    if (outkey == "Z_MED" || outkey == "Z_ML")
      stout << setw(12) << zgmed[0] << " ";
    if (outkey == "Z_MED68_LOW" || outkey == "Z_ML68_LOW")
      stout << setw(12) << zgmed[1] << " ";
    if (outkey == "Z_MED68_HIGH" || outkey == "Z_ML68_HIGH")
      stout << setw(12) << zgmed[2] << " ";
    if (outkey == "Z_MED90_LOW" || outkey == "Z_ML90_LOW")
      stout << setw(12) << zgmed[3] << " ";
    if (outkey == "Z_MED90_HIGH" || outkey == "Z_ML90_HIGH")
      stout << setw(12) << zgmed[4] << " ";
    if (outkey == "Z_MED99_LOW" || outkey == "Z_ML99_LOW")
      stout << setw(12) << zgmed[5] << " ";
    if (outkey == "Z_MED99_HIGH" || outkey == "Z_ML99_HIGH")
      stout << setw(12) << zgmed[6] << " ";

    if (outkey == "Z_MODE") stout << setw(12) << zgmode[0] << " ";
    if (outkey == "Z_MODE68_LOW") stout << setw(12) << zgmode[1] << " ";
    if (outkey == "Z_MODE68_HIGH") stout << setw(12) << zgmode[2] << " ";
    if (outkey == "Z_MODE90_LOW") stout << setw(12) << zgmode[3] << " ";
    if (outkey == "Z_MODE90_HIGH") stout << setw(12) << zgmode[4] << " ";
    if (outkey == "Z_MODE99_LOW") stout << setw(12) << zgmode[5] << " ";
    if (outkey == "Z_MODE99_HIGH") stout << setw(12) << zgmode[6] << " ";

    // Integer
    stout.precision(
        0);  //  in fixed format, number of decimal digits in the output
    if (outkey == "MOD_BEST")
      stout << setw(6) << std::fixed << imasmin[0] << " ";
    if (outkey == "EXTLAW_BEST")
      stout << setw(6) << std::fixed << results["EXTLAW_BEST"] << " ";
    // Float
    stout.setf(ios::fixed, ios::floatfield);
    for (const auto& key :
         {"MASS_BEST", "LDUST_BEST", "LUM_TIR_BEST", "EBV_BEST", "LUM_NUV_BEST",
          "LUM_R_BEST", "LUM_K_BEST"}) {
      if (outkey == key)
        stout << setw(12) << setprecision(3) << results[key] << " ";
    }
    // Scientific
    stout.setf(ios::scientific, ios::floatfield);
    // note: PDZ_BEST has to be fixed
    if (outkey == "PDZ_BEST")
      stout << setw(14) << setprecision(5) << 99. << " ";
    if (outkey == "CHI_BEST")
      stout << setw(14) << setprecision(5) << chimin[0] << " ";
    if (outkey == "SCALE_BEST")
      stout << setw(14) << setprecision(5) << dmmin[0] << " ";
    for (const auto& key : {"SFR_BEST", "SSFR_BEST", "AGE_BEST"}) {
      if (outkey == key)
        stout << setw(12) << setprecision(3) << results[key] << " ";
    }

    // GENERAL
    if (outkey == "STRING_INPUT")
      stout << " " << str_inp << " ";  // string-like

    stout.setf(ios::fixed);
    stout.precision(0);  // Integer:
    if (outkey == "CONTEXT") stout << setw(16) << cont << " ";
    if (outkey == "NBAND_USED") stout << setw(5) << nbused << " ";
    if (outkey == "NBAND_ULIM") stout << setw(3) << nbul << " ";
    if (outkey == "Z_FLAG") stout << setw(5) << zflag << " ";

    stout.setf(ios::fixed, ios::floatfield);  // Float:
    if (outkey == "ZSPEC") stout << setw(14) << setprecision(5) << zs << " ";

    if (outkey == "MAG_OBS()") {
      for (const auto& m : mab)
        stout << setw(10) << setprecision(3) << m << " ";
    }
    if (outkey == "ERR_MAG_OBS()") {
      for (const auto& m : msab)
        stout << setw(10) << setprecision(3) << m << " ";
    }
    if (outkey == "MAG_MOD()") {
      for (const auto& m : magm)
        stout << setw(10) << setprecision(3) << m << " ";
    }

    // QSO
    stout.setf(ios::fixed, ios::floatfield);
    stout.precision(4);  // Float:

    if (outkey == "ZQ_BEST") stout << setw(12) << zqmin[0] << " ";
    if (outkey == "ZQ_BEST68_LOW") stout << setw(12) << zqmin[1] << " ";
    if (outkey == "ZQ_BEST68_HIGH") stout << setw(12) << zqmin[2] << " ";
    if (outkey == "ZQ_BEST90_LOW") stout << setw(12) << zqmin[3] << " ";
    if (outkey == "ZQ_BEST90_HIGH") stout << setw(12) << zqmin[4] << " ";
    if (outkey == "ZQ_BEST99_LOW") stout << setw(12) << zqmin[5] << " ";
    if (outkey == "ZQ_BEST99_HIGH") stout << setw(12) << zqmin[6] << " ";

    if (outkey == "ZQ_MED") stout << setw(12) << zqmed[0] << " ";
    if (outkey == "ZQ_MED68_LOW") stout << setw(12) << zqmed[1] << " ";
    if (outkey == "ZQ_MED68_HIGH") stout << setw(12) << zqmed[2] << " ";
    if (outkey == "ZQ_MED90_LOW") stout << setw(12) << zqmed[3] << " ";
    if (outkey == "ZQ_MED90_HIGH") stout << setw(12) << zqmed[4] << " ";
    if (outkey == "ZQ_MED99_LOW") stout << setw(12) << zqmed[5] << " ";
    if (outkey == "ZQ_MED99_HIGH") stout << setw(12) << zqmed[6] << " ";

    if (outkey == "ZQ_MODE") stout << setw(12) << zqmode[0] << " ";
    if (outkey == "ZQ_MODE68_LOW") stout << setw(12) << zqmode[1] << " ";
    if (outkey == "ZQ_MODE68_HIGH") stout << setw(12) << zqmode[2] << " ";
    if (outkey == "ZQ_MODE90_LOW") stout << setw(12) << zqmode[3] << " ";
    if (outkey == "ZQ_MODE90_HIGH") stout << setw(12) << zqmode[4] << " ";
    if (outkey == "ZQ_MODE99_LOW") stout << setw(12) << zqmode[5] << " ";
    if (outkey == "ZQ_MODE99_HIGH") stout << setw(12) << zqmode[6] << " ";
    stout.setf(ios::scientific, ios::floatfield);
    stout.precision(5);  // Scientific:
    if (outkey == "CHI_QSO") stout << setw(14) << chimin[1] << " ";
    if (outkey == "SCALE_QSO") stout << setw(14) << dmmin[1] << " ";
    stout.setf(ios::fixed);
    stout.precision(0);  // Integer:
    if (outkey == "MOD_QSO") stout << setw(12) << imasmin[1] << " ";

    // STARS
    stout.setf(ios::scientific, ios::floatfield);
    stout.precision(5);  // Scientific:
    if (outkey == "CHI_STAR") stout << setw(14) << chimin[2] << " ";
    if (outkey == "SCALE_STAR") stout << setw(14) << dmmin[2] << " ";
    stout.setf(ios::fixed);
    stout.precision(0);  // Integer:
    if (outkey == "MOD_STAR") stout << setw(12) << imasmin[2] << " ";

    // SECONDARY GALAXY PEAK
    stout.setf(ios::fixed);
    stout.precision(0);  // Integer:
    if (outkey == "MOD_SEC") stout << setw(12) << zsecMod << " ";
    if (outkey == "EXTLAW_SEC") stout << setw(12) << zsecExtlaw << " ";
    stout.setf(ios::fixed, ios::floatfield);
    stout.precision(4);  // Float:
    if (outkey == "Z_SEC") stout << setw(12) << zsec << " ";
    if (outkey == "EBV_SEC") stout << setw(12) << zsecEbv << " ";
    stout.setf(ios::scientific, ios::floatfield);
    stout.precision(5);  // Scientific:
    if (outkey == "PDZ_SEC") stout << setw(14) << zsecProb << " ";
    if (outkey == "CHI_SEC") stout << setw(14) << zsecChi2 << " ";
    if (outkey == "SCALE_SEC") stout << setw(14) << zsecScale << " ";
    if (outkey == "AGE_SEC") stout << setw(14) << zsecAge << " ";

    // PHYSICAL PARAMETERS
    stout.setf(ios::fixed, ios::floatfield);
    stout.precision(5);  // Float:
    if (outkey == "AGE_MED") stout << setw(12) << agemed[0] << " ";
    if (outkey == "AGE_INF") stout << setw(12) << agemed[1] << " ";
    if (outkey == "AGE_SUP") stout << setw(12) << agemed[2] << " ";

    if (outkey == "LDUST_MED") stout << setw(12) << Ldustmed[0] << " ";
    if (outkey == "LDUST_INF") stout << setw(12) << Ldustmed[1] << " ";
    if (outkey == "LDUST_SUP") stout << setw(12) << Ldustmed[2] << " ";

    if (outkey == "LUM_TIR_MED") stout << setw(12) << LIRmed[0] << " ";
    if (outkey == "LUM_TIR_INF") stout << setw(12) << LIRmed[1] << " ";
    if (outkey == "LUM_TIR_SUP") stout << setw(12) << LIRmed[2] << " ";

    if (outkey == "MASS_MED") stout << setw(12) << massmed[0] << " ";
    if (outkey == "MASS_INF") stout << setw(12) << massmed[1] << " ";
    if (outkey == "MASS_SUP") stout << setw(12) << massmed[2] << " ";

    if (outkey == "SFR_MED") stout << setw(12) << SFRmed[0] << " ";
    if (outkey == "SFR_INF") stout << setw(12) << SFRmed[1] << " ";
    if (outkey == "SFR_SUP") stout << setw(12) << SFRmed[2] << " ";

    if (outkey == "SSFR_MED") stout << setw(12) << sSFRmed[0] << " ";
    if (outkey == "SSFR_INF") stout << setw(12) << sSFRmed[1] << " ";
    if (outkey == "SSFR_SUP") stout << setw(12) << sSFRmed[2] << " ";

    if (outkey == "COL1_MED") stout << setw(12) << col1med[0] << " ";
    if (outkey == "COL1_INF") stout << setw(12) << col1med[1] << " ";
    if (outkey == "COL1_SUP") stout << setw(12) << col1med[2] << " ";

    if (outkey == "COL2_MED") stout << setw(12) << col2med[0] << " ";
    if (outkey == "COL2_INF") stout << setw(12) << col2med[1] << " ";
    if (outkey == "COL2_SUP") stout << setw(12) << col2med[2] << " ";

    if (outkey == "MREF_MED") stout << setw(12) << Mrefmed[0] << " ";
    if (outkey == "MREF_INF") stout << setw(12) << Mrefmed[1] << " ";
    if (outkey == "MREF_SUP") stout << setw(12) << Mrefmed[2] << " ";

    // ABSOLUTE MAGNITUDES
    stout.setf(ios::fixed);
    stout.precision(0);  // Integer:
    // Add +1 to the filter to have the first filter starting at 1 in the output
    if (outkey == "MABS_FILT()") {
      for (size_t l = 0; l < absfilt.size(); l++)
        stout << setw(4) << absfilt[l] + 1 << " ";
    }
    stout.setf(ios::fixed, ios::floatfield);
    stout.precision(3);  // Float:
    if (outkey == "K_COR()") {
      for (size_t l = 0; l < kap.size(); l++)
        stout << setw(13) << setprecision(5) << kap[l] << " ";
    }
    if (outkey == "MAG_ABS()") {
      for (size_t l = 0; l < mabs.size(); l++)
        stout << setw(12) << setprecision(5) << mabs[l] << " ";
    }
    if (outkey == "EMAG_ABS()") {
      for (size_t l = 0; l < emabs.size(); l++)
        stout << setw(13) << setprecision(5) << emabs[l] << " ";
    }

    // PREDICTED MAGNITUDES IN ADDITIONAL FILTERS
    stout.setf(ios::scientific, ios::floatfield);
    stout.precision(5);
    if (outkey == "MAG_PRED()") {
      for (size_t l = 0; l < magPred.size(); l++)
        stout << setw(15) << magPred[l] << " ";
    }
    if (outkey == "ABSMAG_PRED()") {
      for (size_t l = 0; l < absmagPred.size(); l++)
        stout << setw(15) << absmagPred[l] << " ";
    }

    // 8 MAIN EMISSION LINES LYA, OII, HB, OIIIA, OIIIB, HA, SIIIA, SIIIB
    stout.setf(ios::scientific, ios::floatfield);
    stout.precision(5);
    for (const auto& item : results_emission_lines) {
      if (outkey == item.first)
        stout << setw(15) << setprecision(5) << item.second << " ";
    }
    // Having all the flux in output
    if (outkey == "EM_FLUX()") {
      for (size_t l = 0; l < 65; l++) stout << setw(15) << fluxEL_SED[l] << " ";
    }

    // LIMITS FOR VMAX
    stout.setf(ios::fixed, ios::floatfield);
    stout.precision(4);  // Float:
    if (outkey == "LIMITS_ZMAX") stout << setw(12) << limits_zmax << " ";
    if (outkey == "LIMITS_MFAINT") stout << setw(12) << limits_Mfaint << " ";
  }
  stout << endl;

  return;
}

/*
 write the header of the PDF(z)
*/
void onesource::write_pdz_header(vector<string> pdztype,
                                 unordered_map<string, ofstream>& stpdz) {
  // Loop over the PDF type wanted in output
  time_t now = time(nullptr);
  for (const auto& type : pdztype) {
    // Check that the key exists in the map
    auto it = maptype.find(type);
    if (it == maptype.end()) continue;  // skipped because unknown type
    // Save the index corresponding to the key
    const int idx = it->second;
    stpdz[type] << "# Creation date: " << asctime(localtime(&now));
    stpdz[type] << "# Probability associated to the following steps " << endl
                << "# Id ";
    for (const auto& xval : pdfmap[idx].xaxis)
      stpdz[type] << "P" << xval << " ";
    stpdz[type] << endl;
  }
  return;
}

/*
 write the PDF(z)
*/
void onesource::write_pdz(vector<string> pdztype,
                          unordered_map<string, ofstream>& stpdz) {
  // Loop over the PDF type wanted in output
  for (const auto& type : pdztype) {
    // Check that the keyword exist in the map
    auto it = maptype.find(type);
    if (it == maptype.end()) continue;  // skipped because unknown type
    const int idx = it->second;
    stpdz[type] << setw(15) << std::fixed << setprecision(4) << spec << " ";
    for (const auto& xval : pdfmap[idx].vPDF)
      stpdz[type] << setw(16) << std::scientific << xval << " ";
    stpdz[type] << endl;
  }
  return;
}

/*
 INTERPOLATE LINEARILY IN THE LIBRARY
 Do it only for GAL
*/
void onesource::interp_lib(vector<SED*>& fulllib,
                           const vector<vector<double>>& flux) {
  magm.clear();
  // all the sizes in in the fulllib SED should be identical to the
  // bands saved in the onesource object
  size_t imagm = ab.size();

  // Take the value of zs to interpolate in the library
  if (indmin[0] >= 0) {
    // If zs is above or below the best fit bin
    int sens = int(copysign(1.0, consiz - (fulllib[indmin[0]]->red)));
    // Since galaxy templates are duplicated when add dispersion in emission
    // lines, need to go to the next template having a different redshift
    int deca = sens;
    if ((size_t)(indmin[0] + deca) <= fulllib.size() - 1) {
      while (fulllib[indmin[0]]->red == fulllib[indmin[0] + deca]->red) {
        deca += sens;
        if ((size_t)(indmin[0] + deca) >= fulllib.size() ||
            indmin[0] + deca < 0) {
          deca = 0;
          break;
        }
      }
    } else {
      deca = 0;
    }

    // Check if the next template is still the good one (could happen with BC03
    // if age close to the age of the Universe) If not, the redshift would be
    // zero, so no interpolation can be done if it happens
    if (fulllib[indmin[0] + deca]->red < 1.e-10) deca = 0;

    // Store in two SED around zs
    const SED& SEDa = *fulllib[indmin[0]];
    const SED& SEDb = *fulllib[indmin[0] + deca];
    vector<double> magma(imagm), magmb(imagm);
    for (int k = 0; k < imagm; k++) {
      // Use the flux from the lib which could change with MW extinction
      if (flux[indmin[0]][k] > 0 && flux[indmin[0] + deca][k] > 0) {
        magma[k] = flux2mag(flux[indmin[0]][k]);
        magmb[k] = flux2mag(flux[indmin[0] + deca][k]);
      } else {
        // Case of negative predicted flux (occurs in FIR fit)
        magma[k] = SEDa.mag[k];
        magmb[k] = SEDb.mag[k];
      }
    }

    // Check that the interpolation can be done
    // same model in the library around zs
    if (SEDa.is_same_model(SEDb) && deca != 0) {
      // Linear factor for interpolation
      double a = abs((consiz - SEDa.red) / (SEDa.red - SEDb.red));
      if (abs(SEDa.age - SEDb.age) > 1.)
        cout << " ALARM " << SEDa.age << " " << SEDb.age << endl;

      // Loop over the filters
      for (int k = 0; k < imagm; k++) {
        // Check if the interpolation if possible
        if (SEDb.mag[k] > 90) a = 0.0;
        // Interpolation of the predicted magnitudes.
        magm.push_back(a * magmb[k] + (1. - a) * magma[k]);
        // Check if the interpolation if possible
        if (SEDb.kcorr[k] > 90) a = 0.0;
        // Interpolation of the k-corrections
        kap.push_back(a * SEDb.kcorr[k] + (1. - a) * SEDa.kcorr[k]);
      }

    } else {
      // No interpolation is possible
      // Loop over the filters
      for (int k = 0; k < imagm; k++) {
        magm.push_back(SEDa.mag[k]);
        kap.push_back(SEDa.kcorr[k]);
      }
    }

    // Retrieve the rest-frame magnitudes
    int index0 = indmin[0];
    // go down in the index as long as the redshift >0 and that the model is the
    // same
    while ((*(fulllib[index0])).red > 1.e-20 &&
           SEDa.is_same_model(*fulllib[index0])) {
      index0--;
    }
    if ((*(fulllib[index0])).red > 1.e-20)
      cout << " do not find redshift 0 for rest-frame colors. Problem." << endl;
    // Store the predicted magnitudes at z=0
    for (int k = 0; k < imagm; k++) {
      magm0.push_back((*(fulllib[index0])).mag[k]);
    }

    // Rescale the predicted magnitudes with the template scaling dm
    for (int k = 0; k < imagm; k++) {
      magm[k] = magm[k] - 2.5 * log10(dmmin[0]);
      magm0[k] = magm0[k] - 2.5 * log10(dmmin[0]);
    }
  } else {
    for (int k = 0; k < imagm; k++) {
      magm.push_back(-999);
      magm0.push_back(-999);
      kap.push_back(-999);
    }
  }
}

/*
 REDSHIFT INTERPOLATION  if  ZINTP=true
*/
void onesource::interp(const bool zfix, const bool zintp, const cosmo& lcdm) {
  if (zfix) {
    dmmin[0] *= lcdm.flux_rescaling(zmin[0], zs);
    zmin[0] = zs;
    dmmin[1] *= lcdm.flux_rescaling(zmin[1], zs);
    zmin[1] = zs;
    return;
  }

  if (zintp) {
    if (zmin[0] != INVALID_Z) {
      double target_z_gal = pdfmap[9].improve_extremum(true).first;
      dmmin[0] *= lcdm.flux_rescaling(zmin[0], target_z_gal);
      zmin[0] = target_z_gal;
    }
    if (zmin[1] != INVALID_Z) {
      double target_z_qso = pdfmap[10].improve_extremum(true).first;
      dmmin[1] *= lcdm.flux_rescaling(zmin[1], target_z_qso);
      zmin[1] = target_z_qso;
    }
    return;
  }
}

/*
 REDSHIFT UNCERTAINTIES (zmin,zmax) for dChi2=1,2.71,6.63
 derive the photo-z uncerstainties from the minimum chi2+level
*/
void onesource::uncertaintiesMin() {
  zgmin.push_back(zmin[0]);
  zqmin.push_back(zmin[1]);

  // Define the delta chi2
  double dchi[3] = {1., 2.71, 6.63};
  pair<double, double> interv;
  // Add the uncertainties, lower and upper for 68%, 90% and 99%
  for (size_t k = 0; k < 3; k++) {
    // Photo-z for galaxies
    interv = pdfmap[9].uncMin(dchi[k]);
    zgmin.push_back(interv.first);
    zgmin.push_back(interv.second);

    // Photo-z for QSO
    interv = pdfmap[10].uncMin(dchi[k]);
    zqmin.push_back(interv.first);
    zqmin.push_back(interv.second);
  }

  return;
}

/*
 BAYESIAN UNCERTAINTIES (zmin,zmax) for 68%, 90% and 99% of the total PDF area
*/
void onesource::uncertaintiesBay() {
  // 0:["MASS"] / 1:["SFR"] / 2:["SSFR"] / 3:["LDUST"] / 4:["LIR"] / 5:["AGE"] /
  // 6:["COL1"] / 7:["COL2"] / 8:["MREF"]/ 9:["MIN_ZG"] / 10:["MIN_ZQ"] /
  // 11:["BAY_ZG"] / 12:["BAY_ZQ"] First element is the median of the PDF
  zgmed.push_back(pdfmap[11].levelCumu2x(0.5));
  zqmed.push_back(pdfmap[12].levelCumu2x(0.5));
  massmed.push_back(pdfmap[0].levelCumu2x(0.5));
  SFRmed.push_back(pdfmap[1].levelCumu2x(0.5));
  sSFRmed.push_back(pdfmap[2].levelCumu2x(0.5));
  Ldustmed.push_back(pdfmap[3].levelCumu2x(0.5));
  agemed.push_back(pdfmap[5].levelCumu2x(0.5));
  col1med.push_back(pdfmap[6].levelCumu2x(0.5));
  col2med.push_back(pdfmap[7].levelCumu2x(0.5));
  Mrefmed.push_back(pdfmap[8].levelCumu2x(0.5));

  // Define the confidence levels
  double confLev[3] = {68, 90, 99};
  // Add the uncertainties, lower and upper for 68%, 90% and 99%
  pair<double, double> interv;
  for (size_t k = 0; k < 3; k++) {
    // Photo-z for galaxies
    interv = pdfmap[11].credible_interval(confLev[k], zgmed[0]);
    zgmed.push_back(interv.first);
    zgmed.push_back(interv.second);

    // Photo-z for QSO
    interv = pdfmap[11].credible_interval(confLev[k], zqmed[0]);
    zqmed.push_back(interv.first);
    zqmed.push_back(interv.second);

    // Mass for galaxies
    interv = pdfmap[0].credible_interval(confLev[k], massmed[0]);
    massmed.push_back(interv.first);
    massmed.push_back(interv.second);

    // SFR for galaxies
    interv = pdfmap[1].credible_interval(confLev[k], SFRmed[0]);
    SFRmed.push_back(interv.first);
    SFRmed.push_back(interv.second);

    // sSFR for galaxies
    interv = pdfmap[2].credible_interval(confLev[k], sSFRmed[0]);
    sSFRmed.push_back(interv.first);
    sSFRmed.push_back(interv.second);

    // age for galaxies
    interv = pdfmap[5].credible_interval(confLev[k], agemed[0]);
    agemed.push_back(interv.first);
    agemed.push_back(interv.second);

    // Ldust for galaxies
    interv = pdfmap[3].credible_interval(confLev[k], Ldustmed[0]);
    Ldustmed.push_back(interv.first);
    Ldustmed.push_back(interv.second);

    // First color rest-frame for galaxies
    interv = pdfmap[6].credible_interval(confLev[k], col1med[0]);
    col1med.push_back(interv.first);
    col1med.push_back(interv.second);

    // Second color rest-frame for galaxies
    interv = pdfmap[7].credible_interval(confLev[k], col2med[0]);
    col2med.push_back(interv.first);
    col2med.push_back(interv.second);

    // Reference absolute magnitude for galaxies
    interv = pdfmap[8].credible_interval(confLev[k], Mrefmed[0]);
    Mrefmed.push_back(interv.first);
    Mrefmed.push_back(interv.second);
  }

  return;
}

/*
 BAYESIAN UNCERTAINTIES (zmin,zmax) for 68%, 90% and 99% of the total PDF area
 Specialized in IR fit
*/
void onesource::uncertaintiesBayIR() {
  //  4:["LIR"]

  LIRmed[0] = pdfmap[4].levelCumu2x(0.5);

  // Define the confidence levels
  double confLev[3] = {68, 90, 99};
  // Add the uncertainties, lower and upper for 68%, 90% and 99%
  pair<double, double> interv;
  for (size_t k = 0; k < 3; k++) {
    // Estimate the 68% uncertainties for the IR luminosity
    interv = pdfmap[4].credible_interval(confLev[k], LIRmed[0]);
    LIRmed[k * 2 + 1] = interv.first;
    LIRmed[k * 2 + 2] = interv.second;
  }

  return;
}

/*
     Search for the peaks in the profile likelihood function vs z
     And sort them from highest to smallest
     Keep the parameters corresponding to the second solution.
     As pdfmap[9]=="MIN_ZG" is harcoded here, this is only valid
     for the GAL solutions.
*/
void onesource::secondpeak(SEDlight& lightLib, const double dz_win,
                           const double min_thres) {
  // Detect the other maximum in the PDF
  pdfmap[9].secondMax(dz_win);
  // Default measurement
  zsec = -99.9;
  zsecChi2 = HIGH_CHI2;
  zsecEbv = -99.;
  zsecExtlaw = -99;
  zsecScale = -99.;
  zsecProb = -99.;
  zsecMod = -99;
  zsecAge = -99;
  indminSec = -99;
  // If the PDF is above the threshold, the second solution exist
  if (pdfmap[9].secondP.size() > 1) {
    if (pdfmap[9].secondP[1] > min_thres * pdfmap[9].secondP[0]) {
      // index of the corresponding SED
      int idx = pdfmap[9].secondInd[1];
      // Keep the information for all the secondary solution
      zsec = pdfmap[9].secondX[1];
      zsecChi2 = lightLib.chi2[idx];
      zsecEbv = lightLib.ebv[idx];
      zsecExtlaw = lightLib.extlawId[idx];
      zsecScale = lightLib.dm[idx];
      zsecProb = pdfmap[9].secondP[1];
      zsecMod = lightLib.nummod[idx];
      zsecAge = lightLib.lgage[idx];
      indminSec = idx;
    }
  }

  return;
}

/*
 ABSOLUTE MAGNITUDES
*/
void onesource::absmag(const vector<vector<int>>& bestFlt,
                       const vector<vector<double>>& maxkcolor, cosmo lcdm,
                       const vector<double>& gridz) {
  int fobs;
  double errmagabs;

  // Find the index of the redshift into gridz
  // Increment as long as the redshift in the grid is lower than the considered
  // redshift
  int indexz = 0;
  while (consiz > gridz[indexz] && indexz < int(gridz.size() - 1)) indexz++;

  // distance modulus of the source, the same for all filters
  const double distmod_obs = lcdm.distMod(consiz);

  // loop over all filters in which the absolute magnitude needs to be computed
  for (size_t k = 0; k < mab.size(); ++k) {
    // Find the filter used for the corresponding apparent magnitude
    fobs = bestFlt[indexz][k];

    // If good filter defined and uncertainty in the filter not to high
    if (fobs >= 0 && msab[fobs] <= 0.3 && busnorma[fobs] == 1) {
      // Absolute magnitude: mobs + color rest-frame (ref-fobs) -  k(fobs)
      // -DM(z)
      mabs.push_back(mab[fobs] + magm0[k] - magm0[fobs] - kap[fobs] -
                     distmod_obs);
      // uncertainty on the mag abs: sum the apparent magnitude uncertainties +
      // maximum uncertainties on the k-correction
      errmagabs = sqrt(pow(maxkcolor[indexz][k], 2.) + pow(msab[fobs], 2.));
      emabs.push_back(errmagabs);
      absfilt.push_back(fobs);  // filter used for apparent magnitude
    } else {
      // Directly from the template
      mabs.push_back(magm0[k]);
      emabs.push_back(-1);
      absfilt.push_back(-1);
    }
  }

  return;
}

/*
 Compute the emission lines to add them in the output later
*/
void onesource::computeEmFlux(vector<SED*>& fulllib, cosmo lcdm) {
  /// rest frame wavelengths [Lya, OII, Hb, OIIIa, OIIIb, Ha, SIIIa, SIIIb]
  array<double, 8> lambda_em = {1215.67, 3727.00, 4861.32, 4958.91,
                                5006.84, 6562.80, 9068.60, 9530.85};
  array<double, 8> flux_em = {0, 0, 0, 0, 0, 0, 0, 0};
  array<double, 8> EW_em = {-99, -99, -99, -99, -99, -99, -99, -99};

  int ind0;
  if (indmin[0] >= 0) {
    // Do it only if emission have been generated
    if (fulllib[indmin[0]]->has_emlines) {
      // Generate a SED based on the index at z=0: extract the rest-frame SED
      ind0 = (fulllib[indmin[0]])->index_z0;
      // Generate the continuum SED at z=0
      GalSED SEDz0_Gal(*(fulllib[ind0]));
      // Rescale SED continuum
      SEDz0_Gal.rescale(dmmin[0]);
      // Opacity applied in rest-frame, depending on the redshift of the source
      SEDz0_Gal.applyOpa(get_opa_vector());
      // Create a SED of emission lines at z
      GalSED SEDz0_Em(*(fulllib[ind0]));
      // GalSED SEDz0_Em(*(fulllib[indmin[0]])); // To be re-activated if EL
      // ratio can change with z
      //// Generate the emission line spectra
      SEDz0_Em.generateEmSpectra(40);
      // Rescale the emission lines
      SEDz0_Em.rescale(dmmin[0]);
      // Opacity applied in rest-frame (lines are in rest-frame), depending on
      // the redshift of the source
      SEDz0_Em.applyOpa(get_opa_vector());

      // Integrated flux divide by the filter area for emission lines. Reference
      // was at 10pc, which explain the 100 factor. The distance is in Mpc
      // explaining the 10^12
      double rescaleDist =
          100. / (pow(lcdm.distMet(consiz) * (1 + consiz), 2) * pow(10, 12));

      // Loop over each emission lines. Only the 8 main lines that we can have
      // in output (lyman alpha, OII, Halpha, etc)
      for (size_t k = 0; k < lambda_em.size(); k++) {
        // Integrate the SED (emission lines & continuum) within the filter
        if (SEDz0_Em.lamb_flux.size() > 0) {
          // int (F*T) dlambda
          double emF =
              SEDz0_Em.integrate(lambda_em[k] - 10., lambda_em[k] + 10.);
          // int (F*T) dlambda / int (T) dlambda
          double contiF =
              SEDz0_Gal.integrate(lambda_em[k] - 30., lambda_em[k] + 30.) / 60.;
          flux_em[k] = emF * rescaleDist;
          // Equivalent width
          // int (Fem*T) dlambda / [int (Fcont*T) dlambda / int (T) dlambda]
          EW_em[k] = emF / contiF;
        } else {
          flux_em[k] = 0.;
          EW_em[k] = 0.;
        }
        // Keep all emission lines
        for (size_t l = 0; l < 65; l++)
          fluxEL_SED[l] = (SEDz0_Em.fac_line[l].val) * rescaleDist * dmmin[0];
        // Replace Lyman alpha by the integral of the line in the spectra, to
        // get the opacity of the intergalactic medium
        fluxEL_SED[0] = flux_em[0];
      }
    }
  }

  vector<string> line_names = {"LYA",   "OII", "HB",    "OIIIA",
                               "OIIIB", "HA",  "SIIIA", "SIIIB"};
  size_t count = 0;
  for (const string& name : line_names) {
    results_emission_lines["EM_FLUX_" + name] = flux_em[count];
    results_emission_lines["EM_EW_" + name] = EW_em[count];
    count++;
  }

  return;
}

/*
Compute predicted magnitude in new filters
*/
void onesource::computePredMag(vector<SED*>& fulllib, cosmo lcdm,
                               const vector<flt>& allFltAdd) {
  double val;

  if (indmin[0] > 0) {
    // But we need first the fac_line at the right redshift
    // GalSED SED_emSave(*(fulllib[indmin[0]])); // To be re-activated if EL
    // ratio can change with z Extract the rest-frame spectra for the continuum
    // (spectra store only at z=0)
    int ind0 = (fulllib[indmin[0]])->index_z0;
    GalSED SED_gal(*(fulllib[ind0]));
    // Associate the right emission lines (fac_line depends on z)
    // SED_gal.fac_line=SED_emSave.fac_line; // To be re-activated if EL ratio
    // can change with z Generate the spectra at the right redshift, opacity,
    // emission lines
    if (consiz > 0) SED_gal.generate_spectra(consiz, dmmin[0]);
    // check that the filter cover a SED
    bool display_warn = SED_gal.warning_integrateSED(allFltAdd, false);

    magPred.clear();
    // distance modulus of the source, the same for all filters
    const double distmod_obs = lcdm.distMod(consiz);
    // Loop over the filters
    for (size_t itf = 0; itf < allFltAdd.size(); ++itf) {
      // Derive the AB magnitudes in each filter
      auto intFlux = SED_gal.integrateSED(allFltAdd[itf]);
      if (intFlux[3] > INVALID_FLUX) {
        if (intFlux[3] > NULL_FLUX) {
          val = flux2mag(intFlux[3] / intFlux[1], distmod_obs);
        } else
          val = HIGH_MAG;
      } else
        val = INVALID_MAG;
      // predicted mag stored into the vector of SED
      magPred.push_back(val);
    }

  } else {
    for (size_t itf = 0; itf < allFltAdd.size(); ++itf) magPred.push_back(-99.);
  }

  return;
}

/*
Compute absolute magnitudes in new filters
*/
void onesource::computePredAbsMag(vector<SED*>& fulllib, cosmo lcdm,
                                  const vector<flt>& allFltAdd) {
  double val;

  if (indmin[0] > 0) {
    // But we need first the fac_line at the right redshift
    // GalSED SED_emSave(*(fulllib[indmin[0]])); // To be re-activated if EL
    // ratio can change with z Extract the rest-frame spectra for the continuum
    // (spectra store only at z=0)
    int ind0 = (fulllib[indmin[0]])->index_z0;
    GalSED SED_gal(*(fulllib[ind0]));
    // Associate the right emission lines (fac_line depends on z)
    // SED_gal.fac_line=SED_emSave.fac_line; // To be re-activated if EL ratio
    // can change with z Generate the spectra at the right redshift, opacity,
    // emission lines
    if (consiz > 0) SED_gal.generate_spectra(0., dmmin[0]);
    // check that the filter cover a SED and extrapolate
    bool display_warn = SED_gal.warning_integrateSED(allFltAdd, false);

    absmagPred.clear();
    // Loop over the filters
    for (size_t itf = 0; itf < allFltAdd.size(); ++itf) {
      // Derive the AB magnitudes in each filter
      auto intFlux = SED_gal.integrateSED(allFltAdd[itf]);
      if (intFlux[3] > 0) {
        val = flux2mag(intFlux[3] / intFlux[1]);
      } else
        val = HIGH_MAG;
      // predicted mag stored into the vector of SED
      absmagPred.push_back(val);
    }

  } else {
    for (size_t itf = 0; itf < allFltAdd.size(); ++itf)
      absmagPred.push_back(-99.);
  }

  return;
}

/*
Compute the maximum redshift at which a source can be observed given the
magnitude selection
*/
void onesource::limits(vector<SED*>& fulllib, vector<double>& limits_zbin,
                       int limits_ref, vector<int>& limits_sel,
                       vector<double>& limits_cut) {
  // Be careful with the convention of filter in the parameter file : start at 1
  if (limits_ref > 0) {
    limits_ref -= 1;
  }

  int deca = 1;
  int FltSel = 0;
  double MagSel = 90;
  double diff = 0;

  // Check if feasible
  if ((indmin[0] >= 0) && (size_t)(indmin[0]) < fulllib.size() - 1) {
    // Loop over the redshift bin for the selection filter
    FltSel = -1;
    // Loop over the redshift bins indicated in the selection vector
    for (int k = 0; k < int(limits_zbin.size()) - 1; k++) {
      // Check in which redshift bin the source falls
      if (consiz >= limits_zbin[k] && consiz < limits_zbin[k + 1]) {
        // Define the selection filter
        // Be careful with the convention of filter in the parameter file :
        // start at 1
        FltSel = limits_sel[k] - 1;
        MagSel = limits_cut[k];
      }
    }

    // check if the difference between the observed magnitude and magnitude
    // limit
    while (diff < (MagSel - mab[FltSel])) {
      // check if the difference between the observed magnitude at the minimum
      // redshift and maximum redshift
      diff = fulllib[indmin[0] + deca]->mag[FltSel] -
             fulllib[indmin[0]]->mag[FltSel];
      deca += 1;

      // Check that we are below the size of the library
      if ((size_t)(indmin[0] + deca) >= fulllib.size() - 1) {
        deca -= 1;
        break;
      }
      // Check that we didn't reach the maximum redshift of this model
      if ((fulllib[indmin[0] + deca]->red < fulllib[indmin[0]]->red)) {
        deca -= 1;
        break;
      }
    }
    // Assign the final z_max
    limits_zmax = (fulllib[indmin[0] + deca]->red);

    // Compute the absolute magnitude faint limit
    limits_Mfaint = -999.9;
    if (limits_ref >= 0 && (MagSel > mab[FltSel])) {
      limits_Mfaint = mabs[limits_ref] + MagSel - mab[FltSel];
    }

  } else {
    // cout << "The computation of z_max makes no sense " << endl;
  }

  return;
}

// Used for the python interface in the notebook
pair<vector<double>, vector<double>> onesource::best_spec_vec(
    short sol, vector<SED*>& fulllib, cosmo lcdm, double minl,
    double maxl) const {
  // sol=0 for GAL-1, sol=1 for GAL-2, sol=2 for FIR, sol=3 for QSO, sol=4 for
  // STAR
  int index = -1;     // index of the best fit
  int index_z0 = -1;  // index of the z=0 SED of the best fit
  double scale = 0.;  // normalisation of the best fit
  double red = 0.;    // redshift of the best fit
  if (sol == 0) {     // GAL-1
    index = indmin[0];
    if (index >= 0) {
      index_z0 = fulllib[index]->index_z0;
      scale = dmmin[0];
      red = consiz;
    }
  } else if (sol == 1) {  // GAL-2
    index = indminSec;
    if (index >= 0) {
      index_z0 = fulllib[index]->index_z0;
      scale = zsecScale;
      red = zsec;
    }
  } else if (sol == 2) {  // FIR
    index = indminIR;
    if (index >= 0) {
      index_z0 = fulllib[index]->index_z0;
      scale = dmminIR;
      red = zminIR;
    }
  } else if (sol == 3) {  // QSO
    index = indmin[1];
    if (index >= 0) {
      index_z0 = fulllib[index]->index_z0;
      scale = dmmin[1];
      red = zmin[1];
    }
  } else if (sol == 4) {  // STAR
    index = indmin[2];
    if (index >= 0) {
      index_z0 = index;
      scale = dmmin[2];
      red = zmin[2];  // this is 0 by construction for stars
    }
  }

  if (index >= 0) {
    SED tmpSED(*fulllib[index_z0]);
    // To be re-activated if EL ratio can change with z
    // if(sol==0 || sol == 1){
    //  SED emlinesSED(*fulllib[index]);
    //  tmpSED.fac_line = emlinesSED.fac_line;
    // }
    tmpSED.generate_spectra(red, scale);
    // for STAR, red=zmin[2]=0 by construction
    return tmpSED.get_data_vector(minl, maxl, true, lcdm.distMod(red));
  }

  pair<vector<double>, vector<double>> p({}, {});
  return p;
}

/*
 WRITE .SPEC FILE
*/
void onesource::writeSpec(vector<SED*>& fulllib, vector<SED*>& fulllibIR,
                          cosmo lcdm, const vector<flt>& allflt,
                          const string outspdir) const {
  // open the output file
  ofstream stospec;
  string ospec = "Id" + string(spec) + ".spec";
  // if different from YES, include the file in a subdirectory indicated by the
  // users. In relative. If directory doesn't exist, create it.
  if (outspdir != "YES") {
    if (!(filesystem::exists(outspdir))) filesystem::create_directory(outspdir);
    ospec = outspdir + "/" + ospec;
  }
  stospec.open(ospec.c_str());

  /*
    Find the minimum and maximum lambda, to restrict the size of the SED in the
    .spec file
  */
  double minl = 1.e10;
  double maxl = 0;
  // Leff-2*width of the filter for the min, Leff+ 2*width for the max
  for (size_t k = 0; k < allflt.size(); k++) {
    if (minl > (allflt[k]).lmean - 2 * (allflt[k]).dwidth)
      minl = (allflt[k]).lmean - 2 * (allflt[k]).dwidth;
    if (maxl < (allflt[k]).lmean + 2 * (allflt[k]).dwidth)
      maxl = (allflt[k]).lmean + 2 * (allflt[k]).dwidth;
  }
  /*
    GALAXY CASE
  */
  vector<double> lG, mG;
  auto tmp = best_spec_vec(0, fulllib, lcdm, minl, maxl);
  lG = tmp.first;
  mG = tmp.second;

  /*
    GALAXY CASE, SECOND SOLUTION
  */
  vector<double> lGsec, mGsec;
  tmp = best_spec_vec(1, fulllib, lcdm, minl, maxl);
  lGsec = tmp.first;
  mGsec = tmp.second;
  /*
    GALAXY FIR CASE
  */
  vector<double> lIR, mIR;
  tmp = best_spec_vec(2, fulllibIR, lcdm, minl, maxl);
  lIR = tmp.first;
  mIR = tmp.second;
  /*
    QSO CASE
  */
  vector<double> lQ, mQ;
  tmp = best_spec_vec(3, fulllib, lcdm, minl, maxl);
  lQ = tmp.first;
  mQ = tmp.second;
  /*
    STAR CASE
  */
  vector<double> lS, mS;
  tmp = best_spec_vec(4, fulllib, lcdm, minl, maxl);
  lS = tmp.first;
  mS = tmp.second;

  /*
  WRITE OUTPUT SPECTRA
  */

  // ... write Nfilt Zspec Zphot
  stospec << fixed;
  stospec << "# Ident Zspec Zphot " << endl;
  stospec << spec << " " << zs << " " << consiz << endl;

  stospec << "# Mag emag  Lbd_mean  Lbd_width Mag_gal  Mag_FIR  Mag_BCSTOCH "
          << endl;
  stospec << "FILTERS  " << allflt.size() << endl;

  stospec << "# Zstep  PDF " << endl;
  stospec << "PDF  " << pdfmap.at(11).size() << " " << pdfmap.at(9).size()
          << endl;

  stospec << "# Type Nline Model Library Nband  Zphot Zinf Zsup Chi2  PDF  "
             "Extlaw EB-V Lir Age  Mass SFR SSFR"
          << endl;

  // Galaxy
  if (indmin[0] > 0) {
    stospec << "GAL-1 " << lG.size() << " " << imasmin[0] << " 1 " << nbused
            << " " << consiz << " " << zgmin[0] << " " << zgmin[1] << " ";
    stospec << chimin[0] << " " << " -1" << " " << results.at("EXTLAW_BEST")
            << " " << results.at("EBV_BEST") << " " << results.at("LDUST_BEST")
            << " " << results.at("AGE_BEST") << " " << results.at("MASS_BEST")
            << " " << results.at("SFR_BEST") << " " << results.at("SSFR_BEST")
            << endl;

  } else {
    stospec
        << "GAL-1 0 -1 -1 -1 -1. -1. -1. -1. -1. -1 -1. -1. -1. -1. -1. -1. "
        << endl;
  }

  // second solution
  stospec << "GAL-2 " << lGsec.size() << " " << zsecMod << " 1 " << nbused
          << " " << zsec << " -1 -1  " << zsecChi2 << " " << zsecProb
          << "  -1 -1. -1. -1. -1. -1. -1. " << endl;

  // Galaxy FIR
  if (indminIR > 0) {
    stospec << "GAL-FIR " << lIR.size() << " " << imasminIR << " 1 " << nbused
            << " " << zminIR << " -1 -1 ";
    stospec << chiminIR << " " << " 0 -1 -1 " << -999. << " -1 -1 -1 -1 "
            << endl;
  } else {
    stospec
        << "GAL-FIR 0 -1 -1 -1 -1. -1. -1. -1. -1. -1 -1. -1. -1. -1. -1. -1. "
        << endl;
  }

  // STOCH
  stospec
      << "GAL-STOCH 0 -1 -1 -1 -1. -1. -1. -1. -1. -1 -1. -1. -1. -1. -1. -1. "
      << endl;

  // QSO
  if (indmin[1] > 0) {
    stospec << "QSO " << lQ.size() << " " << imasmin[1] << " 2 " << nbused
            << " " << zmin[1] << " 0 0 ";
    stospec << chimin[1] << " 0. -1 -1. -1. -1. -1. -1. -1. " << endl;

  } else {
    stospec << "QSO 0 -1 -1 -1 -1. -1. -1. -1. -1. -1 -1. -1. -1. -1. -1. -1. "
            << endl;
  }

  // STAR
  if (indmin[2] > 0) {
    stospec << "STAR " << lS.size() << " " << imasmin[2] << " 3 " << nbused
            << " 0 0 0 ";
    stospec << chimin[2] << " 0. -1 -1. -1. -1. -1. -1. -1. " << endl;

  } else {
    stospec << "STAR 0 -1 -1 -1 -1. -1. -1. -1. -1. -1 -1. -1. -1. -1. -1. -1. "
            << endl;
  }

  // write mag obs + predicted + filters (rajouter flmoy(k),flwidth(k),
  // magb(k),magfirb(k),fluxphys(k)+bused
  for (size_t l = 0; l < mab.size(); l++) {
    stospec << fixed;
    stospec << setw(13) << setprecision(2) << mab[l] << setw(13)
            << setprecision(2) << msab[l] << setw(15) << setprecision(1)
            << ((allflt[l]).lmean) << setw(15) << setprecision(1)
            << ((allflt[l]).dwidth) << " -1 -1 -1 " << busnorma[l] << " "
            << magm[l] << endl;
  }

  // write PDF
  if (pdfmap.at(11).size() != pdfmap.at(9).vPDF.size())
    cout << " Problem PDF bay and min differ" << endl;
  for (size_t l = 0; l < pdfmap.at(11).size(); l++) {
    stospec << scientific;
    stospec << setw(6) << setprecision(3) << pdfmap.at(11).xaxis[l] << setw(14)
            << pdfmap.at(11).vPDF[l] << setw(14) << pdfmap.at(9).vPDF[l]
            << endl;
  }

  // GAL: Loop over the full vector with the two vectors concatenated
  for (size_t k = 0; k < lG.size(); ++k)
    stospec << fixed << setprecision(3) << lG[k] << " " << mG[k] << endl;

  // GAL second solution: Loop over the full vector with the two vectors
  // concatenated
  for (size_t k = 0; k < lGsec.size(); ++k)
    stospec << fixed << setprecision(3) << lGsec[k] << " " << mGsec[k] << endl;

  // GAL FIR : template from the IR library
  for (size_t k = 0; k < lIR.size(); ++k)
    stospec << fixed << setprecision(3) << lIR[k] << " " << mIR[k] << endl;

  // QSO: Loop over the full vector with the two vectors concatenated
  for (size_t k = 0; k < lQ.size(); ++k)
    stospec << fixed << setprecision(3) << lQ[k] << " " << mQ[k] << endl;

  // STAR: Loop over the full vector with the two vectors concatenated
  for (size_t k = 0; k < lS.size(); ++k)
    stospec << fixed << setprecision(3) << lS[k] << " " << mS[k] << endl;

  return;
}

/*
 WRITE FULL CHI2 FILE
*/
void onesource::writeFullChi(const SEDlight& lightLib) {
  double sca;

  // open the output file
  ofstream stochi;
  string ochi = "Id" + string(spec) + ".chi";
  stochi.open(ochi.c_str());
  stochi << "# nlib z model Age Extlaw EB_V Ldust Luv Lr Lk Ldust2 Mo SFR Chi2"
         << endl;

  // Loop over all SEDs from the library
  for (size_t k = 0; k < (lightLib.red).size(); k++) {
    // Normalisation
    sca = log10(lightLib.dm[k]);
    // Write
    stochi << lightLib.nlib[k] << " ";
    stochi << lightLib.red[k] << " ";
    stochi << lightLib.nummod[k] << " ";
    stochi << lightLib.lgage[k] << " ";
    stochi << lightLib.extlawId[k] << " ";
    stochi << lightLib.ebv[k] << " ";
    // Check that the scaling and mass defined
    if ((lightLib.lgmass[k] > -100) && sca > -100) {
      stochi << lightLib.ltir[k] + sca << " ";
      stochi << lightLib.luv[k] + log10(3.e18 * 400 / pow(2300, 2)) -
                    log10(Lsol) + sca
             << " ";
      stochi << lightLib.lopt[k] + log10(3.e18 * 1000 / pow(6000, 2)) -
                    log10(Lsol) + sca
             << " ";
      stochi << lightLib.lnir[k] + log10(3.e18 * 2000 / pow(22000, 2)) -
                    log10(Lsol) + sca
             << " ";
      stochi << lightLib.lgmass[k] + sca << " ";
      stochi << lightLib.lgsfr[k] + sca << " ";
    } else {
      stochi << " -99 -99 -99 -99 -99 -99 ";
    }
    stochi << lightLib.chi2[k] << endl;
  }
  return;
}
