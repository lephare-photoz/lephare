#include <math.h>    /* pow */
#include <unistd.h>  //posix interface, prooviding path access method

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <ctime>  // date
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

// Le Phare
#ifdef _OPENMP
#include <omp.h>
#endif

#include "SED.h"        //our own class to read the keywords
#include "cosmology.h"  // in order to measure the distance modulus
#include "ext.h"  // to read the extinction curves and apply them to the SEDs when adding dust emission
#include "flt.h"  //To get BPC of reference model if MW extinction is applied
#include "globals.h"  // global variables
#include "keyword.h"  //our own class to read the keywords
#include "mag.h"  // to create the predicted magnitudes/k-corrections along the grid
#include "onesource.h"
#include "photoz_lib.h"

using namespace std;

/* Whether the output parameter file requests the given keyword. Never throws:
   an unreadable file is reported later, when the outputs are written. */
static bool outputRequests(const string& outpara, const string& keyword) {
  if (outpara == nonestring) return true;  // all keywords are written
  ifstream in(outpara.c_str());
  string line;
  while (getline(in, line)) {
    istringstream iss(line);
    string tok;
    if (iss >> tok && tok == keyword) return true;
  }
  return false;
}

/*
  Construct the photo-z run.
  1 - Analyse the keywords
  2 - Read the magnitude's library and other documentation
*/
PhotoZ::PhotoZ(keymap& key_analysed) {
  keys = key_analysed;
  imagm = 0;

  // Configuration file
  string config = key_analysed["c"].value;

  outputHeader += "####################################### \n";
  outputHeader += "# PHOTOMETRIC REDSHIFT with OPTIONS   # \n";
  outputHeader += "# Config file            : " + config + '\n';

  /* INPUT CATALOG OPTIONS  */
  // CAT_IN input catalogue
  cat = key_analysed["CAT_IN"].value;

  // INP_TYPE input type, flux or magnitude
  typm = key_analysed["INP_TYPE"].value;

  // CAT_MAG mag type AB/VEGA - AB default
  catmag = key_analysed["CAT_MAG"].split_string("AB", 1)[0];

  // CAT_FMT format of the input file MEME/MMEE - MEME default
  string meme = key_analysed["CAT_FMT"].split_string("MEME", 1)[0];
  cat_fmt = 0;
  if (meme[1] == 'M') cat_fmt = 1;

  // CAT_LINE define the line range to be considered in the input catalogue
  // NOTE: commented lines are NOT considered while reading the catalogue,
  //       so this range should be intended as the number of entries, not rows
  int rowmin_tmp = key_analysed["CAT_LINES"].split_int("0", 2)[0];
  int rowmax_tmp = key_analysed["CAT_LINES"].split_int("20000000000", 2)[1];
  rowmin = rowmin_tmp < 0 ? 0 : rowmin_tmp;
  rowmax = rowmax_tmp < 0 ? 2000000000 : rowmax_tmp;

  // ZPHOTLIB values, multiple librairies are possible,
  // number of expected values unknown in advance -> -1
  colib = key_analysed["ZPHOTLIB"].split_string("GAL_LIB", -1);
  size_t numlib = colib.size();

  // PARA_OUT output parameter file - output.para default
  outpara = key_analysed["PARA_OUT"].split_string("output.para", 1)[0];

  // CAT_OUT output  file -  zphot.out default
  outf = key_analysed["CAT_OUT"].split_string("zphot.out", 1)[0];

  // Want to display the template number on the screen
  // VERBOSE output  file -  YES default
  verbose = key_analysed["VERBOSE"].split_bool("YES", 1)[0];

  /* SECONDARY OPTIONS */

  // CAT_TYPE Type of catalogue (short: read only Id mag err; long: add context
  // zs ...) - SHORT default
  cattyp = key_analysed["CAT_TYPE"].split_string("SHORT", 1)[0];

  // ERR_SCALE Minimal uncertainties to be added in quadrature - 0.0 default
  min_err = key_analysed["ERR_SCALE"].split_double("0.0", -1);
  size_t nerr = min_err.size();

  // ERR_FACTOR Multiply the flux uncertainties by a given factor - 1.0 default
  fac_err = key_analysed["ERR_FACTOR"].split_double("1.0", -1);
  size_t nfac = fac_err.size();
  if (nerr > 1 && nfac > 1 && nfac != nerr) {
    cout << "The number of filters in ERR_SCALE and ERR_FACTOR do not "
            "correspond."
         << endl;
    cout << " Error in the keywords. " << endl;
    cout << " Stop " << endl;
  }

  // GLB_CONTEXT Global context to be used for all objects - 0 default (all
  // bands)
  gbcont = key_analysed["GLB_CONTEXT"].split_long("-99", 1)[0];

  // FORB_CONTEXT Context to reject some bands for all sources - 0 default
  contforb = key_analysed["FORB_CONTEXT"].split_long("0", 1)[0];

  /*  PRIOR  */

  // Limits the size of the library in redshift and E(B-V)
  zrange[0] = keys["Z_RANGE"].split_double("0", 2)[0];
  zrange[1] = keys["Z_RANGE"].split_double("10000", 2)[1];
  if (zrange[0] < 0 || zrange[1] < 0) {
    zrange[0] = 0;
    zrange[1] = 10000;
  }
  ebvrange[0] = keys["EBV_RANGE"].split_double("0", 2)[0];
  ebvrange[1] = keys["EBV_RANGE"].split_double("10000", 2)[1];
  if (ebvrange[0] < 0 || ebvrange[1] < 0) {
    ebvrange[0] = 0;
    ebvrange[1] = 10000;
  }

  // MAG_ABS allowed range in absolute magnitude for galaxies - 0 default
  magabsB[0] = key_analysed["MAG_ABS"].split_double("0.", 2)[0];
  magabsF[0] = key_analysed["MAG_ABS"].split_double("0.", 2)[1];
  // be sure that magabsB is the minimum value
  if (magabsB[0] > magabsF[0]) {
    double inter = magabsF[0];
    magabsF[0] = magabsB[0];
    magabsB[0] = inter;
  }

  // MAG_ABS_QSO allowed range in absolute magnitude for QSO library - 0 default
  // (all bands)
  magabsB[1] = key_analysed["MAG_ABS_QSO"].split_double("0.", 2)[0];
  magabsF[1] = key_analysed["MAG_ABS_QSO"].split_double("0.", 2)[1];
  // be sure that magabsB is the minimum value
  if (magabsB[1] > magabsF[1]) {
    double inter = magabsF[1];
    magabsF[1] = magabsB[1];
    magabsB[1] = inter;
  }

  // MAG_REF allowed range in absolute magnitude: define the band - 1 default
  babs = key_analysed["MAG_REF"].split_int("1", 1)[0];
  // Shift of 1 because of the convention (1 to start in the para, 0 in the
  // array)
  babs = babs - 1;
  if (babs < 0) {
    magabsB[0] = 99.;
    magabsF[0] = 99.;
    magabsB[1] = 99.;
    magabsF[1] = 99.;
  }

  // NZ_PRIOR prior on N(z) based on z-VVDS: I mag (the second number is in the
  // case I band is not defined) - -1 by default number of expected values could
  // be one or two
  vector<int> test = key_analysed["NZ_PRIOR"].split_int("-1", -1);
  if (test.size() == 2) {
    bp[0] = key_analysed["NZ_PRIOR"].split_int("-1", 2)[0];
    bp[1] = key_analysed["NZ_PRIOR"].split_int("-1", 2)[1];
    // Shift of 1 because of the convention (1 to start in the para, 0 in the
    // array)
    bp[0] = bp[0] - 1;
    bp[1] = bp[1] - 1;
  } else {
    bp[0] = key_analysed["NZ_PRIOR"].split_int("-1", 1)[0];
    bp[0] = bp[0] - 1;
    bp[1] = bp[0];
  }
  /* Fix redshift */
  // ZFIX  fixed the redshift based on the inoput catalogue - NO default
  zfix = key_analysed["ZFIX"].split_bool("NO", 1)[0];

  // Z_INTERP redshift interpolation between library Z-STEP
  zintp = key_analysed["Z_INTERP"].split_bool("NO", 1)[0];

  // Z_METHOD compute the absolute magnitude at a given redshift solution MED or
  // BEST - BEST by default
  string tmp = ((key_analysed["Z_METHOD"]).split_string("BEST", 1))[0];
  methz = (tmp[0] == 'M' || tmp[0] == 'm') ? true : false;

  /* search for secondary solution  */

  // DZ_WIN minimal delta z window to search - 0.25 by default
  dz_win = ((key_analysed["DZ_WIN"]).split_double("0.25", 1))[0];

  // MIN_THRES threshold to trigger the detection - 0.1 by default
  min_thres = ((key_analysed["MIN_THRES"]).split_double("0.1", 1))[0];

  // Z_FLAG_PAR parameters of the redshift quality flag, "name=value,..." -
  // NONE (defaults) by default
  want_zflag = outputRequests(outpara, "Z_FLAG");
  // The raw value is used: the comma is part of the syntax of this keyword and
  // not a list separator.
  zflag_par = FlagParams::from_string(key_analysed["Z_FLAG_PAR"].value);

  /* Output */

  // SPEC_OUT Output individual spectra - NO default
  outsp = key_analysed["SPEC_OUT"].split_string("NO", 1)[0];
  // CHI2_OUT Output the full chi2 library - NO default
  outchi = key_analysed["CHI2_OUT"].split_bool("NO", 1)[0];
  // ALL_CHI_GAL/QSO/STAR keep the chi2 of all the models of a class in
  // memory (YES), and also write them in a file (path) - NO default
  const array<string, 3> allchi_keys = {"ALL_CHI_GAL", "ALL_CHI_QSO",
                                        "ALL_CHI_STAR"};
  for (int t = 0; t < 3; t++) {
    string val = key_analysed[allchi_keys[t]].split_string("NO", 1)[0];
    allchi[t] = (val != "NO");
    allchi_out[t] = (val == "NO" || val == "YES") ? "" : val;
  }

  /* FIR Libraries */

  // FIR_LIB name of the library in IR
  vector<string> libext = (key_analysed["FIR_LIB"]).split_string("NONE", -1);
  nlibext = libext.size();
  // if the library is NONE, put the number of library at -1
  if (nlibext == 1 && libext[0] == "NONE") nlibext = 0;
  // Apply a selection in rest-frame wavelength for the fit of the zphotlib
  // library. For the moment, do it only when a FIR is in used
  if (nlibext > 0) restrict_rf = true;

  // FIR_LMIN Lambda min given in micron  (um)
  fir_lmin = key_analysed["FIR_LMIN"].split_double("7.0", 1)[0];
  // Convert into angstrom, as used internally in the code
  fir_lmin = fir_lmin * 10000.;

  // FIR_CONT context for the far-IR
  fir_cont = key_analysed["FIR_CONT"].split_long("-1", 1)[0];

  // FIR_SCALE context of the bands used for the rescaling in IR
  fir_scale = key_analysed["FIR_SCALE"].split_long("-1", 1)[0];

  // FIR_FREESCALE possible free rscaling in IR, when several bands. Otherwise,
  // model imposed by its LIR
  string fir_frsc = key_analysed["FIR_FREESCALE"].split_string("NO", 1)[0];

  // FIR_SUBSTELLAR remove the stellar component
  bool substar = key_analysed["FIR_SUBSTELLAR"].split_bool("NO", 1)[0];

  // MABS_METHOD method to compute the absolute magnitudes
  method = key_analysed["MABS_METHOD"].split_int("0", -1)[0];

  // MABS_CONTEXT context for method 1
  magabscont = key_analysed["MABS_CONTEXT"].split_long("0", -1);

  // MABS_REF reference filter in case of mag abs method 2
  bapp = key_analysed["MABS_REF"].split_int("1", -1);
  // Need to substract one because the convention in the .para file
  // start at 1, but 0 in the code
  for (auto& tmp : bapp) tmp--;

  // MABS_ZBIN give the redshift bins corresponding to MABS_FILT
  // MABS_FILT choose filters per redshift bin (MABS_ZBIN) if method 4
  bappOp = key_analysed["MABS_FILT"].split_int("1", -1);
  int nbBinZ = int(bappOp.size());
  zbmin = key_analysed["MABS_ZBIN"].split_double("0", nbBinZ + 1);
  zbmin.erase(zbmin.end() - 1);
  zbmax = key_analysed["MABS_ZBIN"].split_double("6", nbBinZ + 1);
  zbmax.erase(zbmax.begin(), zbmax.begin() + 1);

  /* PDZ OUTPUT */
  // PDZ_OUT pdz output file
  outpdz = (key_analysed["PDZ_OUT"]).split_string(nonestring, 1)[0];
  // PDZ_TYPE type of PZD (BAY_ZG,BAY_ZQ,MIN_ZG,MIN_ZQ,MASS,SFR,SSFR,AGE)
  pdftype = ((key_analysed["PDZ_TYPE"]).split_string("BAY_ZG", -1));

  // ADD_EMLINES
  // minimum and maximum models to add emission lines
  emMod.push_back(key_analysed["ADD_EMLINES"].split_int("-9999", 2)[0]);
  emMod.push_back(key_analysed["ADD_EMLINES"].split_int("-9999", 2)[1]);

  // RF_COLORS compute 2 rest-frame colors and associated errorbars
  vector<int> fltColRF = key_analysed["RF_COLORS"].split_int("-1", 4);
  // Need to substract one because the convention in the .para file start at 1,
  // but 0 in the code
  if (fltColRF.size() > 1) {
    for (int k = 0; k < 4; k++) fltColRF[k]--;
  }
  // M_REF compute the absolute magnitudes and associated errorbars
  int fltREF = key_analysed["M_REF"].split_int("0", -1)[0];
  // Need to substract one because the convention in the .para file start at 1,
  // but 0 in the code
  if (fltREF > 0) {
    fltREF--;
  }

  // EXTINCTION OF THE MILKY WAY
  string red_type =
      key_analysed["APPLY_MW_EXTINCTION"].split_string("NO", 1)[0];
  // If it is GALAMETZ we compute per model values
  if (red_type == "GALAMETZ") mw_galametz = true;
  // If it is CLASSIC we correct the observed magnitudes, without considering
  // model dependence
  if (red_type == "CLASSIC") mw_classic_extinction = true;

  // read the keywords associated to these two both options
  mwExtCurve = (key_analysed["EXT_MW_CURVE"]).split_string("CARDELLI", 1)[0];
  ext milkyWayExtinction(mwExtCurve);
  if (mw_galametz || mw_classic_extinction) {
    if (milkyWayExtinction.name != "CARDELLI") {
      milkyWayExtinction.read(
          lepharedir + "/ext/" +
          key_analysed["EXT_MW_CURVE"].split_string("CARDELLI", 1)[0]);
    } else {
      double lmin = 300.;
      double lmax = 10000000;
      double lextg, extg;

      // computes the galactic extinction
      double dlbd = (lmax - lmin) / 10000.;
      for (int i = 0; i < 10001; i++) {
        lextg = lmin + double(i) * dlbd;
        extg = cardelli_law(lextg);
        milkyWayExtinction.add_element(lextg, extg);
      }
    }
  }
  // Additional information only for Galametz
  if (mw_galametz) {
    // set the reddening from the albd vals, the bpc, and the target model
    mw_ref_mod = (key_analysed["MW_REFERENCE_MODEL"])
                     .split_string("sed/STAR/PICKLES/b5i.sed", 1)[0];
  }
  // Could decide to apply a single MW E(B-V) to the full catalogue rather than
  // one per source
  mw_global_ebv = ((key_analysed["MW_GLOBAL_EBV"]).split_double("-1", 1))[0];
  if (mw_global_ebv >= 0) one_mw_ebv = true;

  /*
    INFO PARAMETERS ON SCREEN AND DOC
  */

  outputHeader += "# CAT_IN                 : " + cat + '\n';
  outputHeader += "# CAT_OUT                : " + outf + '\n';
  outputHeader += "# CAT_LINES              : " + to_string(rowmin) + ' ' +
                  to_string(rowmax) + '\n';
  outputHeader += "# PARA_OUT               : " + outpara + '\n';
  outputHeader += "# INP_TYPE               : " + typm + '\n';
  outputHeader += "# CAT_FMT[0:MEME 1:MMEE] : " + to_string(cat_fmt) + '\n';
  outputHeader += "# CAT_MAG                : " + catmag + '\n';
  outputHeader += "# ZPHOTLIB               : ";
  for (size_t k = 0; k < numlib; k++) {
    outputHeader += colib[k] + ' ';
  };
  outputHeader += '\n';
  outputHeader += "# APPLY_MW_EXTINCTION    : " + red_type + '\n';
  if (mw_galametz || mw_classic_extinction) {
    outputHeader +=
        "# MW_GLOBAL_EBV          : " + to_string(mw_global_ebv) + '\n';
  }
  outputHeader += "# FIR_LIB                : ";
  for (size_t k = 0; k < nlibext; k++) {
    outputHeader += libext[k] + ' ';
  };
  outputHeader += '\n';
  outputHeader +=
      "# FIR_LMIN               : " + to_string(fir_lmin / 10000.) + '\n';
  outputHeader += "# FIR_CONT               : " + to_string(fir_cont) + '\n';
  outputHeader += "# FIR_SCALE              : " + to_string(fir_scale) + '\n';
  outputHeader += "# FIR_FREESCALE          : " + fir_frsc + '\n';
  outputHeader += "# FIR_SUBSTELLAR         : " + bool2string(substar) + '\n';
  outputHeader += "# ERR_SCALE              : ";
  for (auto& err : min_err) {
    outputHeader += to_string(err) + ' ';
  };
  outputHeader += '\n';
  outputHeader += "# ERR_FACTOR             : ";
  for (auto& err : fac_err) {
    outputHeader += to_string(err) + ' ';
  };
  outputHeader += '\n';
  outputHeader += "# GLB_CONTEXT            : " + to_string(gbcont) + '\n';
  outputHeader += "# FORB_CONTEXT           : " + to_string(contforb) + '\n';
  outputHeader += "# DZ_WIN                 : " + to_string(dz_win) + '\n';
  outputHeader += "# MIN_THRES              : " + to_string(min_thres) + '\n';
  outputHeader += "# Z_FLAG_PAR             : " + zflag_par.to_string() +
                  " (definition " + to_string(ZFLAG_DEFINITION) + ")\n";
  outputHeader += "# MAG_ABS                : " + to_string(magabsB[0]) + ' ' +
                  to_string(magabsF[0]) + '\n';
  outputHeader += "# MAG_ABS_AGN            : " + to_string(magabsB[1]) + ' ' +
                  to_string(magabsF[1]) + '\n';
  outputHeader += "# MAG_REF                : " + to_string(babs + 1) + '\n';
  outputHeader += "# NZ_PRIOR               : " + to_string(bp[0] + 1) + ' ' +
                  to_string(bp[1] + 1) + '\n';
  outputHeader += "# Z_INTERP               : " + bool2string(zintp) + '\n';
  outputHeader +=
      "# Z_METHOD               : " + string(methz ? "MED" : "BEST") + '\n';

  outputHeader += "# MABS_METHOD            : " + to_string(method) + '\n';
  outputHeader += "# MABS_CONTEXT           : ";
  for (auto& tmp : magabscont) {
    outputHeader += to_string(tmp) + ' ';
  };
  outputHeader += '\n';
  outputHeader += "# MABS_REF               : ";
  for (auto& tmp : bapp) {
    outputHeader += to_string(tmp + 1) + ' ';
  };
  outputHeader += '\n';
  // AUTO-ADAPT
  outputHeader += "# AUTO_ADAPT             : " +
                  bool2string(keys["AUTO_ADAPT"].split_bool("NO", 1)[0]) + '\n';

  // ADAPT_BAND selection in one band
  fl_auto = key_analysed["ADAPT_BAND"].split_int("1", 1)[0];
  // Need to substract one because the convention in the .para file start at 1,
  // but 0 in the code
  fl_auto--;
  outputHeader += "# ADAPT_BAND             : " + to_string(fl_auto + 1) + '\n';
  // ADAPT_LIM limit for the selection in auto-adapt
  auto_thresmin = key_analysed["ADAPT_LIM"].split_double("15", 2)[0];
  auto_thresmax = key_analysed["ADAPT_LIM"].split_double("35", 2)[1];
  outputHeader += "# ADAPT_LIM              : " + to_string(auto_thresmin) +
                  ' ' + to_string(auto_thresmax) + '\n';
  // ADAPT_ZBIN minimum and maximum redshift for the adaptation
  adzmin = key_analysed["ADAPT_ZBIN"].split_double("0.001", 2)[0];
  adzmax = key_analysed["ADAPT_ZBIN"].split_double("6", 2)[1];
  outputHeader += "# ADAPT_ZBIN             : " + to_string(adzmin) + ' ' +
                  to_string(adzmax) + '\n';

  outputHeader += "# ZFIX                   : " + bool2string(zfix) + '\n';
  outputHeader += "# SPEC_OUT               : " + outsp + '\n';
  outputHeader += "# CHI_OUT                : " + bool2string(outchi) + '\n';
  for (int t = 0; t < 3; t++) {
    string name = allchi_keys[t] + string(23 - allchi_keys[t].size(), ' ');
    string val = allchi[t] ? (allchi_out[t].empty() ? "YES" : allchi_out[t])
                           : "NO";
    outputHeader += "# " + name + ": " + val + '\n';
  }
  outputHeader += "# PDZ_OUT                : " + outpdz + '\n';
  outputHeader += "####################################### \n";

  // Write the header on the screen
  cout << outputHeader;

  /*
    PREPARE THE WORK
  */

  /* Reading input libraries */
  // typlib : 1 for GAL  / 2 for QSO / 3 for STAR
  cout << "Reading input librairies ..." << endl;
  string filtName, filtNameFIR, line;
  cout << "Read lib " << endl;
  // vector containing all SEDs
  // loop over each type of SED (star/gal/AGN)
  int ind = 0, nummodpre[3] = {0, 0, 0};

  // Open the galaxies last to keep the grid z of their library
  for (size_t j = numlib; j > 0; j--) {
    read_lib(fullLib, ind, nummodpre, colib[j - 1], filtName, emMod, babs);
  }
  cout << "Read lib out " << endl;

  // reading FIR SED libraries
  // loop over each type of SED (star/gal/AGN)
  int indFIR = 0, nummodpreFIR[3];

  // Infrared library
  for (size_t j = nlibext; j > 0; j--) {
    read_lib(fullLibIR, indFIR, nummodpreFIR, libext[j - 1], filtNameFIR, emMod,
             babs);
  }
  cout << "Done reading the FIR lib " << endl;

  // we need to define a zgrid singleton in case zphota ends up
  // running with only STAR templates.
  if (gridz.size() < 2) gridz = {0.};

  /* Reading filters */
  allFilters = read_doc_filters(filtName);
  imagm = allFilters.size();

  /* Reading additional filters in which to compute the magnitude*/
  string filtNameAdd =
      (key_analysed["ADDITIONAL_MAG"]).split_string("none", 1)[0];
  if (filtNameAdd != "none" && filtNameAdd != "NONE") {
    allFiltersAdd = read_doc_filters(filtNameAdd);
  }

  /*
    Reddening of the Milky Way depending on the options
  */
  reddening.resize(fullLib.size(), vector<double>(imagm, 0.));
  mw_classic_extinction_values.resize(allFilters.size(), 0.);
  // Define the reddening correction to be applied model by model in case of
  // Galametz method
  if (mw_galametz) {
    // Get the SED
    SED mw_ref_model_sed("ReferenceModel", -1, "S");
    mw_ref_model_sed.read(lepharedir + "/" + mw_ref_mod);
    mw_ref_model_sed.compute_milky_way_extinction(milkyWayExtinction,
                                                  allFilters);
    // Compute the ebv for the reference model to scale the Band-Pass
    // Corrections
    const auto& refBPC = mw_ref_model_sed.band_pass_correction;
    if (std::abs(refBPC) < 1e-12) {
      throw std::runtime_error(
          "refBPC is effectively zero. Check the reference model SED "
          "(MW_REFERENCE_MODEL: " +
          mw_ref_mod +
          ") and the Milky Way extinction curve "
          "(EXT_MW_CURVE : " +
          milkyWayExtinction.name + ").");
    }

    // 10000 for the threshold is a generic default from Claude.ai.
    // It may need optimization through profiling
#pragma omp parallel for schedule(static) if (fullLib.size() > 10000)
    for (size_t i = 0; i < fullLib.size(); i++) {
      // Scale every SED BPC by the reference model BPC, and compute the
      // reddening in each band
      auto& sed = fullLib[i];
      const auto& mw = sed->milky_way_extinction;
      // Check that the number of filters used to compute the extinction
      // in the library matches the number of filters in the input
      if (imagm != mw.size()) {
        throw runtime_error(
            "Option MW dust correction is used with galametz, but "
            "the number of filters used to compute the extinction in "
            "the library do not match the number of filters in the input.");
      }
      double bpc_i = sed->band_pass_correction;
      double scaled_bpc_i = bpc_i / refBPC;  // updated BPC
      sed->band_pass_correction = scaled_bpc_i;

      // tell the compiler that there is no risk of aliased vector element
      // use inverse of scaled_bpc_i as divide is much more expensive than
      // multiply and can even block vectorization
      double inv_scaled_bpc_i = 1.0 / scaled_bpc_i;
      double* __restrict out = reddening[i].data();
      const double* __restrict in = mw.data();
      // explicit directive for good measure
#pragma omp simd
      for (size_t j = 0; j < imagm; j++) {
        reddening[i][j] = mw[j] * inv_scaled_bpc_i;
      }
    }
  } else if (mw_classic_extinction) {
    // If we apply the MW extinction in a classic way, we need to compute the
    // extinction curve for each filter and apply it to the observations prior
    // to the fit.
    if (milkyWayExtinction.name != "CARDELLI") {
      for (size_t j = 0; j < allFilters.size(); j++) {
        mw_classic_extinction_values[j] =
            compute_filter_extinction(allFilters[j], milkyWayExtinction);
      }
    } else {
      for (size_t j = 0; j < allFilters.size(); j++) {
        mw_classic_extinction_values[j] = 3.1 * cardelli_ext(allFilters[j]);
      }
    }
  }

  // Decide if the uncertainties on the rest-frame colors should be analysed
  colAnalysis =
      ((fltColRF[0] >= 0) && (fltColRF[1] >= 0) && (fltColRF[2] >= 0) &&
       (fltColRF[3] >= 0) && (fltColRF[0] < imagm) && (fltColRF[1] < imagm) &&
       (fltColRF[2] < imagm) && (fltColRF[3] < imagm) && (fltREF >= 0));

  /* Create a 2D array with the predicted flux,
  and a light structure of SED
  Done to improve the performance in the fit*/
  flux.resize(fullLib.size(), vector<double>(imagm, 0.));
  flux_no_mw.resize(fullLib.size(), vector<double>(imagm, 0.));

  zLib.resize(fullLib.size(), -99.);
  fluxIR.resize(fullLibIR.size(), vector<double>(imagm, 0.));
  zLibIR.resize(fullLibIR.size(), -99.);
  int index_z0;
  double colRF1, colRF2, magRFref;
  array<double, 3> colRF;
  for (size_t i = 0; i < fullLib.size(); i++) {
    // Add rest-frame colors to the light library
    if (colAnalysis) {
      index_z0 = fullLib[i]->index_z0;
      colRF1 = fullLib[index_z0]->mag[fltColRF[0]] -
               fullLib[index_z0]->mag[fltColRF[1]];
      colRF2 = fullLib[index_z0]->mag[fltColRF[2]] -
               fullLib[index_z0]->mag[fltColRF[3]];
      magRFref = fullLib[index_z0]->mag[fltREF];
      colRF = {colRF1, colRF2, magRFref};
    } else {
      colRF = {INVALID_MAG, INVALID_MAG, INVALID_MAG};
    }
    // Add the the SED to the light library
    lightLib.push_sed(*fullLib[i], colRF);
    // Position of the template within its class, for ALL_CHI_*
    allchi_pos.push_back(allchi_size[fullLib[i]->nlib]++);
  }
// Convert the magnitude library in flux
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  // Initialize the chi2
  for (size_t i = 0; i < fullLib.size(); i++) {
    double redin = fullLib[i]->red;
    // Loop over the filters
    for (size_t k = 0; k < allFilters.size(); k++) {
      flux[i][k] = mag2flux(fullLib[i]->mag[k]);
      // Switch the predicted flux at -1 to dismiss the band in the chi2
      // computation
      if (restrict_rf && (allFilters[k].lmean / (1 + redin)) > fir_lmin)
        flux[i][k] = -1.;
    }
    // create a vector with the redshift of the library
    zLib[i] = redin;
  }

  // Preparation for Galametz
  if (mw_galametz) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    // Initialize the chi2
    for (size_t i = 0; i < fullLib.size(); i++) {
      // Loop over the filters
      for (size_t k = 0; k < allFilters.size(); k++) {
        // In case of Galametz method, save the unreddedned MW flux
        flux_no_mw[i][k] = flux[i][k];
        // If Galametz with one MW value, correct the lib once
        if (one_mw_ebv) {
          double factor = pow(10.0, reddening[i][k] * mw_global_ebv * 0.4);
          flux[i][k] = flux_no_mw[i][k] / factor;
        }
      }
    }
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (size_t i = 0; i < fullLibIR.size(); i++) {
    for (size_t k = 0; k < allFilters.size(); k++) {
      fluxIR[i][k] = mag2flux(fullLibIR[i]->mag[k]);
    }
    zLibIR[i] = fullLibIR[i]->red;
  }
}

keymap read_keymap_from_doc(const string libName) {
  // List of the keywords to be found in the mag_gal doc output.
  string list_keywords[] = {
      "LIB_TYPE", "NUMBER_ROWS", "FILTER_FILE", "FILTERS",     "EM_LINES",
      "LIB_NAME", "NUMBER_SED",  "Z_STEP",      "COSMOLOGY",   "EXTINC_LAW",
      "EB_V",     "MOD_EXTINC",  "Z_FORM",      "MW_GALAMETZ", "EXT_MW_CURVE"};
  // Number of keywords
  int nb_doc_key = (int)(sizeof(list_keywords) / sizeof(list_keywords[0]));
  cout << "Number of keywords to be read in the doc: " << nb_doc_key << endl;

  // Find the reference keywords within the command line + config file -> store
  // them into a vector
  string docOutFile = lepharework + "/lib_mag/" + libName + ".doc";
  // Check the exitence of the file. Stop if doesn't exist
  if (access(docOutFile.c_str(), F_OK) == -1) {
    throw invalid_argument("The doc file " + docOutFile +
                           " does not exist. Stop.");
  }
  // need to create an array of char pointer, exactly as argv, in order to use
  // analyse_keywords
  char* writable = new char[docOutFile.size() + 1];
  copy(docOutFile.begin(), docOutFile.end(), writable);
  writable[docOutFile.size()] = '\0';
  char* argv[] = {(char*)"bid", (char*)"-c", writable, NULL};
  keymap key_analysed = analyse_keywords(2, argv, list_keywords, nb_doc_key);
  delete[] writable;
  return key_analysed;
}

void PhotoZ::check_consistency(keymap& keys) {
  string valc = keys["LIB_TYPE"].split_string("GALAXY", 1)[0];
  // if we are not looking at a STAR library, we need
  // to assert that cosmology and z grids have been defined identically
  // when building the input libraries with mag_gal
  if (valc[0] != 'S' && valc[0] != 's') {
    vector<double> cosmo_keys = keys["COSMOLOGY"].split_double("70", 3);
    double h0 = cosmo_keys[0];
    double om0 = cosmo_keys[1];
    double l0 = cosmo_keys[2];
    vector<double> zstep_keys = keys["Z_STEP"].split_double("0.1", 3);
    double zstep = zstep_keys[0];
    double zmin = zstep_keys[1];
    double zmax = zstep_keys[2];
    if (gridz.size() == 0) {
      lcdm = cosmo(h0, om0, l0);
      gridz = zgrid(zstep, zmin, zmax);
    } else {
      cosmo lcdm2(h0, om0, l0);
      vector<double> gridz2 = zgrid(zstep, zmin, zmax);
      if (lcdm2 != lcdm || gridz2 != gridz) {
        throw runtime_error(
            "Cosmology and redshift grids parameters are not "
            "consistent in the input libraries!");
      }
    }
  }
  // Check consistency between MW galametz options for library and photoz
  bool mw_galametz_lib = keys["MW_GALAMETZ"].split_bool("NO", 1)[0];
  string mw_curve_lib = ((keys["EXT_MW_CURVE"]).split_string("NONE", 1))[0];
  // Check that GALAMETZ can be applied
  if (mw_galametz) {
    if (!mw_galametz_lib) {
      throw runtime_error(
          "Galametz MW option not used during building library "
          "Can not be use now!");
    } else if (strncasecmp(mw_curve_lib.c_str(), mwExtCurve.c_str(), 4) != 0) {
      cout << "Library MW extinction curve " << mw_curve_lib << endl;
      cout << "Photoz MW extinction curve " << mwExtCurve << endl;
      throw runtime_error(
          "Not the same EXT_MW_CURVE used during building library "
          "And the one you want to use now!");
    }
  }
}

/*
  Read the magnitude library
*/
void PhotoZ::read_lib(vector<SED*>& libFull, int& ind, int nummodpre[3],
                      const string libName, string& filtname, vector<int> emMod,
                      int& babs) {
  keyword oneel;
  vector<keyword> key_doc;
  string line;

  // get the keywords from the saved doc files in order to ensure library
  // consistency
  keymap key_analysed = read_keymap_from_doc(libName);
  // build cosmology and gridz, and verify that they are identical across GAL
  // and QSO libraries
  check_consistency(key_analysed);

  // LIB_TYPE type of library GAL/QSO/STAR
  string valc = ((key_analysed["LIB_TYPE"]).split_string("GALAXY", 1))[0];
  // FILTER_FILE
  filtname = ((key_analysed["FILTER_FILE"]).split_string("filters.dat", 1))[0];
  // EM_LINES
  string emlines = ((key_analysed["EM_LINES"]).split_string("NO", 1))[0];
  // MW GALAMETZ
  bool mw_galametz_lib = key_analysed["MW_GALAMETZ"].split_bool("NO", 1)[0];
  // MW EXTINCTION CURVE
  string mw_curve_lib =
      ((key_analysed["EXT_MW_CURVE"]).split_string("NONE", 1))[0];
  // EXTINC_LAW"
  vector<string> extlaw =
      (key_analysed["EXTINC_LAW"]).split_string("calzetti.dat", -1);
  int nextlaw = int(extlaw.size());
  // EB_V
  vector<double> ebv = (key_analysed["EB_V"]).split_double("0", -1);
  // MOD_EXTINC
  vector<int> modext =
      (key_analysed["MOD_EXTINC"]).split_int("0,0", nextlaw * 2);

  // Z_FORM
  vector<double> zf = (key_analysed["Z_FORM"]).split_double("10000", -1);

  /*  LIBRARY */

  // read the library in binary file
  string binLibFile = lepharework + "/lib_mag/" + libName + ".bin";
  cout << "Reading library: " << binLibFile << endl;
  ifstream slibIn(binLibFile.c_str(), ios::binary);
  if (!slibIn) {
    throw invalid_argument("Library doesn't exist ");
  }

  // find the end of the stream for the binary input file
  slibIn.seekg(0, slibIn.end);
  long length = slibIn.tellg();
  slibIn.seekg(0, slibIn.beg);
  // read each step in the library in the binary file
  // and store it as a SED
  int ind0 = 0;
  vector<double> mag_z0;
  // A template at z=0 has no distance modulus: the absolute magnitude derived
  // from mag0 is shifted by the one of a fraction of the first redshift step.
  // The shift is absorbed in mag0 once and for all, see below. Stars have no
  // absolute magnitude prior, and no cosmology to rely on (see
  // check_consistency).
  const bool is_star = (valc[0] == 'S' || valc[0] == 's');
  // (0.01/20 if the redshift grid has a single point)
  const double zref = (gridz.size() > 1 ? gridz[1] : 0.01) / 20.;
  const double distmod_z0 = is_star ? 0. : lcdm.distMod(zref);

  while (slibIn.tellg() < length) {
    SED* oneSED;

    if (valc[0] == 'G' || valc[0] == 'g') {
      oneSED = new GalSED("bid.dat", 0);
      // If emission lines used, only for galaxies
      if (emlines[0] == 'P' || emlines[0] == 'E') oneSED->has_emlines = true;
    } else if (valc[0] == 'Q' || valc[0] == 'q') {
      oneSED = new QSOSED("bid.dat", 0);
    } else if (valc[0] == 'S' || valc[0] == 's') {
      oneSED = new StarSED("bid.dat", 0);
    } else {
      throw invalid_argument("There is no such SED type defined: " + valc);
    }

    if (mw_galametz_lib) {
      oneSED->has_mw_galametz = true;
    }

    // read each SED in the library binary file
    oneSED->readMagBin(slibIn);

    // Keep in the library only redshift or EBV in of the prior range (except 0
    // in all cases).
    if ((oneSED->red >= zrange[0] && oneSED->red <= zrange[1]) ||
        oneSED->red < 1.e-20) {
      if ((oneSED->ebv >= ebvrange[0] && oneSED->ebv <= ebvrange[1]) ||
          oneSED->ebv < 1.e-20) {
        // Case in which we add the emission lines (only for galaxies), if
        // option turned on
        if ((valc[0] == 'G' || valc[0] == 'g') &&
            (emlines[0] == 'P' || emlines[0] == 'E')) {
          // Check if we are well in the considered model range to add lines
          if (emMod[0] >= 0 && emMod[1] >= 0 && (oneSED->nummod) >= emMod[0] &&
              (oneSED->nummod) <= emMod[1]) {
            oneSED->sumEmLines();
          } else {
            // Loop over the lines: put them at 0 since out of the considered
            // model range
            if (oneSED->red == 0) {
              for (int k = 0; k < 65; k++) {
                oneSED->fac_line[k].val = 0.;
              }
            }
          }
        }
        // Index la SED
        (oneSED->index) = ind;
        // keep the index and mag at z=0
        if (oneSED->red == 0) {
          ind0 = oneSED->index;
          // Keep the magnitude in each band
          mag_z0.clear();
          for (auto mag : oneSED->mag) mag_z0.push_back(mag);
        }
        // Store the index at z=0 in the SED
        oneSED->index_z0 = ind0;
        // Store the magnitude in the band used for the prior, i.e. the
        // absolute magnitude of the template for a unit normalisation. For a
        // template at z=0 the distance modulus convention is included.
        oneSED->mag0 = mag_z0[babs];
        if (oneSED->red < 1.e-10) oneSED->mag0 -= distmod_z0;
        // Recompute the kcorr because of the emission lines not included in
        // mag_gal
        oneSED->kcorrec(mag_z0);
        // Add the model number of the previous library, for each library
        oneSED->nummod += nummodpre[oneSED->nlib];
        // Add a new SED to the output
        libFull.push_back(oneSED);
        ind++;
      }
    }
  }
  // keep the last model number to start the numbering with it at the next
  // library
  nummodpre[libFull.back()->nlib] = (libFull.back())->nummod;
  slibIn.close();
  cout << " Done with the library reading with " << libFull.size()
       << " SED read. " << endl;
}

/*
   read the keywords of the ouput parameter file
*/
vector<string> readOutKeywords(const string outpara) {
  ifstream stoutpara;
  string lit;
  vector<string> vecKey;
  int nbLines = 0;
  bool inString = false;

  // check PARA_OUT config parameter
  if (outpara == nonestring) {
    cout << "WARNING: PARA_OUT not set or set to NONE, output will contain all "
            "the parameters resulting from the fit."
         << endl;
    return readOutKeywords(lepharedir + "/alloutputkeys.txt");
  } else {
    // open the output parameter file into a stream
    stoutpara.open(outpara.c_str());
    if (!stoutpara) {
      throw invalid_argument(
          "Incorrect setting for PARA_OUT: can't open output parameter file " +
          outpara);
    }

    // using a set to find and discard duplicates
    set<string> tmp;

    // Take the stream line by line
    while (getline(stoutpara, lit)) {
      // If the first character of the line is not #
      if (check_first_char(lit)) {
        // put the line into the stream ss again
        stringstream ss(lit);
        string fakeString;

        // fill the lambda/trans values of the SED
        ss >> fakeString;

        if (fakeString == "STRING_INPUT") {
          inString = true;
          continue;
        }
        if (fakeString == "Z_QSO") {
          fakeString = "ZQ_BEST";
        }
        //_ML is legacy, replaced by _MED
        string deprecated = "_ML";
        size_t start = fakeString.find(deprecated);
        if (start != string::npos) {
          fakeString.replace(start, deprecated.length(), "_MED");
        }
        // If insertion to the set occurs, then
        // it is not a duplicate; res.second is bool true if
        // insertion occurred
        auto res = tmp.insert(fakeString);
        if (res.second) {
          vecKey.push_back(fakeString);
          nbLines++;
        }
      }
    }
  }

  if (nbLines == 0) cout << "No keyword for the output parameter file " << endl;

  // Put "STRING_INPUT" at the end
  if (inString) vecKey.push_back("STRING_INPUT");

  // Close the stream
  stoutpara.close();

  return vecKey;
}

/*
  create the format to be included in the header
*/
string PhotoZ::prep_header(vector<string> outkeywords) {
  const int imagm = allFilters.size();
  const int imagmAdd = int(allFiltersAdd.size());
  int numCol = 1;
  string form = "# Format: \n#";

  // Loop over each keyword
  for (const auto& outkey : outkeywords) {
    for (const string k : {"IDENT", "CONTEXT", "NBAND_USED", "NBAND_ULIM",
                           "Z_FLAG", "ZSPEC", "STRING_INPUT"}) {
      if (outkey == k) {
        form += " " + k + " " + to_string(numCol);
        numCol++;
      }
    }

    for (const string k : {"Z", "ZQ"}) {
      for (const string k1 : {"BEST", "MED", "MODE"}) {
        for (const string k2 : {"", "68_LOW", "68_HIGH", "90_LOW", "90_HIGH",
                                "99_LOW", "99_HIGH"}) {
          if (outkey == k + "_" + k1 + k2) {
            form += " " + outkey + " " + to_string(numCol);
            numCol++;
          }
        }
      }
    }

    for (const string k :
         {"MOD", "EXTLAW", "EBV", "MASS", "LDUST", "LUM_TIR", "LUM_NUV",
          "LUM_R", "LUM_K", "PDZ", "CHI", "SCALE", "AGE", "SFR", "SSFR"}) {
      if (outkey == k + "_BEST") {
        form += " " + outkey + " " + to_string(numCol);
        numCol++;
      }
    }

    for (const string k : {"MAG_OBS", "ERR_MAG_OBS", "MAG_MOD", "MABS_FILT",
                           "K_COR", "MAG_ABS", "EMAG_ABS"}) {
      if (outkey == k + "()") {
        form += " " + outkey + to_string(numCol);
        numCol += imagm;
        form += "-" + to_string(numCol - 1);
      }
    }

    for (const string k : {
             "MAG_PRED",
             "ABSMAG_PRED",
         }) {
      if (outkey == k + "()" && imagmAdd != 0) {
        form += " " + outkey + to_string(numCol);
        numCol += imagmAdd;
        form += "-" + to_string(numCol - 1);
      }
    }

    if (outkey == "EM_FLUX()") {
      form += " EM_FLUX() " + to_string(numCol);
      numCol += 65;
      form += "-" + to_string(numCol - 1);
    }

    for (const string k :
         {"MOD_QSO", "MOD_STAR", "CHI_QSO", "CHI_STAR", "SCALE_QSO",
          "SCALE_STAR", "LIMITS_ZMAX", "LIMITS_MFAINT"}) {
      if (outkey == k) {
        form += " " + k + " " + to_string(numCol);
        numCol++;
      }
    }

    for (const string k :
         {"MOD", "EXTLAW", "Z", "EBV", "PDZ", "CHI", "SCALE", "AGE"}) {
      if (outkey == k + "_SEC") {
        form += " " + outkey + " " + to_string(numCol);
        numCol++;
      }
    }

    for (const string k1 : {"AGE", "LDUST", "LUM_TIR", "MASS", "SFR", "SSFR",
                            "COL1", "COL2", "MREF"}) {
      for (const string k2 : {"MED", "INF", "SUP"}) {
        if (outkey == k1 + "_" + k2) {
          form += " " + outkey + " " + to_string(numCol);
          numCol++;
        }
      }
    }

    for (const string k1 : {"EM_FLUX", "EM_EW"}) {
      for (const string k2 :
           {"LYA", "OII", "HB", "OIIIA", "OIIIB", "HA", "SIIIA", "SIIIB"}) {
        if (outkey == k1 + "_" + k2) {
          form += " " + outkey + " " + to_string(numCol);
          numCol++;
        }
      }
    }
  }
  form += '\n';

  ////////////////////////////////////////////////////////////////////////
  // Format for topcat
  form += "# Format topcat: \n#";
  for (const auto& outkey : outkeywords) {
    for (const string k : {"IDENT", "CONTEXT", "NBAND_USED", "NBAND_ULIM",
                           "Z_FLAG", "ZSPEC", "STRING_INPUT"}) {
      if (outkey == k) {
        form += " " + k + " ";
      }
    }

    for (const string k : {"Z", "ZQ"}) {  // ML is legacy, replaced by MED
      for (const string k1 : {"BEST", "ML", "MED", "MODE"}) {
        for (const string k2 : {"", "68_LOW", "68_HIGH", "90_LOW", "90_HIGH",
                                "99_LOW", "99_HIGH"}) {
          if (outkey == k + "_" + k1 + k2) {
            form += " " + outkey + " ";
          }
        }
      }
    }
    // legacy
    if (outkey == "Z_QSO") {
      form += " ZQ_BEST ";
    }

    for (const string k :
         {"MOD", "EXTLAW", "EBV", "MASS", "LDUST", "LUM_TIR", "LUM_NUV",
          "LUM_R", "LUM_K", "PDZ", "CHI", "SCALE", "AGE", "SFR", "SSFR"}) {
      if (outkey == k + "_BEST") {
        form += " " + outkey + " ";
      }
    }

    for (const string k : {"MAG_OBS", "ERR_MAG_OBS", "MAG_MOD", "MABS_FILT",
                           "K_COR", "MAG_ABS", "EMAG_ABS"}) {
      if (outkey == k + "()") {
        for (int l = 0; l < imagm; l++) form += " " + k + to_string(l) + " ";
      }
    }

    for (const string k : {
             "MAG_PRED",
             "ABSMAG_PRED",
         }) {
      if (outkey == k + "()") {
        for (int l = 0; l < imagmAdd; l++) form += " " + k + to_string(l) + " ";
      }
    }

    if (outkey == "EM_FLUX()") {
      for (int l = 0; l < 65; l++) form += " EM_FLUX" + to_string(l) + " ";
    }

    for (const string k :
         {"MOD_QSO", "MOD_STAR", "CHI_QSO", "CHI_STAR", "SCALE_QSO",
          "SCALE_STAR", "LIMITS_ZMAX", "LIMITS_MFAINT"}) {
      if (outkey == k) {
        form += " " + k + " ";
      }
    }

    for (const string k :
         {"MOD", "EXTLAW", "Z", "EBV", "PDZ", "CHI", "SCALE", "AGE"}) {
      if (outkey == k + "_SEC") {
        form += " " + outkey + " ";
      }
    }

    for (const string k1 : {"AGE", "LDUST", "LUM_TIR", "MASS", "SFR", "SSFR",
                            "COL1", "COL2", "MREF"}) {
      for (const string k2 : {"MED", "INF", "SUP"}) {
        if (outkey == k1 + "_" + k2) {
          form += " " + outkey + " ";
        }
      }
    }

    for (const string k1 : {"EM_FLUX", "EM_EW"}) {
      for (const string k2 :
           {"LYA", "OII", "HB", "OIIIA", "OIIIB", "HA", "SIIIA", "SIIIB"}) {
        if (outkey == k1 + "_" + k2) {
          form += " " + outkey + " ";
        }
      }
    }

  }  // for loop on outkeywords
  form += '\n';

  return form;
}

/*
 READ THE SOURCE IN THE INPUT CATALOGUE, CHOICE BETWEEN VARIOUS FORMATS
*/
void PhotoZ::readsource(onesource* src, const string line) {
  double dab, dsab;

  // put the line into the stream ss
  stringstream ss(line);
  // Read the identifiant
  ss >> src->spec;

  // Read the flux/mag and associated errors
  if (cat_fmt == 0) {  // Case mag err mag err MEME

    // Loop over each filter and store the flux+err
    for (int k = 0; k < imagm; k++) {
      ss >> dab >> dsab;
      src->ab.push_back(dab);
      src->sab.push_back(dsab);
    }

  } else {  // Case mag mag err err MMEE

    // Loop over each filter and store the flux
    for (int k = 0; k < imagm; k++) {
      ss >> dab;
      src->ab.push_back(dab);
    }

    // Loop over each filter and store the errors
    for (int k = 0; k < imagm; k++) {
      ss >> dsab;
      src->sab.push_back(dsab);
    }
  }

  // Read the context/spec-z/final string in case of the LONG format
  if (cattyp[0] == 'L' || cattyp[0] == 'l') {
    ss >> src->cont;            // context
    ss >> src->zs;              // spectro-z
    getline(ss, src->str_inp);  // store the end of the file into a string
  }

  return;
}

/*
  read the sources which are used for the adaotation of the zero-points
 */
vector<onesource*> PhotoZ::read_autoadapt_sources() {
  string line;
  // Vector of the objects with a spec-z
  vector<onesource*> adaptSources;
  ifstream sin(cat.c_str());
  // Read all the sources for auto-adapt, store them
  int nobj = 0;
  while (getline(sin, line)) {
    // If the first character of the line is not #
    if (check_first_char(line)) {
      // Construct one objet
      onesource* oneObj = yield(nobj, line);
      oneObj->set_verbosity(verbose);

      // Keep only sources with a spectroscopic redshift
      if (oneObj->zs > adzmin && oneObj->zs < adzmax) {
        // Keep all the objects within a vector if in the right mag range
        double magSel;
        if (oneObj->ab[fl_auto] > 0)
          magSel = oneObj->mab[fl_auto];
        else
          magSel = HIGH_MAG;
        if (magSel > auto_thresmin && magSel < auto_thresmax) {
          nobj++;
          adaptSources.push_back(oneObj);
        } else {
          delete oneObj;
        }
      } else {
        delete oneObj;
      }
    }
  }

  // Read external file with MW EBV
  this->read_mw_ebv(adaptSources);
  // Read external file with redshifts
  this->read_externalz(adaptSources);

  return adaptSources;
}

/*
  Check if the source belong to the auto-adapt sample
 */
bool PhotoZ::belong_autoadapt(onesource* src) {
  bool belongauto = false;

  // Keep only sources with a spectroscopic redshift in the range
  if (src->zs > adzmin && src->zs < adzmax) {
    // extract the magnitude in the fl_auto filter
    double magSel;
    if (src->ab[fl_auto] > 0)
      magSel = src->mab[fl_auto];
    else
      magSel = HIGH_MAG;
    // Keep all the objects in the mag range
    if (magSel > auto_thresmin && magSel < auto_thresmax) {
      belongauto = true;
    }
  }

  return belongauto;
}

/*
   Decide which offsets to be used depending on the AUTO_ADAPT and
   APPLY_SYSSHIFT option
*/
vector<double> PhotoZ::compute_offsets(vector<onesource*> adaptSources) {
  // Offsets stored in a0
  vector<double> a0;

  // Check if autoadapt
  bool autoadapt = keys["AUTO_ADAPT"].split_bool("NO", 1)[0];
  // APPLY_SYSSHIFT shift to be applied in each filter.
  shifts0 = (keys["APPLY_SYSSHIFT"]).split_double("0.", -1);

  // If APPLY_SYSSHIFT exists, use the associated values and turn off auto-adapt
  if (shifts0.size() == imagm) {
    for (int k = 0; k < imagm; ++k) {
      a0.push_back(shifts0[k]);
      if (autoadapt) {
        cout << "Auto adapt is turned off because systematic shifts are "
                "applied manually"
             << std::endl;
        autoadapt = false;
      }
    }
  } else {
    // If adaptation is yes, compute the offset. Can not be done with systematic
    // shifts defined
    if (autoadapt && (adaptSources.size() > 0)) {
      a0 = run_autoadapt(adaptSources);
    } else {
      // If nothing, initialize at 0
      for (int i = 0; i < imagm; ++i) a0.push_back(0.0);
    }
  }

  return a0;
}

/*
  Run the fit in order to get an adaptation of the zero-points
  Median of the difference between the modeled magnitudes and the observed ones
*/
vector<double> PhotoZ::run_autoadapt(vector<onesource*> adaptSources) {
  vector<double> a0;
  a0.assign(imagm, 0.);
  // Use the spec-z for the adpation
  if (verbose)
    cout << "\n Number of sources read for auto adapt " << adaptSources.size()
         << endl;
  // Adaptation only if some sources selected for auto-adapt
  if (adaptSources.size() > 0) {
    int iteration = 0;
    int converge = 0;
    // While the convergence is not reached and we have less than 10 iterations
    while (converge == 0 && iteration < 10) {
      // Loop over the sources
      unsigned int n_adapt_obj = 0;
      for (auto& oneObj : adaptSources) {
        // Correction for MW attenuation only the first time

        // Correct the observed magnitudes and fluxes with the coefficients
        // found by auto-adapt
        // Start with the original fluxes ab_ori
        oneObj->adapt_mag(a0);

        // Apply the milky way ebv correction to the observed mag if CLASSIC
        if (mw_classic_extinction) {
          oneObj->correct_classic_mw(mw_classic_extinction_values,
                                     mw_global_ebv);
        } else if (!one_mw_ebv && mw_galametz) {
          oneObj->redden_flux_into(flux_no_mw, reddening, flux);
        }

        // set the prior on the redshift, abs mag, ebv, etc on the object
        oneObj->setPriors(magabsB, magabsF);

        // Fit the source at the spec-z value, using only the template with
        // compatible redshift to zs.
        auto valid = validLib(oneObj->zs);

        oneObj->fit(lightLib, flux, valid, bp, restrict_rf);

        n_adapt_obj++;
        // Interpolation of the predicted magnitudes, scaling at zs, checking
        // first that the fit was sucessfull
        if (oneObj->indmin[0] >= 0) {
          // interp_lib uses consiz to define the position of interpolation
          oneObj->consiz = oneObj->zs;
          oneObj->interp_lib(fullLib, flux);
        }
        if (verbose)
          cout << " Fit source for adapt " << oneObj->spec << "  \r " << flush;
      }
      // run auto-adapt
      auto_adapt(adaptSources, a0, converge, iteration);
      // Display the results
      if (verbose) {
        cout << "Offsets:  ";
        for (int k = 0; k < imagm - 1; k++) cout << a0[k] << ",";
        cout << a0[imagm - 1] << endl;
      }
    }
  }
  if (verbose) cout << endl << "Done with auto-adapt " << endl;
  return a0;
}

/*
  function to compare observed magnitudes and predicted ones
*/
void auto_adapt(const vector<onesource*> adaptSources, vector<double>& a0,
                int& converge, int& iteration) {
  vector<double> diff, a0pre;
  double inter;

  // Keep the values of a0 to check the convergence
  a0pre.swap(a0);
  a0.clear();
  // Number of filters
  int imagm = (adaptSources[0]->ab).size();

  // Store the median of the difference in each band between the predicted and
  // the observed magnitudes
  for (int k = 0; k < imagm; k++) {
    diff.clear();
    // define a vector difference between the observed and predicted mag
    for (auto& oneObj : adaptSources) {
      // Only in the case of a positive flux and a fit successfully performed
      if (oneObj->mab_ori[k] > 0 && oneObj->indmin[0] > 0 &&
          oneObj->busnorma[k] == 1) {
        // Same convention as before. Need to be added to predicted magnitude,
        // or substracted to observed magnitudes
        inter = oneObj->mab_ori[k] - oneObj->magm[k];
        // If difference smaller than 1
        if (abs(inter) < 1) diff.push_back(inter);
      }
    }
    // If less than 10 elements, don't do it
    if (diff.size() > 10) {
      // Sort the vector diff in increasing order
      sort(diff.begin(), diff.end(),
           [](double a, double b) { return (a > b); });
      // Store the median in a0
      a0.push_back(diff[int(diff.size() / 2.)]);
    } else {
      a0.push_back(0.);
    }
    // cout << "Adaptation a0 : " << k << " " << a0[k] << " " << endl;
  }

  // Compare the precedent value of a0 with the new ones to check for
  // convergence
  double somme = 0.;
  for (int k = 0; k < imagm; k++) somme += abs(a0[k] - a0pre[k]);
  if (somme / double(imagm) < 0.02)
    converge = 1;  // average diff over the filter lower than 0.02
  // If one band varies by more than 0.03 mag, go on with iteration
  for (int k = 0; k < imagm; k++)
    if (abs(a0[k] - a0pre[k]) > 0.03) converge = 0;

  // Stop before iteratio 10
  if (iteration == 10) converge = 1;
  iteration++;

  cout << " Done with iteration " << iteration << " and converge " << converge
       << endl;

  return;
}

/*
   Determine the best filter to be used as a function of redshift
*/
vector<vector<int>> bestFilter(int nbFlt, vector<double> gridz,
                               vector<SED*> fulllib, int method,
                               vector<long> magabscont, vector<int> bapp,
                               vector<int> bappOp, vector<double> zbmin,
                               vector<double> zbmax) {
  vector<vector<int>> bestFlt;
  vector<int> bestFlt_z;
  int j = 0;
  // Loop over the grid in redshift
  for (size_t i = 0; i < gridz.size(); i++) {
    bestFlt_z.clear();

    // Define the best filter depending on the method
    switch (method) {
        // Use the same filter for the apparent magnitude as for the  absolute
        // one
      case 0:
        for (int k = 0; k < nbFlt; ++k) {
          bestFlt_z.push_back(k);
        }
        break;

        // method 2 : Fix bapp as observed-frame
      case 2:
        if (bapp.size() == (size_t)nbFlt) {
          for (int k = 0; k < nbFlt; ++k) {
            bestFlt_z.push_back(bapp[k]);
          }
        } else {
          for (int k = 0; k < nbFlt; ++k) {
            bestFlt_z.push_back(bapp[0]);
          }
        }
        break;

        // method 4 : Fix bapp as observed-frame depending on the redshift
      case 4:
        j = 0;
        // change the redshift bin as long as we are not in the right redshift
        // bin
        while (!(gridz[i] >= zbmin[j] && gridz[i] < zbmax[j]) &&
               (size_t)j < zbmax.size() - 1)
          j++;
        for (int k = 0; k < nbFlt; ++k) {
          bestFlt_z.push_back(bappOp[j]);
        }
        break;

        // method 3, 1 and default
      default:
        for (int k = 0; k < nbFlt; ++k) {
          bestFlt_z.push_back(-1);
        }
    }

    // store the best filter at this redshift
    bestFlt.push_back(bestFlt_z);

  }  // end loop over the redshift grid

  // Method 1 to change observe frame as a function of redshift
  if (method == 1) {
    minimizekcolor(gridz, fulllib, bestFlt, magabscont);
  }

  return bestFlt;
}

/*
  Derive the k-color term (rest-frame color - k-correction) maximum, in order to
  conserve the error bars for the absolute magnitudes
*/
vector<vector<double>> maxkcolor(const vector<double>& gridz,
                                 const vector<SED*>& fulllib,
                                 const vector<vector<int>>& bestFlt) {
  vector<vector<double>> extremeDiff;
  vector<double> extremeValMin, extremeValMax, extremeVal, di;

  // redshift grid/nb filt
  int imagm = bestFlt[0].size();
  int nbz = bestFlt.size();

  // initialize the minimum and maximum values
  vector<vector<double>> extremeDiffMin(nbz, vector<double>(imagm, 1.e4));
  vector<vector<double>> extremeDiffMax(nbz, vector<double>(imagm, -1.e4));

  // Find the extreme value of k-color
  // Loop over all SEDs from the library
  // parrallellize the loop
#ifdef _OPENMP
#pragma omp parallel
#endif
  {
    vector<vector<double>> locMin(nbz, vector<double>(imagm, 1.e4));
    vector<vector<double>> locMax(nbz, vector<double>(imagm, -1.e4));
#ifdef _OPENMP
#pragma omp for
#endif
    for (auto it = fulllib.begin(); it < fulllib.end(); ++it) {
      // computed only for galaxies
      if ((*it)->nlib == 0) {
        // loop over the rest-frame filters to be considered
        for (size_t k = 0; k < bestFlt[0].size(); ++k) {
          // obtain the index of the redshift grid
          const int indz = indexz((*it)->red, gridz);
          // index of the best filter
          const int bestf = bestFlt[indz][k];
          // derive the k-color term at this redshift:
          // (m(ref)-m(obs))(z=0)-kcorr(obs)
          if (bestf >= 0) {
            const double kcolor = ((fulllib[(*it)->index_z0])->mag[k]) -
                                  ((fulllib[(*it)->index_z0])->mag[bestf]) -
                                  (*it)->kcorr[bestf];
            if (kcolor < locMin[indz][k]) locMin[indz][k] = kcolor;
            if (kcolor > locMax[indz][k]) locMax[indz][k] = kcolor;
          }
        }
      }
    }

#ifdef _OPENMP
#pragma omp critical
#endif
    // kcolor= (*it)->mag[k] - (*it)->mag[bestFlt[indz][k]] -
    // (*it)->kcorr[k]; Store it if the value is maximum or minimum
    for (int i = 0; i < nbz; i++) {
      for (int k = 0; k < imagm; k++) {
        extremeDiffMin[i][k] = min(extremeDiffMin[i][k], locMin[i][k]);
        extremeDiffMax[i][k] = max(extremeDiffMax[i][k], locMax[i][k]);
      }
    }
  }

  // Do the difference of the extreme values
  for (size_t i = 0; i < bestFlt.size(); i++) {  // Loop over all redshift
    di.clear();
    for (size_t k = 0; k < bestFlt[0].size(); ++k) {  // loop over all filters
      di.push_back(extremeDiffMax[i][k] - extremeDiffMin[i][k]);
    }
    extremeDiff.push_back(di);
  }

  return extremeDiff;
}

/*
  Define the filters to pick (depending on the redshift) to minimize the
  k-correction + rest-frame color term in the absolute magnitude computation
*/
void minimizekcolor(const vector<double>& gridz, const vector<SED*>& fulllib,
                    vector<vector<int>>& bestFlt,
                    const vector<long>& magabscont) {
  vector<double> extremeValMin, extremeValMax, extremeVal, di;
  vector<int> possiFlt;
  double mini;

  // bestFlt has been initialize at -1 before the call, with a dimension
  // redshift grid/nb filt
  int imagm = bestFlt[0].size();
  int nbz = bestFlt.size();

  // initialize the maximum and minimum values
  vector<vector<double>> extremeDiffMin(nbz, vector<double>(imagm, 1.e4));
  vector<vector<double>> extremeDiffMax(nbz, vector<double>(imagm, -1.e4));

  // List of possible filters for the observed magnitudes, given the context
  for (int k = 0; k < imagm; ++k) {
    if (magabscont[0] > 0) {
      // Only if the context allows this filter
      if (magabscont.size() == (size_t)imagm) {
        if (CHECK_CONTEXT_BIT(magabscont[k], k)) possiFlt.push_back(k);
      } else {
        if (CHECK_CONTEXT_BIT(magabscont[0], k)) possiFlt.push_back(k);
      }
    } else {
      possiFlt.push_back(k);
    }
  }
  int nbPossi = possiFlt.size();

  // loop over the reference filters to be considered
  for (int r = 0; r < imagm; ++r) {
    // reinitialize
    for (int i = 0; i < nbz; i++) {      // Loop over all redshifts
      for (int k = 0; k < imagm; ++k) {  // loop over all obs filters
        extremeDiffMin[i][k] = 1.e4;
        extremeDiffMax[i][k] = -1.e4;
      }
    }

    // Find the extreme value of k-color
    // Loop over all SEDs from the library
    // parrallellize the loop
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
      vector<vector<double>> locMin(nbz, vector<double>(imagm, 1.e4));
      vector<vector<double>> locMax(nbz, vector<double>(imagm, -1.e4));
#ifdef _OPENMP
#pragma omp for
#endif
      for (auto it = fulllib.begin(); it < fulllib.end(); ++it) {
        // computed only for galaxies
        if ((*it)->nlib == 0) {
          // obtain the index of the redshift grid
          const int indz = indexz((*it)->red, gridz);

          // loop over the possible filters for the apparent magnitudes
          for (int l = 0; l < nbPossi; ++l) {
            // derive the k-color term at this redshift:
            // (m(ref)-m(obs))(z=0)-kcorr(obs)
            const int possif = possiFlt[l];
            const double kcolor = ((fulllib[(*it)->index_z0])->mag[r]) -
                                  ((fulllib[(*it)->index_z0])->mag[possif]) -
                                  (*it)->kcorr[possif];
            if (kcolor < locMin[indz][possif]) locMin[indz][possif] = kcolor;
            if (kcolor > locMax[indz][possif]) locMax[indz][possif] = kcolor;
          }
        }
      }
#ifdef _OPENMP
#pragma omp critical
#endif
      for (int i = 0; i < nbz; i++) {
        for (int k = 0; k < imagm; k++) {
          extremeDiffMin[i][k] = min(extremeDiffMin[i][k], locMin[i][k]);
          extremeDiffMax[i][k] = max(extremeDiffMax[i][k], locMax[i][k]);
        }
      }
    }

    // Do the difference between the extreme values
    for (int i = 0; i < nbz; i++) {  // Loop over all redshifts
      mini = 1.e9;
      for (int k = 0; k < nbPossi; ++k) {  // loop over all filters
        // keep the filter which is able to minimize the k-color, save it into
        // bestFlt
        if ((extremeDiffMax[i][possiFlt[k]] - extremeDiffMin[i][possiFlt[k]]) <
            mini) {
          bestFlt[i][r] = possiFlt[k];
          mini =
              (extremeDiffMax[i][possiFlt[k]] - extremeDiffMin[i][possiFlt[k]]);
        }
      }
    }
  }

  return;
}

vector<onesource*> PhotoZ::read_photoz_sources() {
  vector<onesource*> photoz_sources;

  // Take the stream line by line
  unsigned int nobj = 0;
  string line;

  // open the input file
  ifstream sin(cat.c_str());
  if (!sin) {
    cout << "No input file " << cat << endl;
    exit(0);
  }
  // Back to the beginning of the file
  sin.clear();
  sin.seekg(0, sin.beg);
  while (getline(sin, line)) {
    // If the first character of the line is not #
    if (check_first_char(line)) {
      nobj++;
      if ((nobj < rowmin && rowmin > 0) || (nobj > rowmax && rowmax > 0)) {
        continue;
      }  // CAT_LINES option

      // Generate one objet
      onesource* oneObj = yield(nobj, line);
      oneObj->set_verbosity(verbose);

      // Add the source
      photoz_sources.push_back(oneObj);
    }
  }

  // Read external file with MW EBV
  this->read_mw_ebv(photoz_sources);
  // Read external file with redshifts
  this->read_externalz(photoz_sources);

  return photoz_sources;
}

/*
  Read the file with the external redshifts stored
  Replace the zs read in input
  Based on a unique Id
 */
void PhotoZ::read_externalz(vector<onesource*> sources) {
  // open the external file with zspec
  ifstream zex_ifstream;
  string zex_file = ((keys["EXTERNALZ_FILE"]).split_string("NONE", 1))[0];
  // check that the file exists
  if (zex_file.substr(0, 4) != "NONE") {
    zex_ifstream.open(zex_file.c_str());
    if (!zex_ifstream) {
      throw std::runtime_error("Associating external redshift file " +
                               zex_file +
                               " which is not found. EXTERNALZ_FILE option.");
    }

    // Build a lookup from source ID -> source pointer
    std::unordered_map<std::string, onesource*> source_map;
    for (auto* src : sources) {
      source_map[src->spec] = src;
    }

    // Read zex stream
    string linezex;
    size_t matched = 0;
    while (getline(zex_ifstream, linezex)) {
      // check for comments
      if (check_first_char(linezex)) {
        stringstream ss(linezex);
        string id;
        double val;
        // Expect Id and spec-z
        ss >> id >> val;

        // Find the input source with the same id
        auto it = source_map.find(id);
        if (it != source_map.end()) {
          // Update its spec-z
          it->second->zs = val;
          matched++;
        }
      }
    }

    // If the number of external z does not match the number of sources
    // Display a warning
    if (matched != sources.size()) {
      cout << "Warning: only matched " + std::to_string(matched) + " of " +
                  to_string(sources.size()) +
                  " sources when associating external redshift file." +
                  " Not all zs replaced.";
    }
  }
  return;
}

/*
  Read the file with the MW E(B-V)
  One value per source is expected
  The E(B-V) should be sorted as the source list
  Based on a unique Id
 */
void PhotoZ::read_mw_ebv(vector<onesource*> sources) {
  // MW_EBV file
  ifstream mw_ebv_ifstream;
  string mw_ebv_file = keys["MW_EBV_FILE"].split_string("NONE", 1)[0];

  // If MW should be corrected with different EBV value,
  // and if the one single global MW EBV value is not defined
  if ((mw_galametz || mw_classic_extinction) && !one_mw_ebv) {
    // If a file name is defined
    if (mw_ebv_file.substr(0, 4) != "NONE") {
      // Check if the file exist
      mw_ebv_ifstream.open(mw_ebv_file.c_str());
      if (!mw_ebv_ifstream) {
        throw std::runtime_error(
            "External MW_EBV_FILE not found: " + mw_ebv_file +
            " and global EBV not defined." +
            "Can not apply MW dust correction as required.");
      }

      // Build a lookup from source ID -> source pointer
      std::unordered_map<std::string, onesource*> source_map;
      for (auto* src : sources) {
        source_map[src->spec] = src;
      }

      // Read ebv stream
      size_t matched = 0;
      string linemwebv;
      while (getline(mw_ebv_ifstream, linemwebv)) {
        if (check_first_char(linemwebv)) {
          stringstream ss(linemwebv);
          string id;
          double val;
          ss >> id >> val;

          auto it = source_map.find(id);
          if (it != source_map.end()) {
            it->second->mw_ebv = val;
            matched++;
          }
        }
      }

      // If the number of read MW E(B-V) does not match the number of sources
      if (matched != sources.size()) {
        throw std::runtime_error(
            "Only matched " + std::to_string(matched) + " of " +
            std::to_string(sources.size()) +
            " sources (associating MW_EBV_FILE to input)." +
            " Stop because MW dust correction can not be " +
            " applied to all sources while the option is used.");
      }
    } else {
      throw std::runtime_error("External MW_EBV_FILE not found: " +
                               mw_ebv_file + " and global EBV not defined." +
                               "Can not apply MW dust correction as required.");
    }
  }

  return;
}

/*
  Additional layer to prepare the data for the run (context, flux and
  asscoiated uncertainties)
*/
void PhotoZ::prep_data(onesource* oneObj) {
  // Convert the magnitude in fluxes if needed
  if (typm[0] == 'M') oneObj->convertFlux(catmag, allFilters);
  // Rescale the flux errors if needed
  oneObj->rescale_flux_errors(min_err, fac_err);
  // turn fluxes and possibly rescaled flux errors into magnitudes
  oneObj->convertMag();
  // Keep original magnitudes
  oneObj->keepOri();
  // Define the filters used for the fit based on the context
  oneObj->fltUsed(gbcont, contforb);
  return;
}

void PhotoZ::prep_data(vector<onesource*> sources) {
  // Loop over all sources
  for (auto& oneObj : sources) {
    prep_data(oneObj);
  }
  return;
}

/*
  Central part of the code to fit the templates and measure the photo-z
*/
void PhotoZ::run_photoz(vector<onesource*> sources, const vector<double>& a0) {
  // Open the output file
  // RM_DISCREPANT_BD
  // Threshold in chi2 to consider. Remove <3 bands, stop when below this
  // chi2 threshold
  double thresholdChi2 =
      ((keys["RM_DISCREPANT_BD"]).split_double("1.e9", 2))[0];

  // Parabolic interpolation of the redshift
  bool zintp = keys["Z_INTERP"].split_bool("NO", 1)[0];
  // EXTERNALZ_FILE file with the redshifts to be fixed - NONE default
  string externalzfile = ((keys["EXTERNALZ_FILE"]).split_string("NONE", 1))[0];
  // DZ_WIN minimal delta z window to search - 0.25 by default
  double dz_win = ((keys["DZ_WIN"]).split_double("0.25", 1))[0];

  // LIMITS_ZBIN Compute the z_max and M_faint in several bins of redshift.
  // Give the z bin.
  vector<double> limits_zbin =
      (keys["LIMITS_ZBIN"]).split_double("0.0,90.", -1);
  int nzbin = int(limits_zbin.size()) - 1;
  // LIMITS_MAPP_REF Compute the z_max and M_faint in several bins of
  // redshift. Give the reference band.
  int limits_ref = ((keys["LIMITS_MAPP_REF"]).split_int("1", 1))[0];
  // LIMITS_MAPP_SEL Compute the z_max and M_faint in several bins of
  // redshift. Give the selection band in each bin.
  vector<int> limits_sel = (keys["LIMITS_MAPP_SEL"]).split_int("1", nzbin);
  // LIMITS_MAPP_CUT Compute the z_max and M_faint in several bins of
  // redshift. Give the cut in magnitude in each bin.
  vector<double> limits_cut =
      (keys["LIMITS_MAPP_CUT"]).split_double("90.", nzbin);

  // FIR_LMIN Lambda min given in micron  (um)
  double fir_lmin = ((keys["FIR_LMIN"]).split_double("7.0", 1))[0];
  fir_lmin = fir_lmin * 10000.;
  // FIR_CONT context for the far-IR
  long fir_cont = keys["FIR_CONT"].split_long("-1", 1)[0];
  // FIR_SCALE context of the bands used for the rescaling in IR
  long fir_scale = keys["FIR_SCALE"].split_long("-1", 1)[0];
  // FIR_FREESCALE possible free rscaling in IR, when several bands.
  // Otherwise, model imposed by its LIR
  string fir_frsc = keys["FIR_FREESCALE"].split_string("NO", 1)[0];
  // FIR_SUBSTELLAR remove the stellar component
  bool substar = keys["FIR_SUBSTELLAR"].split_bool("NO", 1)[0];
  // MIN_THRES threshold to trigger the detection - 0.1 by default
  double min_thres = keys["MIN_THRES"].split_double("0.1", 1)[0];

  /* Define what are the filters to be used for the absolute magnitude
   * depending on the method adopted */
  // MABS_METHOD method to compute the absolute magnitudes
  int method = keys["MABS_METHOD"].split_int("0", -1)[0];
  // MABS_REF reference filter in case of mag abs method 2
  vector<int> bapp = keys["MABS_REF"].split_int("1", -1);

  // MABS_FILT choose filters per redshift bin (MABS_ZBIN) if method 4
  vector<int> bappOp = keys["MABS_FILT"].split_int("1", -1);
  size_t nbBinZ = bappOp.size();

  // Need to substract one because the convention in the .para file start at
  // 1, but 0 in the code
  for (auto& tmp : bappOp) tmp--;
  // Need to substract one because the convention in the .para file start at
  // 1, but 0 in the code
  for (auto& tmp : bapp) tmp--;

  // MABS_ZBIN give the redshift bins corresponding to MABS_FILT
  vector<double> zbmin = (keys["MABS_ZBIN"]).split_double("0", nbBinZ + 1);
  zbmin.erase(zbmin.end() - 1);
  vector<double> zbmax = (keys["MABS_ZBIN"]).split_double("6", nbBinZ + 1);
  zbmax.erase(zbmax.begin(), zbmax.begin() + 1);
  // MABS_CONTEXT context for method 1
  vector<long> magabscont = (keys["MABS_CONTEXT"]).split_long("0", -1);
  vector<vector<int>> goodFlt = bestFilter(
      imagm, gridz, fullLib, method, magabscont, bapp, bappOp, zbmin, zbmax);
  vector<vector<double>> maxkcol = maxkcolor(gridz, fullLib, goodFlt);

  // check that the offset vector has the correct dimension. Otherwise,
  // offsets at 0
  vector<double> a0_checked = a0;
  if (a0.size() != size_t(imagm)) {
    a0_checked.assign(imagm, 0.);
    cout << "Offsets have a size: " << a0.size()
         << ", different from the filter number:" << imagm << endl;
    cout << "Offsets changed at 0." << endl;
  }

  // Specify the offsets in the header
  string offsets;
  for (int k = 0; k < imagm; k++)
    offsets = offsets + to_string(a0_checked[k]) + ",";
  offsets =
      "# Offsets added to the modeled magnitudes (substracted to the "
      "observed): " +
      offsets + '\n';
  outputHeader += offsets;

  vector<size_t> valid;
  if (!zfix) {
    valid.reserve(fullLib.size());
    for (size_t i = 0; i < fullLib.size(); ++i) valid.push_back(i);
  }

  unsigned int nobj = 0;
  for (auto& oneObj : sources) {
    if (verbose)
      cout << "Fit source " << nobj << " with Id " << oneObj->spec << " \r "
           << flush;
    nobj++;
    // auto-adapt
    // Apply offset anyway (should be 0 if no auto-adapt or no systematic
    // shifts. Start from the original flux ab_ori
    oneObj->adapt_mag(a0_checked);
    // Apply the milky way ebv correction to the observed mag if CLASSIC
    // method
    if (mw_classic_extinction)
      oneObj->correct_classic_mw(mw_classic_extinction_values, mw_global_ebv);
    // set the prior on the redshift, abs mag, ebv, etc on the object
    oneObj->setPriors(magabsB, magabsF);
    // If ZFIX=YES select the templates with the closest redshift to zs,
    // in order to save time.
    if (zfix) {
      valid = validLib(oneObj->zs);
    }

    // Apply MW reddening first if Galametz option on
    if (!one_mw_ebv && mw_galametz) {
      oneObj->redden_flux_into(flux_no_mw, reddening, flux);
    }

    // Core of the program: compute the chi2
    oneObj->fit(lightLib, flux, valid, bp, restrict_rf);

    // Try to remove some bands to improve the chi2, only as long as the
    // chi2 is above a threshold
    oneObj->rm_discrepant(lightLib, flux, valid, bp, thresholdChi2,
                          restrict_rf);
    // Keep the chi2 of all the models in memory (ALL_CHI_*)
    keep_all_chi(oneObj, valid);
    // Generate the marginalized PDF (z+physical parameters) from the chi2
    // stored in each SED
    oneObj->generatePDF(lightLib, valid, colAnalysis, zfix);
    // Interpolation of Z_BEST and ZQ_BEST (zmin) via Chi2 curves, put
    // z-spec if ZFIX YES  (only gal for the moment)
    if (zfix || zintp) oneObj->interp(zfix, zintp, lcdm);
    // Uncertainties from the minimum chi2 + delta chi2
    oneObj->uncertaintiesMin();
    // Uncertainties from the bayesian method, centered on the median
    oneObj->uncertaintiesBay();
    // find a second peak in the PDZ
    oneObj->secondpeak(lightLib, dz_win, min_thres);
    // find the mode of the marginalized PDF and associated uncertainties,
    // centered on the mode
    oneObj->mode();
    if (want_zflag) oneObj->compute_zflag(zflag_par);
    // The rest of the procedure requires that a specific choice be made for
    // the redshift of GAL solutions, to be considered for computation of
    // physical quantities, among the following choices: the spectro zs, the
    // best chi2 fit solution zmin[0], or the median solution zgmed[0].
    if (zfix) {
      oneObj->consiz = oneObj->zs;
    } else if (methz) {
      oneObj->consiz = oneObj->zgmed[0];
      oneObj->chimin[0] = 1.e9;
      // Select the index of the templates that have a redshift closest to
      // zgmed We only work on GAL solutions here
      auto validfix = validLib(oneObj->zgmed[0]);
      oneObj->fit(lightLib, flux, validfix, bp, restrict_rf);

    } else {
      oneObj->consiz = oneObj->zmin[0];
    }

    // Correct the ab magnitude based on the last fit
    // when galametz method is on
    if (mw_galametz) oneObj->correct_galametz_mw(reddening);

    // Interpolation at the new redshift  (only gal for the moment)
    oneObj->interp_lib(fullLib, flux_no_mw);
    // Compute absolute magnitudes
    oneObj->absmag(goodFlt, maxkcol, lcdm, gridz);
    // Compute zmax and M_faint
    oneObj->limits(fullLib, limits_zbin, limits_ref, limits_sel, limits_cut);
    // Compute predicted magnitude in new filters
    if (allFiltersAdd.size() > 0) {
      oneObj->computePredMag(fullLib, lcdm, allFiltersAdd);
      oneObj->computePredAbsMag(fullLib, lcdm, allFiltersAdd);
    }
    // Compute flux of emission lines
    oneObj->computeEmFlux(fullLib, lcdm);
    if (nlibext > 0) {
      // FIR FIT
      // Define the filters used for the FIR fit based on the FIR context
      oneObj->fltUsedIR(fir_cont, fir_scale, allFilters, fir_lmin);
      // Substract the stellar component to the FIR observed flux
      oneObj->subtract_stellar_component(substar, allFilters);
      // Select in the IR library only the templates with redshifts closest
      // to consiz
      auto validfix = validLib(oneObj->consiz, true);
      // Fit the SED on FIR data, with the redshift fixed at zmin or zmed
      oneObj->fitIR(fullLibIR, fluxIR, validfix, fir_frsc, lcdm);
      // Compute the IR luminosities
      oneObj->generatePDF_IR(fullLibIR);
      // Uncertainties from the bayesian method, centered on the median
      oneObj->uncertaintiesBayIR();
    }
    // compute physical quantities for the best fit GAL solution
    oneObj->compute_best_fit_physical_quantities(fullLib);

    // write out chisquare values for all templates
    if (outchi) oneObj->writeFullChi(lightLib);
  }  // end loop over list of onesources
  return;
}

void PhotoZ::keep_all_chi(onesource* src, const vector<size_t>& valid) {
  for (int t = 0; t < 3; t++) {
    if (allchi[t]) src->all_chi[t].assign(allchi_size[t], HIGH_CHI2);
  }
  for (size_t i : valid) {
    int t = lightLib.nlib[i];
    if (allchi[t]) src->all_chi[t][allchi_pos[i]] = lightLib.chi2[i];
  }
}

void PhotoZ::write_outputs(vector<onesource*> sources) {
  // CAT_OUT output  file -  zphot.out default
  string outf = ((keys["CAT_OUT"]).split_string("zphot.out", 1))[0];
  ofstream stout;
  stout.open(outf.c_str());
  // Start the header
  time_t now = time(nullptr);
  stout << "# Creation date: " << asctime(localtime(&now));
  /* Read the output parameter file */
  vector<string> outkeywords = readOutKeywords(outpara);
  /* Add the format to the header */
  outputHeader += prep_header(outkeywords);
  // Write the header
  stout << outputHeader;

  // If the pdf(z) is requested in output, open the several streams
  unordered_map<string, ofstream> pdf_streams;
  if (outpdz.compare(nonestring) != 0) {
    for (const auto& type : pdftype) {
      string output = outpdz + "_" + type + ".prob";
      pdf_streams[type].open(output.c_str());
    }
  }

  static bool first_obj = true;
  for (auto& oneObj : sources) {
    // write the object in output
    oneObj->write_out(stout, outkeywords);

    // Write an ascii file with the best fit template
    if (outsp.compare("NO") != 0)
      oneObj->writeSpec(fullLib, fullLibIR, lcdm, allFilters, outsp);

    if ((outpdz.compare(nonestring) != 0) && first_obj)
      oneObj->write_pdz_header(pdftype, pdf_streams);
    if (outpdz.compare(nonestring) != 0)
      oneObj->write_pdz(pdftype, pdf_streams);
    first_obj = false;
  }

  if (outpdz.compare(nonestring) != 0)
    for (const auto& type : pdftype) {
      pdf_streams[type].close();
    }
  stout.close();

  // ALL_CHI_GAL/QSO/STAR given as a path: one line per source with its Id
  // followed by the chi2 of all the models of the class, in the order of the
  // model list written in the header
  const array<string, 3> class_names = {"GAL", "QSO", "STAR"};
  for (int t = 0; t < 3; t++) {
    if (allchi_out[t].empty()) continue;
    ofstream stall(allchi_out[t].c_str());
    stall << "# chi2 of all the " << class_names[t]
          << " models, one line per source: Id chi2_0 ... chi2_"
          << allchi_size[t] - 1 << '\n';
    stall << "# models: k lib_index nummod z ebv extlaw log_age\n";
    for (size_t i = 0; i < lightLib.nlib.size(); i++) {
      if (lightLib.nlib[i] != t) continue;
      stall << "# " << allchi_pos[i] << ' ' << i << ' ' << lightLib.nummod[i]
            << ' ' << lightLib.red[i] << ' ' << lightLib.ebv[i] << ' '
            << lightLib.extlawId[i] << ' ' << lightLib.lgage[i] << '\n';
    }
    for (auto& oneObj : sources) {
      stall << oneObj->spec;
      for (float c : oneObj->all_chi[t]) stall << ' ' << c;
      stall << '\n';
    }
    stall.close();
  }

  for (auto it = fullLib.begin(); it != fullLib.end(); it++) {
    delete *it;
  }
  fullLib.clear();
  for (auto it = fullLibIR.begin(); it != fullLibIR.end(); it++) {
    delete *it;
  }
  fullLibIR.clear();

  return;
}

vector<size_t> PhotoZ::validLib(const double& redshift, const bool& ir) {
  const size_t igrid = indexz(redshift, gridz);
  const vector<double>& zvec = ir ? zLibIR : zLib;
  const int which = ir ? 1 : 0;

  // The selection only depends on the grid point and on the library, so scan
  // the library once per grid point and reuse the result for the next sources
  vector<size_t> result;
#pragma omp critical(validlib_cache)
  {
    if (validCacheSize[which] != zvec.size()) {
      validCache[which].clear();
      validCacheSize[which] = zvec.size();
    }
    auto it = validCache[which].find(igrid);
    if (it == validCache[which].end())
      it = validCache[which]
               .emplace(igrid, indexes_in_vec(gridz[igrid], zvec, 1.e-10))
               .first;
    result = it->second;
  }

  return result;
}

/*
  Propose a function to fit only one source
*/
void PhotoZ::fit(onesource& src, const vector<double>& a0) {
  // Threshold in chi2 to consider. Remove <3 bands, stop when below this
  // chi2
  double thresholdChi2 =
      ((keys["RM_DISCREPANT_BD"]).split_double("1.e9", 2))[0];

  cout << "Fit source with Id " << src.spec << endl;

  // check that the offset vector has the correct dimension. Otherwise,
  // offsets at 0
  vector<double> a0_checked = a0;
  if (a0.size() != size_t(imagm)) {
    a0_checked.assign(imagm, 0.);
    cout << "Offsets have a size: " << a0.size()
         << ", different from the filter number:" << imagm << endl;
    cout << "Offsets changed at 0." << endl;
  }

  // Apply offset anyway (should be 0 if no auto-adapt or no systematic
  // shifts Start from the original flux ab_ori
  src.adapt_mag(a0_checked);

  // Apply the milky way ebv correction to the observed mag if CLASSIC
  // method
  if (mw_classic_extinction) {
    src.correct_classic_mw(mw_classic_extinction_values, mw_global_ebv);
    // Apply MW reddening first if Galametz option on
    // And not already done with global MW EBV
  } else if (!one_mw_ebv && mw_galametz) {
    src.redden_flux_into(flux_no_mw, reddening, flux);
  }

  // set the prior on the redshift, abs mag, ebv, etc on the object
  src.setPriors(magabsB, magabsF);
  // If ZFIX=YES select the templates with the closest redshift to zs,
  // in order to save time.
  vector<size_t> valid;
  if (zfix) {
    valid = validLib(src.zs);
  } else {
    valid.reserve(fullLib.size());
    for (size_t i = 0; i < fullLib.size(); ++i) valid.push_back(i);
  }
  // Core of the program: compute the chi2
  src.fit(lightLib, flux, valid, bp, restrict_rf);
  // Try to remove some bands to improve the chi2, only as long as the chi2
  // is above a threshold
  src.rm_discrepant(lightLib, flux, valid, bp, thresholdChi2, restrict_rf);
  // Keep the chi2 of all the models in memory (ALL_CHI_*)
  keep_all_chi(&src, valid);

  // Correct the ab magnitude based on the last fit
  // when galametz method is on
  // It allows to have correct physical parameters
  // And a good match in the .spec
  if (mw_galametz) src.correct_galametz_mw(reddening);

  // write out chisquare values for all templates
  if (outchi) src.writeFullChi(lightLib);

  return;
}

/*
  Associate PDF and analysis of the PDF to the source which has been fit
*/
void PhotoZ::fit_uncertainties(onesource& src) {
  // Parabolic interpolation of the redshift
  bool zintp = keys["Z_INTERP"].split_bool("NO", 1)[0];
  // DZ_WIN minimal delta z window to search - 0.25 by default
  double dz_win = ((keys["DZ_WIN"]).split_double("0.25", 1))[0];

  // If ZFIX=YES select the templates with the closest redshift to zs,
  // in order to save time.
  vector<size_t> valid;
  if (zfix) {
    valid = validLib(src.zs);
  } else {
    valid.reserve(fullLib.size());
    for (size_t i = 0; i < fullLib.size(); ++i) valid.push_back(i);
  }

  // Generate the marginalized PDF (z+physical parameters) from the chi2
  // stored in each SED
  src.generatePDF(lightLib, valid, colAnalysis, zfix);

  // Interpolation of Z_BEST and ZQ_BEST (zmin) via Chi2 curves, put z-spec
  // if ZFIX YES  (only gal for the moment)
  if (zfix || zintp) src.interp(zfix, zintp, lcdm);
  // Uncertainties from the minimum chi2 + delta chi2
  src.uncertaintiesMin();
  // Uncertainties from the bayesian method, centered on the median
  src.uncertaintiesBay();
  // find a second peak in the PDZ
  src.secondpeak(lightLib, dz_win, min_thres);
  // find the mode of the marginalized PDF and associated uncertainties,
  // centered on the mode
  src.mode();
  if (want_zflag) src.compute_zflag(zflag_par);

  return;
}

/*
  Compute physical parameters for one source
*/
void PhotoZ::physical_parameters(onesource& src) {
  /* Define what are the filters to be used for the absolute magnitude
   * depending on the method adopted */
  // MABS_METHOD method to compute the absolute magnitudes
  int method = keys["MABS_METHOD"].split_int("0", -1)[0];
  // MABS_REF reference filter in case of mag abs method 2
  vector<int> bapp = keys["MABS_REF"].split_int("1", -1);
  // MABS_FILT choose filters per redshift bin (MABS_ZBIN) if method 4
  vector<int> bappOp = keys["MABS_FILT"].split_int("1", -1);

  // Need to substract one because the convention in the .para file
  // start at 1, but 0 in the code
  for (auto& tmp : bappOp) tmp--;
  for (auto& tmp : bapp) tmp--;

  // MABS_ZBIN give the redshift bins corresponding to MABS_FILT
  size_t nbBinZ = bappOp.size();
  vector<double> zbmin = keys["MABS_ZBIN"].split_double("0", nbBinZ + 1);
  zbmin.erase(zbmin.end() - 1);
  vector<double> zbmax = keys["MABS_ZBIN"].split_double("6", nbBinZ + 1);
  zbmax.erase(zbmax.begin(), zbmax.begin() + 1);
  // MABS_CONTEXT context for method 1
  vector<long> magabscont = keys["MABS_CONTEXT"].split_long("0", -1);
  vector<vector<int>> goodFlt = bestFilter(
      imagm, gridz, fullLib, method, magabscont, bapp, bappOp, zbmin, zbmax);
  vector<vector<double>> maxkcol = maxkcolor(gridz, fullLib, goodFlt);

  // FIR_LMIN Lambda min given in micron  (um)
  double fir_lmin = keys["FIR_LMIN"].split_double("7.0", 1)[0];
  fir_lmin *= 10000.;
  // FIR_CONT context for the far-IR
  long fir_cont = keys["FIR_CONT"].split_long("-1", 1)[0];
  // FIR_SCALE context of the bands used for the rescaling in IR
  long fir_scale = keys["FIR_SCALE"].split_long("-1", 1)[0];
  // FIR_FREESCALE possible free rscaling in IR, when several bands.
  // Otherwise, model imposed by its LIR
  string fir_frsc = keys["FIR_FREESCALE"].split_string("NO", 1)[0];
  // FIR_SUBSTELLAR remove the stellar component
  bool substar = keys["FIR_SUBSTELLAR"].split_bool("NO", 1)[0];
  // MIN_THRES threshold to trigger the detection - 0.1 by default
  double min_thres = keys["MIN_THRES"].split_double("0.1", 1)[0];

  // In the case of Galametz, recompute the flux
  // with the redenning from this source (if another source with run before,
  // it could be the wrong reddening)
  if (!one_mw_ebv && mw_galametz) {
    src.redden_flux_into(flux_no_mw, reddening, flux);
  }

  // The rest of the procedure requires that a specific choice be made for
  // the redshift of GAL solutions, to be considered for computation of
  // physical quantities, among the following choices: the spectro zs, the
  // best chi2 fit solution zmin[0], or the median solution zgmed[0].
  if (zfix) {
    src.consiz = src.zs;
  } else if (methz) {
    src.consiz = src.zgmed[0];
    src.chimin[0] = 1.e9;
    // Select the index of the templates that have a redshift closest to
    // zgmed We only work on GAL solutions here
    auto valid = validLib(src.zgmed[0]);
    // Use the flux with no  MW since ab mag corrected in fit
    src.fit(lightLib, flux_no_mw, valid, bp, restrict_rf);
  } else {
    src.consiz = src.zmin[0];
  }

  // Interpolation at the new redshift  (only gal for the moment)
  src.interp_lib(fullLib, flux_no_mw);

  // Compute absolute magnitudes
  src.absmag(goodFlt, maxkcol, lcdm, gridz);

  // Compute flux of emission lines
  src.computeEmFlux(fullLib, lcdm);

  // Compute FIR properties
  if (nlibext > 0) {
    // FIR FIT
    // Define the filters used for the FIR fit based on the FIR context
    src.fltUsedIR(fir_cont, fir_scale, allFilters, fir_lmin);
    // Substract the stellar component to the FIR observed flux
    src.subtract_stellar_component(substar, allFilters);
    // Select in the IR library only the templates with redshifts closest to
    // consiz
    auto valid = validLib(src.consiz, true);
    // Fit the SED on FIR data, with the redshift fixed at zmin or zmed
    src.fitIR(fullLibIR, fluxIR, valid, fir_frsc, lcdm);
    // Compute the IR luminosities
    src.generatePDF_IR(fullLibIR);
    // Uncertainties from the bayesian method, centered on the median
    src.uncertaintiesBayIR();
  }

  // compute physical quantities for the best fit GAL solution
  src.compute_best_fit_physical_quantities(fullLib);

  return;
}

/*
  return the best fit template
*/
pair<vector<double>, vector<double>> PhotoZ::best_template(
    onesource& src, int const templateType, double const minl,
    double const maxl) {
  pair<vector<double>, vector<double>> tmp;

  switch (templateType) {
    case 0:
      // GALAXY CASE
      tmp = src.best_spec_vec(0, fullLib, lcdm, minl, maxl);
      break;
    case 1:
      // GALAXY CASE, SECOND SOLUTION
      tmp = src.best_spec_vec(1, fullLib, lcdm, minl, maxl);
      break;
    case 2:
      // GALAXY FIR CASE
      tmp = src.best_spec_vec(2, fullLibIR, lcdm, minl, maxl);
      break;
    case 3:
      // QSO CASE
      tmp = src.best_spec_vec(3, fullLib, lcdm, minl, maxl);
      break;
    case 4:
      // STAR CASE
      tmp = src.best_spec_vec(4, fullLib, lcdm, minl, maxl);
      break;
    default:
      // Gestion d'erreur si 'case' n'est pas entre 0 et 4
      throw std::invalid_argument(
          "templateType needs to be an integer between 0 and 4.");
  }

  return tmp;
}
