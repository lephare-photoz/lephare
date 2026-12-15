/*
  17/11/2014
  Class to store one SED
*/

// avoid multiple def of the same class
#ifndef SED_H  // check that this keyword has been set already
#define SED_H  // define the keyword to be checked

#include <array>
#include <cmath>
#include <string>
#include <vector>

#include "ext.h"
#include "flt.h"
#include "globals.h"
#include "oneElLambda.h"
#include "onesource.h"
#include "opa.h"

//! types of object that LePHARE can treat distinctively
enum object_type {
  GAL, /*!< Galaxy object */
  QSO, /*!< AGN object (QSO naming is historical) */
  STAR /*!< Star object */
};

/*! \brief SED base class
 *
 * The SED class is in charge of representing a template and performing
 * all the necessary computation on it.
 */
class SED {
 protected:
  int idAge;  ///< index of the age for this SED object

 public:
  vector<oneElLambda> lamb_flux;  ///< vector of oneElLambda elements, capturing
                                  ///< the SED template
  vector<double> kcorr,           ///< k-correction term
      mag_z0;                     ///< magnitude at z=0
  vector<double> mag;             ///< magnitude and flux of the model
  bool has_mw_galametz;           ///< True if the Milky Way extinction has been
                                  ///< computed
  vector<double>
      milky_way_extinction;     ///< attenuation of the model in each band
  double band_pass_correction;  ///< bpc of the model
  string name;                  ///< name identifying this SED
  bool has_emlines;  ///< True if the emission lines have been computed, false
                     ///< if not

  //! object type of the SED
  object_type nlib;

  int nummod,    ///< index in the initial list of rest frame SEDs
      index,     ///< index in the full list of SED, redshifted, and modified by
                 ///< extinction, etc...
      index_z0;  ///< index in the full list of SEDs corresponding to the z=0
                 ///< version of the current SED.

  double red,            ///< redshift of this SED
      chi2 = HIGH_CHI2,  ///< best fit chi2 associated with this SED
      dm;                ///< normalization of the SED

  double
      luv,  ///< monochromatic UV luminosity \f$\int_{0.21\,\mu m}^{0.25\,\mu m}
            /// L_{\lambda}\;d\lambda\f$ (in Log unit of erg/s/Hz)
      lopt,  ///< optical luminosity \f$\int_{0.55\,\mu m}^{0.65\,\mu m}
             /// L_{\lambda}\;d\lambda\f$ (in Log unit of erg/s/Hz)
      lnir,  ///< NIR luminosity \f$\int_{2.1\,\mu m}^{2.3\,\mu m}
             /// L_{\lambda}\;d\lambda\f$ (in Log unit of erg/s/Hz)
      ltir;  ///< IR luminosity \f$\int_{8\,\mu m}^{1000\,\mu m}    L_\lambda\;
             ///< d\lambda\f$ in Log unit of \f$L_\odot\f$

  double mass,  ///< mass in \f$M_\odot\f$
      age,      ///< age in year (yr)
      sfr,      ///< Star Formation Rate in \f$M_\odot\f$/yr
      ssfr;     ///< Specific SFR, defined as sfr / mass

  double ebv,   ///< E(B-V) extinction value applied to the SED
      mag0,     ///< absolute magnitude, for a unit normalisation, in the
                ///< reference band (MAG_REF) used by the absolute-magnitude
                ///< prior: z=0 magnitude of the template, minus the z=0
                ///< distance-modulus offset when this SED is itself at z=0
      distMod;  ///< Distance modulus of the SED object.

  int extlawId;  ///< index of the extinction law when dust attenuation has been
                 ///< applied

  array<double, 4>
      qi;  ///< Store the unnormalized number flux
           ///< (phot/cm\f$^{-2}\f$s\f$^{-1}\f$) of ionizing photons for
           ///< HeII, HeI, H, and H2. See SED::calc_ph. In practice, qi[2]
           ///< only is used, and only for the physical modeling of
           ///< emission lines (EM_LINES="PHYS", see GalMag::read_SED)

  vector<oneElLambda> fac_line;  ///< oneElLambda vector storing emission lines

  /*! Generic constructor
   * \param name Arbitrary name for the SED object
   * \param nummod Identification number of the SED object
   * \param type One of g/G, q/Q or s/S for GAL, QSO, or Star type objects
   */
  SED(const string name, int nummod = 0, string type = "G");
  /*! Constructor additionally setting the age and age-grid index of the SED
   * \param nameC Arbitrary name for the SED object
   * \param tauC currently unused in this base-class constructor (kept for
   * signature compatibility; see GalSED::tau for the star-formation
   * e-folding timescale)
   * \param ageC age of the stellar population, stored in #age
   * \param nummodC Identification number of the SED object
   * \param typeC One of g/G, q/Q or s/S for GAL, QSO, or Star type objects
   * \param idAgeC index of the age for this SED object, stored in #idAge
   */
  SED(const string nameC, double tauC, double ageC, int nummodC, string typeC,
      int idAgeC);
  /// Copy constructor
  /// @param p: the SED object to copy
  SED(SED const& p) {
    idAge = p.idAge;
    lamb_flux = p.lamb_flux;
    kcorr = p.kcorr;
    mag = p.mag;
    name = p.name;
    has_emlines = p.has_emlines;
    has_mw_galametz = p.has_mw_galametz;
    milky_way_extinction = p.milky_way_extinction;
    band_pass_correction = p.band_pass_correction;
    nummod = p.nummod;
    nlib = p.nlib;
    index = p.index;
    index_z0 = p.index_z0;
    red = p.red;
    chi2 = p.chi2;
    dm = p.dm;
    mass = p.mass;
    age = p.age;
    sfr = p.sfr;
    ltir = p.ltir;
    ebv = p.ebv;
    extlawId = p.extlawId;
    fac_line = p.fac_line;
    distMod = p.distMod;
  };

  //! Convert string to object_type
  /*!
   * @param type: string starting with either g, q, or s,
   * in either lower or upper case. If it is not the case,
   * throw invalid argument exception.
   *
   * @return object_type corresponding to input, if valid.
   */
  inline static object_type string_to_object(const string& type) {
    char t = toupper(type[0]);
    if (t == 'S') {
      return STAR;
    } else if (t == 'Q') {
      return QSO;
    } else if (t == 'G') {
      return GAL;
    } else {
      throw invalid_argument("Object type not recognized: " + type);
    }
  }

  //! Return the object type
  object_type get_object_type() const { return nlib; }

  //! Return true if SED is of object_type GAL, false if not
  bool is_gal() { return nlib == GAL ? true : false; }

  //! Return true if SED is of object_type QSO, false if not
  bool is_qso() { return nlib == QSO ? true : false; }

  //! Return true if SED is of object_type STAR, false if not
  bool is_star() { return nlib == STAR ? true : false; }

  virtual ~SED();
  ///\brief Read sedFile assumed to be ASCII and build the #lamb_flux vector of
  /// oneElLambda elements.
  ///
  /// Negative flux values are set to 0. The #lamb_flux vector is
  /// filled iteratively with each line of
  /// the file, and is finally sorted by ascending lambda. More complex input
  /// types are treated in inherited class methods.
  void read(const string& sedFile);
  /*! Check that the SED spectral range fully covers the given filters, once
   * redshifted, and extend #lamb_flux with zero-flux points at the blue
   * and/or red end if not
   * \param filters: filters the SED will need to be integrated against
   * \param display_warning: if true (and the SED is at rest-frame, red==0
   * for the red-end check), print a warning describing the extrapolation
   * instead of silently applying it
   * \return true if a warning was printed for the blue end of the SED
   */
  bool warning_integrateSED(const vector<flt>& filters, bool display_warning);

  /*! integrate the SED between bounds
   * @param lmin : lower lambda bound
   * @param lmax : lower lambda bound
   * return the integral of the SED spectrum between lmin and lmax, *if*
   * [lmin,lmax] is inside the definition domain of the SED.
   * If not, INVALID_VAL is returned
   */
  double integrate(const double lmin, const double lmax);

  /*! Integrate the SED within the bandpass of a given filter, after
   * resampling both onto their combined wavelength grid
   * @param filter: the filter to integrate against
   * @return a 6-element vector of auxiliary integrals (\f$\int T\,d\lambda\f$,
   * \f$c\int T/\lambda^2\,d\lambda\f$, \f$\int T\lambda\,d\lambda\f$,
   * \f$\int FT\,d\lambda\f$, \f$\int FT\lambda\,d\lambda\f$,
   * \f$\int T/\lambda^2\,d\lambda\f$) used to derive the flux/magnitude in
   * the filter; returns INVALID_VAL if the SED does not fully cover the
   * filter bandpass
   */
  array<double, 6> integrateSED(const flt& filter);

  /*! \brief Generate a calibration SED based on the argument calib
   *
   * @param lmin start of the lambda vector
   * @param lmax end of the lambda vector
   * @param Nsteps number of intervals between $lambda values (hence there are
   * Nsteps+1 values of \f$\lambda\f$)
   * @param calib: parameter FILTER_CALIB passed as argument to define the
   * calibration function \f$C(\lambda)\f$
   * - calib=0 : \f$C(\lambda)=\lambda^{-2}\f$
   * - calib=1 : \f$C(\lambda)=\lambda^{-1}\f$
   * - calib=2 : \f$C(\lambda)=\lambda^{-3}\f$
   * - calib=3 : \f$C(\lambda)=Blackbody(\lambda, T=10000K)\f$
   * - calib=4 : \f$C(\lambda)=Blackbody(\lambda, T=10000K)\f$
   * - calib = 5: \f$C(\lambda) =\lambda ^{ -3 }\f$
   */
  void generateCalib(double lmin, double lmax, int Nsteps, int calib);
  /// return the size of the internal vector #lamb_flux
  int size() { return lamb_flux.size(); }
  /// rescale the lamb_flux.val as val *= scaleFac
  void rescale(double scaleFac);
  /// compute magnitude from filters
  void compute_magnitudes(const vector<flt>& filters);
  /// same, also returning in @p integrated_fluxes the integral of #lamb_flux
  /// times each filter (element [3] of integrateSED), which can be handed to
  /// compute_milky_way_extinction to avoid integrating twice
  void compute_magnitudes(const vector<flt>& filters,
                          vector<double>& integrated_fluxes);
  /// compute fluxed from filters
  vector<double> compute_fluxes(const vector<flt>& filters);
  /**
   * @brief Compute Milky Way extinction coefficients for a set of filters.
   *
   * Computes the extinction correction associated with a Milky Way
   * extinction law for each input filter.
   *
   * @param oneExt
   *    Extinction law to apply.
   *
   * @param filters
   *    Collection of filters for which the extinction coefficients
   *    will be computed.
   */
  void compute_milky_way_extinction(const ext& oneExt,
                                    const vector<flt>& filters);
  /**
   * @brief Same as above, reusing already computed unreddened integrals.
   *
   * @param unreddened_fluxes
   *    Integral of the unreddened SED in each filter, as filled by
   *    compute_magnitudes(filters, unreddened_fluxes) for this same SED.
   *    Must have one value per filter, otherwise it is ignored.
   */
  void compute_milky_way_extinction(const ext& oneExt,
                                    const vector<flt>& filters,
                                    const vector<double>& unreddened_fluxes);
  /// Integrate #lamb_flux over its full wavelength range using the
  /// trapezoidal rule
  /// @return the integrated value
  double trapzd();
  /*! Add another SED's flux to this one, after resampling both onto a common
   * wavelength grid
   * @param addSED: the SED to add
   * @param rescal: scaling factor applied to @p addSED before summation
   */
  void sumSpectra(SED addSED, const double rescal);
  /*! Reduce the memory footprint of #lamb_flux by keeping only the points
   * needed to integrate the SED within the given filters (plus the two
   * extreme points, kept for interpolation), when the SED has been
   * redshifted (red > 0)
   * @param allFlt: filters the reduced SED must remain compatible with
   */
  void reduce_memory(const vector<flt>& allFlt);

  /*
   * These functions are different depending on the type of SED
   */
  /*! Write this SED to the binary/physical-parameters/doc output streams.
   * Behaviour is specialised in the GalSED/QSOSED/StarSED subclasses.
   * @param ofs: binary output stream for the SED
   * @param ofsPhys: output stream for the physical parameters (GAL only)
   * @param ofsDoc: output stream for the human-readable documentation file
   */
  virtual void writeSED(ofstream& ofs, ofstream& ofsPhys, ofstream& ofsDoc);
  /*! Convenience overload of writeSED() opening the output files from their
   * paths before delegating to the stream-based overload
   * @param binFile: path to the output binary SED file
   * @param physFile: path to the output physical parameters file (GAL only)
   * @param docFile: path to the output documentation file
   */
  inline void writeSED(const string& binFile, const string& physFile,
                       const string& docFile) {
    ofstream sdocOut, sphysOut, sbinOut;
    sdocOut.open(docFile.c_str());
    if (!sdocOut) {
      throw invalid_argument("Can't open doc file compiling the SED " +
                             docFile);
    }
    sbinOut.open(binFile.c_str(), ios::binary | ios::out);
    if (!sbinOut) {
      throw invalid_argument("Can't open binary file compiling the SED " +
                             binFile);
    }
    if (nlib == GAL) {
      sphysOut.open(physFile.c_str());
      if (!sphysOut) {
        throw invalid_argument(
            "Can't open physical para file associated to SED " + physFile);
      }
    }
    writeSED(sbinOut, sphysOut, sdocOut);
  };

  /*! Write the synthetic magnitudes of this SED to the magnitude library
   * output streams. No-op in the base class; specialised in the
   * GalSED/QSOSED/StarSED subclasses.
   * @param outasc: whether to also write an ASCII representation
   * @param ofsBin: binary output stream for the magnitude library
   * @param ofsDat: output stream for the physical parameters (GAL only)
   * @param allFilters: filters the magnitudes were computed for
   * @param magtyp: magnitude system, "AB" or "VEGA"
   */
  virtual void writeMag(bool outasc, ofstream& ofsBin, ofstream& ofsDat,
                        vector<flt> allFilters, string magtyp) {};

  /// Convenience overload of readSEDBin() opening the input file from its
  /// path before delegating to the stream-based overload
  /// @param fname: path to the binary SED library file to read
  inline void readSEDBin(const string& fname) {
    ifstream sbinIn;
    sbinIn.open(fname.c_str(), ios::binary);
    if (!sbinIn) {
      throw invalid_argument("Can't open the binary file compiling the SED " +
                             fname);
    }
    readSEDBin(sbinIn);
  }
  /// read the SED library when it is in binary format
  virtual void readSEDBin(ifstream& ins);
  /// Read the synthetic magnitudes of this SED from a binary magnitude
  /// library stream. No-op in the base class; specialised in the
  /// GalSED/QSOSED/StarSED subclasses.
  /// @param ins: input stream positioned at this SED's magnitude record
  virtual void readMagBin(ifstream& ins) {};
  /// Sum the emission-line contribution into the SED flux. No-op in the base
  /// class; only implemented for GalSED.
  virtual void sumEmLines() {};
  /// for each magnitude \a #mag[k] compute kcorr = mag[k] - mag_z0[k] - distMod
  virtual void kcorrec(const vector<double>& magz0) {};

  /// Compute the physical parameters (mass, SFR, age, luminosities...) of
  /// the SED. No-op in the base class; only implemented for GalSED (see
  /// GalSED::compute_luminosities).
  virtual void compute_luminosities() {};

  /*! Generate spectrum at given redshift, with given normalization, and
   * adding emission lines and extragalactic extinction (using the opacity
   * curve returned by get_opa_vector() for this SED's redshift)
   * \param zin Redshift of the SED
   * \param dmin Scale normalization of the SED
   */
  void generate_spectra(double zin = 0.0, double dmin = 1.0);

  /// Clear #lamb_flux, #mag, #kcorr and #fac_line
  virtual void clean() {
    lamb_flux.clear();
    mag.clear();
    kcorr.clear();
    fac_line.clear();
  };

  /*! Check if the SED is identical to another one
   * @param other: the SED to compare to
   * equality of the following attributes are compared:
   * `nummod`, `ebv`, and `age`
   */
  inline bool is_same_model(const SED& other) const {
    return ((*this).nummod == other.nummod && (*this).ebv == other.ebv &&
            (*this).age == other.age);
  }

  /*!  Return the pair of vectors [lambdas, vals] of wavelength and spectrum
   * values
   * \param minl: Minimum \f$\lambda\f$ of the vector
   * \param maxl: Maximum \f$\lambda\f$ of the vector
   * \param mag: If true, return magnitudes as vals instead of fluxes
   * \param offset: offset of the mag system to be used in case mag is true.
   */
  pair<vector<double>, vector<double>> get_data_vector(double minl, double maxl,
                                                       bool mag,
                                                       double offset = 0.0);

  /*! Apply transformation of the sed based on the redshift (stored in variable
   * red) \f$val\rightarrow val/(1+z)\f$ and \f$\lambda\rightarrow
   * \lambda(1+z)\f$
   */
  void redshift();

  /*! Apply dust extinction to the SED (GAL and GSO only)
   * \param ebv value of E(B-V)
   * \param oneext instance of class ext
   * \param update_ebv: if true, update the stored value of ebv in the SED
   */
  void apply_extinction(const double ebv, const ext& oneext,
                        bool update_ebv = true);

  /*! Apply dust extinction to the emission lines (stored in `fac_line`)
   * Only for galaxies and QSO
   * \param ebv value of E(B-V)
   * \param obj instance of class `ext`
   */
  void apply_extinction_to_lines(double ebv, const ext& obj);

  /*! Apply extinction due to intergalactic medium (only for GAL and QSO)
   * \param opaAll Vector of opacities to compute extinction
   * along the line of sight
   */
  void applyOpa(const vector<opa>& opaAll);

  /// Helper function to append the oneElLambda(wavelength, value) object to the
  /// sed vector
  inline void emplace_back(const double wavelength, const double value) {
    lamb_flux.emplace_back(wavelength, value);
  }

  /*! Helper function to set the sed vector as lambda=x and val = y
   * @param x: vector of lambda value
   * @param y: vector of SED values at each lambda of x
   */
  inline void set_vector(const vector<double>& x, const vector<double>& y) {
    if (x.size() != y.size()) throw runtime_error("vector sizes are different");
    lamb_flux.clear();
    for (size_t k = 0; k < x.size(); k++) {
      emplace_back(x[k], y[k]);
    }
  }
};

/// concrete SED implementation for galaxy objects (object_type GAL)
class GalSED : public SED {
 public:
  vector<double> flEm;  ///< emission-line flux added on top of the continuum,
                        ///< one value per #lamb_flux point
  string format;        ///< SED input format code (e.g. 'A' for ASCII)
  double tau,  ///< e-folding timescale (yr) of an exponentially declining
               ///< star-formation history, SFR(t) \f$\propto e^{-t/\tau}\f$
      zmet,    ///< stellar metallicity
      d4000,   ///< 4000 Angstrom break amplitude, defined as the ratio of
               ///< the integrated flux in [4050,4250] A over [3750,3950] A
      fracEm;  ///< fraction of the emmission line considered

  /// Copy constructor from base class
  GalSED(SED const& p) : SED(p) { nlib = GAL; };
  /// Copy constructor
  GalSED(GalSED const& p) : SED(p) {
    flEm = p.flEm;
    format = p.format;
    tau = p.tau;
    zmet = p.zmet;
    lnir = p.lnir;
    luv = p.luv;
    lopt = p.lopt;
    d4000 = p.d4000;
    fracEm = p.fracEm;
  };

  /// Standard constructor
  GalSED(const string nameC, int nummodC = 0);
  /*! Extended constructor also setting the star-formation history
   * timescale and format
   * \param name Arbitrary name for the SED object, stored via SED::name
   * \param tau e-folding timescale (yr) of the star formation history,
   * stored in #tau
   * \param age age of the stellar population
   * \param format SED input format code, stored in #format
   * \param nummod Identification number of the SED object
   * \param idAge index of the age for this SED object
   */
  GalSED(const string name, double tau, double age, string format, int nummod,
         int idAge);
  ~GalSED() { flEm.clear(); }

  /*! Compute some integrals to be stored in the object
   * This computes variables SED::luv, SED::lopt, SED::lnir, and SED::ltir
   * luv, lopt, lnir, are monochromatic equivalent luminosities, for a source
   * at 10 parsecs. As the SED unit is taken as erg/cm2/s/Hz, the monochromatic
   * luminosity is obtained by integrating the SED in an interval [lmin, lmax],
   * divided by (lmax-lmin) and multiplied by \f$4\pi(10pc)^2\f$. Note that
   * given the units of an SED, it is defined as dF/dnu for F the corresponding
   * flux. As a result the integral shows a \f$\lambda^2/c\f$ term so that
   * \f$\frac{dF}{d\nu} = \frac{dF}{d\lambda} \frac{\lambda^2}{c}\f$ can be
   * integrated in \f$\lambda\f$. For the variables computed here, in order to
   * speed computation, \f$\lambda^2/c\f$ is evaluated at the center of the
   * interval and taken out of the integral.
   *
   */
  void compute_luminosities();
  /*! Compute the nebular continuum emission from the ionizing photon flux,
   * add it to #lamb_flux, and return it
   * @param qi: number flux of H-ionizing photons (see SED::qi)
   * @return the nebular continuum flux added to each point of #lamb_flux
   */
  vector<double> add_neb_cont(double qi);
  /*! Build a GalSED holding only the emission lines for this template,
   * dispatching to the physical or empirical recipe selected by @p emtype
   * @param emtype: emission line method, "PHYS" for the photoionization-based
   * recipe (requires calc_ph()/add_neb_cont() to have been called
   * beforehand), "EMP_UV" or "EMP_SFR" for the empirical recipes based
   * respectively on the UV luminosity or the SFR
   * @return a new GalSED containing the emission-line spectrum
   */
  GalSED generateEmSED(const string& emtype);
  /*! Empirical emission-line recipe based on the absolute UV magnitude
   * @param MNUV_int: intrinsic absolute NUV magnitude
   * @param NUVR: NUV-R rest-frame color
   */
  void generateEmEmpUV(double MNUV_int, double NUVR);
  /*! Empirical emission-line recipe based on the star formation rate
   * @param MNUV_int: star formation rate (\f$M_\odot\f$/yr)
   * @param NUVR: NUV-R rest-frame color
   */
  void generateEmEmpSFR(double MNUV_int, double NUVR);
  /*! Physically-motivated emission-line recipe based on photoionization
   * @param zmet: stellar metallicity
   * @param qi: number flux of H-ionizing photons (see SED::qi)
   */
  void generateEmPhys(double zmet, double qi);
  /// Resample the emission lines onto a spectrum with @p nstep points per
  /// line, to be summed with the continuum by sumEmLines()
  /// @param nstep: number of wavelength steps used to sample each line
  void generateEmSpectra(int nstep);
  /// Add the emission-line flux (#flEm) to the continuum flux
  void sumEmLines();

  /// Compute the k-correction in each filter as :
  /// \f$k = mag(z) - mag(z=0) - \mu\f$
  void kcorrec(const vector<double>& magz0);
  /// Rescale all emission-line fluxes in #fac_line by #fracEm
  void rescaleEmLines();
  /*! Apply a redshift-dependent correction to the [OIII] doublet flux
   * relative to H-beta
   * @param flag: 0 to reference the OIII/Hbeta ratio at z=0, non-zero to
   * reference it at z=2.12 (needed to match the physical recipe)
   */
  void zdepEmLines(int flag);
  /*!
   * Compute the number flux of photons able to ionize HeII, HeI, H, and H2
   * For a given SED, this amounts to compute the integral
   * \f$\int_0^{w_i} SED(\lambda)\cdot \frac{\lambda}{hc}\,d\lambda\quad,\f$
   * where \f$w_i\f$=hc/54.42, hc/24.52, hc/13.60, and 1108.7 A for HeII, HeI,
   H, and H2 respectively,
   * and where \f$hc\f$ is in ergs.A. This normalization assumes that the SED
   are provided in args/cm2/s/A.
   * In practice the integral is approximated by :
   \f$\sum_{\lambda_{min}}^{w_k}\frac{SED_{j-1}+SED_j}{2}\cdot(\lambda_j-\lambda_{j-1})\cdot\frac{\lambda_j}{hc}\f$.
   *
   * Results are stored in the \f$q_i\f$ array member of size 4 of the SED
   instance.
   */
  void calc_ph();

  void writeSED(ofstream& ofs, ofstream& ofsPhys, ofstream& ofsDoc);
  void readSEDBin(ifstream& ins);

  /// Write the synthetic magnitudes and physical parameters of this galaxy
  /// SED to the magnitude library output streams (see SED::writeMag)
  void writeMag(bool outasc, ofstream& ofsBin, ofstream& ofsDat,
                vector<flt> allFilters, string magtyp) const;
  void readMagBin(ifstream& ins);

  /// Clear the base class content (see SED::clean) as well as #flEm
  void clean() {
    SED::clean();
    flEm.clear();
  }
};

/// concrete SED implementation for AGN/QSO objects (object_type QSO)
class QSOSED : public SED {
 public:
  /// Copy constructor from base class
  QSOSED(SED const& p) : SED(p) { nlib = QSO; };
  /// Copy constructor
  QSOSED(QSOSED const& p) : SED(p){};
  /// Standard constructor
  /// @param nameC: name given to the SED object
  /// @param nummodC: identification number given to the SED object
  QSOSED(const string nameC, int nummodC = 0) : SED(nameC, nummodC, "QSO"){};
  ~QSOSED(){};

  /// Write the synthetic magnitudes of this QSO SED to the magnitude
  /// library output streams (see SED::writeMag)
  void writeMag(bool outasc, ofstream& ofsBin, ofstream& ofsDat,
                vector<flt> allFilters, string magtyp) const;

  /// Read the synthetic magnitudes of this QSO SED from a binary magnitude
  /// library stream (see SED::readMagBin)
  void readMagBin(ifstream& ins);
};

/// concrete SED implementation for star objects (object_type Star)
class StarSED : public SED {
 public:
  /// copy constructor from `SED` class
  StarSED(SED const& p) : SED(p) { nlib = STAR; };
  /// copy constructor from `StarSED` class
  StarSED(StarSED const& p) : SED(p){};
  /*! constructor
   * @param name: name given to the SED object
   * @param nummod: identity number given to the SED object
   */
  StarSED(const string name, int nummod = 0) : SED(name, nummod, "STAR") { ; }
  /// destructor (does nothing)
  ~StarSED() { ; }

  /// Write the synthetic magnitudes of this star SED to the magnitude
  /// library output streams (see SED::writeMag)
  void writeMag(bool outasc, ofstream& ofsBin, ofstream& ofsDat,
                vector<flt> allFilters, string magtyp) const;
  /// Read the synthetic magnitudes of this star SED from a binary magnitude
  /// library stream (see SED::readMagBin)
  void readMagBin(ifstream& ins);
};

/*! \brief Structure with a light SED vector
 *
 * This structure is a light version of the class SED.
 * It propose a light version to be used in fit
 */
struct SEDlight {
  vector<object_type> nlib;  ///< object type (GAL/QSO/STAR) of each template
  vector<int> index,         ///< index in the full SED library
      nummod,                ///< index in the initial list of rest-frame SEDs
      extlawId,              ///< index of the extinction law applied
      index_z0;              ///< index of the z=0 version of the template
  vector<double> red,        ///< redshift
      chi2,                  ///< best-fit chi2
      dm,                    ///< normalization of the SED
      luv,                   ///< monochromatic UV luminosity (see SED::luv)
      lopt,            ///< monochromatic optical luminosity (see SED::lopt)
      lnir,            ///< monochromatic NIR luminosity (see SED::lnir)
      mag0,            ///< z=0 reference-band magnitude (see SED::mag0)
      smag0;           ///< 10^(0.4*mag0): scale used by the log-free
                       ///< absolute-magnitude prior test in onesource::fit
  vector<double> ebv,  ///< E(B-V) extinction value
      lgage,           ///< log age (yr)
      lgmass,          ///< log stellar mass
      lgsfr,           ///< log SFR
      lgssfr,          ///< log specific SFR
      ltir;            ///< IR luminosity (see SED::ltir)
  vector<array<double, 3>> colRF;  ///< rest-frame colors of each template
  vector<double> chi2prior;  ///< per-template chi2 penalty, -2 ln(weight),
                             ///< added in onesource::fit. Empty when no
                             ///< prior weights are applied (see
                             ///< PhotoZ::set_prior_weights)

  /*! Append the relevant attributes of a SED template to this light library
   * @param src: the SED template to append
   * @param colRFin: rest-frame colors of @p src, stored in #colRF
   */
  void push_sed(SED const& src, const array<double, 3>& colRFin) {
    nlib.push_back(src.nlib);
    index.push_back(src.index);
    nummod.push_back(src.nummod);
    red.push_back(src.red);
    chi2.push_back(src.chi2);
    dm.push_back(src.dm);
    luv.push_back(src.luv);
    lopt.push_back(src.lopt);
    lnir.push_back(src.lnir);
    ltir.push_back(src.ltir);
    mag0.push_back(src.mag0);
    smag0.push_back(std::pow(10., 0.4 * src.mag0));
    ebv.push_back(src.ebv);
    extlawId.push_back(src.extlawId);
    index_z0.push_back(src.index_z0);
    lgage.push_back(LOG10D(src.age));
    lgmass.push_back(LOG10D(src.mass));
    lgsfr.push_back(LOG10D(src.sfr));
    lgssfr.push_back(LOG10D(src.ssfr));
    colRF.push_back(colRFin);
  }
};

#endif
