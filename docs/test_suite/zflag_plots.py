"""Diagnostic plots of the redshift quality flag Z_FLAG.

Usage::

    python zflag_plots.py CAT_OUT PDZ_FILE [-o zflag.pdf] [--zflag-par NONE]
                          [--zphot mode] [--near-dz 0.05] [--min-mass 0.01]
                          [--max-examples 12] [--seed 0] [--features-out features.ecsv]

CAT_OUT is the ASCII catalogue written by zphota (it must contain the Z_FLAG
column, i.e. Z_FLAG must be in PARA_OUT), PDZ_FILE the BAY_ZG PDZ file written
by zphota with PDZ_OUT (``<PDZ_OUT>_BAY_ZG.prob``), on which Z_FLAG is
computed. The features of the PDZ that build the flag are recomputed in Python
with the same parameters (Z_FLAG_PAR) and checked against the Z_FLAG column.

ZPHOT, the photometric redshift of the figures and of the outlier definition
(|ZPHOT - ZSPEC| / (1 + ZSPEC) > 0.15), is by default the mode of the BAY_ZG
PDZ, i.e. the estimate around which the flag is computed (``--zphot mode``),
or a column of the catalogue (``--zphot Z_BEST``).

The pages of the output PDF are:

1. ZPHOT vs ZSPEC color coded with Z_FLAG (``PlotUtils.zz_plot_flag``);
2. the number of objects per Z_FLAG value, with the outliers superimposed on
   the bars;
2b. the same, with the outliers of each flag value split among the causes
   that explain a ZPHOT far from ZSPEC (see ``outlier_causes`` and
   ``cause_contributions``);
3. the distributions of the PDZ features the flag is made of (error,
   mean/max ratio, tail mass, number of peaks, sigma of the main peak), with
   the thresholds of the flag;
4. |ZPHOT - ZSPEC| / (1 + ZSPEC) as a function of Z_FLAG;
5+. randomly drawn examples of PDZ with the features of the flag
   (``PDF.plot_flag_criteria``) and, for the outliers, their causes.

The split of the outliers among the bits with Shapley values
(``shapley_contributions``, ``flag_histogram_details``) is kept but no longer
in the PDF.

The functions of this file are also used by tests/pdz/run_filter_subsets.py.
"""

import argparse
import itertools
import math
import re

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from lephare._lephare import FlagParams
from matplotlib.backends.backend_pdf import PdfPages
from scipy.signal import find_peaks

import lephare as lp

OUTLIER_LIMIT = 0.15

# Condition of each criterion of the flag, by name (see FlagParams.bits())
CRITERIA = {
    "error": "error > error (and < range/2)",
    "peak_ratio": "mean/max > peak_ratio",
    "tail": "tail > tail",
    "nb_peak": "n_peaks >= nb_peak",
    "catastrophic": "error >= range/2",
}

FEATURES = ("error", "peak_ratio", "tail_mass", "n_peaks", "sigma", "estimate")

# Causes of an outlier (ZPHOT far from ZSPEC), see outlier_causes
CAUSES = ("error", "nb_peak", "tail")
CAUSE_TEXT = {
    "error": "|ZSPEC - ZPHOT| <= error",
    "nb_peak": "ZSPEC within +-sigma of another peak",
    "tail": "|ZSPEC - ZPHOT| >= n_window sigma and mass near ZSPEC",
    "none": "none of the conditions",
}
CAUSE_COLORS = {"error": "C1", "nb_peak": "C8", "tail": "C2", "none": "k"}
NEAR_DZ = 0.05  # half width of the window around ZSPEC, in units of (1 + ZSPEC)
MIN_MASS = 0.01  # minimum PDZ mass in this window for the tail cause


def peak_sigma(x, q, i, fwhm_level):
    """Gaussian-equivalent sigma of the peak of q at index i.

    Same definition as the sigma of the main peak in the C++ zflag(): width
    at fwhm_level times the height of the peak (linear interpolation), at
    least one grid step, divided by 2 sqrt(2 ln(1/fwhm_level)).
    """
    dx = x[1] - x[0]
    level = fwhm_level * q[i]
    lo = i
    while lo > 0 and q[lo] >= level:
        lo -= 1
    xl = x[lo] + (level - q[lo]) / (q[lo + 1] - q[lo]) * dx if q[lo] < level else x[0]
    hi = i
    while hi < len(q) - 1 and q[hi] >= level:
        hi += 1
    xr = x[hi - 1] + (q[hi - 1] - level) / (q[hi - 1] - q[hi]) * dx if q[hi] < level else x[-1]
    return max(xr - xl, dx) / (2 * np.sqrt(2 * np.log(1 / fwhm_level)))


def outlier_causes(x, v, zphot, zspec, res, params, near_dz=NEAR_DZ, min_mass=MIN_MASS):
    """Conditions that explain a photometric redshift far from ZSPEC, for one PDZ.

    The conditions are evaluated for any object with a ZSPEC; they are only
    used for the outliers (see cause_contributions). They do not depend on the
    thresholds of the flag: they say where ZSPEC is with respect to the
    features of the PDZ around ZPHOT.

    - error: ``|ZSPEC - ZPHOT| <= error``, ZSPEC is within the pseudo standard
      deviation of the PDZ around its estimate;
    - nb_peak: the PDZ has at least two peaks (found as for the nb_peak
      criterion: height >= height * max, separated by peak_dz) and ZSPEC is
      within +-sigma of a peak other than the one of ZPHOT (the peak closest
      to ZPHOT), sigma being the Gaussian-equivalent width of that peak
      (``peak_sigma``);
    - tail: ``|ZSPEC - ZPHOT| >= n_window * sigma`` (ZSPEC out of the core of the
      main peak) and the PDZ has a mass of at least min_mass within
      ``+-near_dz * (1 + ZSPEC)`` of ZSPEC.

    Parameters
    ----------
    x, v : arrays
        Redshift grid (regular) and PDZ.
    zphot, zspec : float
        Photometric and spectroscopic redshifts.
    res : ZFlagResult
        Quantities of the flag of this PDZ (error, sigma).
    params : FlagParams
        Parameters of the flag (n_window, height, peak_dz, fwhm_level).
    near_dz : float
        Half width of the window around ZSPEC, in units of (1 + ZSPEC).
    min_mass : float
        Minimum PDZ mass in this window for the tail cause.

    Returns
    -------
    causes : dict
        cause -> bool, for the causes of CAUSES.
    mass : float
        PDZ mass within +-near_dz * (1 + ZSPEC) of ZSPEC.
    """
    x = np.asarray(x, dtype=float)
    q = np.clip(np.asarray(v, dtype=float), 0, None)
    dx = x[1] - x[0]
    q = q / np.trapezoid(q, x)
    d = abs(zspec - zphot)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (q[1:] + q[:-1]) * dx)])
    w = near_dz * (1 + zspec)
    mass = float(np.interp(zspec + w, x, cum) - np.interp(zspec - w, x, cum))

    nb_peak = False
    dist = max(1, int(np.ceil(params.peak_dz / dx - 1.0e-6)))
    peaks, _ = find_peaks(q, height=params.height * q.max(), distance=dist)
    if len(peaks) >= 2:
        main = peaks[np.argmin(np.abs(x[peaks] - zphot))]
        for p in peaks:
            if p != main and abs(zspec - x[p]) <= peak_sigma(x, q, p, params.fwhm_level):
                nb_peak = True
                break
    causes = {
        "error": bool(d <= res.error),
        "nb_peak": nb_peak,
        "tail": bool(d >= params.n_window * res.sigma and mass >= min_mass),
    }
    return causes, mass


def zphot_name(t):
    """Name of the photometric redshift used for the figures and the outliers."""
    z = t.meta.get("ZPHOT", "Z_BEST")
    return "ZPHOT (PDZ mode)" if z == "mode" else z


def feature_specs(params):
    """(column, label, thresholds, criterion) of the PDZ features of the flag.

    criterion is the name of the criterion using the feature (None for sigma,
    which only defines the core used by the tail criterion).
    """
    return [
        ("PDZ_ERROR", "error (pseudo std around estimate)", [params.error], "error"),
        ("PDZ_PEAK_RATIO", "mean / max", [params.peak_ratio], "peak_ratio"),
        ("PDZ_TAIL_MASS", f"tail mass outside $\\pm${params.n_window:g}$\\sigma$", [params.tail], "tail"),
        ("PDZ_N_PEAKS", "number of peaks", [params.nb_peak - 0.5], "nb_peak"),
        ("PDZ_SIGMA", f"sigma of main peak (width at {params.fwhm_level:g} max)", [], None),
    ]


def bits_text(params):
    """Bits of the enabled criteria and disabled criteria, one per line."""
    bit = dict(params.bits())
    return "\n".join(
        f"bit {bit[name]:>2}: {txt}" if name in bit else f"   [-]: {name} disabled"
        for name, txt in CRITERIA.items()
    )


def read_lephare_ascii(filename):
    """Read an ASCII zphota output into an astropy Table.

    Column names and positions are taken from the ``# Format:`` header line
    (``NAME i`` or ``NAME()i-j`` for vector columns).
    """
    fmt = None
    with open(filename) as f:
        lines = f.readlines()
    for k, line in enumerate(lines):
        if line.startswith("# Format:"):
            fmt = lines[k + 1].lstrip("#")
            break
    if fmt is None:
        raise ValueError(f"no '# Format:' line in {filename}")
    # "IDENT 1 Z_BEST 2 ... MAG_OBS()21-50 ERR_MAG_OBS()51-80 ..."
    cols = []
    for name, i, j in re.findall(r"(\S+?)\s*(\d+)(?:-(\d+))?(?=\s|$)", fmt):
        cols.append((name, int(i) - 1, int(j) if j else None))

    rows = [line.split() for line in lines if not line.startswith("#") and line.strip()]
    t = Table()
    for name, i, j in cols:
        if name == "STRING_INPUT":
            continue  # may contain several tokens, not needed here
        if j is None:
            t[name] = np.array([float(r[i]) for r in rows])
        else:
            t[name] = np.array([[float(v) for v in r[i:j]] for r in rows])
    for name in ("IDENT", "Z_FLAG", "NBAND_USED", "CONTEXT", "MOD_BEST"):
        if name in t.colnames:
            t[name] = t[name].astype(np.int64)
    return t


def read_pdz(filename):
    """Read a zphota PDZ file: returns (ids, zgrid, pdz[nobj, nz])."""
    zgrid = None
    with open(filename) as f:
        for line in f:
            if line.startswith("# Id"):
                zgrid = np.array([float(re.sub("^P", "", s)) for s in line.split()[2:]])
                break
    data = np.loadtxt(filename, comments="#", ndmin=2)
    return data[:, 0].astype(np.int64), zgrid, data[:, 1:]


def make_pdf_object(zgrid, values):
    """Build a lephare.PDF from a PDZ sampled on a regular grid."""
    pdf = lp.PDF(float(zgrid[0]), float(zgrid[-1]), len(zgrid))
    if not np.allclose(np.array(pdf.xaxis), zgrid, atol=1e-6):
        raise ValueError("the PDZ grid is not regularly sampled")
    pdf.setYvals(np.clip(values, 0, None))
    return pdf


def add_features(t, zgrid, pdz, params, zphot="mode", near_dz=NEAR_DZ, min_mass=MIN_MASS):
    """Add the features of the flag and the causes of the outliers to a catalogue.

    t must have the columns IDENT, Z_FLAG, Z_BEST, ZSPEC, CHI_BEST and
    CHI_STAR; pdz[k] is the PDZ of the row k of t (None if not available),
    sampled on zgrid. zphot is the photometric redshift used for the figures
    and the outliers: "mode" for the mode of the PDZ (the estimate of the
    flag), or the name of a column of t (e.g. "Z_BEST").

    Adds the columns PDZ_<FEATURE> (PDZ_ESTIMATE is the mode of the PDZ),
    PDZ_FLAG (flag recomputed from the PDZ with lephare.PDF.quality_flag),
    ZPHOT, DZ ((ZPHOT - ZSPEC) / (1 + ZSPEC), NaN without ZSPEC), GALAXY
    (CHI_BEST <= CHI_STAR), CAUSE_<CAUSE> and MASS_NEAR_ZSPEC (see
    outlier_causes, False/NaN without ZSPEC), and returns a dict
    IDENT -> lephare.PDF.
    """
    n = len(t)
    res = {name: np.full(n, np.nan) for name in ("flag",) + FEATURES}
    results = [None] * n
    pdf_objs = {}
    for k, ident in enumerate(t["IDENT"]):
        if pdz[k] is None:
            continue
        pdf = make_pdf_object(zgrid, pdz[k])
        pdf_objs[ident] = pdf
        r = pdf.quality_flag(params)
        results[k] = r
        for name in res:
            res[name][k] = getattr(r, name)
    for name, col in res.items():
        t["PDZ_" + name.upper()] = col

    zs = np.asarray(t["ZSPEC"], dtype=float)
    spec = (zs > 0) & (zs < 9)
    zp = t["PDZ_ESTIMATE"] if zphot == "mode" else t[zphot]
    t["ZPHOT"] = np.asarray(zp, dtype=float)
    t["DZ"] = np.where(spec, (t["ZPHOT"] - zs) / (1 + zs), np.nan)
    t["GALAXY"] = np.asarray(t["CHI_BEST"]) <= np.asarray(t["CHI_STAR"])

    causes = {c: np.zeros(n, dtype=bool) for c in CAUSES}
    mass = np.full(n, np.nan)
    for k in np.where(spec & np.isfinite(t["ZPHOT"]))[0]:
        if results[k] is None or results[k].flag < 0:
            continue
        c, mass[k] = outlier_causes(
            zgrid, pdz[k], t["ZPHOT"][k], zs[k], results[k], params, near_dz=near_dz, min_mass=min_mass
        )
        for name, val in c.items():
            causes[name][k] = val
    for name, col in causes.items():
        t["CAUSE_" + name.upper()] = col
    t["MASS_NEAR_ZSPEC"] = mass

    t.meta["Z_FLAG_PAR"] = params.to_string()
    t.meta["ZGRID"] = [float(zgrid[0]), float(zgrid[-1]), float(zgrid[1] - zgrid[0])]
    t.meta["ZPHOT"] = zphot
    t.meta["CAUSE_NEAR_DZ"] = near_dz
    t.meta["CAUSE_MIN_MASS"] = min_mass
    return pdf_objs


def load_run(catalogue, pdz_file, params, **kwargs):
    """Read a zphota run (ASCII catalogue and PDZ file) and add the features
    of the flag (see add_features, which gets kwargs). Returns the Table and
    IDENT -> PDF."""
    t = read_lephare_ascii(catalogue)
    if "Z_FLAG" not in t.colnames:
        raise SystemExit(f"Z_FLAG is not in {catalogue}: add it to PARA_OUT")
    ids, zgrid, pdz = read_pdz(pdz_file)
    row_of = {i: k for k, i in enumerate(ids)}
    rows = [pdz[row_of[i]] if i in row_of else None for i in t["IDENT"]]
    pdf_objs = add_features(t, zgrid, rows, params, **kwargs)
    return t, pdf_objs


def load_table(output, params, pdf_col="PDF_BAY_ZG()", **kwargs):
    """Add the features of the flag to the output table of lephare.process.

    The table must contain the PDZ column pdf_col (PDZ_TYPE BAY_ZG), whose
    grid is in the meta data BAY_ZG. Returns a copy of the table with the
    features (see add_features, which gets kwargs), without the PDZ column,
    and IDENT -> PDF.
    """
    if "Z_FLAG" not in output.colnames:
        raise ValueError("Z_FLAG is not in the table: add it to PARA_OUT")
    key = pdf_col[len("PDF_") : -2]
    zgrid = np.array([float(z) for z in str(output.meta[key]).split()])
    pdz = np.asarray(output[pdf_col], dtype=float)
    t = output.copy()
    t.remove_column(pdf_col)
    if t["IDENT"].dtype.kind in "US":
        try:
            t["IDENT"] = np.asarray(t["IDENT"]).astype(np.int64)
        except ValueError:
            pass  # non numerical identifiers are kept as strings
    pdf_objs = add_features(t, zgrid, list(pdz), params, **kwargs)
    return t, pdf_objs


def hide_zflag(catalogue, output):
    """Copy a zphota ASCII catalogue so that figuresLPZ.py does not find Z_FLAG.

    figuresLPZ.py colours its photo-z vs spec-z figures (per magnitude bin)
    with Z_FLAG and adds figures versus Z_FLAG when it finds the column in
    the header. Renaming the column in the header of a copy keeps the
    original LePHARE figures; the Z_FLAG figures are those of this file.
    """
    with open(catalogue) as fin, open(output, "w") as fout:
        after_format = False
        for line in fin:
            if after_format:
                line = re.sub(r"(?<=\s)Z_FLAG(?=\s)", "Z_FLAG_HIDDEN", line)
            after_format = line.startswith("# Format:")
            fout.write(line)


def print_summary(t):
    zflag = np.asarray(t["Z_FLAG"])
    valid = zflag >= 0
    same = np.sum(t["PDZ_FLAG"][valid] == zflag[valid])
    print(f"Z_FLAG_PAR: {t.meta['Z_FLAG_PAR']}")
    print(f"{len(t)} objects, {np.sum(valid)} with a valid Z_FLAG, {np.sum(~valid)} invalid (-99)")
    print(f"Z_FLAG recomputed from the PDZ file identical for {same}/{np.sum(valid)} objects")
    for v, c in zip(*np.unique(zflag, return_counts=True), strict=True):
        print(f"  Z_FLAG = {v:4d}: {c} objects")
    if "CAUSE_TAIL" in t.colnames:
        tot = cause_contributions(t, total=True)
        if tot["n_out"]:
            print(
                f"ZPHOT: {zphot_name(t)}; {tot['n_out']} outliers, attributed to: "
                + ", ".join(f"{c} {100 * f:.1f}%" for c, (_, f) in tot["causes"].items())
            )


def save(pp, fig):
    pp.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def page_zz_flag(pp, t):
    """ZPHOT vs ZSPEC color coded by Z_FLAG, all sources with a ZSPEC."""
    sel = np.isfinite(np.asarray(t["DZ"])) & (np.asarray(t["Z_FLAG"]) >= 0)
    if not np.any(sel):
        return
    plt.close("all")
    tz = t[sel]
    tz["Z_BEST"] = tz["ZPHOT"]  # zz_plot_flag plots Z_BEST
    lp.PlotUtils(tz).zz_plot_flag()
    for num in plt.get_fignums():
        fig = plt.figure(num)
        if fig.axes:
            fig.axes[0].set_title(f"N = {np.sum(sel)}, Z_FLAG_PAR: {t.meta['Z_FLAG_PAR']}", fontsize=6)
            fig.axes[0].set_ylabel(zphot_name(t))
            pp.savefig(fig, bbox_inches="tight")
    plt.close("all")


def page_flag_histogram(pp, t):
    """Number of objects per Z_FLAG value, with the outliers superimposed."""
    zflag = np.asarray(t["Z_FLAG"])
    dz = np.abs(np.asarray(t["DZ"]))
    spec = np.isfinite(dz)
    values = np.unique(zflag)
    labels = [str(v) for v in values]
    n_all = np.array([np.sum(zflag == v) for v in values])
    n_spec = np.array([np.sum((zflag == v) & spec) for v in values])
    n_out = np.array([np.sum((zflag == v) & spec & (dz > OUTLIER_LIMIT)) for v in values])

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.bar(labels, n_all, color="C0", label="all objects")
    ax.bar(labels, n_out, color="C3", label=f"outliers (|dz|/(1+z) > {OUTLIER_LIMIT:g})")
    for k in range(len(values)):
        eta = n_out[k] / n_spec[k] if n_spec[k] else np.nan
        ax.annotate(
            f"N={n_all[k]}\n$\\eta$={100 * eta:.1f}%",
            (k, n_all[k]),
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=8,
        )
    ax.set_yscale("log")
    ax.set_ylim(0.8, n_all.max() * 3)
    ax.set_xlabel("Z_FLAG")
    ax.set_ylabel("N objects")
    ax.set_title(f"Z_FLAG distribution (N={len(t)}); $\\eta$: outlier fraction among objects with ZSPEC")
    ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    save(pp, fig)


def shapley_contributions(zflag, outlier, min_count=20):
    """Contribution of each bit of a Z_FLAG value to its outlier fraction.

    For a flag value F made of the bits S, the outlier fraction of the objects
    with exactly this flag, eta(F), is split among the bits of F with the
    Shapley value of the game v(T) = eta(T) - eta(0), T in the subsets of S,
    where eta(T) is the outlier fraction of the objects whose flag is exactly
    T (the "sub-flags" of F)::

        phi_b(F) = sum_{T subset of S - {b}} |T|! (|S| - |T| - 1)! / |S|! [eta(T + b) - eta(T)]

    so that ``eta(0) + sum_b phi_b(F) = eta(F)``: phi_b is the excess of outlier
    fraction brought by the bit b, averaged over all the orders in which the
    bits of F can be added. phi_b can be negative.

    Parameters
    ----------
    zflag : array of int
        Z_FLAG of the objects (negative values, i.e. no flag, are ignored).
    outlier : array of bool
        Outlier status of the same objects. Only give objects with a ZSPEC.
    min_count : int
        Minimum number of objects of every sub-flag of F (F included); below,
        the contributions of F are NaN (eta of a sub-flag too noisy or
        undefined).

    Returns
    -------
    dict
        ``{F: ((bit, phi_bit), ...)}`` for every flag value F > 0 present, the
        bits in increasing order. Use ``dict(FlagParams.bits())`` to name the
        bits. The baseline eta(0) is under the key 0, as ``((0, eta(0)),)``.
    """
    zflag = np.asarray(zflag).astype(int)
    outlier = np.asarray(outlier, dtype=bool)
    keep = zflag >= 0
    zflag, outlier = zflag[keep], outlier[keep]
    values, counts = np.unique(zflag, return_counts=True)
    count = dict(zip(values.tolist(), counts.tolist(), strict=True))
    eta = {v: float(np.mean(outlier[zflag == v])) for v in count}

    def eta_ok(v):
        return eta[v] if count.get(v, 0) >= min_count else np.nan

    result = {0: ((0, eta_ok(0)),)}
    for flag in values.tolist():
        if flag == 0:
            continue
        bits = [1 << i for i in range(flag.bit_length()) if flag & (1 << i)]
        n = len(bits)
        contrib = []
        for b in bits:
            rest = [x for x in bits if x != b]
            phi = 0.0
            for k in range(n):
                weight = math.factorial(k) * math.factorial(n - k - 1) / math.factorial(n)
                for subset in itertools.combinations(rest, k):
                    base = sum(subset)
                    phi += weight * (eta_ok(base + b) - eta_ok(base))
            contrib.append((b, phi))
        result[flag] = tuple(contrib)
    return result


# Color of each criterion in the plots of the bit contributions
CRITERION_COLORS = {
    "error": "C1",
    "peak_ratio": "C4",
    "tail": "C2",
    "nb_peak": "C8",
    "catastrophic": "C5",
}


def flag_histogram_details(pp, t, params, min_count=20):
    """page_flag_histogram with the contribution of each bit to the outliers.

    For each Z_FLAG value F, the bars of the number of objects N (blue) and of
    outliers N_out (red) are those of page_flag_histogram. Over them, grouped
    bars split N_out among the baseline of the flag 0, N_spec(F) * eta(0)
    (black), and the bits of F, N_spec(F) * phi_b(F) (see
    shapley_contributions), so that the grouped bars of a flag add up to its
    N_out. Negative contributions are drawn hatched, with their absolute value.
    The share of N_out of each grouped bar is written above it. Flags with a
    sub-flag of less than `min_count` objects with a ZSPEC have no grouped bars.
    """
    zflag = np.asarray(t["Z_FLAG"])
    dz = np.abs(np.asarray(t["DZ"]))
    spec = np.isfinite(dz)
    values = np.unique(zflag)
    labels = [str(v) for v in values]
    n_all = np.array([np.sum(zflag == v) for v in values])
    n_spec = np.array([np.sum((zflag == v) & spec) for v in values])
    n_out = np.array([np.sum((zflag == v) & spec & (dz > OUTLIER_LIMIT)) for v in values])
    shap = shapley_contributions(zflag[spec], dz[spec] > OUTLIER_LIMIT, min_count=min_count)
    name = {b: n for n, b in params.bits()}
    eta0 = shap[0][0][1]

    fig, ax = plt.subplots(figsize=(max(9, 0.6 * len(values) + 4), 5.5))
    ax.bar(labels, n_all, color="C0", alpha=0.35, label="all objects")
    ax.bar(labels, n_out, color="C3", alpha=0.5, label=f"outliers (|dz|/(1+z) > {OUTLIER_LIMIT:g})")
    handles = {}
    ymin = 0.1
    for k, v in enumerate(values):
        if v <= 0 or v not in shap or n_out[k] == 0:
            continue
        parts = [("eta(0)", eta0)] + [(name.get(b, f"bit {b}"), phi) for b, phi in shap[v]]
        if not np.all(np.isfinite([p for _, p in parts])):
            ax.annotate(
                "n/a",
                (k, n_out[k]),
                xytext=(0, 2),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=6,
                color="0.4",
            )
            continue
        width = 0.8 / len(parts)
        for j, (crit, phi) in enumerate(parts):
            x = k - 0.4 + width * (j + 0.5)
            h = n_spec[k] * phi
            color = "k" if crit == "eta(0)" else CRITERION_COLORS.get(crit, "0.5")
            bar = ax.bar(
                x,
                abs(h),
                width=width,
                color=color,
                edgecolor=color,
                linewidth=0.5,
                hatch="////" if h < 0 else None,
                fill=h >= 0,
            )
            handles.setdefault(crit, bar)
            if abs(h) > ymin:
                ax.annotate(
                    f"{100 * h / n_out[k]:.0f}%",
                    (x, abs(h)),
                    xytext=(0, 1),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=5,
                    rotation=90,
                )
    for k in range(len(values)):
        eta = n_out[k] / n_spec[k] if n_spec[k] else np.nan
        ax.annotate(
            f"N={n_all[k]}\nN$_{{out}}$={n_out[k]}\n$\\eta$={100 * eta:.1f}%",
            (k, n_all[k]),
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=6,
        )
    ax.set_yscale("log")
    ax.set_ylim(ymin, n_all.max() * 6)
    ax.set_xlabel("Z_FLAG")
    ax.set_ylabel("N objects")
    ax.set_title(
        "Contribution of each bit to the outliers of each Z_FLAG (Shapley values), "
        f"$\\eta(0)$ = {100 * eta0:.1f}%",
        fontsize=9,
    )
    order = [c for c in ["eta(0)", *CRITERIA] if c in handles]
    leg1 = ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.add_artist(leg1)
    bit = dict(params.bits())
    ax.legend(
        [handles[c] for c in order],
        ["flag 0 baseline $N_{spec}\\,\\eta(0)$" if c == "eta(0)" else f"bit {bit[c]}: {c}" for c in order],
        fontsize=7,
        loc="upper left",
        bbox_to_anchor=(1.01, 0.8),
        title="share of $N_{out}$ (hatched: < 0)",
        title_fontsize=7,
    )
    fig.tight_layout()
    save(pp, fig)


def cause_contributions(t, total=False, outlier_limit=OUTLIER_LIMIT):
    """Split of the outliers of each Z_FLAG value among their causes.

    Each outlier (|DZ| > outlier_limit) is shared equally among the causes
    whose condition it satisfies (CAUSE_<CAUSE> columns, see outlier_causes),
    or attributed to "none" if it satisfies none of them. The shares of the
    outliers of a flag value thus add up to its number of outliers.

    Returns
    -------
    dict
        ``{F: {"n_out": N_out, "causes": {cause: (n_attributed, fraction)}}}``
        for each flag value F >= 0, fraction = n_attributed / N_out (NaN if no
        outlier), the causes being CAUSES + ("none",). With total=True, the
        same for all the flag values together: ``{"n_out": ..., "causes": ...}``.
    """
    zflag = np.asarray(t["Z_FLAG"])
    dz = np.abs(np.asarray(t["DZ"], dtype=float))
    out = np.isfinite(dz) & (dz > outlier_limit) & (zflag >= 0)
    met = np.column_stack([np.asarray(t["CAUSE_" + c.upper()], dtype=bool) for c in CAUSES])
    k = met.sum(axis=1)
    share = np.zeros((len(t), len(CAUSES) + 1))
    share[k > 0, :-1] = met[k > 0] / k[k > 0, None]
    share[k == 0, -1] = 1.0
    names = CAUSES + ("none",)

    def split(sel):
        n_out = int(np.sum(sel))
        att = share[sel].sum(axis=0)
        frac = att / n_out if n_out else np.full(len(names), np.nan)
        return {
            "n_out": n_out,
            "causes": {c: (float(a), float(f)) for c, a, f in zip(names, att, frac, strict=True)},
        }

    if total:
        return split(out)
    return {int(v): split(out & (zflag == v)) for v in np.unique(zflag[zflag >= 0])}


def cause_combinations(t, outlier_limit=OUTLIER_LIMIT):
    """Fraction of the outliers per combination of satisfied causes, e.g.
    ``{"tail": 0.6, "error+tail": 0.1, "none": 0.05, ...}`` (correlations
    between the causes), sorted by decreasing fraction."""
    zflag = np.asarray(t["Z_FLAG"])
    dz = np.abs(np.asarray(t["DZ"], dtype=float))
    out = np.isfinite(dz) & (dz > outlier_limit) & (zflag >= 0)
    if not np.any(out):
        return {}
    met = {c: np.asarray(t["CAUSE_" + c.upper()], dtype=bool)[out] for c in CAUSES}
    keys = ["+".join(c for c in CAUSES if met[c][i]) or "none" for i in range(int(out.sum()))]
    names, counts = np.unique(keys, return_counts=True)
    order = np.argsort(-counts, kind="stable")
    return {str(names[i]): counts[i] / out.sum() for i in order}


def page_flag_causes(pp, t, params):
    """page_flag_histogram with the outliers of each flag split among their causes.

    For each Z_FLAG value, the bars of the number of objects (blue) and of
    outliers (red) are those of page_flag_histogram. Over them, grouped bars
    give the number of outliers attributed to each cause (cause_contributions),
    which add up to the number of outliers; the share of the outliers is written
    above each bar. The box gives the fraction of all the outliers per
    combination of causes.
    """
    zflag = np.asarray(t["Z_FLAG"])
    dz = np.abs(np.asarray(t["DZ"]))
    spec = np.isfinite(dz)
    values = np.unique(zflag)
    labels = [str(v) for v in values]
    n_all = np.array([np.sum(zflag == v) for v in values])
    n_spec = np.array([np.sum((zflag == v) & spec) for v in values])
    n_out = np.array([np.sum((zflag == v) & spec & (dz > OUTLIER_LIMIT)) for v in values])
    contrib = cause_contributions(t)
    names = CAUSES + ("none",)

    fig, ax = plt.subplots(figsize=(max(9, 0.6 * len(values) + 4), 5.5))
    ax.bar(labels, n_all, color="C0", alpha=0.35, label="all objects")
    ax.bar(labels, n_out, color="C3", alpha=0.5, label=f"outliers (|dz|/(1+z) > {OUTLIER_LIMIT:g})")
    handles = {}
    ymin = 0.3
    width = 0.8 / len(names)
    for k, v in enumerate(values):
        if v < 0 or n_out[k] == 0:
            continue
        for j, c in enumerate(names):
            n_att, frac = contrib[int(v)]["causes"][c]
            if n_att <= 0:
                continue
            x = k - 0.4 + width * (j + 0.5)
            handles[c] = ax.bar(x, n_att, width=width, color=CAUSE_COLORS[c])
            if n_att > ymin:
                ax.annotate(
                    f"{100 * frac:.0f}%",
                    (x, n_att),
                    xytext=(0, 1),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=5,
                    rotation=90,
                )
    for k in range(len(values)):
        eta = n_out[k] / n_spec[k] if n_spec[k] else np.nan
        ax.annotate(
            f"N={n_all[k]}\nN$_{{out}}$={n_out[k]}\n$\\eta$={100 * eta:.1f}%",
            (k, n_all[k]),
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=6,
        )
    ax.set_yscale("log")
    ax.set_ylim(ymin, n_all.max() * 6)
    ax.set_xlabel("Z_FLAG")
    ax.set_ylabel("N objects")
    ax.set_title(f"Causes of the outliers per Z_FLAG value; ZPHOT: {zphot_name(t)}", fontsize=9)
    leg1 = ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.add_artist(leg1)
    order = [c for c in names if c in handles]
    ax.legend(
        [handles[c] for c in order],
        [f"{c}: {CAUSE_TEXT[c]}" for c in order],
        fontsize=7,
        loc="upper left",
        bbox_to_anchor=(1.01, 0.82),
        title="outliers attributed to (equal shares)",
        title_fontsize=7,
    )
    tot = cause_contributions(t, total=True)
    combos = cause_combinations(t)
    text = (
        f"All outliers: N = {tot['n_out']}\n"
        + "\n".join(f"  {c:>8}: {100 * f:5.1f}%" for c, (_, f) in tot["causes"].items())
        + "\nCombinations of causes:\n"
        + "\n".join(f"  {c:>20}: {100 * f:5.1f}%" for c, f in combos.items())
        + f"\n\nn_window = {params.n_window:g}, mass near ZSPEC:\n"
        f">= {t.meta.get('CAUSE_MIN_MASS', MIN_MASS):g} within "
        f"+-{t.meta.get('CAUSE_NEAR_DZ', NEAR_DZ):g}(1+ZSPEC)"
    )
    ax.text(1.01, 0.5, text, transform=ax.transAxes, fontsize=6.5, family="monospace", va="top")
    fig.tight_layout()
    save(pp, fig)


def page_feature_histograms(pp, t, params, density=False, log=True):
    """Distributions of the PDZ features, inliers and outliers side by side.

    Only the objects with a ZSPEC are used; outliers have
    |Z_BEST - ZSPEC| / (1 + ZSPEC) > OUTLIER_LIMIT.
    """
    valid = np.asarray(t["Z_FLAG"]) >= 0
    adz = np.abs(np.asarray(t["DZ"]))
    spec = np.isfinite(adz)
    outlier = spec & (adz > OUTLIER_LIMIT)
    inlier = spec & ~outlier
    enabled = dict(params.bits())
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.5))
    axs = axs.ravel()
    for ax, (col, label, thresholds, criterion) in zip(axs, feature_specs(params), strict=False):
        x = np.asarray(t[col])
        ok = np.isfinite(x) & valid & spec
        if not np.any(ok):
            continue
        if col == "PDZ_N_PEAKS":
            bins = np.arange(-0.5, max(np.nanmax(x[ok]), 3) + 1.5, 1)
        else:
            bins = np.linspace(np.nanmin(x[ok]), np.nanmax(x[ok]), 26)
        ax.hist(
            [x[ok & inlier], x[ok & outlier]],
            bins=bins,
            color=["C0", "C3"],
            label=[f"inliers (N={np.sum(ok & inlier)})", f"outliers (N={np.sum(ok & outlier)})"],
            density=density,
            log=log,
        )
        on = criterion in enabled
        for th in thresholds:
            ax.axvline(
                th,
                color="k" if on else "0.6",
                ls="--",
                lw=1.5,
                label="threshold" if on else "threshold (disabled)",
            )
        ax.set_yscale("log")
        ax.set_xlabel(label)
        ax.set_ylabel("N")
        ax.legend(fontsize=7)
    axs[-1].axis("off")
    zmin, zmax, dz = t.meta["ZGRID"]
    axs[-1].text(
        0.0,
        0.5,
        "Features recomputed from the\nBAY_ZG PDZ with PDF.quality_flag\n"
        f"Objects with ZSPEC; outliers:\n|dz|/(1+z) > {OUTLIER_LIMIT:g}\n\n"
        + bits_text(params)
        + f"\n\nPDZ grid: {zmin:g} -> {zmax:g}, dz = {dz:g}",
        family="monospace",
        fontsize=9,
        va="center",
    )
    fig.suptitle(t.meta["Z_FLAG_PAR"], fontsize=8)
    fig.tight_layout()
    save(pp, fig)


def page_dz_vs_flag(pp, t, seed=0):
    """|ZPHOT - ZSPEC| / (1 + ZSPEC) as a function of Z_FLAG."""
    dz = np.abs(np.asarray(t["DZ"]))
    zflag = np.asarray(t["Z_FLAG"])
    sel = np.isfinite(dz) & (zflag >= 0)
    if not np.any(sel):
        return
    rng = np.random.default_rng(seed)
    dz, zflag = np.clip(dz[sel], 1e-5, None), zflag[sel]
    values = np.unique(zflag)
    fig, ax = plt.subplots(figsize=(8, 5))
    for k, v in enumerate(values):
        m = zflag == v
        ax.scatter(k + rng.uniform(-0.2, 0.2, m.sum()), dz[m], s=8, alpha=0.6)
        nmad = 1.4826 * np.median(dz[m])
        eta = np.mean(dz[m] > OUTLIER_LIMIT)
        ax.annotate(
            f"N={m.sum()}\n$\\eta$={100 * eta:.1f}%\nnmad={nmad:.3f}",
            (k, 1.01),
            xycoords=("data", "axes fraction"),
            ha="center",
            va="bottom",
            fontsize=7,
        )
    ax.axhline(OUTLIER_LIMIT, color="r", ls="--", lw=1, label=f"outlier limit {OUTLIER_LIMIT:g}")
    ax.set_yscale("log")
    ax.set_xticks(range(len(values)))
    ax.set_xticklabels([str(v) for v in values])
    ax.set_xlabel("Z_FLAG")
    ax.set_ylabel(f"|ZPHOT - ZSPEC| / (1 + ZSPEC), ZPHOT: {zphot_name(t)}")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    save(pp, fig)


def pages_examples(pp, t, pdf_objs, params, max_examples=12, seed=0, per_page=4):
    """Randomly drawn PDZ with the features of the flag superimposed."""
    candidates = [k for k, ident in enumerate(t["IDENT"]) if ident in pdf_objs]
    if not candidates or max_examples <= 0:
        return
    rng = np.random.default_rng(seed)
    chosen = rng.choice(candidates, size=min(max_examples, len(candidates)), replace=False)
    chosen = sorted(chosen, key=lambda k: (t["Z_FLAG"][k], t["IDENT"][k]))
    for start in range(0, len(chosen), per_page):
        batch = chosen[start : start + per_page]
        fig, axs = plt.subplots(per_page, 1, figsize=(10, 3.25 * per_page))
        for ax, k in zip(axs, batch, strict=False):
            ident = t["IDENT"][k]
            dz = t["DZ"][k]
            spec_txt = f", ZSPEC={t['ZSPEC'][k]:.3f}, dz/(1+z)={dz:+.3f}" if np.isfinite(dz) else ""
            if np.isfinite(dz) and abs(dz) > OUTLIER_LIMIT:
                met = [c for c in CAUSES if t["CAUSE_" + c.upper()][k]]
                spec_txt += f", outlier: {'+'.join(met) or 'no cause'}"
            zp_txt = f"mode={t['PDZ_ESTIMATE'][k]:.3f}, Z_BEST={t['Z_BEST'][k]:.3f}"
            pdf_objs[ident].plot_flag_criteria(
                params=params,
                ax=ax,
                title=(
                    f"Id {ident}: Z_FLAG={t['Z_FLAG'][k]}, {zp_txt}{spec_txt}, NBAND={t['NBAND_USED'][k]}"
                ),
            )
            if np.isfinite(dz):
                ax.axvline(t["ZSPEC"][k], color="green", lw=1.5)
        for ax in axs[len(batch) :]:
            ax.axis("off")
        fig.tight_layout()
        save(pp, fig)


def make_zflag_pdf(output, t, pdf_objs, params, max_examples=12, seed=0):
    """Write all the Z_FLAG pages of one run in `output`."""
    with PdfPages(output) as pp:
        page_zz_flag(pp, t)
        page_flag_histogram(pp, t)
        page_flag_causes(pp, t, params)
        page_feature_histograms(pp, t, params)
        page_dz_vs_flag(pp, t, seed=seed)
        pages_examples(pp, t, pdf_objs, params, max_examples=max_examples, seed=seed)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("catalogue", help="ASCII output catalogue of zphota (with Z_FLAG)")
    parser.add_argument("pdz", help="BAY_ZG PDZ file written by zphota")
    parser.add_argument("-o", "--output", default="zflag.pdf", help="output PDF file")
    parser.add_argument("--zflag-par", default="NONE", help="Z_FLAG_PAR used in zphota (default: NONE)")
    parser.add_argument(
        "--zphot",
        default="mode",
        help="redshift of the figures and outliers: mode (of the PDZ, default) or a column (Z_BEST)",
    )
    parser.add_argument(
        "--near-dz", type=float, default=NEAR_DZ, help="window around ZSPEC for the tail cause, x (1+ZSPEC)"
    )
    parser.add_argument(
        "--min-mass", type=float, default=MIN_MASS, help="PDZ mass in this window for the tail cause"
    )
    parser.add_argument("--max-examples", type=int, default=12, help="maximum number of example PDZ")
    parser.add_argument("--seed", type=int, default=0, help="seed of the random draw of the examples")
    parser.add_argument("--features-out", default=None, help="save the catalogue with the PDZ features")
    args = parser.parse_args()

    params = FlagParams.from_string(args.zflag_par)
    t, pdf_objs = load_run(
        args.catalogue, args.pdz, params, zphot=args.zphot, near_dz=args.near_dz, min_mass=args.min_mass
    )
    print_summary(t)
    make_zflag_pdf(args.output, t, pdf_objs, params, max_examples=args.max_examples, seed=args.seed)
    if args.features_out:
        t.write(args.features_out, overwrite=True)
    print(f"Z_FLAG plots saved to {args.output}")


if __name__ == "__main__":
    main()
