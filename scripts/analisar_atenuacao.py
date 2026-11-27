#!/usr/bin/env python3
"""
Attenuation curve  <substrate element>(alpha/beta)  x  top-layer thickness
(e.g. Pb(La/Lb) x Ni thickness;  Cu(Ka/Kb) x Ni thickness)
Method of Pessanha et al., Spectrochim. Acta B 156 (2019) 1-6, Eqs. (1)-(4).

The materials are read from the header of the simulated spectra
(bottom_material, top_material). The line series (K or L) of the substrate
element is chosen automatically (L for Pb, Au, Bi, W; K for the others) or
with --serie.

Steps
1. Read the simulated spectra (one per thickness) written by Geant4 in
     <dir>/*.txt  (energy deposited per event in Si, 10 eV bins, no
     broadening; the thickness comes from the file header).
2. Convolve with the XR-100SDD response:
       Gaussian broadening  FWHM(E) = sqrt(E0^2 + 2.35^2 F E w),  w = 3.7 eV  (Eq. 2)
       [optional] quantum efficiency (Be window + Si). OFF by default: the
       simulation already transports the photons through the 12.5 um Be
       window and the 500 um of Si, so applying it again would count twice.
3. Integrate the net areas of the alpha and beta lines of the substrate
     element (e.g. Pb La 10.55 keV and Pb Lb 12.61 keV) with a linear
     background from side windows.
4. Fit R(d) = A exp(-B d)  (Eq. 1) and compare B with the theoretical value
       B_theo = (mu1 - mu2) rho / cos(theta_out)
5. Invert the curve for a measured ratio:  d = ln(A / R_exp) / B,
     with a typed ratio (--razao-exp) or one computed from a .mca spectrum
     (--mca, with calibration --mca-cal gain offset in keV/channel).

Outputs (in the spectra directory)
  curva_atenuacao_artigo.png     <substrate>(alpha/beta) x top-layer thickness,
                                 linear axis, fit and table A, B, R^2 (Figs. 4a/5)
  curva_atenuacao.png            same curve (log scale) + convolved spectra
  curva_atenuacao_espectros.png  all convolved spectra
  curva_atenuacao.csv/.json      areas, ratios and fit parameters

Plot text is in Portuguese by default; use --lang en for English.

Examples
  python3 scripts/analisar_atenuacao.py output/Ni_sobre_Pb
  python3 scripts/analisar_atenuacao.py output/Ni_sobre_Pb --razao-exp 1.21 0.02
  python3 scripts/analisar_atenuacao.py output/Ni_sobre_Pb \\
          --mca folha_Ni.mca --mca-padrao padrao_Pb.mca --mca-cal 0.01361 0 --ajustar-fwhm
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np
from scipy.optimize import curve_fit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xrf_tabelas import mu_rho, DENSIDADES, TABELAS  # noqa: E402

# ------------------------------------------------------------------ X-ray lines
# Energies (keV) of the lines in each group; the ROI spans from the lowest to
# the highest energy +/- 1.2 FWHM.
LINES = {
    # L series (heavy elements)
    ("Pb", "L"): ([10.552, 10.450], [12.614, 12.623, 12.793, 12.306]),  # La1,La2 | Lb1,Lb2,Lb3,Lb4
    ("Au", "L"): ([9.713, 9.628], [11.442, 11.585, 11.610, 11.205]),
    ("Bi", "L"): ([10.839, 10.731], [13.024, 12.691, 12.980, 13.211]),
    ("W", "L"): ([8.398, 8.335], [9.672, 9.962, 9.819, 9.525]),

    # K series
    ("Ti", "K"): ([4.511, 4.505], [4.932]),
    ("Cr", "K"): ([5.415, 5.406], [5.947]),
    ("Fe", "K"): ([6.404, 6.391], [7.058]),
    ("Ni", "K"): ([7.478, 7.461], [8.265]),
    ("Cu", "K"): ([8.048, 8.028], [8.905]),
    ("Zn", "K"): ([8.639, 8.616], [9.572]),
    ("Mo", "K"): ([17.479, 17.374], [19.608]),
    ("Ag", "K"): ([22.163, 21.990], [24.942, 24.912]),
}
DEFAULT_SERIES = {"Pb": "L", "Au": "L", "Bi": "L", "W": "L"}
# Non-NIST materials defined in the simulation -> emitting element
MATERIAL_ELEMENT = {"LeadWhite": "Pb", "CuFe_99.48_0.52": "Cu", "Kovar": "Fe"}
LINE_NAME = {"L": ("La", "Lb"), "K": ("Ka", "Kb")}                       # console
LINE_TEX = {"L": (r"L\alpha", r"L\beta"), "K": (r"K\alpha", r"K\beta")}  # plots
AG_KA_TUBE = 22.163   # tube anode line, marked on the spectra

W_SI_EV = 3.7      # eV per electron-hole pair (value used in the paper)

# Isolated peaks used to fit the resolution on the experimental spectrum
FWHM_PEAKS = {"Ar Ka": 2.957, "Ni Ka": 7.478, "Ni Kb": 8.265, "Pb Lg1": 14.764}

# Plot text. Non-ASCII characters are written as \u escapes so that the
# source stays ASCII; Greek letters and units go through matplotlib mathtext.
TEXT = {
    "pt": dict(
        ratio="Raz\u00e3o",
        thickness="Espessura de {layer}",
        sim="Simula\u00e7\u00e3o (Geant4): {sample}",
        out_of_fit="Fora do ajuste",
        fit="Ajuste",
        theory="Teoria",
        theo_sub="teo",
        measured_mca="Medida (.mca)",
        measured_typed="Medida (informada)",
        model="Modelo",
        energy="Energia (keV)",
        counts="Contagens por $10^6$ f\u00f3tons prim\u00e1rios (bin de 10 eV)",
        on="sobre",
    ),
    "en": dict(
        ratio="Ratio",
        thickness="{layer} thickness",
        sim="Simulation (Geant4): {sample}",
        out_of_fit="Not fitted",
        fit="Fit",
        theory="Theory",
        theo_sub="theo",
        measured_mca="Measured (.mca)",
        measured_typed="Measured (typed)",
        model="Model",
        energy="Energy (keV)",
        counts=r"Counts per $10^6$ primary photons (10 eV bin)",
        on="on",
    ),
}

# Plot style (publication style, no title)
PLOT_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "mathtext.default": "regular",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.linewidth": 0.9,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 5,
    "ytick.major.size": 5,
    "xtick.minor.size": 2.8,
    "ytick.minor.size": 2.8,
    "xtick.major.width": 0.85,
    "ytick.major.width": 0.85,
    "xtick.minor.width": 0.65,
    "ytick.minor.width": 0.65,
    "legend.frameon": True,
    "legend.framealpha": 0.92,
    "legend.edgecolor": "#D5D8DC",
    "legend.fontsize": 8.5,
}
UM = r"$\mu\mathrm{m}$"


def element_of(material):
    """Material name (G4_Ni, LeadWhite, ...) -> emitting element (Ni, Pb, ...)."""
    if not material or material in ("none", "?"):
        return None
    if material in MATERIAL_ELEMENT:
        return MATERIAL_ELEMENT[material]
    return material[3:] if material.startswith("G4_") else material


def material_label(material):
    """Readable material name: G4_Ni -> Ni, LeadWhite -> LeadWhite."""
    if not material or material in ("none", "?"):
        return None
    return material[3:] if material.startswith("G4_") else material


# ------------------------------------------------------------------ input
def read_simulated_spectrum(path):
    """Return (thickness_um, E_keV, bin_width, counts, header dict)."""
    meta = {}
    with open(path) as f:
        for ln in f:
            if not ln.startswith("#"):
                break
            m = re.match(r"#\s*(\w+)\s*=\s*(.+)", ln)
            if m:
                meta[m.group(1)] = m.group(2).strip()
    d = np.loadtxt(path, comments="#")
    lo, hi, c = d[:, 0], d[:, 1], d[:, 2]
    if "top_thickness_um" in meta:
        thick = float(meta["top_thickness_um"])
    else:
        m = re.search(r"d(\d+)nm", os.path.basename(path))
        if not m:
            raise ValueError(f"unknown thickness for {path}")
        thick = int(m.group(1)) / 1000.0
    return thick, 0.5 * (lo + hi), hi - lo, c, meta


def read_mca(path, cal=None):
    """Read an Amptek .mca spectrum (<<DATA>>) or a text file with 1 or 2 columns.
    Calibration: --mca-cal (gain, offset in keV) or the <<CALIBRATION>> section."""
    with open(path, errors="ignore") as f:
        txt = f.read()
    pairs = []
    if "<<DATA>>" in txt:
        data = txt.split("<<DATA>>")[1].split("<<END>>")[0]
        counts = np.array([float(x) for x in data.split()])
        if "<<CALIBRATION>>" in txt:
            sec = txt.split("<<CALIBRATION>>")[1].split("<<")[0]
            for ln in sec.splitlines():
                p = ln.split()
                if len(p) == 2:
                    try:
                        pairs.append((float(p[0]), float(p[1])))
                    except ValueError:
                        pass
    else:
        arr = np.loadtxt(path, comments="#", ndmin=2)
        if arr.shape[1] >= 2 and cal is None:
            return arr[:, 0], arr[:, 1]            # already in keV
        counts = arr[:, -1]
    ch = np.arange(len(counts), dtype=float)
    if cal is not None:
        gain, off = cal
    elif len(pairs) >= 2:
        p = np.polyfit([a for a, _ in pairs], [b for _, b in pairs], 1)
        gain, off = p[0], p[1]
    else:
        raise SystemExit(f"{path}: no calibration. Use --mca-cal <keV/channel> <offset_keV> "
                         "(e.g. --mca-cal 0.01361 0)")
    return off + gain * ch, counts


# ------------------------------------------------------------------ detector response
def fwhm_keV(E_keV, noise_eV, fano):
    return np.sqrt(noise_eV ** 2 + 2.35 ** 2 * fano * (E_keV * 1e3) * W_SI_EV) * 1e-3


def efficiency(E_keV, t_be_um=12.5, t_si_um=500.0):
    t = np.exp(-mu_rho("Be", E_keV) * DENSIDADES["Be"] * t_be_um * 1e-4)
    a = -np.expm1(-mu_rho("Si", E_keV) * DENSIDADES["Si"] * t_si_um * 1e-4)
    return t * a


def convolve(E, c, noise_eV, fano, use_efficiency=False):
    """Energy-dependent Gaussian broadening (Eq. 2); preserves the counts."""
    if use_efficiency:
        c = c * efficiency(np.clip(E, 1.0, None))
    out = np.zeros_like(c, dtype=float)
    de = E[1] - E[0]
    nz = np.nonzero(c > 0)[0]
    for i in nz:
        s = fwhm_keV(max(E[i], 0.05), noise_eV, fano) / 2.3548
        k = int(np.ceil(5 * s / de))
        j0, j1 = max(i - k, 0), min(i + k + 1, len(E))
        g = np.exp(-0.5 * ((E[j0:j1] - E[i]) / s) ** 2)
        out[j0:j1] += c[i] * g / g.sum()
    return out


# ------------------------------------------------------------------ areas
def net_area(E, c, energies, fwhm, k_roi=1.2, bkg_width=0.30, gap=0.05):
    """Net area in the ROI [min(energies)-k*FWHM, max(energies)+k*FWHM] with a
    linear background interpolated between the means of two side windows."""
    lo, hi = min(energies) - k_roi * fwhm, max(energies) + k_roi * fwhm
    roi = (E >= lo) & (E < hi)
    left = (E >= lo - gap - bkg_width) & (E < lo - gap)
    right = (E >= hi + gap) & (E < hi + gap + bkg_width)
    G = c[roi].sum()
    nL, nR, nRoi = left.sum(), right.sum(), roi.sum()
    mL, mR = c[left].mean(), c[right].mean()
    xL, xR = E[left].mean(), E[right].mean()
    bkg_bins = mL + (mR - mL) * (E[roi] - xL) / (xR - xL)
    Bk = max(bkg_bins.sum(), 0.0)
    # variance: Poisson in the ROI + propagated uncertainty of the window means
    var_mL, var_mR = c[left].sum() / nL ** 2, c[right].sum() / nR ** 2
    wR = ((E[roi] - xL) / (xR - xL)).sum()
    var = G + (nRoi - wR) ** 2 * var_mL + wR ** 2 * var_mR
    return G - Bk, np.sqrt(max(var, 0.0)), (lo, hi)


def alpha_beta_ratio(E, c, noise_eV, fano, groups=None):
    """alpha/beta ratio of the substrate element; groups = (alpha energies,
    beta energies). Default: Pb L."""
    ga, gb = groups if groups else LINES[("Pb", "L")]
    fa = fwhm_keV(np.mean(ga), noise_eV, fano)
    fb = fwhm_keV(np.mean(gb), noise_eV, fano)
    A, sA, _ = net_area(E, c, ga, fa)
    Bv, sB, _ = net_area(E, c, gb, fb)
    if A <= 0 or Bv <= 0:
        return A, sA, Bv, sB, np.nan, np.nan
    R = A / Bv
    sR = R * np.sqrt((sA / A) ** 2 + (sB / Bv) ** 2)
    return A, sA, Bv, sB, R, sR


# ------------------------------------------------------------------ experimental FWHM
def fit_fwhm(E, c):
    """Fit Gaussians on isolated peaks, then Eq. 2 -> (E0 in eV, F)."""
    def g(x, a, mu, s, b0, b1):
        return a * np.exp(-0.5 * ((x - mu) / s) ** 2) + b0 + b1 * (x - mu)
    Es, Fs, names = [], [], []
    for name, e0 in FWHM_PEAKS.items():
        m = (E > e0 - 0.45) & (E < e0 + 0.45)
        if m.sum() < 15 or c[m].max() < 50:
            continue
        x, y = E[m], c[m]
        try:
            p, _ = curve_fit(g, x, y, p0=[y.max() - y.min(), e0, 0.06, y.min(), 0.0],
                             sigma=np.sqrt(np.maximum(y, 1)), maxfev=20000)
        except RuntimeError:
            continue
        fw = abs(p[2]) * 2.3548
        if 0.05 < fw < 0.6 and abs(p[1] - e0) < 0.15:
            Es.append(p[1])
            Fs.append(fw)
            names.append(name)
    if len(Es) < 2:
        print("  [warning] not enough peaks to fit the FWHM; keeping the given parameters")
        return None
    Es, Fs = np.array(Es), np.array(Fs)

    def eq2(E_keV, e0, F):
        return np.sqrt(e0 ** 2 + 2.35 ** 2 * F * E_keV * 1e3 * W_SI_EV) * 1e-3
    p, _ = curve_fit(eq2, Es, Fs, p0=[60.0, 0.115], bounds=([0, 0.01], [400, 1.0]))
    for n, e, f in zip(names, Es, Fs):
        print(f"    {n:7s} {e:7.3f} keV  FWHM = {1e3*f:5.0f} eV  (Eq. 2: {1e3*eq2(e, *p):5.0f} eV)")
    print(f"  Fitted Eq. 2: E0 = {p[0]:.1f} eV, F = {p[1]:.3f}  -> FWHM(5.9 keV) = {1e3*eq2(5.9, *p):.0f} eV")
    return p


# ------------------------------------------------------------------ plots
def _tex(el, line):
    return rf"$\mathrm{{{el}\,{line}}}$"


def _reference_lines(lab):
    """Lines marked on the spectra: substrate alpha/beta, top-layer lines and
    the tube Ag Ka."""
    ta, tb = LINE_TEX[lab["series"]]
    marks = [(lab["groups"][0][0], _tex(lab["base"], ta)),
             (lab["groups"][1][0], _tex(lab["base"], tb))]
    if lab["base"] == "Pb" and lab["series"] == "L":
        marks.append((14.764, _tex("Pb", r"L\gamma")))
    for (el, se), (la, lb) in LINES.items():
        if el == lab["layer_el"]:
            sa, sb = LINE_TEX[se]
            marks += [(la[0], _tex(el, sa)), (lb[0], _tex(el, sb))]
    marks.append((AG_KA_TUBE, _tex("Ag", r"K\alpha")))
    return sorted(set(m for m in marks if 2 < m[0] < 26))


def _draw_reference_lines(ax, lab):
    for k, (e_, n_) in enumerate(_reference_lines(lab)):
        ax.axvline(e_, color="#ABB2B9", lw=0.75, ls="--", zorder=1)
        y_pos = 0.965 - 0.065 * (k % 2)
        ax.text(
            e_, y_pos, n_, transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=7.8, color="#424949",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85),
        )


def _fit_band(x, R0, B, cov):
    """1 sigma band of A exp(-B x) from the fit covariance."""
    J0 = np.exp(-B * x)
    J1 = -R0 * x * np.exp(-B * x)
    var = J0 ** 2 * cov[0, 0] + 2.0 * J0 * J1 * cov[0, 1] + J1 ** 2 * cov[1, 1]
    return np.sqrt(np.maximum(var, 0.0))


def _thickness_label(d, err):
    return rf"$d = {d:.2f} \pm {err:.2f}$ " + UM


def plot_spectra_panel(ax, rows, spectra, lab, selection=None):
    """Convolved spectra normalised to 10^6 primary photons."""
    import matplotlib.pyplot as plt
    T = lab["text"]
    ds = sorted(spectra)
    chosen = selection(ds) if selection else ds
    colours = plt.get_cmap("viridis")(np.linspace(0.05, 0.86, len(chosen)))
    lw = 1.15 if len(chosen) <= 8 else 0.95
    for col, dd in zip(colours, chosen):
        E, c = spectra[dd]
        n = next((r for r in rows if r["d_um"] == dd), {}).get("n_primaries", "")
        norm = float(n) if n not in ("", None) else 1.0
        ax.plot(E, c / norm * 1e6, lw=lw, alpha=0.92, color=col,
                label=rf"$d = {dd:g}$ " + UM)
    ax.set_xlim(2, 26)
    ax.set_yscale("log")
    ax.set_ylim(bottom=1e-1)
    ymin, ymax = ax.get_ylim()
    ax.set_ylim(ymin, ymax * 4.0)
    _draw_reference_lines(ax, lab)
    ax.set_xlabel(T["energy"])
    ax.set_ylabel(T["counts"])
    ax.minorticks_on()
    ax.grid(True, which="major", linestyle="-", linewidth=0.5, color="#E5E8E8", alpha=0.8)
    ax.grid(True, which="minor", linestyle=":", linewidth=0.4, color="#E5E8E8", alpha=0.5)
    n = len(chosen)
    ax.legend(loc="lower left", ncol=1 if n <= 5 else (2 if n <= 12 else 3),
              fontsize=8.0 if n > 10 else 8.5)


def plot_curve_and_spectra(rows, spectra, model, p, cov, B_theo, res, path, lab):
    """(a) attenuation curve in log scale, (b) selected convolved spectra."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    T = lab["text"]
    R0, B = p

    with plt.rc_context(PLOT_STYLE):
        fig, (a0, a1) = plt.subplots(1, 2, figsize=(12.6, 4.8), constrained_layout=True)

        # (a) attenuation curve
        used = [r for r in rows if r["used"]]
        unused = [r for r in rows if not r["used"] and np.isfinite(r["ratio"])]
        dmax = max(r["d_um"] for r in used)
        x = np.linspace(0, dmax * 1.06, 300)
        y = model(x, *p)
        dy = _fit_band(x, R0, B, cov)
        a0.fill_between(x, y - dy, y + dy, color="#C0392B", alpha=0.15, lw=0, zorder=1)
        a0.plot(x, y, "-", color="#C0392B", lw=1.7, zorder=3,
                label=rf"{T['fit']} ($\pm 1\sigma$): ${R0:.3f}\,e^{{-{B:.4f}\,d}}$")
        if np.isfinite(B_theo):
            a0.plot(x, R0 * np.exp(-B_theo * x), "--", color="#566573", lw=1.2, zorder=2,
                    label=rf"{T['theory']}: $B_{{\mathrm{{{T['theo_sub']}}}}} = {B_theo:.4f}\ \mu\mathrm{{m}}^{{-1}}$")
        a0.errorbar([r["d_um"] for r in used], [r["ratio"] for r in used],
                    yerr=[r["err_ratio"] for r in used],
                    fmt="o", ms=5.2, color="#1B4F72", markeredgecolor="white", markeredgewidth=0.6,
                    elinewidth=1.0, capsize=2.5, capthick=0.9, zorder=4,
                    label=T["sim"].format(sample=lab["sample"]))
        if unused:
            a0.errorbar([r["d_um"] for r in unused], [r["ratio"] for r in unused],
                        yerr=[r["err_ratio"] for r in unused],
                        fmt="o", ms=5.0, mfc="white", mec="#808B96", ecolor="#808B96",
                        elinewidth=0.9, capsize=2.2, zorder=3, label=T["out_of_fit"])

        a0.set_yscale("log")
        a0.set_xlim(left=-0.02 * dmax, right=dmax * 1.06)
        y_min, y_max = a0.get_ylim()
        for key, col, marker, txt in (("experimental_mca", "#D35400", "D", T["measured_mca"]),
                                      ("experimental_typed", "#1E8449", "s", T["measured_typed"])):
            e = res.get(key)
            if e:
                dx_val, rx_val = e["d_um"], e["ratio"]
                a0.plot([a0.get_xlim()[0], dx_val], [rx_val, rx_val], color=col, lw=0.95, ls=":", zorder=2)
                a0.plot([dx_val, dx_val], [y_min, rx_val], color=col, lw=0.95, ls=":", zorder=2)
                a0.errorbar([dx_val], [rx_val], xerr=[e["err_d_um"]], yerr=[e["err_ratio"]],
                            fmt=marker, ms=6.5, color=col, markeredgecolor="white", markeredgewidth=0.7,
                            elinewidth=1.1, capsize=2.8, zorder=5,
                            label=f"{txt}: " + _thickness_label(dx_val, e["err_d_um"]))
        a0.set_ylim(bottom=y_min, top=y_max)
        a0.set_xlabel(lab["xlabel"])
        a0.set_ylabel(lab["ylabel"])
        a0.minorticks_on()
        a0.grid(True, which="major", linestyle="-", linewidth=0.5, color="#E5E8E8", alpha=0.8)
        a0.grid(True, which="minor", linestyle=":", linewidth=0.4, color="#E5E8E8", alpha=0.5)
        a0.legend(loc="upper right" if B > 0 else "lower right")
        a0.text(0.035, 0.05 if B > 0 else 0.92, "(a)", transform=a0.transAxes,
                fontweight="bold", fontsize=11)

        # (b) a selection of convolved spectra
        def pick(ds):
            return list(dict.fromkeys([ds[0]] + [x for x in ds if x in (1.0, 2.5, 5.0, 10.0, 20.0)]))
        plot_spectra_panel(a1, rows, spectra, lab, pick)
        a1.text(0.965, 0.94, "(b)", transform=a1.transAxes, ha="right", fontweight="bold", fontsize=11)

        fig.savefig(path, dpi=300, bbox_inches="tight")
        plt.close(fig)


def plot_all_spectra(rows, spectra, path, lab):
    """Single plot with every convolved spectrum."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    with plt.rc_context(PLOT_STYLE):
        fig, ax = plt.subplots(figsize=(8.6, 5.0), constrained_layout=True)
        plot_spectra_panel(ax, rows, spectra, lab)
        fig.savefig(path, dpi=300, bbox_inches="tight")
        plt.close(fig)


def plot_paper_style(rows, model, p, cov, r2, B_theo, res, path, lab, xmax=None):
    """<substrate>(alpha/beta) x top-layer thickness, in the style of Figs. 4a/5
    of Pessanha et al. (2019): linear axis, points with error bars, exponential
    fit with a 1 sigma band and a table with A, B and R^2."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    T = lab["text"]
    R0, B = p
    sR0, sB = np.sqrt(np.diag(cov))
    used = [r for r in rows if r["used"]]
    if xmax is None:
        xmax = max(r["d_um"] for r in used)
    pts = [r for r in used if r["d_um"] <= xmax + 1e-9]

    with plt.rc_context(PLOT_STYLE):
        fig, ax = plt.subplots(figsize=(7.2, 5.4), constrained_layout=True)
        x = np.linspace(0, xmax * 1.03, 300)
        y = model(x, *p)
        dy = _fit_band(x, R0, B, cov)
        ax.fill_between(x, y - dy, y + dy, color="#C0392B", alpha=0.15, lw=0, zorder=1)
        ax.plot(x, y, "-", color="#C0392B", lw=1.7, zorder=3,
                label=rf"{T['fit']}: $A\,e^{{-B\,d}}$")
        if np.isfinite(B_theo):
            ax.plot(x, R0 * np.exp(-B_theo * x), "--", color="#566573", lw=1.2, zorder=2,
                    label=rf"{T['theory']}: $B_{{\mathrm{{{T['theo_sub']}}}}} = {B_theo:.4f}\ \mu\mathrm{{m}}^{{-1}}$")
        ax.errorbar([r["d_um"] for r in pts], [r["ratio"] for r in pts],
                    yerr=[r["err_ratio"] for r in pts],
                    fmt="s", ms=5.5, color="#1B4F72", markeredgecolor="white", markeredgewidth=0.6,
                    elinewidth=1.0, capsize=3, capthick=0.9, zorder=4,
                    label=T["sim"].format(sample=lab["sample"]))
        for key, col, marker, txt in (("experimental_mca", "#D35400", "D", T["measured_mca"]),
                                      ("experimental_typed", "#1E8449", "o", T["measured_typed"])):
            e = res.get(key)
            if e and -0.1 * xmax <= e["d_um"] <= xmax * 1.1:
                ax.errorbar([e["d_um"]], [e["ratio"]], xerr=[e["err_d_um"]], yerr=[e["err_ratio"]],
                            fmt=marker, ms=6.5, color=col, markeredgecolor="white", markeredgewidth=0.7,
                            elinewidth=1.1, capsize=3, zorder=5,
                            label=f"{txt}: " + _thickness_label(e["d_um"], e["err_d_um"]))

        # Fit results table (like the Origin table in the paper)
        table = [[T["model"], r"$A\,e^{-B\,d}$"],
                 ["A", rf"${R0:.4f} \pm {sR0:.4f}$"],
                 [r"B ($\mu\mathrm{m}^{-1}$)", rf"${B:.5f} \pm {sB:.5f}$"],
                 [r"$R^2$", f"{r2:.5f}"]]
        t = ax.table(cellText=table, colWidths=[0.17, 0.30], cellLoc="center",
                     loc="upper right" if B > 0 else "upper left", zorder=6)
        t.auto_set_font_size(False)
        t.set_fontsize(8.5)
        t.scale(1, 1.25)
        for cell in t.get_celld().values():
            cell.set_linewidth(0.6)
            cell.set_edgecolor("#ABB2B9")

        ax.set_xlabel(lab["xlabel"])
        ax.set_ylabel(lab["ylabel"])
        ax.set_xlim(-0.03 * xmax, xmax * 1.05)
        ax.minorticks_on()
        ax.grid(True, which="major", linestyle="-", linewidth=0.5, color="#E5E8E8", alpha=0.8)
        ax.legend(loc="lower left" if B > 0 else "lower right")
        fig.savefig(path, dpi=300, bbox_inches="tight")
        plt.close(fig)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("diretorio", help="directory with the simulated spectra (*.txt)")
    ap.add_argument("--padrao", default="*.txt", help="file glob (default *.txt)")
    ap.add_argument("--ruido", type=float, default=60.0, help="E0, electronic noise of Eq. 2 (eV). Default 60")
    ap.add_argument("--fano", type=float, default=0.115, help="Fano factor of Eq. 2. Default 0.115")
    ap.add_argument("--eficiencia", action="store_true",
                    help="also apply the Be+Si efficiency (normally NOT: it is in the simulation)")
    ap.add_argument("--elemento-base", help="substrate element that emits the lines (default: from the header, e.g. Pb)")
    ap.add_argument("--serie", choices=["K", "L"],
                    help="line series of the substrate (default: L for Pb/Au/Bi/W, K for the others)")
    ap.add_argument("--elemento-camada", "--camada", dest="elemento_camada",
                    help="top-layer element (default: from the header, e.g. Ni)")
    ap.add_argument("--xmax-artigo", type=float,
                    help="x-axis limit of the paper-style plot (default: last fitted point)")
    ap.add_argument("--angulo-saida", type=float, default=22.5,
                    help="angle (deg) between the take-off direction to the SDD and the normal. Default 22.5")
    ap.add_argument("--min-contagens", type=float, default=200,
                    help="minimum net area of each line to enter the fit")
    ap.add_argument("--max-erro-rel", type=float, default=0.10,
                    help="maximum relative error of the ratio to enter the fit")
    ap.add_argument("--razao-exp", type=float, nargs="+", metavar=("R", "ERR"),
                    help="measured substrate alpha/beta ratio (and optional uncertainty)")
    ap.add_argument("--mca", help="experimental spectrum of the sample (Amptek .mca or text)")
    ap.add_argument("--mca-padrao", help="experimental spectrum of the bare standard (R0 check)")
    ap.add_argument("--mca-cal", type=float, nargs=2, metavar=("GAIN", "OFFSET"),
                    help="linear calibration in keV: E = OFFSET + GAIN*channel")
    ap.add_argument("--ajustar-fwhm", action="store_true",
                    help="fit E0 and F (Eq. 2) on the peaks of the experimental spectrum (--mca)")
    ap.add_argument("--saida", help="output file prefix (default: <diretorio>/curva_atenuacao)")
    ap.add_argument("--lang", choices=sorted(TEXT), default="pt", help="language of the plot text (default pt)")
    a = ap.parse_args()

    out_prefix = a.saida or os.path.join(a.diretorio, "curva_atenuacao")
    files = sorted(glob.glob(os.path.join(a.diretorio, a.padrao)))
    if not files:
        raise SystemExit(f"no spectra in {a.diretorio}/{a.padrao}")

    # ---- materials (from the spectra headers) and lines used
    metas = []
    for path in files:
        try:
            metas.append(read_simulated_spectrum(path)[4])
        except Exception:  # noqa: BLE001
            pass

    def first(key):
        for m in metas:
            v = m.get(key)
            if v and v not in ("none", "?"):
                return v
        return None
    mat_base, mat_layer = first("bottom_material"), first("top_material")
    base = a.elemento_base or element_of(mat_base) or "Pb"
    layer_el = a.elemento_camada or element_of(mat_layer) or "Ni"
    series = a.serie or DEFAULT_SERIES.get(base, "K")
    if (base, series) not in LINES:
        raise SystemExit(f"no {series} lines tabulated for {base}; available: "
                         + ", ".join(f"{b} {s_}" for b, s_ in LINES)
                         + ". Use --elemento-base/--serie or add the element to LINES.")
    groups = LINES[(base, series)]
    nA, nB = LINE_NAME[series]
    ta, tb = LINE_TEX[series]
    ratio_name = f"{base} ({nA}/{nB})"
    layer_name = (material_label(mat_layer) if not a.elemento_camada else None) or layer_el
    base_name = material_label(mat_base) or base
    T = TEXT[a.lang]
    lab = dict(
        text=T, base=base, series=series, layer_el=layer_el, groups=groups,
        sample=f"{layer_name} {T['on']} {base_name}",
        ylabel=rf"{T['ratio']} $\mathrm{{{base}\,({ta}/{tb})}}$",
        xlabel=T["thickness"].format(layer=layer_name) + r", $d$ (" + UM + ")",
    )
    print(f"Substrate: {base_name} -> {base} lines: {nA} ({', '.join(f'{e:g}' for e in groups[0])} keV) and "
          f"{nB} ({', '.join(f'{e:g}' for e in groups[1])} keV); top layer: {layer_name}")
    # top-layer lines that fall inside the ROIs (interference)
    for (el, se), (la, lb) in LINES.items():
        if el != layer_el:
            continue
        for e in la + lb:
            for g, n in ((groups[0], nA), (groups[1], nB)):
                if min(g) - 0.3 <= e <= max(g) + 0.3:
                    print(f"  [warning] {el} {se} line at {e:g} keV falls in the {base} {n} region: "
                          "the areas are contaminated")

    # ---- experimental spectra and resolution
    noise, fano = a.ruido, a.fano
    exp = None
    if a.mca:
        Ee, ce = read_mca(a.mca, a.mca_cal)
        if a.ajustar_fwhm:
            print("Resolution fit on the experimental spectrum:")
            p = fit_fwhm(Ee, ce)
            if p is not None:
                noise, fano = float(p[0]), float(p[1])
        exp = alpha_beta_ratio(Ee, ce, noise, fano, groups)
    print(f"Detector response (Eq. 2): E0 = {noise:.1f} eV, F = {fano:.3f}, w = {W_SI_EV} eV"
          f"  -> FWHM({base} {nA}) = {1e3*fwhm_keV(np.mean(groups[0]), noise, fano):.0f} eV"
          + ("   + Be/Si efficiency" if a.eficiencia else ""))

    # ---- simulations
    rows = []
    spectra = {}
    for path in files:
        try:
            d, E, de, c, meta = read_simulated_spectrum(path)
        except Exception as ex:  # noqa: BLE001
            print(f"  [skipped] {path}: {ex}")
            continue
        cc = convolve(E, c, noise, fano, a.eficiencia)
        A, sA, Bv, sB, R, sR = alpha_beta_ratio(E, cc, noise, fano, groups)
        spectra[d] = (E, cc)
        rows.append(dict(d_um=d, file=os.path.basename(path), n_primaries=meta.get("n_primarios", ""),
                         area_a=A, err_a=sA, area_b=Bv, err_b=sB, ratio=R, err_ratio=sR))
    rows.sort(key=lambda r: r["d_um"])
    if not rows:
        raise SystemExit("no valid spectrum")

    for r in rows:
        r["used"] = bool(np.isfinite(r["ratio"]) and r["area_a"] >= a.min_contagens
                         and r["area_b"] >= a.min_contagens
                         and r["err_ratio"] / r["ratio"] <= a.max_erro_rel)

    print(f"\n   d (um)    area {nA}          area {nB}         {nA}/{nB}            used")
    for r in rows:
        rs = f"{r['ratio']:.4f} +/- {r['err_ratio']:.4f}" if np.isfinite(r["ratio"]) else "   -"
        print(f"  {r['d_um']:7.2f}  {r['area_a']:10.0f} +/- {r['err_a']:<6.0f} {r['area_b']:10.0f} +/- {r['err_b']:<6.0f}"
              f"  {rs:20s} {'yes' if r['used'] else 'NO'}")

    # ---- fit R = A exp(-B d)
    u = [r for r in rows if r["used"]]
    if len(u) < 3:
        raise SystemExit("fewer than 3 usable points: increase the number of events")
    d = np.array([r["d_um"] for r in u])
    R = np.array([r["ratio"] for r in u])
    sR = np.array([r["err_ratio"] for r in u])

    def model(x, R0, B):
        return R0 * np.exp(-B * x)
    b0 = -np.polyfit(d, np.log(R), 1)[0]   # initial guess (may be negative)
    p, cov = curve_fit(model, d, R, p0=[R[0], b0], sigma=sR, absolute_sigma=True)
    (R0, B), (sR0, sB) = p, np.sqrt(np.diag(cov))
    chi2 = np.sum(((R - model(d, *p)) / sR) ** 2) / max(len(d) - 2, 1)
    r2 = 1 - np.sum((R - model(d, *p)) ** 2) / np.sum((R - R.mean()) ** 2)
    d_lim = max(d)

    cos_out = np.cos(np.radians(a.angulo_saida))
    B_theo = np.nan
    if layer_el in TABELAS and layer_el in DENSIDADES:
        m1, m2 = mu_rho(layer_el, groups[0][0]), mu_rho(layer_el, groups[1][0])
        B_theo = (m1 - m2) * DENSIDADES[layer_el] / cos_out * 1e-4   # 1/um
    print(f"\nFit (Eq. 1): {ratio_name} = ({R0:.4f} +/- {sR0:.4f}) * exp(-({B:.5f} +/- {sB:.5f}) * d[um])"
          f"   chi2/ndf = {chi2:.2f}   R^2 = {r2:.4f}   ({len(d)} points, d <= {d_lim:g} um)")
    print("  B > 0: the ratio decreases with thickness;  B < 0: it increases "
          "(beta line more absorbed, e.g. Au on Pb)")
    if np.isfinite(B_theo):
        print(f"Theoretical B (mu1-mu2)rho/cos({a.angulo_saida:g} deg) for {layer_el}: {B_theo:.5f} /um "
              f"(fit/theory = {B/B_theo:.3f})")
    else:
        print(f"(no attenuation table for {layer_el} in xrf_tabelas.py: theory curve not drawn)")
    no_signal = [r["d_um"] for r in rows if not r["used"]]
    if no_signal:
        print(f"Not fitted (low statistics / no {base} signal): "
              f"d = {', '.join(f'{x:g}' for x in no_signal)} um")

    # ---- inversion for the measured ratio
    result = dict(ratio=ratio_name, base_element=base, series=series, substrate=base_name,
                  top_layer=layer_name, A=R0, err_A=sR0, B_per_um=B, err_B=sB, chi2_ndf=chi2, R2=r2,
                  B_theory=B_theo, noise_eV=noise, fano=fano, fitted_range_um=[float(min(d)), float(d_lim)])

    def invert(Rx, sRx, label):
        if not (np.isfinite(Rx) and Rx > 0):
            print(f"{label}: invalid ratio")
            return None
        dx = np.log(R0 / Rx) / B
        # propagation: d = (ln A - ln Rx)/B
        J = np.array([1 / (R0 * B), -np.log(R0 / Rx) / B ** 2])
        var = J @ cov @ J + (sRx / (Rx * B)) ** 2
        sdx = np.sqrt(var)
        note = "" if min(d) - 0.5 <= dx <= d_lim else "  [outside the fitted range: extrapolation]"
        print(f"{label}: {ratio_name} = {Rx:.4f} +/- {sRx:.4f}  ->  d = {dx:.3f} +/- {sdx:.3f} um{note}")
        return dict(ratio=Rx, err_ratio=sRx, d_um=dx, err_d_um=sdx)

    print()
    if exp is not None:
        Ae, sAe, Be_, sBe, Re, sRe = exp
        print(f"Experimental spectrum {os.path.basename(a.mca)}: {nA} = {Ae:.0f} +/- {sAe:.0f}, "
              f"{nB} = {Be_:.0f} +/- {sBe:.0f}")
        result["experimental_mca"] = invert(Re, sRe, "Sample (.mca)")
    if a.mca_padrao:
        Ep, cp = read_mca(a.mca_padrao, a.mca_cal)
        _, _, _, _, Rp, sRp = alpha_beta_ratio(Ep, cp, noise, fano, groups)
        print(f"Bare standard ({os.path.basename(a.mca_padrao)}): {ratio_name} = {Rp:.4f} +/- {sRp:.4f}"
              f"   (simulation A = {R0:.4f} +/- {sR0:.4f})")
        result["standard_mca"] = dict(ratio=Rp, err_ratio=sRp)
    if a.razao_exp:
        Rx = a.razao_exp[0]
        sRx = a.razao_exp[1] if len(a.razao_exp) > 1 else 0.0
        result["experimental_typed"] = invert(Rx, sRx, "Typed ratio")

    # ---- outputs
    with open(out_prefix + ".csv", "w") as f:
        f.write("d_um,area_alpha,err_alpha,area_beta,err_beta,ratio,err_ratio,used_in_fit,file,n_primaries\n")
        for r in rows:
            f.write(f"{r['d_um']:.4f},{r['area_a']:.2f},{r['err_a']:.2f},{r['area_b']:.2f},{r['err_b']:.2f},"
                    f"{r['ratio']:.6f},{r['err_ratio']:.6f},{int(r['used'])},{r['file']},{r['n_primaries']}\n")
    with open(out_prefix + ".json", "w") as f:
        json.dump(result, f, indent=2, default=float)

    plot_paper_style(rows, model, p, cov, r2, B_theo, result, out_prefix + "_artigo.png", lab, a.xmax_artigo)
    plot_curve_and_spectra(rows, spectra, model, p, cov, B_theo, result, out_prefix + ".png", lab)
    plot_all_spectra(rows, spectra, out_prefix + "_espectros.png", lab)
    print(f"\nFiles: {out_prefix}_artigo.png  {out_prefix}.png  {out_prefix}_espectros.png  "
          f"{out_prefix}.csv  {out_prefix}.json")


if __name__ == "__main__":
    main()
