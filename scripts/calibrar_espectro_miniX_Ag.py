#!/usr/bin/env python3
"""
Calibrates the parametric model of the Amptek Mini-X tube spectrum (Ag anode)
against the curve published by Amptek ("Mini-X Silver (Ag) X-Ray Tube Output
Spectrum", 50 kV), digitised in data/amptek_miniX_Ag_50kV_digitalizado.csv.

Model
  continuum  dN/dE(E; E0) = A (E0/E - 1)^x exp(-mu_Ag s) T_Be(127 um) exp(-mu_air m_air)
                            x c(E)
             - physical part: Kramers + self-absorption in the Ag anode (gives
               the step at the Ag K edge, 25.5 keV) + Be window + an extra
               effective attenuation
             - c(E): empirical correction = Amptek curve / physical model,
               smoothed over ~1 keV. With it the 50 kV continuum reproduces the
               Amptek curve; the bare physical model is off by ~10 % in shape.
  lines      Ag Ka1/Ka2 and Kb1/Kb3/Kb2 as discrete lines, with areas measured
             on the Amptek curve; for another kVp they scale as (U-1)^1.67,
             U = E0/25.514.

  At 50 kV the result is the Amptek curve itself (calibration). Any other kVp
  is an extrapolation with the physical model (same c(E)).

Output: data/miniX_Ag_<kVp>kV.dat (read by /xrf/source/spectrumFile) and a
comparison plot data/calibracao_miniX_Ag.png.

Usage:  python3 scripts/calibrar_espectro_miniX_Ag.py [--kvp 50 40] [--imagem amptek.jpeg]
        (--imagem re-digitises the figure; without it the existing CSV is used)
"""
import argparse
import os
import sys

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xrf_tabelas import mu_rho, DENSIDADES  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DIGITISED_CSV = os.path.join(ROOT, "data", "amptek_miniX_Ag_50kV_digitalizado.csv")

E_KEDGE_AG = 25.514
T_BE_UM = 127.0          # Mini-X Be window
KVP_CURVE = 50.0         # voltage of the Amptek curve

# Ag lines (keV, fraction within the group)
LINES_KA = [(22.163, 1.00), (21.990, 0.53)]
LINES_KB = [(24.942, 0.165), (24.912, 0.085), (25.457, 0.043)]


def normalise(lines):
    s = sum(w for _, w in lines)
    return [(e, w / s) for e, w in lines]


LINES_KA, LINES_KB = normalise(LINES_KA), normalise(LINES_KB)


# --------------------------------------------------------------------------
# digitisation of the Amptek figure
# --------------------------------------------------------------------------
def digitise(image_path):
    from PIL import Image
    im = np.array(Image.open(image_path).convert("RGB")).astype(int)
    R, G, B = im[..., 0], im[..., 1], im[..., 2]
    # axes found on the figure: E = 0 keV at x = 42 px, E = 50 keV at
    # x = 828.5 px, baseline (zero counts) at y = 585.5 px
    x0, pxk, ybase = 42.0, (828.5 - 42.0) / 50.0, 585.5
    blue = (B - R > 50) & (B > 120)
    black = (R < 130) & (G < 130) & (B < 130) & (np.abs(B - R) < 40)

    lin = {}
    for x in range(43, 840):
        col = blue[60:586, x]
        if col[-3:].any():
            y = len(col) - 1
            while y >= 0 and not col[y]:
                y -= 1
            while y >= 0 and col[y]:
                y -= 1
            lin[x] = ybase - (y + 1 + 60)

    def groups(x):
        ys = np.where(black[100:580, x])[0] + 100
        if len(ys) == 0:
            return []
        out, start, prev = [], ys[0], ys[0]
        for y in ys[1:]:
            if y > prev + 1:
                out.append((start, prev))
                start = y
            prev = y
        out.append((start, prev))
        return out

    logy = {}

    def follow(xs, y):
        for x in xs:
            gs = groups(x)
            if not gs:
                continue

            def dist(c):
                return 0 if c[0] <= y <= c[1] else min(abs(c[0] - y), abs(c[1] - y))
            g = min(gs, key=dist)
            if dist(g) > 25:
                continue
            yc = 0.5 * (g[0] + g[1]) if g[1] - g[0] < 6 else float(np.clip(y, g[0], g[1]))
            logy[x] = yc
            y = yc

    follow(range(190, 830), 201)
    follow(range(190, 98, -1), 201)

    xs = np.array(sorted(set(lin) | set(logy)))
    E = (xs - x0) / pxk
    L = np.array([lin.get(x, np.nan) for x in xs], dtype=float)
    Y = np.array([logy.get(x, np.nan) for x in xs], dtype=float)
    # calibrate the log scale with the linear curve (no lines, height > 35 px)
    m = np.isfinite(L) & np.isfinite(Y) & (L > 35) & ((E < 20.5) | (E > 26.5)) & (E > 7)
    k, b = np.polyfit(Y[m], np.log10(L[m]), 1)
    Ilog = 10 ** (k * Y + b)
    print(f"log scale: {-1/k:.1f} px/decade, rms residual {np.std(np.log10(L[m]) - (k*Y[m]+b)):.4f} dex")
    os.makedirs(os.path.dirname(DIGITISED_CSV), exist_ok=True)
    with open(DIGITISED_CSV, "w") as f:
        f.write("# Amptek Mini-X Ag 50 kV curve, digitised (arbitrary units = figure px)\n")
        f.write("# E_keV, I_linear (height of the blue fill), I_log (converted log curve)\n")
        f.write("E_keV,I_linear,I_log\n")
        for e, l, il in zip(E, L, Ilog):
            f.write(f"{e:.4f},{l:.3f},{il:.4f}\n")
    print("digitised curve saved to", DIGITISED_CSV)


def load_digitised():
    d = np.genfromtxt(DIGITISED_CSV, delimiter=",", skip_header=3)
    return d[:, 0], d[:, 1], d[:, 2]


# --------------------------------------------------------------------------
# model
# --------------------------------------------------------------------------
def filters(E, s, m_air):
    """Self-absorption in the Ag anode (effective mass depth s, g/cm2), tube Be
    window (127 um) and an extra effective attenuation (m_air, g/cm2 of air)."""
    E = np.atleast_1d(np.asarray(E, float))
    f_anode = np.exp(-mu_rho("Ag", E) * s)
    t_be = np.exp(-mu_rho("Be", E) * DENSIDADES["Be"] * T_BE_UM * 1e-4)
    t_air = np.exp(-mu_rho("Air", E) * m_air)
    return f_anode * t_be * t_air


def physical_continuum(E, A, x, s, m_air, E0=KVP_CURVE):
    E = np.atleast_1d(np.asarray(E, float))
    k = np.clip(E0 / E - 1.0, 0, None)
    return A * k ** x * filters(E, s, m_air)


def line_factor(E0):
    """K-line intensity relative to 50 kV: (U-1)^1.67 (Green and Cosslett)."""
    U = E0 / E_KEDGE_AG
    return max(U - 1.0, 0.0) ** 1.67 / (KVP_CURVE / E_KEDGE_AG - 1.0) ** 1.67


class Calibration:
    """Physical model + empirical correction c(E) = curve/model (smoothed) at 50 kV."""

    def __init__(self, E, L, Ilog):
        I = np.where(np.isfinite(Ilog), Ilog, L)
        in_line = ((E > 20.8) & (E < 23.4)) | ((E > 24.0) & (E < 26.0))
        m = np.isfinite(I) & (I > 2) & (E > 3.6) & (E < 49.0) & ~in_line
        mfit = m & (E < 47.5)

        def res(p):
            return np.log(physical_continuum(E[mfit], *p)) - np.log(I[mfit])

        r = least_squares(res, [40.0, 1.0, 0.002, 0.01],
                          bounds=([1e-6, 0.3, 0.0, 0.0], [1e6, 3.0, 0.1, 0.5]))
        self.p = r.x
        self.rms_physical = float(np.sqrt(np.mean(r.fun ** 2)))
        A, x, s, m_air = self.p
        print(f"physical model: A={A:.5g} x={x:.4f} s={s*1e4/DENSIDADES['Ag']:.2f} um Ag "
              f"m_air={m_air:.4g} g/cm2  -> rms shape error {100*self.rms_physical:.1f}%")

        # empirical correction: log(curve/model), ~1 keV moving average on the continuum points
        Em = E[m]
        lr = np.log(I[m]) - np.log(physical_continuum(Em, *self.p))
        lr_s = np.array([np.mean(lr[np.abs(Em - e) < 0.5]) for e in Em])
        self.Ec, self.lc = Em, lr_s
        resid = lr - lr_s
        print(f"model x correction: residual rms error {100*np.std(resid):.1f}% (digitisation noise)")

        # line areas (linear curve minus corrected continuum)
        cont = self.continuum(E, KVP_CURVE) * 1.0
        resid_lin = np.where(np.isfinite(L), L, 0.0) - cont
        dE = np.gradient(E)

        def area(lo, hi):
            mm = (E > lo) & (E < hi)
            return float(np.sum(resid_lin[mm] * dE[mm]))

        self.area_ka = area(20.8, 23.4)
        self.area_kb = area(24.0, 26.0)
        print(f"Ag K lines on the curve: Ka={self.area_ka:.4g}  Kb={self.area_kb:.4g}  "
              f"Kb/Ka={self.area_kb/self.area_ka:.3f}")

    def correction(self, E):
        return np.exp(np.interp(E, self.Ec, self.lc))   # constant outside the measured range

    def continuum(self, E, E0):
        return physical_continuum(E, *self.p, E0=E0) * self.correction(E)

    def lines(self, E0):
        f = line_factor(E0)
        out = []
        for grp, area in ((LINES_KA, self.area_ka), (LINES_KB, self.area_kb)):
            for e, w in grp:
                if e < E0:
                    out.append((e, area * w * f))
        return out

    def table(self, E0, de=0.02, emin=3.6):
        Ec = np.arange(emin + de / 2, E0, de)
        return Ec, self.continuum(Ec, E0), self.lines(E0)


def plot(E, L, Ilog, cal, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    Ec, cont, lines = cal.table(KVP_CURVE)
    sig = 0.33 / 2.355   # apparent resolution of the Amptek figure, drawing only
    tot = cont.copy()
    for e, w in lines:
        tot += w / (sig * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((Ec - e) / sig) ** 2)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    for a, scale in zip(ax, ("linear", "log")):
        a.plot(E, L, ".", ms=2, color="#3b6fb6", label="Amptek (linear, digitised)")
        a.plot(E, Ilog, ".", ms=2, color="0.35", label="Amptek (log, digitised)")
        a.plot(Ec, physical_continuum(Ec, *cal.p), "--", color="#999999", lw=1,
               label=f"bare physical model (error {100*cal.rms_physical:.0f}%)")
        a.plot(Ec, cont, "-", color="#d9822b", lw=1.4, label="calibrated continuum (used in the simulation)")
        a.plot(Ec, tot, "-", color="#b5302a", lw=0.8, label="+ Ag K lines (broadened for drawing only)")
        a.set_yscale(scale)
        a.set_xlabel("Energy (keV)")
        a.set_xlim(0, 52)
        a.grid(alpha=0.3)
    ax[0].set_ylabel("Intensity (a.u.)")
    ax[1].set_ylim(1, 700)
    ax[0].legend(fontsize=7.5)
    fig.suptitle("Mini-X Ag 50 kV: source spectrum calibrated on the Amptek curve")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    print("plot:", path)


def write_table(cal, kv, path):
    Ec, cont, lines = cal.table(kv)
    with open(path, "w") as f:
        f.write(f"# Amptek Mini-X, Ag anode, {kv:g} kV - photon spectrum at the tube exit\n")
        f.write("# Calibrated on the curve published by Amptek (50 kV) by scripts/calibrar_espectro_miniX_Ag.py\n")
        if kv != KVP_CURVE:
            f.write("# WARNING: kVp other than 50 kV = extrapolation with the physical model (Kramers + (U-1)^1.67)\n")
        f.write("# Format read by /xrf/source/spectrumFile:\n")
        f.write("#   <E_keV> <dN/dE>        continuum (density per keV, linearly interpolated)\n")
        f.write("#   line <E_keV> <N>       discrete line (number of photons, same scale)\n")
        for e, c in zip(Ec, cont):
            f.write(f"{e:.4f} {c:.6e}\n")
        for e, w in lines:
            f.write(f"line {e:.4f} {w:.6e}\n")
    de = Ec[1] - Ec[0]
    tc, tl = cont.sum() * de, sum(w for _, w in lines)
    above = cont[Ec > 13.035].sum() * de + sum(w for e, w in lines if e > 13.035)
    print(f"{path}: photons in Ag K lines = {100*tl/(tc+tl):.1f}%  "
          f"above the Pb L3 edge (13.04 keV) = {100*above/(tc+tl):.1f}%  "
          f"mean energy = {(np.sum(Ec*cont)*de + sum(e*w for e, w in lines))/(tc+tl):.2f} keV")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--imagem", help="Amptek figure to (re)digitise")
    ap.add_argument("--grafico", default=os.path.join(ROOT, "data", "calibracao_miniX_Ag.png"),
                    help="comparison plot (default data/calibracao_miniX_Ag.png)")
    ap.add_argument("--kvp", type=float, nargs="*", default=[50.0],
                    help="write data/miniX_Ag_<kVp>kV.dat for each kVp (default: 50)")
    a = ap.parse_args()
    if a.imagem:
        digitise(a.imagem)
    E, L, Ilog = load_digitised()
    cal = Calibration(E, L, Ilog)
    plot(E, L, Ilog, cal, a.grafico)
    for kv in a.kvp:
        write_table(cal, kv, os.path.join(ROOT, "data", f"miniX_Ag_{kv:g}kV.dat"))


if __name__ == "__main__":
    main()
