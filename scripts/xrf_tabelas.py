"""
Mass attenuation coefficients (cm2/g) used by the Mini-X tube spectrum model
(Ag anode) and by the analysis script.

Valores tirados das tabelas NIST (Hubbell & Seltzer, XCOM), arredondados.
Log-log interpolation between points, with proper handling of absorption
edges (one point before and one after each edge, at the same energy).

NOTE: these tables only give the SHAPE of the source spectrum and the
theoretical prediction of the curve. Transport in Geant4 uses its own data
(Livermore).
"""
import numpy as np

# energy (keV), mu/rho (cm2/g). Edges appear twice (before, after).
_AG = np.array([
    [1.000, 7039.], [1.500, 2790.], [2.000, 1401.], [3.000, 510.0],
    [3.351, 380.0], [3.351, 1290.], [3.524, 1140.], [3.524, 1600.],
    [3.806, 1320.], [3.806, 1520.], [4.000, 1400.], [5.000, 780.0],
    [6.000, 480.0], [8.000, 225.0], [10.00, 123.0], [15.00, 39.90],
    [20.00, 18.20], [25.514, 9.400], [25.514, 57.50], [30.00, 38.50],
    [40.00, 17.70], [50.00, 9.600], [60.00, 5.900]])

_BE = np.array([
    [1.0, 604.1], [1.5, 179.7], [2.0, 74.69], [3.0, 21.27], [4.0, 8.685],
    [5.0, 4.369], [6.0, 2.527], [8.0, 1.124], [10.0, 0.6466], [15.0, 0.3070],
    [20.0, 0.2251], [30.0, 0.1792], [40.0, 0.1640], [50.0, 0.1554],
    [60.0, 0.1493]])

_AIR = np.array([
    [1.0, 3606.], [1.5, 1191.], [2.0, 527.9], [3.0, 162.5], [3.2029, 134.0],
    [3.2029, 148.5], [4.0, 77.88], [5.0, 40.27], [6.0, 23.41], [8.0, 9.921],
    [10.0, 5.120], [15.0, 1.614], [20.0, 0.7779], [30.0, 0.3538],
    [40.0, 0.2485], [50.0, 0.2080], [60.0, 0.1875]])

# Ni: K edge at 8.333 keV
_NI = np.array([
    [1.0, 9855.], [1.5, 3330.], [2.0, 1559.], [3.0, 522.6], [4.0, 237.5],
    [5.0, 127.8], [6.0, 76.94], [8.0, 34.99], [8.333, 31.4], [8.333, 260.0],
    [10.0, 209.0], [15.0, 68.82], [20.0, 31.25], [30.0, 10.11],
    [40.0, 4.597], [50.0, 2.523]])

# Si (for the optional efficiency correction)
_SI = np.array([
    [1.0, 1570.], [1.5, 535.5], [1.8389, 309.2], [1.8389, 3192.],
    [2.0, 2777.], [3.0, 978.4], [4.0, 452.9], [5.0, 245.0], [6.0, 147.0],
    [8.0, 64.68], [10.0, 33.89], [15.0, 10.34], [20.0, 4.464],
    [30.0, 1.436], [40.0, 0.7012], [50.0, 0.4385]])

TABELAS = {"Ag": _AG, "Be": _BE, "Air": _AIR, "Ni": _NI, "Si": _SI}
DENSIDADES = {"Ag": 10.50, "Be": 1.848, "Air": 1.205e-3, "Ni": 8.902,
              "Si": 2.330, "Pb": 11.35}


def mu_rho(material, E_keV):
    """mu/rho (cm2/g) by log-log interpolation, honouring the edges."""
    tab = TABELAS[material]
    E = np.atleast_1d(np.asarray(E_keV, dtype=float))
    out = np.empty_like(E)
    x, y = tab[:, 0], tab[:, 1]
    for i, e in enumerate(E):
        # index of the last point with x <= e (at an edge, take the "after" branch)
        j = np.searchsorted(x, e, side="right") - 1
        j = int(np.clip(j, 0, len(x) - 2))
        if x[j + 1] == x[j]:  # landed exactly on an edge pair
            j += 1
        x0, x1, y0, y1 = x[j], x[j + 1], y[j], y[j + 1]
        if x1 == x0:
            out[i] = y1
            continue
        t = (np.log(e) - np.log(x0)) / (np.log(x1) - np.log(x0))
        out[i] = np.exp(np.log(y0) + t * (np.log(y1) - np.log(y0)))
    return out if np.ndim(E_keV) else out[0]
