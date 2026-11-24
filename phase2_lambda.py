"""Phase 2d: does each emitter-array pattern survive wavelength (vertical) steering?

Same coupled-mode array model as phase2_mc.py, now at wavelengths away from 1550 nm. Each width has its
own dispersion (n_eff at 1530/1550/1570 nm from phase2_modes.json); the grating periods stay as designed
at 1550. Phases are recalibrated at every wavelength (optimal, exact), and the vertical angle is searched
around the array's mean emission angle, so only a real beam break-up (sub-arrays pointing to different
angles, or coupling) costs peak.
"""
import json

import numpy as np

M = json.load(open("phase2_modes.json"))
LAMS = np.array(M["lams"])
WS = np.array(sorted(float(w) for w in M["single"]))
NTAB = np.array([M["single"][f"{w:.3f}"]["n"] for w in WS])      # [width, lambda]
NOX = 1.444
TH0 = np.radians(10.0)
DEC500 = np.log(0.0249 / 0.00173) / 0.4
LAM0 = 1.55


def neff(w, lam):
    col = np.array([np.interp(lam, LAMS, NTAB[i]) for i in range(len(WS))])
    return np.interp(w, WS, col)


def kappa(gap, w1, w2, lam):
    g = lambda w: np.sqrt(neff(w, lam) ** 2 - NOX**2)
    r = 0.5 * (g(w1) + g(w2)) / g(0.50)
    return 0.0249 * np.exp(-DEC500 * r * gap + DEC500 * 0.60)


def best_peak(cyc, L, dw, lam, N=64, pitch=1.1, steer=10.0, swin=0.02, ns=121):
    k0, k00 = 2 * np.pi / lam, 2 * np.pi / LAM0
    w = np.array([cyc[i % len(cyc)] for i in range(N)])
    wa = w + dw
    beta = k0 * neff(wa, lam)
    Kg = k00 * neff(w, LAM0) - k00 * np.sin(TH0)              # grating wavevector, fixed at design
    al = np.log(10) / L
    Mx = np.diag(beta - 0.5j * al).astype(complex)
    if dw is not None:
        for s in (1, 2, 3):
            for i in range(N - s):
                Mx[i, i + s] = Mx[i + s, i] = kappa(s * pitch - (wa[i] + wa[i + s]) / 2, wa[i], wa[i + s], lam)
    y = pitch * (np.arange(N) - (N - 1) / 2)
    ev, V = np.linalg.eig(Mx)
    G = np.linalg.inv(V)
    sref = np.mean(k0 * neff(w, lam) - Kg) / k0                 # mean emission direction (sin)
    wv = np.sqrt(al) * np.exp(-1j * k0 * np.sin(np.radians(steer)) * y)
    best = 0.0
    for s0 in sref + np.linspace(-swin, swin, ns):
        q = (Kg[:, None] - ev[None, :]) + k0 * s0               # U = A exp(i Kg z); far field exp(+i k0 s z)
        I = (np.exp(1j * q * L) - 1) / (1j * q)
        g = (wv @ (V * I)) @ G
        best = max(best, np.abs(g).sum() ** 2 / N)
    return best


def ideal(cyc, L, lam):
    """no coupling, no width error, single width: the reference aperture at that wavelength"""
    return best_peak([0.50], L, np.zeros(64), lam) if False else _ideal(L, lam)


def _ideal(L, lam):
    k0 = 2 * np.pi / lam
    al = np.log(10) / L
    I = (np.exp(-al * L / 2) - 1) / (-al / 2)
    return (np.sqrt(al) * abs(I)) ** 2 * 64


cands = {"same 0.50": [0.50], "2w 0.45/0.55": [0.45, 0.55], "2w 0.40/0.60": [0.40, 0.60], "3w 0.40/0.50/0.60": [0.40, 0.50, 0.60]}
res = {}
rng = np.random.default_rng(3)
DW = [rng.normal(0, 0.001, 64) for _ in range(6)]             # 1 nm guide-to-guide width noise
for L in (500.0, 1000.0):
    for name, cyc in cands.items():
        row = {}
        for dl in (-20, -10, -5, 0, 5, 10, 20):
            lam = LAM0 + dl * 1e-3
            ref = _ideal(L, lam)
            row[str(dl)] = float(np.mean([best_peak(cyc, L, dw, lam) / ref for dw in DW]))
        res[f"L{int(L)} {name}"] = row
        print(f"L={int(L)} {name:20s}", " ".join(f"{k:>4}nm:{100*v:5.1f}%" for k, v in row.items()),
              f"  worst x L = {min(row.values())*L/1000:.2f}", flush=True)
json.dump(res, open("phase2_lambda.json", "w"), indent=1)
