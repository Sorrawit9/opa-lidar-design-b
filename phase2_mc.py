"""Phase 2c: width-error Monte Carlo of the emitter array, with optimal phase calibration.

Each guide gets a random width error (guide-to-guide sigma), which changes its propagation constant
(coupling detuning) and its emission angle (grating period stays as designed). The heaters can only set
the input phase of each channel. Because the chip is linear, the calibration that maximises the beam at
the target direction is exact: phi_i = -arg(g_i), where g_i is the far field at the target from channel i
alone. Reports the calibrated peak relative to an ideal, error-free, uncoupled array, and the side lobes.

Coupling: kappa(gap) anchored at 0.0249 /um (0.6 um gap) and 0.00173 /um (1.0 um gap) for 500 nm strips,
with the decay rate scaled by each pair's evanescent decay constant (narrow strips couple more).
"""
import json

import numpy as np

LAM = 1.55
K0 = 2 * np.pi / LAM
NOX = 1.444
TH0 = np.radians(10.0)
NEFF = {0.40: 2.2285, 0.42: 2.3036, 0.45: 2.3546, 0.475: 2.3988, 0.50: 2.4589, 0.525: 2.4875, 0.55: 2.5156, 0.58: 2.5404, 0.60: 2.5607}
WS = np.array(sorted(NEFF)); NS = np.array([NEFF[w] for w in WS])
DEC500 = np.log(0.0249 / 0.00173) / 0.4


def neff(w):
    return np.interp(w, WS, NS)


def gam(w):
    return np.sqrt(neff(w) ** 2 - NOX**2)


def kappa(gap, w1, w2):
    r = 0.5 * (gam(w1) + gam(w2)) / gam(0.50)
    return 0.0249 * np.exp(-DEC500 * r * gap + DEC500 * 0.60)


def build(cyc, N, pitch, L, dw):
    w = np.array([cyc[i % len(cyc)] for i in range(N)])
    wa = w + dw
    beta_nom, beta = K0 * neff(w), K0 * neff(wa)
    alpha = np.log(10) / L
    M = np.diag(beta - 0.5j * alpha).astype(complex)
    for s in (1, 2, 3):
        for i in range(N - s):
            g = s * pitch - (wa[i] + wa[i + s]) / 2
            M[i, i + s] = M[i + s, i] = kappa(g, wa[i], wa[i + s])
    d = beta_nom                             # grating designed for the nominal width: removes beta_nom - k0 sin(th0)
    y = pitch * (np.arange(N) - (N - 1) / 2)
    return M, d, y, alpha


def gains(M, d, y, alpha, L, u0, s0=0.0):
    """far field at (u0, s0) from unit input in each channel: F = w^T (V * I) G"""
    ev, V = np.linalg.eig(M)
    G = np.linalg.inv(V)
    q = d[:, None] - ev[None, :] + K0 * s0
    I = (np.exp(1j * q * L) - 1) / (1j * q)
    wv = np.sqrt(alpha) * np.exp(-1j * K0 * u0 * y)
    return (wv @ (V * I)) @ G, ev, V, G


def farfield(M, d, y, alpha, L, a0, u, s, nz=1201):
    ev, V = np.linalg.eig(M)
    c = np.linalg.solve(V, a0)
    z = np.linspace(0, L, nz)
    A = V @ (c[:, None] * np.exp(-1j * ev[:, None] * z[None, :]))
    U = np.sqrt(alpha) * A * np.exp(1j * d[:, None] * z[None, :])
    Fz = U @ np.exp(1j * K0 * np.outer(z, s)) * (z[1] - z[0])
    return np.abs(np.exp(-1j * K0 * np.outer(u, y)) @ Fz) ** 2


SGRID = np.linspace(-0.02, 0.02, 161)     # vertical retune window (sin units, about +-1.1 deg)


def best_peak(M, d, y, al, L, u0):
    ev, V = np.linalg.eig(M)
    G = np.linalg.inv(V)
    wv = np.sqrt(al) * np.exp(-1j * K0 * u0 * y)
    best = 0.0
    for s0 in SGRID:
        q = d[:, None] - ev[None, :] + K0 * s0
        I = (np.exp(1j * q * L) - 1) / (1j * q)
        g = (wv @ (V * I)) @ G
        best = max(best, np.abs(g).sum() ** 2 / len(y))
    return best


def evaluate(cyc, sigma, L, steer, trials, N=64, pitch=1.1, seed=0):
    rng = np.random.default_rng(seed)
    u0 = np.sin(np.radians(steer))
    M0, d0, y, al = build(cyc, N, pitch, L, np.zeros(N))
    Mi = np.diag(np.diag(M0)).astype(complex)                                  # ideal: no coupling, no error
    ref = best_peak(Mi, d0, y, al, L, u0)
    out = []
    for t in range(trials):
        dw = rng.normal(0, sigma, N)
        M, d, y, al = build(cyc, N, pitch, L, dw)
        out.append(best_peak(M, d, y, al, L, u0) / ref)
    return float(np.mean(out)), float(np.min(out))


cands = {
    "same 0.50": [0.50],
    "2w 0.42/0.58": [0.42, 0.58],
    "2w 0.40/0.60": [0.40, 0.60],
    "3w 0.42/0.50/0.58": [0.42, 0.50, 0.58],
    "3w 0.40/0.50/0.60": [0.40, 0.50, 0.60],
    "4w 0.42/0.475/0.525/0.58": [0.42, 0.475, 0.525, 0.58],
}
res = {}
for L in (300.0, 500.0, 1000.0):
    for name, cyc in cands.items():
        row = {}
        for sig in (0.0, 0.001, 0.002):
            m, mn = evaluate(cyc, sig, L, 10.0, 1 if sig == 0 else 8)
            row[f"{sig*1000:g}nm"] = dict(mean=m, min=mn)
        row["fom_1nm"] = row["1nm"]["mean"] * L / 1000      # range ~ sqrt(peak x aperture length)
        row["fom_2nm"] = row["2nm"]["mean"] * L / 1000
        res[f"L{int(L)} {name}"] = row
        print(f"L={int(L)} {name:26s}", "  ".join(f"s{k}: {100*v['mean']:5.1f}% (min {100*v['min']:4.1f})" for k, v in row.items() if not k.startswith("fom")), f" FoM(1nm) {row['fom_1nm']:.2f} FoM(2nm) {row['fom_2nm']:.2f}", flush=True)
json.dump(res, open("phase2_mc.json", "w"), indent=1)
