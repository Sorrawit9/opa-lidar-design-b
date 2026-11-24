"""Phase 4b: mirror/side lobes of the coupled uniform array after calibration, and two fixes:
  (1) side-lobe-aware phase calibration: maximise peak / (p-norm of side lobes inside +-25 deg) by gradient
      ascent on the 64 heater phases (factory calibration with a camera sees the whole far field)
  (2) shorter emitters (less coupling)
Chip model as in phase4_system.py (coupled-mode array, 1 nm width noise)."""
import json

import numpy as np

LAM, K0, NOX, TH0 = 1.55, 2 * np.pi / 1.55, 1.444, np.radians(10.0)
N, PITCH, W0 = 64, 1.1, 0.50
DEC500 = 8.52                                # corrected: supermode solver + FDTD (kappa_supermode.py, fdtd_kappa.py)
NEFF = {0.45: 2.3546, 0.475: 2.3988, 0.50: 2.4589, 0.525: 2.4875, 0.55: 2.5156}
WS = np.array(sorted(NEFF)); NS = np.array([NEFF[w] for w in WS])
neff = lambda w: np.interp(w, WS, NS)
gam = lambda w: np.sqrt(neff(w) ** 2 - NOX**2)
Y = PITCH * (np.arange(N) - (N - 1) / 2)


def chip(seed, L):
    r = np.random.default_rng(seed)
    wa = W0 + r.normal(0, 0.001, N)
    al = np.log(10) / L
    M = np.diag(K0 * neff(wa) - 0.5j * al).astype(complex)
    for s in (1, 2, 3):
        for i in range(N - s):
            g = s * PITCH - (wa[i] + wa[i + s]) / 2
            rr = 0.5 * (gam(wa[i]) + gam(wa[i + s])) / gam(0.5)
            M[i, i + s] = M[i + s, i] = 0.00132 * np.exp(-DEC500 * rr * g + DEC500 * 0.6)
    ev, V = np.linalg.eig(M)
    return dict(ev=ev, V=V, G=np.linalg.inv(V), Kg=K0 * neff(W0), al=al, L=L)


def gain_matrix(c, u, s0):
    """far field at directions u (vertical s0) from unit input in each channel: [len(u), N]"""
    q = c["Kg"] - c["ev"][None, :] + K0 * s0
    I = (np.exp(1j * q * c["L"]) - 1) / (1j * q)                           # [1, modes]
    T = (c["V"] * I) @ c["G"]                                               # [guide, input]
    return (np.sqrt(c["al"]) * np.exp(-1j * K0 * np.outer(u, Y))) @ T


def best_s(c, u0):
    ss = np.linspace(-0.02, 0.02, 81)
    return ss[int(np.argmax([np.abs(gain_matrix(c, np.array([u0]), s)[0]).sum() for s in ss]))]


def metrics(Fu, u, u0):
    I = np.abs(Fu) ** 2; psi = np.degrees(np.arcsin(u))
    i0 = int(np.argmin(np.abs(u - u0))); i0 = i0 - 20 + int(np.argmax(I[max(i0 - 20, 0):i0 + 21]))
    l = i0
    while l > 0 and I[l - 1] < I[l]: l -= 1
    r = i0
    while r < len(I) - 1 and I[r + 1] < I[r]: r += 1
    fov = np.abs(psi) <= 25; fov[l:r + 1] = False
    return I[i0], 10 * np.log10(I[i0] / I[fov].max())


def optimise(Gt, Gs, phi0, iters=600, p=8, lr=0.05):
    phi = phi0.copy()
    m = np.zeros(N); v = np.zeros(N)
    for t in range(1, iters + 1):
        x = np.exp(1j * phi)
        a = Gt @ x; b = Gs @ x
        P = np.abs(a) ** 2; S = np.abs(b) ** 2
        Sp = (np.mean(S ** p)) ** (1 / p)
        # d/dphi of log P - log Sp
        dP = (2 * np.real(np.conj(a)[:, None] * 1j * Gt * x[None, :]) / P[:, None]).sum(0)
        w = S ** (p - 1) / np.sum(S ** p)
        dS = np.sum(w[:, None] * 2 * np.real(np.conj(b)[:, None] * 1j * Gs * x[None, :]), 0)
        g = dP - dS
        m = 0.9 * m + 0.1 * g; v = 0.999 * v + 0.001 * g**2
        phi += lr * (m / (1 - 0.9**t)) / (np.sqrt(v / (1 - 0.999**t)) + 1e-9)
    return phi


u = np.linspace(-0.6, 0.6, 1201)
res = {}
for L in (1000.0, 500.0, 300.0):
    rows = []
    for st in (0.0, 10.0, 20.0):
        u0 = np.sin(np.radians(st)); vals = []
        for sd in range(4):
            c = chip(sd, L); s0 = best_s(c, u0)
            Gu = gain_matrix(c, u, s0)
            gt = gain_matrix(c, np.array([u0]), s0)[0]
            ph_peak = -np.angle(gt)
            ideal = np.abs(gt).sum() ** 2
            pk1, sl1 = metrics(Gu @ np.exp(1j * ph_peak), u, u0)
            psi = np.degrees(np.arcsin(u))
            side = (np.abs(psi) <= 25) & (np.abs(psi - st) > 1.6)
            ph2 = optimise(gt[None, :], Gu[side], ph_peak)
            pk2, sl2 = metrics(Gu @ np.exp(1j * ph2), u, u0)
            vals.append((pk1 / ideal, sl1, pk2 / ideal, sl2))
        v = np.array(vals).mean(0)
        rows.append(dict(steer=st, peak_cal=v[0], slsr_cal=v[1], peak_opt=v[2], slsr_opt=v[3], slsr_opt_worst=float(np.min(np.array(vals)[:, 3]))))
        print(f"L={int(L)} steer {st:4.0f}: peak-only cal SLSR {v[1]:5.1f} dB | side-lobe-aware cal: peak {100*v[2]:5.1f}% of peak-only, SLSR {v[3]:5.1f} dB (worst {rows[-1]['slsr_opt_worst']:.1f})", flush=True)
    res[f"L{int(L)}"] = rows
json.dump(res, open("phase4b_sidelobe_k2.json", "w"), indent=1, default=float)

# figure for L = 1000, steer 20
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
c = chip(0, 1000.0); u0 = np.sin(np.radians(20)); s0 = best_s(c, u0)
Gu = gain_matrix(c, u, s0); gt = gain_matrix(c, np.array([u0]), s0)[0]
psi = np.degrees(np.arcsin(u)); side = (np.abs(psi) <= 25) & (np.abs(psi - 20) > 1.6)
ph1 = -np.angle(gt); ph2 = optimise(gt[None, :], Gu[side], ph1)
fig, ax = plt.subplots(figsize=(9, 4.5))
for ph, lab, cl in ((ph1, "peak-only calibration", "tab:red"), (ph2, "side-lobe-aware calibration", "tab:blue")):
    I = np.abs(Gu @ np.exp(1j * ph)) ** 2; ax.plot(psi, 10 * np.log10(I / (np.abs(gt).sum() ** 2)), cl, label=lab)
ax.axvspan(-25, 25, color="gray", alpha=0.07); ax.set_xlim(-37, 37); ax.set_ylim(-35, 1); ax.grid(alpha=0.3); ax.legend()
ax.set_xlabel("lateral angle (deg)"); ax.set_ylabel("dB vs best peak"); ax.set_title("Steering 20°, 1 mm coupled array: mirror lobe at −20° and the fix")
fig.tight_layout(); fig.savefig("../figures/phase4b_sidelobe_k2.png", dpi=105)
