"""Side-lobe-aware calibration carried over the wavelength sweep (open item from cal_sweep.py).

Same chip model and B3 peak calibration as cal_sweep.py. On top, the camera calibration runs a gentle
side-lobe-aware refinement (gradient ascent on log peak - log p-norm of side lobes inside +-25 deg,
stopped while the peak stays >= 90 % of the peak-only value) at the two calibration wavelengths
(1524/1576 nm). The extra phase offsets are interpolated linearly to every row wavelength.
Compared with: plain B3 (no refinement) and refinement redone at every row (reference).
writes cal_sweep_sl.json
"""
import json

import numpy as np

src = open("cal_sweep.py", encoding="utf-8").read().split("LAMG = np.arange")[0]
g = {"__name__": "cal_sweep_mod"}
exec(src, g)
phi, heater, chip, metrics, u, Y, N = (g[k] for k in ("phi", "heater", "chip", "metrics", "u", "Y", "N"))
g["rng"] = np.random.default_rng(21)
PSI = (0, 10, 20)
L1, L2 = 1.524, 1.576


def refine(e_base, lam, psi, keep=0.90, iters=400, p=8, lr=0.03):
    """extra phase offsets d on top of a calibrated state with per-channel phase e_base (true chip)"""
    k0 = 2 * np.pi / lam; u0 = np.sin(np.radians(psi))
    psid = np.degrees(np.arcsin(u))
    side = np.abs(psid - psi) > 1.6
    Gt = np.exp(1j * k0 * u0 * Y)[None, :] * np.exp(1j * e_base)[None, :]
    Gs = np.exp(1j * k0 * np.outer(u[side], Y)) * np.exp(1j * e_base)[None, :]
    d = np.zeros(N); m = np.zeros(N); v = np.zeros(N)
    P0 = np.abs(Gt.sum()) ** 2
    best, best_d = -1e9, d.copy()
    for t in range(1, iters + 1):
        x = np.exp(1j * d); a = Gt @ x; b = Gs @ x
        P = np.abs(a) ** 2; S = np.abs(b) ** 2
        dP = (2 * np.real(np.conj(a)[:, None] * 1j * Gt * x[None, :]) / P[:, None]).sum(0)
        w = S ** (p - 1) / np.sum(S ** p)
        dS = np.sum(w[:, None] * 2 * np.real(np.conj(b)[:, None] * 1j * Gs * x[None, :]), 0)
        gr = dP - dS
        m = 0.9 * m + 0.1 * gr; v = 0.999 * v + 0.001 * gr**2
        d = d + lr * (m / (1 - 0.9**t)) / (np.sqrt(v / (1 - 0.999**t)) + 1e-9)
        x = np.exp(1j * d)
        Pn = np.abs(Gt @ x)[0] ** 2
        if Pn < keep * P0:
            break
        sl = Pn / (np.abs(Gs @ x) ** 2).max()
        if sl > best:
            best, best_d = sl, d.copy()
    return best_d


LAMG = np.arange(1.524, 1.5761, 0.004)
NCHIP = 6
R = {k: {"peak": [], "sl": []} for k in ("B3", "B3+SL interp", "SL every row")}
for c in range(NCHIP):
    ch = chip(); cache = {}
    for psi in PSI:
        d12 = {}
        for lc in (L1, L2):
            hb = heater("B3", ch, lc, psi, cache)
            d12[lc] = refine(phi(ch, lc) + hb, lc, psi)
        for lam in LAMG:
            hb = heater("B3", ch, lam, psi, cache)
            dl = d12[L1] + (d12[L2] - d12[L1]) * (lam - L1) / (L2 - L1)
            dr = refine(phi(ch, lam) + hb, lam, psi)
            for key, hh in (("B3", hb), ("B3+SL interp", hb + dl), ("SL every row", hb + dr)):
                pk, sl = metrics(ch, hh, lam, psi)
                R[key]["peak"].append(pk); R[key]["sl"].append(sl)
    print(f"chip {c} done", flush=True)
res = {}
for k, v in R.items():
    P, S = np.array(v["peak"]), np.array(v["sl"])
    res[k] = dict(peak_mean=float(P.mean()), peak_min=float(P.min()), sl_mean=float(S.mean()), sl_worst=float(S.min()), sl_p10=float(np.percentile(S, 10)))
    print(f"{k:14s}: peak mean {100*P.mean():5.1f} % min {100*P.min():5.1f} % | side lobes mean {S.mean():5.1f} dB, 10th pct {np.percentile(S, 10):5.1f}, worst {S.min():5.1f} dB", flush=True)
json.dump(res, open("cal_sweep_sl.json", "w"), indent=1)
