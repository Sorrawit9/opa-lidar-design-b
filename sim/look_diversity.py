"""Speckle diversity from the look wavelengths themselves (head-on targets).

Each look's wavelength steers the beam vertically by -0.151 deg/nm. Two looks whose two-way vertical
patterns are shifted by D decorrelate even on a flat surface facing the beam:
  field correlation mu_s = exp(-D^2 / (4 s2^2)), s2 = sigma of the two-way (I^2) pattern = FWHM_v/2.355/sqrt(2).
A tilted surface adds frequency decorrelation mu_f = exp(-(2 pi 2 sz dnu / c)^2 / 2) (depth spread sz).
4 looks at offsets (-1.5,-0.5,0.5,1.5) x spacing. Two heater strategies:
  reset: heaters re-loaded for each look (+30 us settling per look, dwell 580 us instead of 500)
  fixed: one heater setting at the row centre; channel phase error 2 pi n_g dL_i dlam / lam^2 costs gain
Receiver as receiver_mc.py (non-coherent sum, 1e-3 false points per point), rho 10 %, 90 % detection.
writes look_diversity.json
"""
import contextlib
import importlib.util
import io
import json

import numpy as np
from scipy.stats import gamma

spec = importlib.util.spec_from_file_location("lb", "link_budget.py"); lb = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(lb)
ETA = json.load(open("phase4_system_final.json"))["scan"]["eta"]
LB = dict(lb.BASE); LB.update(couple_db=-3.5, L_emit=300e-6, P_laser=100e-3, d=1.1e-6, up_frac=0.285, lo_tap=0.05)
K, PFA_BIN, T_LOOK = 4, 1e-5, 115e-6
THR = gamma.isf(PFA_BIN, K)
FWHM_V, DTH = 0.279, 0.151                  # deg, deg/nm
S2 = FWHM_V / 2.355 / np.sqrt(2)
NG, LAM = 4.04, 1.55
rng = np.random.default_rng(7)

# channel length spread (fan-in) for the fixed-heater penalty
N, D, HP, FAN = 64, 1.1, 10.0, 349.5
hh = (D - HP) * (np.arange(N) - (N - 1) / 2); t = np.linspace(0, 1, 20001)
dL = np.array([np.trapezoid(np.sqrt(1 + (x * np.pi / 2 * np.sin(np.pi * t) / FAN) ** 2), t) * FAN for x in hh]); dL -= dL.min()


def gain_fixed(dlam_nm):
    e = 2 * np.pi * NG * dL * dlam_nm * 1e-3 / LAM**2
    return np.abs(np.mean(np.exp(1j * e))) ** 2


def snr_look(R):
    p = dict(LB); p["T_dwell"] = T_LOOK
    return 10 ** (lb.budget(p, R, 0.1)["snr_db"] / 10) * ETA**2


def pd(R, mu, gains, n=30000):
    Lc = np.linalg.cholesky(mu + 1e-12 * np.eye(K))
    z = (rng.normal(size=(n, K)) + 1j * rng.normal(size=(n, K))) / np.sqrt(2)
    a = z @ Lc.T
    nn = (rng.normal(size=(n, K)) + 1j * rng.normal(size=(n, K))) / np.sqrt(2)
    S = snr_look(R) * np.asarray(gains)
    return np.mean((np.abs(np.sqrt(S)[None, :] * a + nn) ** 2).sum(1) > THR)


def rng90(mu, gains):
    lo, hi = 0.1, 10.0
    for _ in range(16):
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if pd(mid, mu, gains) >= 0.9 else (lo, mid)
    return lo


res = {}
for sp in (0.24, 0.45, 0.6, 0.66, 0.9):                          # look spacing in nm
    off = np.array([-1.5, -0.5, 0.5, 1.5]) * sp
    dth = off * DTH
    mus = np.exp(-(dth[:, None] - dth[None, :]) ** 2 / (4 * S2**2))
    dnu = np.abs(off[:, None] - off[None, :]) * 1e-9 * 3e8 / (LAM * 1e-6) ** 2 * 1e-0   # Hz
    out = {}
    for case, sz in (("head-on", 0.0), ("tilt 10 deg", 0.0026), ("tilt 30 deg", 0.0085)):
        muf = np.exp(-0.5 * (2 * np.pi * 2 * sz * dnu / 3e8) ** 2)
        mu = mus * muf
        r_reset = rng90(mu, [1.0] * K)
        r_fixed = rng90(mu, [gain_fixed(x) for x in off])
        out[case] = dict(r_adjacent=float(mu[0, 1] ** 2), range_reset=r_reset, range_fixed=r_fixed)
    res[f"{sp}"] = dict(span_deg=float(dth[-1] - dth[0]), gain_fixed_outer=float(gain_fixed(off[-1])), cases=out)
    print(f"spacing {sp} nm (span {dth[-1]-dth[0]:.2f} deg, outer-look gain with fixed heaters {100*gain_fixed(off[-1]):.0f} %):", flush=True)
    for c, v in out.items():
        print(f"   {c:12s}: adjacent-look power corr {v['r_adjacent']:.2f}  range rho10 reset {v['range_reset']:.2f} m  fixed {v['range_fixed']:.2f} m", flush=True)
# reference: single 460 us chirp
p = dict(LB); p["T_dwell"] = 460e-6
S1 = lambda R: 10 ** (lb.budget(p, R, 0.1)["snr_db"] / 10) * ETA**2
lo, hi = 0.1, 10.0
for _ in range(30):
    mid = np.sqrt(lo * hi); z = (rng.normal(size=40000) + 1j * rng.normal(size=40000)) / np.sqrt(2)
    nn = (rng.normal(size=40000) + 1j * rng.normal(size=40000)) / np.sqrt(2)
    ok = np.mean(np.abs(np.sqrt(S1(mid)) * z + nn) ** 2 > gamma.isf(PFA_BIN, 1)) >= 0.9
    lo, hi = (mid, hi) if ok else (lo, mid)
res["single_chirp_range"] = lo
print(f"single 460 us chirp: {lo:.2f} m", flush=True)
json.dump(res, open("look_diversity.json", "w"), indent=1)
