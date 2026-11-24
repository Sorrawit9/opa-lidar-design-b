"""FMCW receiver Monte Carlo for design B, as the board would run it (review item 1).

Per point the receiver has T_RX = 4 x 115 us = 460 us of listening time. It is split into K chirps
(K = 1, 2, 4) of T_RX/K each; each chirp gives an FFT whose bin SNR scales with its own length.
The K power spectra are summed (non-coherent). Detection: the summed target bin exceeds a threshold set
for a fixed false-alarm probability per range bin (noise in each FFT bin is complex Gaussian, so the
sum of K bins is Gamma(K, 1)).

Speckle: each look's complex return a_k = sqrt(c) z0 + sqrt(1-c) z_k (z complex Gaussian), so the
power correlation between looks is r = c^2. r = 0: independent looks; r = 1: identical speckle.

Not modelled (all make things worse): window/scalloping loss, chirp nonlinearity, laser phase noise,
target spread over several bins.

usage: python -I receiver_mc.py [up_frac] [tag]
"""
import contextlib
import importlib.util
import io
import json
import sys

import numpy as np
from scipy.stats import gamma

spec = importlib.util.spec_from_file_location("lb", "link_budget.py"); lb = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(lb)

fin = json.load(open("phase4_system_final.json"))
ETA = fin["scan"]["eta"]                              # calibrated array efficiency, 300 um, 1 nm width noise
LB = dict(lb.BASE); LB.update(couple_db=-3.5, L_emit=300e-6, P_laser=100e-3, d=1.1e-6)
if len(sys.argv) > 1:
    LB["up_frac"] = float(sys.argv[1])
TAG = sys.argv[2] if len(sys.argv) > 2 else "base"
T_RX = 460e-6
N_BINS = 100                                          # range bins searched per point (0-15 m at 15 cm)
PFA_POINT = 1e-3                                      # false points per scanned point
NTRIAL = 20000
rng = np.random.default_rng(1)


def snr_chirp(R, rho, T):
    p = dict(LB); p["T_dwell"] = T
    return 10 ** (lb.budget(p, R, rho)["snr_db"] / 10) * ETA**2


def pd(R, rho, K, r, pfa_bin):
    S = snr_chirp(R, rho, T_RX / K)
    c = np.sqrt(r)
    z0 = (rng.normal(size=(NTRIAL, 1)) + 1j * rng.normal(size=(NTRIAL, 1))) / np.sqrt(2)
    zk = (rng.normal(size=(NTRIAL, K)) + 1j * rng.normal(size=(NTRIAL, K))) / np.sqrt(2)
    a = c * z0 + np.sqrt(1 - c**2) * zk
    n = (rng.normal(size=(NTRIAL, K)) + 1j * rng.normal(size=(NTRIAL, K))) / np.sqrt(2)
    stat = (np.abs(np.sqrt(S) * a + n) ** 2).sum(1)
    return float(np.mean(stat > gamma.isf(pfa_bin, K)))


def range_at(rho, K, r, pfa_bin, target=0.9):
    lo, hi = 0.05, 20.0
    if pd(lo, rho, K, r, pfa_bin) < target:
        return 0.0
    for _ in range(18):
        mid = np.sqrt(lo * hi)
        if pd(mid, rho, K, r, pfa_bin) >= target:
            lo = mid
        else:
            hi = mid
    return lo


pfa_bin = PFA_POINT / N_BINS
print(f"eta {ETA:.3f}, up_frac {LB['up_frac']:.3f}, Pfa/bin {pfa_bin:.0e}, thresholds K=1/2/4: "
      f"{', '.join(f'{10*np.log10(gamma.isf(pfa_bin, k)/k):.1f} dB' for k in (1, 2, 4))} above mean noise per look", flush=True)
res = dict(tag=TAG, eta=ETA, up_frac=LB["up_frac"], pfa_bin=pfa_bin, T_rx_us=T_RX * 1e6, table={})
RS = (0.0, 0.25, 0.5, 0.75, 1.0)
for rho in (0.1, 0.3, 0.5):
    for K in (1, 2, 4):
        row = [range_at(rho, K, r, pfa_bin) for r in RS]
        res["table"][f"rho{int(rho*100)}_K{K}"] = row
        print(f"rho {int(rho*100):2d}%  K={K}: R(Pd 90%) for speckle corr " + "  ".join(f"{r:.2f}->{x:4.2f} m" for r, x in zip(RS, row)), flush=True)
# false-alarm sensitivity at rho 10 %
for pp in (1e-2, 1e-4):
    res[f"pfa_point_{pp:g}"] = {f"K{K}": [range_at(0.1, K, r, pp / N_BINS) for r in (0.0, 1.0)] for K in (1, 4)}
    print(f"Pfa/point {pp:g}, rho 10%: ", res[f"pfa_point_{pp:g}"], flush=True)
# old model for reference (mean SNR over full 500 us >= 13 dB with Gamma(4) speckle)
from scipy.special import gammainc
old = {}
for rho in (0.1, 0.3, 0.5):
    Rs = np.linspace(0.2, 12, 1200)
    p_ = [1 - gammainc(4, 4 * 10**1.3 / snr_chirp(x, rho, 500e-6)) for x in Rs]
    old[f"rho{int(rho*100)}"] = float(Rs[np.array(p_) >= 0.9].max())
res["old_model"] = old
print("old model (same eta/up_frac):", old, flush=True)
json.dump(res, open(f"receiver_mc_{TAG}.json", "w"), indent=1)
