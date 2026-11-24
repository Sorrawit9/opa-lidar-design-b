"""Grating-coupler bandwidth vs the vertical (wavelength) scan.

All range numbers so far used a flat coupler loss of -3.5 dB per pass. The rows, however, span
+-26 nm (vertical +-4 deg at -0.151 deg/nm). The coupler is passed on the way in (laser -> chip, which also
feeds the LO) and on the way out (to the balanced photodiodes), so in the shot-noise limit
SNR ~ T_in(lam) * T_out(lam) = T(lam)^2 and, since SNR ~ 1/R^2, the range scales with T(lam)/T_ref.

GC spectra: SiEPIC EBeam PDK compact-model source data (pdk/gc_spectra, Si 210/220/230 nm, width -20/0/+20 nm).
Measured EBeam couplers are usually worse than the simulation, so each spectrum is shifted so that its peak
equals the -3.5 dB used in the budget (shape kept).
Reference range: 1.67 m (head-on) / 1.79 m (tilted), dark target, at -3.5 dB.
writes gc_band.json / gc_band.png
"""
import glob
import json
import os
import re

import numpy as np

C = 299792458.0
REF_DB = -3.5
R_HEAD, R_TILT = 1.67, 1.79
spec = {}
for f in sorted(glob.glob(os.path.join("..", "pdk", "gc_spectra", "*.txt"))):
    d = np.loadtxt(f)
    lam = C / d[:, 0] * 1e9
    T = d[:, 3] ** 2
    o = np.argsort(lam)
    m = re.search(r"thickness=(\d+) deltaw=(-?\d+)", f)
    spec[f"t{m.group(1)}_w{m.group(2)}"] = (lam[o], T[o])


def stats(lam, T):
    Tdb = 10 * np.log10(T)
    i = int(np.argmax(Tdb)); pk = lam[i]
    band = lam[Tdb >= Tdb[i] - 1]; band3 = lam[Tdb >= Tdb[i] - 3]
    return pk, Tdb[i], band.min(), band.max(), band3.min(), band3.max()


res = {"corners": {}}
print("corner      peak nm  peak dB  1-dB band        3-dB band")
for k, (lam, T) in spec.items():
    s = stats(lam, T)
    res["corners"][k] = dict(peak_nm=s[0], peak_db=s[1], bw1=[s[2], s[3]], bw3=[s[4], s[5]])
    print(f"{k:10s}  {s[0]:7.1f}  {s[1]:6.2f}   {s[2]:.0f}-{s[3]:.0f} ({s[3]-s[2]:.0f})   {s[4]:.0f}-{s[5]:.0f} ({s[5]-s[4]:.0f})")


def range_factor(lam, T, rows):
    Tdb = 10 * np.log10(np.interp(rows, lam, T))
    Tdb = Tdb - 10 * np.log10(T.max()) + REF_DB          # peak set to -3.5 dB
    return 10 ** ((Tdb - REF_DB) / 10)                     # range ~ T / T_ref (two passes, SNR ~ 1/R^2)


# row plans: 28 rows, 0.3 deg -> 55.6 nm span at 0.151 deg/nm (+-0.45 nm looks ignored)
NROW = 28
span = (NROW - 1) * 0.3 / 0.151
plans = {"fixed 1550 centre (as specified)": lambda pk: 1550.0,
         "centred on each chip's measured GC peak": lambda pk: pk}
res["plans"] = {}
for pn, centre in plans.items():
    out = {}
    for k, (lam, T) in spec.items():
        pk = stats(lam, T)[0]
        rows = centre(pk) + np.linspace(-span / 2, span / 2, NROW)
        f = range_factor(lam, T, rows)
        out[k] = dict(edge_min=float(f.min()), mean=float(f.mean()), rows_ge_90pct=int((f >= 0.9).sum()),
                      head_on_worst_m=float(R_HEAD * f.min()), tilt_worst_m=float(R_TILT * f.min()))
    res["plans"][pn] = out
    print(f"\n{pn}: rows span {span:.1f} nm")
    for k, v in out.items():
        print(f"  {k:10s} range factor: worst row {v['edge_min']:.2f}, mean {v['mean']:.2f}, rows >= 90 %: {v['rows_ge_90pct']}/{NROW}  -> worst-row dark head-on {v['head_on_worst_m']:.2f} m")

# reduced vertical field of view that keeps every row >= 90 % of the reference range
lam0, T0 = spec["t220_w0"]
pk0 = stats(lam0, T0)[0]
best = None
for n in range(NROW, 4, -1):
    sp = (n - 1) * 0.3 / 0.151
    worst = min(range_factor(l, T, stats(l, T)[0] + np.linspace(-sp / 2, sp / 2, n)).min() for l, T in spec.values())
    if worst >= 0.9:
        best = (n, sp, worst); break
res["rows_for_90pct_all_corners"] = dict(rows=best[0], span_nm=best[1], fov_deg=(best[0] - 1) * 0.3, worst=best[2])
print(f"\nkeeping every row >= 90 % range at all corners (band centred per chip): {best[0]} rows, {best[1]:.1f} nm, vertical FOV {(best[0]-1)*0.3:.1f} deg")
json.dump(res, open("gc_band.json", "w"), indent=1, default=float)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(14, 4.6))
for k, (lam, T) in spec.items():
    Tdb = 10 * np.log10(T); ax[0].plot(lam, Tdb - Tdb.max() + REF_DB, lw=2 if k == "t220_w0" else 1, label=k)
ax[0].axvspan(1550 - span / 2, 1550 + span / 2, color="gray", alpha=0.12, label="row band (1550 ± 27.8 nm)")
ax[0].set_xlim(1480, 1620); ax[0].set_ylim(-12, -2); ax[0].set_xlabel("wavelength (nm)"); ax[0].set_ylabel("coupler transmission, peak set to −3.5 dB")
ax[0].legend(fontsize=7, ncol=2); ax[0].grid(alpha=0.3)
rows_deg = np.linspace(-(NROW - 1) * 0.15, (NROW - 1) * 0.15, NROW)
for k, (lam, T) in spec.items():
    pk = stats(lam, T)[0]
    ax[1].plot(rows_deg, R_HEAD * range_factor(lam, T, pk + np.linspace(-span / 2, span / 2, NROW)), lw=2 if k == "t220_w0" else 1)
ax[1].set_xlabel("vertical row (deg from band centre)"); ax[1].set_ylabel("dark head-on range, 90 % detection (m)")
ax[1].set_title("band centred on each chip's GC peak"); ax[1].grid(alpha=0.3)
fig.tight_layout(); fig.savefig("../figures/gc_band.png", dpi=100)
