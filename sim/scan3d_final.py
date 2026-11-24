"""Final-schedule version (sliding window, rows every 0.1 deg, 4 looks with their own vertical spots,
GC band loss on edge rows, bins 0-1 blanked, second-return reporting).

Room scan with the full beam pattern (review item 2, second half).

Instead of one ray per scan point, every point integrates returns over a fine ray grid weighted by the
two-way beam pattern I^2 (lateral: calibrated 64-ch array factor incl. side lobes and 0.15 rad residual
phase noise; vertical: far field of the 300 um emitter, L90 265 um). Returns are binned into 15 cm range
bins (1 GHz chirp). Each bin: 4 looks (speckle power correlation 0.3), non-coherent sum, threshold for
1e-3 false points per point. Reported per point: strongest detected bin.

Scene: room of phase4_system.py plus bright objects next to dark ones (worst case for side-lobe ghosts).
Truth for a point = surface hit by the ray at the beam centre.
writes scan3d.json / scan3d.png
"""
import contextlib
import importlib.util
import io
import json
import os

import numpy as np
from scipy.stats import gamma

spec = importlib.util.spec_from_file_location("lb", "link_budget.py"); lb = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(lb)
ETA = json.load(open("phase4_system_final.json"))["scan"]["eta"]
LB = dict(lb.BASE); LB.update(couple_db=-3.5, L_emit=300e-6, P_laser=100e-3, d=1.1e-6, up_frac=0.285, lo_tap=0.05, T_dwell=115e-6)
K, PFA_BIN, R_CORR, BIN = 4, 1e-5, 0.3, 0.15
THR = gamma.isf(PFA_BIN, K)
rng = np.random.default_rng(4)
S_UNIT = 10 ** (lb.budget(LB, 1.0, 1.0)["snr_db"] / 10) * ETA**2      # per-look SNR at 1 m, rho 1, full fill (scales rho/R^2)

# ---- beam pattern ----
N, D, LAM = 64, 1.1, 1.55
Y = D * (np.arange(N) - (N - 1) / 2)
du = np.linspace(-0.75, 0.75, 6001)
ph = rng.normal(0, 0.15, N)
AF = np.abs(np.exp(1j * (2 * np.pi / LAM * np.outer(du, Y) + ph)).sum(1)) ** 2
AF /= AF.max()
L, L90, TH0 = 300.0, 265.0, np.radians(10)
z = np.linspace(0, L, 1501); amp = np.exp(-0.5 * np.log(10) / L90 * z)
dv = np.linspace(-0.05, 0.05, 2001)
VF = np.abs(np.exp(1j * 2 * np.pi / LAM * np.outer(dv * np.cos(TH0), z)) @ amp) ** 2; VF /= VF.max()
dvdeg = np.degrees(dv)

# ---- scene ----
H0 = 0.15
boxes = [  # xmin,xmax, ymin,ymax, zmin,zmax, rho, name
    (4.0, 4.2, -2.5, 2.5, 0.0, 2.5, 0.5, "far wall"),
    (0.0, 4.2, 2.0, 2.2, 0.0, 2.5, 0.5, "left wall"),
    (0.0, 4.2, -2.2, -2.0, 0.0, 2.5, 0.5, "right wall"),
    (1.4, 1.9, 0.3, 0.8, 0.0, 0.45, 0.10, "dark chair"),
    (2.4, 2.7, -1.0, -0.7, 0.0, 1.7, 0.30, "person"),
    (0.8, 1.0, -0.4, -0.2, 0.0, 0.3, 0.10, "black shoe box"),
    (0.7, 0.75, -0.08, 0.0, 0.0, 0.5, 0.90, "white table leg"),     # bright, right next to a dark area
    (1.2, 1.3, -0.75, -0.55, 0.0, 0.4, 0.90, "white bin"),
    (-1, 6, -3, 3, -0.1, 0.0, 0.2, "floor"),
]


def raycast(dirs):
    """dirs [n,3] -> range, rho, cos(incidence), object index"""
    o = np.array([0, 0, H0])
    best = np.full(len(dirs), np.inf); rho = np.zeros(len(dirs)); cs = np.zeros(len(dirs)); idx = np.full(len(dirs), -1)
    for bi, b in enumerate(boxes):
        lo, hi = np.array(b[0:6:2]), np.array(b[1:6:2])
        with np.errstate(divide="ignore", invalid="ignore"):
            t1 = (lo - o) / dirs; t2 = (hi - o) / dirs
        tn = np.minimum(t1, t2); tx = np.maximum(t1, t2)
        tn = np.where(np.isnan(tn), -np.inf, tn); tx = np.where(np.isnan(tx), np.inf, tx)
        tmin = tn.max(1); tmax = tx.min(1); ax = tn.argmax(1)
        hit = (tmax >= tmin) & (tmin > 1e-6) & (tmin < best)
        best[hit] = tmin[hit]; rho[hit] = b[6]; idx[hit] = bi
        cs[hit] = np.abs(dirs[hit, ax[hit]])
    return best, rho, cs, idx


def dir_of(psi, th):
    return np.stack([np.cos(th) * np.cos(psi), np.cos(th) * np.sin(psi), np.sin(th)], -1)


# global ray grid
PSI = np.radians(np.arange(-48, 48.001, 0.05)); THV = np.radians(np.arange(-5.6, 5.601, 0.02))
PP, TT = np.meshgrid(PSI, THV, indexing="ij")
Rg, rhog, csg, idg = raycast(dir_of(PP.ravel(), TT.ravel()))
Rg, rhog, csg, idg = (a.reshape(PP.shape) for a in (Rg, rhog, csg, idg))
contrib = np.where(np.isfinite(Rg), rhog * csg / np.maximum(Rg, 0.05) ** 2, 0.0)
binidx = np.where(np.isfinite(Rg), np.round(Rg / BIN).astype(int), -1)
NB = 110
uPSI = np.sin(PSI)

lat = np.arange(-20, 20.01, 1.1); ver = np.arange(-4, 4.01, 0.1)
# final schedule: each output point sums 4 looks taken at wavelength steps 0.1 deg apart (spots at -0.15..+0.15 deg)
LOOK_OFF = np.array([-0.15, -0.05, 0.05, 0.15])
# coupler band: rows centred on the chip's GC peak; nominal corner range factor vs row (SNR ~ factor^2)
gcb = json.load(open("gc_band.json"))
lam_gc, T_gc = np.loadtxt(os.path.join("..", "pdk", "gc_spectra", "GC_TE1550_thickness=220 deltaw=0.txt"))[:, [0, 3]].T
lam_gc = 299792458.0 / lam_gc * 1e9; o = np.argsort(lam_gc); lam_gc, T_gc = lam_gc[o], T_gc[o] ** 2
pk_gc = lam_gc[np.argmax(T_gc)]
def gc_snr(th_deg):
    lam = pk_gc + th_deg / 0.151                                    # band centred on the peak
    return (np.interp(lam, lam_gc, T_gc) / T_gc.max()) ** 2
img_true = np.full((len(ver), len(lat)), np.nan); img_meas = np.full_like(img_true, np.nan)
stats = dict(points=0, truth_hits=0, detected_correct=0, missed=0, wrong_range=0, ghost_in_empty=0, wrong_but_second_ok=0)
wrong_list = []
miss_by = {}
c = np.sqrt(R_CORR)
for iv, th in enumerate(ver):
    wvs = [np.interp(np.degrees(THV) - (th + o_), dvdeg, VF, left=0, right=0) ** 2 for o_ in LOOK_OFF]
    g_look = [gc_snr(th + o_) for o_ in LOOK_OFF]
    for il, ps in enumerate(lat):
        wl = np.interp(uPSI - np.sin(np.radians(ps)), du, AF, left=0, right=0) ** 2
        z0 = (rng.normal(size=(NB,)) + 1j * rng.normal(size=(NB,))) / np.sqrt(2)
        stat = np.zeros(NB)
        for kk, wv in enumerate(wvs):
            W = np.outer(wl, wv); W /= W.sum()
            sb = np.bincount(binidx[binidx >= 0], weights=(W * contrib)[binidx >= 0], minlength=NB)[:NB] * S_UNIT * g_look[kk]
            zk = (rng.normal(size=NB) + 1j * rng.normal(size=NB)) / np.sqrt(2)
            nn = (rng.normal(size=NB) + 1j * rng.normal(size=NB)) / np.sqrt(2)
            stat += np.abs(np.sqrt(sb) * (c * z0 + np.sqrt(1 - c**2) * zk) + nn) ** 2
        stat[:2] = 0.0                                                  # bins 0-1 blanked (high-pass, < 0.3 m)
        Rt, _, _, it = raycast(dir_of(np.radians([ps]), np.radians([th])))
        stats["points"] += 1
        det = np.where(stat > THR)[0]
        truth = np.isfinite(Rt[0]) and Rt[0] < NB * BIN
        if truth:
            stats["truth_hits"] += 1; img_true[iv, il] = Rt[0]
        if len(det):
            order_ = det[np.argsort(stat[det])[::-1]]
            bmax = order_[0]
            img_meas[iv, il] = bmax * BIN
            # second return: strongest detected bin at least 3 bins away from the first
            far = [b_ for b_ in order_[1:] if abs(b_ - bmax) >= 3]
            if not truth:
                stats["ghost_in_empty"] += 1
            elif abs(bmax * BIN - Rt[0]) <= 2 * BIN:
                stats["detected_correct"] += 1
            else:
                stats["wrong_range"] += 1
                if far and abs(far[0] * BIN - Rt[0]) <= 2 * BIN:
                    stats["wrong_but_second_ok"] += 1
                wrong_list.append(dict(psi=float(ps), th=float(th), true=float(Rt[0]), meas=float(bmax * BIN), true_obj=boxes[it[0]][7]))
        elif truth:
            stats["missed"] += 1
            nm = boxes[it[0]][7]; miss_by[nm] = miss_by.get(nm, 0) + 1
print(json.dumps(stats, indent=1), flush=True)
print("missed by object:", miss_by, flush=True)
for w in wrong_list[:15]:
    print("  wrong:", w, flush=True)
res = dict(stats=stats, missed_by_object=miss_by, wrong=wrong_list, sidelobe_first_db=float(10 * np.log10(np.sort(AF[(np.abs(du) > 0.03) & (np.abs(du) < 0.1)])[-1])))
json.dump(res, open("scan3d_final.json", "w"), indent=1)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
for a, im, t in ((ax[0], img_true, "truth (beam-centre ray)"), (ax[1], img_meas, "measured (full beam, 4 looks)")):
    m = a.imshow(im, origin="lower", extent=[lat[0] - 0.55, lat[-1] + 0.55, ver[0] - 0.05, ver[-1] + 0.05], aspect="auto", cmap="turbo", vmin=0, vmax=4.5)
    a.set_title(t); a.set_xlabel("lateral (deg)")
ax[0].set_ylabel("vertical (deg)"); fig.colorbar(m, ax=ax[1], label="range (m)")
err = img_meas - img_true
m2 = ax[2].imshow(np.where(np.abs(err) > 2 * BIN, err, np.nan), origin="lower", extent=[lat[0] - 0.55, lat[-1] + 0.55, ver[0] - 0.05, ver[-1] + 0.05], aspect="auto", cmap="coolwarm", vmin=-3, vmax=3)
ax[2].set_title("range error > 30 cm (wrong surface)"); ax[2].set_xlabel("lateral (deg)"); fig.colorbar(m2, ax=ax[2], label="measured − true (m)")
s = stats
fig.suptitle(f"Full-beam room scan: {s['detected_correct']} correct, {s['missed']} missed, {s['wrong_range']} wrong range of {s['truth_hits']} hits; {s['ghost_in_empty']} ghosts in empty directions")
fig.tight_layout(); fig.savefig("../figures/scan3d_final.png", dpi=100)
