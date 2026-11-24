"""Scan-grid density vs small-object detection (review item 2).

Beam: lateral Gaussian FWHM 1.1 deg (64 ch, calibrated); vertical far field of the 300 um emitter with
L90 = 265 um (FDTD), computed here. Monostatic coherent receive: the mean signal from a partly filled beam
scales with the two-way pattern, f = integral of I^2 over the object / integral of I^2 over all angles.
Receiver: 4 looks over 460 us, non-coherent sum, 1e-3 false points per point (as receiver_mc.py),
speckle power correlation r between looks.

Objects (Lambertian, in front of a far background): thin horizontal cable/edge (5 mm and 1 cm tall, wide)
and thin poles (1 and 2 cm wide, tall). Random position inside the grid cell; detected if ANY scan point
detects it.

writes scan_rows.json / scan_rows.png
"""
import contextlib
import importlib.util
import io
import json

import numpy as np
from scipy.special import erf
from scipy.stats import gamma

spec = importlib.util.spec_from_file_location("lb", "link_budget.py"); lb = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(lb)
ETA = json.load(open("phase4_system_final.json"))["scan"]["eta"]
LB = dict(lb.BASE); LB.update(couple_db=-3.5, L_emit=300e-6, P_laser=100e-3, d=1.1e-6, up_frac=0.285)
K, T_RX, PFA_BIN = 4, 460e-6, 1e-5
THR = gamma.isf(PFA_BIN, K)
rng = np.random.default_rng(3)

# ---- vertical beam from the emitter aperture ----
LAM, TH0, L, L90 = 1.55, np.radians(10.0), 300.0, 265.0
z = np.linspace(0, L, 3001)
amp = np.exp(-0.5 * np.log(10) / L90 * z)                 # power falls to 10 % at L90
s = np.linspace(-0.02, 0.02, 4001)                         # sin(theta) offset
F = np.abs(np.exp(1j * 2 * np.pi / LAM * np.outer(s, z)) @ amp) ** 2
F /= F.max()
ang = np.degrees(s / np.cos(TH0))
half = ang[F >= 0.5]
FWHM_V = float(half.max() - half.min())
FWHM_H = 1.1
print(f"vertical FWHM {FWHM_V:.3f} deg (lateral {FWHM_H} deg)", flush=True)
I2v = F**2; I2v /= np.trapezoid(I2v, ang)
cumv = np.concatenate([[0], np.cumsum(0.5 * (I2v[1:] + I2v[:-1]) * np.diff(ang))])


def frac_v(a0, a1):
    """share of the two-way vertical pattern between angles a0 < a1 (deg, relative to beam centre)"""
    return np.interp(a1, ang, cumv) - np.interp(a0, ang, cumv)


SH = FWHM_H / 2.355 / np.sqrt(2)                           # sigma of I^2 laterally


def frac_h(a0, a1):
    return 0.5 * (erf(a1 / (np.sqrt(2) * SH)) - erf(a0 / (np.sqrt(2) * SH)))


# ---- receiver: Pd vs mean per-look SNR (full fill), tabulated ----
def snr_look(R, rho):
    p = dict(LB); p["T_dwell"] = T_RX / K
    return 10 ** (lb.budget(p, R, rho)["snr_db"] / 10) * ETA**2


SG = np.logspace(-2, 3, 160)


def pd_table(r, n=40000):
    c = np.sqrt(r); out = []
    z0 = (rng.normal(size=(n, 1)) + 1j * rng.normal(size=(n, 1))) / np.sqrt(2)
    zk = (rng.normal(size=(n, K)) + 1j * rng.normal(size=(n, K))) / np.sqrt(2)
    nn = (rng.normal(size=(n, K)) + 1j * rng.normal(size=(n, K))) / np.sqrt(2)
    a = c * z0 + np.sqrt(1 - c**2) * zk
    for S in SG:
        out.append(np.mean((np.abs(np.sqrt(S) * a + nn) ** 2).sum(1) > THR))
    return np.array(out)


PD = {r: pd_table(r) for r in (0.0, 1.0)}


def pd_of(S, r):
    return np.interp(np.log(np.maximum(S, 1e-6)), np.log(SG), PD[r], left=0.0, right=1.0)


# ---- objects ----
OBJ = {"cable 5 mm tall": (None, 0.005), "edge 1 cm tall": (None, 0.01), "pole 1 cm wide": (0.01, None), "pole 2 cm wide": (0.02, None)}


def detect_prob(step_v, step_h, R, rho, w, h, r, ntrial=3000):
    S0 = snr_look(R, rho)
    hw = np.degrees(w / R) if w else None
    hh = np.degrees(h / R) if h else None
    hits = 0
    for _ in range(ntrial):
        cv, ch = rng.uniform(0, step_v), rng.uniform(0, step_h)    # object centre inside a grid cell
        pmiss = 1.0
        for iv in (-1, 0, 1, 2):
            fv = frac_v(iv * step_v - cv - hh / 2, iv * step_v - cv + hh / 2) if hh else 1.0
            for ih in (-1, 0, 1, 2):
                fh = frac_h(ih * step_h - ch - hw / 2, ih * step_h - ch + hw / 2) if hw else 1.0
                f = fv * fh
                if f > 1e-4:
                    pmiss *= 1 - pd_of(S0 * f, r)
        hits += rng.random() > pmiss
    return hits / ntrial


grids = [("0.5 x 1.1 (now)", 0.5, 1.1), ("0.3 x 1.1", 0.3, 1.1), ("0.2 x 1.1", 0.2, 1.1), ("0.3 x 0.55", 0.3, 0.55)]
FOV_V, FOV_H, DWELL = 8.0, 40.0, 500e-6
res = dict(fwhm_v=FWHM_V, fwhm_h=FWHM_H, grids={})
RS = [0.5, 0.75, 1.0, 1.25, 1.5, 2.0]
for name, sv, sh in grids:
    nv, nh = int(round(FOV_V / sv)) + 1, int(round(FOV_H / sh)) + 1
    g = dict(rows=nv, cols=nh, frame_s=nv * nh * DWELL, obj={})
    for on, (w, h) in OBJ.items():
        for rho in (0.1, 0.3):
            for r in (0.0, 1.0):
                g["obj"][f"{on}|rho{int(rho*100)}|r{r:g}"] = [detect_prob(sv, sh, R, rho, w, h, r) for R in RS]
    res["grids"][name] = g
    print(f"{name}: {nv}x{nh} points, {g['frame_s']:.2f} s/frame", flush=True)
    for k, v in g["obj"].items():
        print(f"   {k:28s} " + " ".join(f"{R}m:{100*p:3.0f}%" for R, p in zip(RS, v)), flush=True)
res["ranges"] = RS
json.dump(res, open("scan_rows.json", "w"), indent=1)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 4, figsize=(19, 4.4), sharey=True)
cols = ["tab:red", "tab:orange", "tab:green", "tab:blue"]
for ax, on in zip(axs, OBJ):
    for (name, _, _), c in zip(grids, cols):
        g = res["grids"][name]
        ax.plot(RS, [100 * p for p in g["obj"][f"{on}|rho10|r0"]], c, lw=2, label=f"{name}° ({g['frame_s']:.2f} s)")
        ax.plot(RS, [100 * p for p in g["obj"][f"{on}|rho10|r1"]], c, lw=1, ls="--")
    ax.axhline(90, color="gray", ls=":"); ax.set_title(f"{on}, ρ 10 %"); ax.set_xlabel("range (m)"); ax.grid(alpha=0.3)
axs[0].set_ylabel("detected in one frame (%)"); axs[0].legend(title="row × column step (frame time)", fontsize=8)
fig.suptitle(f"Small dark objects vs scan grid (solid: speckle decorrelates between looks, dashed: identical speckle); beam {FWHM_H}° × {FWHM_V:.2f}°")
fig.tight_layout(); fig.savefig("../figures/scan_rows.png", dpi=100)
