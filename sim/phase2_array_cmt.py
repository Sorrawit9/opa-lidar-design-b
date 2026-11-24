"""Phase 2b: 64-guide coupled-mode model of the emitter array, including emission along the length.

Each guide i has its own propagation constant (width), nearest/next-nearest evanescent coupling kappa(gap),
and a radiation loss alpha (L90 set by the corrugation, tuned per width). Each guide's grating period is
chosen so all guides radiate at the same angle. The radiated aperture field is Fourier-transformed in
2D; the main-lobe power and side lobes are compared with the no-coupling case. This captures direct
coupling and the indirect (second-order) coupling between same-width guides through their neighbours.

kappa(gap) from two anchors for 500 nm strips: 0.0249 /um at 0.60 um gap (mode solver supermodes) and
0.00173 /um at 1.00 um gap (3D FDTD of the first chip) -> exponential.
"""
import json

import numpy as np

LAM = 1.55
K0 = 2 * np.pi / LAM
TH0 = np.radians(10.0)
NEFF = {0.40: 2.2285, 0.42: 2.3036, 0.45: 2.3546, 0.475: 2.3988, 0.50: 2.4589, 0.525: 2.4875, 0.55: 2.5156, 0.58: 2.5404, 0.60: 2.5607}
WS = np.array(sorted(NEFF)); NS = np.array([NEFF[w] for w in WS])


def neff(w):
    return float(np.interp(w, WS, NS))


def kappa(gap):
    return 0.0249 * np.exp(-np.log(0.0249 / 0.00173) / 0.4 * (gap - 0.60))


def run(widths_cycle, N=64, pitch=1.1, L=1000.0, steer_deg=0.0, couple=True, nz=2001):
    w = np.array([widths_cycle[i % len(widths_cycle)] for i in range(N)])
    beta = K0 * np.array([neff(x) for x in w])
    alpha = np.log(10) / L                         # power, so 90 % radiated over L
    M = np.diag(beta - 0.5j * alpha).astype(complex)
    if couple:
        for s in (1, 2, 3):
            for i in range(N - s):
                g = s * pitch - (w[i] + w[i + s]) / 2
                M[i, i + s] = M[i + s, i] = kappa(g)
    y = pitch * (np.arange(N) - (N - 1) / 2)
    a0 = np.exp(1j * K0 * y * np.sin(np.radians(steer_deg))) / np.sqrt(N)
    ev, V = np.linalg.eig(M)
    c = np.linalg.solve(V, a0)
    z = np.linspace(0, L, nz)
    A = (V[:, :, None] * (c[:, None] * np.exp(-1j * ev[:, None] * z[None, :]))[None, :, :]).sum(1)   # [guide, z]
    # radiated field; grating of guide i removes (beta_i - k0 sin th0), so every guide aims at th0
    U = np.sqrt(alpha) * A * np.exp(1j * beta[:, None] * z[None, :])   # field relative to the designed emission at th0
    # far field around the main lobe: lateral u = sin(psi), vertical offset s = sin(th) - sin(th0)
    u = np.linspace(-0.8, 0.8, 801)
    s = np.linspace(-3e-3, 3e-3, 121)
    Fz = U @ np.exp(1j * K0 * np.outer(z, s)) * (z[1] - z[0])          # [guide, s]
    F = np.exp(-1j * K0 * np.outer(u, y)) @ Fz                            # [u, s]
    P = np.abs(F) ** 2
    return u, s, P, float(np.sum(np.abs(A[:, -1]) ** 2))


def metrics(u, s, P, steer_deg):
    u0 = np.sin(np.radians(steer_deg))
    lat = P.max(1)
    i0 = np.argmax(np.where(np.abs(u - u0) < 0.03, lat, 0))
    l = i0
    while l > 0 and lat[l - 1] < lat[l]:
        l -= 1
    r = i0
    while r < len(lat) - 1 and lat[r + 1] < lat[r]:
        r += 1
    side = np.concatenate([lat[:l], lat[r + 1:]])
    main = P[l:r + 1].sum()
    return dict(peak=float(lat[i0]), main=float(main), slsr_db=float(10 * np.log10(lat[i0] / side.max())), psi=float(np.degrees(np.arcsin(u[i0]))))


cands = {
    "same 0.50": [0.50],
    "2w 0.45/0.55": [0.45, 0.55],
    "2w 0.42/0.58": [0.42, 0.58],
    "2w 0.40/0.60": [0.40, 0.60],
    "3w 0.42/0.50/0.58": [0.42, 0.50, 0.58],
    "3w 0.40/0.50/0.60": [0.40, 0.50, 0.60],
    "4w 0.42/0.475/0.525/0.58": [0.42, 0.475, 0.525, 0.58],
}
res = {}
for L in (500.0, 1000.0):
    for name, cyc in cands.items():
        row = {}
        for st in (0.0, 10.0, 20.0):
            ref = metrics(*run(cyc, L=L, steer_deg=st, couple=False)[:3], st)
            u, s, P, _ = run(cyc, L=L, steer_deg=st, couple=True)
            m = metrics(u, s, P, st)
            row[f"{st:g}"] = dict(main_rel=m["main"] / ref["main"], peak_rel=m["peak"] / ref["peak"], slsr_db=m["slsr_db"], slsr_ref_db=ref["slsr_db"], psi=m["psi"])
        res[f"L{int(L)} {name}"] = row
        print(f"L={int(L)} {name:28s}", "  ".join(f"{k}°: main {v['main_rel']*100:5.1f}% SLSR {v['slsr_db']:5.1f} dB" for k, v in row.items()), flush=True)
json.dump(res, open("phase2_array_cmt.json", "w"), indent=1)

# figure: lateral cuts at 10 deg steering for a few candidates (L = 1 mm)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 2, figsize=(14, 4.8))
for name, c in (("same 0.50", "tab:red"), ("2w 0.45/0.55", "tab:orange"), ("3w 0.42/0.50/0.58", "tab:blue")):
    u, s, P, _ = run(cands[name], L=1000.0, steer_deg=10.0)
    lat = P.max(1); axs[0].plot(np.degrees(np.arcsin(u)), 10 * np.log10(lat / lat.max() + 1e-9), c, label=name)
u, s, P, _ = run(cands["3w 0.42/0.50/0.58"], L=1000.0, steer_deg=10.0, couple=False)
lat = P.max(1); axs[0].plot(np.degrees(np.arcsin(u)), 10 * np.log10(lat / lat.max() + 1e-9), "k--", lw=1, label="no coupling (ideal)")
axs[0].set_xlim(-50, 50); axs[0].set_ylim(-35, 1); axs[0].set_xlabel("lateral angle (deg)"); axs[0].set_ylabel("dB"); axs[0].legend(fontsize=9); axs[0].grid(alpha=0.3)
axs[0].set_title("Lateral beam, steered to 10°, 1 mm emitters, pitch 1.1 µm")
names = list(cands); x = np.arange(len(names))
for j, (L, c) in enumerate(((500.0, "tab:green"), (1000.0, "tab:purple"))):
    axs[1].bar(x + (j - 0.5) * 0.4, [100 * min(res[f"L{int(L)} {n}"][k]["main_rel"] for k in ("0", "10", "20")) for n in names], 0.4, color=c, label=f"emitter {int(L)} µm")
axs[1].set_xticks(x); axs[1].set_xticklabels(names, rotation=25, ha="right", fontsize=8.5); axs[1].axhline(90, color="gray", ls=":")
axs[1].set_ylabel("main-lobe power vs no coupling (%, worst of 0/10/20°)"); axs[1].set_title("Which width pattern survives coupling"); axs[1].legend(fontsize=9)
fig.tight_layout(); fig.savefig("../figures/phase2_array_cmt.png", dpi=105)
