"""Whole-chip thermal model: substrate heating from all 64 heaters, steady and during a scan.

Calibration is done with each steering pattern held still, so every static thermal coupling (near and
far) is already inside the calibrated heater settings. What it cannot contain is the slow substrate
field: the chip spreads heat over ~ms, but the scan changes the heater pattern every 145 us. During the
scan the substrate carries the history of recent patterns instead of the steady field of the current one.

Model: Si die 2.52 x 1.86 x 0.725 mm (k 148 W/mK, rho*cp 1.63e6 J/m3K), 20 um cells in x/y, 9 graded layers
in z; heaters as surface sources on their 300 um rows; bottom through an epoxy/solder interface
(R'' = 2e-5 m2K/W) to a TEC plate held at constant temperature; other faces adiabatic. The local
(through-oxide, < 30 us) heater response is not resolved here: the grid gives the substrate field.
Phase of channel i = dneff/dT * k0 * integral of T along its waveguide (heater bank, fan-in, emitter).
writes thermal_chip.json / thermal_chip.png
"""
import json
import os
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

K_SI, RC_SI, R_INT = 148.0, 1.63e6, 2e-5
DNDT, LAM = 2.01e-4, 1.55e-6
DIE_W, DIE_H = 2524e-6, 1856e-6
DX = 20e-6
DZ = np.array([5, 10, 20, 40, 80, 120, 150, 150, 150]) * 1e-6
NX, NY, NZ = int(round(DIE_W / DX)), int(round(DIE_H / DX)), len(DZ)
N, HP, HL = 64, 10.0, 300.0
YC = 928.0
X_TE = 751.6; X_HE0 = X_TE + 40 + HL
x_end = lambda k: X_HE0 + 20.0 * (k if k < N // 2 else N - k)
X_F0 = X_HE0 + 20 * 32 + 30; X_EM0 = X_F0 + 350; X_E1 = X_EM0 + 300
ych = YC + HP * (np.arange(N) - (N - 1) / 2); yem = YC + 1.1 * (np.arange(N) - (N - 1) / 2)
P_PI = 16.6e-3

nid = lambda i, j, k: (k * NY + j) * NX + i
NT = NX * NY * NZ


def build():
    rows, cols, vals = [], [], []
    diag = np.zeros(NT)
    A = DX * DX
    for k in range(NZ):
        for j in range(NY):
            for i in range(NX):
                p = nid(i, j, k)
                for di, dj in ((1, 0), (0, 1)):
                    ii, jj = i + di, j + dj
                    if ii < NX and jj < NY:
                        g = K_SI * DZ[k] * DX / DX
                        q = nid(ii, jj, k)
                        rows += [p, q]; cols += [q, p]; vals += [-g, -g]; diag[p] += g; diag[q] += g
                if k + 1 < NZ:
                    g = K_SI * A / ((DZ[k] + DZ[k + 1]) / 2)
                    q = nid(i, j, k + 1)
                    rows += [p, q]; cols += [q, p]; vals += [-g, -g]; diag[p] += g; diag[q] += g
                if k == NZ - 1:                                       # bottom to TEC through interface
                    diag[p] += A / (R_INT + DZ[k] / 2 / K_SI)
    G = sp.coo_matrix((vals, (rows, cols)), shape=(NT, NT)).tocsr() + sp.diags(diag)
    C = RC_SI * DX * DX * np.repeat(DZ, NX * NY)
    return G.tocsc(), C


t0 = time.time()
G, Ccap = build()
print(f"grid {NX}x{NY}x{NZ} = {NT} cells, built in {time.time()-t0:.0f} s", flush=True)

# heater source vectors (top layer), one column per heater
Bsrc = np.zeros((NT, N))
for k in range(N):
    xe = x_end(k); xs = xe - HL
    jf = ych[k] / 20.0 - 0.5; j0 = int(np.floor(jf)); w1 = jf - j0
    for i in range(int(xs // 20), int(np.ceil(xe / 20))):
        ov = max(0.0, min(xe, (i + 1) * 20) - max(xs, i * 20)) / HL
        for jj, w in ((j0, 1 - w1), (j0 + 1, w1)):
            Bsrc[nid(i, jj, 0), k] += ov * w

# phase-sampling operator: phase on channel i per kelvin field (top layer, bilinear in y)
def path_pts(i):
    pts = [(x, ych[i]) for x in np.arange(X_TE, X_F0, 10.0)]
    for t in np.linspace(0, 1, 36):
        s = (1 - np.cos(np.pi * t)) / 2
        pts.append((X_F0 + 350 * t, ych[i] + (yem[i] - ych[i]) * s))
    pts += [(x, yem[i]) for x in np.arange(X_EM0, X_E1, 10.0)]
    return pts


Sop = np.zeros((N, NX * NY))
k0 = 2 * np.pi / LAM
for i in range(N):
    pts = path_pts(i)
    seg = 10e-6
    for x, y in pts:
        fx, fy = x / 20.0 - 0.5, y / 20.0 - 0.5
        i0, j0 = int(np.floor(fx)), int(np.floor(fy)); a, b = fx - i0, fy - j0
        for ii, jj, w in ((i0, j0, (1 - a) * (1 - b)), (i0 + 1, j0, a * (1 - b)), (i0, j0 + 1, (1 - a) * b), (i0 + 1, j0 + 1, a * b)):
            Sop[i, jj * NX + ii] += w * DNDT * k0 * seg

# steady influence: phase on i per W in heater k
lu = spl.splu(G)
Tss = lu.solve(Bsrc)                                      # [NT, N] per watt
Gss = Sop @ Tss[: NX * NY]                                  # rad/W
Tmean_per_W = Tss[: NX * NY].mean(0).mean()
print(f"steady: mean top-surface rise {Tmean_per_W:.2f} K/W; self phase (substrate part) {np.diag(Gss).mean()*P_PI:.3f} rad at P_pi; "
      f"far coupling |i-k|=10: {np.mean([Gss[i, i+10] for i in range(N-10)])*P_PI:.3f} rad at P_pi", flush=True)

# ---- scan simulation ----
rng = np.random.default_rng(2)
c_fab = rng.uniform(0, 2 * np.pi, N)
Y = 1.1 * (np.arange(N) - (N - 1) / 2)
lat = np.arange(-20, 20.01, 1.1)
SCHED = os.environ.get('SCHED', 'sliding')        # 'sliding': 84 wavelength steps of 0.1 deg, 145 us/point; 'old': 28 rows, 580 us
ver = np.arange(84) if SCHED == 'sliding' else np.arange(28)
ROW_DEG = 0.1 if SCHED == 'sliding' else 0.3


def pattern(psi, row):
    lam = 1.5232 + row * ROW_DEG / 0.151 * 1e-3               # um
    tgt = -2 * np.pi / lam * Y * np.sin(np.radians(psi)) + 1.2 * np.linspace(-1, 1, N) ** 2 * row * ROW_DEG / 0.3
    ph = np.mod(tgt - c_fab, 2 * np.pi)
    return 2 * P_PI * ph / (2 * np.pi)                         # W per heater (P_2pi = 2 P_pi)


DT = 29e-6
STEPS = 5 if SCHED == 'sliding' else 20                       # 145 us or 580 us per point
Mlu = spl.splu((G + sp.diags(Ccap / DT)).tocsc())
T = Tss @ pattern(0, 0)                                     # start from steady of the first point
order = [(r, l) for r in ver for l in lat]
err_eff, err_point, err_first = [], [], []
for nframe in range(2):
    for (r, l) in order:
        P = pattern(l, r)
        Bp = Bsrc @ P
        phi_ss = Gss @ P
        for s in range(STEPS):
            T = Mlu.solve(Ccap / DT * T + Bp)
            if s in (1, STEPS // 2):                           # after the 30 us settle and mid-dwell
                d = Sop @ T[: NX * NY] - phi_ss
                d -= np.angle(np.mean(np.exp(1j * d)))
                if nframe == 1:
                    eff = np.abs(np.mean(np.exp(1j * d))) ** 2
                    slope = np.polyfit(Y, d, 1)[0]                 # rad/um
                    dpsi = np.degrees(slope / (2 * np.pi / 1.55) / np.cos(np.radians(l)))
                    (err_first if s == 1 else err_eff).append((eff, dpsi, np.ptp(d - slope * Y)))
    print(f"frame {nframe} done", flush=True)
E1, E2 = np.array(err_first), np.array(err_eff)
res = dict(grid=[NX, NY, NZ], mean_rise_K_per_W=float(Tmean_per_W), P_avg_W=float(np.mean([pattern(l, r).sum() for r, l in order])),
           steady_self_rad_at_Ppi=float(np.diag(Gss).mean() * P_PI),
           scan_first_look=dict(eff_mean=float(E1[:, 0].mean()), eff_min=float(E1[:, 0].min()), point_err_rms_deg=float(np.sqrt(np.mean(E1[:, 1] ** 2))), point_err_max_deg=float(np.abs(E1[:, 1]).max()), resid_ptp_rad_mean=float(E1[:, 2].mean())),
           scan_mid=dict(eff_mean=float(E2[:, 0].mean()), eff_min=float(E2[:, 0].min()), point_err_rms_deg=float(np.sqrt(np.mean(E2[:, 1] ** 2))), point_err_max_deg=float(np.abs(E2[:, 1]).max())))
print(json.dumps(res, indent=1), flush=True)
res["schedule"] = SCHED
json.dump(res, open(f"thermal_chip_{SCHED}.json", "w"), indent=1)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(17, 4.4))
Tm = (T[: NX * NY]).reshape(NY, NX)
m = ax[0].imshow(Tm, origin="lower", extent=[0, DIE_W * 1e3, 0, DIE_H * 1e3], cmap="inferno"); fig.colorbar(m, ax=ax[0], label="ΔT above TEC (K)")
ax[0].set_title(f"substrate top during the scan (avg heater power {res['P_avg_W']:.2f} W)"); ax[0].set_xlabel("x (mm)"); ax[0].set_ylabel("y (mm)")
ax[1].hist(100 * E1[:, 0], 40, color="tab:red", alpha=0.7, label="look 1 (30 us after switching)"); ax[1].hist(100 * E2[:, 0], 40, color="tab:blue", alpha=0.6, label="mid-dwell")
ax[1].set_xlabel("main-lobe power vs static calibration (%)"); ax[1].legend(fontsize=8); ax[1].set_title("scan-history phase error")
ax[2].hist(E1[:, 1] * 1000, 40, color="tab:red", alpha=0.7); ax[2].set_xlabel("pointing error (millidegrees)"); ax[2].set_title("lateral pointing error from substrate tilt")
fig.tight_layout(); fig.savefig(f"../figures/thermal_chip_{SCHED}.png", dpi=100)
