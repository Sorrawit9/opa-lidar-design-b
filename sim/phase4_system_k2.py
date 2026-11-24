"""Phase 4: 64-channel system simulation (design B: uniform 0.50 um emitters, pitch 1.1 um, 1 mm long,
heaters at 10 um pitch with deep trenches, monostatic FMCW, EBeam-realistic link).

1. coupled-array chip model (phase 2 coupled-mode theory) with 1 nm width noise and random fabrication phase
2. the MCU calibration loop (12-step cosine fit per heater, 1 % detector noise, 5 % P_pi spread, thermal
   crosstalk from the trench heater sim), convergence over rounds on 12 chips
3. calibrated beams at 0 / 10 / 20 deg lateral
4. simulated room scan: ray-cast scene, link-budget SNR (scaled by the calibrated array efficiency),
   speckle (exponential power), detection threshold, FMCW range noise -> point cloud
writes phase4_system.json / phase4_system.png
"""
import contextlib
import importlib.util
import io
import json

import numpy as np
from scipy.special import gammainc

LAM, K0 = 1.55, 2 * np.pi / 1.55
NOX, TH0 = 1.444, np.radians(10.0)
import os
N, PITCH, L, W0 = 64, 1.1, float(os.environ.get("EMIT_L", "300")), 0.50     # final: 300 um emitters
K_LOOKS = 4                                 # speckle looks per point (4 chirps at slightly different wavelength)
DEC500 = 8.52                                # corrected: supermode solver + FDTD (kappa_supermode.py, fdtd_kappa.py)
NEFF = {0.45: 2.3546, 0.475: 2.3988, 0.50: 2.4589, 0.525: 2.4875, 0.55: 2.5156}
WS = np.array(sorted(NEFF)); NS = np.array([NEFF[w] for w in WS])
neff = lambda w: np.interp(w, WS, NS)
gam = lambda w: np.sqrt(neff(w) ** 2 - NOX**2)
Y = PITCH * (np.arange(N) - (N - 1) / 2)

# heater thermal crosstalk (10 um pitch, trench) from heater_thermal2.py, extrapolated past 40 um
ht = json.load(open("heater_p10_t1_w4_d10.json"))
P_PI = ht["P_pi_mW"]
xt = {}
for k, v in ht["crosstalk_vs_distance"].items():
    d = int(k.split("um")[0]) // 10
    xt[d] = max(xt.get(d, 0), v)
dmax = max(xt)
decay = (xt[dmax] / xt[dmax - 1]) if dmax > 1 else 0.8
for d in range(dmax + 1, N):
    xt[d] = xt[d - 1] * decay
X = np.array([[1.0 if i == j else xt[abs(i - j)] for j in range(N)] for i in range(N)])


def chip(seed):
    r = np.random.default_rng(seed)
    wa = W0 + r.normal(0, float(os.environ.get("SIGW_NM", "1")) * 1e-3, N)
    beta = K0 * neff(wa)
    al = np.log(10) / L
    M = np.diag(beta - 0.5j * al).astype(complex)
    for s in (1, 2, 3):
        for i in range(N - s):
            g = s * PITCH - (wa[i] + wa[i + s]) / 2
            rr = 0.5 * (gam(wa[i]) + gam(wa[i + s])) / gam(0.5)
            M[i, i + s] = M[i + s, i] = 0.00132 * np.exp(-DEC500 * rr * g + DEC500 * 0.6)
    ev, V = np.linalg.eig(M)
    return dict(ev=ev, V=V, G=np.linalg.inv(V), Kg=np.full(N, K0 * neff(W0)), al=al,
                phi_fab=r.uniform(0, 2 * np.pi, N), ppi=P_PI * r.normal(1, 0.05, N))


def gains(c, u0, s0):
    q = c["Kg"][:, None] - c["ev"][None, :] + K0 * s0
    I = (np.exp(1j * q * L) - 1) / (1j * q)
    wv = np.sqrt(c["al"]) * np.exp(-1j * K0 * u0 * Y)
    return (wv @ (c["V"] * I)) @ c["G"]


def best_s(c, u0):
    ss = np.linspace(-0.02, 0.02, 161)
    pk = [np.abs(gains(c, u0, s)).sum() for s in ss]
    return ss[int(np.argmax(pk))]


def phases(c, P):
    return c["phi_fab"] + np.pi * (X @ (P / c["ppi"]))


def calibrate(c, g, rounds=5, nstep=12, noise=0.01, seed=0):
    r = np.random.default_rng(seed)
    P = np.zeros(N)
    w = np.pi / P_PI
    Ps = np.arange(nstep) * 2 * P_PI / nstep
    opt = np.abs(g).sum() ** 2
    hist = []
    for _ in range(rounds):
        for i in range(N):
            I = []
            for pv in Ps:
                Pt = P.copy(); Pt[i] = pv
                I.append(np.abs(np.sum(g * np.exp(1j * phases(c, Pt)))) ** 2 * (1 + noise * r.normal()))
            A = np.column_stack([np.ones(nstep), np.cos(w * Ps), np.sin(w * Ps)])
            _, c1, c2 = np.linalg.lstsq(A, np.array(I), rcond=None)[0]
            P[i] = (np.arctan2(c2, c1) / w) % (2 * P_PI)
        hist.append(float(np.abs(np.sum(g * np.exp(1j * phases(c, P)))) ** 2 / opt))
    return P, hist


def lateral_pattern(c, P, s0, u):
    a = np.exp(1j * phases(c, P))
    q = c["Kg"][:, None] - c["ev"][None, :] + K0 * s0
    I = (np.exp(1j * q * L) - 1) / (1j * q)
    Fi = (c["V"] * I) @ (c["G"] @ a)                     # per-guide vertical-integrated field at s0
    return np.abs(np.exp(-1j * K0 * np.outer(u, Y)) @ (np.sqrt(c["al"]) * Fi)) ** 2


res = {"P_pi_mW": P_PI, "xt_neighbour": xt[1]}
# ideal reference peak (uncoupled, error free) for the array-efficiency number
al = np.log(10) / L
ideal_peak = (np.sqrt(al) * abs((np.exp(-al * L / 2) - 1) / (-al / 2))) ** 2 * N

# ---- calibration convergence on 12 chips at 0 and 15 deg ----
conv, eff = {}, {}
for st in (0.0, 15.0):
    u0 = np.sin(np.radians(st)); H, E = [], []
    for sd in range(12):
        c = chip(sd); s0 = best_s(c, u0); g = gains(c, u0, s0)
        _, h = calibrate(c, g, seed=sd); H.append(h)
        E.append(np.abs(g).sum() ** 2 / N / ideal_peak)
    conv[f"{st:g}"] = dict(mean=np.mean(H, 0).tolist(), min=np.min(H, 0).tolist(), measurements_per_round=N * 12)
    eff[f"{st:g}"] = dict(mean=float(np.mean(E)), min=float(np.min(E)))
res["calibration"] = conv
res["array_efficiency_vs_ideal"] = eff
print("calibration:", {k: [round(x, 3) for x in v["mean"]] for k, v in conv.items()}, "array eff:", eff, flush=True)

# ---- calibrated beams on chip 0 ----
c0 = chip(0)
u = np.linspace(-0.9, 0.9, 1801)
beams = {}
for st in (0.0, 10.0, 20.0):
    u0 = np.sin(np.radians(st)); s0 = best_s(c0, u0); g = gains(c0, u0, s0)
    P, _ = calibrate(c0, g, rounds=3, seed=1)
    pat = lateral_pattern(c0, P, s0, u)
    beams[st] = (pat, s0)
    i0 = int(np.argmax(pat)); l = i0
    while l > 0 and pat[l - 1] < pat[l]: l -= 1
    r = i0
    while r < len(pat) - 1 and pat[r + 1] < pat[r]: r += 1
    side = np.concatenate([pat[:l], pat[r + 1:]])
    half = pat >= pat[i0] / 2
    res[f"beam_{st:g}"] = dict(psi=float(np.degrees(np.arcsin(u[i0]))), fwhm_deg=float(np.degrees(np.ptp(np.arcsin(u[half])))) if half.sum() < 200 else None,
                               slsr_db=float(10 * np.log10(pat[i0] / side.max())), vertical_shift_deg=float(np.degrees(s0 / np.cos(TH0))))
print({k: v for k, v in res.items() if k.startswith("beam")}, flush=True)

# ---- link budget (EBeam-realistic) ----
spec = importlib.util.spec_from_file_location("lb", "link_budget.py"); lb = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(lb)
LB = dict(lb.BASE); LB.update(couple_db=-3.5, L_emit=L * 1e-6, P_laser=100e-3, T_dwell=500e-6, d=PITCH * 1e-6)
ETA = eff["0"]["mean"]                                    # calibrated array efficiency (coherent receive and transmit peak)
SNR_REQ = 10 ** (LB["snr_req_db"] / 10)


def snr_lin(R, rho):
    return 10 ** (lb.budget(LB, R, rho)["snr_db"] / 10) * ETA ** 2   # efficiency enters on transmit and receive


# ---- room scan ----
boxes = [  # (xmin,xmax, ymin,ymax, zmin,zmax, rho, name)
    (4.0, 4.2, -2.5, 2.5, 0.0, 2.5, 0.5, "far wall"),
    (0.0, 4.2, 2.0, 2.2, 0.0, 2.5, 0.5, "left wall"),
    (0.0, 4.2, -2.2, -2.0, 0.0, 2.5, 0.5, "right wall"),
    (1.4, 1.9, 0.3, 0.8, 0.0, 0.45, 0.10, "dark chair"),
    (2.4, 2.7, -1.0, -0.7, 0.0, 1.7, 0.30, "person"),
    (0.8, 1.0, -0.4, -0.2, 0.0, 0.3, 0.10, "black shoe box"),
    (-1, 6, -3, 3, -0.1, 0.0, 0.2, "floor"),
]
H0 = 0.15


def raycast(d):
    best, rho, nm = np.inf, 0, None
    o = np.array([0, 0, H0])
    for b in boxes:
        lo, hi = np.array(b[0:6:2]), np.array(b[1:6:2])
        with np.errstate(divide="ignore", invalid="ignore"):
            t1, t2 = (lo - o) / d, (hi - o) / d
        tmin = np.nanmax(np.minimum(t1, t2)); tmax = np.nanmin(np.maximum(t1, t2))
        if tmax >= max(tmin, 0) and tmin > 1e-6 and tmin < best:
            best, rho, nm = tmin, b[6], b[7]
    return best, rho, nm


rng = np.random.default_rng(5)
lat = np.arange(-20, 20.01, 1.1); ver = np.arange(-4, 4.01, 0.5)
pts, img, miss = [], np.full((len(ver), len(lat)), np.nan), 0
for iv, th in enumerate(ver):
    for il, ps in enumerate(lat):
        d = np.array([np.cos(np.radians(th)) * np.cos(np.radians(ps)), np.cos(np.radians(th)) * np.sin(np.radians(ps)), np.sin(np.radians(th))])
        R, rho, nm = raycast(d)
        if not np.isfinite(R):
            continue
        snr = snr_lin(R, rho) * rng.gamma(K_LOOKS, 1.0 / K_LOOKS)   # speckle averaged over K looks (same total dwell)
        if snr >= SNR_REQ:
            Rm = R + rng.normal(0, 0.15 / np.sqrt(2 * snr))
            pts.append((Rm * d[0], Rm * d[1], H0 + Rm * d[2], nm)); img[iv, il] = Rm
        else:
            miss += 1
tot = np.isfinite(img).sum() + miss
res["scan"] = dict(points=len(pts), missed=miss, detect_rate=len(pts) / tot, frame_time_s=len(lat) * len(ver) * LB["T_dwell"],
                   grid=[len(ver), len(lat)], eta=ETA)
for rho in (0.1, 0.3, 0.5):
    Rs = np.linspace(0.2, 12, 600); pd = [1 - gammainc(K_LOOKS, K_LOOKS * SNR_REQ / snr_lin(r, rho)) for r in Rs]  # P(detect), K-look speckle
    res[f"range_pd90_rho{int(rho*100)}"] = float(Rs[np.array(pd) >= 0.9].max()) if np.any(np.array(pd) >= 0.9) else 0.0
    res[f"range_pd50_rho{int(rho*100)}"] = float(Rs[np.array(pd) >= 0.5].max()) if np.any(np.array(pd) >= 0.5) else 0.0
print({k: v for k, v in res.items() if k.startswith("range") or k == "scan"}, flush=True)
json.dump(res, open(f"phase4_system_k2_L{int(L)}_s{os.environ.get('SIGW_NM', '1')}.json", "w"), indent=1, default=float)

# ---- figure ----
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig = plt.figure(figsize=(17, 9.5))
ax = fig.add_subplot(2, 3, 1)
for st, c in ((0.0, "k"), (10.0, "tab:blue"), (20.0, "tab:red")):
    pat = beams[st][0]; ax.plot(np.degrees(np.arcsin(u)), 10 * np.log10(pat / pat.max() + 1e-9), c, label=f"steer {st:g}°")
ax.axvspan(-90, -20, color="gray", alpha=0.08); ax.axvspan(20, 90, color="gray", alpha=0.08)
ax.set_xlim(-60, 60); ax.set_ylim(-35, 1); ax.set_xlabel("lateral angle (deg)"); ax.set_ylabel("dB"); ax.grid(alpha=0.3); ax.legend(fontsize=9)
ax.set_title(f"(a) Calibrated 64-ch beams (weakly coupled array, 1 nm width noise)\nFWHM ≈ {res['beam_0']['fwhm_deg']:.1f}°, no grating lobe")
ax = fig.add_subplot(2, 3, 2)
for st, c in (("0", "k"), ("15", "tab:blue")):
    ax.plot(range(1, 6), 100 * np.array(conv[st]["mean"]), "o-", color=c, label=f"steer {st}° mean")
    ax.plot(range(1, 6), 100 * np.array(conv[st]["min"]), "o--", color=c, alpha=0.5, label=f"steer {st}° worst")
ax.set_xlabel(f"calibration round ({N*12} measurements each)"); ax.set_ylabel("peak vs best possible (%)"); ax.set_ylim(80, 101); ax.grid(alpha=0.3); ax.legend(fontsize=9)
ax.set_title(f"(b) MCU calibration with 3.3 % thermal crosstalk\n(12 chips, 1 % noise, ±5 % P_π spread)")
ax = fig.add_subplot(2, 3, 3)
Rs = np.linspace(0.2, 12, 600)
for rho, c in ((0.1, "tab:red"), (0.3, "tab:orange"), (0.5, "tab:green")):
    ax.plot(Rs, [100 * (1 - gammainc(K_LOOKS, K_LOOKS * SNR_REQ / snr_lin(r, rho))) for r in Rs], c, lw=2, label=f"ρ = {int(rho*100)} %")
ax.axhline(90, color="gray", ls=":"); ax.set_xlabel("range (m)"); ax.set_ylabel("detection probability per point (%)"); ax.grid(alpha=0.3); ax.legend(fontsize=9)
ax.set_title(f"(c) Detection vs range (100 mW, 4 speckle looks)\n90 %: {res['range_pd90_rho10']:.1f} m dark, {res['range_pd90_rho50']:.1f} m light")
ax = fig.add_subplot(2, 3, 4)
for b in boxes[:-1]:
    ax.add_patch(plt.Rectangle((b[0], b[2]), b[1] - b[0], b[3] - b[2], fc="0.85", ec="0.5"))
    if b[7] not in ("far wall", "left wall", "right wall"): ax.text((b[0] + b[1]) / 2, b[3] + 0.08, b[7], ha="center", fontsize=8)
P_ = np.array([(p[0], p[1], p[2]) for p in pts])
sc = ax.scatter(P_[:, 0], P_[:, 1], c=P_[:, 2], s=6, cmap="viridis", vmin=0, vmax=0.6)
for a in (-20, 20): ax.plot([0, 5 * np.cos(np.radians(a))], [0, 5 * np.sin(np.radians(a))], "k:", lw=0.7)
ax.plot(0, 0, "r^", ms=10); ax.set_xlim(-0.2, 4.4); ax.set_ylim(-2.4, 2.4); ax.set_aspect("equal")
ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)"); fig.colorbar(sc, ax=ax, label="height of point (m)")
ax.set_title(f"(d) Simulated room scan, top view\n{len(pts)} points, {100*res['scan']['detect_rate']:.0f} % of hits detected")
ax = fig.add_subplot(2, 3, 5)
im = ax.imshow(img, origin="lower", extent=[lat[0], lat[-1], ver[0], ver[-1]], aspect="auto", cmap="turbo", vmin=0, vmax=4.5)
ax.set_xlabel("lateral angle (deg)"); ax.set_ylabel("vertical angle (deg, by wavelength)"); fig.colorbar(im, ax=ax, label="measured range (m)")
ax.set_title(f"(e) Range image {len(ver)}×{len(lat)} points, frame {res['scan']['frame_time_s']:.2f} s\n(white = no detection)")
ax = fig.add_subplot(2, 3, 6); ax.axis("off")
rows = [["item", "value"],
        ["channels / pitch / emitter", f"{N} / {PITCH} µm / {L:.0f} µm"],
        ["beam (lateral × vertical)", f"{res['beam_0']['fwhm_deg']:.1f}° × ~{np.degrees(LAM / (L * np.cos(TH0))):.2f}°"],
        ["field of view", "±20° (no grating lobe) × ~8°"],
        ["P_π / total heater power", f"~16.6 mW as laid out / ~{N*16.6/1000:.1f} W avg"],
        ["calibration", f"{conv['0']['mean'][1]*100:.0f} % after 2 rounds ({2*N*12} meas.)"],
        ["array efficiency (calibrated)", f"{ETA*100:.0f} % of ideal"],
        ["laser / looks per point", "100 mW (EDFA) / 4"],
        ["range, 90 % detect, ρ 10 / 50 %", f"{res['range_pd90_rho10']:.1f} / {res['range_pd90_rho50']:.1f} m"],
        ["frame", f"{len(ver)}×{len(lat)} pts, {res['scan']['frame_time_s']:.2f} s"]]
tb = ax.table(cellText=rows, loc="center", cellLoc="left"); tb.scale(1, 1.7); tb.set_fontsize(9.5)
ax.set_title("(f) Design B summary")
fig.tight_layout(); fig.savefig(f"../figures/phase4_system_k2_L{int(L)}_s{os.environ.get('SIGW_NM', '1')}.png", dpi=100)
print("done")
