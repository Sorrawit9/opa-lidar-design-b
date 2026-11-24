"""Phase 1 gate: FMCW link budget of the 64-channel monostatic OPA LiDAR (design B).

Monostatic: the same OPA transmits and receives; a 2x2 coupler separates TX/RX; a 10 % tap gives the LO;
the return mixes with the LO in a 50:50 coupler and leaves through two output couplers to an off-chip
balanced photodiode. Target = Lambertian surface larger than the beam spot.

usage: python link_budget.py     -> link_budget.json, link_budget.png
"""
import json

import numpy as np

H, C, Q = 6.626e-34, 2.998e8, 1.602e-19
LAM = 1.55e-6
HNU = H * C / LAM


def db(x):
    return 10 ** (x / 10)


# ---------------- design B numbers ----------------
BASE = dict(
    P_laser=10e-3,          # W, laser into the input coupler (eye-safety class 1 ballpark at 1550 nm)
    couple_db=-5.0,         # fiber<->chip per pass (GC measured-typical; PDK sim says -2.3, edge coupler ~ -2)
    lo_tap=0.10,            # LO tap ratio
    txrx_coupler_db=-3.0,   # 2x2 TX/RX separator, paid once each way
    tree_db=-6 * 0.19,      # 6 Y-branch stages (PDK 0.19 dB each)
    wg_db=-0.15,            # routing loss each way
    up_frac=0.34 * 0.9,     # FDTD: 90 % radiated in 200 um, 34 % of it goes up
    main_lobe=0.785,        # share of the upward power in the main lobe (system sim)
    N=64, d=1.1e-6,         # channels, pitch
    L_emit=200e-6,          # emitter length (aperture along the waveguide)
    resp=1.0,               # A/W photodiode
    tia_noise=5e-12,        # A/sqrt(Hz) input-referred TIA noise
    T_dwell=120e-6,         # s per point (650 points x 10 fps = 154 us, minus ~30 us heater settling)
    snr_req_db=13.0,        # detection threshold after FFT (Pd ~ 90 %, low false alarm, with speckle margin)
)


def budget(p, R, rho):
    """received coherent signal and SNR at range R (m) for a Lambertian target of reflectivity rho"""
    couple = db(p["couple_db"])
    one_way_chip = db(p["tree_db"]) * db(p["wg_db"]) * p["up_frac"] * p["main_lobe"]
    P_chip = p["P_laser"] * couple
    P_lo = P_chip * p["lo_tap"]                                   # LO before the output couplers
    P_tx = P_chip * (1 - p["lo_tap"]) * db(p["txrx_coupler_db"]) * one_way_chip
    A_ap = p["N"] * p["d"] * p["L_emit"] * np.cos(np.radians(10))  # receive aperture seen from 10 deg
    P_back = P_tx * rho * A_ap / (np.pi * R**2)                   # power into the aperture's main lobe
    P_sig = P_back * one_way_chip * db(p["txrx_coupler_db"]) * couple   # at the photodiodes (balanced: both arms)
    P_lo_pd = P_lo * couple
    # balanced detection: beat current amplitude 2*R*sqrt(Ps*Plo); noise: LO shot + TIA
    i_sig2 = 2 * (p["resp"] ** 2) * P_sig * P_lo_pd                  # mean-square beat current
    B = 1 / p["T_dwell"]                                           # matched (FFT bin) bandwidth
    n_shot = 2 * Q * p["resp"] * P_lo_pd * B
    n_tia = p["tia_noise"] ** 2 * B
    snr = i_sig2 / (n_shot + n_tia)
    photons = P_sig * p["T_dwell"] / HNU
    return dict(P_tx=P_tx, P_lo_pd=P_lo_pd, A_ap=A_ap, P_sig=P_sig, snr_db=10 * np.log10(snr), photons=photons,
                shot_fraction=n_shot / (n_shot + n_tia))


def max_range(p, rho):
    Rs = np.logspace(-1, 3, 4000)
    s = np.array([budget(p, r, rho)["snr_db"] for r in Rs])
    ok = Rs[s >= p["snr_req_db"]]
    return float(ok.max()) if ok.size else 0.0


res = {"base": {k: v for k, v in BASE.items()}}
b10 = budget(BASE, 10.0, 0.1)
res["at_10m_rho10"] = {k: float(v) for k, v in b10.items()}
res["max_range_m"] = {f"rho{int(r*100)}": max_range(BASE, r) for r in (0.1, 0.5, 0.9)}

# sweeps: what each knob buys (rho = 10 %)
sweeps = {
    "P_laser_mW": ("P_laser", [5e-3, 10e-3, 20e-3, 50e-3, 100e-3], 1e3),
    "couple_db": ("couple_db", [-6.0, -5.0, -3.5, -2.3, -1.5], 1),
    "L_emit_um": ("L_emit", [100e-6, 200e-6, 500e-6, 1000e-6, 2000e-6], 1e6),
    "N": ("N", [32, 64, 128, 256], 1),
    "T_dwell_us": ("T_dwell", [30e-6, 120e-6, 500e-6, 2000e-6], 1e6),
    "up_frac": ("up_frac", [0.306, 0.5, 0.7, 0.9], 1),
}
res["sweeps"] = {}
for name, (key, vals, scale) in sweeps.items():
    out = []
    for v in vals:
        p = dict(BASE); p[key] = v
        out.append([v * scale, max_range(p, 0.1)])
    res["sweeps"][name] = out

# combined improvement scenarios
scen = {
    "B as planned": {},
    "+ edge couplers (-2 dB)": dict(couple_db=-2.0),
    "+ 1 mm emitters": dict(couple_db=-2.0, L_emit=1e-3),
    "+ upward-biased emitter (70 % up)": dict(couple_db=-2.0, L_emit=1e-3, up_frac=0.7 * 0.9),
    "+ 20 mW laser": dict(couple_db=-2.0, L_emit=1e-3, up_frac=0.7 * 0.9, P_laser=20e-3),
}
res["scenarios"] = {}
for name, ch in scen.items():
    p = dict(BASE); p.update(ch)
    res["scenarios"][name] = {f"rho{int(r*100)}": max_range(p, r) for r in (0.1, 0.5)}

# FMCW electronics numbers for the board
B_chirp, T_chirp, R_max = 1e9, 100e-6, 20.0
res["fmcw"] = dict(chirp_bw_GHz=B_chirp / 1e9, range_resolution_cm=C / (2 * B_chirp) * 100,
                   beat_at_Rmax_MHz=2 * R_max * B_chirp / (C * T_chirp) / 1e6,
                   chirp_wavelength_pm=LAM**2 * B_chirp / C * 1e12,
                   chirp_angle_shift_deg=0.151 * LAM**2 * B_chirp / C * 1e9,
                   coherence_needed_linewidth_MHz=C / (np.pi * 2 * R_max) / 1e6)
json.dump(res, open("link_budget.json", "w"), indent=1, default=float)

# ---------------- plot ----------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, axs = plt.subplots(1, 3, figsize=(16, 5.2))
ax = axs[0]
Rs = np.logspace(0, 2.5, 300)
for rho, ls in ((0.1, "-"), (0.5, "--")):
    for name, ch, c in (("B as planned", {}, "tab:red"), ("+ edge couplers + 1 mm emitters + 70 % up + 20 mW", dict(couple_db=-2.0, L_emit=1e-3, up_frac=0.63, P_laser=20e-3), "tab:blue")):
        p = dict(BASE); p.update(ch)
        ax.semilogx(Rs, [budget(p, r, rho)["snr_db"] for r in Rs], c, ls=ls, label=f"{name}, ρ={int(rho*100)}%")
ax.axhline(BASE["snr_req_db"], color="gray", ls=":"); ax.text(1.1, BASE["snr_req_db"] + 1, "detection threshold 13 dB", fontsize=9, color="gray")
ax.axvline(10, color="k", lw=0.5); ax.text(10.5, -25, "10 m goal", fontsize=9)
ax.set_xlabel("range (m)"); ax.set_ylabel("SNR per point (dB)"); ax.set_ylim(-30, 50); ax.grid(alpha=0.3); ax.legend(fontsize=7.5)
ax.set_title("(a) SNR vs range (dark target ρ=10 %, solid; ρ=50 %, dashed)")
ax = axs[1]
names = list(res["scenarios"]); r10 = [res["scenarios"][n]["rho10"] for n in names]; r50 = [res["scenarios"][n]["rho50"] for n in names]
y = np.arange(len(names))
ax.barh(y + 0.2, r10, 0.4, color="tab:red", label="ρ = 10 %"); ax.barh(y - 0.2, r50, 0.4, color="tab:orange", label="ρ = 50 %")
for i in range(len(names)):
    ax.text(r10[i] + 0.3, y[i] + 0.2, f"{r10[i]:.1f} m", va="center", fontsize=9); ax.text(r50[i] + 0.3, y[i] - 0.2, f"{r50[i]:.1f} m", va="center", fontsize=9)
ax.set_yticks(y); ax.set_yticklabels(names, fontsize=9); ax.invert_yaxis(); ax.axvline(10, color="k", lw=0.5)
ax.set_xlabel("max range (m)"); ax.set_title("(b) Max range, improvements stacked top → bottom"); ax.legend(fontsize=9)
ax = axs[2]
labels = {"P_laser_mW": "laser power (mW)", "couple_db": "coupler loss (dB)", "L_emit_um": "emitter length (µm)", "N": "channels", "T_dwell_us": "dwell per point (µs)", "up_frac": "fraction emitted up"}
k = 0
for name, rows in res["sweeps"].items():
    rows = np.array(rows); base_r = res["max_range_m"]["rho10"]
    ax.plot(np.arange(len(rows)) + 0.08 * k, rows[:, 1] / base_r, "o-", label=labels[name]); k += 1
ax.set_yscale("log"); ax.set_xlabel("sweep step (see json for values)"); ax.set_ylabel("max range ÷ design B")
ax.set_title("(c) What each knob buys (ρ = 10 %)"); ax.legend(fontsize=8); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("../figures/link_budget.png", dpi=105)

print(json.dumps({k: v for k, v in res.items() if k in ("at_10m_rho10", "max_range_m", "scenarios", "fmcw")}, indent=1, default=float))
for n, rows in res["sweeps"].items():
    print(n, [(round(a, 2), round(b, 2)) for a, b in rows])
