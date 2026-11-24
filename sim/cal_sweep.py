"""Wavelength-sweep calibration check (review item 4).

Channel lengths are not equal: the Y tree and heater bank are identical for all channels, the fan-in
S-bends (height up to +-280 um over 350 um) add up to 112.5 um. Each channel's phase therefore moves with
wavelength by up to 1.2 rad/nm, and phases are only measured modulo 2 pi.

Chip model per channel i (weakly coupled array, so channels are independent):
  phi_i(lam) = 2 pi / lam * [ n_eff(lam) * (1 + b) * (L0 + dL_i) + dn/dw(lam) * dw_i * L_TOT ] + c_i
  b: wafer-wide index bias (1 % sigma), dw_i: path-averaged width error (0.2 nm sigma),
  c_i: random constant phase. n_eff and dn/dw at 1530/1550/1570 nm from phase2_modes.json (quadratic).
Calibration measurements return the best heater phase with 0.15 rad noise (12-step cosine fit, ~97 %).

Methods for the heater phase h_i(lam) at an uncalibrated row wavelength:
  A  per-row: calibrate at every row wavelength (reference; 28 x more camera time)
  B1 two far wavelengths (1524/1576 nm), slope from the wrapped difference (board plan as written)
  B2 two close wavelengths (1549/1551 nm), wrap is unambiguous, slope extrapolated to +-26 nm
  B3 two far wavelengths + design prior: slope predicted from the layout dL_i and nominal n_g, only the
     small residual is taken from the wrapped measurement
  B4 as B3 plus a third wavelength (1550) for a quadratic term
All slope methods remove the common-mode phase before unwrapping (a large common term from the full
2.6 mm path otherwise wraps differently on different channels).
Metric: main-lobe power vs a perfect array, and side-lobe level inside +-25 deg, for lateral 0/10/20 deg.
writes cal_sweep.json / cal_sweep.png
"""
import json

import numpy as np

N, D, HP, FAN = 64, 1.1, 10.0, 349.5
L0, L_TOT = 2500.0, 2500.0
SIG_B, SIG_W, SIG_M = 0.01, 0.0002, 0.15
LAM0 = 1.55
rng = np.random.default_rng(11)

# fan-in S-bend lengths
h = (D - HP) * (np.arange(N) - (N - 1) / 2)
t = np.linspace(0, 1, 20001)
dL = np.array([np.trapezoid(np.sqrt(1 + (x * np.pi / 2 * np.sin(np.pi * t) / FAN) ** 2), t) * FAN for x in h])
dL -= dL.min()

m = json.load(open("phase2_modes.json"))
LAMS = np.array(m["lams"])
n500 = np.array(m["single"]["0.500"]["n"])
dndw = (np.array(m["single"]["0.525"]["n"]) - np.array(m["single"]["0.475"]["n"])) / 0.05   # per um
pn = np.polyfit(LAMS - LAM0, n500, 2); pw = np.polyfit(LAMS - LAM0, dndw, 2)
neff = lambda l: np.polyval(pn, l - LAM0)
dnw = lambda l: np.polyval(pw, l - LAM0)
ng0 = neff(LAM0) - LAM0 * np.polyval(np.polyder(pn), 0)
Y = D * (np.arange(N) - (N - 1) / 2)
wrap = lambda x: (x + np.pi) % (2 * np.pi) - np.pi


def wrap_rel(x):
    """wrap after removing the common-mode phase (circular mean): only relative phases steer the beam"""
    return wrap(x - np.angle(np.mean(np.exp(1j * x))))


def chip():
    return dict(b=rng.normal(0, SIG_B), dw=rng.normal(0, SIG_W, N), c=rng.uniform(0, 2 * np.pi, N))


def phi(ch, lam):
    return 2 * np.pi / lam * (neff(lam) * (1 + ch["b"]) * (L0 + dL) + dnw(lam) * ch["dw"] * L_TOT) + ch["c"]


def target(lam, psi):
    return -2 * np.pi / lam * Y * np.sin(np.radians(psi))


def measure(ch, lam, psi):
    """best heater phase from the camera calibration (mod 2 pi, with noise)"""
    return wrap(target(lam, psi) - phi(ch, lam) + rng.normal(0, SIG_M, N))


def design_slope(psi):
    # d/dlam of (target - phi) from the layout alone: nominal n_g, no bias, no width error (per um)
    dphi = -2 * np.pi * ng0 * (L0 + dL) / LAM0**2
    dtar = 2 * np.pi / LAM0**2 * Y * np.sin(np.radians(psi))
    return dtar - dphi


def heater(method, ch, lam, psi, cache):
    if method == "A":
        return measure(ch, lam, psi)
    if method in ("B1", "B2", "B3", "B4"):
        if method == "B2":
            l1, l2 = 1.549, 1.551
        else:
            l1, l2 = 1.524, 1.576
        key = (method, psi)
        if key not in cache:
            h1, h2 = measure(ch, l1, psi), measure(ch, l2, psi)
            if method in ("B1", "B2"):
                s = wrap_rel(h2 - h1) / (l2 - l1)
                cache[key] = (h1, l1, s, 0.0)
            else:
                sd = design_slope(psi)
                s = sd + wrap_rel(h2 - h1 - sd * (l2 - l1)) / (l2 - l1)
                q = 0.0
                if method == "B4":
                    hm = measure(ch, LAM0, psi)
                    pred = h1 + s * (LAM0 - l1)
                    q = wrap_rel(hm - pred) / ((LAM0 - l1) * (LAM0 - l2))
                cache[key] = (h1, l1, s, q)
        h1, l1_, s, q = cache[key]
        return h1 + s * (lam - l1_) + q * (lam - l1_) * (lam - l2)


u = np.linspace(-np.sin(np.radians(25)), np.sin(np.radians(25)), 1601)


def metrics(ch, hh, lam, psi):
    e = phi(ch, lam) + hh
    u0 = np.sin(np.radians(psi))
    AF = np.abs(np.exp(1j * (e[None, :] + 2 * np.pi / lam * np.outer(u, Y)))).sum(1) if False else \
        np.abs((np.exp(1j * (e[None, :] + 2 * np.pi / lam * np.outer(u, Y)))).sum(1)) ** 2
    i0 = int(np.argmin(np.abs(u - u0)))
    i0 = max(i0 - 8, 0) + int(np.argmax(AF[max(i0 - 8, 0):i0 + 9]))     # start the null search at the real peak
    pk = AF[i0] / N**2
    l, r = i0, i0
    while l > 0 and AF[l - 1] < AF[l]: l -= 1
    while r < len(u) - 1 and AF[r + 1] < AF[r]: r += 1
    side = np.ones(len(u), bool); side[l:r + 1] = False
    return pk, 10 * np.log10(AF[i0] / AF[side].max())


LAMG = np.arange(1.524, 1.5761, 0.002)
METH = ["A", "B1", "B2", "B3", "B4"]
NCHIP = 8
out = {mth: {"peak": np.zeros((NCHIP, 3, len(LAMG))), "sl": np.zeros((NCHIP, 3, len(LAMG)))} for mth in METH}
for k in range(NCHIP):
    ch = chip(); cache = {}
    for ip, psi in enumerate((0, 10, 20)):
        for il, lam in enumerate(LAMG):
            for mth in METH:
                pk, sl = metrics(ch, heater(mth, ch, lam, psi, cache), lam, psi)
                out[mth]["peak"][k, ip, il] = pk; out[mth]["sl"][k, ip, il] = sl
res = dict(dL_max_um=float(dL.max()), ng0=float(ng0), unwrap_limit_nm=float(LAM0**2 / (2 * ng0 * dL.max()) * 1e3), methods={})
for mth in METH:
    P, S = out[mth]["peak"], out[mth]["sl"]
    res["methods"][mth] = dict(peak_mean=float(P.mean()), peak_min=float(P.min()), peak_edge_mean=float(P[:, :, [0, -1]].mean()),
                               sl_mean_db=float(S.mean()), sl_worst_db=float(S.min()), peak_vs_lam=P.mean((0, 1)).tolist())
    print(f"{mth}: peak mean {100*P.mean():5.1f} %  min {100*P.min():5.1f} %  at band edges {100*P[:, :, [0, -1]].mean():5.1f} %  "
          f"side lobes mean {S.mean():5.1f} dB worst {S.min():5.1f} dB", flush=True)
json.dump(res, open("cal_sweep.json", "w"), indent=1)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
lab = {"A": "A: calibrate every row (28× camera time)", "B1": "B1: 2 far λ, wrapped slope (board plan as written)",
       "B2": "B2: 2 close λ (2 nm), slope extrapolated", "B3": "B3: 2 far λ + layout slope prior", "B4": "B4: B3 + third λ (quadratic)"}
fig, ax = plt.subplots(1, 2, figsize=(14, 4.6))
for mth, c in zip(METH, ["k", "tab:red", "tab:orange", "tab:blue", "tab:green"]):
    ax[0].plot(LAMG * 1e3, 100 * out[mth]["peak"].mean((0, 1)), c, lw=2, label=lab[mth])
    ax[1].plot(LAMG * 1e3, out[mth]["sl"].mean((0, 1)), c, lw=2)
ax[0].set_ylabel("main-lobe power vs perfect array (%)"); ax[1].set_ylabel("side-lobe suppression (dB)")
for a in ax:
    a.set_xlabel("wavelength (nm) = vertical row"); a.grid(alpha=0.3)
ax[0].legend(fontsize=8); ax[0].set_ylim(0, 105)
fig.suptitle(f"Calibration over the wavelength sweep: channel length spread {dL.max():.0f} µm → up to 1.2 rad/nm (8 chips, steer 0/10/20°)")
fig.tight_layout(); fig.savefig("../figures/cal_sweep.png", dpi=100)
