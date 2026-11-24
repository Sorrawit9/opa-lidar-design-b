"""Beam loss from heaters that have not fully settled when the chirp starts (re-check 2026-11-24).

thermal_chip.py resolves the slow substrate field but not the local through-oxide heater response
(10-90 % in 2.5-32 us). Here the 2D step response from heater_thermal2.py (heater_p10_t1_w4_d10.json,
run with the transient flag) is applied to every lateral step of the real scan order: 37 angles,
-19.8..+19.8 deg in 1.1 deg steps, then the jump back to the start. Heater power is proportional to the
wrapped phase (0..2 pi), so each channel lags by (new - old) * (1 - s(t)). Main lobe vs a settled beam
= |mean exp(i * error)|^2, at the chirp start (30 us), mid-chirp, end, and averaged over the 115 us chirp.
writes heater_settle.json
"""
import json

import numpy as np

d = json.load(open("heater_p10_t1_w4_d10.json"))
t, s = np.array(d["step_t_s"]), np.array(d["step_frac"])
S = lambda x: np.interp(x, t, s)

LAM, PITCH, N = 1.55, 1.1, 64
k0 = 2 * np.pi / LAM
n = np.arange(N)
angles = np.radians(np.arange(37) * 1.1 - 19.8)
T_SETTLE, T_CHIRP = 30e-6, 115e-6
rng = np.random.default_rng(1)

out = {"step_fraction": {f"{us}us": float(S(us * 1e-6)) for us in (10, 20, 30, 50, 87.5, 145)}}
res = {"chirp_start": [], "mid_chirp": [], "chirp_end": [], "chirp_average": []}
for trial in range(50):                                   # random calibration offsets per chip
    cal = rng.uniform(0, 2 * np.pi, N)
    ph = [np.mod(cal - k0 * PITCH * np.sin(a) * n, 2 * np.pi) for a in angles]
    seq = list(range(37)) + list(range(37))
    for j in range(1, len(seq)):
        dp = ph[seq[j]] - ph[seq[j - 1]]
        strehl = lambda x: abs(np.exp(1j * dp * (1 - S(x))).mean()) ** 2
        res["chirp_start"].append(strehl(T_SETTLE))
        res["mid_chirp"].append(strehl(T_SETTLE + T_CHIRP / 2))
        res["chirp_end"].append(strehl(T_SETTLE + T_CHIRP))
        res["chirp_average"].append(np.mean([strehl(x) for x in np.linspace(T_SETTLE, T_SETTLE + T_CHIRP, 24)]))
for k, v in res.items():
    v = np.array(v)
    out[k] = dict(mean=float(v.mean()), worst=float(v.min()), p5=float(np.percentile(v, 5)))
    print(f"{k:14s} main lobe vs settled: mean {v.mean():.3f}, worst {v.min():.3f}")
json.dump(out, open("heater_settle.json", "w"), indent=1)
