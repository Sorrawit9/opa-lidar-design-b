"""Receiver front end and laser requirements (board level).

1. Signal and internal-reflection levels at the balanced photodiodes, ADC dynamic range.
2. Chirp requirements: beat frequencies, linearity, linewidth.
3. Scan schedule that a real tunable laser can follow: the 0.9 nm look steps every 145 us of the
   first plan need a 112 GHz jump in < 30 us (no modulator reaches that; ITLA-class lasers need ms).
   Alternative: hold one wavelength for a whole lateral sweep (37 points), step the laser between sweeps,
   and build each output row from 4 consecutive wavelength steps (sliding window).
writes frontend_check.json
"""
import contextlib
import importlib.util
import io
import json

import numpy as np

spec = importlib.util.spec_from_file_location("lb", "link_budget.py"); lb = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(lb)
ETA = json.load(open("phase4_system_final.json"))["scan"]["eta"]
LB = dict(lb.BASE); LB.update(couple_db=-3.5, L_emit=300e-6, P_laser=100e-3, d=1.1e-6, up_frac=0.285, lo_tap=0.05, T_dwell=115e-6)
db = lambda x: 10 ** (x / 10)
res = {}

# ---- 1. levels ----
b = lb.budget(LB, 1.0, 0.1)
P_lo = b["P_lo_pd"]
P_chip = LB["P_laser"] * db(LB["couple_db"])
P_tree_in = P_chip * (1 - LB["lo_tap"]) * db(LB["txrx_coupler_db"])        # into the Y tree
refl = {"emitter terminators (7 % reaches them, -30 dB)": 0.07 * db(-30) * db(-2 * 1.14),
        # each stage reflects -30 dB; the reflected fields come back with random phases, so every Y junction
        # on the way back passes on average half: stage s returns -30 dB * 0.5^s
        "Y-branch tree (6 stages, -30 dB each, incoherent return)": sum(db(-30) * 0.5**s for s in range(1, 7)),
        "fan-in bends / emitter start (-40 dB)": db(-40)}
P_ref_tree = P_tree_in * sum(refl.values())                               # back at bdc1 right port
P_ref_pd = P_ref_tree * db(LB["txrx_coupler_db"]) * db(LB["couple_db"])  # through bdc1 to RX, mixer, out GC
lev = {}
for R, rho in ((0.2, 0.5), (1.0, 0.1), (1.8, 0.1), (4.0, 0.5)):
    bb = lb.budget(LB, R, rho)
    lev[f"{R} m rho {rho}"] = bb["P_sig"] * ETA**2
res["levels_W"] = dict(LO_at_PD=P_lo, internal_reflection_at_PD=P_ref_pd, signals=lev)
i_lo = P_lo                                             # A at 1 A/W
i_beat = {k: 2 * np.sqrt(v * P_lo) for k, v in lev.items()}
i_ref = 2 * np.sqrt(P_ref_pd * P_lo)
print(f"LO at PD {P_lo*1e3:.2f} mW, internal reflections at PD {P_ref_pd*1e9:.1f} nW (beat {i_ref*1e6:.2f} uA, at < 15 cm -> bin 0)")
for k, v in i_beat.items():
    print(f"  target {k}: P_sig {lev[k]*1e12:.2f} pW, beat amplitude {v*1e9:.1f} nA")
dyn = 20 * np.log10(max(i_beat.values()) / min(i_beat.values()))
shot = np.sqrt(2 * 1.602e-19 * P_lo * 5e6)               # rms shot noise in 5 MHz
print(f"  signal dynamic range {dyn:.0f} dB; LO shot noise {shot*1e9:.0f} nA rms in 5 MHz -> TIA/ADC must keep shot noise above quantisation:")
for bits in (12, 14):
    fs_i = 1.5 * (max(i_beat.values()) + 4 * shot)      # full scale after the high-pass removes the near-DC reflection beat
    q = fs_i * 2 / 2**bits / np.sqrt(12)
    print(f"    {bits}-bit, full scale +-{fs_i*1e6:.1f} uA: quantisation {q*1e9:.1f} nA rms ({'OK' if q < shot / 3 else 'too coarse'})")
# high-pass needed: reflection beat sits at f = slope * tau_internal (tau ~ 50 ps of chip path) -> < 1 kHz
f_ref = 1e9 / 115e-6 * 50e-12
for order, fc in ((2, 5e3), (4, 5e3)):
    att_ref = 20 * order * np.log10(f_ref / fc); att_near = 10 * np.log10(1 / (1 + (fc / 11.6e3) ** (2 * order)))
    print(f"  HPF order {order} at {fc/1e3:.0f} kHz: reflection beat ({f_ref:.0f} Hz) {att_ref:.0f} dB, 0.2 m target (11.6 kHz) {att_near:.1f} dB; "
          f"reflection after HPF {20*np.log10(i_ref/min(i_beat.values()))+att_ref:+.0f} dB vs weakest target")
res["reflection_beat_Hz"] = f_ref
res["dynamic_range_db"] = dyn; res["shot_noise_nA_rms_5MHz"] = shot * 1e9

# ---- 2. chirp ----
B, Tc = 1e9, 115e-6
slope = B / Tc
c = 3e8
rows = []
for R in (0.2, 2.0, 6.0, 20.0):
    tau = 2 * R / c
    rows.append((R, slope * tau, 1 / Tc / (slope * tau)))
res["chirp"] = dict(slope_Hz_per_s=slope, bin_Hz=1 / Tc,
                    beat=[dict(R=R, f_beat_kHz=f / 1e3, max_slope_nonlinearity=nl) for R, f, nl in rows],
                    coherence_time_ns_at_2MHz=1 / (np.pi * 2e6) * 1e9)
print(f"chirp slope {slope:.2e} Hz/s, bin {1/Tc/1e3:.1f} kHz = 15 cm")
for R, f, nl in rows:
    print(f"  {R:5.1f} m: beat {f/1e3:7.1f} kHz; slope may wander by < {100*nl:.0f} % before the peak spreads over 2 bins")
print(f"  2 MHz linewidth -> coherence time {1/(np.pi*2e6)*1e9:.0f} ns vs round trip 40 ns at 6 m: OK")

# ---- 3. scan schedule ----
DT_POINT = 30e-6 + 115e-6                      # heater settle + one chirp
NLAT = 37
STEP_DEG = 0.1                                 # wavelength step between lateral sweeps
STEP_NM = STEP_DEG / 0.151
FOV_V = 8.1
nsteps = int(round(FOV_V / STEP_DEG)) + 3      # +3 so the outer rows also get 4 looks
sched = {}
for name, t_switch in (("fast laser (SG-DBR / VCSEL, < 10 us)", 10e-6), ("ITLA fine-tune (~1 ms)", 1e-3), ("ITLA channel change (~20 ms)", 20e-3)):
    frame = nsteps * (NLAT * DT_POINT + t_switch)
    sched[name] = frame
    print(f"  {name}: frame {frame:.2f} s")
res["schedule"] = dict(step_nm=STEP_NM, step_deg=STEP_DEG, steps_per_frame=nsteps, time_per_lateral_sweep_ms=NLAT * DT_POINT * 1e3,
                       frame_s=sched, looks_per_output_point=4, look_span_deg=3 * STEP_DEG, look_spacing_nm=STEP_NM)
print(f"sliding-window schedule: laser holds each wavelength for {NLAT*DT_POINT*1e3:.1f} ms (37 lateral points), steps {STEP_NM:.2f} nm; "
      f"output rows every 0.1 deg, each from 4 consecutive steps (span 0.3 deg)")
json.dump(res, open("frontend_check.json", "w"), indent=1, default=float)
