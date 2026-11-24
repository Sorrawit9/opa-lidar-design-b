"""3D FDTD (FDTDX), 20 nm grid, SOI stack: 2 um BOX on Si substrate, oxide cladding.
Any tooth depth: the partly filled edge cell gets the fill-weighted harmonic-mean permittivity
(TE: Ey is normal to the sidewall). Outer tooth edge cell fill f, inner narrow-section edge cell fill 1-f.
Copied from the chip-1 emitter script (fdtdx_emitter4.py) for the 64-ch 300 um emitter check.

usage: python -I fdtd_emitter.py <tooth_nm_per_side> <nperiods> <t_end_fs> <tag> [substrate 1/0] [period_cells] [pulse 1/0]
"""
import json
import sys
import time

import jax
import numpy as np

import fdtdx

TOOTH = int(sys.argv[1]); NP = int(sys.argv[2]); T_END = float(sys.argv[3]) * 1e-15; TAG = sys.argv[4]
SUB = int(sys.argv[5]) if len(sys.argv) > 5 else 1
PERC = int(sys.argv[6]) if len(sys.argv) > 6 else 34
PULSE = int(sys.argv[7]) if len(sys.argv) > 7 else 0
DX = 20e-9
LAM = 1.55e-6
FULL, FR = TOOTH // 20, (TOOTH % 20) / 20
HALFCELL = FR > 0
PER, HP = PERC, (PERC + 1) // 2
PML = 12
N_SI, N_OX = 3.476, 1.444
EPS_SI, EPS_OX = N_SI**2, N_OX**2
EPS_OUT = 1 / (FR / EPS_SI + (1 - FR) / EPS_OX) if FR else EPS_OX      # tooth outer edge cell
EPS_IN = 1 / ((1 - FR) / EPS_SI + FR / EPS_OX) if FR else EPS_SI      # narrow-section edge cell

X_SRC, X_IN, X_G0 = PML + 20, PML + 38, PML + 60
NG = NP * PER
X_G1 = X_G0 + NG
X_OUT = X_G1 + 30
NX = X_G1 + 50 + PML
NY, Y0, WG = 147, 61, 25
if SUB:
    Z_SUB = PML + 15
    Z0 = Z_SUB + 100  # 2 um BOX
else:
    Z_SUB = 0
    Z0 = PML + 50
TSI = 11
NZ = Z0 + TSI + 55 + PML
Z_TOP, Z_BOT = Z0 + TSI + 30, Z0 - 30

config = fdtdx.SimulationConfig(grid=fdtdx.UniformGrid(spacing=DX), time=T_END, courant_factor=0.99)
mat_ox, mat_si, mat_out, mat_in = (fdtdx.Material(permittivity=e) for e in (EPS_OX, EPS_SI, EPS_OUT, EPS_IN))
vol = fdtdx.SimulationVolume(partial_real_shape=(NX * DX, NY * DX, NZ * DX), material=mat_ox)
objs, cons = [vol], []


def place(o, x0, y0, z0):
    objs.append(o)
    cons.append(o.set_grid_coordinates(axes=(0, 1, 2), sides=("-", "-", "-"), coordinates=(x0, y0, z0)))


def box(name, x0, nx, y0, ny, z0, nz, mat, order):
    place(fdtdx.UniformMaterialObject(name=name, partial_grid_shape=(nx, ny, nz), material=mat,
                                      placement_order=order), x0, y0, z0)


if SUB:
    box("substrate", 0, NX, 0, NY, 0, Z_SUB, mat_si, 1)
box("wg", 0, NX, Y0, WG, Z0, TSI, mat_si, 1)
H = 1 if HALFCELL else 0
box("gclear", X_G0, NG, Y0 - FULL - H, WG + 2 * (FULL + H), Z0, TSI, mat_ox, 2)
if H:  # narrow section: half-filled edge cells
    box("gnarrow_avg", X_G0, NG, Y0 + FULL, WG - 2 * FULL, Z0, TSI, mat_in, 3)
box("gnarrow", X_G0, NG, Y0 + FULL + H, WG - 2 * (FULL + H), Z0, TSI, mat_si, 4)
for p in range(NP):
    if H:
        box(f"tavg{p}", X_G0 + p * PER, HP, Y0 - FULL - 1, WG + 2 * (FULL + 1), Z0, TSI, mat_out, 5)
    box(f"tooth{p}", X_G0 + p * PER, HP, Y0 - FULL, WG + 2 * FULL, Z0, TSI, mat_si, 6)

ZS0 = Z_SUB + 10 if SUB else PML + 2
NZP = NZ - PML - 2 - ZS0
YP0, NYP = PML + 2, NY - 2 * PML - 4
src = fdtdx.ModePlaneSource(name="src", partial_grid_shape=(1, NYP, NZP), direction="+", mode_index=0,
                            filter_pol="te", wave_character=fdtdx.WaveCharacter(wavelength=LAM),
                            temporal_profile=(fdtdx.GaussianPulseProfile(center_wave=fdtdx.WaveCharacter(wavelength=LAM), spectral_width=fdtdx.WaveCharacter(frequency=299792458.0 / LAM / 8)) if PULSE else fdtdx.SingleFrequencyProfile(num_startup_periods=8)))
place(src, X_SRC, YP0, ZS0)
XT0, NXT = X_G0 - 30, NG + 60


def det(cls, name, x0, nx, y0, ny, z0, nz, **kw):
    place(cls(name=name, partial_grid_shape=(nx, ny, nz), plot=False, **kw), x0, y0, z0)


det(fdtdx.PoyntingFluxDetector, "f_in", X_IN, 1, YP0, NYP, ZS0, NZP, direction="+")
det(fdtdx.PoyntingFluxDetector, "f_out", X_OUT, 1, YP0, NYP, ZS0, NZP, direction="+")
det(fdtdx.PoyntingFluxDetector, "f_top", XT0, NXT, YP0, NYP, Z_TOP, 1, direction="+")
det(fdtdx.PoyntingFluxDetector, "f_bot", XT0, NXT, YP0, NYP, Z_BOT, 1, direction="-")
det(fdtdx.PoyntingFluxDetector, "f_ym", XT0, NXT, YP0, 1, Z_BOT, Z_TOP - Z_BOT, direction="-")
det(fdtdx.PoyntingFluxDetector, "f_yp", XT0, NXT, YP0 + NYP - 1, 1, Z_BOT, Z_TOP - Z_BOT, direction="+")
det(fdtdx.PoyntingFluxDetector, "f_back", X_SRC - 8, 1, YP0, NYP, ZS0, NZP, direction="-")
LAMS = (1.50e-6, 1.525e-6, 1.55e-6, 1.575e-6, 1.60e-6) if PULSE else (LAM,)
det(fdtdx.PhasorDetector, "ph_top", XT0, NXT, Y0 - 20, WG + 40, Z_TOP, 1,
    wave_characters=tuple(fdtdx.WaveCharacter(wavelength=l) for l in LAMS), components=("Ey",),
    **({} if PULSE else {"switch": fdtdx.OnOffSwitch(start_time=T_END - 40e-15)}))

XZ = 0
if XZ:  # side-view slice through the waveguide centre
    det(fdtdx.PhasorDetector, "ph_xz", PML + 2, NX - 2 * PML - 4, Y0 + WG // 2, 1, PML + 2, NZ - 2 * PML - 4,
        wave_characters=(fdtdx.WaveCharacter(wavelength=LAM),), components=("Ey",),
        switch=fdtdx.OnOffSwitch(start_time=T_END - 40e-15))

bdict, bcons = fdtdx.boundary_objects_from_config(fdtdx.BoundaryConfig.from_uniform_bound(boundary_type="pml", thickness=PML), vol)
objs.extend(bdict.values()); cons.extend(bcons)

key = jax.random.PRNGKey(0)
t0 = time.time()
objects, arrays, params, config, _ = fdtdx.place_objects(object_list=objs, config=config, constraints=cons, key=key)
arrays, objects, _ = fdtdx.apply_params(arrays, objects, params, key)
nsteps = config.time_steps_total
neff = float(np.real(objects["src"]._neff))
print(f"grid {NX}x{NY}x{NZ}, {nsteps} steps, neff(src) = {neff:.4f}", flush=True)
t1 = time.time()
_, arrays = fdtdx.run_fdtd(arrays=arrays, objects=objects, config=config, key=key)
jax.block_until_ready(arrays.fields.E)
t2 = time.time()
print(f"setup {t1-t0:.0f} s, run {t2-t1:.0f} s ({(t2-t1)/nsteps*1e3:.0f} ms/step)", flush=True)

dt = config.time_step_duration
navg = int(round(10 * LAM / 299792458.0 / dt))
fl = {k: np.array(arrays.detector_states[k]["poynting_flux"][:, 0]) for k in ("f_in", "f_out", "f_top", "f_bot", "f_ym", "f_yp", "f_back")}
m = {k: float(np.mean(v[-navg:])) for k, v in fl.items()}
mp = {k: float(np.mean(v[-2 * navg:-navg])) for k, v in fl.items()}
L = NG * DX * 1e6
pin, pout, pup, pdn = m["f_in"], m["f_out"], m["f_top"], m["f_bot"]
alpha = -np.log(pout / pin) / L

phall = np.array(arrays.detector_states["ph_top"]["phasor"][0, :, 0])
ths = []
for il, lw in enumerate(LAMS):
    ln = phall[il, 30:30 + NG, :, 0].sum(1)
    pu = np.unwrap(np.angle(ln)); xx = np.arange(NG) * DX
    sl = np.polyfit(xx[40:-40], pu[40:-40], 1)[0]
    ths.append(float(np.degrees(np.arcsin(abs(sl) / (2 * np.pi / lw)))))
print("theta vs lambda (phase slope):", [f"{l*1e9:.0f} nm: {t:.2f} deg" for l, t in zip(LAMS, ths)], flush=True)
ph = phall[LAMS.index(LAM)]
line = ph[30:30 + NG, :, 0].sum(1)
nfft = 1 << 16
spec = np.abs(np.fft.fft(line * np.hanning(len(line)), nfft))
kx = np.fft.fftfreq(nfft, d=DX) * 2 * np.pi
k0 = 2 * np.pi / LAM
theta = float(np.degrees(np.arcsin(kx[np.argmax(np.where(np.abs(kx) < k0, spec, 0))] / k0)))

res = dict(tag=TAG, grid_nm=20, substrate=bool(SUB), tooth_nm_per_side=TOOTH, period_nm=PER * 20, nperiods=NP,
           grating_len_um=L, steps=nsteps, run_s=t2 - t1, neff_src=neff,
           steady_check={k: (m[k] - mp[k]) / (abs(m[k]) + 1e-30) for k in m},
           T_through=pout / pin, up_frac_of_input=pup / pin, down_frac_of_input=pdn / pin,
           up_share_of_emitted=pup / (pin - pout), alpha_dB_per_um=10 * alpha / np.log(10),
           L90_um=np.log(10) / alpha if alpha > 0 else None, theta_deg_air=theta, theta_phase_vs_lambda=dict(zip([f"{l*1e9:.0f}" for l in LAMS], ths)), period_cells=PER, pulse=bool(PULSE),
           side_frac_of_input=(m["f_ym"] + m["f_yp"]) / pin, back_frac_of_input=m["f_back"] / pin)
print(json.dumps(res, indent=1), flush=True)
json.dump(res, open(f"fdtd_emitter_{TAG}.json", "w"), indent=1)
extra = {}
if XZ:
    extra["Exz"] = np.array(arrays.detector_states["ph_xz"]["phasor"][0, 0, 0])[:, 0, :]
    extra["geom"] = np.array([PML + 2, PML + 2, X_G0, X_G1, Z_SUB, Z0, TSI, Z_TOP, Z_BOT])
np.savez(f"fdtd_emitter_{TAG}.npz", Ey=ph, **fl, **extra)
