"""FDTD check of the coupling coefficient kappa between straight 500 nm Si strips at 1.1 um pitch
(the emitter array of design B), FDTDX, 20 nm grid, SiO2 all round.
Light goes into the centre of 3 guides; mode-overlap detectors on all 3 guides at several distances
give the power exchange curve, which is fitted with coupled-mode theory (kappa1, kappa2 = model ratio).

usage: python -I fdtd_kappa.py <pitch_cells (55 = 1.1 um)> <t_end_fs> <tag>
"""
import json
import sys
import time

import jax
import numpy as np

import fdtdx

PITCH = int(sys.argv[1]); T_END = float(sys.argv[2]) * 1e-15; TAG = sys.argv[3]
DX, LAM = 20e-9, 1.55e-6
PML = 12
EPS_SI, EPS_OX = 3.476**2, 1.444**2
X_SRC, X_REF = PML + 15, PML + 25
ZS = [250, 500, 750, 1000]              # detector distances from X_REF in cells (5, 10, 15, 20 um)
NX = X_REF + ZS[-1] + 20 + PML
WG = 25
PADY = 40
NY = WG + 2 * PITCH + 2 * PADY
YC = NY // 2 - WG // 2
YS = [YC - PITCH, YC, YC + PITCH]
Z0, TSI, PADZ = PML + 40, 11, 40
NZ = Z0 + TSI + PADZ + PML

config = fdtdx.SimulationConfig(grid=fdtdx.UniformGrid(spacing=DX), time=T_END, courant_factor=0.99)
mat_ox, mat_si = (fdtdx.Material(permittivity=e) for e in (EPS_OX, EPS_SI))
vol = fdtdx.SimulationVolume(partial_real_shape=(NX * DX, NY * DX, NZ * DX), material=mat_ox)
objs, cons = [vol], []


def place(o, x0, y0, z0):
    objs.append(o)
    cons.append(o.set_grid_coordinates(axes=(0, 1, 2), sides=("-", "-", "-"), coordinates=(x0, y0, z0)))


for g, y0 in enumerate(YS):
    place(fdtdx.UniformMaterialObject(name=f"wg{g}", partial_grid_shape=(NX, WG, TSI), material=mat_si, placement_order=1), 0, y0, Z0)

WIN = min(70, 2 * PITCH - WG - 10)      # window around one guide, neighbours' silicon stays outside
ZP0, NZP = PML + 2, NZ - 2 * PML - 4


def win_y(y0):
    return y0 + WG // 2 - WIN // 2


src = fdtdx.ModePlaneSource(name="src", partial_grid_shape=(1, WIN, NZP), direction="+", mode_index=0, filter_pol="te",
                            wave_character=fdtdx.WaveCharacter(wavelength=LAM),
                            temporal_profile=fdtdx.SingleFrequencyProfile(num_startup_periods=8))
place(src, X_SRC, win_y(YC), ZP0)
sw = fdtdx.OnOffSwitch(start_time=T_END - 40e-15)
wc = (fdtdx.WaveCharacter(wavelength=LAM),)
dets = [("m_ref", X_REF, YC)]
for z in ZS:
    for g, y0 in enumerate(YS):
        dets.append((f"m{z}_{g}", X_REF + z, y0))
for nm, x, y0 in dets:
    place(fdtdx.ModeOverlapDetector(name=nm, partial_grid_shape=(1, WIN, NZP), direction="+", mode_index=0,
                                    filter_pol="te", wave_characters=wc, switch=sw), x, win_y(y0), ZP0)

bdict, bcons = fdtdx.boundary_objects_from_config(fdtdx.BoundaryConfig.from_uniform_bound(boundary_type="pml", thickness=PML), vol)
objs.extend(bdict.values()); cons.extend(bcons)

key = jax.random.PRNGKey(0)
objects, arrays, params, config, _ = fdtdx.place_objects(object_list=objs, config=config, constraints=cons, key=key)
arrays, objects, _ = fdtdx.apply_params(arrays, objects, params, key)
print(f"grid {NX}x{NY}x{NZ}, pitch {PITCH*DX*1e6:.2f} um, window {WIN*DX*1e6:.2f} um, {config.time_steps_total} steps", flush=True)
t1 = time.time()
_, arrays = fdtdx.run_fdtd(arrays=arrays, objects=objects, config=config, key=key)
jax.block_until_ready(arrays.fields.E)
t2 = time.time()
print(f"run {t2-t1:.0f} s", flush=True)

P = {}
for nm, _, _ in dets:
    a = objects[nm].compute_overlap(arrays.detector_states[nm])
    P[nm] = float(np.abs(np.array(a)[0]) ** 2)
ref = P["m_ref"]
curve = {f"{z*DX*1e6:.0f}": [P[f"m{z}_{g}"] / ref for g in range(3)] for z in ZS}
print(json.dumps(curve, indent=1), flush=True)

# CMT fit: identical guides, nearest + next-nearest coupling, kappa2/kappa1 from the phase-2 model
DEC = np.log(0.0249 / 0.00173) / 0.4
gap1 = PITCH * DX * 1e6 - 0.5
r21 = np.exp(-DEC * PITCH * DX * 1e6)
zs = np.array(ZS) * DX * 1e6
meas = np.array([curve[f"{z:.0f}"] for z in zs])
meas_n = meas / meas.sum(1, keepdims=True)     # normalise out window/overlap loss


def model(k1):
    M = np.array([[0, k1, k1 * r21], [k1, 0, k1], [k1 * r21, k1, 0]])
    w, V = np.linalg.eigh(M)
    out = []
    for z in zs:
        a = V @ (np.exp(1j * w * z) * (V.T @ np.array([0, 1, 0])))
        out.append(np.abs(a) ** 2)
    return np.array(out)


ks = np.linspace(0.002, 0.08, 7801)
err = [np.sum((model(k) - meas_n) ** 2) for k in ks]
k_fit = float(ks[int(np.argmin(err))])
k_model = 0.0249 * np.exp(-DEC * (gap1 - 0.6))
res = dict(tag=TAG, pitch_um=PITCH * DX * 1e6, gap_um=gap1, run_s=t2 - t1, ref=ref, curve=curve,
           total_power=list(meas.sum(1)), kappa_fit_per_um=k_fit, kappa_model_per_um=float(k_model),
           ratio_fit_over_model=k_fit / k_model, fit_rms=float(np.sqrt(min(err) / meas_n.size)),
           model_curve_at_fit=model(k_fit).tolist())
print(json.dumps({k: v for k, v in res.items() if k != "curve"}, indent=1), flush=True)
json.dump(res, open(f"fdtd_kappa_{TAG}.json", "w"), indent=1)
