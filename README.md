# OPA LiDAR ver 2 (design B): 64-channel optical phased array

A 64-channel silicon-photonics optical phased array (OPA) for a short-range indoor robot LiDAR
(vacuum-robot class obstacle sensing). Monostatic FMCW, thermo-optic phase shifters, wavelength
steering in the vertical axis. Designed for the SiEPIC EBeam process (passive Si + TiW heaters).

**Status:** design and simulation only (virtual tapeout). Nothing here has been fabricated or measured.

![Full chip layout](figures/opa64_full.png)

## Headline numbers (simulation)

| item | value |
|---|---|
| channels / emitter pitch / emitter length | 64 / 1.1 µm / 300 µm |
| beam (lateral × vertical) | 1.1° × ~0.3° |
| lateral field of view | ±20°, no grating lobe |
| vertical steering | wavelength, −0.15°/nm, ~8° |
| heaters | TiW, 10 µm pitch, deep-trench isolation, P_π ≈ 16.6 mW, ~1 W total |
| laser | external tunable + EDFA, 100 mW into the chip |
| range at 90 % detection | dark (ρ 10 %): 1.8 m tilted / 1.55 m head-on; light (ρ 50 %): ~4 m |
| frame | 37 × 84 points (4 looks each), 0.45 s |
| die | 2.52 × 1.86 mm, 66 pads |

![System simulation](figures/phase4_system_final.png)

The figure above is the phase-4 system run (its room scan uses the earlier 17 × 37, 0.31 s grid);
the final scan schedule and its room scan are in `figures/scan3d_final.png` and `docs/SPEC.md`.

## Folders

```
docs/      SPEC.md (requirements + every design decision), BOARD.md (control board)
layout/    KLayout script, final GDS, DRC and pin checks
sim/       simulation scripts and their .json results
figures/   plots and layout renders (scripts write their .png here)
pdk/       the subset of the SiEPIC EBeam PDK used here (MIT, see pdk/LICENSE_SiEPIC_EBeam_PDK.md)
```

## Layout (`layout/`)

| file | what |
|---|---|
| `opa64_layout.py` | draws the chip: `klayout_app -zz -r layout/opa64_layout.py` → `layout/opa64.gds` + renders in `figures/` |
| `opa64.gds` | final layout (PDK DRC 0, pin check 268/268) |
| `pin_check.py`, `ebeam_drc_batch.drc` | pin / net and DRC checks |
| `zoom_render.py` | close-up renders of the GDS |

## Simulations (`sim/`)

Run each script from inside `sim/` (`cd sim; python link_budget.py`): it reads and writes its `.json`
there, reads PDK data from `../pdk`, and saves its plot to `../figures`.
The order follows the design phases in [`docs/SPEC.md`](docs/SPEC.md).

| step | scripts |
|---|---|
| link budget | `link_budget.py` |
| emitter array, coupling | `phase2_modes.py`, `phase2_array_cmt.py`, `phase2_lambda.py`, `phase2_mc.py`, `fdtd_kappa.py`, `kappa_supermode.py`, `fdtd_emitter.py` |
| heaters | `heater_thermal2.py` |
| 64-channel system, calibration | `phase4_system_k2.py`, `phase4b_sidelobe_k2.py`, `cal_sweep.py`, `cal_sweep_sl.py` (the non-`k2` versions are earlier runs with a coupling value later found to be wrong) |
| receiver, scan | `receiver_mc.py`, `look_diversity.py`, `scan_rows.py`, `scan3d.py`, `scan3d_final.py` |
| front end, GC band | `frontend_check.py`, `frontend_circuit.py`, `gc_band.py` |
| whole-chip thermal | `thermal_chip.py` |

Python 3 with numpy, scipy and matplotlib. The FDTD scripts (`fdtd_*.py`) need FDTDX (JAX), the mode
solves (`phase2_modes.py`, `kappa_supermode.py`) need the tidy3d mode solver, and the layout scripts run
inside KLayout (`pya`).

## Documents

- [`docs/SPEC.md`](docs/SPEC.md): requirements and every design decision, with the numbers behind it
- [`docs/BOARD.md`](docs/BOARD.md): control board (heater drivers, receiver, laser control)

## Next

Design C (bistatic, on-chip laser and receivers, ≥ 10 m on dark targets) follows from the limits found here.
