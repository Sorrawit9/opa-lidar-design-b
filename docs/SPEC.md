# 64-channel OPA LiDAR: two-step spec

Decided 2026-11-12 after the phase-1 link budget (`link_budget.py`). Coherent monostatic FMCW receive
scales with λ² / beam solid angle, so a ~1° beam on a small chip is short-range by nature.
The design is split into two targets that share one architecture.

## Step B: EBeam (passive Si + TiW heaters), external laser and photodiodes

The first column is the target set on 2026-11-12; the second is what the final design reaches (sections below, re-checked 2026-11-24).

| item | target | final design |
|---|---|---|
| use case | indoor robot (vacuum-class) obstacle LiDAR | same |
| range, 90 % detection | 0.2–3 m on dark targets (ρ 10 %), up to ~6 m on light targets (ρ 50 %) | dark: 1.79 m tilted / 1.55 m head-on (central rows; edge rows × 0.73–0.86); light: ~4.0 m |
| lateral field of view | ±20°, no grating lobe inside it | ±20°, no grating lobe down to 1517 nm (pitch limit 1.13 µm) |
| lateral beam | ~1.1° (64 ch, pitch ≈ 1.1 µm) | 1.1° FWHM; **uniform 0.50 µm emitters** (alternating widths dropped, see the coupling check) |
| vertical steering | by wavelength, −0.15°/nm, ~8° inside the coupler band | −0.151°/nm, 84 steps of 0.66 nm (8.4°), band centred on each chip's GC peak |
| vertical beam | ~0.3° | 0.28° (300 µm emitters, period 691 nm, teeth ±25 nm per side) |
| points / frame | 37 lateral × 28 vertical | 37 lateral × 84 steps (0.1°, each output point = 4 looks), 145 µs per point, **0.45 s per frame** (sliding-window schedule) |
| laser | tunable, linewidth ≤ 2 MHz, chirp 1 GHz (15 cm range resolution) | **100 mW into the chip** (tunable laser + EDFA), RIN ≤ −145 dB/Hz, fast-switching (SG-DBR class) for 0.45 s |
| receive | same OPA (monostatic), 2×2 TX/RX coupler, LO tap, off-chip balanced PD | LO tap **~5 %** (0.2 µm gap), auto-balanced receiver (≥ 30 dB rejection) |
| phase shifters | TiW heaters with deep-trench isolation, goal ≤ 1 W total | P_π ≈ 16.6 mW (trench covers 61 % of the heater); **1.04 W average**, slightly over the goal; TEC pumps ~1.05 W |
| electrical | 64 heaters + GND, one pad each | die 2.52 × 1.86 mm, 66 pads (two staggered rows, 80 µm pitch) |
| board ADC | ≥ 5 MS/s (beat ≤ 1.3 MHz at 20 m) | ≥ 5 MS/s, 12 bit after a 4th-order 5 kHz high-pass |

## Step C: virtual stage 3–4 (Ge PD, TIA, InP laser; open tools)

| item | target |
|---|---|
| use case | indoor / warehouse robot LiDAR |
| range | ≥ 10 m on dark targets, ~30 m on light targets |
| changes vs B | edge coupler (−1.5 dB), upward-biased emitter (≥ 70 % up), 50 mW on-chip laser, Ge balanced PD + TIA on chip, CMOS heater driver |

## Phase gates

1. Link budget: done. B as originally planned (200 µm emitters, 10 mW) gave 0.26 m, so B now uses 1 mm emitters, 20 mW, 500 µs dwell.
2. Alternating-width emitters at d ≈ 1.1 µm: crosstalk over 1 mm ≤ ~1 %, both widths aimed at the same angle and staying together over wavelength.
3. Heater + trench: P_π and response time.
4. 64-ch system sim: beam, calibration, Monte Carlo, simulated room scan.
5. Layout (N as a parameter), DRC, pin and DFT checks.
6. Board design.

## Decisions so far (autonomous run, 2026-11-12)

### Phase 2: emitter array (`phase2_*.py`, `phase2_summary.png`)
- Coupling between identical 500 nm strips at 1.1 µm pitch is strong (coupling length ~63 µm), so 1 mm emitters are deep in the coupled regime.
- Alternating widths (0.45/0.55, 0.40/0.60, 3- and 4-width patterns) suppress coupling at 1550 nm, but each width has a different group index (4.25 vs 3.93), so the sub-arrays drift apart in angle when the wavelength is tuned (−0.153 vs −0.141 °/nm). Worst-case over ±20 nm they lose to a uniform array.
- Chosen: **uniform 0.50 µm emitters, pitch 1.1 µm, 1 mm long**, period ≈ 0.678 µm, sidewall teeth ≈ ±13 nm (L90 ≈ 1 mm). Calibration absorbs the coupling (calibrated peak ≈ 47 % of an ideal uncoupled aperture with 1 nm guide-to-guide width noise, flat over ±20 nm).
- Side effect to handle in software: in a coupled uniform array the vertical angle depends slightly on the lateral steering angle (array band ±2κ → up to about ±0.7°), so the wavelength lookup table is per lateral angle.
- Range impact: range ∝ √(peak × length) → about 0.69 × the link-budget value: **~2 m on dark targets, ~4.5 m on light targets** (EBeam case, 20 mW, 500 µs/point).
- Model limits: coupling coefficients extrapolated from two anchors (mode solver at 0.6 µm gap, 3D FDTD at 1.0 µm gap); 3 neighbours; no radiation-mode coupling. A short multi-guide FDTD check is still on the list.

### Phase 3: heaters (`heater_thermal2.py`)
| pitch | trench | P_π | crosstalk to neighbour | 10–90 % |
|---|---|---|---|---|
| 20 µm | no | 23.2 mW | 4.2 % | 1.8–26 µs |
| 10 µm | no | 23.2 mW | 12.2 % | – |
| **10 µm** | **4 µm wide, 10 µm into Si** | **14.0 mW** | **3.3 %** | **2.5–32 µs** |
| 10 µm | 5 µm wide | 11.9 mW | 2.9 % | – (only 0.5 µm from the heater edge: too tight) |
- Chosen: **10 µm heater pitch with 4 µm deep trenches between heaters** (1 µm clearance to the heater edge; ANT rule: trench ≥ 20 µm from M2, so contacts and M2 routing must stay clear).
- 64 heaters: average ≈ 0.9 W (uniform random phases → mean P_π each), max ≈ 1.8 W. Bank width 640 µm.

### Phase 4: 64-channel system (`phase4_system.py`, `phase4b_sidelobe.py`, `phase4_system.png`)
- First run with 1 mm emitters: calibration reaches ~96–97 % of the best possible in 2–3 rounds, but at 20° steering a **mirror lobe at −20° is only −5 dB** (coupled uniform array: the array modes at ±k radiate at the same vertical angle). Peak-only calibration can't remove it; a side-lobe-aware calibration can, but only at 7–10 % of the peak.
- **500 µm emitters give the same range** (received power ∝ L × η²: 0.5 × 0.67² ≈ 1.0 × 0.47²) with side lobes at 12.7–13.3 dB from peak-only calibration and no mirror lobe. A gentle side-lobe-aware calibration reaches ≥ 15 dB while keeping 91–95 % of the peak. → **emitters changed to 500 µm, teeth ±19 nm.**
- Speckle and η² (efficiency counts on transmit and receive) cut the single-look range to ~0.5 m (dark). Fixes that need no new process: **100 mW laser (EDFA)** (only ~2 mW leaves the chip in the main lobe) and **4 speckle looks per point** (same 500 µs dwell).
- Final: array efficiency 74 % (calibrated, 1 nm width noise); 90 % detection range **2.4 m (ρ 10 %), 4.1 m (ρ 30 %), 5.3 m (ρ 50 %)**; 50 %: 3.5 / 6.0 / 7.7 m. Simulated room scan: 627 of 629 points detected, frame 0.31 s.

### Phase 5: layout (`opa64_layout.py` → `opa64.gds`)
- Die 4.29 × 1.70 mm (several EBeam blocks), 66 pads, 5 GCs (laser in, two balanced outputs at 127 µm pitch, loopback).
- Front end: 10 % LO tap (drawn directional coupler, 0.4 µm gap, 3.4 µm), TX/RX and mixer from PDK `ebeam_bdc_te1550`; the balanced outputs are swapped between GCs so the routes do not cross.
- 6-stage Y tree to 10 µm pitch; 64 heaters 300 µm long in a staircase (20 µm step) so every signal wire leaves without crossing another heater (one routing metal, M2 on M1 = contact); solid-bar ground bus; deep trenches inset 48 µm from heater ends (DT ≥ 20 µm from contacts up to two rows away) → trench covers ~61 % of each heater → P_π ≈ 16.6 mW.
- Channel lengths are not equalised (64-ch delay loops would not fit); per-channel phase-vs-wavelength slope is calibrated instead, chip on a TEC.
- Checks: PDK DRC 0, pin check 268/268 with 0 errors, own checks 0 (M2/M1/DT/Si, no metal over emitters, no M2 on another heater's M1), DFT pass.

### Phase 6: board (`BOARD.md`)

### Coupling check (2026-11-12, `fdtd_kappa.py`, `kappa_supermode.py`, `*_k2.py`)
- **The phase-2 coupling anchor was wrong by 19×.** 3-guide FDTD (500 nm strips, 1.1 µm pitch, 20 µm, power exchange grows as z²) gives κ = 0.00133 /µm; even/odd supermodes solved separately with a symmetry plane give 0.00132 /µm (10 and 20 nm grids agree). Coupling length ≈ 1.2 mm, not 63 µm. The old 0.0249 came from a mode mix-up in the unsymmetrised pair solve; the old 1.0 µm-gap anchor (0.00173) was grating scatter picked up by the neighbour detector, not coupling.
- Corrected model: κ(g) = 0.00132 · exp(−8.52 (g − 0.6)) /µm (gap 0.2 µm → Lc 38 µm, matches common SOI coupler data). Next-nearest coupling is negligible.
- Consequences: the array is weakly coupled. **No mirror lobe** at any length (peak-only calibration already gives the 13 dB uniform-aperture side lobes; side-lobe-aware calibration reaches 19–25 dB). Uniform widths remain the right choice (alternating widths are not needed at all).
- New limit: without strong coupling nothing averages guide-to-guide width noise, so each guide radiates at a slightly different vertical angle (1 nm → 0.065°), which calibration cannot fix. The result now depends on the local width mismatch σ_w:

| emitter L | σ_w | array eff | 90 % detection range ρ 10/30/50 % |
|---|---|---|---|
| 1000 µm | 1 nm | 31 % | 1.4 / 2.4 / 3.1 m |
| 500 µm (as laid out) | 0.5 nm | 78 % | 2.5 / 4.4 / 5.7 m |
| 500 µm (as laid out) | 1 nm | 54 % | 1.7 / 3.0 / 3.9 m |
| 500 µm (as laid out) | 2 nm | 29 % | 0.9 / 1.6 / 2.1 m |
| 300 µm | 0.5 nm | 91 % | 2.3 / 3.9 / 5.1 m |
| 300 µm | 1 nm | 73 % | 1.8 / 3.1 / 4.1 m |

- The phase-4 numbers above (2.4 / 4.1 / 5.3 m) are superseded. 300 µm emitters are more tolerant of width noise for about the same range.

### Emitters changed to 300 µm (2026-11-12)
- Teeth ±25 nm (loss ∝ δ²: 19 nm · √(500/300)). First period guess 687 nm was interpolated; the FDTD check below moved it to **691 nm**.
- Layout regenerated (`opa64_layout.py`; the 500 µm version is kept as `opa64_layout_L500.py` / `opa64_L500.gds`). Emitters now end at x ≈ 2411 µm; die unchanged 4.29 × 1.70 mm (set by the pad rows). Own checks 0, PDK DRC 0, pin check 268/268 with 0 errors, DFT pass.
- **Final system numbers** (`phase4_system_k2.py` → `phase4_system_final.png/json`, 1 nm width noise): array efficiency 73 %, beam 1.1° × ~0.3°, side lobes 13–14 dB from peak-only calibration (22–25 dB with side-lobe-aware calibration), 90 % detection range **1.8 m (ρ 10 %), 3.1 m (ρ 30 %), 4.1 m (ρ 50 %)**; 50 %: 2.6 / 4.6 / 5.9 m. Simulated room scan 584 of 629 points, frame 0.31 s.

### Open items
- Local width mismatch between neighbouring emitters on EBeam (range is 2.3 m at 0.5 nm, 1.8 m at 1 nm on dark targets).
- TiW sheet resistance and the deep-trench depth from ANT.
- Laser chirp source (IQ/SSB modulator or similar), now also stepping 4 looks 0.9 nm apart per point.
- Eye safety: first estimate done (below); confirm the Class 1 AEL value from the IEC 60825-1 table.
- LO tap: fixed (see 'LO tap fixed'); measure on the loopback-style test if the chip is ever made.

### Emitter FDTD check (`fdtd_emitter.py`, SOI stack with substrate, 20 nm grid, 12 periods)
| period | L90 | angle (phase slope) | up / down / sideways (of input) | up share of emitted |
|---|---|---|---|---|
| 680 nm | 269 µm | 7.75° | 2.2 / 2.4 / 2.9 % | 33 % |
| 700 nm | 260 µm | 11.71° | 2.1 / 2.2 / 2.8 % | 29 % |
- 0.198°/nm of period → **691 nm for 10°** (687 nm would have given 9.1°). Layout updated to 691 nm: own checks 0, PDK DRC 0, pin check 268/268, DFT pass.
- L90 ≈ 265 µm: 93 % of the light leaves within the 300 µm emitter. Upward fraction used in the budget: 0.31 × 0.93 ≈ 0.285 (was 0.306 borrowed from the 200 µm chip-1 emitter); about 40 % of the emitted light goes sideways in-plane.

### Receiver Monte Carlo (`receiver_mc.py`, review item 1)
The phase-4 detection rule (mean SNR of the full 500 µs ≥ 13 dB, 4 independent speckle looks) is replaced by the receiver the board runs: 460 µs of listening split into K chirps, K FFT power spectra summed, threshold for 10⁻³ false points per scanned point (100 range bins), speckle power correlation r between looks.

90 % detection range with up fraction 0.285 (`receiver_mc_fdtd300.json`):
| target | K = 1 | K = 4, r = 0 | K = 4, r = 0.5 | K = 4, r = 1 |
|---|---|---|---|---|
| ρ 10 % | 1.07 m | **1.77 m** | 1.59 m | **0.89 m** |
| ρ 30 % | 1.84 m | 3.05 m | 2.77 m | 1.60 m |
| ρ 50 % | 2.37 m | 3.95 m | 3.56 m | 2.01 m |
- 4 looks only help when speckle decorrelates between looks; with identical speckle they lose ~17 % range to a single chirp (non-coherent sum needs a higher total SNR).
- Decorrelation needs depth spread inside the spot (3.5 × 0.9 cm at 1.8 m) and a look-to-look frequency step: surfaces tilted ≥ 30° reach r ≈ 0 at **10–30 GHz** spacing; 1 GHz spacing gives r ≈ 0.9–1. Surfaces facing the beam head-on (< ~10°) stay correlated at any spacing.
- Decision: keep 4 looks, spaced **30 GHz (0.24 nm)** apart (vertical shift 0.036°, 12 % of the beam). Head-on dark targets are the weak case (~0.9 m). Further diversity needs spatial (sub-beam lateral dither) or polarisation looks.
- False-alarm sensitivity (ρ 10 %, K = 4, r = 0): 1.93 m at 10⁻² per point, 1.64 m at 10⁻⁴.
- **Current range figures: 1.8 / 3.1 / 4.0 m (best case, tilted targets) and 0.9 / 1.6 / 2.0 m (head-on targets)** for ρ 10 / 30 / 50 %. These supersede the phase-4 final numbers.

### Scan grid (`scan_rows.py`, review item 2)
Beam 1.1° × 0.28° FWHM (vertical from the FDTD L90). Partial fill uses the two-way pattern (∫I² over the object), receiver as above; an object counts as seen if any scan point detects it in one frame. Dark (ρ 10 %) objects, range out to which they are seen ≥ 97 % of the time:

| grid (row × column) | frame | cable 5 mm tall | edge 1 cm tall | pole 1 cm wide | pole 2 cm wide |
|---|---|---|---|---|---|
| 0.5° × 1.1° (old) | 0.31 s | 1.0 m | 1.5 m | 1.25 m | 1.5 m |
| **0.3° × 1.1° (chosen)** | **0.52 s** | **1.5 m** | ~2 m | 1.25 m | 1.5 m |
| 0.2° × 1.1° | 0.76 s | 1.5 m (93 % at 2 m) | 2 m | 1.25 m | 1.5 m |
| 0.3° × 0.55° | 1.04 s | 1.5 m | ~2 m | 1.5 m | ~2 m |
- Objects ≥ 2 cm tall never fall between rows at ≤ 2 m (they span ≥ 0.57°); the old 0.5° step only loses thin horizontal things (cables, thin edges).
- **Chosen: 0.3° rows → 28 × 37 = 1036 points, 0.52 s per frame (~2 frames/s).** Thin poles are limited by the 1.1° column step; rather than a fixed 0.55° grid (1.04 s), the firmware can shift columns by 0.55° on alternate frames (full 0.55° coverage every two frames, 74 calibrated lateral angles).
- Not modelled: side-lobe returns from bright objects, mixed returns from object and background in one beam.

### Calibration over the wavelength sweep (`cal_sweep.py`, review item 4)
- The Y tree and heater bank are identical for every channel; only the fan-in S-bends differ, by up to **112.5 µm** → a channel's phase moves up to **1.2 rad/nm**. Phase is measured modulo 2π, so a slope taken from two wavelengths more than **2.6 nm** apart is ambiguous on its own.
- Model: 8 chips, 1 % wafer index bias, 0.2 nm path-averaged width error per channel, 0.15 rad calibration noise; rows 1524–1576 nm; steering 0/10/20°; peak-only calibration (13 dB uniform-array side lobes are the ceiling).

| method | main lobe vs perfect (mean / worst) | side lobes (mean / worst) | camera time |
|---|---|---|---|
| A: calibrate every row | 97.8 / 96.7 % | 12.8 / 11.6 dB | 28 × |
| B1: two far λ, slope from wrapped difference (BOARD.md as first written) | 15 / 0.5 % | fails | 2 × |
| B2: two close λ (2 nm), slope extrapolated | 32 / 0.1 % | fails (noise × 13) | 2 × |
| **B3: two far λ (1524/1576) + slope predicted from the layout** | **97.4 / 95.8 %** | **12.6 / 11.7 dB** | **2 ×** |
| B4: B3 + third λ (quadratic term) | 98.3 / 96.8 % | 12.9 / 12.2 dB | 3 × |
- **Chosen: B3** (B4 if the measured residuals show curvature). The firmware predicts each channel's slope from the layout path lengths (`dL_i`) and nominal n_g, takes only the small residual from the measurement, and **removes the common-mode phase before unwrapping**: a 1 % index bias over the full 2.6 mm path is a large common phase that otherwise wraps differently on different channels (this alone dropped B3 to 6 % on one chip before the fix).
- The side-lobe-aware calibration (22–25 dB) was not run through the sweep; interpolating its phases the same way is expected to work but is unverified.

### Side-lobe-aware calibration over the sweep (`cal_sweep_sl.py`)
Gentle refinement (peak kept ≥ 90 %) at the two calibration wavelengths, offsets interpolated linearly: side lobes 14.1 dB mean (worst 13.0) at 91 % peak, vs 14.9 dB when redone at every row and 12.6 dB without refinement. → interpolation works; no per-row camera time needed.

### LO tap fixed (`opa64_layout.py`)
The drawn tap (0.4 µm gap, 3.4 µm) had been sized with the old κ and actually taps **0.16 %**, not 10 % → −4.8 dB SNR (~40 % range). SNR vs tap (1.8 m, ρ 10 %) is flat within 0.15 dB for 3–10 %. Now **0.2 µm gap, 3.4 µm + the two S-bend approaches → ~5 %** (3.8–7.4 % for ±20 nm gap error).

### Look spacing for head-on targets (`look_diversity.py`)
Each look's wavelength also steers the beam vertically (−0.151 °/nm), so looks spread in wavelength sample slightly different spots: spatial speckle diversity even on surfaces facing the beam.

| look spacing | 4-look span | head-on ρ 10 % (reset / fixed heaters) | tilted ≥ 10° |
|---|---|---|---|
| 0.24 nm (30 GHz) | 0.11° | 1.19 / 1.18 m | 1.78 m |
| 0.6 nm | 0.27° | 1.52 / 1.46 m | 1.78 / 1.73 m |
| **0.9 nm** | 0.41° | **1.67** / 1.55 m | 1.79 / 1.66 m |
(single 460 µs chirp: 1.07 m)
- **Chosen: 4 looks 0.9 nm apart, heaters re-loaded for each look** (their wavelength slope changes phases by up to ~1 rad per 0.9 nm): +30 µs settling per look → 580 µs per point, 0.60 s per frame (1036 points). Head-on dark targets 1.07 → 1.67 m; the 0.41° look span also fills the 0.3° row gaps.

### Compact pad layout
**Final (compact): pads 50 µm (40 µm opening) at 80 µm pitch per row, two staggered rows, die 2.52 × 1.86 mm = 4.68 mm² (−36 % vs the first 4.29 × 1.70 mm).** The emitter now sets the die width; its end is kept 100 µm from the dicing edge. Checks: own 0, M2 nets 65, PDK DRC 0, pins 268/268, DFT pass. Earlier step (70 µm pads at 100 µm, 2.74 × 1.90 mm) kept as `opa64_layout_pad70.py` / `opa64_pad70.gds`. Fine-pitch probe card or wire bonds needed (80 µm per row).

Two staggered pad rows per edge (each 100 µm pitch, offset 50 µm; wires to the outer row pass between inner pads with 12.5 µm clearance). **Die 2.74 × 1.90 mm (was 4.29 × 1.70, −29 % area)**, wires ~1.6 mm shorter. Own checks 0, PDK DRC 0, pins 268/268, DFT pass. One-row version kept as `opa64_layout_1row.py` / `opa64_1row.gds`. The PDK cells used are now in `pdk/` (no temp-folder path).
- Pads cannot move further left (tried: the die would shrink to 2.44 mm, but with one routing metal and the staircase a wire turning left crosses the next row's wire, 19 M2 conflicts). Left of that sits the fiber-array block anyway.
- New own check: M2 must form exactly 65 separate nets (64 signals + GND). Merged overlaps are invisible to the space check, so this is the short-circuit test; current layout: 65.
- The beam leaves upward, tilted +x by 6–14°; the nearest wires are ~340 µm away on the chip surface and the bond pads ~730 µm away, so nothing on the chip blocks it. Anything above the chip (probe card, lid) needs a clear window of about 4 × 3 mm at 5 mm height.

### Eye safety (first estimate)
- Upward emission at 100 mW input: ≈ 4.5 mW total, ≈ 2.6 mW in the main lobe (the other half goes down into the substrate).
- Class 1 AEL at 1550 nm for exposures > 10 s is commonly quoted as ~10 mW (IEC 60825-1, 1400–4000 nm band); **to be checked against the standard's table**. Even a stationary, unscanned beam with all upward power in the measurement aperture stays ~2× below that, so a scanner fault does not raise the class.
- The real hazard is inside the box: 100 mW in fiber after the EDFA (a disconnected connector is above Class 1): enclosed fiber path, connector interlock or EDFA shutdown on low return.

### Full-beam room scan (`scan3d.py`, review item 2 second half)
Each point integrates the returns over a fine ray grid weighted by the two-way pattern (calibrated array factor with side lobes and 0.15 rad residual phase noise × emitter vertical pattern), binned into 15 cm range bins, 4 looks (speckle correlation 0.3), threshold for 10⁻³ false points per point. Scene: the room plus a bright table leg and a white bin next to dark objects.
- 999 points (28 × 37): **774 correct, 192 missed, 33 wrong range, 0 ghosts.**
- Wrong range: all at object edges, where the main lobe's edge catches a nearer object (bright table leg, shoe box) and its return beats the weak floor/wall at the beam centre: a mixed-pixel effect, not a side-lobe ghost. Side lobes (−13 dB one way, −26 dB two way) never produced a detection.
- Missed: floor at grazing angles 79, dark chair 73 (1.4–1.9 m, ρ 10 %, near the range limit), far wall 31 (4.0 m, beyond the ρ 50 % range), shoe box 9.
- Firmware hint: report a second detected range bin per point when present (edge pixels carry both surfaces).

### Grating-coupler band vs the vertical scan (`gc_band.py`, PDK spectra in `pdk/gc_spectra`)
Range numbers used a flat −3.5 dB per coupler pass, but the 28 rows span 53.6 nm. The coupler is passed twice (in, which also feeds the LO, and out), so range ∝ T(λ)/T_ref. PDK spectra, peak scaled to −3.5 dB:
- Peak wavelength over the process corners (Si 210–230 nm, width ±20 nm): **1517–1590 nm**; 1-dB band 49–65 nm.
- Band fixed at 1550 ± 27 nm: worst-corner edge rows keep only 28–31 % of the range (dark head-on ~0.5 m); nominal corner 78 %.
- **Band centred on each chip's measured GC peak: mean 92–95 %, edge rows 73–86 % at every corner** (dark head-on 1.22–1.43 m on the outermost rows, 1.67 m in the middle). Keeping every row ≥ 90 % at all corners would need the vertical view cut to 17 rows (4.8°).
- **Decision: keep 28 rows (8.1°), centre the row band on each chip's GC peak** (firmware step at calibration). Consequence: the vertical window moves with the band centre by up to ±5.6° from chip to chip (−0.151°/nm); fixed once at assembly by tilting the chip mount (shim), measured with the calibration camera.
- Headline range is therefore 1.67 m head-on / 1.79 m tilted for dark targets in the central rows, about 1.2–1.4 m in the outermost rows.

### Laser schedule fixed (`frontend_check.py`)
The look plan above (4 looks 0.9 nm apart inside each 580 µs point) needs a 112 GHz laser jump every 145 µs: beyond any modulator (≤ ~40 GHz) and far faster than ITLA-class tuning (ms). Replaced by a **sliding-window schedule**: the laser holds one wavelength for a whole lateral sweep (37 points × 145 µs = 5.4 ms; heaters re-set per point), then steps 0.66 nm (0.1° vertical); each output point sums the 4 most recent sweeps at that lateral angle (looks 0.66 nm apart, span 0.3°).
- 84 wavelength steps per frame (8.1° + 3), output rows every 0.1° (each with 4 looks): **frame 0.45 s** with a fast-switching laser (SG-DBR class, < 10 µs), 0.53 s with ~1 ms fine tuning, 2.1 s if every step needs a 20 ms ITLA channel change.
- Range (`look_diversity.py`, 0.66 nm spacing): **dark head-on 1.55 m, tilted 1.79 m** (central rows; edge rows × 0.73–0.86, see GC band).
- Replaces the 580 µs-per-point plan (frame 0.60 s, 1.67 m head-on), which no real laser could follow.

### Receiver front end (`frontend_check.py`)
- LO at each photodiode pair ≈ 1 mW; weakest target beat ≈ 7.5 nA; shot noise 40 nA rms in 5 MHz (shot-noise limited as assumed).
- **Internal reflections** (Y-branch tree −30 dB per stage, incoherent return; terminators; bends) reach the photodiodes at ≈ 5 µW: their beat with the LO is ≈ 146 µA, ~86 dB above the weakest target, but at ≈ 0.4 kHz (chip-internal delay ~50 ps) while a 0.2 m target beats at 11.6 kHz. Needed: **AC-coupled / low-gain first TIA stage (must not saturate on 146 µA), then a 4th-order high-pass at ~5 kHz (−85 dB at 0.4 kHz, 0 dB at 11.6 kHz), then gain**; ignore range bins 0–1 (blind zone < 0.3 m). After that a 12-bit ADC is enough (quantisation ≪ shot noise).
- Chirp: 8.7 × 10¹² Hz/s, bin 8.7 kHz = 15 cm; slope must stay within ~2 % at 6 m (8 % at 2 m), easy with an IQ/SSB modulator driven by a DDS. 2 MHz linewidth → 160 ns coherence ≫ 40 ns round trip at 6 m.

### Front end from PDK S-parameters (`frontend_circuit.py`, `pdk/sparams`)
- Y-branch: 0.15–0.24 dB per stage (budget 0.19), reflection −26.6 to −33 dB (budget −30); 6-stage tree 0.9–1.6 dB.
- bdc couplers: excess loss ≤ 0.06 dB; split ratio 0.48–0.51 nominal, 0.35–0.65 at the worst corner over 1520–1590 nm.
- SNR vs the budget's flat assumptions: nominal −0.14 to +0.25 dB, worst corner −1.2 dB (range × 0.87). The budget holds.
- **New requirement:** the mixer's imbalance limits how well balanced detection cancels laser/EDFA intensity noise: 27 dB nominal, only 10 dB at the worst corner. LO shot-noise RIN at 1 mW is −156 dB/Hz; with source RIN −140 dB/Hz the SNR loss is 6.9 dB at 10 dB rejection, 0.2 dB at 30 dB. → **Use an auto-balanced receiver** (gain trim per photodiode, set at calibration, restoring ≥ 30 dB), and specify the source RIN (laser + EDFA) ≤ −145 dB/Hz at 10 kHz–2 MHz.

### Room scan with the final schedule (`scan3d_final.py`)
Sliding-window schedule (rows every 0.1°, each point = 4 looks with their own vertical spots 0.1° apart), GC-band loss per row (band centred on the GC peak, nominal corner), range bins 0–1 blanked, second-return reporting.
- 2997 points: **2140 correct (71 %), 767 missed, 90 wrong range (3 %), 0 ghosts**; the second detected return holds the true surface in 40 of the 90 wrong-range points.
- Missed: dark chair 268 (1.4–1.9 m, ρ 10 %, at the range limit, worse on the edge rows), far wall 233 (4 m, beyond range), floor at grazing angles 222, shoe box 44.
- Versus the earlier 0.3°-row scan (77 % correct): the drop comes from the GC loss on the outer rows and from objects at the range limit; no new failure mode.

### Whole-chip thermal (`thermal_chip.py`, 3D substrate model, sliding-window timing)
- Substrate top rises 5.3 K/W → **≈ 5.5 K at the 1.04 W average heater power**; the TEC must pump ≈ 1.05 W from the chip (plus its own overhead). Interface assumed R'' = 2 × 10⁻⁵ m²K/W (epoxy/solder to the TEC plate).
- Calibration holds each pattern still, so all static coupling is calibrated out. During the scan the substrate (time constant ~ms) carries the history of recent patterns: 30 µs after each switch the beam keeps **99.5 % of the calibrated peak on average (worst 94 %)**, pointing error 0.046° rms (max 0.17°, 15 % of the beam width); mid-dwell 99.7 % / 0.039° rms. Old 580 µs timing: similar (99.4 %, 0.05°).
- No compensation needed. If wanted: a feed-forward correction from the measured slow thermal response, or calibration taken while scanning.
- Not modelled: trenches (local only), package/TEC dynamics, ambient changes (TEC loop).

## Re-check (2026-11-24)

An independent pass over the final design: re-run, layout check, hand calculations, documents.

### Reproduction
- From a clean copy of the repository, 18 scripts were re-run in order (phase 2 modes and arrays, supermode coupling, heater 2D model, link budget, phase-4 system, side lobes, calibration sweeps, receiver Monte Carlo, scan grid, look spacing, front end, GC band, final room scan). Every JSON result matches the committed one exactly (worst relative difference 0); `phase4_system_k2.py` reproduces `phase4_system_final.json`.
- `thermal_chip.py` was started too but stopped at the 30-minute limit after its first of two frames (its steady result, 5.31 K/W, matches the original log); its scan numbers were not compared.
- Not re-run: the FDTD scripts (`fdtd_kappa.py`, `fdtd_emitter.py`; FDTDX lives in a separate venv, `Downloads/fdtdx-metalens/.venv`, and a 20 nm emitter run takes hours on CPU). Their results stand on the original runs plus the independent supermode check for κ.

### Layout (`layout/opa64.gds`)
- SiEPIC EBeam DRC deck (13 rules): 0 violations. Pin check: 136 instances, 268/268 pins connected, 0 errors.
- Geometry read back from the GDS: die 2524 × 1856 µm; 64 emitters at 1.100 µm pitch, width alternating 0.45/0.55 µm along the guide (teeth ±25 nm per side, as the FDTD), period 0.691 µm over 300 µm; 64 M1 heaters 300 × 4 µm; 65 deep-trench bars 184 µm long (61 % of the heater); 66 pad openings 40 µm.

### Hand checks
| quantity | hand calculation | design value |
|---|---|---|
| lateral FWHM, 64 × 1.1 µm | 1.12° | 1.1° |
| vertical FWHM, L90 265 µm truncated at 300 µm | 0.28° | 0.28° |
| no grating lobe at ±20° | pitch limit 1.130 µm at 1517 nm, 1.155 µm at 1550 nm | 1.1 µm (2.7 % margin at the band edge) |
| vertical steering, n_g 4.2, n_eff 2.42 | −0.151°/nm | −0.151°/nm |
| coupling decay vs gap | evanescent γ = 7.97 /µm | fit 8.52 /µm; Lc 39 µm at 0.2 µm gap (typical SOI coupler) |
| FMCW | 15 cm bin, 115 µs chirp, 1.16 MHz at 20 m, 11.6 kHz at 0.2 m | same |
| weakest-target beat current | ~12 nA (ρ 10 %, 1.8 m, 1 mW LO) | 7.5 nA |

### New: local heater settling (`heater_settle.py`)
`thermal_chip.py` resolves the substrate but not the local heater response (10–90 % in 2.5–32 µs; 88.7 % of the step at 30 µs). Applying the 2D step response to the real scan order: main lobe **91 % of settled at the chirp start (worst 88 %), 99.9 % at mid-chirp, 99.1 % averaged over the 115 µs chirp (worst 98.8 %)**. The 30 µs settle in the schedule is adequate; the residual phase drift during the chirp is far below one 8.7 kHz range bin. This agrees with design C's driver study (C8), which found B's 30 µs optimistic for mrad-level settling of a full jump (86 µs without pre-emphasis): at the chirp start the phases are not settled to mrad, but the beam power lost over the chirp is ~1 %.

### Documents corrected
- The Step B table at the top still showed the first targets (20 mW laser, 10–30 % LO tap, alternating widths, 0.52 s frame); it now has a second column with the final design.
- README range row and the slide deck's room-scan caption updated to the final schedule (37 × 84 points, 0.45 s).

### Open after the re-check
- `fdtd_emitter.py` ran on a 20 nm grid with 25 nm teeth (1.25 cells, sub-cell averaging). The grating strength (L90 265 µm), the 0.285 up fraction and the 691 nm period rest on that one resolution: re-run at 10 nm (about 8× the cells and 2× the steps of the 20 nm run; ~6 h per run on this CPU). The up fraction counts on transmit and receive, so the range scales about linearly with it.
- Average heater power 1.04 W is 4 % over the ≤ 1 W goal (accepted; the TEC is sized for it).
