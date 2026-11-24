# Board and firmware for the 64-channel OPA LiDAR (design B)

Numbers come from the simulations in this folder. Part numbers are starting points only: check every
datasheet before choosing.

## Block diagram

```
 PC (Python GUI, point cloud) ── USB ── MCU ──┬── SPI ── 4 × 16-ch 16-bit DAC ── 64 heater drivers ── chip (66 pads)
                                             ├── laser: coarse wavelength (row) + chirp trigger
                                             ├── TEC controller (chip at fixed temperature)
                                             └── FPGA ── ADC (≥ 5 MS/s) ── TIA ── balanced PD ── chip output GCs (fiber)
 laser (tunable, ≤ 2 MHz linewidth) → IQ/SSB modulator (chirp) → EDFA 100 mW → fiber → chip input GC
```

## Electrical numbers

| item | value | from |
|---|---|---|
| heaters | 64, TiW 300 × 4 µm (75 squares), common ground | layout |
| P_π / P_2π (trench covers ~61 % of the heater) | ≈ 16.6 mW / ≈ 33 mW | heater sim |
| heater resistance | unknown until measured; 150–750 Ω for 2–10 Ω/sq | ask ANT |
| drive at P_2π | 2.2 V / 15 mA (150 Ω) … 5 V / 6.6 mA (750 Ω) | P = V²/R |
| driver spec | 0–10 V, ≥ 20 mA per channel, 16-bit, driven in power (V ∝ √P) | margin ×2 |
| heater power | ≈ 1.04 W average during a scan, ≈ 2.1 W max | 64 × P, `thermal_chip.py` |
| TEC | pump ≥ 1.1 W from the chip (≈ 2.5 W with margin for max patterns), chip ≈ 5.5 K above the TEC plate on average | `thermal_chip.py` |
| settling | 10–90 % in 2.5–32 µs; allow 30 µs per new angle | transient sim |
| thermal crosstalk | 3.3 % to the neighbour (10 µm pitch, trench) | heater sim |

## Timing (sliding-window schedule, `frontend_check.py`)

| step | time |
|---|---|
| per point: load 64 DAC values + heater settling | ≈ 8 + 30 µs (budget 30 µs with parallel DACs) |
| per point: one 1 GHz chirp (IQ/SSB modulator, DDS) | 115 µs |
| lateral sweep at one wavelength (37 points) | 5.4 ms |
| laser step to the next wavelength (0.66 nm = 0.1° vertical) | < 10 µs (SG-DBR class) … ~1 ms (ITLA fine tune) |
| **frame: 84 wavelength steps × 37 lateral** | **0.45–0.53 s (~2 frames/s)** |
| output point | sum of the 4 latest sweeps at that lateral angle (4 looks, 0.66 nm apart): rows every 0.1° |

## Receiver and processing

| item | value |
|---|---|
| beat frequency | 0.58 MHz at 10 m, 1.16 MHz at 20 m (1 GHz in 115 µs) |
| balance | two photodiodes with per-channel gain trim (auto-balanced receiver), trimmed at calibration to ≥ 30 dB LO-noise rejection: the on-chip mixer split drifts to 35–65 % at process corners (`frontend_circuit.py`) |
| source RIN | laser + EDFA ≤ −145 dB/Hz over 10 kHz–2 MHz |
| front end | balanced PD → low-gain first TIA stage (DC/near-DC reflection beat ≈ 146 µA must not saturate it) → 4th-order high-pass ≈ 5 kHz → gain stage; range bins 0–1 ignored (< 0.3 m) |
| ADC | ≥ 5 MS/s, 12 bit is enough after the high-pass (quantisation ≪ shot noise) |
| range resolution | 15 cm (1 GHz chirp) |
| FFT load | 4 looks × 1024-point FFT per point → ~8000 FFT/s: small FPGA (an MCU with DSP is borderline) |
| detection | sum of the 4 latest sweeps' power spectra at that lateral angle; threshold from Gamma(4) noise statistics for 10⁻³ false points per point (≈ 6.7 dB above mean noise per look); peak → range (`receiver_mc.py`) |

## Laser chain (hardest part of the bill of materials)

- Vertical scan: 84 steps of 0.66 nm over ≈ 55 nm (centred on the chip's GC peak), one step every 5.4 ms; switching time sets the frame time (fast SG-DBR-class laser preferred).
- FMCW needs a fast linear 1 GHz chirp every ~115 µs and a linewidth ≤ 2 MHz.
- Bench option: a widely tunable telecom laser (ITLA class) for the rows, plus an IQ or SSB modulator driven by a DDS chirp, plus a C-band EDFA booster (100 mW).
- Later (stage C): a Vernier ring laser on chip with an InP gain section.
- Eye safety: about 2 mW leaves the chip in the main lobe at 100 mW input. Check against IEC 60825-1 for a scanned 1550 nm beam before running it in open air.

## Firmware

1. **Heater driver layer:** power → DAC code (√P) with a per-channel R table, and crosstalk compensation P = X⁻¹·P_target (X measured at calibration).
2. **Factory calibration:** done with an IR camera that sees the whole far field.
   - First sweep the laser and record the loopback GC spectrum; centre the 53.6 nm row band on the GC peak (process corners put it anywhere in 1517–1590 nm; a fixed 1550 nm band can lose up to 70 % range on the edge rows, `gc_band.py`). Set the chip-mount tilt once so the resulting vertical window points where the robot needs it (shift up to ±5.6°).
   - For each of the 37 lateral angles (74 with column interleave) at the reference wavelength, run the 12-step cosine fit (2 rounds, 1536 measurements), then the side-lobe-aware refinement (gentle setting: ≥ 15 dB while keeping > 90 % of the peak; up to 22–25 dB at about half the peak).
   - Repeat at a second wavelength at the other end of the band (1524 and 1576 nm) to get each channel's phase-vs-wavelength slope, since channel lengths differ by up to 112.5 µm (up to 1.2 rad/nm).
   - The slope is NOT taken from the wrapped difference alone (ambiguous beyond 2.6 nm spacing): predict it from the layout path lengths and nominal n_g, subtract the common-mode phase, unwrap only the small residual (`cal_sweep.py`, method B3: 97 % of per-row calibration at 2 × the camera time).
   - Total ≈ 12 s of measurements at 10 kHz.
3. **Lookup:** for each (lateral, vertical) point, heater phases = phase(λ₁) + slope × (λ − λ₁) (+ optional quadratic term from a third wavelength), wavelength = f(vertical, lateral). The array is only weakly coupled (κ 0.0013 /µm), so the vertical angle barely moves with lateral angle (≤ 0.06°); one wavelength table per row is enough, kept per lateral angle only as a refinement.
4. **Scan loop:** for each wavelength step: for each of 37 lateral angles set the heaters (phase table at that wavelength), wait 30 µs, send one chirp trigger; then step the laser 0.66 nm. Sum each lateral angle's spectra over the last 4 steps, detect, output (range, ψ, θ, intensity).
5. **Drift:** TEC holds the chip temperature; re-check a few calibration points in the field with a monitor target.

## Build order

1. Heater driver board with 64 dummy resistors (150–750 Ω range) and MCU firmware for power control and crosstalk compensation.
2. FMCW receiver chain on a fiber bench: balanced PD, TIA, ADC, FPGA FFT, tested with a fiber delay line as a "target".
3. Laser plus modulator chirp linearity, measured against the fiber delay.
4. Chip: camera calibration, then the scan loop.

## Mechanical / optical access
- The chip is 2.52 × 1.86 mm with 66 pads (50 µm, 40 µm opening) in two staggered rows on the top and bottom edges, 80 µm pitch per row (40 µm effective): fine-pitch dual-row probe card or wire bonds to the PCB (wire bonding is the practical choice).
- Fiber array on the left edge (5 GCs: laser in, two balanced outputs at 127 µm pitch, loopback pair).
- The beam leaves the emitter block (right of centre) upward, tilted 6–14° toward the right edge, ±20° sideways. Keep a clear window of about 4 × 3 mm at 5 mm above the chip (probe card opening or package window, AR-coated for 1550 nm if glass).

## Laser safety
- About 4.5 mW leaves the chip upward at 100 mW input (≈ 2.6 mW in the main lobe): below the ~10 mW Class 1 figure commonly quoted for 1550 nm even with the scan stopped (value to be confirmed from IEC 60825-1).
- 100 mW in fiber after the EDFA is above Class 1: keep the fiber path enclosed, add a connector interlock or EDFA shutdown when the monitor loopback/return power drops.
