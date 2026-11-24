"""Phase 2: alternating-width emitters at pitch ~1.1 um (Tidy3D local mode solver, 220 nm Si strip in SiO2).

1. isolated strips: n_eff and n_g vs width
2. coupled pairs at the array pitch: supermode splitting -> coupling, max transfer and transfer over 1 mm
   (nearest neighbour, different widths) and same-width next-neighbour (2 or 3 pitches away)
writes phase2_modes.json
"""
import json
import sys

import numpy as np
import tidy3d as td
from tidy3d.plugins.mode import ModeSolver

N_SI, N_OX = 3.476, 1.444
LAMS = [1.53, 1.55, 1.57]
DL = 0.01


def solve(cores, num_modes, ysize):
    st = [td.Structure(geometry=td.Box(center=(0, yc, 0), size=(td.inf, w, 0.22)), medium=td.Medium(permittivity=N_SI**2)) for yc, w in cores]
    sim = td.Simulation(size=(2, ysize + 1, 2.4), grid_spec=td.GridSpec.uniform(dl=DL), structures=st,
                        medium=td.Medium(permittivity=N_OX**2), run_time=1e-12, boundary_spec=td.BoundarySpec.all_sides(td.PML()))
    ms = ModeSolver(simulation=sim, plane=td.Box(center=(0, 0, 0), size=(0, ysize, 1.6)),
                    mode_spec=td.ModeSpec(num_modes=num_modes, filter_pol="te"), freqs=[td.C_0 / l for l in LAMS])
    return ms.solve().n_eff.values          # [freq, mode]


out = {"lams": LAMS, "single": {}, "pairs": {}}
widths = [0.40, 0.42, 0.45, 0.475, 0.50, 0.525, 0.55, 0.58, 0.60]
for w in widths:
    n = solve([(0, w)], 1, 3.0)[:, 0]
    ng = n[1] - LAMS[1] * (n[2] - n[0]) / (LAMS[2] - LAMS[0])
    out["single"][f"{w:.3f}"] = {"n": n.tolist(), "ng": float(ng)}
    print(f"w {w:.3f}: n_eff {n[1]:.4f}  n_g {ng:.3f}", flush=True)
    json.dump(out, open("phase2_modes.json", "w"), indent=1)

PITCH = float(sys.argv[1]) if len(sys.argv) > 1 else 1.1
pairs = [(0.50, 0.50, 1), (0.45, 0.55, 1), (0.42, 0.58, 1), (0.40, 0.60, 1), (0.45, 0.45, 2), (0.55, 0.55, 2), (0.42, 0.42, 2), (0.58, 0.58, 2)]
for w1, w2, k in pairs:
    sep = PITCH * k
    n = solve([(-sep / 2, w1), (sep / 2, w2)], 2, sep + 3.0)[1]       # at 1550
    k0 = 2 * np.pi / LAMS[1]
    b1, b2 = (out["single"][f"{w:.3f}"]["n"][1] * k0 for w in (w1, w2))
    dbs = abs(n[0] - n[1]) * k0                       # supermode splitting
    db0 = abs(b1 - b2)
    kappa = 0.5 * np.sqrt(max(dbs**2 - db0**2, 0.0))
    F = (2 * kappa) ** 2 / dbs**2 if dbs > 0 else 0.0
    res = {"pitch": PITCH, "sep_um": sep, "n_super": [float(n[0]), float(n[1])], "kappa_per_um": float(kappa),
           "max_transfer": float(F), "coupling_length_um": float(np.pi / dbs) if dbs > 0 else None}
    for L in (200.0, 1000.0):
        res[f"transfer_{int(L)}um"] = float(F * np.sin(dbs * L / 2) ** 2)
        res[f"transfer_{int(L)}um_envelope"] = float(min(F, (kappa * L) ** 2))
    out["pairs"][f"{w1:.2f}/{w2:.2f}@{k}p"] = res
    print(f"{w1:.2f}/{w2:.2f} sep {sep:.2f}: kappa {kappa*1e3:.3f}/mm  Fmax {F:.4f}  Lc {res['coupling_length_um']:.0f} um  T1mm {res['transfer_1000um']:.4f}", flush=True)
    json.dump(out, open("phase2_modes.json", "w"), indent=1)
print("done")
