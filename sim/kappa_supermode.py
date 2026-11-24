"""Coupling between two identical 500 x 220 nm Si strips in SiO2 from the even/odd supermodes,
each solved separately with a symmetry plane (no mode mix-up). kappa = (n_even - n_odd) * k0 / 2.
Cross-check of the FDTD result (fdtd_kappa_d110.json) and of the phase-2 anchor."""
import json

import numpy as np
import tidy3d as td
from tidy3d.plugins.mode import ModeSolver

N_SI, N_OX, LAM, W = 3.476, 1.444, 1.55, 0.50
k0 = 2 * np.pi / LAM


def n_sym(gap, sym, dl):
    sep = gap + W
    st = [td.Structure(geometry=td.Box(center=(0, s * sep / 2, 0), size=(td.inf, W, 0.22)), medium=td.Medium(permittivity=N_SI**2)) for s in (-1, 1)]
    ysz = sep + 4.0
    sim = td.Simulation(size=(1, ysz + 0.5, 3.0), grid_spec=td.GridSpec.uniform(dl=dl), structures=st,
                        medium=td.Medium(permittivity=N_OX**2), run_time=1e-12, symmetry=(0, sym, 0),
                        boundary_spec=td.BoundarySpec.all_sides(td.PML()))
    ms = ModeSolver(simulation=sim, plane=td.Box(center=(0, 0, 0), size=(0, ysz, 2.6)),
                    mode_spec=td.ModeSpec(num_modes=1, filter_pol="te"), freqs=[td.C_0 / LAM])
    return float(ms.solve().n_eff.values[0, 0])


out = {}
for dl in (0.02, 0.01):
    for gap in (0.2, 0.3, 0.4, 0.6, 0.8):
        # TE (Ey dominant): even supermode = Ey symmetric -> E-field symmetric across y=0 is sym=-1 for tangential? try both
        a, b = n_sym(gap, 1, dl), n_sym(gap, -1, dl)
        kap = abs(a - b) * k0 / 2
        out[f"dl{dl}_g{gap}"] = dict(n_p=a, n_m=b, kappa_per_um=kap, Lc_um=np.pi / (2 * kap))
        print(f"dl {dl} gap {gap}: n(+1) {a:.6f} n(-1) {b:.6f} kappa {kap:.5f}/um Lc {np.pi/(2*kap):.0f} um", flush=True)
json.dump(out, open("kappa_supermode.json", "w"), indent=1)
