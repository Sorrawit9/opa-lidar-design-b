"""2D finite-volume thermal model of the OPA heater cross-section (ANT EBeam stack from the PDK EBeam_ANT.xs).

Stack (z from the BOX bottom): Si substrate z<0, BOX 0..2, Si core 2..2.22 (500 nm wide), cladding to 4.2,
TiW heater 4.2..4.4 (4 um wide), passivation oxide 4.4..4.7, air above (adiabatic).
8 channels at 20 um pitch; one heater is driven. Outputs dT at every waveguide, P_pi, heater temperature,
thermal crosstalk and the step response.

usage: python heater_thermal2.py <pitch_um> <trench 0/1> [trench_w_um=4] [trench_depth_into_si_um=10] [transient 0/1]
Deep trench (ANT layer 201): air from the top surface through the oxide stack into the Si substrate,
centred between neighbouring heaters.
"""
import json
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

SUB = 300.0
PITCH = float(sys.argv[1]); TRENCH = int(sys.argv[2])
TW = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0
TD = float(sys.argv[4]) if len(sys.argv) > 4 else 10.0
TRANS = int(sys.argv[5]) if len(sys.argv) > 5 else 0
NCH, HW, HTH = 8, 4.0, 0.2
L_HEAT = 125e-6                         # m
LAM = 1.55e-6
XS = np.array([PITCH * (i - (NCH - 1) / 2) for i in range(NCH)])   # -70 .. 70
DRIVE = 3                               # channel at x = -10 (an inner one)

# materials: k [W/mK], rho*c [J/m3K]
K = {"si": 148.0, "sif": 60.0, "ox": 1.38, "tiw": 20.0, "air": 0.026}
C = {"si": 1.66e6, "sif": 1.66e6, "ox": 1.65e6, "tiw": 2.6e6, "air": 1.2e3}


def graded(a, b, fine, growth=1.15, maxd=20.0):
    """node edges from a to b, starting at spacing fine at a and growing"""
    e = [a]
    d = fine
    s = np.sign(b - a)
    while s * (b - e[-1]) > 1e-9:
        e.append(e[-1] + s * min(d, abs(b - e[-1])))
        d = min(d * growth, maxd)
    return np.array(e)


# x edges: fine (0.1 um) across every channel region, graded outside
xe = [-400.0]
xe += list(graded(-400.0, -80.0, 20.0, 1.0, 20.0)[1:])
XF = PITCH * NCH / 2 + 10
xe = [-400.0] + list(graded(-400.0, -XF, 20.0, 1.0, 20.0)[1:])
xe += list(np.arange(-XF, XF + 1e-9, 0.1)[1:])
xe += list(graded(XF, 400.0, 0.1, 1.2, 20.0)[1:])
xe = np.unique(np.round(xe, 6))
# z edges
zl = [0.0, 2.0, 2.22, 4.2, 4.4, 4.7]
ze = list(-graded(0.0, SUB, 0.05, 1.12, 20.0)[::-1])
for a, b in zip(zl[:-1], zl[1:]):
    n = max(2, int(round((b - a) / 0.05)))
    ze += list(np.linspace(a, b, n + 1)[1:])
ze = np.unique(np.round(ze, 6))
xc, zc = (xe[1:] + xe[:-1]) / 2, (ze[1:] + ze[:-1]) / 2
dx, dz = np.diff(xe), np.diff(ze)
nx, nz = len(xc), len(zc)
X, Z = np.meshgrid(xc, zc, indexing="ij")

mat = np.full((nx, nz), "ox", dtype=object)
mat[Z < 0] = "si"
for x0 in XS:
    mat[(np.abs(X - x0) < 0.25) & (Z > 2.0) & (Z < 2.22)] = "sif"
    mat[(np.abs(X - x0) < HW / 2) & (Z > 4.2) & (Z < 4.4)] = "tiw"
if TRENCH:
    for xm in (XS[:-1] + XS[1:]) / 2:
        mat[(np.abs(X - xm) < TW / 2) & (Z > -TD)] = "air"
    for xm in (XS[0] - PITCH / 2, XS[-1] + PITCH / 2):
        mat[(np.abs(X - xm) < TW / 2) & (Z > -TD)] = "air"
k = np.vectorize(K.get)(mat).astype(float)
rc = np.vectorize(C.get)(mat).astype(float)

# heat source: 1 W/m (per metre of heater length) in the driven heater
src = np.zeros((nx, nz))
hmask = (np.abs(X - XS[DRIVE]) < HW / 2) & (Z > 4.2) & (Z < 4.4)
vol = (dx[:, None] * dz[None, :]) * 1e-12
src[hmask] = 1.0 / vol[hmask].sum()      # W/m3 so that the heater dissipates 1 W per metre

# finite-volume conductance matrix (cell centres, harmonic face conductivity); geometry in metres
idx = np.arange(nx * nz).reshape(nx, nz)
rows, cols, vals = [], [], []
diag = np.zeros(nx * nz)
DX, DZ = dx * 1e-6, dz * 1e-6
# x faces
g = 2.0 / (DX[:-1, None] / k[:-1] + DX[1:, None] / k[1:]) * DZ[None, :]
a, b = idx[:-1].ravel(), idx[1:].ravel()
rows += [a, b]; cols += [b, a]; vals += [-g.ravel(), -g.ravel()]
np.add.at(diag, a, g.ravel()); np.add.at(diag, b, g.ravel())
# z faces
g = 2.0 / (DZ[None, :-1] / k[:, :-1] + DZ[None, 1:] / k[:, 1:]) * DX[:, None]
a, b = idx[:, :-1].ravel(), idx[:, 1:].ravel()
rows += [a, b]; cols += [b, a]; vals += [-g.ravel(), -g.ravel()]
np.add.at(diag, a, g.ravel()); np.add.at(diag, b, g.ravel())
# bottom: substrate held at ambient (Dirichlet half cell)
gb = k[:, 0] * DX / (DZ[0] / 2)
np.add.at(diag, idx[:, 0], gb)
A = sp.csr_matrix((np.concatenate(vals + [diag]), (np.concatenate(rows + [np.arange(nx * nz)]), np.concatenate(cols + [np.arange(nx * nz)]))), shape=(nx * nz, nx * nz))
q = (src * (DX[:, None] * DZ[None, :])).ravel()     # W per metre of length per cell
T = spla.spsolve(A.tocsc(), q).reshape(nx, nz)       # K per (W/m)


def wg_dT(Tf, x0):
    m = (np.abs(X - x0) < 0.25) & (Z > 2.0) & (Z < 2.22)
    return float(Tf[m].mean())


dT_wg = [wg_dT(T, x0) for x0 in XS]                  # K per W/m
dT_heat = float(T[hmask].mean())

# thermo-optic: dn_eff/dT from the mode solver sensitivities (heater_dneff.json) if present
try:
    s = json.load(open("heater_dneff.json"))  # 500 nm strip
    dneff_dT = s["dneff_dnsi"] * 1.86e-4 + s["dneff_dnox"] * 0.95e-5
except FileNotFoundError:
    dneff_dT = 1.8e-4
# phase per watt: dphi = 2pi/lam * dneff/dT * dT * L, dT = (P/L) * dT_wg  -> L cancels
dphi_per_W = 2 * np.pi / LAM * dneff_dT * dT_wg[DRIVE]
P_pi = np.pi / dphi_per_W
res = {
    "pitch_um": PITCH, "trench": TRENCH, "trench_w_um": TW, "trench_depth_um": TD,
    "substrate_depth_um": SUB, "grid": [nx, nz], "dneff_dT": dneff_dT,
    "dT_wg_K_per_mW_at_L125": [v * 1e-3 / L_HEAT for v in dT_wg],
    "P_pi_mW": P_pi * 1e3,
    "dT_wg_at_Ppi_K": dT_wg[DRIVE] * P_pi / L_HEAT,
    "dT_heater_at_Ppi_K": dT_heat * P_pi / L_HEAT,
    "dT_heater_at_P2pi_K": dT_heat * 2 * P_pi / L_HEAT,
    "crosstalk_vs_distance": {f"{abs(XS[i]-XS[DRIVE]):.0f}um_{'L' if XS[i] < XS[DRIVE] else 'R'}": dT_wg[i] / dT_wg[DRIVE] for i in range(NCH) if i != DRIVE},
}

# transient step response (implicit Euler, log-spaced steps), dT at the driven waveguide
if TRANS:
    Cm = sp.diags((rc * (DX[:, None] * DZ[None, :])).ravel())
    ts = np.concatenate([[0.0], np.logspace(-9, -2.5, 160)])
    Tn = np.zeros(nx * nz)
    tr = [0.0]
    m = ((np.abs(X - XS[DRIVE]) < 0.25) & (Z > 2.0) & (Z < 2.22)).ravel()
    for t0, t1 in zip(ts[:-1], ts[1:]):
        h = t1 - t0
        Tn = spla.spsolve((Cm / h + A).tocsc(), Cm @ Tn / h + q)
        tr.append(float(Tn[m].mean()))
    tr = np.array(tr) / dT_wg[DRIVE]
    t10, t90 = np.interp(0.1, tr, ts), np.interp(0.9, tr, ts)
    res.update(t10_us=t10 * 1e6, t90_us=t90 * 1e6, step_t_s=ts.tolist(), step_frac=tr.tolist())
    np.savez(f"heater_field_p{PITCH:g}_t{TRENCH}.npz", xc=xc, zc=zc, T=T * 1e-3 / L_HEAT * P_pi * 1e3, xs=XS, drive=DRIVE, mat=(mat == "air"))

json.dump(res, open(f"heater_p{PITCH:g}_t{TRENCH}_w{TW:g}_d{TD:g}.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if not k.startswith("step_")}, indent=1))
