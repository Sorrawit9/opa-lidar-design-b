"""Optical front end from PDK S-parameters (pdk/sparams), over the scan band and process corners.

Checks the numbers the link budget assumed as flat constants:
  - Y-branch tree: 6 x 0.19 dB, reflection -30 dB per stage
  - TX/RX coupler (bdc1): 50:50, i.e. -3 dB out and -3 dB back
  - mixer (bdc2): 50:50 (perfect balanced detection)
Signal path through bdc1: out on the through/cross port to the tree, back to the RX port -> a*(1-a) vs 0.25.
Mixer: beat amplitude ~ 2 sqrt(a(1-a)) (power ~ 4a(1-a)); LO common-mode rejection ~ |1 - 2a|.
writes frontend_circuit.json / frontend_circuit.png
"""
import glob
import json
import os
import re

import numpy as np

C = 299792458.0


def read_sparam(f):
    blocks = {}
    lines = open(f, encoding="utf-8").read().splitlines()
    i = 0
    while i < len(lines):
        m = re.match(r"\('port (\d+)','TE',1,'port (\d+)',1,'transmission'\)", lines[i].strip())
        if m:
            n = int(lines[i + 1].strip("()").split(",")[0])
            d = np.array([[float(x) for x in lines[i + 2 + k].split()] for k in range(n)])
            blocks[(int(m.group(1)), int(m.group(2)))] = d
            i += 2 + n
        else:
            i += 1
    return blocks


def mag(blocks, out, inp, lam_nm):
    d = blocks[(out, inp)]
    lam = C / d[:, 0] * 1e9; o = np.argsort(lam)
    return np.interp(lam_nm, lam[o], d[o, 1])


LAMS = np.linspace(1520, 1590, 71)
res = {"ybranch": {}, "bdc": {}}
print("Y-branch (per stage): insertion loss and reflection at 1525/1555/1585 nm")
for f in sorted(glob.glob(os.path.join("..", "pdk", "sparams", "Ybranch*.sparam"))):
    b = read_sparam(f); tag = re.search(r"Thickness =(\d+) width=(\d+)", f).groups()
    t = mag(b, 2, 1, LAMS) ** 2 + mag(b, 3, 1, LAMS) ** 2
    r = mag(b, 1, 1, LAMS) ** 2
    il = -10 * np.log10(t)
    res["ybranch"][f"t{tag[0]}_w{tag[1]}"] = dict(il_db=il.tolist(), refl_db=(10 * np.log10(r)).tolist(), split_imbalance_db=(10 * np.log10(mag(b, 2, 1, LAMS) ** 2 / mag(b, 3, 1, LAMS) ** 2)).tolist())
    print(f"  t{tag[0]} w{tag[1]}: IL {il[5]:.2f}/{il[35]:.2f}/{il[65]:.2f} dB  refl {10*np.log10(r[5]):.1f}/{10*np.log10(r[35]):.1f}/{10*np.log10(r[65]):.1f} dB  -> 6-stage tree {6*il.min():.2f}..{6*il.max():.2f} dB")

print("\nbdc (TX/RX coupler and mixer): split ratio a = cross/(cross+through)")
for f in sorted(glob.glob(os.path.join("..", "pdk", "sparams", "bdc*.sparam"))):
    b = read_sparam(f); tag = re.search(r"Thickness =(\d+) width=(\d+)", f).groups()
    # find the two output ports for input port 1 (largest transmissions)
    outs = sorted([(mag(b, o, 1, 1555.0), o) for o in (2, 3, 4)], reverse=True)[:2]
    p_a, p_b = outs[0][1], outs[1][1]
    ta, tb = mag(b, p_a, 1, LAMS) ** 2, mag(b, p_b, 1, LAMS) ** 2
    a = ta / (ta + tb); loss = -10 * np.log10(ta + tb)
    txrx = 10 * np.log10(ta * tb / 0.25 / (1.0)) if False else 10 * np.log10(np.minimum(ta, tb) * np.maximum(ta, tb) / 0.25)
    mix = 10 * np.log10(4 * a * (1 - a))
    cmrr = 20 * np.log10(np.abs(1 - 2 * a) + 1e-6)
    res["bdc"][f"t{tag[0]}_w{tag[1]}"] = dict(ports=[p_a, p_b], split=a.tolist(), excess_loss_db=loss.tolist(), txrx_vs_ideal_db=txrx.tolist(), mixer_beat_db=mix.tolist(), lo_cmrr_db=cmrr.tolist())
    print(f"  t{tag[0]} w{tag[1]} (out ports {p_a},{p_b}): split {a.min():.2f}..{a.max():.2f}, excess loss {loss.min():.2f}..{loss.max():.2f} dB, "
          f"TX*RX vs 50:50 {txrx.min():+.2f}..{txrx.max():+.2f} dB, mixer beat {mix.min():+.2f} dB worst, LO rejection {cmrr.max():.0f} dB worst")

# worst-case total vs the budget's flat assumptions, per wavelength
yb_il = np.array([v["il_db"] for v in res["ybranch"].values()])
bd_tx = np.array([v["txrx_vs_ideal_db"] for v in res["bdc"].values()])
bd_mx = np.array([v["mixer_beat_db"] for v in res["bdc"].values()])
bd_el = np.array([v["excess_loss_db"] for v in res["bdc"].values()])
# SNR penalty vs budget: tree counted twice (out + back), bdc1 split product and excess loss twice, mixer beat
pen = -(2 * 6 * (yb_il - 0.19)).max(0) + bd_tx.min(0) - 2 * bd_el.max(0) + bd_mx.min(0)
pen_nom = -(2 * 6 * (yb_il[4] - 0.19)) + bd_tx[4] - 2 * bd_el[4] + bd_mx[4]
res["snr_penalty_vs_budget_db"] = dict(lams=LAMS.tolist(), worst=pen.tolist(), nominal=pen_nom.tolist())
print(f"\nSNR change vs the budget's flat assumptions: nominal {pen_nom.min():+.2f}..{pen_nom.max():+.2f} dB, worst corner {pen.min():+.2f} dB "
      f"(range x {10**(pen.min()/20):.2f})")
json.dump(res, open("frontend_circuit.json", "w"), indent=1)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
for k, v in res["ybranch"].items():
    ax[0].plot(LAMS, v["il_db"], lw=2 if k == "t220_w500" else 0.8)
ax[0].axhline(0.19, color="k", ls=":"); ax[0].set_title("Y-branch insertion loss (budget 0.19 dB)"); ax[0].set_ylabel("dB")
for k, v in res["bdc"].items():
    ax[1].plot(LAMS, v["split"], lw=2 if k == "t220_w500" else 0.8)
ax[1].axhline(0.5, color="k", ls=":"); ax[1].set_title("bdc split ratio (TX/RX and mixer)")
ax[2].plot(LAMS, pen, "tab:red", lw=2, label="worst corner"); ax[2].plot(LAMS, pen_nom, "k", label="nominal")
ax[2].set_title("SNR vs budget assumptions"); ax[2].set_ylabel("dB"); ax[2].legend()
for a in ax:
    a.set_xlabel("wavelength (nm)"); a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("../figures/frontend_circuit.png", dpi=100)
