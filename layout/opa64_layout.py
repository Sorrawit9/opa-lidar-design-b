"""64-channel monostatic FMCW OPA (design B) on the SiEPIC EBeam PDK: first full layout.

run:  klayout_app.exe -zz -r opa64_layout.py      -> opa64.gds + PNG renders + checks printed

Blocks (left to right):
  GC column (laser in, two balanced outputs at 127 um pitch) -> 10 % LO tap (drawn directional coupler)
  -> TX/RX 50:50 (PDK bdc) -> 6-stage Y tree to 10 um pitch -> 64 TiW heaters in a staircase (20 um step)
  with 4 um deep trenches between rows -> 350 um fan-in to 1.1 um pitch -> 64 x 1 mm emitters -> terminators.
  Return light: TX/RX coupler -> mixer (PDK bdc) with the LO -> two output GCs.
Electrical: one routing metal (M2 touching M1 = contact), so signals leave each heater's free end and go
straight up (top half) or down (bottom half) past the shorter rows, then fan out on 13 um-spaced levels to
33 pads per edge (32 signals + GND).
Channel lengths are NOT equalised (64-ch delay loops would not fit): phases are calibrated per angle and
the per-channel phase-vs-wavelength slope is calibrated from two wavelengths; the chip runs on a TEC.
"""
import math
import os

import pya

HERE = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
PDK = os.path.join(HERE, "..", "pdk")      # subset of SiEPIC EBeam PDK 0.4.53 (cells + layer file), see pdk/README.md
LYP = os.path.join(PDK, "EBeam.lyp")

N = 64
D = 1.1                 # emitter pitch
WG_W = 0.5
LAM_PER, TOOTH, EMIT_L = 0.691, 0.025, 300.0     # final: 300 um emitters, teeth +-25 nm; FDTD (fdtd_emitter.py): L90 260-270 um, 7.75 deg at 680 nm / 11.71 deg at 700 nm -> 691 nm for 10 deg
HP, HL, HW = 10.0, 300.0, 4.0     # heater pitch, length (longer so the trench still covers most of it), width
STAG = 20.0             # staircase step between rows
T_W, T_INSET = 4.0, 48.0          # trench width, inset from the shorter row's ends (DT >= 20 um from contacts up to two rows away)
FAN_L = 350.0
PAD, PAD_PITCH, M2_W, LEV_STEP = 50.0, 80.0, 5.0, 13.0   # compact: 50 um pads (40 um opening), 80 um pitch per row
ROW_DY = 80.0           # two staggered pad rows per edge (each at PAD_PITCH, offset by half): halves the row length;
                        # wires to the outer row pass between inner pads (30 um gap) with 12.5 um clearance (M2 space rule 8 um)
PAD_STEP = PAD_PITCH / 2
R_RT = 10.0             # routing bend radius (front end)

ly = pya.Layout(); ly.dbu = 0.001
top = ly.create_cell("OPA64_B")
L_SI, L_M1, L_M2, L_TXT, L_FP, L_OPEN, L_DT = (ly.layer(*l) for l in ((1, 0), (11, 0), (12, 0), (10, 0), (99, 0), (13, 0), (201, 0)))
si, m1, m2, dt = pya.Region(), pya.Region(), pya.Region(), pya.Region()


def wg_path(pts, w=WG_W, bext=0.1, eext=0.1):
    clean = [pts[0]] + [p for a, p in zip(pts, pts[1:]) if math.hypot(p[0] - a[0], p[1] - a[1]) > 1e-6]
    p = pya.DPath([pya.DPoint(x, y) for x, y in clean], w); p.bgn_ext = bext; p.end_ext = eext
    si.insert(p.polygon().to_itype(ly.dbu))


def sbend(x0, y0, L, h, n=120, lead=0.2):
    core = [(x0 + lead + (L - 2 * lead) * t / n, y0 + h * (1 - math.cos(math.pi * t / n)) / 2) for t in range(n + 1)]
    return [(x0, y0)] + core + [(x0 + L, y0 + h)]


def arc(cx, cy, r, a0, a1, n=120):
    return [(cx + r * math.cos(math.radians(a0 + (a1 - a0) * i / n)), cy + r * math.sin(math.radians(a0 + (a1 - a0) * i / n))) for i in range(n + 1)]


def route(pts, r=R_RT):
    """Manhattan polyline with every corner replaced by a radius-r arc"""
    out = [pts[0]]
    for a, b, c in zip(pts, pts[1:], pts[2:]):
        d1 = ((b[0] - a[0]) / math.hypot(b[0] - a[0], b[1] - a[1]), (b[1] - a[1]) / math.hypot(b[0] - a[0], b[1] - a[1]))
        d2 = ((c[0] - b[0]) / math.hypot(c[0] - b[0], c[1] - b[1]), (c[1] - b[1]) / math.hypot(c[0] - b[0], c[1] - b[1]))
        s = (b[0] - d1[0] * r, b[1] - d1[1] * r)
        cen = (s[0] + d2[0] * r, s[1] + d2[1] * r)
        a0 = math.degrees(math.atan2(s[1] - cen[1], s[0] - cen[0]))
        e = (b[0] + d2[0] * r, b[1] + d2[1] * r)
        a1 = math.degrees(math.atan2(e[1] - cen[1], e[0] - cen[0]))
        da = (a1 - a0 + 180) % 360 - 180
        out += arc(cen[0], cen[1], r, a0, a0 + da, 60)
    out.append(pts[-1])
    return out


lib = {}


def pdk_cell(name):
    if name not in lib:
        tmp = pya.Layout(); tmp.read(os.path.join(PDK, "gds", "EBeam", name + ".gds"))
        c = ly.create_cell(name); c.copy_tree(tmp.top_cell()); lib[name] = c
    return lib[name]


GCS, LABELS = [], []


def place(name, x, y, rot=0):
    if name.startswith("ebeam_gc"):
        GCS.append((x, y, rot))
    top.insert(pya.DCellInstArray(pdk_cell(name).cell_index(), pya.DTrans(rot, False, x, y)))


def label(t, x, y):
    LABELS.append((t, x, y)); top.shapes(L_TXT).insert(pya.DText(t, pya.DTrans(x, y)))


def emitter(x0, y, length, period, tooth):
    r = pya.Region(); n = int(length / period)
    for p in range(n):
        xa = x0 + p * period
        r.insert(pya.DBox(xa, y - WG_W / 2 - tooth, xa + period / 2, y + WG_W / 2 + tooth).to_itype(ly.dbu))
        r.insert(pya.DBox(xa + period / 2, y - WG_W / 2 + tooth, xa + period, y + WG_W / 2 - tooth).to_itype(ly.dbu))
    si.insert(r.merged())
    return x0 + n * period


def wire(pts):
    m2.insert(pya.DPath([pya.DPoint(x, y) for x, y in pts], M2_W, M2_W / 2, M2_W / 2).polygon().to_itype(ly.dbu))


def pad(xc, yc):
    m2.insert(pya.DBox(xc - PAD / 2, yc - PAD / 2, xc + PAD / 2, yc + PAD / 2).to_itype(ly.dbu))
    top.shapes(L_OPEN).insert(pya.DBox(xc - PAD / 2 + 5, yc - PAD / 2 + 5, xc + PAD / 2 - 5, yc + PAD / 2 - 5))


# ---------------- geometry plan ----------------
Y_HALF = HP * (N - 1) / 2                                  # 315
LEV0 = 20.0                                                # first routing level above the bank edge
TOP_OFF = Y_HALF + 5 + LEV0 + LEV_STEP * (N // 2 - 1) + 60 + ROW_DY  # outer pad row centre above YC
YC = TOP_OFF + 45
DIE_H = 2 * TOP_OFF + 90

# ---------------- optical front end ----------------
GCX = 45.0
place("ebeam_gc_te1550", GCX, YC, 0); label("opt_in_TE_1550_device_USERNAME_OPA64B", GCX, YC)
place("ebeam_gc_te1550", GCX, YC - 127.0, 0)
place("ebeam_gc_te1550", GCX, YC - 254.0, 0)
# LO tap: bus at YC, tap guide 0.2 um gap below over LC. Corrected kappa (kappa_supermode.py): 0.041 /um at 0.2 um
# gap + both 15 um S-bend approaches -> ~5 % (3.8-7.4 % for +-20 nm gap); SNR is within 0.15 dB of its optimum
# for 3-10 % (the old 0.4 um gap gave only 0.16 %, -4.8 dB SNR)
XC0, LC, GAP = 80.0, 3.4, 0.2
y_lo = YC - (WG_W + GAP)
X1 = 130.0                                                 # bdc1 left-top pin
wg_path([(GCX, YC), (X1, YC)], bext=0, eext=0)             # bus, straight through the tap
place("ebeam_terminator_te1550", 65.0, YC - 8.0, 0)        # absorbs the tap guide's unused end
wg_path(sbend(65.0, YC - 8.0, XC0 - 65.0, y_lo - (YC - 8.0)), bext=0)
wg_path([(XC0, y_lo), (XC0 + LC, y_lo)])
lo_out = sbend(XC0 + LC, y_lo, 15.0, (YC - 8.0) - y_lo)
# TX/RX coupler (bdc1) and mixer (bdc2)
B_L, B_R, B_DY = 35.45, 35.30, 2.35          # bdc pin midpoints (left/right) from the PDK cell
place("ebeam_bdc_te1550", X1 + B_L, YC - B_DY, 0)
X1R = X1 + B_L + B_R
place("ebeam_terminator_te1550", X1R, YC - 2 * B_DY, 2)    # unused TX half
XM = 135.0
YM = YC - 42.35
place("ebeam_bdc_te1550", XM + B_L, YM, 0)
XMR = XM + B_L + B_R
# LO -> mixer left-bottom pin
x_lo_v = XC0 + LC + 15.0 + 12.0                            # leave room for the 10 um bend
wg_path(lo_out[:-1] + route([lo_out[-1], (x_lo_v, YC - 8.0), (x_lo_v, YM - B_DY), (XM, YM - B_DY)]), eext=0)
# RX: bdc1 left-bottom -> left, down, right -> mixer left-top
x_rx_v = 117.0
wg_path(route([(X1, YC - 2 * B_DY), (x_rx_v, YC - 2 * B_DY), (x_rx_v, YM + B_DY), (XM, YM + B_DY)]), bext=0, eext=0)
# mixer outputs -> GCs at YC-127 and YC-254 (approach from the right, heading -x)
# balanced outputs are interchangeable: the upper pin goes to the lower GC so the two routes do not cross
wg_path(route([(XMR, YM - B_DY), (XMR + 14.0, YM - B_DY), (XMR + 14.0, YC - 127.0), (GCX, YC - 127.0)]), bext=0, eext=0)
wg_path(route([(XMR, YM + B_DY), (XMR + 28.0, YM + B_DY), (XMR + 28.0, YC - 254.0), (GCX, YC - 254.0)]), bext=0, eext=0)

# ---------------- 1 x 64 Y tree ----------------
YB = 7.4
HS = [160.0, 80.0, 40.0, 20.0, 10.0, 5.0]
x = X1R
outs = [YC]
for s, hs in enumerate(HS):
    h = hs - 2.75
    Ls = max(15.0, 1.3 * math.pi * math.sqrt(20.0 * h / 2))
    new = []
    for yy in outs:
        place("ebeam_y_1550", x + YB, yy)
        for sg in (1, -1):
            wg_path(sbend(x + 2 * YB, yy + sg * 2.75, Ls, sg * h), bext=0, eext=(0 if s < len(HS) - 1 else 0.1))
            new.append(yy + sg * hs)
    x += 2 * YB + Ls
    outs = sorted(new)
X_TE = x
ych = outs                                                  # 64 channels at 10 um pitch, bottom -> top
assert len(ych) == N and abs((ych[1] - ych[0]) - HP) < 1e-6

# ---------------- heaters: staircase, trenches, contacts ----------------
X_HE0 = X_TE + 40.0 + HL
def x_end(k):
    return X_HE0 + STAG * (k if k < N // 2 else N - k)      # top half one step further right: rows 31/32 do not end side by side
for k, yy in enumerate(ych):
    xe = x_end(k); xs = xe - HL
    m1.insert(pya.DBox(xs, yy - HW / 2, xe, yy + HW / 2).to_itype(ly.dbu))
    m2.insert(pya.DBox(xs, yy - 3, xs + 10, yy + 3).to_itype(ly.dbu))        # ground contact (left)
    m2.insert(pya.DBox(xe - 10, yy - 3, xe, yy + 3).to_itype(ly.dbu))        # signal contact (right)
# trenches between neighbouring rows and outside the outer rows
def trench(xa, xb, yc):
    if xb - xa > 10:
        dt.insert(pya.DBox(xa, yc - T_W / 2, xb, yc + T_W / 2).to_itype(ly.dbu))
for k in range(N - 1):
    xa = max(x_end(k), x_end(k + 1)) - HL + T_INSET
    xb = min(x_end(k), x_end(k + 1)) - T_INSET
    trench(xa, xb, (ych[k] + ych[k + 1]) / 2)
for k, sg in ((0, -1), (N - 1, 1)):
    trench(x_end(k) - HL + T_INSET, x_end(k) - T_INSET, ych[k] + sg * HP / 2)
X_F0 = max(x_end(k) for k in range(N)) + 30.0
for yy in ych:
    wg_path([(X_TE, yy), (X_F0, yy)])                       # straight through the heater bank

# ground: staircase bus along the left contacts, out to a GND pad on each edge
gpts = []
for k in range(N):
    xs = x_end(k) - HL
    gpts.append((xs + 5, ych[k]))
# solid bars (no notches): a vertical bar on the left-hand contact between the two rows, and a horizontal
# bar along the row whose contact sits further right, ending on that row's own contact
for k in range(N - 1):
    xa, xb = x_end(k) - HL, x_end(k + 1) - HL
    xl = min(xa, xb)
    yr = ych[k] if xa > xb else ych[k + 1]
    m2.insert(pya.DBox(xl, ych[k] - 3, xl + 10, ych[k + 1] + 3).to_itype(ly.dbu))
    m2.insert(pya.DBox(xl, yr - 3, max(xa, xb) + 10, yr + 3).to_itype(ly.dbu))
TOP_PAD_Y, BOT_PAD_Y = YC + TOP_OFF, YC - TOP_OFF
# pads cannot start left of the outermost heater end: with one routing metal and the staircase, a wire
# turning left would cross the next row's wire (tried 2026-11-12: 19 M2 conflicts). 
PAD_X0 = X_HE0 + 40.0
for (xk, yk), py, sg in ((gpts[-1], TOP_PAD_Y, 1), (gpts[0], BOT_PAD_Y, -1)):
    xg = xk - 20.0
    wire([(xk, yk), (xg, yk), (xg, py), (PAD_X0 - PAD_STEP, py)])     # GND pad: outer row, left of the signals
    pad(PAD_X0 - PAD_STEP, py)
# signals: free (right) end straight up/down past the shorter rows, then nested levels to the pads
for k in range(N):
    top_half = k >= N // 2
    r = (k - N // 2) if top_half else (N // 2 - 1 - k)      # 0 = innermost
    j = (N // 2 - 1) - r                                      # pad index along x (outermost row -> first pad)
    xv = x_end(k) - 5.0
    lev = (YC + Y_HALF + 5 + LEV0 + LEV_STEP * r) if top_half else (YC - Y_HALF - 5 - LEV0 - LEV_STEP * r)
    outer = j % 2 == 1                                        # even j: inner row, odd j: outer row (staggered)
    py = (TOP_PAD_Y if outer else TOP_PAD_Y - ROW_DY) if top_half else (BOT_PAD_Y if outer else BOT_PAD_Y + ROW_DY)
    xp = PAD_X0 + PAD_STEP * j
    wire([(xv, ych[k]), (xv, lev), (xp, lev), (xp, py)])
    pad(xp, py)

# ---------------- fan-in, emitters, terminators ----------------
yem = [YC + D * (i - (N - 1) / 2) for i in range(N)]
X_EM0 = X_F0 + FAN_L
x_last = None
for yh, ye in zip(ych, yem):
    wg_path(sbend(X_F0, yh, FAN_L - 0.5, ye - yh))
    wg_path([(X_EM0 - 0.5, ye), (X_EM0, ye)], eext=0)
    x_last = emitter(X_EM0, ye, EMIT_L, LAM_PER, TOOTH)
    wg_path([(x_last, ye), (x_last + 0.5, ye)], eext=0)
    place("ebeam_terminator_te1550", x_last + 0.5, ye, 2)

# ---------------- test: GC loopback at 127 um pitch ----------------
LBY = YC - 254.0 - 200.0
place("ebeam_gc_te1550", GCX, LBY, 0); place("ebeam_gc_te1550", GCX, LBY + 127.0, 0)
wg_path([(GCX, LBY), (GCX + 10, LBY)] + arc(GCX + 10, LBY + 63.5, 63.5, -90, 90)[1:] + [(GCX, LBY + 127.0)], bext=0, eext=0)
label("opt_in_TE_1550_device_USERNAME_loopback", GCX, LBY)

DIE_W = math.ceil(max(PAD_X0 + PAD_STEP * (N // 2 - 1) + PAD / 2 + 20, x_last + 12 + 100))   # >= 100 um from the emitter/terminators to the dicing edge

# ---------------- write ----------------
top.shapes(L_SI).insert(si.merged().break_(4000, 0.0)); top.shapes(L_M1).insert(m1.merged()); top.shapes(L_M2).insert(m2.merged())
top.shapes(L_DT).insert(dt.merged()); top.shapes(L_FP).insert(pya.DBox(0, 0, DIE_W, DIE_H))
out = os.path.join(HERE, "opa64.gds"); ly.write(out)

# ---------------- checks ----------------
to_um = lambda v: int(round(v / ly.dbu))
bb = top.dbbox()
print(f"die {DIE_W:.0f} x {DIE_H:.0f} um, bbox {bb}, inside: {bb.left >= 0 and bb.bottom >= 0 and bb.right <= DIE_W and bb.top <= DIE_H}")
M2m, M1m = m2.merged(), m1.merged()
print("M2 width<5:", M2m.width_check(to_um(5)).count(), " M2 space<8:", M2m.space_check(to_um(8)).count(),
      " M1 space<3:", M1m.space_check(to_um(3)).count(), " DT-M2 <20:", dt.merged().separation_check(M2m, to_um(20)).count())
# M2 may touch M1 only at that heater's own two contacts: every M2-M1 overlap must sit inside a contact box
cont = pya.Region()
for k, yy in enumerate(ych):
    xe = x_end(k); cont.insert(pya.DBox(xe - HL, yy - 3, xe - HL + 10, yy + 3).to_itype(ly.dbu)); cont.insert(pya.DBox(xe - 10, yy - 3, xe, yy + 3).to_itype(ly.dbu))
for nm, ep in (("M2 space", M2m.space_check(to_um(8))), ("DT-M2", dt.merged().separation_check(M2m, to_um(20))), ("Si space", si.merged().space_check(to_um(0.07)))):
    for e in list(ep.each())[:4]:
        print("   ", nm, "edges", e.first.to_dtype(ly.dbu), "|", e.second.to_dtype(ly.dbu))
print("M2 over M1 outside own contacts:", ((M2m & M1m) - cont).count())
print("M2 nets (expect 65 = 64 signals + GND):", M2m.count())
emit_box = pya.Region(pya.DBox(X_EM0, yem[0] - 5, x_last + 12, yem[-1] + 5).to_itype(ly.dbu))
print("metal over emitters:", (M2m & emit_box).count(), " Si width<0.06:", si.merged().width_check(to_um(0.06)).count(), " Si space<0.07:", si.merged().space_check(to_um(0.07)).count())
dmin = min(math.hypot(a[0] - b[0], a[1] - b[1]) for i, a in enumerate(GCS) for b in GCS[i + 1:])
print(f"DFT: GCs {len(GCS)} all orientation 0: {all(g[2] == 0 for g in GCS)}, min spacing {dmin:.0f} um, pads {2 * (N // 2 + 1)}")
print("X_TE", X_TE, "X_HE0", X_HE0, "rows 0..3 / 60..63 x_end", [x_end(k) for k in (0,1,2,3,60,61,62,63)], "y0", ych[0])
print(f"x: front end ..{X1R:.0f}, tree ..{X_TE:.0f}, heaters {X_HE0 - HL:.0f}..{X_F0 - 30:.0f}, fan-in ..{X_EM0:.0f}, emitters ..{x_last:.0f}")


def shot(name, box, w, h):
    lv = pya.LayoutView(); lv.load_layout(out, True); lv.load_layer_props(LYP); lv.max_hier()
    lv.set_config("background-color", "#ffffff"); lv.set_config("grid-visible", "false"); lv.set_config("text-visible", "false")
    lv.zoom_box(box); lv.save_image(os.path.join(HERE, "..", "figures", name), w, h)


shot("opa64_full.png", pya.DBox(-20, -20, DIE_W + 20, DIE_H + 20), 2000, 900)
shot("opa64_frontend.png", pya.DBox(0, YC - 280, 260, YC + 30), 1000, 1100)
shot("opa64_heaters.png", pya.DBox(X_HE0 - HL - 40, YC + 150, X_F0 + 20, YC + Y_HALF + 120), 1400, 900)
shot("opa64_emitstart.png", pya.DBox(X_EM0 - 3, YC - 5, X_EM0 + 5, YC + 5), 900, 900)
print("wrote", out)
