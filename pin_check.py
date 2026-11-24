"""Optical connectivity check that stands in for the SiEPIC functional check on script-drawn waveguides.

run:  klayout_app.exe -b -rd gds=<file.gds> [-rd shift=<um>] -r pin_check.py

For every PDK cell instance (GC, Y-branch, terminator) it reads the pins (layer 1/10) and checks:
  1. joint  : the drawn Si just outside the pin has the pin's width (500 nm), is centred on the pin
              (offset < 2 nm) and is continuous with the cell's own Si (no gap at the boundary);
  2. pairing: a pin with no drawn waveguide must meet another pin head-on (same point, opposite direction);
  3. pieces : every connected piece of drawn Si touches exactly two pins (no dangling ends, no shorts).
"""
import math
import pya

GDS = globals().get("gds")
TOL_OFF = 0.002   # um, allowed lateral offset of the waveguide at a pin
TOL_W = 0.002     # um, allowed width error
PROBE = 0.15      # um, probe length outside the pin (S-bend leads are 0.2 um straight)
HALF = 0.6        # um, probe half-width (emitters sit 1.5 um apart)

ly = pya.Layout()
ly.read(GDS)
top = ly.top_cell()
dbu = ly.dbu
L_SI = ly.find_layer(1, 0)
L_PIN = ly.find_layer(1, 10)

drawn = pya.Region(top.shapes(L_SI)).merged()   # waveguides drawn by the script (top cell only)
pins = []                                        # (cell name, inst idx, point, unit dir, width)
cell_si = {}                                     # inst idx -> Region of the instance's own Si
for k, inst in enumerate(top.each_inst()):
    c = inst.cell
    t = inst.dcplx_trans
    cell_si[k] = pya.Region(c.begin_shapes_rec(L_SI)).transformed(inst.cplx_trans)
    if L_PIN is None:
        continue
    for it in c.begin_shapes_rec(L_PIN):
        sh = it.shape()
        if not sh.is_path():
            continue
        p = sh.dpath.transformed(it.dtrans()).transformed(t)
        a, b = list(p.each_point())[:2]
        d = b - a
        n = math.hypot(d.x, d.y)
        mid = pya.DPoint((a.x + b.x) / 2, (a.y + b.y) / 2)
        pins.append((c.name, k, mid, pya.DVector(d.x / n, d.y / n), p.width))


def box_along(pt, u, s0, s1, half):
    """axis-aligned box from s0..s1 along u (u must be +-x or +-y), +-half across"""
    p0 = pt + u * s0
    p1 = pt + u * s1
    v = pya.DVector(-u.y, u.x) * half
    xs = [p0.x + v.x, p0.x - v.x, p1.x + v.x, p1.x - v.x]
    ys = [p0.y + v.y, p0.y - v.y, p1.y + v.y, p1.y - v.y]
    return pya.Region(pya.DBox(min(xs), min(ys), max(xs), max(ys)).to_itype(dbu))


errors = []
touch = [False] * len(pins)
for i, (name, k, pt, u, w) in enumerate(pins):
    tag = f"{name}#{k} pin at ({pt.x:.3f},{pt.y:.3f}) dir ({u.x:+.0f},{u.y:+.0f})"
    if abs(u.x) > 1e-6 and abs(u.y) > 1e-6:
        errors.append(f"{tag}: pin not on a 0/90 deg axis, joint not checked")
        continue
    probe = drawn & box_along(pt, u, 0.02, PROBE, HALF)
    if probe.is_empty():
        # no drawn waveguide: must butt onto another pin
        mate = [j for j, (n2, k2, p2, u2, w2) in enumerate(pins)
                if j != i and k2 != k and p2.distance(pt) < 0.001 and (u.x * u2.x + u.y * u2.y) < -0.999 and abs(w - w2) < TOL_W]
        if mate:
            touch[i] = True
        else:
            errors.append(f"{tag}: nothing connected (no waveguide, no mating pin)")
        continue
    touch[i] = True
    bb = probe.bbox().to_dtype(dbu)
    across = (bb.height() if abs(u.x) > 0.5 else bb.width())
    centre = (bb.center().y - pt.y) if abs(u.x) > 0.5 else (bb.center().x - pt.x)
    along = (bb.width() if abs(u.x) > 0.5 else bb.height())
    if abs(across - w) > TOL_W:
        errors.append(f"{tag}: waveguide width {across*1000:.1f} nm, pin {w*1000:.0f} nm")
    if abs(centre) > TOL_OFF:
        errors.append(f"{tag}: waveguide offset {centre*1000:.1f} nm from pin centre")
    if along < PROBE - 0.02 - 0.002 or probe.count() != 1:
        errors.append(f"{tag}: waveguide does not run straight out of the pin for {PROBE} um")
    # continuity across the boundary: cell Si + drawn Si must be one piece in a small window
    win = box_along(pt, u, -0.05, 0.05, 0.6)
    joint = ((cell_si[k] | drawn) & win).merged()
    if joint.count() != 1:
        errors.append(f"{tag}: gap between cell and waveguide")

# every drawn piece must touch exactly two pins
pin_pts = [(i, box_along(pt, u, 0.0, 0.05, 0.05)) for i, (_, _, pt, u, _) in enumerate(pins)]
n_pieces = 0
for poly in drawn.each():
    n_pieces += 1
    piece = pya.Region(poly)
    hit = [i for i, r in pin_pts if not (piece & r).is_empty()]
    if len(hit) != 2:
        bb = piece.bbox().to_dtype(dbu)
        errors.append(f"drawn piece bbox ({bb.left:.1f},{bb.bottom:.1f};{bb.right:.1f},{bb.top:.1f}) touches {len(hit)} pins (expected 2)")

print(f"instances {len(cell_si)}, pins {len(pins)}, drawn waveguide pieces {n_pieces}")
print(f"pins connected: {sum(touch)}/{len(pins)}")
print(f"ERRORS: {len(errors)}")
for e in errors:
    print("  ", e)
