# renders zoomed views of opa64.gds (run: klayout_app.exe -zz -r zoom_render.py)
import os
import pya
HERE = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
GDS, LYP = os.path.join(HERE, "opa64.gds"), os.path.join(HERE, "..", "pdk", "EBeam.lyp")
VIEWS = [("zoom_bundle.png", (1900, 1300, 2060, 1460)), ("zoom_heater_ends.png", (1540, 1050, 1760, 1210)),
         ("zoom_wire_over_wg.png", (1640, 1110, 1700, 1150))]
for name, (x0, y0, x1, y1) in VIEWS:
    lv = pya.LayoutView(); lv.load_layout(GDS, True); lv.load_layer_props(LYP); lv.max_hier()
    lv.set_config("background-color", "#ffffff"); lv.set_config("grid-visible", "false"); lv.set_config("text-visible", "false")
    lv.zoom_box(pya.DBox(x0, y0, x1, y1)); lv.save_image(os.path.join(HERE, "..", "figures", name), 1000, 1000)
    print("wrote", name)
