"""Route a variant, write it, run array DRC, extraction and LVS (used by the search and by tests)."""
import time
from pathlib import Path

from . import magic_io as magio
from .cell import assemble


def labels_for(res):
    labels = []
    for r in res["rails"]:
        if r.layer == "metal1":
            labels.append((r.net, r.layer, (r.x0 + 100, r.y0, r.x0 + 300, r.y1), True))
        else:
            labels.append((r.net, r.layer, (r.x0, r.y0 + 100, r.x1, r.y0 + 300), True))
    for p in res["pads"]:
        labels.append((p.net, "metal2", (p.x0, p.y0, p.x1, p.y1), True))
    for s in res["shapes"]:
        if s.layer == "metal3":
            labels.append((s.net, "metal3", (s.x0 + 100, s.y0, s.x0 + 300, s.y1), True))
    nw = next(s for s in res["shapes"] if s.layer == "nwell")
    pw = next(s for s in res["shapes"] if s.layer == "pwell")
    labels.append(("VPB", "nwell", (nw.x0 + 20, nw.y0 + 20, nw.x0 + 60, nw.y0 + 60), True))
    labels.append(("VNB", "pwell", (pw.x0 + 20, pw.y0 + 160, pw.x0 + 60, pw.y0 + 200), True))
    return labels


def verify(tech, res, name, wd):
    """DRC of the cell in a 3 x 2 mirrored array with tap columns, extraction and LVS. Returns a dict."""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    t = time.time()
    shapes = res["shapes"]
    magio.write_cell(tech, wd, name, shapes, labels_for(res))
    sl = [s for s in shapes if s.layer == "metal3"]
    tap = magio.tap_shapes(res["h"], res["nwell_y0"], res["y_ml"], sl)
    magio.write_cell(tech, wd, name + "_tap", tap, [])
    bb, tb = magio.mag_bbox(shapes), magio.mag_bbox(tap)
    magio.write_array(wd, name + "_arr", name, res["w"], res["h"], bb, name + "_tap", tb)
    magio.write_array(wd, name + "_tarr", name, res["w"], res["h"], bb, name + "_tap", tb, taps_between=True)
    n1, e1, _ = magio.run_drc(tech, wd, name + "_arr", style="fast")
    n2, e2, _ = magio.run_drc(tech, wd, name + "_tarr", style="full")
    n_drc, errs = n1 + n2, e1 + e2
    sp, _ = magio.run_extract(tech, wd, name)
    ref = magio.reference_netlist(name, res["devices"])
    (wd / f"{name}_ref.spice").write_text(ref)
    ok, log, rep = magio.run_lvs(wd, name, f"{name}.spice", f"{name}_ref.spice")
    return {"drc_errors": n_drc, "drc_abut_fast": n1, "drc_taps_full": n2, "drc_list": errs[:20], "lvs_match": ok,
            "seconds": round(time.time() - t, 1)}
