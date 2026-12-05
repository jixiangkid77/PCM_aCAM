"""Route a variant, write it, run array DRC, the check of the generated layers, extraction and LVS (used by the
search and by tests)."""
import time
from pathlib import Path

from . import derived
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
    """Checks of one layout (amendment 2 of the S4s protocol):
    - DRC with drc(full) of two mirrored arrays of four rows: abutment (tap, cell, cell, tap) and taps (tap, cell,
      tap, cell, tap);
    - the layers magic generates (NPC, NSDM, PSDM, LVTN, contact cuts) in the GDS of both arrays, flattened and
      hierarchical (derived.py); the flattened findings decide, the hierarchical ones are recorded;
    - extraction and LVS: a unique match without property errors, and the extracted devices (model, W, L) equal to
      the reference devices.
    Returns a dict."""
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
    n1, e1, _ = magio.run_drc(tech, wd, name + "_arr", style="full")
    n2, e2, _ = magio.run_drc(tech, wd, name + "_tarr", style="full")
    n_drc, errs = n1 + n2, e1 + e2
    _, der = derived.check_arrays(tech, wd, [name + "_arr", name + "_tarr"])
    flat = {k: sorted(v["findings"]) for k, v in der.items() if k.endswith(":flat") and v["findings"]}
    hier = {k: sorted(v["findings"]) for k, v in der.items() if k.endswith(":hier") and v["findings"]}
    count = lambda part: sum(len(x) for k, v in der.items() if k.endswith(part) for x in v["findings"].values())  # noqa: E731
    sp, _ = magio.run_extract(tech, wd, name)
    ref = magio.reference_netlist(name, res["devices"])
    (wd / f"{name}_ref.spice").write_text(ref)
    ok, log, rep = magio.run_lvs(wd, name, f"{name}.spice", f"{name}_ref.spice")
    same = magio.spice_devices(sp) == magio.spice_devices(ref)
    return {"drc_errors": n_drc, "drc_abut": n1, "drc_taps": n2, "drc_list": errs[:20],
            "derived_flat": count(":flat"), "derived_hier": count(":hier"), "derived_flat_rules": flat,
            "derived_hier_rules": hier, "lvs_unique_no_property_error": ok, "devices_equal": same,
            "lvs_match": ok and same, "seconds": round(time.time() - t, 1)}
