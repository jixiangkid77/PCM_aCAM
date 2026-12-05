"""Check of the layers that magic generates when it writes GDS (NPC, NSDM, PSDM, LVTN, the contact cuts) against the
SkyWater periphery rules.

The magic deck of the technology file checks the drawn layers. NPC, NSDM, PSDM and LVTN are made only when magic
writes GDS (the cifoutput section of the technology file: NPC around poly contacts, NSDM and PSDM around diffusion
with bridges and a closing, LVTN around low-Vt gates), and the deck does not check them. The contact cuts (licon,
mcon, via) are also made then, per cell in a hierarchical GDS. This module writes the GDS of an array with magic, once
hierarchical and once flattened, merges every shape of a layer and checks the merged layers with KLayout.

Rule values (um, um^2) are those of the SkyWater SKY130 periphery rules,
https://skywater-pdk.readthedocs.io/en/main/rules/periphery.html (read 2026-12-05 and 2026-12-06). Checked (RULES):
every rule of the tables npc, n/psd and lvtn, and every rule of the other tables that involves NPC, NSDM, PSDM or LVTN
(licon.9, licon.13, poly.1b), for the devices these cells have; and the rules on the contact cuts: their size and
spacing (licon.1, licon.2, ct.1, ct.2, via.1a, via.2), their enclosure by the layers around them (licon.4, licon.5a,
licon.5c, licon.6, licon.7, licon.8, licon.8a, licon.15, li.5, ct.4, m1.4, m1.5, via.4a, via.5a, m2.4, m2.5) and
their spacing to gates and diffusion (licon.11, licon.14, licon.16, licon.17). Not checked, because these cells have
no such layers or devices: npc.5 (slotted licon), n/psd.6 and licon.5b (butting diffusion and tap), lvtn.9 (HVTP),
lvtn.12 (areaid.ce), licon.10 (varactor), licon.11a (areaid.sc), licon.19 (HV varactor); not checked otherwise:
licon.12 (largest source/drain width without a contact). lvtn.3b (spacing of LVTN to a pfet along its source/drain
direction) is checked in every direction. "One of two adjacent sides" (licon.5c, licon.7, licon.8a, li.5, m1.5,
via.5a, m2.5) is checked as: the larger enclosure on both sides in x, or on both sides in y.

Diffusion types follow the wells: diffusion outside the n-well and tap inside it are n-type, diffusion inside the
n-well and tap outside it are p-type. This holds for these cells and their tap columns.
"""
import json
from pathlib import Path

import klayout.db as kdb

from .magic_io import run_magic

LAYERS = {"nwell": (64, 20), "diff": (65, 20), "tap": (65, 44), "poly": (66, 20), "licon": (66, 44), "li": (67, 20),
          "mcon": (67, 44), "met1": (68, 20), "via": (68, 44), "met2": (69, 20), "npc": (95, 20), "nsdm": (93, 44),
          "psdm": (94, 20), "lvtn": (125, 44)}

RULES = [
    ("npc.1", "width of NPC", 0.27),
    ("npc.2", "spacing of NPC to NPC", 0.27),
    ("npc.4", "spacing (no overlap) of NPC to gate", 0.09),
    ("licon.13", "spacing (no overlap) of NPC to licon on diff or tap", 0.09),
    ("licon.15", "enclosure of a poly licon by NPC (licon.18: NPC must enclose poly licon)", 0.10),
    ("n/psd.1", "width of NSDM (PSDM)", 0.38),
    ("n/psd.2", "spacing of NSDM (PSDM) to NSDM (PSDM)", 0.38),
    ("n/psd.5a", "enclosure of diff by NSDM (PSDM)", 0.125),
    ("n/psd.5b", "enclosure of tap by NSDM (PSDM)", 0.125),
    ("n/psd.7", "spacing of NSDM (PSDM) to diff or tap of the opposite type", 0.13),
    ("n/psd.8", "NSDM (PSDM) must not overlap diff or tap of the opposite type", 0.0),
    ("n/psd.9", "diff and tap must be inside the implant of their type", 0.0),
    ("n/psd.10a", "area of NSDM", 0.265),
    ("n/psd.10b", "area of PSDM", 0.255),
    ("n/psd.11", "area of NSDM (PSDM) holes", 0.265),
    ("licon.9", "spacing (no overlap) of a poly licon to PSDM", 0.11),
    ("lvtn.1a", "width of LVTN", 0.38),
    ("lvtn.2", "spacing of LVTN to LVTN", 0.38),
    ("lvtn.3a", "spacing of LVTN to a gate outside it", 0.18),
    ("lvtn.3b", "spacing of LVTN to a pfet (every direction)", 0.235),
    ("lvtn.4b", "enclosure of a gate by LVTN", 0.18),
    ("lvtn.10", "enclosure of LVTN by the n-well, where LVTN overlaps the n-well", 0.38),
    ("lvtn.13", "area of LVTN", 0.265),
    ("lvtn.14", "area of LVTN holes", 0.265),
    ("poly.1b", "channel length (poly width) of a pfet overlapping LVTN", 0.35),
    ("licon.1", "size of licon (exact)", 0.17),
    ("licon.2", "spacing of licon to licon", 0.17),
    ("licon.4", "licon must overlap li and (poly or diff or tap)", 0.0),
    ("licon.5a", "enclosure of licon by diff", 0.04),
    ("licon.5c", "enclosure of licon by diff on one of two adjacent sides", 0.06),
    ("licon.6", "licon cannot straddle tap", 0.0),
    ("licon.7", "enclosure of licon by one of two adjacent edges of an isolated tap", 0.12),
    ("licon.8", "enclosure of a poly licon by poly", 0.05),
    ("licon.8a", "enclosure of a poly licon by poly on one of two adjacent sides", 0.08),
    ("licon.11", "spacing of licon on diff or tap to a gate", 0.055),
    ("licon.14", "spacing of a poly licon to diff or tap", 0.19),
    ("licon.16", "every source/drain region and every tap encloses at least one licon", 0.0),
    ("licon.17", "licon may not overlap both poly and (diff or tap)", 0.0),
    ("li.5", "enclosure of licon by li on one of two adjacent sides", 0.08),
    ("ct.1", "size of mcon (exact)", 0.17),
    ("ct.2", "spacing of mcon to mcon", 0.19),
    ("ct.4", "enclosure of mcon by li", 0.0),
    ("m1.4", "enclosure of mcon by met1", 0.03),
    ("m1.5", "enclosure of mcon by met1 on one of two adjacent sides", 0.06),
    ("via.1a", "size of via (exact)", 0.15),
    ("via.2", "spacing of via to via", 0.17),
    ("via.4a", "enclosure of via by met1", 0.055),
    ("via.5a", "enclosure of via by met1 on one of two adjacent sides", 0.085),
    ("m2.4", "enclosure of via by met2", 0.055),
    ("m2.5", "enclosure of via by met2 on one of two adjacent sides", 0.085),
]
VALUE = {r: v for r, _, v in RULES}
CUTS = (("licon", "licon.1", "licon.2"), ("mcon", "ct.1", "ct.2"), ("via", "via.1a", "via.2"))


def write_gds(tech, wd, array, flat):
    """GDS of an array as magic writes it: hierarchical, or after flattening the array into one cell."""
    name = f"{array}_flatgds" if flat else array
    gds = Path(wd, f"{name}.gds")
    if gds.exists():
        gds.unlink()
    lines = ["drc off", f"load {array}"]
    if flat:
        lines += ["select top cell", "expand", f"flatten {name}", f"load {name}"]
    lines += [f"gds write {name}", "quit -noprompt"]
    Path(wd, f"gds_{name}.tcl").write_text("\n".join(lines) + "\n")
    _, log = run_magic(tech, wd, f"gds_{name}.tcl", timeout=1800)
    if not gds.exists():
        raise RuntimeError(f"magic wrote no GDS for {name}: {log[-2000:]}")
    return gds


def read_layers(gds):
    """Every layer of LAYERS from all cells of a GDS, merged."""
    ly = kdb.Layout()
    ly.read(str(gds))
    top = ly.top_cell()
    r = {}
    for k, (a, b) in LAYERS.items():
        li = ly.find_layer(a, b)
        r[k] = kdb.Region(top.begin_shapes_rec(li)) if li is not None else kdb.Region()
        r[k].merge()
    return r, ly.dbu


def one_side_pair(cuts, around, v):
    """Cuts whose enclosure by `around` is below v on a side in x and on a side in y (i.e. not v on both sides in x
    and not v on both sides in y)."""
    strips = {s: kdb.Region() for s in "lrbt"}
    for s in strips.values():
        s.merged_semantics = False
    boxes = [p.bbox() for p in cuts.each()]
    for b in boxes:
        strips["l"].insert(kdb.Box(b.left - v, b.bottom, b.left, b.top))
        strips["r"].insert(kdb.Box(b.right, b.bottom, b.right + v, b.top))
        strips["b"].insert(kdb.Box(b.left, b.bottom - v, b.right, b.bottom))
        strips["t"].insert(kdb.Box(b.left, b.top, b.right, b.top + v))
    key = lambda q: (q.left, q.bottom, q.right, q.top)  # noqa: E731
    ok = {s: {key(q.bbox()) for q in reg.inside(around).each()} for s, reg in strips.items()}
    bad = []
    for b in boxes:
        x = (b.left - v, b.bottom, b.left, b.top) in ok["l"] and (b.right, b.bottom, b.right + v, b.top) in ok["r"]
        y = (b.left, b.bottom - v, b.right, b.bottom) in ok["b"] and (b.left, b.top, b.right, b.top + v) in ok["t"]
        if not (x or y):
            bad.append(b)
    return bad


def findings(r, dbu):
    """Findings per rule: bounding box (um) and the distance (um) or area (um^2) found."""
    um = lambda v: int(round(v / dbu))  # noqa: E731
    box = lambda b: [round(b.left * dbu, 4), round(b.bottom * dbu, 4), round(b.right * dbu, 4), round(b.top * dbu, 4)]  # noqa: E731
    out = {}

    def pairs(rule, ep):
        items = [box(e.bbox()) + [round(e.distance() * dbu, 4)] for e in ep.each()]
        if items:
            out.setdefault(rule, []).extend(items)

    def polys(rule, reg):
        items = [box(p.bbox()) for p in reg.each()]
        if items:
            out.setdefault(rule, []).extend(items)

    def boxes(rule, bs):
        if bs:
            out.setdefault(rule, []).extend(box(b) for b in bs)

    def small(rule, reg, amin):
        items = [box(p.bbox()) + [round(p.area() * dbu * dbu, 4)] for p in reg.each() if p.area() * dbu * dbu < amin]
        if items:
            out.setdefault(rule, []).extend(items)

    nd, pd = r["diff"] - r["nwell"], r["diff"] & r["nwell"]
    nt, pt = r["tap"] & r["nwell"], r["tap"] - r["nwell"]
    dt = r["diff"] + r["tap"]
    gate = r["poly"] & r["diff"]
    lvt_gate, other_gate, pfet = gate & r["lvtn"], gate - r["lvtn"], gate & r["nwell"]
    lic = r["licon"]
    poly_lic = lic.overlapping(r["poly"]).not_overlapping(dt)        # contact cuts on poly
    dt_lic = lic.overlapping(dt)                                      # contact cuts on diff or tap
    diff_lic, tap_lic = lic.overlapping(r["diff"]), lic.overlapping(r["tap"])
    # NPC
    pairs("npc.1", r["npc"].width_check(um(VALUE["npc.1"])))
    pairs("npc.2", r["npc"].space_check(um(VALUE["npc.2"])))
    pairs("npc.4", r["npc"].separation_check(gate, um(VALUE["npc.4"])))
    polys("npc.4", r["npc"] & gate)
    pairs("licon.13", r["npc"].separation_check(dt_lic, um(VALUE["licon.13"])))
    polys("licon.13", r["npc"] & dt_lic)
    pairs("licon.15", r["npc"].enclosing_check(poly_lic, um(VALUE["licon.15"])))
    polys("licon.15", poly_lic.not_inside(r["npc"]))
    # NSDM, PSDM
    for imp, own, opp, tag, amin in (("nsdm", (nd, nt), pd + pt, "NSDM", "n/psd.10a"),
                                     ("psdm", (pd, pt), nd + nt, "PSDM", "n/psd.10b")):
        reg = r[imp]
        pairs(f"n/psd.1:{tag}", reg.width_check(um(VALUE["n/psd.1"])))
        pairs(f"n/psd.2:{tag}", reg.space_check(um(VALUE["n/psd.2"])))
        pairs(f"n/psd.5a:{tag}", reg.enclosing_check(own[0], um(VALUE["n/psd.5a"])))
        pairs(f"n/psd.5b:{tag}", reg.enclosing_check(own[1], um(VALUE["n/psd.5b"])))
        pairs(f"n/psd.7:{tag}", reg.separation_check(opp, um(VALUE["n/psd.7"])))
        polys(f"n/psd.8:{tag}", reg & opp)
        polys(f"n/psd.9:{tag}", (own[0] + own[1]) - reg)
        small(f"{amin}:{tag}", reg, VALUE[amin])
        small(f"n/psd.11:{tag}", reg.holes(), VALUE["n/psd.11"])
    polys("NSDM and PSDM overlap", r["nsdm"] & r["psdm"])
    pairs("licon.9", r["psdm"].separation_check(poly_lic, um(VALUE["licon.9"])))
    polys("licon.9", r["psdm"] & poly_lic)
    # LVTN
    lv = r["lvtn"]
    pairs("lvtn.1a", lv.width_check(um(VALUE["lvtn.1a"])))
    pairs("lvtn.2", lv.space_check(um(VALUE["lvtn.2"])))
    pairs("lvtn.3a", lv.separation_check(other_gate, um(VALUE["lvtn.3a"])))
    pairs("lvtn.3b", lv.separation_check(pfet, um(VALUE["lvtn.3b"])))
    pairs("lvtn.4b", lv.enclosing_check(lvt_gate, um(VALUE["lvtn.4b"])))
    lv_in = lv.overlapping(r["nwell"])
    pairs("lvtn.10", r["nwell"].enclosing_check(lv_in, um(VALUE["lvtn.10"])))
    polys("lvtn.10", lv_in - r["nwell"])
    small("lvtn.13", lv, VALUE["lvtn.13"])
    small("lvtn.14", lv.holes(), VALUE["lvtn.14"])
    pairs("poly.1b", pfet.overlapping(lv).width_check(um(VALUE["poly.1b"])))
    # contact cuts: size and spacing
    for layer, size_rule, space_rule in CUTS:
        s = um(VALUE[size_rule])
        bad = [p for p in r[layer].each() if not (p.is_box() and p.bbox().width() == s and p.bbox().height() == s)]
        if bad:
            out[size_rule] = [box(p.bbox()) for p in bad]
        pairs(space_rule, r[layer].space_check(um(VALUE[space_rule])))
    # licon
    polys("licon.4", lic.not_overlapping(r["li"]) + lic.not_overlapping(r["poly"] + dt))
    pairs("licon.5a", r["diff"].enclosing_check(diff_lic, um(VALUE["licon.5a"])))
    polys("licon.5a", diff_lic.not_inside(r["diff"]))
    boxes("licon.5c", one_side_pair(diff_lic, r["diff"], um(VALUE["licon.5c"])))
    polys("licon.6", tap_lic.not_inside(r["tap"]))
    boxes("licon.7", one_side_pair(tap_lic, r["tap"], um(VALUE["licon.7"])))
    pairs("licon.8", r["poly"].enclosing_check(poly_lic, um(VALUE["licon.8"])))
    polys("licon.8", poly_lic.not_inside(r["poly"]))
    boxes("licon.8a", one_side_pair(poly_lic, r["poly"], um(VALUE["licon.8a"])))
    pairs("licon.11", dt_lic.separation_check(gate, um(VALUE["licon.11"])))
    polys("licon.11", dt_lic & gate)
    pairs("licon.14", poly_lic.separation_check(dt, um(VALUE["licon.14"])))
    polys("licon.16", (r["diff"] - r["poly"]).not_covering(lic) + r["tap"].not_covering(lic))
    polys("licon.17", lic.overlapping(r["poly"]).overlapping(dt))
    polys("li.5", lic.not_inside(r["li"]))
    boxes("li.5", one_side_pair(lic.inside(r["li"]), r["li"], um(VALUE["li.5"])))
    # mcon and via
    polys("ct.4", r["mcon"].not_inside(r["li"]))
    pairs("m1.4", r["met1"].enclosing_check(r["mcon"], um(VALUE["m1.4"])))
    polys("m1.4", r["mcon"].not_inside(r["met1"]))
    boxes("m1.5", one_side_pair(r["mcon"].inside(r["met1"]), r["met1"], um(VALUE["m1.5"])))
    pairs("via.4a", r["met1"].enclosing_check(r["via"], um(VALUE["via.4a"])))
    polys("via.4a", r["via"].not_inside(r["met1"]))
    boxes("via.5a", one_side_pair(r["via"].inside(r["met1"]), r["met1"], um(VALUE["via.5a"])))
    pairs("m2.4", r["met2"].enclosing_check(r["via"], um(VALUE["m2.4"])))
    polys("m2.4", r["via"].not_inside(r["met2"]))
    boxes("m2.5", one_side_pair(r["via"].inside(r["met2"]), r["met2"], um(VALUE["m2.5"])))
    return out


def check_arrays(tech, wd, arrays):
    """Write and check the GDS of every array, hierarchical and flattened. Returns the number of findings and the
    results (also written to derived.json). Raises if a layer the check needs is empty: the check would see nothing."""
    res, n = {}, 0
    for a in arrays:
        for flat in (False, True):
            r, dbu = read_layers(write_gds(tech, wd, a, flat))
            area = {k: round(v.area() * dbu * dbu, 4) for k, v in r.items()}
            area["gate"] = round((r["poly"] & r["diff"]).area() * dbu * dbu, 4)
            empty = [k for k, v in area.items() if v <= 0]
            if empty:
                raise RuntimeError(f"derived-layer check of {a} ({'flat' if flat else 'hier'}): empty {empty}")
            f = findings(r, dbu)
            res[f"{a}:{'flat' if flat else 'hier'}"] = {"findings": f, "area_um2": area}
            n += sum(len(v) for v in f.values())
    Path(wd, "derived.json").write_text(json.dumps({"rules": RULES, "arrays": res}, indent=1) + "\n")
    return n, res
