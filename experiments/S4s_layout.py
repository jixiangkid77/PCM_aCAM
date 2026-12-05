"""S4s: DRC- and LVS-clean sky130 layouts of the U and M cells of the decided groups, and the area ratios they give.

Every co-design step counts the area of a 6T2M cell as the sum of its six transistor footprints, (L + 0.58)(W + 0.26)
um^2 each. After the S4r run, S4r_posthoc_area.py bounded with simple models how the ratios M/U of the selected cells
move when a layout adds spacing, wells, contacts and wiring. This experiment draws every distinct cell of those groups
(the U and the M of 146 groups, 56 cells) with one generator, checks each layout with the magic DRC deck in mirrored
arrays and with netgen LVS against its netlist, and compares the cell areas.

The generator (src/pcm_acam/sky130_layout) and its search are described in experiments/S4s_protocol.md. Per cell it
enumerates the variants of one floorplan family, routes them in the order of their device-placement area and keeps
the smallest layout that passes the checks. U and M cells go through the same code with the same settings.
Amendment 2 of the protocol: both DRC arrays use drc(full); the layers magic generates are checked in the GDS of both
arrays (sky130_layout/derived.py; the flattened GDS decides, the hierarchical GDS is the sensitivity S2); LVS passes on
a unique match without property errors and with the extracted sizes equal to the reference; control R5.
Amendment 3: derived.py checks every rule on the generated layers and the contact cuts that applies to these cells
(50 rules); LVS also requires equivalent pin lists; R5 also expects licon.13; the S2 layouts are stored.

Usage (from the repository root):
    python3 experiments/S4s_layout.py --out results/S4s_<YYYYMMDD_HHMM> [--smoke] [--work DIR] [--jobs 2]
"""
import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

from pcm_acam.io_utils import environment_info, make_logger, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.sky130_layout import derived, geom, magic_io, plot, search  # noqa: E402
import S4r_posthoc_area as AREA  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S4s_config.json"
CFG = json.loads(CFG_PATH.read_text())
TECH = ROOT / CFG["tools"]["tech"]
PKG = ROOT / "src" / "pcm_acam" / "sky130_layout"


def inputs_sha256() -> dict:
    files = [CFG_PATH, ROOT / "experiments" / "S4s_protocol.md", Path(__file__).resolve(), TECH,
             ROOT / CFG["inputs"]["area"], ROOT / "experiments" / "S4r_posthoc_area.py",
             ROOT / "experiments" / "E3b_config.json"] + sorted(PKG.glob("*.py"))
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def sizes_nm(ks: str, inv: dict) -> dict:
    """Design sizes of the six transistors of a cell key, snapped to the 5 nm grid (nm)."""
    d = AREA.devices(ks, inv)
    s = geom.snap
    return {"wd": s(d["div"][0]), "ld": s(d["div"][1]), "wp": s(d["pd"][0]), "lp": s(d["pd"][1]),
            "wn": s(d["inv_n"][0]), "ln": s(d["inv_n"][1]), "wpp": s(d["inv_p"][0]), "lpp": s(d["inv_p"][1])}


def tool_versions() -> dict:
    mg = subprocess.run(["magic", "--version"], capture_output=True, text=True).stdout.strip()
    ng = subprocess.run(["netgen-lvs", "-batch", "quit"], capture_output=True, text=True)
    ngv = (ng.stdout + ng.stderr).split("compiled")[0].replace("Netgen", "").strip()
    return {"magic": mg, "netgen": ngv}


def drawn_vs_design(res: dict, sizes: dict) -> dict:
    """Total drawn width and length of every device against its design value (nm)."""
    want = {"D": (sizes["wd"], sizes["ld"]), "N": (sizes["wn"], sizes["ln"]), "P": (sizes["wp"], sizes["lp"]),
            "PM": (sizes["wpp"], sizes["lpp"])}
    tot = {}
    for d in res["devices"]:
        if d["type"] == "pfet":
            key = ("PM", "Y")
        elif d["type"] == "nfetlvt":
            key = ("P", d["g"])
        elif d["g"] == "DL":
            key = ("D", d["d"] if d["d"] not in ("VGND",) else d["s"])
        else:
            key = ("N", "Y")
        t = tot.setdefault(key, {"w": 0, "l": set(), "fingers": 0})
        t["w"] += d["w"]
        t["l"].add(d["l"])
        t["fingers"] += 1
    out = {}
    worst = 0
    for (grp, net), t in sorted(tot.items()):
        w0, l0 = want[grp]
        dw = t["w"] - w0
        out[f"{grp}:{net}"] = {"fingers": t["fingers"], "w_drawn": t["w"], "w_design": w0, "l_drawn": sorted(t["l"]),
                               "l_design": l0}
        worst = max(worst, abs(dw))
        if t["l"] != {l0}:
            worst = max(worst, 10 ** 6)
    expected_keys = {"D:X", "D:Y", "N:Y", "P:X", "P:Z", "PM:Y"}
    return {"devices": out, "max_abs_dw_nm": worst, "all_present": set(out) == expected_keys}


def gds_and_plot(name: str, src_dir: Path, dst_dir: Path, res: dict, title: str) -> None:
    (dst_dir / "gds.tcl").write_text(f"drc off\nload {name}\ngds write {name}.gds\nquit -noprompt\n")
    for f in (f"{name}.mag", f"{name}_tap.mag", f"{name}_arr.mag", f"{name}_tarr.mag"):
        shutil.copy(src_dir / f, dst_dir / f)
    magic_io.run_magic(TECH, dst_dir, "gds.tcl")
    for f in (f"{name}.spice", f"{name}_ref.spice", "lvs_report.txt", "lvs_setup.tcl", f"drc_{name}_arr.tcl",
              f"drc_{name}_tarr.tcl", f"drc_{name}_arr.log", f"drc_{name}_tarr.log", "ext.log", "derived.json"):
        if (src_dir / f).exists():
            shutil.copy(src_dir / f, dst_dir / f)
    plot.draw(res["shapes"], res["w"], res["h"], dst_dir / f"{name}.png", title)


def cell_job(args):
    """Search one cell; returns its record (and the layout of the chosen variant)."""
    name, ks, sizes, work = args
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    t0 = time.time()
    best, tried, n_var, sec = search.best_layout(sizes, str(TECH), work, name, max_routed=CFG["search"]["max_routed"])
    rec = {"name": name, "cell": ks, "sizes_nm": sizes, "variants": n_var, "tried": tried, "seconds": round(sec, 1)}
    if best is None:
        rec["clean"] = False
        return rec, None
    res = best["res"]
    rec.update({"clean": True, "variant": best["key"], "variant_fields": best["variant"], "w_nm": res["w"],
                "h_nm": res["h"], "area_um2": res["w"] * res["h"] / 1e6, "dir": best["dir"],
                "drawn": drawn_vs_design(res, sizes)})
    chk = best["check"]
    rec["checks_of_kept_layout"] = {k: chk[k] for k in ("drc_abut", "drc_taps", "derived_flat", "derived_hier",
                                                        "derived_hier_rules", "lvs_unique_no_property_error",
                                                        "devices_equal")}
    if chk["derived_hier"]:
        # S2: the same search, with the hierarchical GDS of both arrays also required to be clean
        b2, tried2, _, sec2 = search.best_layout(sizes, str(TECH), str(Path(work) / "S2"), name,
                                                 max_routed=CFG["search"]["max_routed"], hier=True)
        rec["S2"] = {"clean": b2 is not None, "tried": tried2, "seconds": round(sec2, 1)}
        if b2 is not None:
            rec["S2"].update({"variant": b2["key"], "w_nm": b2["res"]["w"], "h_nm": b2["res"]["h"],
                              "area_um2": b2["res"]["w"] * b2["res"]["h"] / 1e6, "dir": b2["dir"]})
            res["_S2"] = b2["res"]
    res["_dir"] = best["dir"]
    rec["controls"] = controls(name, res, Path(work) / "controls")
    return rec, res


def plant_site(res: dict):
    """A 0.17 um li square 0.10 um from one li shape and at least 0.17 um from every other li-plane shape, inside the
    cell: beside, above or below the first li shape (sorted by position) that has room. None if there is none."""
    plane = [s for s in res["shapes"] if s.layer in geom.PLANE["li"]]

    def gap(r, s):
        return max(s.x0 - r.x1, r.x0 - s.x1, s.y0 - r.y1, r.y0 - s.y1)

    for a in sorted((s for s in plane if s.layer == "locali"), key=lambda s: (s.x0, s.y0, s.x1, s.y1)):
        for (x0, y0) in ((a.x1 + 100, a.y0), (a.x0 - 270, a.y0), (a.x0, a.y1 + 100), (a.x0, a.y0 - 270)):
            r = geom.Rect("locali", x0, y0, x0 + 170, y0 + 170, None)
            inside = 85 <= r.x0 and r.x1 <= res["w"] - 85 and 85 <= r.y0 and r.y1 <= res["h"] - 85
            if inside and gap(r, a) == 100 and all(gap(r, s) >= 170 for s in plane if s is not a):
                return r
    return None


def controls(name: str, res: dict, work: Path) -> dict:
    """R3, R4 for one layout: the checks find a planted error. R3 plants a li square 0.10 um from a li shape and runs
    the DRC (drc(full)) of the abutment array; R4 swaps X and Y at one divider in the reference netlist and runs LVS."""
    from pcm_acam.sky130_layout.verify import labels_for
    out = {}
    d3 = work / "control_drc"
    d3.mkdir(parents=True, exist_ok=True)
    bad = plant_site(res)
    out["R3_planted"] = list(bad) if bad else None
    shapes = res["shapes"] + ([bad] if bad else [])
    magic_io.write_cell(TECH, d3, name, shapes, labels_for(res))
    tap = magic_io.tap_shapes(res["h"], res["nwell_y0"], res["y_ml"], [s for s in shapes if s.layer == "metal3"])
    magic_io.write_cell(TECH, d3, name + "_tap", tap, [])
    magic_io.write_array(d3, name + "_arr", name, res["w"], res["h"], magic_io.mag_bbox(shapes), name + "_tap",
                         magic_io.mag_bbox(tap))
    n, errs, _ = magic_io.run_drc(TECH, d3, name + "_arr", style="full")
    out["R3_drc_planted_errors"] = n
    out["R3_messages"] = sorted({e[1] for e in errs})
    out["R3"] = bad is not None and n > 0 and any("li.3" in m for m in out["R3_messages"])
    d4 = work / "control_lvs"
    d4.mkdir(parents=True, exist_ok=True)
    shutil.copy(Path(res["_dir"]) / f"{name}.spice", d4 / f"{name}.spice")
    devs = [dict(x) for x in res["devices"]]
    for x in devs:
        if x["g"] == "DL" and "X" in (x["d"], x["s"]):
            x["d"], x["s"] = ("Y" if x["d"] == "X" else x["d"]), ("Y" if x["s"] == "X" else x["s"])
            break
    (d4 / f"{name}_ref.spice").write_text(magic_io.reference_netlist(name, devs))
    ok, _, _ = magic_io.run_lvs(d4, name, f"{name}.spice", f"{name}_ref.spice")
    out["R4_lvs_match_with_planted_swap"] = ok
    out["R4"] = not ok
    return out


# R5 (amendment 2): in the stored layouts of the first amended main run, the check of the generated layers finds what the
# post hoc checks of that run found (results/S4s_20261205_2250/posthoc_checks).
R5_CELLS = ROOT / "results" / "S4s_20261205_2250" / "cells"
R5_EXPECT = {"c55": [("c55_arr:flat", "npc.2"), ("c55_tarr:flat", "npc.2")],
             "c17": [("c17_tarr:flat", "n/psd.1:NSDM")],
             "c23": [("c23_arr:hier", "npc.2")],
             # amendment 3: licon.13, as NPC overlapping a diffusion contact (c01), NPC 0.046 um from one (c14) and
             # NPC merged across two cells 0.045 um from one (c52, flattened abutment array only)
             "c01": [("c01_arr:flat", "licon.13")],
             "c14": [("c14_arr:flat", "licon.13")],
             "c52": [("c52_arr:flat", "licon.13")]}


def derived_control(work: Path) -> dict:
    """R5: NPC spacing in c55 (flattened GDS of both arrays), the NSDM sliver in the tap array of c17 (flattened), NPC
    spacing across the cell boundary of c23 (hierarchical abutment array) and licon.13 in c01, c14 and c52 (flattened
    abutment array) are found again."""
    out = {}
    for name, expect in R5_EXPECT.items():
        wd = work / "control_derived" / name
        wd.mkdir(parents=True, exist_ok=True)
        for f in (f"{name}.mag", f"{name}_tap.mag", f"{name}_arr.mag", f"{name}_tarr.mag"):
            shutil.copy(R5_CELLS / name / f, wd / f)
        _, res = derived.check_arrays(TECH, wd, [name + "_arr", name + "_tarr"])
        out[name] = {"expected": [f"{a} {r}" for a, r in expect],
                     "found": {k: sorted(v["findings"]) for k, v in res.items() if v["findings"]},
                     "pass": all(r in res[a]["findings"] for a, r in expect)}
    return out


def area_s2(rec: dict):
    """Area of a cell under S2: the S2 layout where the kept layout has hierarchical findings, else the kept one."""
    if "S2" not in rec:
        return rec["area_um2"]
    return rec["S2"]["area_um2"] if rec["S2"]["clean"] else None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--work", default=None)
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    out = ROOT / a.out
    if out.exists():
        print(f"{out} exists; refusing to overwrite")
        return 2
    out.mkdir(parents=True)
    work = Path(a.work) if a.work else Path(tempfile.mkdtemp(prefix="S4s_work_"))
    work.mkdir(parents=True, exist_ok=True)
    log = make_logger(out / "run.log")
    sha = inputs_sha256()
    write_json(out / "run_info.json", {"experiment": "S4s", "smoke": a.smoke, "start_jst": now_jst().isoformat(
        timespec="seconds"), "environment": environment_info(), "tools": tool_versions(), "sha256": sha,
        "work_dir_name": work.name})
    shutil.copy(CFG_PATH, out / "config_used.json")

    # Checks before the layouts
    checks = {}
    area = json.loads((ROOT / CFG["inputs"]["area"]).read_text())
    inv = AREA.inverters()
    groups = area["groups"]
    cells = sorted({g[r] for g in groups for r in ("U", "M")})
    bad = []
    for g in groups:
        rr = AREA.area(AREA.devices(g["M"], inv)) / AREA.area(AREA.devices(g["U"], inv))
        if abs(rr - g["ratio"]) > 1e-12:
            bad.append(g["set"] + " " + g["group"])
    checks["R1"] = {"groups": len(groups), "cells": len(cells), "ratio_mismatches": bad,
                    "pass": not bad and len(groups) == CFG["expected_groups"] and len(cells) == CFG["expected_cells"]}
    tv = tool_versions()
    manifest = json.loads((TECH.parent / "MANIFEST.json").read_text())
    tech_ok = sha256_file(TECH) == CFG["tools"]["tech_sha256"] == manifest["sha256_sky130A.tech"]
    checks["R2"] = {"tools": tv, "tech_sha256_ok": tech_ok,
                    "pass": tv["magic"] == CFG["tools"]["magic"] and tv["netgen"] == CFG["tools"]["netgen"] and tech_ok}
    log(f"R1 {checks['R1']['pass']} ({len(groups)} groups, {len(cells)} cells); R2 {checks['R2']['pass']} {tv}")
    if not (checks["R1"]["pass"] and checks["R2"]["pass"]):
        write_json(out / "decision.json", {"checks": checks, "decided": False})
        log("checks R1/R2 failed; no layouts")
        return 1

    ctl5 = derived_control(work)
    checks["R5"] = all(v["pass"] for v in ctl5.values())
    checks["R5_detail"] = ctl5
    log(f"R5 {checks['R5']} " + str({n: v["found"] for n, v in ctl5.items()}))

    if a.smoke:
        cells = [c for c in cells if c in CFG["smoke_cells"]]
    names = {ks: f"c{k:02d}" for k, ks in enumerate(sorted({g[r] for g in groups for r in ("U", "M")}))}
    jobs = [(names[ks], ks, sizes_nm(ks, inv), str(work / names[ks])) for ks in cells]
    log(f"{len(jobs)} cells, {a.jobs} jobs, work directory {work.name}")
    records, layouts = {}, {}
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for rec, res in ex.map(cell_job, jobs):
            records[rec["cell"]] = rec
            if res is not None:
                layouts[rec["cell"]] = res
            log(f"{rec['name']} {rec['cell']}: clean={rec['clean']} area={rec.get('area_um2')} "
                f"{rec.get('variant')} routed {len(rec['tried'])} of {rec['variants']} ({rec['seconds']} s)"
                + (f"; S2 area={rec['S2'].get('area_um2')} {rec['S2'].get('variant')}" if "S2" in rec else ""))

    # Controls on every layout (amendment 1)
    ctl = {ks: records[ks]["controls"] for ks in cells if records[ks].get("clean")}
    checks["R3"] = bool(ctl) and all(c["R3"] for c in ctl.values())
    checks["R4"] = bool(ctl) and all(c["R4"] for c in ctl.values())
    checks["R3_failed_cells"] = [names[k] for k, c in ctl.items() if not c["R3"]]
    checks["R4_failed_cells"] = [names[k] for k, c in ctl.items() if not c["R4"]]
    log(f"controls on {len(ctl)} layouts: R3 {checks['R3']} {checks['R3_failed_cells']}; "
        f"R4 {checks['R4']} {checks['R4_failed_cells']}")
    checks_pass = checks["R1"]["pass"] and checks["R2"]["pass"] and checks["R3"] and checks["R4"] and checks["R5"]

    # Outputs of the chosen layouts
    cdir = out / "cells"
    cdir.mkdir()
    for ks in cells:
        rec = records[ks]
        if ks in layouts:
            d = cdir / rec["name"]
            d.mkdir()
            title = f"{rec['name']} {ks}  {rec['w_nm'] / 1000:.2f} x {rec['h_nm'] / 1000:.2f} um"
            gds_and_plot(rec["name"], Path(rec["dir"]), d, layouts[ks], title)
            rec["files"] = sorted(p.name for p in d.iterdir() if p.is_file())
            if rec.get("S2", {}).get("clean"):
                d2 = d / "S2"
                d2.mkdir()
                r2 = layouts[ks]["_S2"]
                gds_and_plot(rec["name"], Path(rec["S2"]["dir"]), d2, r2,
                             f"{rec['name']} S2  {r2['w'] / 1000:.2f} x {r2['h'] / 1000:.2f} um")
                rec["S2"]["files"] = sorted(p.name for p in d2.iterdir())
        fp = AREA.area(AREA.devices(ks, inv))
        rec["footprint_um2"] = fp
        if rec.get("clean"):
            rec["utilisation"] = fp / rec["area_um2"]
            w_um = rec["w_nm"] / 1000
            n_tap = max(1, math.floor((CFG["sensitivity"]["tap_pitch_max_um"] - CFG["sensitivity"]["tap_column_um"])
                                      / w_um))
            rec["cells_per_tap_column"] = n_tap
            rec["area_with_taps_um2"] = rec["h_nm"] / 1000 * (w_um + CFG["sensitivity"]["tap_column_um"] / n_tap)
    write_json(out / "cells.json", {"cells": [records[ks] for ks in cells]})

    # Groups and decisions
    thr = CFG["criteria"]["ratio_threshold"]
    grows = []
    for g in groups:
        u, m = records.get(g["U"]), records.get(g["M"])
        if not (u and m and u.get("clean") and m.get("clean")):
            continue
        lr = m["area_um2"] / u["area_um2"]
        tr = m["area_with_taps_um2"] / u["area_with_taps_um2"]
        u2, m2 = area_s2(u), area_s2(m)
        r2 = m2 / u2 if (u2 is not None and m2 is not None) else None
        grows.append({"set": g["set"], "group": g["group"], "U": g["U"], "M": g["M"], "footprint_ratio": g["ratio"],
                      "layout_ratio": lr, "layout_ratio_with_taps": tr, "footprint_le": g["ratio"] <= thr,
                      "layout_le": lr <= thr, "with_taps_le": tr <= thr, "layout_ratio_S2": r2,
                      "S2_le": (r2 <= thr) if r2 is not None else None})
    write_json(out / "groups.json", {"groups": grows})
    dec = {"checks": checks, "checks_pass": bool(checks_pass)}
    missing = [ks for ks in cells if not records[ks].get("clean")]
    dec["Q1"] = "LAYOUTS_CLEAN" if not missing else "LAYOUTS_MISSING_" + ",".join(names[k] for k in missing)
    q2 = {}
    sets = [s for s in CFG["set_order"] if any(r["set"] == s for r in grows)]
    for s in sets:
        rows = [r for r in grows if r["set"] == s]
        changed = [f"{r['group']}:{r['footprint_ratio']:.3f}->{r['layout_ratio']:.3f}" for r in rows
                   if r["footprint_le"] != r["layout_le"]]
        q2[s] = {"groups": len(rows), "footprint_le": sum(r["footprint_le"] for r in rows),
                 "layout_le": sum(r["layout_le"] for r in rows),
                 "footprint_range": [min(r["footprint_ratio"] for r in rows), max(r["footprint_ratio"] for r in rows)],
                 "layout_range": [min(r["layout_ratio"] for r in rows), max(r["layout_ratio"] for r in rows)],
                 "label": "LAYOUT_SAME_SIDE" if not changed else f"LAYOUT_CHANGES_SIDE_{len(changed)}",
                 "changed": changed}
        tchanged = [r["group"] for r in rows if r["layout_le"] != r["with_taps_le"]]
        q2[s]["S1_with_taps_range"] = [min(r["layout_ratio_with_taps"] for r in rows),
                                       max(r["layout_ratio_with_taps"] for r in rows)]
        q2[s]["S1_changes_against_layout"] = tchanged
        s2 = [r["layout_ratio_S2"] for r in rows if r["layout_ratio_S2"] is not None]
        q2[s]["S2_range"] = [min(s2), max(s2)] if s2 else None
        q2[s]["S2_missing"] = [r["group"] for r in rows if r["layout_ratio_S2"] is None]
        q2[s]["S2_ratio_differs"] = [r["group"] for r in rows if r["layout_ratio_S2"] is not None
                                     and r["layout_ratio_S2"] != r["layout_ratio"]]
        q2[s]["S2_changes_against_layout"] = [r["group"] for r in rows if r["S2_le"] is not None
                                              and r["S2_le"] != r["layout_le"]]
    dec["Q2"] = q2
    dec["decided"] = bool(checks_pass) and not a.smoke
    write_json(out / "decision.json", dec)
    log(f"Q1 {dec['Q1']}")
    for s in sets:
        v = q2[s]
        log(f"Q2 {s}: {v['label']} footprint {v['footprint_range'][0]:.3f}-{v['footprint_range'][1]:.3f} "
            f"({v['footprint_le']}/{v['groups']} <= {thr}) layout {v['layout_range'][0]:.3f}-{v['layout_range'][1]:.3f} "
            f"({v['layout_le']}/{v['groups']}) {v['changed']}")
    write_json(out / "run_info_end.json", {"end_jst": now_jst().isoformat(timespec="seconds"), "sha256": inputs_sha256()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
