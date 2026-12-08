"""S4x: layouts of the cells that the S4v selections add, with the frozen S4s generator, search and checks (amendment 3),
and the layout ratios of the C and G groups under the S4v selections.

    python3 experiments/S4x_layout_new_cells.py --out results/S4x_<YYYYMMDD_HHMM> [--smoke] [--jobs 2]

Plan: experiments/S4x_config.json; written description: experiments/S4x_protocol.md.
"""
import argparse
import json
import math
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4s_layout as L  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, now_jst, sha256_file, write_json  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S4x_config.json"
CFG = json.loads(CFG_PATH.read_text())


def inputs_sha256() -> dict:
    out = L.inputs_sha256()
    for p in (CFG_PATH, ROOT / "experiments" / "S4x_protocol.md", Path(__file__).resolve(),
              ROOT / CFG["inputs"]["s4v_run"] / "part_b.json", ROOT / CFG["inputs"]["s4s_run"] / "cells.json",
              ROOT / CFG["inputs"]["s4s_run"] / "groups.json", ROOT / "experiments" / "S4s_layout.py"):
        out[str(p.relative_to(ROOT))] = sha256_file(p)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    out = ROOT / a.out
    if out.exists():
        print(f"{out} exists; refusing to overwrite")
        return 2
    out.mkdir(parents=True)
    work = Path(tempfile.mkdtemp(prefix="S4x_work_"))
    log = make_logger(out / "run.log")
    write_json(out / "run_info.json", {"experiment": "S4x", "smoke": a.smoke,
                                       "start_jst": now_jst().isoformat(timespec="seconds"),
                                       "environment": environment_info(), "tools": L.tool_versions(),
                                       "sha256": inputs_sha256(), "work_dir_name": work.name})
    write_json(out / "config_used.json", CFG)
    inv = L.AREA.inverters()
    s4s = ROOT / CFG["inputs"]["s4s_run"]
    old = {c["cell"]: c for c in json.loads((s4s / "cells.json").read_text())["cells"]}
    old_groups = {(g["set"], g["group"]): g for g in json.loads((s4s / "groups.json").read_text())["groups"]}
    pb = json.loads((ROOT / CFG["inputs"]["s4v_run"] / "part_b.json").read_text())["selections"]
    sets = CFG["sets"]
    groups = []
    for x in pb:
        if x["status"] != "decided" or not x.get("U") or not x.get("M"):
            continue
        tg = x["group"].split("|")[-1]
        s = sets.get(f"{x['scenario']}|{tg}")
        if s is None:
            continue
        fu = CFG["s4r_followup"].get(f"{x['scenario']}|{x['group']}")
        if fu is not None:
            groups.append({"set": s, "group": x["group"], "U": fu["U"], "M": fu["M"], "ratio": fu["ratio"],
                           "s4r_followup": True})
            continue
        groups.append({"set": s, "group": x["group"], "U": x["U"]["ks"], "M": x["M"]["ks"],
                       "ratio": x["ratio_M"]})
    cells = sorted({g[r] for g in groups for r in ("U", "M")})
    new = [ks for ks in cells if ks not in old]
    checks = {}
    bad = [f"{g['set']} {g['group']}" for g in groups
           if abs(L.AREA.area(L.AREA.devices(g["M"], inv)) / L.AREA.area(L.AREA.devices(g["U"], inv)) - g["ratio"])
           > 1e-12]
    checks["R1x"] = {"groups": len(groups), "cells": len(cells), "new_cells": new, "ratio_mismatches": bad,
                     "old_clean": all(old[k].get("clean") for k in cells if k in old),
                     "pass": not bad and len(new) == CFG["expected_new_cells"]
                     and all(old[k].get("clean") for k in cells if k in old)}
    tv = L.tool_versions()
    manifest = json.loads((L.TECH.parent / "MANIFEST.json").read_text())
    tech_ok = sha256_file(L.TECH) == L.CFG["tools"]["tech_sha256"] == manifest["sha256_sky130A.tech"]
    checks["R2"] = {"tools": tv, "tech_sha256_ok": tech_ok,
                    "pass": tv["magic"] == L.CFG["tools"]["magic"] and tv["netgen"] == L.CFG["tools"]["netgen"]
                    and tech_ok}
    log(f"R1x {checks['R1x']['pass']} ({len(groups)} groups, {len(cells)} cells, {len(new)} new); R2 "
        f"{checks['R2']['pass']} {tv}")
    if not (checks["R1x"]["pass"] and checks["R2"]["pass"]):
        write_json(out / "decision.json", {"checks": checks, "decided": False})
        log("checks R1x/R2 failed; no layouts")
        return 1
    ctl5 = L.derived_control(work)
    checks["R5"] = all(v["pass"] for v in ctl5.values())
    checks["R5_detail"] = ctl5
    log(f"R5 {checks['R5']}")
    todo = new[:CFG["smoke_cells"]] if a.smoke else new
    names = {ks: f"x{k:02d}" for k, ks in enumerate(new)}
    jobs = [(names[ks], ks, L.sizes_nm(ks, inv), str(work / names[ks])) for ks in todo]
    records, layouts = {}, {}
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for rec, res in ex.map(L.cell_job, jobs):
            records[rec["cell"]] = rec
            if res is not None:
                layouts[rec["cell"]] = res
            log(f"{rec['name']} {rec['cell']}: clean={rec['clean']} area={rec.get('area_um2')} "
                f"{rec.get('variant')} routed {len(rec['tried'])} of {rec['variants']} ({rec['seconds']} s)"
                + (f"; S2 area={rec['S2'].get('area_um2')} {rec['S2'].get('variant')}" if "S2" in rec else ""))
    ctl = {ks: r["controls"] for ks, r in records.items() if r.get("clean")}
    checks["R3"] = bool(ctl) and all(c["R3"] for c in ctl.values())
    checks["R4"] = bool(ctl) and all(c["R4"] for c in ctl.values())
    log(f"controls on {len(ctl)} layouts: R3 {checks['R3']}; R4 {checks['R4']}")
    checks_pass = all(checks[k] if isinstance(checks[k], bool) else checks[k]["pass"]
                      for k in ("R1x", "R2", "R3", "R4", "R5"))
    cdir = out / "cells"
    cdir.mkdir()
    for ks, rec in records.items():
        if ks in layouts:
            d = cdir / rec["name"]
            d.mkdir()
            L.gds_and_plot(rec["name"], Path(rec["dir"]), d, layouts[ks],
                           f"{rec['name']} {ks}  {rec['w_nm'] / 1000:.2f} x {rec['h_nm'] / 1000:.2f} um")
            rec["files"] = sorted(p.name for p in d.iterdir() if p.is_file())
            if rec.get("S2", {}).get("clean"):
                d2 = d / "S2"
                d2.mkdir()
                r2 = layouts[ks]["_S2"]
                L.gds_and_plot(rec["name"], Path(rec["S2"]["dir"]), d2, r2,
                               f"{rec['name']} S2  {r2['w'] / 1000:.2f} x {r2['h'] / 1000:.2f} um")
                rec["S2"]["files"] = sorted(p.name for p in d2.iterdir())
        rec["footprint_um2"] = L.AREA.area(L.AREA.devices(ks, inv))
        if rec.get("clean"):
            rec["utilisation"] = rec["footprint_um2"] / rec["area_um2"]
            w_um = rec["w_nm"] / 1000
            sens = L.CFG["sensitivity"]
            n_tap = max(1, math.floor((sens["tap_pitch_max_um"] - sens["tap_column_um"]) / w_um))
            rec["cells_per_tap_column"] = n_tap
            rec["area_with_taps_um2"] = rec["h_nm"] / 1000 * (w_um + sens["tap_column_um"] / n_tap)
    write_json(out / "cells.json", {"cells": [records[ks] for ks in sorted(records)]})
    allc = dict(old)
    allc.update(records)
    thr = L.CFG["criteria"]["ratio_threshold"]
    grows = []
    for g in groups:
        u, m = allc.get(g["U"]), allc.get(g["M"])
        if not (u and m and u.get("clean") and m.get("clean")):
            continue
        lr = m["area_um2"] / u["area_um2"]
        tr = m["area_with_taps_um2"] / u["area_with_taps_um2"]
        u2, m2 = L.area_s2(u), L.area_s2(m)
        r2 = m2 / u2 if (u2 is not None and m2 is not None) else None
        og = old_groups.get((g["set"], g["group"]))
        grows.append({"set": g["set"], "group": g["group"], "U": g["U"], "M": g["M"], "footprint_ratio": g["ratio"],
                      "layout_ratio": lr, "layout_ratio_with_taps": tr, "layout_ratio_S2": r2,
                      "footprint_le": g["ratio"] <= thr, "layout_le": lr <= thr, "with_taps_le": tr <= thr,
                      "S2_le": (r2 <= thr) if r2 is not None else None, "M_is_new": g["M"] in records,
                      "s4s": og and {k_: og[k_] for k_ in ("M", "footprint_ratio", "layout_ratio")}})
    write_json(out / "groups.json", {"groups": grows})
    dec = {"checks": checks, "checks_pass": bool(checks_pass)}
    missing = [names[k] for k in todo if not records[k].get("clean")]
    dec["Q1x"] = "LAYOUTS_CLEAN" if not missing else "LAYOUTS_MISSING_" + ",".join(missing)
    q2 = {}
    for s in [v for v in CFG["set_order"] if any(r["set"] == v for r in grows)]:
        rows = [r for r in grows if r["set"] == s]
        changed = [f"{r['group']}:{r['footprint_ratio']:.3f}->{r['layout_ratio']:.3f}" for r in rows
                   if r["footprint_le"] != r["layout_le"]]
        q2[s] = {"groups": len(rows), "footprint_le": sum(r["footprint_le"] for r in rows),
                 "layout_le": sum(r["layout_le"] for r in rows),
                 "footprint_range": [min(r["footprint_ratio"] for r in rows), max(r["footprint_ratio"] for r in rows)],
                 "layout_range": [min(r["layout_ratio"] for r in rows), max(r["layout_ratio"] for r in rows)],
                 "label": "LAYOUT_SAME_SIDE" if not changed else f"LAYOUT_CHANGES_SIDE_{len(changed)}",
                 "changed": changed,
                 "S1_with_taps_range": [min(r["layout_ratio_with_taps"] for r in rows),
                                        max(r["layout_ratio_with_taps"] for r in rows)],
                 "S1_changes_against_layout": [r["group"] for r in rows if r["layout_le"] != r["with_taps_le"]],
                 "S2_changes_against_layout": [r["group"] for r in rows if r["S2_le"] is not None
                                               and r["S2_le"] != r["layout_le"]],
                 "groups_with_new_M": sum(r["M_is_new"] for r in rows)}
    dec["Q2x"] = q2
    dec["decided"] = bool(checks_pass) and not a.smoke
    write_json(out / "decision.json", dec)
    log(f"Q1x {dec['Q1x']}")
    for s, v in q2.items():
        log(f"Q2x {s}: {v['label']} footprint {v['footprint_range'][0]:.3f}-{v['footprint_range'][1]:.3f} "
            f"({v['footprint_le']}/{v['groups']}) layout {v['layout_range'][0]:.3f}-{v['layout_range'][1]:.3f} "
            f"({v['layout_le']}/{v['groups']}) {v['changed']}")
    write_json(out / "run_info_end.json", {"end_jst": now_jst().isoformat(timespec="seconds"),
                                           "sha256": inputs_sha256()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
