"""S5t: the array decisions and the cell-level numbers of the final cells of S5p (protocol: experiments/S5t_protocol.md).

The S5l step on the final selections of a confirmed S5p run. The S5h functions (S5h_robust.py) and the S5l code
(S5l_final_arrays.py: comparison of the classes, part B, the decision) run unchanged. The loop of part A is the one of
S5l with one difference: where the cheapest baseline of an array case has no co-design cell, the stored array choice
has the status no_M and no r_eff, and the comparison of R1 reads it as such (the S5l loop assumed a co-design cell).

    python experiments/S5t_final_arrays.py --form each [--smoke]     # prints results/S5t_each_<stamp>
    python experiments/S5t_final_arrays.py --form life [--smoke]
    python experiments/S5t_final_arrays.py --form s5i                # R5t: the plan of S5l through this code
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5l_final_arrays as L  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import now_jst, sha256_file, write_json  # noqa: E402

H = L.H
assert H.CFG is L.CFG                      # the S5h functions and the S5l code read one plan
PLAN = json.loads((ROOT / "experiments" / "S5t_config.json").read_text())
S5L_PLAN = json.loads((ROOT / "experiments" / "S5l_config.json").read_text())
FILES = ["experiments/S5t_config.json", "experiments/S5t_final_arrays.py", "experiments/S5t_protocol.md",
         "experiments/S5l_config.json", "experiments/S5l_final_arrays.py", "experiments/S5h_robust.py",
         "src/pcm_acam/io_utils.py"]
R_MAX = PLAN["r_max"]


def plan_of(form: str) -> dict:
    """The plan that the S5h functions and the S5l code read (S5h and S5l key names)."""
    if form == "s5i":
        return dict(S5L_PLAN)                # the plan of S5l itself: the reference run of R5t
    src = PLAN["forms"][form] + "/sel"
    p = {k: PLAN[k] for k in ("s5g_run", "e6_overhead", "r_max", "s5f_tables_um2", "grid_points_per_axis",
                              "smoke_groups", "compare")}
    p["s5f_run"] = src
    p["layout_runs"] = list(PLAN["layout_runs"]) + [src]
    return p


def part_a(run: Path, smoke: bool):
    """The loop of S5l part A (the S5h main loop on the plan in force), reading a stored choice without a co-design
    cell as such. Returns what the S5l function returns."""
    cfg = L.CFG
    area, conflicts = H.layout_areas()
    sel = json.loads((ROOT / cfg["s5f_run"] / "selections.json").read_text())["selections"]
    dec = json.loads((ROOT / cfg["s5f_run"] / "decision.json").read_text())
    per = json.loads((ROOT / cfg["s5g_run"] / "periphery.json").read_text())
    if not per["gate"]:
        raise SystemExit("the S5g gate did not pass")
    bb = per["bounds_um2"]
    full = [tuple(bb["T"]), tuple(bb["M0"]), tuple(bb["S_dac"])]
    boxes = {"full": full,
             "external_supplies": [full[0], full[1], (0.0, 0.0)],
             "low_corner": [(v[0], v[0]) for v in full],
             "high_corner": [(v[1], v[1]) for v in full]}
    import csv
    with open(ROOT / cfg["e6_overhead"], encoding="utf-8") as fh:
        ds = [{"dataset": r["dataset"], "cells": float(r["cells"]), "features": int(r["features"])}
              for r in csv.DictReader(fh) if r["dataset"]]
    if smoke:
        sel = [x for x in sel if x["group"] in cfg["smoke_groups"]]
    grid_n = cfg["grid_points_per_axis"]
    grid = [np.linspace(lo, hi, grid_n) for lo, hi in full]
    dec_by = {(g["scenario"], g["group"]): g for g in dec["groups"]}
    rows, r1, r2 = [], {"compared": 0, "mismatch": []}, {"compared": 0, "violations": []}
    for x in sel:
        for d in ds:
            for bname, copies in (("shared", 1), ("per_feature_column", d["features"])):
                c = H.Case(x, d, copies, area)
                row = {"scenario": x["scenario"], "group": x["group"], "dataset": d["dataset"], "bound": bname}
                old = next(ch for ch in dec_by[(x["scenario"], x["group"])]["choices"]
                           if ch["dataset"] == d["dataset"] and ch["bound"] == bname)
                for tab, t_ in (("lut8", cfg["s5f_tables_um2"]["lut8"]), ("lut10", cfg["s5f_tables_um2"]["lut10"])):
                    chs = c.choices((t_, 0.0, 0.0))
                    o = old[tab]
                    r1["compared"] += 1
                    ok = len(chs) == 1 and c.U[chs[0][0]][2] == o["U"]
                    if ok and chs[0][1] is None:         # the cheapest baseline has no co-design cell
                        ok = o.get("status") == "no_M" and o.get("M") is None and o.get("r_eff") is None
                    elif ok:
                        ok = c.M[chs[0][0]][chs[0][1]][2] == o.get("M") and o.get("r_eff") is not None \
                            and abs(chs[0][2] - o["r_eff"]) <= 1e-12 * o["r_eff"]
                    if not ok:
                        r1["mismatch"].append(f"{row} {tab}")
                    row[f"r_eff_s5f_{tab}"] = o.get("r_eff")
                for name, box in boxes.items():
                    row[name] = c.analyse(box)
                g_w = max(c.r_worst(p) for p in itertools.product(*grid))
                g_b = min(c.r_best(p) for p in itertools.product(*grid))
                row["grid_r_max"], row["grid_r_min"] = g_w, g_b
                a_ = row["full"]
                r2["compared"] += 1
                if a_["robust"] and g_w > R_MAX + 1e-9:
                    r2["violations"].append(f"robust but grid r {g_w}: {row['scenario']} {row['group']} "
                                            f"{row['dataset']} {row['bound']}")
                if not a_["possible"] and g_b <= R_MAX - 1e-9:
                    r2["violations"].append(f"not possible but grid r {g_b}: {row['scenario']} {row['group']} "
                                            f"{row['dataset']} {row['bound']}")
                for un, reg in a_["regions"].items():
                    if reg.get("empty") or reg.get("no_M"):
                        continue
                    for kind, key in (("worst", "worst_point"), ("best", "best_point")):
                        p = reg[key]
                        cu = c.cost(c.U[un], p)
                        v = min(c.cost(cm, p) for cm in c.M[un].values()) - R_MAX * cu
                        if abs(v - reg[f"{kind}_um2"]) > 1e-6 * max(1.0, cu):
                            r2["violations"].append(f"{kind} witness value differs: {row['scenario']} "
                                                    f"{row['group']} {row['dataset']} {row['bound']} {un}")
                        if min(c.cost(cv, p) for cv in c.U.values()) < cu - 1e-6 * cu:
                            r2["violations"].append(f"{kind} witness outside its region: {row['scenario']} "
                                                    f"{row['group']} {row['dataset']} {row['bound']} {un}")
                rows.append(row)
    r1["pass"], r2["pass"] = not r1["mismatch"], not r2["violations"]
    labels = {}
    le = lambda v: v is not None and v <= R_MAX
    for scn in sorted({r["scenario"] for r in rows}):
        for bname in ("shared", "per_feature_column"):
            for d in ds:
                rs = [r for r in rows if (r["scenario"], r["bound"], r["dataset"]) == (scn, bname, d["dataset"])]
                n = len(rs)
                c_ = Counter()
                for name in boxes:
                    c_[name] = sum(r[name]["robust"] for r in rs)
                labels[f"Q1h|{scn}|{bname}|{d['dataset']}"] = (
                    f"ARRAY_ADVANTAGE_ROBUST_{c_['full']}/{n}; POSSIBLE_{sum(r['full']['possible'] for r in rs)}/{n}"
                    f" (external supplies {c_['external_supplies']}/{n}; low corner {c_['low_corner']}/{n};"
                    f" high corner {c_['high_corner']}/{n};"
                    f" S5f {sum(le(r['r_eff_s5f_lut8']) for r in rs)}/{n})")
    gate = r1["pass"] and r2["pass"] and not conflicts
    (run / "arrays").mkdir()
    write_json(run / "arrays" / "decision.json", {"gate": {"R1h": dict(r1), "R2h": r2, "layout_conflicts": conflicts},
                                                  "boxes_um2": boxes, "labels": labels if gate else {},
                                                  "labels_if_gate_passed": labels, "rows": rows,
                                                  "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    return rows, r1, r2, conflicts, labels, ds, area


def source_check(form: str) -> dict:
    """R6t: the S5p run is of the form, confirmed and checked; the S5l run passed its gate and R3l."""
    src = ROOT / PLAN["forms"][form]
    st = json.loads((src / "state.json").read_text())
    dec_p = json.loads((src / "decision_s5p.json").read_text())
    passed = {}
    for k, f in PLAN["source_checks"].items():
        d = json.loads((src / f).read_text())
        passed[k] = bool(d["gate"]["pass"] if k == "gate" else d["pass"])
    l_run = ROOT / PLAN["s5l_run"]
    dl = json.loads((l_run / "decision.json").read_text())["gate"]
    l_passed = {"gate": bool(dl["R1l"]["pass"] and dl["R2l"]["pass"] and dl["R4l"]["pass"]
                             and not dl["R2l"]["layout_conflicts"]),
                "R3l": bool(json.loads((l_run / "arrays" / "independent_check.json").read_text())["pass"])}
    out = {"form": form, "form_of_source": dec_p["form"], "source_status": st["status"],
           "source_checks_passed": passed, "s5l_checks_passed": l_passed}
    out["pass"] = bool(out["form_of_source"] == form and st["status"] == "confirmed" and all(passed.values())
                       and all(l_passed.values()))
    return out


def differences(a, b, path: str = "", skip=("end_jst", "start_jst", "sha256", "environment")) -> list:
    """Paths at which two stored structures differ (numbers within 1e-12 relative); dates and hashes left out."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            if k in skip:
                continue
            if k not in a or k not in b:
                out.append(f"{path}/{k} (on one side only)")
            else:
                out += differences(a[k], b[k], f"{path}/{k}", skip)
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path} (length {len(a)} against {len(b)})"]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in differences(x, y, f"{path}/{i}", skip)]
    num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
    if num(a) and num(b):
        if math.isnan(a) or math.isnan(b) or math.isinf(a) or math.isinf(b):
            return [] if (a == b or (math.isnan(a) and math.isnan(b))) else [path]
        return [] if abs(a - b) <= 1e-12 * max(1.0, abs(a), abs(b)) else [path]
    return [] if (type(a) is type(b) and a == b) else [path]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--form", required=True, choices=sorted(PLAN["forms"]) + ["s5i"])
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    form, smoke = args.form, bool(args.smoke)
    r6 = source_check(form) if form != "s5i" else None
    if r6 is not None and not r6["pass"]:
        raise SystemExit(f"R6t fails: {json.dumps(r6)}")
    plan = plan_of(form)
    L.CFG.clear()
    L.CFG.update(plan)
    L.part_a = part_a
    made, make = [], L.make_run_dir

    def make_run_dir(base, name, sm):
        made.append(make(base, f"S5t_{form}", sm))
        return made[-1]
    L.make_run_dir = make_run_dir
    sys.argv = [sys.argv[0]] + (["--smoke"] if smoke else [])
    rc = L.main()                              # the S5l main: part A (above), the comparison, part B, the decision
    run = made[0]
    write_json(run / "config_used.json", plan, indent=1)
    dec = json.loads((run / "decision.json").read_text())
    arr = json.loads((run / "arrays" / "decision.json").read_text())
    rows = arr["rows"]
    g = dec["gate"]
    gate = {"R1t": g["R1l"]["pass"], "R2t": bool(g["R2l"]["pass"] and not g["R2l"]["layout_conflicts"]),
            "R4t": g["R4l"]["pass"]}
    if r6 is not None:
        gate["R6t"] = r6
    out = {"experiment": "S5t", "form": form, "smoke": smoke,
           "source": plan["s5f_run"], "compared_with": plan["compare"],
           "cases": len(rows),
           "cases_without_a_co_design_cell": {tab: sum(r[f"r_eff_s5f_{tab}"] is None for r in rows)
                                              for tab in ("lut8", "lut10")}}
    if form == "s5i":
        ref = ROOT / PLAN["s5l_run"]
        d1 = differences(arr, json.loads((ref / "arrays" / "decision.json").read_text()), "arrays/decision.json")
        d2 = differences(dec, json.loads((ref / "decision.json").read_text()), "decision.json")
        gate["R5t"] = {"reference": PLAN["s5l_run"], "differences": len(d1) + len(d2), "first": (d1 + d2)[:50],
                       "pass": not (d1 + d2)}
    gate["pass"] = bool(gate["R1t"] and gate["R2t"] and gate["R4t"] and (r6 is None or r6["pass"])
                        and (form != "s5i" or gate["R5t"]["pass"]))
    labels = {k.replace("Q1l|", f"S5t|{form}|Q1l|", 1): v for k, v in dec["labels_if_gate_passed"].items()}
    out.update({"gate": gate, "labels": labels if gate["pass"] and form != "s5i" else {},
                "labels_if_gate_passed": labels,
                "sha256": {f: sha256_file(ROOT / f) for f in FILES if (ROOT / f).exists()},
                "end_jst": now_jst().isoformat(timespec="seconds")})
    write_json(run / "decision_s5t.json", out, indent=1)
    print(json.dumps({"gate": {k: (v["pass"] if isinstance(v, dict) else v) for k, v in gate.items()},
                      "cases": out["cases"], "cases_without_a_co_design_cell": out["cases_without_a_co_design_cell"]},
                     indent=1))
    return rc


if __name__ == "__main__":
    sys.exit(main())
