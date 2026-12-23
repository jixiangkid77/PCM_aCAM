"""S5l: the S5h array decisions repeated on the final selections of S5i, and the cell-level numbers of the final
cells (protocol: experiments/S5l_protocol.md).

    python experiments/S5l_final_arrays.py [--smoke]

Part A runs the S5h rule (classes over the S5g periphery box) on the selection folder of the S5i run. The S5h
functions are used unchanged; their plan is replaced by experiments/S5l_config.json, which has the same keys. The
S5h-format output goes to <run>/arrays/decision.json, so that the S5h independent check can be run on it with this
plan as its --config (R3l). Part B restates, from the stored records, the cell-level numbers of the chosen pairs
and compares both parts with S5h and S5f.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

from pcm_acam.io_utils import environment_info, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
import S5h_robust as H  # noqa: E402

CFG = json.loads((ROOT / "experiments" / "S5l_config.json").read_text())
H.CFG = CFG                      # the S5h functions read their plan from the module global CFG
R_MAX = CFG["r_max"]
assert H.R_MAX == R_MAX
BOXES = ("full", "external_supplies", "low_corner", "high_corner")


def quart(v):
    v = sorted(float(x) for x in v)
    if not v:
        return None
    return {"n": len(v), "min": v[0], "q1": float(np.percentile(v, 25)), "median": float(np.median(v)),
            "q3": float(np.percentile(v, 75)), "max": v[-1]}


def part_a(run: Path, smoke: bool):
    """The S5h main loop with the plan of S5l; returns the rows, the checks and the labels in S5h format."""
    area, conflicts = H.layout_areas()
    sel = json.loads((ROOT / CFG["s5f_run"] / "selections.json").read_text())["selections"]
    dec = json.loads((ROOT / CFG["s5f_run"] / "decision.json").read_text())
    per = json.loads((ROOT / CFG["s5g_run"] / "periphery.json").read_text())
    if not per["gate"]:
        raise SystemExit("the S5g gate did not pass")
    bb = per["bounds_um2"]
    full = [tuple(bb["T"]), tuple(bb["M0"]), tuple(bb["S_dac"])]
    boxes = {"full": full,
             "external_supplies": [full[0], full[1], (0.0, 0.0)],
             "low_corner": [(v[0], v[0]) for v in full],
             "high_corner": [(v[1], v[1]) for v in full]}
    with open(ROOT / CFG["e6_overhead"], encoding="utf-8") as fh:
        ds = [{"dataset": r["dataset"], "cells": float(r["cells"]), "features": int(r["features"])}
              for r in csv.DictReader(fh) if r["dataset"]]
    if smoke:
        sel = [x for x in sel if x["group"] in CFG["smoke_groups"]]
    grid_n = CFG["grid_points_per_axis"]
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
                for tab, t_ in (("lut8", CFG["s5f_tables_um2"]["lut8"]), ("lut10", CFG["s5f_tables_um2"]["lut10"])):
                    chs = c.choices((t_, 0.0, 0.0))
                    o = old[tab]
                    r1["compared"] += 1
                    ok = len(chs) == 1 and c.U[chs[0][0]][2] == o["U"] and c.M[chs[0][0]][chs[0][1]][2] == o["M"] \
                        and abs(chs[0][2] - o["r_eff"]) <= 1e-12 * o["r_eff"]
                    if not ok:
                        r1["mismatch"].append(f"{row} {tab}")
                    row[f"r_eff_s5f_{tab}"] = o["r_eff"]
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
                    f" S5f {sum(r['r_eff_s5f_lut8'] <= R_MAX for r in rs)}/{n})")
    gate = r1["pass"] and r2["pass"] and not conflicts
    (run / "arrays").mkdir()
    write_json(run / "arrays" / "decision.json", {"gate": {"R1h": dict(r1), "R2h": r2, "layout_conflicts": conflicts},
                                                  "boxes_um2": boxes, "labels": labels if gate else {},
                                                  "labels_if_gate_passed": labels, "rows": rows,
                                                  "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    return rows, r1, r2, conflicts, labels, ds, area


def class_of(r: dict, box: str = "full") -> str:
    return "robust" if r[box]["robust"] else ("possible" if r[box]["possible"] else "not_possible")


def compare_a(rows: list, smoke: bool) -> dict:
    """Class of every case against the S5h run (full box), with the count of changes per scenario and bound."""
    old = json.loads((ROOT / CFG["compare"]["s5h_run"] / "decision.json").read_text())["rows"]
    ob = {(r["scenario"], r["group"], r["dataset"], r["bound"]): r for r in old}
    trans, changed = Counter(), []
    for r in rows:
        k = (r["scenario"], r["group"], r["dataset"], r["bound"])
        o = ob.get(k)
        if o is None:
            continue
        a, b = class_of(o), class_of(r)
        trans[f"{r['scenario']}|{r['bound']}|{a}>{b}"] += 1
        if a != b:
            changed.append({"case": list(k), "s5h": a, "final": b})
    return {"transitions": dict(sorted(trans.items())), "changed": changed, "n_changed": len(changed),
            "n_compared": sum(trans.values())}


def part_b(area: dict, ds: list, smoke: bool):
    """Cell-level numbers of the chosen pairs (8-bit table point), final selections against S5f."""
    out, r4 = {}, {"compared": 0, "mismatch": []}
    for name, folder in (("final", CFG["s5f_run"]), ("s5f", CFG["compare"]["s5f_run"])):
        sel = json.loads((ROOT / folder / "selections.json").read_text())["selections"]
        dec = json.loads((ROOT / folder / "decision.json").read_text())
        if smoke:
            sel = [x for x in sel if x["group"] in CFG["smoke_groups"]]
        sel_by = {(x["scenario"], x["group"]): x for x in sel}
        pairs, per_case = {}, []
        for g in dec["groups"]:
            if (g["scenario"], g["group"]) not in sel_by:
                continue
            x = sel_by[(g["scenario"], g["group"])]
            for ch in g["choices"]:
                c8 = ch["lut8"]
                if c8.get("status") != "chosen":
                    per_case.append({"scenario": g["scenario"], "group": g["group"], "dataset": ch["dataset"],
                                     "bound": ch["bound"], "status": c8.get("status")})
                    continue
                worst = max(c8["delay"]["worst"].values())
                per_case.append({"scenario": g["scenario"], "group": g["group"], "dataset": ch["dataset"],
                                 "bound": ch["bound"], "status": "chosen", "U": c8["U"], "M": c8["M"],
                                 "U_node": c8["U_node"], "M_node": c8["M_node"], "r_cell": c8["r_cell"],
                                 "r_eff": c8["r_eff"], "delay_worst_ratio": worst, "delay_pass": c8["delay"]["pass"]})
                pairs[(g["scenario"], g["group"], c8["U_node"], c8["M_node"])] = (c8["U"], c8["M"], c8["r_cell"], worst)
                if name == "final":
                    # R4l: the stored r_cell is the ratio of the layout areas, and the stored delay record of the
                    # choice is that of the selection record of M_{u,n}
                    r4["compared"] += 1
                    ra = area[c8["M"]] / area[c8["U"]]
                    rec = x["M"].get(f"{c8['U_node']}>{c8['M_node']}", {})
                    if abs(ra - c8["r_cell"]) > 1e-12 * ra or rec.get("ks") != c8["M"] or \
                            rec.get("delay") != c8["delay"]:
                        r4["mismatch"].append(f"{g['scenario']} {g['group']} {ch['dataset']} {ch['bound']}")
        r_cells = [v[2] for v in pairs.values()]
        worsts = [v[3] for v in pairs.values()]
        summ = {"distinct_pairs": len(pairs),
                "r_cell": quart(r_cells), "delay_worst_ratio": quart(worsts),
                "pairs_r_cell_le_0.80": sum(1 for v in r_cells if v <= R_MAX),
                "by_scenario": {}}
        for scn in sorted({k[0] for k in pairs}):
            vs = [v for k, v in pairs.items() if k[0] == scn]
            summ["by_scenario"][scn] = {"distinct_pairs": len(vs), "r_cell": quart([v[2] for v in vs]),
                                        "delay_worst_ratio": quart([v[3] for v in vs]),
                                        "pairs_r_cell_le_0.80": sum(1 for v in vs if v[2] <= R_MAX)}
        labels = {k: v for k, v in dec["labels"].items() if k.startswith(("Q1f", "Q2f"))}
        out[name] = {"summary": summ, "cases": per_case, "labels_q1f_q2f": labels,
                     "pairs": [{"scenario": k[0], "group": k[1], "U_node": k[2], "M_node": k[3], "U": v[0],
                                "M": v[1], "r_cell": v[2], "delay_worst_ratio": v[3]} for k, v in sorted(pairs.items())]}
    fin = {(c["scenario"], c["group"], c["dataset"], c["bound"]): c for c in out["final"]["cases"]}
    old = {(c["scenario"], c["group"], c["dataset"], c["bound"]): c for c in out["s5f"]["cases"]}
    changed = [{"case": list(k), "s5f": [old[k].get("U"), old[k].get("M"), old[k].get("r_cell")],
                "final": [c.get("U"), c.get("M"), c.get("r_cell")]}
               for k, c in fin.items() if k in old and (c.get("U"), c.get("M")) != (old[k].get("U"), old[k].get("M"))]
    out["changed_cases_vs_s5f"] = {"n": len(changed), "of": len(fin), "cases": changed}
    label_changes = {k: {"s5f": out["s5f"]["labels_q1f_q2f"].get(k), "final": v}
                     for k, v in out["final"]["labels_q1f_q2f"].items() if out["s5f"]["labels_q1f_q2f"].get(k) != v}
    out["label_changes_q1f_q2f"] = label_changes
    r4["pass"] = not r4["mismatch"]
    return out, r4


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    t0 = now_jst().isoformat(timespec="seconds")
    run = make_run_dir(ROOT / "results", "S5l", args.smoke)
    rows, r1, r2, conflicts, labels_h, ds, area = part_a(run, args.smoke)
    cmp_a = compare_a(rows, args.smoke)
    b, r4 = part_b(area, ds, args.smoke)
    gate = bool(r1["pass"] and r2["pass"] and not conflicts and r4["pass"])
    labels = {k.replace("Q1h|", "Q1l|", 1): v for k, v in labels_h.items()}
    robust_every = {}
    large = ("breast_cancer", "synthetic", "digits")
    for scn in sorted({r["scenario"] for r in rows}):
        for bname in ("shared", "per_feature_column"):
            gs = sorted({r["group"] for r in rows if r["scenario"] == scn})
            sub = [r for r in rows if (r["scenario"], r["bound"]) == (scn, bname)]
            robust_every[f"{scn}|{bname}"] = {
                "every_dataset": [g for g in gs if all(r["full"]["robust"] for r in sub if r["group"] == g)],
                "breast_cancer_synthetic_digits": [g for g in gs if all(
                    r["full"]["robust"] for r in sub if r["group"] == g and r["dataset"] in large)]}
    write_json(run / "decision.json", {
        "gate": {"R1l": {"pass": r1["pass"], "compared": r1["compared"], "mismatch": r1["mismatch"]},
                 "R2l": {"pass": r2["pass"], "compared": r2["compared"], "violations": r2["violations"],
                         "layout_conflicts": conflicts},
                 "R4l": r4},
        "labels": labels if gate else {}, "labels_if_gate_passed": labels,
        "part_a": {"robust_in_every_dataset": robust_every, "against_s5h": cmp_a,
                   "nearest_to_boundary": sorted(
                       ({"case": [r["scenario"], r["group"], r["dataset"], r["bound"]],
                         "worst_um2": max(reg["worst_um2"] for reg in r["full"]["regions"].values()
                                          if not reg.get("empty") and not reg.get("no_M")),
                         "robust": r["full"]["robust"]}
                        for r in rows if any(not reg.get("empty") and not reg.get("no_M")
                                             for reg in r["full"]["regions"].values())),
                       key=lambda e: abs(e["worst_um2"]))[:10]},
        "part_b": b,
        "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    files = ["experiments/S5l_config.json", "experiments/S5l_final_arrays.py", "experiments/S5h_robust.py",
             "src/pcm_acam/io_utils.py"]
    write_json(run / "run_info.json", {"experiment": "S5l", "smoke": args.smoke, "start_jst": t0,
                                       "end_jst": now_jst().isoformat(timespec="seconds"),
                                       "sha256": {f: sha256_file(ROOT / f) for f in files},
                                       "environment": environment_info()}, indent=1)
    print(run.relative_to(ROOT))
    print(json.dumps({"R1l": {"pass": r1["pass"], "compared": r1["compared"]},
                      "R2l": {"pass": r2["pass"], "compared": r2["compared"], "violations": r2["violations"][:5]},
                      "R4l": {"pass": r4["pass"], "compared": r4["compared"], "mismatch": r4["mismatch"][:5]},
                      "conflicts": conflicts, "changed_vs_s5h": cmp_a["n_changed"]}, indent=1))
    for k, v in labels.items():
        print(k, v)
    return 0


if __name__ == "__main__":
    sys.exit(main())
