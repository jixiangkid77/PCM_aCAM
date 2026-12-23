"""S5x: the array decisions of S5t with the replica group of the drift compensation counted.

S5h, S5l and S5t cost an array as N cells plus the periphery that differs between the two compensation nodes. The
replica devices that the compensation reads (S1: 1024) are in neither. Here I repeat the S5t decisions with them:
  - as cells of the design itself (own_cells), or as baseline cells for both designs (baseline_cells), for 512 and
    1024 cell places;
  - as a block of any area that is common to every design: the largest area at which a decision that is robust
    without it stays robust.
The S5h functions are used unchanged; only the constant term of the cost of a design changes.

    python experiments/S5x_replica_area.py
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
import statistics
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5t_final_arrays as T  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

H, L = T.H, T.L
PLAN = json.loads((ROOT / "experiments" / "S5x_config.json").read_text())
R_MAX = PLAN["r_max"]
BOXES = tuple(PLAN["boxes"])
GROUPED = ("own_cells", "baseline_cells")
FILES = ["experiments/S5x_config.json", "experiments/S5x_replica_area.py", "experiments/S5t_config.json",
         "experiments/S5t_final_arrays.py", "experiments/S5l_config.json", "experiments/S5l_final_arrays.py",
         "experiments/S5h_robust.py", "experiments/S1_config.json", "src/pcm_acam/io_utils.py"]


def input_files(plan: dict, src: str) -> list:
    """The data files one form reads."""
    v = [f"{plan['s5f_run']}/selections.json", f"{plan['s5g_run']}/periphery.json", plan["e6_overhead"],
         f"{src}/arrays/decision.json", f"{src}/config_used.json", f"{src}/decision_s5t.json",
         f"{src}/independent_check_s5t.json", f"{src}/arrays/independent_check.json"]
    return v + [f"{r}/cells.json" for r in plan["layout_runs"]]


def build(x: dict, d: dict, copies: int, area: dict, variant: str, places: int):
    """The S5h case of one group, dataset and table bound, with the replica group of the variant in the constant
    term of every design."""
    if variant == "own_cells":
        return H.Case(x, dict(d, cells=d["cells"] + places), copies, area)
    c = H.Case(x, d, copies, area)
    if variant == "baseline_cells":
        for un in list(c.U):
            cu = c.U[un]
            add = places * area[cu[2]]
            c.U[un] = (cu[0] + add, cu[1], cu[2])
            c.M[un] = {n: (cm[0] + add, cm[1], cm[2]) for n, cm in c.M[un].items()}
    return c


def add_block(c, r: float):
    """The same area r added to every design of a case."""
    for un in list(c.U):
        cu = c.U[un]
        c.U[un] = (cu[0] + r, cu[1], cu[2])
        c.M[un] = {n: (cm[0] + r, cm[1], cm[2]) for n, cm in c.M[un].items()}
    return c


def witnesses(c, a_: dict, grid, tag: str, out: list):
    """The check R2h of S5h on one analysed case: the grid against the classes, and the witness points."""
    g_w = max(c.r_worst(p) for p in itertools.product(*grid))
    g_b = min(c.r_best(p) for p in itertools.product(*grid))
    if a_["robust"] and g_w > R_MAX + 1e-9:
        out.append(f"robust but grid r {g_w}: {tag}")
    if not a_["possible"] and g_b <= R_MAX - 1e-9:
        out.append(f"not possible but grid r {g_b}: {tag}")
    for un, reg in a_["regions"].items():
        if reg.get("empty") or reg.get("no_M"):
            continue
        for kind, key in (("worst", "worst_point"), ("best", "best_point")):
            p = reg[key]
            cu = c.cost(c.U[un], p)
            v = min(c.cost(cm, p) for cm in c.M[un].values()) - R_MAX * cu
            if abs(v - reg[f"{kind}_um2"]) > 1e-6 * max(1.0, cu):
                out.append(f"{kind} witness value differs: {tag} {un}")
            if min(c.cost(cv, p) for cv in c.U.values()) < cu - 1e-6 * cu:
                out.append(f"{kind} witness outside its region: {tag} {un}")
    return g_w, g_b


def differences(a, b, path: str, tol: float) -> list:
    """Where two stored structures differ (numbers within a relative tolerance)."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = [f"{path}: keys {sorted(set(a) ^ set(b))}"] if set(a) != set(b) else []
        for k in sorted(set(a) & set(b)):
            out += differences(a[k], b[k], f"{path}.{k}", tol)
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path}: length {len(a)} / {len(b)}"]
        return [x for i, (u, v) in enumerate(zip(a, b)) for x in differences(u, v, f"{path}[{i}]", tol)]
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str) or isinstance(b, str):
        return [] if a == b and type(a) is type(b) else [f"{path}: {a!r} / {b!r}"]
    if a == b:                                  # also two infinite values (a case without a co-design cell)
        return []
    return [] if abs(a - b) <= tol * max(1.0, abs(a), abs(b)) else [f"{path}: {a!r} / {b!r}"]


def margin_of(a_: dict):
    """Largest area of a block common to every design at which a robust decision stays robust."""
    if not a_["robust"]:
        return None
    return min(-reg["worst_um2"] / (1.0 - R_MAX) for reg in a_["regions"].values() if not reg.get("empty"))


def run_form(form: str) -> tuple:
    src = PLAN["forms"][form]
    plan = T.plan_of(form)
    L.CFG.clear()
    L.CFG.update(plan)                          # the S5h functions read this plan (H.CFG is L.CFG)
    files = input_files(plan, src)
    start = {f: sha256_file(ROOT / f) for f in files}

    # R0x: the S5t run is the checked run of this form, and its plan is the plan in force here
    dt = json.loads((ROOT / src / "decision_s5t.json").read_text())
    r0 = {"s5t_run": src, "form_of_run": dt["form"], "smoke_of_run": bool(dt["smoke"]), "gate_pass": bool(dt["gate"]["pass"]),
          "independent_checks_passed": {
              "S5t": bool(json.loads((ROOT / src / "independent_check_s5t.json").read_text())["pass"]),
              "arrays": bool(json.loads((ROOT / src / "arrays" / "independent_check.json").read_text())["pass"])},
          "plan_equal_to_stored": json.loads((ROOT / src / "config_used.json").read_text()) == plan}
    r0["pass"] = bool(r0["form_of_run"] == form and not r0["smoke_of_run"] and r0["gate_pass"]
                      and all(r0["independent_checks_passed"].values()) and r0["plan_equal_to_stored"])

    area, conflicts = H.layout_areas()
    sel = json.loads((ROOT / plan["s5f_run"] / "selections.json").read_text())["selections"]
    per = json.loads((ROOT / plan["s5g_run"] / "periphery.json").read_text())
    bb = per["bounds_um2"]
    full = [tuple(bb["T"]), tuple(bb["M0"]), tuple(bb["S_dac"])]
    boxes = {"full": full, "external_supplies": [full[0], full[1], (0.0, 0.0)]}
    with open(ROOT / plan["e6_overhead"], encoding="utf-8") as fh:
        raw = [r for r in csv.DictReader(fh) if r["dataset"]]
    ds = [{"dataset": r["dataset"], "cells": float(r["cells"]), "features": int(r["features"])} for r in raw]
    devices = {r["dataset"]: float(r["pcm_devices"]) for r in raw}
    grid = [np.linspace(lo, hi, plan["grid_points_per_axis"]) for lo, hi in full]
    stored = {(r["scenario"], r["group"], r["dataset"], r["bound"]): r
              for r in json.loads((ROOT / src / "arrays" / "decision.json").read_text())["rows"]}
    tol = float(PLAN["tolerance"]["reproduction_rel"])
    step = float(PLAN["margin"]["rel_step"])

    rows = []
    r1 = {"rows": 0, "values_differ": []}
    r2 = {"cases": 0, "violations": []}
    r3 = {"margins": 0, "violations": []}
    for x in sel:
        for d in ds:
            for bname, copies in (("shared", 1), ("per_feature_column", d["features"])):
                key = (x["scenario"], x["group"], d["dataset"], bname)
                tag = " ".join(key)
                row = dict(zip(("scenario", "group", "dataset", "bound"), key))
                # no replica group: must be the stored S5t row
                c0 = build(x, d, copies, area, "none", 0)
                none = {b: c0.analyse(boxes[b]) for b in BOXES}
                g_w, g_b = witnesses(c0, none["full"], grid, f"{tag} none", r2["violations"])
                r2["cases"] += 1
                old = stored.get(key)
                r1["rows"] += 1
                if old is None:
                    r1["values_differ"].append(f"{tag}: no stored row")
                else:
                    for b in BOXES:
                        r1["values_differ"] += differences(none[b], old[b], f"{tag} {b}", tol)
                    r1["values_differ"] += differences([g_w, g_b], [old["grid_r_max"], old["grid_r_min"]], f"{tag} grid", tol)
                row["none"] = dict(none, grid_r_max=g_w, grid_r_min=g_b)
                # a block common to every design
                row["margin_um2"] = {}
                for b in BOXES:
                    m = margin_of(none[b])
                    row["margin_um2"][b] = m
                    if m is None:
                        continue
                    r3["margins"] += 1
                    lo = add_block(build(x, d, copies, area, "none", 0), m * (1.0 - step)).analyse(boxes[b])["robust"]
                    hi = add_block(build(x, d, copies, area, "none", 0), m * (1.0 + step) + step).analyse(boxes[b])["robust"]
                    if not lo or hi:
                        r3["violations"].append(f"{tag} {b}: margin {m}, robust below {lo}, robust above {hi}")
                row["baseline_cell_areas_um2"] = {un: area[cu[2]] for un, cu in c0.U.items()}
                # the replica group built of cells
                for places in PLAN["places"]:
                    for variant in GROUPED:
                        c = build(x, d, copies, area, variant, places)
                        an = {b: c.analyse(boxes[b]) for b in BOXES}
                        gw, gb = witnesses(c, an["full"], grid, f"{tag} {variant} {places}", r2["violations"])
                        r2["cases"] += 1
                        row[f"{variant}|{places}"] = dict(an, grid_r_max=gw, grid_r_min=gb)
                rows.append(row)
    r1["pass"] = bool(not r1["values_differ"] and r1["rows"] == len(stored))
    r1["stored_rows"] = len(stored)
    r1["first"] = r1.pop("values_differ")[:50]
    r2["pass"], r3["pass"] = not r2["violations"], not r3["violations"]
    end = {f: sha256_file(ROOT / f) for f in files}
    r5 = {"files": len(files), "changed": sorted(f for f in files if start[f] != end[f])}
    r5["pass"] = not r5["changed"]

    # summary per scenario, table bound and dataset
    keys = ["none"] + [f"{v}|{p}" for p in PLAN["places"] for v in GROUPED]
    summary = {}
    for scn in sorted({r["scenario"] for r in rows}):
        for bname in ("shared", "per_feature_column"):
            for d in ds:
                rs = [r for r in rows if (r["scenario"], r["bound"], r["dataset"]) == (scn, bname, d["dataset"])]
                s = {"cases": len(rs)}
                for b in BOXES:
                    e = {}
                    for k in keys:
                        e[k] = {"robust": sum(r[k][b]["robust"] for r in rs), "possible": sum(r[k][b]["possible"] for r in rs)}
                        if k != "none":
                            e[k]["robust_gained"] = sum(r[k][b]["robust"] and not r["none"][b]["robust"] for r in rs)
                            e[k]["robust_lost"] = sum(r["none"][b]["robust"] and not r[k][b]["robust"] for r in rs)
                    ms = sorted(r["margin_um2"][b] for r in rs if r["margin_um2"][b] is not None)
                    e["margin_um2"] = None if not ms else {"n": len(ms), "min": ms[0], "median": statistics.median(ms), "max": ms[-1]}
                    s[b] = e
                summary[f"{scn}|{bname}|{d['dataset']}"] = s
    shares = {d["dataset"]: {"cells": d["cells"], "pcm_devices": devices[d["dataset"]],
                             "replica_devices_over_array_devices": PLAN["replicas"] / devices[d["dataset"]],
                             "places_over_cells": {str(p): p / d["cells"] for p in PLAN["places"]}} for d in ds}
    gate = {"R0x": r0, "R1x": r1, "R2x": r2, "R3x": r3, "R5x": r5, "layout_conflicts": conflicts}
    gate["pass"] = bool(r0["pass"] and r1["pass"] and r2["pass"] and r3["pass"] and r5["pass"] and not conflicts)
    return gate, {"s5t_run": src, "source": plan["s5f_run"], "cases": len(rows), "boxes_um2": boxes, "shares": shares,
                  "summary": summary, "rows": rows, "inputs": start}


def main() -> int:
    argparse.ArgumentParser(description="S5x: one run, both forms, no options").parse_args()
    run = make_run_dir(ROOT / "results", "S5x", False)
    start_jst = now_jst().isoformat(timespec="seconds")
    write_json(run / "config_used.json", PLAN, indent=1)
    s1 = json.loads((ROOT / PLAN["s1_config"]).read_text())["reference_setting"]["replicas"]
    gate = {"replicas_of_s1": {"s1": s1, "plan": PLAN["replicas"], "pass": s1 == PLAN["replicas"]}}
    forms = {}
    for form in sorted(PLAN["forms"]):
        g, forms[form] = run_form(form)
        gate[form] = g
    gate["pass"] = bool(gate["replicas_of_s1"]["pass"] and all(gate[f]["pass"] for f in forms))
    write_json(run / "decision_s5x.json", {
        "experiment": "S5x", "r_max": R_MAX, "replicas": PLAN["replicas"], "places": PLAN["places"],
        "gate": gate, "forms": forms, "sha256": {f: sha256_file(ROOT / f) for f in FILES if (ROOT / f).exists()},
        "start_jst": start_jst, "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(run.relative_to(ROOT))
    for form, o in forms.items():
        g = gate[form]
        print(form, {k: g[k]["pass"] for k in ("R0x", "R1x", "R2x", "R3x", "R5x")}, "cases", o["cases"],
              "R1x rows", g["R1x"]["rows"], "R2x cases", g["R2x"]["cases"], "R3x margins", g["R3x"]["margins"])
        for k, s in o["summary"].items():
            if k.split("|")[1] != "shared":
                continue
            e = s["full"]
            m = e["margin_um2"]
            print(f"  {k}: robust none {e['none']['robust']}/{s['cases']}; " + "; ".join(
                f"{kk} {e[kk]['robust']}" for kk in e if kk not in ("none", "margin_um2"))
                + ("" if m is None else f"; margin um2 {m['min']:.0f} / {m['median']:.0f} / {m['max']:.0f}"))
    print("gate pass", gate["pass"])
    return 0 if gate["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
