#!/usr/bin/env python3
"""S5c check R3c: independent recomputation of the array-level area ratios.

Written from experiments/S5c_protocol.md and experiments/S5c_config.json only.
Inputs (read only, paths from the config):
  - S4x groups.json : the final C and G groups (U and M cell names, layout_ratio)
  - S4s and S4x cells.json : cell layouts with area_um2, area_with_taps_um2, clean
  - E6 overhead.csv : per dataset mean rows, features, cells; per design the
    look-up-table area lut_area_um2_ff (P1, P3)

Recomputed per C and G group at 0.2 and 0.3 LSB:
  A_U, A_M      layout area of the clean U and M cells (area_um2)
  r             A_M / A_U
  r_taps        same with area_with_taps_um2
  f*            (0.80 - r) / 0.20
  N*            P / (f* A_U) for groups with both designs at the input remap,
                for the smallest and the largest E6 table (only where f* > 0)
  per dataset, table bound (shared, per feature column) and table size:
  P_U, P_M      table area times number of copies if the node is the input
                remap, else 0
  r_eff         (N A_M + P_M) / (N A_U + P_U)
  lut share     P_U / (N A_U + P_U)

The values are compared with <run>/array.json within 1e-9 relative, and the
result is written to <run>/independent_check.json.

Usage: python3 experiments/S5c_independent/s5c_independent_check.py --run results/S5c_<stamp>
"""

import argparse
import csv
import json
import math
import os
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CONFIG = os.path.join(REPO, "experiments", "S5c_config.json")

RTOL = 1e-9
THRESHOLD = 0.80          # target array ratio
REMAP_NODE = "dac_remap"  # the input-remap compensation node in the cell names


def repo_path(p):
    return p if os.path.isabs(p) else os.path.join(REPO, p)


def parse_cell_key(key):
    """Split a cell name 'M|dac_remap|0.2|2|INV_S|0.84|2' into a tuple in which
    numeric fields are floats, so that '4.0' and '4' compare equal."""
    out = []
    for part in key.split("|"):
        try:
            out.append(float(part))
        except ValueError:
            out.append(part)
    return tuple(out)


def node_of(key):
    """The compensation node is the second field of the cell name."""
    return key.split("|")[1]


def target_of(group_name):
    """The target in LSB is the last field of the group name, e.g. 'W15|linear|0.2'."""
    return float(group_name.split("|")[-1])


def load_cells(paths):
    """Map numeric cell key -> (area_um2, area_with_taps_um2) for clean cells.
    The same cell in more than one file must have the same areas."""
    cells = {}
    conflicts = []
    for p in paths:
        with open(p) as fh:
            data = json.load(fh)
        for c in data["cells"]:
            if not c.get("clean"):
                continue
            k = parse_cell_key(c["cell"])
            val = (float(c["area_um2"]), float(c["area_with_taps_um2"]))
            if k in cells and cells[k] != val:
                conflicts.append({"cell": c["cell"], "first": cells[k], "other": val, "file": p})
                continue
            cells.setdefault(k, val)
    return cells, conflicts


def load_overhead(path):
    """Datasets (name, cells, features) and the look-up-table areas per design."""
    datasets = []
    lut = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            if row["dataset"]:
                datasets.append({
                    "dataset": row["dataset"],
                    "rows_mean": float(row["rows_mean"]),
                    "features": int(float(row["features"])),
                    "cells": float(row["cells"]),
                })
            elif row["design"]:
                lut[row["design"]] = float(row["lut_area_um2_ff"])
    return datasets, lut


def rel_dev(a, b):
    """Relative deviation |a - b| / max(|a|, |b|); 0 when both are 0."""
    a = float(a)
    b = float(b)
    scale = max(abs(a), abs(b))
    if scale == 0.0:
        return 0.0
    return abs(a - b) / scale


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, help="S5c run folder, e.g. results/S5c_20261209_0025")
    args = ap.parse_args()
    run = repo_path(args.run)

    with open(CONFIG) as fh:
        cfg = json.load(fh)
    inp = cfg["inputs"]
    sets = set(cfg["sets"])
    targets = [float(t) for t in cfg["targets_lsb"]]

    groups_path = repo_path(os.path.join(inp["s4x_run"], "groups.json"))
    cell_paths = [repo_path(os.path.join(inp["s4s_run"], "cells.json")),
                  repo_path(os.path.join(inp["s4x_run"], "cells.json"))]
    overhead_path = repo_path(os.path.join(inp["e6_run"], "overhead.csv"))

    cells, cell_conflicts = load_cells(cell_paths)
    datasets, lut_by_design = load_overhead(overhead_path)

    # Table sizes: smallest and largest E6 value
    lut_lo = min(lut_by_design.values())
    lut_hi = max(lut_by_design.values())
    lut_sizes = {"lut_lo": lut_lo, "lut_hi": lut_hi}

    # Number of table copies per bound: one per array, or one per feature column
    def copies(bound, ds):
        return 1 if bound == "shared" else ds["features"]

    with open(groups_path) as fh:
        groups_in = json.load(fh)["groups"]

    # ---- independent recomputation ----
    mine = {}
    missing_cells = []
    for g in groups_in:
        if g["set"] not in sets:
            continue
        if not any(abs(target_of(g["group"]) - t) < 1e-12 for t in targets):
            continue
        ku, km = parse_cell_key(g["U"]), parse_cell_key(g["M"])
        if ku not in cells or km not in cells:
            missing_cells.append({"set": g["set"], "group": g["group"],
                                  "U_found": ku in cells, "M_found": km in cells})
            continue
        a_u, a_u_t = cells[ku]
        a_m, a_m_t = cells[km]
        node_u, node_m = node_of(g["U"]), node_of(g["M"])

        r = a_m / a_u
        r_taps = a_m_t / a_u_t
        f_star = (THRESHOLD - r) / (1.0 - THRESHOLD)

        rec = {"A_U_um2": a_u, "A_M_um2": a_m, "r": r, "r_taps": r_taps,
               "f_star": f_star, "node_U": node_u, "node_M": node_m,
               "r_vs_S4x_layout_ratio": rel_dev(r, g["layout_ratio"])}

        # Break-even array size, shared table, both designs at the input remap.
        # r_eff <= 0.80 iff N >= P / (f* A_U); defined only for f* > 0.
        both_remap = (node_u == REMAP_NODE and node_m == REMAP_NODE)
        for name, p in lut_sizes.items():
            rec["N_star_" + name] = (p / (f_star * a_u)) if (both_remap and f_star > 0) else None

        arrays = {}
        for ds in datasets:
            n = ds["cells"]
            for bound in ("shared", "per_feature_column"):
                for name, p in lut_sizes.items():
                    p_tot = p * copies(bound, ds)
                    p_u = p_tot if node_u == REMAP_NODE else 0.0
                    p_m = p_tot if node_m == REMAP_NODE else 0.0
                    arrays[(ds["dataset"], bound, name)] = {
                        "cells": n,
                        "P_U_um2": p_u,
                        "P_M_um2": p_m,
                        "r_eff": (n * a_m + p_m) / (n * a_u + p_u),
                        "lut_share_of_U_array": p_u / (n * a_u + p_u),
                    }
        rec["arrays"] = arrays
        mine[(g["set"], g["group"])] = rec

    # ---- comparison with the stored output ----
    with open(os.path.join(run, "array.json")) as fh:
        stored = json.load(fh)

    mismatches = []
    n_compared = 0
    n_core = 0          # r, f*, N*, r_eff (the values R3c names)
    max_dev = 0.0
    max_dev_core = 0.0
    core_fields = {"r", "f_star", "N_star_lut_lo", "N_star_lut_hi", "r_eff"}

    def compare(where, field, mine_v, stored_v):
        nonlocal n_compared, n_core, max_dev, max_dev_core
        if mine_v is None or stored_v is None:
            if (mine_v is None) != (stored_v is None):
                mismatches.append({"where": where, "field": field,
                                   "independent": mine_v, "stored": stored_v,
                                   "reason": "defined in one only"})
            return
        d = rel_dev(mine_v, stored_v)
        n_compared += 1
        max_dev = max(max_dev, d)
        if field in core_fields:
            n_core += 1
            max_dev_core = max(max_dev_core, d)
        if not (d <= RTOL) or math.isnan(d):
            mismatches.append({"where": where, "field": field,
                               "independent": mine_v, "stored": stored_v, "rel_dev": d})

    # table sizes and datasets
    st_lut = sorted(stored.get("lut_area_um2", []))
    if len(st_lut) != 2:
        mismatches.append({"where": "lut_area_um2", "reason": "expected two values", "stored": st_lut})
    else:
        compare("lut_area_um2", "lut_lo", lut_lo, st_lut[0])
        compare("lut_area_um2", "lut_hi", lut_hi, st_lut[1])
    st_ds = {d["dataset"]: d for d in stored.get("datasets", [])}
    if set(st_ds) != {d["dataset"] for d in datasets}:
        mismatches.append({"where": "datasets", "reason": "dataset names differ",
                           "independent": sorted(d["dataset"] for d in datasets),
                           "stored": sorted(st_ds)})
    for ds in datasets:
        if ds["dataset"] in st_ds:
            compare("datasets/" + ds["dataset"], "cells", ds["cells"], st_ds[ds["dataset"]]["cells"])
            compare("datasets/" + ds["dataset"], "features", ds["features"], st_ds[ds["dataset"]]["features"])

    # groups
    st_groups = {(g["set"], g["group"]): g for g in stored.get("groups", [])}
    for key in sorted(set(mine) - set(st_groups)):
        mismatches.append({"where": "|".join(key), "reason": "group missing in stored output"})
    for key in sorted(set(st_groups) - set(mine)):
        mismatches.append({"where": "|".join(key), "reason": "group in stored output not recomputed"})

    for key in sorted(set(mine) & set(st_groups)):
        m, s = mine[key], st_groups[key]
        where = key[0] + "/" + key[1]
        for field in ("node_U", "node_M"):
            if m[field] != s.get(field):
                mismatches.append({"where": where, "field": field,
                                   "independent": m[field], "stored": s.get(field)})
        for field in ("A_U_um2", "A_M_um2", "r", "r_taps", "f_star",
                      "N_star_lut_lo", "N_star_lut_hi"):
            compare(where, field, m[field], s.get(field))
        st_arr = {(a["dataset"], a["lut_copies"], a["lut"]): a for a in s.get("arrays", [])}
        if set(st_arr) != set(m["arrays"]):
            mismatches.append({"where": where, "reason": "array entries differ",
                               "missing_in_stored": sorted("|".join(k) for k in set(m["arrays"]) - set(st_arr)),
                               "extra_in_stored": sorted("|".join(k) for k in set(st_arr) - set(m["arrays"]))})
        for akey in sorted(set(st_arr) & set(m["arrays"])):
            aw = where + "/" + "|".join(akey)
            for field in ("cells", "P_U_um2", "P_M_um2", "r_eff", "lut_share_of_U_array"):
                compare(aw, field, m["arrays"][akey][field], st_arr[akey].get(field))

    # ---- criteria Q1c and Q2c recomputed from the independent values ----
    q1c = {}
    q2c = {}
    for sname in sorted(sets):
        keys = [k for k in mine if k[0] == sname]
        for bound in ("shared", "per_feature_column"):
            for lname in ("lut_lo", "lut_hi"):
                for ds in datasets:
                    cnt = sum(1 for k in keys
                              if mine[k]["arrays"][(ds["dataset"], bound, lname)]["r_eff"] <= THRESHOLD)
                    q1c["%s|%s|%s|%s" % (sname, bound, lname, ds["dataset"])] = "%d/%d" % (cnt, len(keys))
        fs = [mine[k]["f_star"] for k in keys if mine[k]["r"] <= THRESHOLD]
        q2c[sname] = ("ARRAY_ADVANTAGE_UP_TO_f_%.3f" % min(fs)) if fs else None

    criteria_mismatch = []
    dec_path = os.path.join(run, "decision.json")
    if os.path.exists(dec_path):
        with open(dec_path) as fh:
            dec = json.load(fh)
        for k, v in q1c.items():
            if dec.get("Q1c", {}).get(k) != v:
                criteria_mismatch.append({"criterion": "Q1c", "key": k,
                                          "independent": v, "stored": dec.get("Q1c", {}).get(k)})
        for k, v in q2c.items():
            if dec.get("Q2c", {}).get(k) != v:
                criteria_mismatch.append({"criterion": "Q2c", "key": k,
                                          "independent": v, "stored": dec.get("Q2c", {}).get(k)})

    r1c_dev = max((v["r_vs_S4x_layout_ratio"] for v in mine.values()), default=0.0)
    n_groups = len(mine)
    passed = (not mismatches and not missing_cells and not cell_conflicts
              and n_groups > 0 and len(st_groups) == n_groups)

    result = {
        "check": "R3c",
        "run": os.path.relpath(run, REPO),
        "pass": passed,
        "rtol": RTOL,
        "groups_recomputed": n_groups,
        "groups_stored": len(st_groups),
        "values_compared": n_compared,
        "values_compared_r_fstar_Nstar_reff": n_core,
        "max_rel_dev": max_dev,
        "max_rel_dev_r_fstar_Nstar_reff": max_dev_core,
        "n_star_defined_groups": sum(1 for v in mine.values() if v["N_star_lut_lo"] is not None),
        "lut_area_um2": {"lut_lo": lut_lo, "lut_hi": lut_hi},
        "r_vs_S4x_layout_ratio_max_rel_dev": r1c_dev,
        "mismatches": mismatches,
        "missing_cells": missing_cells,
        "cell_area_conflicts": cell_conflicts,
        "criteria_recomputed": {"Q1c": q1c, "Q2c": q2c},
        "criteria_match_decision_json": not criteria_mismatch,
        "criteria_mismatches": criteria_mismatch,
        "inputs": {"groups": os.path.relpath(groups_path, REPO),
                   "cells": [os.path.relpath(p, REPO) for p in cell_paths],
                   "overhead": os.path.relpath(overhead_path, REPO)},
    }
    out_path = os.path.join(run, "independent_check.json")
    with open(out_path, "w") as fh:
        json.dump(result, fh, indent=1)

    print("S5c R3c independent check:", "PASS" if passed else "FAIL")
    print("  groups recomputed / stored: %d / %d" % (n_groups, len(st_groups)))
    print("  values compared: %d (r, f*, N*, r_eff: %d)" % (n_compared, n_core))
    print("  max relative deviation: %.3e (r, f*, N*, r_eff: %.3e)" % (max_dev, max_dev_core))
    print("  N* defined in %d groups" % result["n_star_defined_groups"])
    print("  r vs S4x layout_ratio, max rel dev: %.3e" % r1c_dev)
    print("  mismatches: %d, missing cells: %d, cell area conflicts: %d"
          % (len(mismatches), len(missing_cells), len(cell_conflicts)))
    print("  Q1c/Q2c recomputed agree with decision.json:", not criteria_mismatch)
    for m in mismatches[:10]:
        print("   ", m)
    print("  written:", os.path.relpath(out_path, REPO))
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
