"""S6f: the area ratios of the final pairs with the area that both designs share (protocol: experiments/S6f_protocol.md).

The selections compare the six transistors of a cell for the search. Three further areas enter here:
  - the write path: in a 6T2M cell the divider also carries the programming current of its PCM. The long dividers of the
    co-design cells deliver less than the wide ones of the baselines, so a cell gets transistors in parallel up to a
    programming current;
  - a write area per cell that is the same in both designs (write transistors apart from the divider in both);
  - a block of any size per array that does not depend on the cell (converters, amplifiers).

    python experiments/S6f_common_area.py --selection results/S6d_<baseline>_<form>_<stamp> [--selection ...]
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics
import sys
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S4q_noniso as S  # noqa: E402
import S5x_replica_area as X  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import iv_sweep  # noqa: E402

H, L, T = X.H, X.L, X.T
CFG = json.loads((ROOT / "experiments" / "S6f_config.json").read_text())
R_MAX = float(CFG["ratio_max"])
FILES = ["experiments/S6f_config.json", "experiments/S6f_common_area.py", "experiments/S5x_replica_area.py",
         "experiments/S5t_final_arrays.py", "experiments/S5h_robust.py"]


def dist(v: List[float]) -> Optional[dict]:
    if not v:
        return None
    q = statistics.quantiles(v, n=4, method="inclusive") if len(v) > 1 else [v[0]] * 3
    return {"n": len(v), "min": min(v), "q1": q[0], "median": q[1], "q3": q[2], "max": max(v)}


# ----------------------------------------------------------------------------------------------- cells
def groups_of(rows: List[dict]) -> Dict[tuple, dict]:
    """Per scenario and group: the areas of the baselines and of the chosen co-design cells."""
    out: Dict[tuple, dict] = {}
    for r in rows:
        g = out.setdefault((r["scenario"], r["group"]), {"U": {}, "M": []})
        if r.get("area_U") is not None:
            g["U"][r["U_node"]] = (r["area_U"], r["U"])
        if r["status"] == "chosen":
            g["M"].append({k: r[k] for k in ("U_node", "M_node", "U", "M", "area_U", "area_M")})
    return out


def drive_currents(sizes: List[tuple]) -> Dict[str, Dict[tuple, float]]:
    """Current (uA) of nMOS devices (W, L) with the gate at VDD and half of VDD across them, per point."""
    jcfg, wp, out = S.load_all()[1], CFG["write_path"], {}
    for name, (tag, vdd) in wp["points"].items():
        corner, temp, _ = S.J.parse_tag(tag)
        lib, v = S.J.lib_of(jcfg, corner), wp["gate_over_vdd"] * vdd
        out[name] = {}
        for w, l in sizes:
            _, i = iv_sweep(lib, "nfet_01v8", w, l, [wp["drain_over_vdd"] * vdd], [None], v, v + 0.01, 0.01, temp=temp)
            out[name][(w, l)] = float(i[0][0]) * 1e6
    return out


def write_areas(cells: List[str]) -> dict:
    """Per point: the divider current of every cell and the area that brings its two write paths to a programming current."""
    wp = CFG["write_path"]
    geo = {ks: tuple(float(v) for v in ks.split("|")[5:7]) for ks in cells}
    dev = [(float(w), wp["write_device"]["l_um"]) for w in wp["write_device"]["w_um"]]
    i_of, out = drive_currents(sorted(set(geo.values()) | set(dev))), {}
    for name, tab in i_of.items():
        w_dev, i_dev = [w for w, _ in dev], [tab[d] for d in dev]

        def area(need: float) -> float:
            if need <= 0.0:
                return 0.0
            if need > i_dev[-1]:
                raise SystemExit("the list of write devices ends below the current asked for")
            w = max(w_dev[0], float(np.interp(need, i_dev, w_dev)))
            return 2.0 * wp["drawn_over_footprint"] * (wp["write_device"]["l_um"] + 0.58) * (w + 0.26)
        out[name] = {"divider_ua": {ks: tab[g] for ks, g in geo.items()}, "write_device_ua": dict(zip(map(str, w_dev), i_dev)),
                     "added_um2": {f"{i:g}": {ks: area(i - tab[g]) for ks, g in geo.items()} for i in wp["currents_ua"]}}
    return out


def ratio_counts(rows: List[dict], add) -> dict:
    """Ratio of every group with the area add(cell) in every cell: against its smallest baseline (`smallest_all`: against
    both, where the two nodes have smallest baselines of equal area; the convention of S6d) and against a baseline at the
    node of the co-design cell; with the counts per scenario and target."""
    tab: Dict[str, dict] = {}
    for (scn, grp), g in groups_of(rows).items():
        e = tab.setdefault(f"{scn}|{grp.split('|')[2]}", {"smallest": {}, "smallest_all": {}, "same_node": {}})
        base = {n: a + add(ks) for n, (a, ks) in g["U"].items()}
        r = lambda m: (m["area_M"] + add(m["M"])) / base[m["U_node"]]
        tied = [n for n, a in base.items() if a <= min(base.values()) + 1e-9]
        best = [min((r(m) for m in g["M"] if m["U_node"] == n), default=None) for n in tied]
        e["smallest"][grp] = min((x for x in best if x is not None), default=None)
        e["smallest_all"][grp] = max(best) if best and None not in best else None
        e["same_node"][grp] = min((r(m) for m in g["M"] if m["U_node"] == m["M_node"]), default=None)
    for e in tab.values():
        for k in ("smallest", "smallest_all", "same_node"):
            v = [x for x in e[k].values() if x is not None]
            e[k + "_counts"] = {f"{t:g}": sum(x <= t for x in v) for t in CFG["counts_at"]} | {"groups": len(e[k])}
    return tab


def held_to(tables: Dict[str, dict]) -> Dict[str, str]:
    """Q1f, Q2f: per scenario and target the largest value of the list up to which at least 9 of 12 groups stay at the
    limit."""
    out = {}
    for k in next(iter(tables.values())):
        ok = []
        for x, tab in tables.items():
            if tab[k]["smallest_all_counts"][f"{R_MAX:g}"] < CFG["groups_needed"]:
                break
            ok.append(x)
        out[k] = f"HELD_TO_{ok[-1]}" if ok else "NOT_HELD"
    return out


def pair_table(pairs: List[dict], area: Dict[str, float]) -> dict:
    """The pairs of the array choice: distinct cells and pairs, distribution of the ratio per write area, and the write
    area at which a pair comes to the limit."""
    r = lambda p, w: (area[p["M"]] + w) / (area[p["U"]] + w)
    keys = sorted({(p["U"], p["M"]) for p in pairs})
    even = {}
    for u, m in keys:
        even[f"{u} > {m}"] = {"ratio": area[m] / area[u], "pairs": sum((p["U"], p["M"]) == (u, m) for p in pairs),
                              "write_area_at_limit_um2": (R_MAX * area[u] - area[m]) / (1.0 - R_MAX)}
    return {"pairs": len(pairs), "distinct_pairs": len(keys), "cells_U": len({p["U"] for p in pairs}),
            "cells_M": len({p["M"] for p in pairs}), "per_pair": even,
            "ratio": {f"{w:g}": dist([r(p, w) for p in pairs]) | {"at_or_below": sum(r(p, w) <= R_MAX for p in pairs)}
                      for w in CFG["write_area_um2"]},
            "ratio_distinct": dist([area[m] / area[u] for u, m in keys]),
            "write_area_at_limit_um2": dist([(R_MAX * area[p["U"]] - area[p["M"]]) / (1.0 - R_MAX) for p in pairs])}


# ----------------------------------------------------------------------------------------------- arrays
def arrays(rel: str, form: str) -> dict:
    """The array decisions of S5t for the selections of the run, with the write area in every cell, and the largest
    block common to every design at which a robust decision stays robust (S5x)."""
    T.PLAN["forms"] = {form: rel}
    plan = T.plan_of(form)
    more = ["results/S5n_20261213_1926/sel", "results/S5p_each_20261216_1142/sel", "results/S5p_life_20261216_1441/sel"]
    plan["layout_runs"] = list(dict.fromkeys(plan["layout_runs"][:-1] + more + plan["layout_runs"][-1:]))
    L.CFG.clear()
    L.CFG.update(plan)
    area, conflicts = H.layout_areas()
    if conflicts:
        raise SystemExit(f"layouts of one cell with different areas: {conflicts}")
    sel = json.loads((ROOT / plan["s5f_run"] / "selections.json").read_text())["selections"]
    bb = json.loads((ROOT / plan["s5g_run"] / "periphery.json").read_text())["bounds_um2"]
    full = [tuple(bb["T"]), tuple(bb["M0"]), tuple(bb["S_dac"])]
    boxes = {"full": full, "external_supplies": [full[0], full[1], (0.0, 0.0)]}
    with open(ROOT / plan["e6_overhead"], encoding="utf-8") as fh:
        ds = [{"dataset": r["dataset"], "cells": float(r["cells"]), "features": int(r["features"])}
              for r in csv.DictReader(fh) if r["dataset"]]
    out, rows = {}, []
    for x in sel:
        for d in ds:
            row = {"scenario": x["scenario"], "group": x["group"], "dataset": d["dataset"], "cells": d["cells"]}
            for w in CFG["write_area_um2"]:
                a_w = {k: v + w for k, v in area.items()}
                an = {b: X.build(x, d, 1, a_w, "none", 0).analyse(boxes[b]) for b in CFG["boxes"]}
                row[f"{w:g}"] = {b: {"robust": v["robust"], "possible": v["possible"], "common_block_um2": X.margin_of(v)}
                                 for b, v in an.items()}
            rows.append(row)
    for scn in sorted({r["scenario"] for r in rows}):
        for d in ds:
            rs = [r for r in rows if (r["scenario"], r["dataset"]) == (scn, d["dataset"])]
            e = out.setdefault(f"{scn}|{d['dataset']}", {"cases": len(rs), "cells": d["cells"]})
            for w in CFG["write_area_um2"]:
                e[f"{w:g}"] = {b: {"robust": sum(r[f"{w:g}"][b]["robust"] for r in rs),
                                   "possible": sum(r[f"{w:g}"][b]["possible"] for r in rs),
                                   "common_block_per_cell_um2": dist([r[f"{w:g}"][b]["common_block_um2"] / d["cells"] for r in rs
                                                                      if r[f"{w:g}"][b]["common_block_um2"] is not None])}
                               for b in CFG["boxes"]}
    return {"summary": out, "rows": rows, "area": area}


def reproduces(mine: dict, form: str) -> Optional[dict]:
    """R1f: without a common area the decisions of a selection that S5t has read are those of S5t."""
    ref = {"each": "results/S5t_each_20261218_0904", "life": "results/S5t_life_20261218_0904"}[form]
    old = {(r["scenario"], r["group"], r["dataset"]): r for r in json.loads((ROOT / ref / "arrays" / "decision.json").read_text())["rows"]
           if r["bound"] == "shared"}
    bad = [k for r in mine["rows"] for k in [(r["scenario"], r["group"], r["dataset"])]
           if any(r["0"][b][q] != old[k][b][q] for b in CFG["boxes"] for q in ("robust", "possible"))]
    return {"reference": ref, "compared": len(mine["rows"]), "differ": bad, "pass": not bad and len(old) == len(mine["rows"])}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--selection", action="append", required=True)
    args = ap.parse_args()
    run = make_run_dir(ROOT / "results", "S6f", False)
    out = {"experiment": "S6f", "selections": {}, "inputs": {}}
    for rel in args.selection:
        dec = json.loads((ROOT / rel / "decision_s5p.json").read_text())
        form = dec["form"]
        arr = arrays(rel, form)
        area = arr.pop("area")
        pairs = dec["part_b"]["s5p"]["pairs"]
        rows = dec["slots"]["rows"]
        e = {"form": form, "cells": {f"{w:g}": ratio_counts(rows, lambda ks: w) for w in CFG["write_area_um2"]},
             "pairs": pair_table(pairs, area), "arrays": arr}
        used = sorted({r[f] for r in rows for f in ("U", "M") if r.get(f)})
        e["write_path"] = wp = write_areas(used)
        for q in wp.values():
            q["cells"] = {i: ratio_counts(rows, add.__getitem__) for i, add in q["added_um2"].items()}
            q["pairs"] = {i: dist([(area[p["M"]] + add[p["M"]]) / (area[p["U"]] + add[p["U"]]) for p in pairs])
                          for i, add in q["added_um2"].items()}
            q["Q2f"] = held_to(q["cells"])
        # R2f: the stored cell ratio of every pair from the areas used here
        e["Q1f"] = held_to(e["cells"])
        e["R2f"] = {"pairs": len(pairs), "largest_rel": max(abs(area[p["M"]] / area[p["U"]] / p["r_cell"] - 1.0) for p in pairs)}
        e["R2f"]["pass"] = e["R2f"]["largest_rel"] <= CFG["reproduction_rel"]
        if rel in ("results/S5p_each_20261216_1142", "results/S5p_life_20261216_1441"):
            e["R1f"] = reproduces(arr, form)
        out["selections"][rel] = e
        for f in ("decision_s5p.json", "sel/selections.json"):
            out["inputs"][f"{rel}/{f}"] = sha256_file(ROOT / rel / f)
    out["gate"] = all(e[k]["pass"] for e in out["selections"].values() for k in ("R1f", "R2f") if k in e)
    out["sha256"], out["end_jst"] = {f: sha256_file(ROOT / f) for f in FILES}, now_jst().isoformat(timespec="seconds")
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "decision_s6f.json", out, indent=1)
    print(run.relative_to(ROOT), "gate", out["gate"])
    for rel, e in out["selections"].items():
        for name, q in e["write_path"].items():
            du, dm = ([v for k, v in q["divider_ua"].items() if k[0] == f] for f in ("U", "M"))
            print(f"  write path {name}: dividers U {min(du):.0f} to {max(du):.0f}, M {min(dm):.0f} to {max(dm):.0f} uA", q["Q2f"])
            for i, tab in q["cells"].items():
                n = {k: sum(x[k + "_counts"][f"{R_MAX:g}"] for x in tab.values()) for k in ("smallest", "smallest_all", "same_node")}
                print(f"    {i} uA: median ratio {q['pairs'][i]['median']:.3f}, groups {n}")
        print(rel, {k: e[k]["pass"] for k in ("R1f", "R2f") if k in e}, "distinct pairs", e["pairs"]["distinct_pairs"], e["Q1f"])
        for w, q in e["pairs"]["ratio"].items():
            n = {k: sum(t[k + "_counts"][f"{R_MAX:g}"] for t in e["cells"][w].values()) for k in ("smallest", "smallest_all", "same_node")}
            print(f"  write area {w}: median {q['median']:.3f}, {q['at_or_below']}/{q['n']} pairs; groups {n}")
        for k, s in e["arrays"]["summary"].items():
            print("  ", k, {w: (s[w]["full"]["robust"], s[w]["external_supplies"]["robust"]) for w in ("0", "2", "6")}, "of", s["cases"],
                  "common block per cell", {b: round(s["0"][b]["common_block_per_cell_um2"]["median"], 2) for b in CFG["boxes"]
                                            if s["0"][b]["common_block_per_cell_um2"]})
    return 0


if __name__ == "__main__":
    sys.exit(main())
