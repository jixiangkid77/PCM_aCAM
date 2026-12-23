"""S5h: array decisions of the S5f selections over the periphery box of S5g (protocol: experiments/S5h_protocol.md).

    python experiments/S5h_robust.py [--smoke]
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
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pcm_acam.io_utils import make_run_dir, now_jst, write_json  # noqa: E402

CFG = json.loads((ROOT / "experiments" / "S5h_config.json").read_text())
K = 1e-3            # areas in 10^3 um^2 inside the linear programs
R_MAX = CFG["r_max"]
TOL = 1e-9
NODES = ("dac_remap", "supply")


def is_rec(r) -> bool:
    return isinstance(r, dict) and "ks" in r and r.get("status") != "unbuildable"


def layout_areas():
    area, conflicts = {}, []
    for src in CFG["layout_runs"]:
        for c in json.loads((ROOT / src / "cells.json").read_text())["cells"]:
            if not c.get("clean"):
                continue
            old = area.get(c["cell"])
            if old is not None and abs(old - c["area_um2"]) > 1e-9:
                conflicts.append(c["cell"])
            area.setdefault(c["cell"], c["area_um2"])
    return area, conflicts


def coef(ks: str, n_cells: float, a: float, copies: int):
    """Cost of an array of design ks as c0 + c . (T, M0, S)."""
    node = ks.split("|")[1]
    return n_cells * a, (np.array([copies, 0.0, 0.0]) if node == "dac_remap" else np.array([0.0, copies, 1.0]))


class Case:
    """One group, dataset and table bound."""

    def __init__(self, x: dict, d: dict, copies: int, area: dict):
        self.U = {n: coef(u["ks"], d["cells"], area[u["ks"]], copies) + (u["ks"],)
                  for n, u in x["U"].items() if is_rec(u)}
        self.M = {un: {} for un in self.U}
        for k, m in x["M"].items():
            un, n = k.split(">")
            if un in self.U and is_rec(m):
                self.M[un][n] = coef(m["ks"], d["cells"], area[m["ks"]], copies) + (m["ks"],)

    @staticmethod
    def cost(c, p):
        return c[0] + float(c[1] @ np.asarray(p))

    def region(self, un: str):
        """A_ub, b_ub (in K units) of: cost(U_un) <= cost(U_v) for every other v."""
        a_, b_ = [], []
        for v, cv in self.U.items():
            if v != un:
                cu = self.U[un]
                a_.append(cu[1] - cv[1])
                b_.append((cv[0] - cu[0]) * K)
        return a_, b_

    def choices(self, p):
        """Every (U node, M node) that the cost rule can pick at p (ties count for all tied designs)."""
        cu = {n: self.cost(c, p) for n, c in self.U.items()}
        lo = min(cu.values())
        out = []
        for un in [n for n, v in cu.items() if v <= lo + TOL * max(1.0, lo)]:
            cm = {n: self.cost(c, p) for n, c in self.M[un].items()}
            if not cm:
                out.append((un, None, np.inf))
                continue
            lm = min(cm.values())
            out += [(un, n, v / cu[un]) for n, v in cm.items() if v <= lm + TOL * max(1.0, lm)]
        return out

    def r_worst(self, p) -> float:
        return max(c[2] for c in self.choices(p))

    def r_best(self, p) -> float:
        return min(c[2] for c in self.choices(p))

    def analyse(self, box):
        """Largest and smallest value over the box of min_n [cost(M_un,n) - R_MAX cost(U_un)], on the region where
        U_un is the cheapest baseline. robust: the largest is <= 0 for every non-empty region."""
        bounds = [(lo * K, hi * K) for lo, hi in box]
        out = {"regions": {}}
        robust, possible = True, False
        for un, cu in self.U.items():
            a_r, b_r = self.region(un)
            feas = linprog(np.zeros(3), A_ub=a_r or None, b_ub=b_r or None, bounds=bounds, method="highs")
            if feas.status != 0:
                out["regions"][un] = {"empty": True}
                continue
            ms = self.M[un]
            if not ms:
                out["regions"][un] = {"empty": False, "no_M": True}
                robust = False
                continue
            f = [(cm[0] - R_MAX * cu[0], cm[1] - R_MAX * cu[1]) for cm in ms.values()]
            # worst: max t s.t. t <= f_n(x), x in region and box; variables (x, t)
            a_ub = [list(-fv) + [1.0] for _, fv in f] + [list(r_) + [0.0] for r_ in a_r]
            b_ub = [fc * K for fc, _ in f] + list(b_r)
            w = linprog([0, 0, 0, -1.0], A_ub=a_ub, b_ub=b_ub, bounds=bounds + [(None, None)], method="highs")
            if w.status != 0:
                raise RuntimeError(f"worst-case program failed: {w.message}")
            worst, pw = w.x[3] / K, [float(v) / K for v in w.x[:3]]
            best, pb = np.inf, None
            for fc, fv in f:
                b = linprog(list(fv), A_ub=a_r or None, b_ub=b_r or None, bounds=bounds, method="highs")
                if b.status != 0:
                    raise RuntimeError(f"best-case program failed: {b.message}")
                val = b.fun / K + fc
                if val < best:
                    best, pb = val, [float(v) / K for v in b.x]
            scale = cu[0]
            reg = {"empty": False, "worst_um2": worst, "worst_point": pw, "best_um2": best, "best_point": pb,
                   "robust": bool(worst <= TOL * scale), "possible": bool(best <= TOL * scale)}
            out["regions"][un] = reg
            robust &= reg["robust"]
            possible |= reg["possible"]
        out["robust"], out["possible"] = bool(robust), bool(possible)
        return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    run = make_run_dir(ROOT / "results", "S5h", args.smoke)
    area, conflicts = layout_areas()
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
    if args.smoke:
        sel = [x for x in sel if x["group"] in CFG["smoke_groups"]]
    grid_n = CFG["grid_points_per_axis"]
    grid = [np.linspace(lo, hi, grid_n) for lo, hi in full]
    dec_by = {(g["scenario"], g["group"]): g for g in dec["groups"]}
    rows, r1, r2 = [], {"compared": 0, "mismatch": []}, {"compared": 0, "violations": []}
    for x in sel:
        for d in ds:
            for bname, copies in (("shared", 1), ("per_feature_column", d["features"])):
                c = Case(x, d, copies, area)
                row = {"scenario": x["scenario"], "group": x["group"], "dataset": d["dataset"], "bound": bname}
                # R1h: the S5f points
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
                # R2h: witnesses and grid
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
    write_json(run / "decision.json", {"gate": {"R1h": {k: v for k, v in r1.items()}, "R2h": r2,
                                                "layout_conflicts": conflicts},
                                       "boxes_um2": boxes, "labels": labels if gate else {},
                                       "labels_if_gate_passed": labels, "rows": rows,
                                       "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(run.relative_to(ROOT))
    print(json.dumps({"R1h": {"pass": r1["pass"], "compared": r1["compared"]},
                      "R2h": {"pass": r2["pass"], "compared": r2["compared"], "violations": r2["violations"][:5]},
                      "conflicts": conflicts}, indent=1))
    for k, v in labels.items():
        print(k, v)
    return 0


if __name__ == "__main__":
    sys.exit(main())
