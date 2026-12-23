#!/usr/bin/env python3
"""Independent check of S5x (array decisions of S5t with the replica group counted).

Written from the S5x protocol and the input files only. For both forms I rebuild
every case, the five variants and both boxes, and compare with decision_s5x.json.

Method: each region is a polytope in 3-D (box plus one half-space per other
baseline node). Worst and best of min_n f_n are found by exact vertex
enumeration of the region refined by the planes f_a = f_b; every value is
cross-checked by its own linear program (HiGHS) and bracketed by a 9x9x9 grid.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import statistics
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

NODES = ("dac_remap", "supply")
BOUNDS = ("shared", "per_feature_column")
BOXES = ("full", "external_supplies")
REL = 1e-6          # comparison tolerance, relative to max(1, |a|, |b|)
CLASS_TOL = 1e-9    # class tolerance of the protocol, times K of the baseline
NEAR = 1e-6         # a value within NEAR * K of zero is a near-tie
STEP = 1e-6         # margin step of R3x


# ---------------------------------------------------------------- inputs

def load_json(p):
    with open(p) as fh:
        return json.load(fh)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def counts(rec):
    return isinstance(rec, dict) and "ks" in rec and rec.get("status") != "unbuildable"


def read_datasets(path):
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            if not (r.get("dataset") or "").strip():
                continue
            out[r["dataset"]] = {"F": int(float(r["features"])), "N": float(r["cells"]),
                                 "dev": float(r["pcm_devices"])}
    return out


def read_areas(root, layout_runs):
    """First clean entry per ks, going through the runs in plan order; also conflicts."""
    area, seen = {}, {}
    for run in layout_runs:
        for c in load_json(root / run / "cells.json")["cells"]:
            if not c.get("clean"):
                continue
            seen.setdefault(c["cell"], set()).add(float(c["area_um2"]))
            area.setdefault(c["cell"], float(c["area_um2"]))
    conflicts = sorted(k for k, v in seen.items() if len(v) > 1)
    return area, conflicts


# ---------------------------------------------------------------- geometry

def cost_fn(node, c, k):
    """Affine cost k + w.p at point p = (T, M0, S)."""
    if node == "dac_remap":
        return k, np.array([c, 0.0, 0.0])
    if node == "supply":
        return k, np.array([0.0, c, 1.0])
    raise ValueError(node)


_COMB = {}


def combos(m):
    if m not in _COMB:
        _COMB[m] = np.array(list(itertools.combinations(range(m), 3)))
    return _COMB[m]


def box_cons(box):
    cons = []
    for i, (lo, hi) in enumerate(box):
        e = np.zeros(3)
        e[i] = 1.0
        cons += [(e, hi), (-e, -lo)]
    return cons


def feasible(P, cons, scale=1e-9):
    A = np.array([a for a, _ in cons])
    B = np.array([b for _, b in cons])
    viol = P @ A.T - B
    tol = scale * (np.abs(P) @ np.abs(A).T + np.abs(B) + 1.0)
    return np.all(viol <= tol, axis=1)


def vertices(cons, extra):
    planes = cons + extra
    A = np.array([a for a, _ in planes])
    B = np.array([b for _, b in planes])
    idx = combos(len(planes))
    M, R = A[idx], B[idx]
    det = np.linalg.det(M)
    ok = np.abs(det) > 1e-12 * np.prod(np.linalg.norm(M, axis=2), axis=1)
    P = np.linalg.solve(M[ok], R[ok][..., None])[..., 0]
    return P[feasible(P, cons)]


def region_cons(box, u, base):
    """Box plus cost(U_u) <= cost(U_v) for every other counting baseline v."""
    cons = box_cons(box)
    ku, wu = base[u]
    for v, (kv, wv) in base.items():
        if v != u:
            cons.append((wu - wv, kv - ku))
    return cons


def lp_values(box, cons_extra, fs):
    """Second line: worst by one LP with an extra variable, best by one LP per f."""
    bnds = [tuple(b) for b in box]
    A = [list(a) for a, _ in cons_extra]
    b = [bb for _, bb in cons_extra]
    # max t s.t. t <= k_n + w_n.p
    A2 = [a + [0.0] for a in A] + [list(-w) + [1.0] for _, w in fs]
    b2 = b + [k for k, _ in fs]
    r = linprog([0, 0, 0, -1.0], A_ub=A2, b_ub=b2, bounds=bnds + [(None, None)], method="highs")
    if r.status == 2:
        return None
    worst = -r.fun
    best = math.inf
    for k, w in fs:
        r = linprog(list(w), A_ub=A or None, b_ub=b or None, bounds=bnds, method="highs")
        best = min(best, r.fun + k)
    return worst, best


def slack(box, cons_extra):
    """Largest normalised slack of the region constraints (<= 0 means no interior)."""
    if not cons_extra:
        return math.inf
    A = [list(a / np.linalg.norm(a)) + [1.0] for a, _ in cons_extra]
    b = [bb / np.linalg.norm(a) for a, bb in cons_extra]
    r = linprog([0, 0, 0, -1.0], A_ub=A, b_ub=b, bounds=[tuple(x) for x in box] + [(None, None)],
                method="highs")
    return -math.inf if r.status == 2 else -r.fun


def solve_case(box, base, cand, r_max, with_lp=True):
    """base: {u: (k, w)}; cand: {u: [(k, w), ...]} of the co-design cells u>n."""
    regions, lp_dev = {}, 0.0
    span = max(hi - lo for lo, hi in box)
    for u in base:
        cons = region_cons(box, u, base)
        extra_cons = cons[6:]
        ku = base[u][0]
        fs = [(k - r_max * base[u][0], w - r_max * base[u][1]) for k, w in cand.get(u, [])]
        planes = []
        for (ka, wa), (kb, wb) in itertools.combinations(fs, 2):
            if np.linalg.norm(wa - wb) > 0:
                planes.append((wa - wb, kb - ka))
        V = vertices(cons, planes)
        sl = slack(box, extra_cons)
        # a region with no interior (it touches only on a face) is tolerance-sensitive
        reg = {"empty": len(V) == 0, "K": ku, "thin": -1e-6 * span <= sl <= 1e-6 * span}
        if len(V) and fs:
            vals = np.min(np.array([k + V @ w for k, w in fs]), axis=0)
            reg["worst"], reg["best"] = float(vals.max()), float(vals.min())
            tol = CLASS_TOL * ku
            reg["robust"], reg["possible"] = reg["worst"] <= tol, reg["best"] <= tol
            if with_lp:
                lv = lp_values(box, extra_cons, fs)
                if lv is None:
                    lp_dev = math.inf
                else:
                    for a, b in zip(lv, (reg["worst"], reg["best"])):
                        lp_dev = max(lp_dev, abs(a - b) / max(1.0, abs(b), ku))
        elif len(V):
            reg["no_M"] = True
        if with_lp and len(V) == 0 and lp_values(box, extra_cons, fs or [(0.0, np.zeros(3))]) is not None:
            lp_dev = math.inf
        regions[u] = reg
    live = [g for g in regions.values() if not g["empty"]]
    robust = all("worst" in g and g["robust"] for g in live)
    possible = any("best" in g and g["possible"] for g in live)
    return {"regions": regions, "robust": robust, "possible": possible, "lp_dev": lp_dev,
            "fs": {u: [(k - r_max * base[u][0], w - r_max * base[u][1]) for k, w in cand.get(u, [])]
                   for u in base}}


def grid_values(box, base, cand, n):
    axes = [np.linspace(lo, hi, n) for lo, hi in box]
    P = np.array(np.meshgrid(*axes, indexing="ij")).reshape(3, -1).T
    cu = {u: k + P @ w for u, (k, w) in base.items()}
    low = np.min(np.array(list(cu.values())), axis=0)
    rmax, rmin = -math.inf, math.inf
    for u, c in cu.items():
        tied = np.abs(c - low) <= 1e-12 * np.abs(low)
        if not tied.any():
            continue
        if not cand.get(u):
            rmax = math.inf
            continue
        cm = np.min(np.array([k + P @ w for k, w in cand[u]]), axis=0)
        r = cm[tied] / c[tied]
        rmax, rmin = max(rmax, float(r.max())), min(rmin, float(r.min()))
    return rmax, rmin, P


def grid_bracket(P, box, base, res):
    """Grid points in a region must not exceed worst nor go below best."""
    bad = 0
    for u, g in res["regions"].items():
        if "worst" not in g:
            continue
        inside = feasible(P, region_cons(box, u, base), 1e-12)
        if not inside.any():
            continue
        vals = np.min(np.array([k + P[inside] @ w for k, w in res["fs"][u]]), axis=0)
        tol = 1e-9 * max(1.0, g["K"])
        bad += int(vals.max() > g["worst"] + tol) + int(vals.min() < g["best"] - tol)
    return bad


# ---------------------------------------------------------------- one row

def variant_designs(sel, area, N, c, kind, P):
    base, cand = {}, {}
    for u in NODES:
        rec = sel["U"].get(u)
        if counts(rec):
            A = area[rec["ks"]]
            base[u] = cost_fn(rec["ks"].split("|")[1], c, (N + P) * A)
    for key, rec in sel["M"].items():
        if not counts(rec):
            continue
        u = key.split(">")[0]
        if u not in base:
            continue
        A = area[rec["ks"]]
        if kind == "baseline_cells":
            k = N * A + P * area[sel["U"][u]["ks"]]
        else:
            k = (N + P) * A
        cand.setdefault(u, []).append(cost_fn(rec["ks"].split("|")[1], c, k))
    return base, cand


def work(task):
    sel, area, N, c, boxes, variants, r_max, n_grid = task
    out, extra = {}, {"lp_dev": 0.0, "bracket": 0, "grid_rule": 0, "r3x": []}
    for name, kind, P in variants:
        base, cand = variant_designs(sel, area, N, c, kind, P)
        v = {}
        for bx in BOXES:
            v[bx] = solve_case(boxes[bx], base, cand, r_max)
            extra["lp_dev"] = max(extra["lp_dev"], v[bx]["lp_dev"])
        gmax, gmin, Pg = grid_values(boxes["full"], base, cand, n_grid)
        v["grid_r_max"], v["grid_r_min"] = gmax, gmin
        extra["bracket"] += grid_bracket(Pg, boxes["full"], base, v["full"])
        # robust means no grid r_eff above r_max; not possible means none at or below
        if v["full"]["robust"] and gmax > r_max * (1 + 1e-9):
            extra["grid_rule"] += 1
        if not v["full"]["possible"] and gmin <= r_max * (1 - 1e-9):
            extra["grid_rule"] += 1
        for bx in BOXES:
            v[bx]["base"], v[bx]["cand"] = base, cand
        out[name] = v
    # margins and R3x on the variant without a group
    margins = {}
    for bx in BOXES:
        res = out["none"][bx]
        if not res["robust"]:
            margins[bx] = None
            continue
        m = min(-g["worst"] / (1 - r_max) for g in res["regions"].values() if not g["empty"])
        margins[bx] = m
        for R, want in (((1 - STEP) * m, True), ((1 + STEP) * m + 1e-6, False)):
            b2 = {u: (k + R, w) for u, (k, w) in res["base"].items()}
            c2 = {u: [(k + R, w) for k, w in L] for u, L in res["cand"].items()}
            got = solve_case(boxes[bx], b2, c2, r_max, with_lp=False)["robust"]
            if got != want:
                extra["r3x"].append([bx, R, want, got])
    for v in out.values():
        for bx in BOXES:
            v[bx].pop("base"), v[bx].pop("cand"), v[bx].pop("fs"), v[bx].pop("lp_dev")
    return out, margins, extra


# ---------------------------------------------------------------- comparing

class Cmp:
    def __init__(self):
        self.n, self.diffs, self.near = 0, [], []

    def eq(self, path, mine, theirs, near=False):
        self.n += 1
        if same(mine, theirs):
            return True
        (self.near if near else self.diffs).append({"path": path, "expected": mine, "found": theirs})
        return False


def same(a, b):
    num = (int, float)
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None:
        return type(a) is type(b) and a == b
    if isinstance(a, num) and isinstance(b, num):
        if math.isinf(a) or math.isinf(b) or math.isnan(a) or math.isnan(b):
            return a == b
        return abs(a - b) <= REL * max(1.0, abs(a), abs(b))
    return a == b


def region_value(pt, u, res_designs, box, r_max):
    """My cost at a stored point: in box, in region, and min_n f_n."""
    base, cand = res_designs
    p = np.array(pt, float)
    in_box = all(lo - 1e-9 * max(1, abs(lo)) <= x <= hi + 1e-9 * max(1, abs(hi))
                 for x, (lo, hi) in zip(p, box))
    in_reg = bool(feasible(p[None, :], region_cons(box, u, base), 1e-9)[0])
    ku, wu = base[u]
    val = min(k - r_max * ku + p @ (w - r_max * wu) for k, w in cand[u])
    return in_box, in_reg, float(val)


def cmp_box(C, path, mine, st, sel, designs, box, r_max, near_ok):
    """Compare one box of one variant; return True if any near-tie was involved."""
    regs = st.get("regions", {})
    C.eq(path + ".regions(keys)", sorted(mine["regions"]), sorted(regs))
    near_any = False
    for u, g in mine["regions"].items():
        s, p = regs.get(u, {}), f"{path}.regions.{u}"
        C.eq(p + ".empty", g["empty"], s.get("empty"), near=g["thin"])
        C.eq(p + ".no_M", bool(g.get("no_M")), bool(s.get("no_M")))
        if "worst" not in g:
            continue
        nw = abs(g["worst"]) <= NEAR * g["K"]
        nb = abs(g["best"]) <= NEAR * g["K"]
        near_any |= nw or nb
        C.eq(p + ".worst_um2", g["worst"], s.get("worst_um2"))
        C.eq(p + ".best_um2", g["best"], s.get("best_um2"))
        C.eq(p + ".robust", g["robust"], s.get("robust"), near=nw)
        C.eq(p + ".possible", g["possible"], s.get("possible"), near=nb)
        if designs is not None:
            for w in ("worst", "best"):
                pt = s.get(w + "_point")
                if pt is None:
                    C.eq(p + f".{w}_point(present)", True, False)
                    continue
                ib, ir, val = region_value(pt, u, designs, box, r_max)
                C.eq(p + f".{w}_point(in box)", True, ib)
                C.eq(p + f".{w}_point(in region)", True, ir)
                C.eq(p + f".{w}_point(value)", val, s.get(w + "_um2"))
    C.eq(path + ".robust", mine["robust"], st.get("robust"), near=near_any and near_ok)
    C.eq(path + ".possible", mine["possible"], st.get("possible"), near=near_any and near_ok)
    return near_any


def rel(p, root):
    try:
        return str(p.resolve().relative_to(root.resolve()))
    except ValueError:
        return p.name


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument("--run", required=True)
    ap.add_argument("--out")
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--allow-missing-inputs", action="store_true")
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    t0 = time.time()
    root = Path(a.root)
    run = Path(a.run) if Path(a.run).is_absolute() else root / a.run
    plan = load_json(run / "config_used.json")
    res = load_json(run / "decision_s5x.json")
    r_max = float(plan["r_max"])
    C, own = Cmp(), {}
    not_rebuilt = set()

    def check(name, ok, detail=None):
        own[name] = {"pass": bool(ok), "detail": detail}

    s1 = load_json(root / plan["s1_config"])["reference_setting"]["replicas"]
    check("replicas_equal_S1", plan["replicas"] == s1, {"s1": s1, "plan": plan["replicas"]})
    C.eq("experiment", "S5x", res.get("experiment"))
    C.eq("r_max", r_max, res.get("r_max"))
    C.eq("replicas", s1, res.get("replicas"))
    C.eq("places", list(plan["places"]), res.get("places"))
    variants = [("none", None, 0)] + [(f"{k}|{P}", k, P) for P in plan["places"]
                                      for k in ("own_cells", "baseline_cells")]
    gate_mine = {}

    for form, s5t in plan["forms"].items():
        F = res["forms"].get(form, {})
        fp = f"forms.{form}"
        s5t_dir = root / s5t
        tp = load_json(s5t_dir / "config_used.json")
        dec = load_json(s5t_dir / "decision_s5t.json")
        ic1 = load_json(s5t_dir / "independent_check_s5t.json").get("pass")
        ic2 = load_json(s5t_dir / "arrays" / "independent_check.json").get("pass")
        per = load_json(root / tp["s5g_run"] / "periphery.json")
        b = per["bounds_um2"]
        boxes = {"full": [list(b["T"]), [0.0, b["M0"][1]], [0.0, b["S_dac"][1]]]}
        boxes["external_supplies"] = [boxes["full"][0], boxes["full"][1], [0.0, 0.0]]
        stored = load_json(s5t_dir / "arrays" / "decision.json")
        needed = {f"{tp['s5f_run']}/selections.json", f"{tp['s5g_run']}/periphery.json",
                  tp["e6_overhead"]} | {f"{r}/cells.json" for r in tp["layout_runs"]} | {
                  f"{s5t}/{x}" for x in ("arrays/decision.json", "config_used.json", "decision_s5t.json",
                                         "independent_check_s5t.json", "arrays/independent_check.json")}
        r0 = {"form": dec.get("form") == form, "smoke": dec.get("smoke") is False,
              "gate": dec.get("gate", {}).get("pass") is True, "indep": ic1 is True and ic2 is True,
              "plan": (tp["r_max"] == r_max and tp["grid_points_per_axis"] == 9
                       and dec.get("source") == tp["s5f_run"] and (per.get("gate") is True or (isinstance(per.get("gate"), dict)
                                                                       and per["gate"].get("pass") is True))
                       and stored["boxes_um2"]["full"] == boxes["full"]
                       and stored["boxes_um2"]["external_supplies"] == boxes["external_supplies"]
                       and sorted(F.get("inputs", {})) == sorted(needed))}
        check(f"{form}.R0x", all(r0.values()), r0)
        C.eq(fp + ".s5t_run", s5t, F.get("s5t_run"))
        C.eq(fp + ".source", tp["s5f_run"], F.get("source"))
        for bx in BOXES:
            C.eq(f"{fp}.boxes_um2.{bx}", json.dumps(boxes[bx]), json.dumps(F.get("boxes_um2", {}).get(bx)))
        # input hashes (R5x on my side)
        bad, missing = [], []
        for path, h in F.get("inputs", {}).items():
            q = root / path
            if not q.exists():
                missing.append(path)
                continue
            if sha256(q) != h:
                bad.append(path)
        check(f"{form}.input_hashes", not bad and (a.allow_missing_inputs or not missing),
              {"files": len(F.get("inputs", {})), "changed": bad, "missing": missing})

        ds = read_datasets(root / tp["e6_overhead"])
        area, conflicts = read_areas(root, tp["layout_runs"])
        sels = load_json(root / tp["s5f_run"] / "selections.json")["selections"]
        kcheck = [k for s in sels for k, rec in s["M"].items()
                  if counts(rec) and rec["ks"].split("|")[1] != k.split(">")[1]]
        check(f"{form}.M_key_node_matches_ks", not kcheck, kcheck[:5])
        C.eq(fp + ".cases", len(sels) * len(ds) * len(BOUNDS), F.get("cases"))
        # shares
        for d, x in ds.items():
            sh = F.get("shares", {}).get(d, {})
            C.eq(f"{fp}.shares.{d}.cells", x["N"], sh.get("cells"))
            C.eq(f"{fp}.shares.{d}.pcm_devices", x["dev"], sh.get("pcm_devices"))
            C.eq(f"{fp}.shares.{d}.replica_devices_over_array_devices", s1 / x["dev"],
                 sh.get("replica_devices_over_array_devices"))
            for P in plan["places"]:
                C.eq(f"{fp}.shares.{d}.places_over_cells.{P}", P / x["N"],
                     sh.get("places_over_cells", {}).get(str(P)))
        C.eq(fp + ".shares(keys)", sorted(ds), sorted(F.get("shares", {})))

        tasks, keys = [], []
        for s in sels:
            for bd in BOUNDS:
                for d, x in ds.items():
                    c = 1.0 if bd == "shared" else float(x["F"])
                    keys.append((s["scenario"], s["group"], d, bd))
                    tasks.append((s, area, x["N"], c, boxes, variants, r_max, tp["grid_points_per_axis"]))
        with ProcessPoolExecutor(max_workers=max(1, a.workers)) as ex:
            results = list(ex.map(work, tasks, chunksize=8))

        rows_st = {}
        for r in F.get("rows", []):
            k = (r.get("scenario"), r.get("group"), r.get("dataset"), r.get("bound"))
            if k in rows_st:
                C.eq(f"{fp}.rows[{'|'.join(map(str, k))}](duplicate)", 1, 2)
            rows_st[k] = r
        C.eq(fp + ".rows(count)", len(keys), len(F.get("rows", [])))
        s5t_rows = {(r["scenario"], r["group"], r["dataset"], r["bound"]): r for r in stored["rows"]}
        R1 = Cmp()
        lp_dev, bracket, grid_rule, r3x, nmarg = 0.0, 0, 0, [], 0
        summ = {}
        for k, task, (out, margins, extra) in zip(keys, tasks, results):
            sel, _, N, c = task[:4]
            lp_dev = max(lp_dev, extra["lp_dev"])
            bracket += extra["bracket"]
            grid_rule += extra["grid_rule"]
            r3x += [[*k, *v] for v in extra["r3x"]]
            nmarg += sum(m is not None for m in margins.values())
            rp = f"{fp}.rows[{'|'.join(k)}]"
            sr = rows_st.get(k)
            if sr is None:
                C.eq(rp, "present", "missing")
                continue
            areas = {u: area[sel["U"][u]["ks"]] for u in NODES if counts(sel["U"].get(u))}
            C.eq(rp + ".baseline_cell_areas_um2(keys)", sorted(areas), sorted(sr.get("baseline_cell_areas_um2", {})))
            for u, A in areas.items():
                C.eq(f"{rp}.baseline_cell_areas_um2.{u}", A, sr.get("baseline_cell_areas_um2", {}).get(u))
            for bx in BOXES:
                C.eq(f"{rp}.margin_um2.{bx}", margins[bx], sr.get("margin_um2", {}).get(bx))
            g = summ.setdefault(f"{k[0]}|{k[3]}|{k[2]}", {"cases": 0, "near": {}, "m": {bx: [] for bx in BOXES}})
            g["cases"] += 1
            for bx in BOXES:
                if margins[bx] is not None:
                    g["m"][bx].append(margins[bx])
            for name, kind, P in variants:
                mv, sv = out[name], sr.get(name, {})
                designs_v = variant_designs(sel, area, N, c, kind, P)
                for bx in BOXES:
                    near = cmp_box(C, f"{rp}.{name}.{bx}", mv[bx], sv.get(bx, {}), sel, designs_v,
                                   task[4][bx], r_max, True)
                    if near:
                        g["near"][(name, bx)] = g["near"].get((name, bx), 0) + 1
                    g.setdefault((name, bx), []).append(mv[bx])
                for gk in ("grid_r_max", "grid_r_min"):
                    C.eq(f"{rp}.{name}.{gk}", mv[gk], sv.get(gk))
            # R1x: my 'none' against the stored S5t decisions
            st = s5t_rows.get(k)
            if st is None:
                R1.eq(rp + "(S5t row)", "present", "missing")
            else:
                for bx in BOXES:
                    cmp_box(R1, f"S5t{rp[len(fp):]}.{bx}", out["none"][bx], st[bx], sel, None, None, r_max, True)
                for gk in ("grid_r_max", "grid_r_min"):
                    R1.eq(f"S5t{rp[len(fp):]}.{gk}", out["none"][gk], st.get(gk))
        check(f"{form}.R1x_none_equals_S5t", not R1.diffs,
              {"values": R1.n, "differences": R1.diffs[:20], "near_ties": R1.near[:20]})
        check(f"{form}.lp_vs_vertices", lp_dev <= 1e-7, {"max_rel_dev": lp_dev})
        check(f"{form}.grid_bracket", bracket == 0, {"violations": bracket})
        check(f"{form}.grid_rule_R2h", grid_rule == 0, {"violations": grid_rule})
        check(f"{form}.R3x_margin", not r3x, {"margins": nmarg, "violations": r3x[:20]})
        check(f"{form}.layout_conflicts", not conflicts, conflicts[:20])

        # summary
        SS = F.get("summary", {})
        C.eq(fp + ".summary(keys)", sorted(summ), sorted(SS))
        for key, g in summ.items():
            sp, s = f"{fp}.summary.{key}", SS.get(key, {})
            C.eq(sp + ".cases", g["cases"], s.get("cases"))
            for bx in BOXES:
                base_rob = [x["robust"] for x in g[("none", bx)]]
                for name, _, _ in variants:
                    L = g[(name, bx)]
                    nr = g["near"].get((name, bx), 0) + g["near"].get(("none", bx), 0)
                    sv = s.get(bx, {}).get(name, {})
                    C.eq(f"{sp}.{bx}.{name}.robust", sum(x["robust"] for x in L), sv.get("robust"), near=False)
                    C.eq(f"{sp}.{bx}.{name}.possible", sum(x["possible"] for x in L), sv.get("possible"))
                    if name != "none":
                        gained = sum(x["robust"] and not b0 for x, b0 in zip(L, base_rob))
                        lost = sum(b0 and not x["robust"] for x, b0 in zip(L, base_rob))
                        C.eq(f"{sp}.{bx}.{name}.robust_gained", gained, sv.get("robust_gained"))
                        C.eq(f"{sp}.{bx}.{name}.robust_lost", lost, sv.get("robust_lost"))
                    if nr:
                        own.setdefault("near_tie_groups", {"pass": True, "detail": []})["detail"].append(
                            [form, key, bx, name, nr])
                m = g["m"][bx]
                want = None if not m else {"n": len(m), "min": min(m), "median": statistics.median(m), "max": max(m)}
                got = s.get(bx, {}).get("margin_um2")
                if want is None or got is None:
                    C.eq(f"{sp}.{bx}.margin_um2", want, got)
                else:
                    for st_k in ("n", "min", "median", "max"):
                        C.eq(f"{sp}.{bx}.margin_um2.{st_k}", want[st_k], got.get(st_k))
        gate_mine[form] = {"R1x_rows": len(keys), "R2x_cases": len(keys) * len(variants),
                           "R3x_margins": nmarg, "R5x_files": len(F.get("inputs", {}))}
        not_rebuilt |= {f"{fp}.rows[*].<variant>.<box>.regions.<node>.worst_point / best_point "
                        "(not compared: not unique; each one validated for box, region and value)",
                        f"{fp}.inputs (not rebuilt: hashed against the files, see own checks)"}

    # gate counts and flags of the result against my side
    G = res.get("gate", {})
    for form, gm in gate_mine.items():
        g = G.get(form, {})
        C.eq(f"gate.{form}.R1x.rows", gm["R1x_rows"], g.get("R1x", {}).get("rows"))
        C.eq(f"gate.{form}.R2x.cases", gm["R2x_cases"], g.get("R2x", {}).get("cases"))
        C.eq(f"gate.{form}.R3x.margins", gm["R3x_margins"], g.get("R3x", {}).get("margins"))
        C.eq(f"gate.{form}.R5x.files", gm["R5x_files"], g.get("R5x", {}).get("files"))
        ok = all(v["pass"] for k, v in own.items() if k.startswith(form + "."))
        C.eq(f"gate.{form}.pass", ok, g.get("pass"))
    C.eq("gate.replicas_of_s1.pass", own["replicas_equal_S1"]["pass"], G.get("replicas_of_s1", {}).get("pass"))
    C.eq("gate.pass", all(v["pass"] for v in own.values()), G.get("pass"))
    not_rebuilt |= {"gate.<form>.R*x.violations/first/changed lists (only counts and pass flags compared)",
                    "gate.<form>.R0x fields (rebuilt as my own check R0x, only gate.<form>.pass compared)"}

    passed = not C.diffs and all(v["pass"] for v in own.values())
    summary = {"script": "s5x_replica_check.py", "run": rel(run, root), "values_compared": C.n,
               "differences": C.diffs, "near_ties": C.near, "n_differences": len(C.diffs),
               "n_near_ties": len(C.near), "not_rebuilt": sorted(not_rebuilt), "own_checks": own,
               "tolerance": {"rel": REL, "class": CLASS_TOL, "near_tie": NEAR},
               "seconds": round(time.time() - t0, 1), "pass": passed}
    if not a.no_write:
        out = Path(a.out) if a.out else run / "independent_check.json"
        if not out.is_absolute():
            out = root / out
        out.write_text(json.dumps(summary, indent=1, default=str))
    print(f"S5x independent check: {C.n} values compared, {len(C.diffs)} differences, "
          f"{len(C.near)} near-ties, {time.time() - t0:.1f} s")
    for d in C.diffs[:15]:
        print("  DIFF", d["path"], "expected", d["expected"], "found", d["found"])
    for k, v in own.items():
        if not v["pass"]:
            print("  OWN CHECK FAILED", k, json.dumps(v["detail"], default=str)[:300])
    print("PASS" if passed else "FAIL")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
