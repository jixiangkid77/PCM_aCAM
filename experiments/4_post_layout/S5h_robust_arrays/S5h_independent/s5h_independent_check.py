#!/usr/bin/env python3
"""S5h, check R3h: independent recomputation of the classes and labels.

Written from experiments/S5h_protocol.md and the input files only.

Method (exact, rational arithmetic, no linear-programming solver):
  The cost of every design is affine in p = (T, M0, S).  For a baseline
  node u, the region R_u where U_u is cheapest (ties included, so the
  region is closed) is the box cut by at most one half-space.  On R_u,
  g_n(p) = cost(M_{u,n}) - r_max * cost(U_u) is affine.
    worst(u) = max over R_u of min_n g_n(p)
    best(u)  = min over R_u of min_n g_n(p)
  min_n g_n is concave and piecewise affine; its pieces are R_u cut by
  the planes g_a = g_b.  The maximum is attained at a vertex of a piece,
  the minimum at a vertex of R_u.  All vertices are enumerated by taking
  every choice of d planes (d = number of free coordinates of the box)
  among the box faces, the plane cost(U_a) = cost(U_b) and the planes
  g_a = g_b, solving the linear system with fractions and keeping the
  feasible solutions.
  All input numbers are taken as the decimal strings found in the files
  and converted to fractions, so no tolerance is involved.
"""
import argparse
import csv
import itertools
import json
import os
import sys
from fractions import Fraction

F = Fraction
NODES = ("dac_remap", "supply")
BOXES = ("full", "external_supplies", "low_corner", "high_corner")
BOUNDS = ("shared", "per_feature_column")


def load_json(path):
    with open(path) as fh:
        return json.load(fh, parse_float=Fraction, parse_int=Fraction)


def usable(rec):
    return isinstance(rec, dict) and "ks" in rec and rec.get("status") != "unbuildable"


def node_of(ks):
    return ks.split("|")[1]


# ---------------------------------------------------------------- cost model
# an affine function of p = (T, M0, S) is a tuple (k, aT, aM0, aS)

def cost_fn(ks, area, n_cells, copies):
    node = node_of(ks)
    base = n_cells * area[ks]
    if node == "dac_remap":
        return (base, copies, F(0), F(0))
    if node == "supply":
        return (base, F(0), copies, F(1))
    raise ValueError("unknown node in " + ks)


def ev(fn, p):
    return fn[0] + fn[1] * p[0] + fn[2] * p[1] + fn[3] * p[2]


def sub(f, g, scale=F(1)):
    return tuple(a - scale * b for a, b in zip(f, g))


# ------------------------------------------------------- vertex enumeration

def solve(rows):
    """Solve a square system rows = [(coeffs, rhs)], exact; None if singular."""
    n = len(rows)
    m = [list(c) + [r] for c, r in rows]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if m[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        m[col], m[piv] = m[piv], m[col]
        pv = m[col][col]
        m[col] = [x / pv for x in m[col]]
        for r in range(n):
            if r != col and m[r][col] != 0:
                fac = m[r][col]
                m[r] = [x - fac * y for x, y in zip(m[r], m[col])]
    return [m[i][n] for i in range(n)]


def vertices(box, ineqs, planes):
    """Candidate points of the box (list of (lo, hi) per coordinate).

    ineqs:  affine functions h with the constraint h(p) <= 0 (region).
    planes: affine functions e; the planes e(p) = 0 cut the region into
            the pieces on which the objective is affine.
    Returns the list of all points that are vertices of some piece
    (every point returned lies in the region).  Empty list: region empty.
    """
    free = [i for i in range(3) if box[i][0] != box[i][1]]
    fixed = {i: box[i][0] for i in range(3) if box[i][0] == box[i][1]}
    d = len(free)

    def reduce(fn):
        k = fn[0] + sum(fn[1 + i] * v for i, v in fixed.items())
        return ([fn[1 + i] for i in free], -k)      # coeffs . x = rhs

    def full_point(x):
        p = [None, None, None]
        for i, v in fixed.items():
            p[i] = v
        for j, i in enumerate(free):
            p[i] = x[j]
        return tuple(p)

    def feasible(p):
        for i in range(3):
            if p[i] < box[i][0] or p[i] > box[i][1]:
                return False
        return all(ev(h, p) <= 0 for h in ineqs)

    if d == 0:
        p = full_point([])
        return [p] if feasible(p) else []

    cand = []
    for j, i in enumerate(free):
        unit = [F(1) if k == j else F(0) for k in range(d)]
        cand.append((unit, box[i][0]))
        cand.append((unit, box[i][1]))
    for fn in list(ineqs) + list(planes):
        co, rhs = reduce(fn)
        if any(c != 0 for c in co):
            cand.append((co, rhs))
    out = set()
    for combo in itertools.combinations(cand, d):
        x = solve(list(combo))
        if x is None:
            continue
        p = full_point(x)
        if feasible(p):
            out.add(p)
    return sorted(out)


# ------------------------------------------------------------ one case, box

def analyse(u_fns, m_fns, box, r_max):
    """u_fns: {node: cost fn of U_node}; m_fns: {u node: {m node: cost fn}}.

    Returns robust, possible and per-region details.
    """
    regions = {}
    for u, cu in u_fns.items():
        ineqs = [sub(cu, cv) for v, cv in u_fns.items() if v != u]
        gs = {n: sub(cm, cu, r_max) for n, cm in m_fns.get(u, {}).items()}
        names = sorted(gs)
        planes = [sub(gs[a], gs[b]) for a, b in itertools.combinations(names, 2)]
        pts = vertices(box, ineqs, planes)
        if not pts:
            regions[u] = {"empty": True}
            continue
        reg = {"empty": False, "n_codesign": len(gs)}
        if gs:
            vals = [(min(ev(g, p) for g in gs.values()), p) for p in pts]
            worst, pw = max(vals)
            best, pb = min(vals)
            reg.update(worst=worst, worst_point=pw, worst_cost_u=ev(cu, pw),
                       best=best, best_point=pb, best_cost_u=ev(cu, pb),
                       robust=worst <= 0, possible=best <= 0)
        else:
            reg.update(robust=False, possible=False)
        regions[u] = reg
    live = [r for r in regions.values() if not r["empty"]]
    robust = bool(live) and all(r["robust"] for r in live)
    possible = any(r["possible"] for r in live)
    return robust, possible, regions


def choose_at_point(u_recs, m_recs, area, n_cells, copies, p):
    """The rule at one point, evaluated directly (for R1h)."""
    cu = {n: ev(cost_fn(ks, area, n_cells, copies), p) for n, ks in u_recs.items()}
    lo = min(cu.values())
    ustar = [n for n in cu if cu[n] == lo]
    out = []
    for u in ustar:
        cm = {n: ev(cost_fn(ks, area, n_cells, copies), p)
              for n, ks in m_recs.get(u, {}).items()}
        if not cm:
            out.append((u_recs[u], None, None))
            continue
        mlo = min(cm.values())
        for n in cm:
            if cm[n] == mlo:
                out.append((u_recs[u], m_recs[u][n], mlo / lo))
    return out


# -------------------------------------------------------------------- main

def fnum(x):
    return None if x is None else float(x)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, help="results/S5h_<stamp>")
    ap.add_argument("--config", default=os.path.join("experiments", "S5h_config.json"))
    args = ap.parse_args()

    cfg = load_json(args.config)
    r_max = cfg["r_max"]
    notes = []

    # layout areas
    area = {}
    layout_conflicts = []
    for run in cfg["layout_runs"]:
        for c in load_json(os.path.join(run, "cells.json"))["cells"]:
            if not c.get("clean"):
                continue
            k = c["cell"]
            if k in area and area[k] != c["area_um2"]:
                layout_conflicts.append(k)
            area.setdefault(k, c["area_um2"])

    # array sizes
    sizes = {}
    with open(cfg["e6_overhead"]) as fh:
        for row in csv.DictReader(fh):
            if row["dataset"]:
                sizes[row["dataset"]] = (F(row["cells"]), F(row["features"]))
    datasets = list(sizes)

    # periphery box
    b = load_json(os.path.join(cfg["s5g_run"], "periphery.json"))["bounds_um2"]
    t_lo, t_hi = b["T"]
    m_hi = b["M0"][1]
    s_hi = b["S_dac"][1]
    zero = F(0)
    boxes = {
        "full": [(t_lo, t_hi), (zero, m_hi), (zero, s_hi)],
        "external_supplies": [(t_lo, t_hi), (zero, m_hi), (zero, zero)],
        "low_corner": [(t_lo, t_lo), (zero, zero), (zero, zero)],
        "high_corner": [(t_hi, t_hi), (m_hi, m_hi), (s_hi, s_hi)],
    }

    # selections
    sel = load_json(os.path.join(cfg["s5f_run"], "selections.json"))["selections"]
    groups = []
    missing_area = set()
    for e in sel:
        u_recs = {n: r["ks"] for n, r in e["U"].items() if usable(r)}
        m_recs = {}
        for key, r in e["M"].items():
            if not usable(r):
                continue
            un, mn = key.split(">")
            m_recs.setdefault(un, {})[mn] = r["ks"]
        for n, ks in u_recs.items():
            if node_of(ks) != n:
                notes.append("U key node differs from its slot: %s in %s" % (ks, n))
        for un in m_recs:
            for mn, ks in m_recs[un].items():
                if node_of(ks) != mn:
                    notes.append("M key node differs from its slot: %s in %s" % (ks, mn))
        for ks in list(u_recs.values()) + [k for d in m_recs.values() for k in d.values()]:
            if ks not in area:
                missing_area.add(ks)
        groups.append((str(e["scenario"]), str(e["group"]), u_recs, m_recs))
    if missing_area:
        print("FAIL: no clean layout for", sorted(missing_area))
        sys.exit(2)
    scenarios = []
    for g in groups:
        if g[0] not in scenarios:
            scenarios.append(g[0])

    # ------------------------------------------------------------ classes
    mine = {}
    near = []
    for scen, grp, u_recs, m_recs in groups:
        for ds in datasets:
            n_cells, feats = sizes[ds]
            for bound in BOUNDS:
                copies = F(1) if bound == "shared" else feats
                u_fns = {n: cost_fn(ks, area, n_cells, copies) for n, ks in u_recs.items()}
                m_fns = {u: {n: cost_fn(ks, area, n_cells, copies) for n, ks in d.items()}
                         for u, d in m_recs.items()}
                for bx in BOXES:
                    rob, pos, regs = analyse(u_fns, m_fns, boxes[bx], r_max)
                    mine[(scen, grp, ds, bound, bx)] = (rob, pos, regs)
                    for u, r in regs.items():
                        if r["empty"] or "worst" not in r:
                            continue
                        for kind in ("worst", "best"):
                            near.append((abs(r[kind]) / r[kind + "_cost_u"], scen, grp, ds,
                                         bound, bx, u, kind, r[kind], r[kind + "_point"]))

    # ------------------------------------------------------- compare classes
    stored = load_json(os.path.join(args.run, "decision.json"))
    srows = {(str(r["scenario"]), str(r["group"]), str(r["dataset"]), str(r["bound"])): r
             for r in stored["rows"]}
    mismatches = []
    n_cases = 0
    n_classes = 0
    n_region_flags = 0
    region_mismatches = []
    max_value_diff = 0.0
    case_keys = sorted(set(k[:4] for k in mine))
    if len(srows) != len(stored["rows"]):
        mismatches.append({"what": "duplicate rows in stored decision"})
    if set(srows) != set(case_keys):
        mismatches.append({"what": "case sets differ",
                           "only_stored": sorted(set(srows) - set(case_keys)),
                           "only_mine": sorted(set(case_keys) - set(srows))})
    for ck in case_keys:
        row = srows.get(ck)
        if row is None:
            continue
        n_cases += 1
        for bx in BOXES:
            rob, pos, regs = mine[ck + (bx,)]
            for name, val in (("robust", rob), ("possible", pos)):
                n_classes += 1
                sv = row[bx].get(name)
                if sv is not val:
                    mismatches.append({"case": list(ck), "box": bx, "class": name,
                                       "stored": sv, "independent": val})
            # informational: region emptiness and extreme values
            sreg = row[bx].get("regions", {})
            for u, r in regs.items():
                s = sreg.get(u)
                if s is None:
                    if not r["empty"]:
                        region_mismatches.append({"case": list(ck), "box": bx, "region": u,
                                                  "what": "region absent in stored result"})
                    continue
                n_region_flags += 1
                if bool(s.get("empty")) != r["empty"]:
                    region_mismatches.append({"case": list(ck), "box": bx, "region": u,
                                              "what": "empty flag", "stored": s.get("empty"),
                                              "independent": r["empty"]})
                    continue
                if not r["empty"] and "worst" in r and "worst_um2" in s:
                    for kind in ("worst", "best"):
                        dv = abs(float(s[kind + "_um2"]) - float(r[kind]))
                        max_value_diff = max(max_value_diff, dv)
    boxes_ok = True
    sb = stored.get("boxes_um2", {})
    for bx in BOXES:
        if [list(x) for x in sb.get(bx, [])] != [list(x) for x in boxes[bx]]:
            boxes_ok = False
            mismatches.append({"what": "box differs", "box": bx})

    # ------------------------------------------------------------- R1h
    s5f = load_json(os.path.join(cfg["s5f_run"], "decision.json"))
    s5f_groups = {(str(g["scenario"]), str(g["group"])): g for g in s5f["groups"]}
    r1_compared = 0
    r1_mismatch = []
    s5f_reff = {}
    for scen, grp, u_recs, m_recs in groups:
        chs = {(str(c["dataset"]), str(c["bound"])): c for c in s5f_groups[(scen, grp)]["choices"]}
        for ds in datasets:
            n_cells, feats = sizes[ds]
            for bound in BOUNDS:
                copies = F(1) if bound == "shared" else feats
                ch = chs[(ds, bound)]
                for lut in ("lut8", "lut10"):
                    r1_compared += 1
                    p = (cfg["s5f_tables_um2"][lut], zero, zero)
                    got = choose_at_point(u_recs, m_recs, area, n_cells, copies, p)
                    ref = ch[lut]
                    s5f_reff[(scen, grp, ds, bound, lut)] = ref.get("r_eff")
                    why = None
                    if len(got) != 1:
                        why = "tie (%d candidates)" % len(got)
                    else:
                        gu, gm, gr = got[0]
                        if gu != ref.get("U") or gm != ref.get("M"):
                            why = "choice differs: %s / %s" % (gu, gm)
                        elif (gr is None) != (ref.get("r_eff") is None):
                            why = "r_eff presence differs"
                        elif gr is not None and \
                                abs(float(gr) - float(ref["r_eff"])) > 1e-12 * abs(float(ref["r_eff"])):
                            why = "r_eff %r vs %r" % (float(gr), float(ref["r_eff"]))
                    if why:
                        r1_mismatch.append({"case": [scen, grp, ds, bound, lut], "why": why})
    r1_pass = not r1_mismatch and r1_compared == 960

    # ------------------------------------------------------------ labels
    def count(scen, ds, bound, bx, idx):
        return sum(1 for g in groups if g[0] == scen and mine[(g[0], g[1], ds, bound, bx)][idx])

    def count_s5f(scen, ds, bound, lut):
        n = 0
        for g in groups:
            if g[0] != scen:
                continue
            r = s5f_reff[(g[0], g[1], ds, bound, lut)]
            if r is not None and r <= r_max:
                n += 1
        return n

    def labels_for(ext_idx, lut):
        out = {}
        for scen in scenarios:
            tot = sum(1 for g in groups if g[0] == scen)
            for bound in BOUNDS:
                for ds in datasets:
                    out["Q1h|%s|%s|%s" % (scen, bound, ds)] = (
                        "ARRAY_ADVANTAGE_ROBUST_%d/%d; POSSIBLE_%d/%d (external supplies %d/%d; "
                        "low corner %d/%d; high corner %d/%d; S5f %d/%d)" % (
                            count(scen, ds, bound, "full", 0), tot,
                            count(scen, ds, bound, "full", 1), tot,
                            count(scen, ds, bound, "external_supplies", ext_idx), tot,
                            count(scen, ds, bound, "low_corner", 0), tot,
                            count(scen, ds, bound, "high_corner", 0), tot,
                            count_s5f(scen, ds, bound, lut), tot))
        return out

    readings = {}
    for ext_name, ext_idx in (("robust", 0), ("possible", 1)):
        for lut in ("lut8", "lut10"):
            readings[(ext_name, lut)] = labels_for(ext_idx, lut)
    my_labels = readings[("robust", "lut8")]
    stored_labels = {str(k): str(v) for k, v in stored.get("labels", {}).items()}
    label_mismatches = []
    for k in sorted(set(my_labels) | set(stored_labels)):
        if my_labels.get(k) != stored_labels.get(k):
            label_mismatches.append({"label": k, "stored": stored_labels.get(k),
                                     "independent": my_labels.get(k)})
    reading_match = {"external supplies=%s, S5f=%s" % k: (v == stored_labels)
                     for k, v in readings.items()}
    lig = stored.get("labels_if_gate_passed")
    lig_same = lig is None or {str(k): str(v) for k, v in lig.items()} == stored_labels
    if not lig_same:
        label_mismatches.append({"what": "labels and labels_if_gate_passed differ"})

    # ---------------------------------------------- sensitivity to readings
    # (a) ties: open regions instead of closed ones change a class only if a
    #     region is non-empty only on the tie plane; count such regions.
    tie_only = 0
    for key, (rob, pos, regs) in mine.items():
        live = [u for u, r in regs.items() if not r["empty"]]
        if len(live) == 2:
            scen, grp, ds, bound, bx = key
            g = [x for x in groups if x[0] == scen and x[1] == grp][0]
            n_cells, feats = sizes[ds]
            copies = F(1) if bound == "shared" else feats
            cu = {n: cost_fn(ks, area, n_cells, copies) for n, ks in g[2].items()}
            for u in live:
                v = [x for x in live if x != u][0]
                diff = sub(cu[u], cu[v])
                pts = vertices(boxes[bx], [diff], [])
                if all(ev(diff, p) == 0 for p in pts):
                    tie_only += 1
    # (b) array size N: decimal string of the csv versus rows_mean*features
    #     rounded to the nearest third (the csv values are means of three).
    n_alt_diff = []
    for ds in datasets:
        n = sizes[ds][0]
        alt = F(round(n * 3), 3)
        if alt != n:
            n_alt_diff.append(ds)
    alt_changes = 0
    if n_alt_diff:
        for scen, grp, u_recs, m_recs in groups:
            for ds in n_alt_diff:
                n_cells = F(round(sizes[ds][0] * 3), 3)
                feats = sizes[ds][1]
                for bound in BOUNDS:
                    copies = F(1) if bound == "shared" else feats
                    u_fns = {n: cost_fn(ks, area, n_cells, copies) for n, ks in u_recs.items()}
                    m_fns = {u: {n: cost_fn(ks, area, n_cells, copies) for n, ks in d.items()}
                             for u, d in m_recs.items()}
                    for bx in BOXES:
                        rob, pos, _ = analyse(u_fns, m_fns, boxes[bx], r_max)
                        ref = mine[(scen, grp, ds, bound, bx)]
                        if rob != ref[0] or pos != ref[1]:
                            alt_changes += 1

    exact_zero = sum(1 for x in near if x[0] == 0)
    near.sort(key=lambda x: x[0])
    nearest = [{"relative_margin": float(x[0]), "scenario": x[1], "group": x[2],
                "dataset": x[3], "bound": x[4], "box": x[5], "baseline_node": x[6],
                "value": x[7], "value_um2": float(x[8]),
                "point": [float(v) for v in x[9]]} for x in near[:10]]

    notes += [
        "Arithmetic: fractions built from the decimal strings of the input files; "
        "no tolerance in the classes. R1h compares r_eff with 1e-12 relative as in the protocol.",
        "Ties (baseline): regions are closed, so a point where both U_n cost the same "
        "belongs to both regions; robust needs every non-empty region, possible needs one. "
        "Regions that exist only on the tie plane: %d (with 0 the open and the closed "
        "reading give the same classes)." % tie_only,
        "Ties (co-design): two M of equal cost give the same r_eff, so they cannot change a class.",
        "A non-empty region without any co-design makes the case not robust (protocol: "
        "'every non-empty region has a co-design'); it does not contribute to possible.",
        "Threshold: r_eff <= 0.80 is inclusive; cases with a value exactly 0: %d." % exact_zero,
        "Array size N: taken as the decimal string of the 'cells' column of overhead.csv. "
        "For %s this is a rounded repeating decimal; with the exact third instead, "
        "%d classes change." % (", ".join(n_alt_diff) if n_alt_diff else "no dataset", alt_changes),
        "S_hi is used as stored in periphery.json (105772.13459999999), as in the stored boxes.",
        "Supply node cost: N A + c M0 + S, with S not multiplied by the number of table copies "
        "(as written in the protocol).",
        "Labels: the protocol does not say whether the 'external supplies' count is the robust "
        "or the possible class, nor whether the S5f count uses the 8-bit or the 10-bit table. "
        "Readings that reproduce the stored labels: %s. Used: robust, 8-bit (the S5f headline "
        "count); the corner boxes are single points, where robust and possible coincide."
        % json.dumps(reading_match, sort_keys=True),
        "Largest |stored - independent| of the region extreme values (informational): %.3g um^2."
        % max_value_diff,
    ]
    if layout_conflicts:
        notes.append("Layout area conflicts: %s" % sorted(set(layout_conflicts)))

    ok = (not mismatches and not label_mismatches and r1_pass and boxes_ok
          and not layout_conflicts and n_cases == 480 and n_classes == 3840
          and len(my_labels) == 20)

    out = {
        "check": "R3h",
        "pass": ok,
        "method": "exact vertex enumeration with rational arithmetic, no LP solver",
        "cases_compared": n_cases,
        "classes_compared": n_classes,
        "labels_compared": len(my_labels),
        "class_mismatches": mismatches,
        "label_mismatches": label_mismatches,
        "R1h": {"compared": r1_compared, "mismatch": r1_mismatch, "pass": r1_pass},
        "regions_compared_informational": n_region_flags,
        "region_mismatches_informational": region_mismatches,
        "max_abs_value_difference_um2_informational": max_value_diff,
        "smallest_relative_margin": nearest[0]["relative_margin"] if nearest else None,
        "nearest_to_boundary": nearest,
        "label_readings_matching_stored": reading_match,
        "layout_conflicts": sorted(set(layout_conflicts)),
        "notes": notes,
    }
    with open(os.path.join(args.run, "independent_check.json"), "w") as fh:
        json.dump(out, fh, indent=1)

    print("S5h independent check (R3h): %s" % args.run)
    print("  cases compared:   %d" % n_cases)
    print("  classes compared: %d   mismatches: %d" % (n_classes, len(mismatches)))
    print("  labels compared:  %d   mismatches: %d" % (len(my_labels), len(label_mismatches)))
    print("  R1h: %d comparisons, %d mismatches" % (r1_compared, len(r1_mismatch)))
    print("  regions (informational): %d compared, %d differ; max value difference %.3g um^2"
          % (n_region_flags, len(region_mismatches), max_value_diff))
    for m in mismatches[:20]:
        print("  class mismatch:", json.dumps(m))
    for m in label_mismatches[:20]:
        print("  label mismatch:", json.dumps(m))
    for m in r1_mismatch[:20]:
        print("  R1h mismatch:", json.dumps(m))
    print("  nearest to the boundary (|value| / baseline array cost):")
    for x in nearest[:5]:
        print("    %.3e  %s %s %s %s %s region %s %s = %.6g um^2" % (
            x["relative_margin"], x["scenario"], x["group"], x["dataset"], x["bound"],
            x["box"], x["baseline_node"], x["value"], x["value_um2"]))
    for n in notes:
        print("  note:", n)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
