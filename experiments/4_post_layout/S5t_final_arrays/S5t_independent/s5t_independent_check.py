#!/usr/bin/env python3
"""S5t, check R7t: independent check of what S5t adds and of part B.

I wrote this from experiments/S5t_protocol.md, S5t_config.json, the S5l and
S5h protocols and the stored files of the runs. I did not read the code of
the step (S5t_final_arrays.py), of S5l (S5l_final_arrays.py) or of S5h
(S5h_robust.py), and I import none of them.

I do not recompute the linear programs or the classes of part A: the S5h
independent check (R3t) does that. I take the stored region values and class
flags of <run>/arrays/decision.json as given and recompute from them, and
from the stored source files, everything that S5t and the S5l code build on
top of them:

  1. config_used.json against the plan (keys_note of S5t_config.json; for the
     reference run, form s5i, the plan of S5l itself);
  2. the array choices of every case (r_eff_s5f_lut8 / r_eff_s5f_lut10 of the
     rows) from the stored choices of the decide phase of the source, the case
     set and the counts of cases without a co-design cell;
  3. the class comparison with the compared S5h-format output (against_s5h);
  4. part B for the final selections and for the compared selections, and
     R4t from the layout areas and the selection records;
  5. the groups robust in every dataset and in the three larger ones, and the
     ten cases nearest to the boundary of the full box;
  6. the labels of the three files;
  7. the gate of decision_s5t.json (R1t, R2t, R4t, R6t, pass);
  8. for the reference run, R5t: the run equals the stored S5l run field for
     field (numbers within 1e-12 relative), dates left out.

Usage:
  python3 experiments/S5t_independent/s5t_independent_check.py \
      --run results/S5t_<form>_<stamp>[_smoke] [--out FILE]

It writes <run>/independent_check_s5t.json (or FILE), prints a summary and
exits with 0 only if every part agrees. A part that I cannot evaluate counts
as a mismatch.
"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PLAN = ROOT / "experiments" / "S5t_config.json"
PLAN_S5L = ROOT / "experiments" / "S5l_config.json"
REL = 1e-12
TABLES = ("lut8", "lut10")
BIG3 = ("breast_cancer", "synthetic", "digits")
CLASS_NAMES = ("robust", "possible", "not_possible")
DATE_KEYS = ("end_jst", "start_jst", "date")
KEEP = 100


# ------------------------------------------------------------------ helpers

def load(path):
    with open(path) as fh:
        return json.load(fh)


def rp(p):
    """A path of a plan or of the command line, relative to the repository."""
    p = Path(p)
    return p if p.is_absolute() else ROOT / p


def is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def num_eq(a, b):
    if isinstance(a, float) and isinstance(b, float) and math.isinf(a) and math.isinf(b):
        return a == b
    if isinstance(a, float) and math.isnan(a) or isinstance(b, float) and math.isnan(b):
        return False
    return abs(a - b) <= REL * max(abs(a), abs(b))


def leaves(x):
    if isinstance(x, dict):
        return sum(leaves(v) for v in x.values())
    if isinstance(x, list):
        return sum(leaves(v) for v in x)
    return 1


def ckey(scen, grp, ds, bound):
    return (str(scen), str(grp), str(ds), str(bound))


def jkey(k):
    return "|".join(k) if isinstance(k, tuple) else str(k)


class Book:
    """My ledger of compared values and mismatches, per part."""

    def __init__(self):
        self.compared = {}
        self.mism = {}
        self.first = []
        self.notes = []

    def _part(self, part):
        self.compared.setdefault(part, 0)
        self.mism.setdefault(part, 0)

    def bad(self, part, path, stored, mine, why=None):
        self._part(part)
        self.mism[part] += 1
        if len(self.first) < KEEP:
            e = {"part": part, "path": path, "stored": stored, "mine": mine}
            if why:
                e["why"] = why
            self.first.append(e)

    def count(self, part, n=1):
        self._part(part)
        self.compared[part] += n

    def same(self, part, path, stored, mine):
        """Deep comparison; dicts by key, lists by position, numbers to 1e-12.

        I count the leaf values of my side as the number of values compared."""
        self.count(part, max(1, leaves(mine)))
        if not self._deep(stored, mine):
            self.bad(part, path, stored, mine)
            return False
        return True

    def _deep(self, a, b):
        if isinstance(a, bool) or isinstance(b, bool):
            return isinstance(a, bool) and isinstance(b, bool) and a is b
        if is_num(a) and is_num(b):
            return num_eq(a, b)
        if isinstance(a, dict) and isinstance(b, dict):
            return set(a) == set(b) and all(self._deep(a[k], b[k]) for k in a)
        if isinstance(a, list) and isinstance(b, list):
            return len(a) == len(b) and all(self._deep(x, y) for x, y in zip(a, b))
        return type(a) is type(b) and a == b

    def deep_walk(self, part, path, a, b, skip=()):
        """Field-for-field comparison that reports every differing leaf (R5t)."""
        if isinstance(a, dict) and isinstance(b, dict):
            for k in sorted(set(a) | set(b)):
                if k in skip:
                    continue
                if k not in a or k not in b:
                    self.count(part)
                    self.bad(part, path + "/" + k, a.get(k, "<absent>"), b.get(k, "<absent>"))
                    continue
                self.deep_walk(part, path + "/" + k, a[k], b[k], skip)
            return
        if isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                self.count(part)
                self.bad(part, path + "/len", len(a), len(b))
            for i, (x, y) in enumerate(zip(a, b)):
                self.deep_walk(part, "%s[%d]" % (path, i), x, y, skip)
            return
        self.same(part, path, a, b)

    def keyed(self, part, path, stored_list, mine_map, keyfn):
        """Compare a stored list with my map by identity, independent of order."""
        smap = {}
        for i, e in enumerate(stored_list):
            try:
                k = keyfn(e)
            except Exception as exc:          # unreadable stored entry
                self.count(part)
                self.bad(part, "%s[%d]" % (path, i), e, None, "no key: %r" % exc)
                continue
            if k in smap:
                self.count(part)
                self.bad(part, "%s[%s]" % (path, jkey(k)), e, None, "duplicate entry")
                continue
            smap[k] = e
        self.count(part)
        if set(smap) != set(mine_map):
            self.bad(part, path + " (set of entries)",
                     sorted(jkey(k) for k in set(smap) - set(mine_map)),
                     sorted(jkey(k) for k in set(mine_map) - set(smap)),
                     "stored only / mine only")
        for k in sorted(set(smap) & set(mine_map)):
            self.same(part, "%s[%s]" % (path, jkey(k)), smap[k], mine_map[k])
        return smap


def quart(vals):
    """n, min, q1, median, q3, max; quartiles: numpy default (linear) percentile.

    I found this convention from the stored numbers: on the dev runs only the
    linear interpolation between order statistics (numpy 'linear', type 7 of
    Hyndman and Fan) reproduces every stored q1, median and q3."""
    if not vals:
        return {"n": 0}
    a = np.asarray(vals, dtype=float)
    q1, med, q3 = np.percentile(a, [25, 50, 75])
    return {"n": len(vals), "min": float(a.min()), "q1": float(q1), "median": float(med),
            "q3": float(q3), "max": float(a.max())}


def cls(box):
    if box.get("robust") is True:
        return "robust"
    if box.get("possible") is True:
        return "possible"
    return "not_possible"


def usable(rec):
    return isinstance(rec, dict) and "ks" in rec and rec.get("status") != "unbuildable"


# --------------------------------------------------------------- the check

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, help="results/S5t_<form>_<stamp>[_smoke]")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    run = rp(args.run)
    out_path = Path(args.out) if args.out else run / "independent_check_s5t.json"
    B = Book()
    info = {}
    try:
        check(run, B, info)
    except Exception as exc:                  # a part I cannot evaluate is a mismatch
        B.bad("evaluation", "<run>", None, None, "could not evaluate: %s: %s"
              % (type(exc).__name__, exc))
    total_bad = sum(B.mism.values())
    ok = total_bad == 0
    out = {
        "check": "R7t (S5t independent check)",
        "run": str(args.run),
        "pass": ok,
        "values_compared": B.compared,
        "mismatches_per_part": B.mism,
        "mismatches_total": total_bad,
        "mismatches_first_%d" % KEEP: B.first,
        "info": info,
        "notes": B.notes + NOTES,
        "lists_compared_by_position": BY_POSITION,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print("S5t independent check (R7t): %s" % args.run)
    print("  form %s, smoke %s, cases %s" % (info.get("form"), info.get("smoke"), info.get("cases")))
    for part in sorted(B.compared):
        print("  %-28s compared %6d   mismatches %d" % (part, B.compared[part], B.mism[part]))
    for m in B.first[:15]:
        print("  mismatch:", json.dumps(m, default=str)[:400])
    print("  written:", out_path)
    print("PASS" if ok else "FAIL (%d mismatches)" % total_bad)
    sys.exit(0 if ok else 1)


NOTES = [
    "Classes of part A are taken from the stored flags of arrays/decision.json "
    "(full.robust, full.possible); the S5h independent check (R3t) recomputes them.",
    "Numbers are compared within 1e-12 relative; strings, flags and nulls exactly.",
    "Quartiles: numpy.percentile with the default linear method (found from the stored numbers).",
    "Transitions: a key absent on one side counts as 0 on that side, so a stored zero count is accepted.",
    "nearest_to_boundary: my reading of the stored S5l output (the protocols do not define it): per case "
    "the largest worst_um2 over the non-empty regions of the full box that have a co-design; the ten cases "
    "with the smallest absolute value. Equal values at the cut make the membership of the tenth place "
    "depend on an order that the protocol does not fix, so I compare the multiset of the ten values, the "
    "value and robust flag of each stored entry, and that every case strictly below the cut is listed.",
]
BY_POSITION = [
    "the case identity [scenario, group, dataset, bound] and the (U, M, r_cell) triples of changed_cases_vs_s5f",
    "the delay record of a choice against the selection record (R4t), including its 'failing' list",
    "R5t (reference run): every list of arrays/decision.json and decision.json against the S5l run "
    "(a reproduction keeps the order)",
    "config_used.json lists (layout_runs, smoke_groups) against the plan",
    "every other list (rows, cases, pairs, changed, robust_in_every_dataset, labels) is compared by identity",
]


def check(run, B, info):
    s5t = load(run / "decision_s5t.json")
    form = s5t.get("form")
    info["form"] = form
    if form not in ("each", "life", "s5i"):
        B.bad("decision_s5t", "decision_s5t.json/form", form, "each|life|s5i", "unknown form")
        return
    ref = form == "s5i"
    plan = load(PLAN)
    plan_l = load(PLAN_S5L)
    cfg = load(run / "config_used.json")
    arr = load(run / "arrays" / "decision.json")
    dec = load(run / "decision.json")
    smoke = bool(s5t.get("smoke"))
    info["smoke"] = smoke
    B.same("decision_s5t", "decision_s5t.json/experiment", s5t.get("experiment"), "S5t")
    B.same("decision_s5t", "decision_s5t.json/smoke (folder name)", smoke, run.name.endswith("_smoke"))

    # ---------------------------------------------------------- 1. config
    P = "1_config"
    if ref:
        exp = plan_l
    else:
        keys = ("s5g_run", "e6_overhead", "r_max", "s5f_tables_um2", "grid_points_per_axis",
                "smoke_groups", "compare")
        exp = {k: plan[k] for k in keys}
        exp["s5f_run"] = plan["forms"][form] + "/sel"
        exp["layout_runs"] = list(plan["layout_runs"]) + [exp["s5f_run"]]
        # keys_note: these keys carry the values of S5l_config.json
        for k in ("s5g_run", "layout_runs", "e6_overhead", "r_max", "s5f_tables_um2",
                  "grid_points_per_axis"):
            B.same(P, "S5t_config.json/%s (= S5l_config.json)" % k, plan[k], plan_l[k])
    B.same(P, "config_used.json (key set)", sorted(cfg), sorted(exp))
    for k in sorted(exp):
        if k in cfg:
            B.same(P, "config_used.json/" + k, cfg[k], exp[k])
    B.same(P, "decision_s5t.json/source", s5t.get("source"), exp["s5f_run"])
    B.same(P, "decision_s5t.json/compared_with", s5t.get("compared_with"), exp["compare"])
    smoke_groups = exp["smoke_groups"]
    r_max = exp["r_max"]
    src_dir = rp(exp["s5f_run"])
    cmp_dir = rp(exp["compare"]["s5h_run"])
    s5f_dir = rp(exp["compare"]["s5f_run"])

    # ---------------------------------------------------------- 2. array choices
    P = "2_array_choices"
    src = load(src_dir / "decision.json")
    sel = load(src_dir / "selections.json")["selections"]
    selmap = {(str(e["scenario"]), str(e["group"])): e for e in sel}
    choice = {}
    for g in src["groups"]:
        for c in g["choices"]:
            choice[ckey(g["scenario"], g["group"], c["dataset"], c["bound"])] = c
    exp_cases = sorted(k for k in choice if (not smoke or k[1] in smoke_groups))
    rows = {}
    for i, r in enumerate(arr["rows"]):
        k = ckey(r["scenario"], r["group"], r["dataset"], r["bound"])
        if k in rows:
            B.bad(P, "arrays/decision.json/rows[%d]" % i, jkey(k), None, "duplicate case")
        rows[k] = r
    info["cases"] = len(rows)
    B.same(P, "arrays/decision.json/rows (number)", len(arr["rows"]), len(exp_cases))
    if not smoke:
        B.same(P, "arrays/decision.json/rows (480 in a main run)", len(arr["rows"]), 480)
    B.same(P, "arrays/decision.json/rows (set of cases)",
           sorted(jkey(k) for k in rows), sorted(jkey(k) for k in exp_cases))
    no_m = {t: 0 for t in TABLES}
    for k in sorted(rows):
        r = rows[k]
        c = choice.get(k)
        if c is None:
            B.bad(P, "rows[%s]" % jkey(k), "row", None, "case not in the source choices")
            continue
        for t in TABLES:
            st = c[t].get("status")
            path = "arrays/decision.json/rows[%s]/r_eff_s5f_%s" % (jkey(k), t)
            if st == "chosen":
                B.count(P)
                v = r.get("r_eff_s5f_" + t)
                if not (is_num(v) and num_eq(v, c[t]["r_eff"])):
                    B.bad(P, path, v, c[t]["r_eff"])
            elif st == "no_M":
                no_m[t] += 1
                B.same(P, path, r.get("r_eff_s5f_" + t), None)
            else:
                B.bad(P, path, r.get("r_eff_s5f_" + t), None, "unknown source status %r" % st)
            # consistency of the stored choice with the selection record
            e = selmap.get(k[:2])
            un = c[t].get("U_node")
            B.count(P)
            if e is None or not usable(e["U"].get(un)) or e["U"][un]["ks"] != c[t].get("U"):
                B.bad(P, "source choice %s %s: U against selections.json" % (jkey(k), t),
                      c[t].get("U"), None if e is None else (e["U"].get(un) or {}).get("ks"))
            if e is not None:
                ms = {key.split(">")[1]: rec for key, rec in e["M"].items()
                      if key.split(">")[0] == un and usable(rec)}
                B.count(P)
                if st == "chosen":
                    mr = ms.get(c[t].get("M_node"))
                    if mr is None or mr["ks"] != c[t].get("M"):
                        B.bad(P, "source choice %s %s: M against selections.json" % (jkey(k), t),
                              c[t].get("M"), None if mr is None else mr["ks"])
                elif ms:
                    B.bad(P, "source choice %s %s: no_M but the selection has M at node %s"
                          % (jkey(k), t, un), "no_M", sorted(ms))
    info["cases_without_a_co_design_cell"] = no_m
    B.same(P, "decision_s5t.json/cases_without_a_co_design_cell",
           s5t.get("cases_without_a_co_design_cell"), no_m)
    B.same(P, "decision_s5t.json/cases", s5t.get("cases"), len(rows))

    scenarios = sorted({k[0] for k in rows})
    datasets_csv = []
    with open(rp(exp["e6_overhead"])) as fh:
        for row in csv.DictReader(fh):
            if row["dataset"]:
                datasets_csv.append(row["dataset"])
    datasets = sorted({k[2] for k in rows})
    B.same(P, "datasets of the rows (against E6 overhead.csv)", datasets, sorted(datasets_csv))
    bounds = sorted({k[3] for k in rows})
    groups_of = {s: sorted({k[1] for k in rows if k[0] == s}) for s in scenarios}

    # ---------------------------------------------------------- 3. against S5l
    P = "3_against_s5h"
    ag = dec["part_a"]["against_s5h"]
    crows = {}
    for r in load(cmp_dir / "decision.json")["rows"]:
        crows[ckey(r["scenario"], r["group"], r["dataset"], r["bound"])] = r
    trans = {}
    changed = {}
    ncomp = 0
    for k in sorted(rows):
        if k not in crows:
            B.bad(P, "compared output: case %s" % jkey(k), None, "present", "case missing")
            continue
        ncomp += 1
        old, new = cls(crows[k]["full"]), cls(rows[k]["full"])
        tk = "%s|%s|%s>%s" % (k[0], k[3], old, new)
        trans[tk] = trans.get(tk, 0) + 1
        if old != new:
            changed[k] = {"case": list(k), "s5h": old, "final": new}
    st_tr = ag.get("transitions", {})
    for tk in sorted(set(st_tr) | set(trans)):
        B.same(P, "decision.json/part_a/against_s5h/transitions/" + tk, st_tr.get(tk, 0),
               trans.get(tk, 0))
    B.keyed(P, "decision.json/part_a/against_s5h/changed", ag.get("changed", []), changed,
            lambda e: tuple(e["case"]))
    B.same(P, "decision.json/part_a/against_s5h/n_changed", ag.get("n_changed"), len(changed))
    B.same(P, "decision.json/part_a/against_s5h/n_compared", ag.get("n_compared"), ncomp)
    info["n_changed_classes"] = len(changed)

    # ---------------------------------------------------------- 4. part B
    P = "4_part_b"
    pb = dec["part_b"]

    def side_cases(sdir):
        d = load(sdir / "decision.json")
        ch = {}
        for g in d["groups"]:
            for c in g["choices"]:
                ch[ckey(g["scenario"], g["group"], c["dataset"], c["bound"])] = c["lut8"]
        out = {}
        for k in sorted(rows):
            c = ch.get(k)
            if c is None:
                B.bad(P, "%s: case %s" % (sdir.name, jkey(k)), None, "present", "case missing")
                continue
            base = {"scenario": k[0], "group": k[1], "dataset": k[2], "bound": k[3],
                    "status": c.get("status")}
            if c.get("status") == "chosen":
                base.update({"U": c["U"], "M": c["M"], "U_node": c["U_node"], "M_node": c["M_node"],
                             "r_cell": c["r_cell"], "r_eff": c["r_eff"],
                             "delay_worst_ratio": max(c["delay"]["worst"].values()),
                             "delay_pass": c["delay"]["pass"]})
            out[k] = base
        labels = {k: v for k, v in d["labels"].items()
                  if k.startswith("Q1f|") or k.startswith("Q2f|")}
        return out, labels, ch

    mine_side = {}
    for side, sdir in (("final", src_dir), ("s5f", s5f_dir)):
        cases, labels, _ = side_cases(sdir)
        mine_side[side] = (cases, labels)
        stored = pb[side]
        B.keyed(P, "decision.json/part_b/%s/cases" % side, stored["cases"], cases,
                lambda e: ckey(e["scenario"], e["group"], e["dataset"], e["bound"]))
        pairs = {}
        for k, c in cases.items():
            if c["status"] != "chosen":
                continue
            pk = (c["scenario"], c["group"], c["U_node"], c["M_node"])
            pr = {"scenario": c["scenario"], "group": c["group"], "U_node": c["U_node"],
                  "M_node": c["M_node"], "U": c["U"], "M": c["M"], "r_cell": c["r_cell"],
                  "delay_worst_ratio": c["delay_worst_ratio"]}
            if pk in pairs and not B._deep(pairs[pk], pr):
                B.bad(P, "%s: pair %s from two cases" % (side, jkey(pk)), pairs[pk], pr,
                      "one pair, two different records")
            pairs.setdefault(pk, pr)
        B.keyed(P, "decision.json/part_b/%s/pairs" % side, stored["pairs"], pairs,
                lambda e: (e["scenario"], e["group"], e["U_node"], e["M_node"]))

        def summ(prs):
            return {"distinct_pairs": len(prs),
                    "r_cell": quart([p["r_cell"] for p in prs]),
                    "delay_worst_ratio": quart([p["delay_worst_ratio"] for p in prs]),
                    "pairs_r_cell_le_0.80": sum(1 for p in prs if p["r_cell"] <= r_max)}
        allp = list(pairs.values())
        my_sum = summ(allp)
        my_sum["by_scenario"] = {s: summ([p for p in allp if p["scenario"] == s]) for s in scenarios}
        ss = stored["summary"]
        for k in ("distinct_pairs", "pairs_r_cell_le_0.80"):
            B.same(P, "decision.json/part_b/%s/summary/%s" % (side, k), ss.get(k), my_sum[k])
        for k in ("r_cell", "delay_worst_ratio"):
            for q in sorted(set(ss.get(k, {})) | set(my_sum[k])):
                B.same(P, "decision.json/part_b/%s/summary/%s/%s" % (side, k, q),
                       ss.get(k, {}).get(q, "<absent>"), my_sum[k].get(q, "<absent>"))
        sb = ss.get("by_scenario", {})
        B.same(P, "decision.json/part_b/%s/summary/by_scenario (scenarios)" % side,
               sorted(sb), sorted(my_sum["by_scenario"]))
        for s in sorted(set(sb) & set(my_sum["by_scenario"])):
            ms = my_sum["by_scenario"][s]
            for k in ("distinct_pairs", "pairs_r_cell_le_0.80"):
                B.same(P, "decision.json/part_b/%s/summary/by_scenario/%s/%s" % (side, s, k),
                       sb[s].get(k), ms[k])
            for k in ("r_cell", "delay_worst_ratio"):
                for q in sorted(set(sb[s].get(k, {})) | set(ms[k])):
                    B.same(P, "decision.json/part_b/%s/summary/by_scenario/%s/%s/%s" % (side, s, k, q),
                           sb[s].get(k, {}).get(q, "<absent>"), ms[k].get(q, "<absent>"))
        B.keyed(P, "decision.json/part_b/%s/labels_q1f_q2f" % side,
                [{"k": k, "v": v} for k, v in stored.get("labels_q1f_q2f", {}).items()],
                {k: {"k": k, "v": v} for k, v in labels.items()}, lambda e: e["k"])
        info["part_b_%s" % side] = {"distinct_pairs": len(pairs),
                                    "pairs_r_cell_le_0.80": my_sum["pairs_r_cell_le_0.80"],
                                    "r_cell_median": my_sum["r_cell"].get("median")}

    fin, s5f = mine_side["final"][0], mine_side["s5f"][0]

    def trip(c):
        if c is None or c["status"] != "chosen":
            return [None, None, None]
        return [c["U"], c["M"], c["r_cell"]]
    chg = {}
    for k in sorted(rows):
        a, b = trip(s5f.get(k)), trip(fin.get(k))
        if not B._deep(a, b):
            chg[k] = {"case": list(k), "s5f": a, "final": b}
    sc = pb.get("changed_cases_vs_s5f", {})
    B.keyed(P, "decision.json/part_b/changed_cases_vs_s5f/cases", sc.get("cases", []), chg,
            lambda e: tuple(e["case"]))
    B.same(P, "decision.json/part_b/changed_cases_vs_s5f/n", sc.get("n"), len(chg))
    B.same(P, "decision.json/part_b/changed_cases_vs_s5f/of", sc.get("of"), len(rows))
    lf, ls = mine_side["final"][1], mine_side["s5f"][1]
    lch = {k: {"k": k, "s5f": ls.get(k), "final": lf.get(k)}
           for k in sorted(set(lf) | set(ls)) if lf.get(k) != ls.get(k)}
    B.keyed(P, "decision.json/part_b/label_changes_q1f_q2f",
            [dict(v, k=k) for k, v in pb.get("label_changes_q1f_q2f", {}).items()],
            lch, lambda e: e["k"])
    info["changed_pairs_vs_s5f"] = len(chg)

    # R4t: layout areas and delay records of the final selections
    P = "4_R4t"
    area = {}
    conflicts = []
    for lr in exp["layout_runs"]:
        for c in load(rp(lr) / "cells.json")["cells"]:
            if not c.get("clean"):
                continue
            if c["cell"] in area and area[c["cell"]] != c["area_um2"]:
                conflicts.append(c["cell"])
            area.setdefault(c["cell"], c["area_um2"])
    r4_ok = not conflicts
    r4_n = 0
    _, _, src_lut8 = side_cases(src_dir)
    for k in sorted(rows):
        c = src_lut8.get(k)
        if c is None or c.get("status") != "chosen":
            continue
        r4_n += 1
        B.count(P, 2)
        if c["U"] not in area or c["M"] not in area:
            r4_ok = False
            B.bad(P, "R4t area %s" % jkey(k), c["r_cell"], None, "no clean layout")
        else:
            ratio = area[c["M"]] / area[c["U"]]
            if not num_eq(c["r_cell"], ratio):
                r4_ok = False
                B.bad(P, "R4t r_cell %s" % jkey(k), c["r_cell"], ratio)
        e = selmap.get(k[:2])
        rec = None if e is None else e["M"].get("%s>%s" % (c["U_node"], c["M_node"]))
        if not usable(rec) or rec["ks"] != c["M"] or rec.get("delay") != c.get("delay"):
            r4_ok = False
            B.bad(P, "R4t delay record %s" % jkey(k), c.get("delay"),
                  None if not isinstance(rec, dict) else rec.get("delay"))
    B.same(P, "layout conflicts (clean layouts of config_used.json)", conflicts, [])
    info["R4t"] = {"compared": r4_n, "pass": r4_ok}

    # ---------------------------------------------------------- 5. part A lists
    P = "5_part_a_lists"
    pa = dec["part_a"]
    rie = {}
    for s in scenarios:
        for b in bounds:
            ev, big = [], []
            for g in groups_of[s]:
                rob = {k[2]: rows[k]["full"].get("robust") is True
                       for k in rows if k[0] == s and k[1] == g and k[3] == b}
                if set(rob) == set(datasets) and all(rob.values()):
                    ev.append(g)
                if all(rob.get(d) is True for d in BIG3):
                    big.append(g)
            rie["%s|%s" % (s, b)] = {"every_dataset": ev, "breast_cancer_synthetic_digits": big}
    srie = pa.get("robust_in_every_dataset", {})
    B.same(P, "decision.json/part_a/robust_in_every_dataset (keys)", sorted(srie), sorted(rie))
    for sb_ in sorted(set(srie) & set(rie)):
        for kk in ("every_dataset", "breast_cancer_synthetic_digits"):
            st = srie[sb_].get(kk)
            B.count(P)
            if not isinstance(st, list) or len(st) != len(set(st)) or set(st) != set(rie[sb_][kk]):
                B.bad(P, "decision.json/part_a/robust_in_every_dataset/%s/%s" % (sb_, kk),
                      st, rie[sb_][kk])
    info["robust_in_bc_syn_dig"] = {k: len(v["breast_cancer_synthetic_digits"]) for k, v in rie.items()}

    # nearest to the boundary (my reading of the stored S5l output; see NOTES)
    near = {}
    for k, r in rows.items():
        w = [g["worst_um2"] for g in r["full"].get("regions", {}).values()
             if isinstance(g, dict) and not g.get("empty") and "worst_um2" in g]
        if w:
            near[k] = (max(w), r["full"].get("robust") is True)
    order = sorted(near, key=lambda k: abs(near[k][0]))
    top = order[:10]
    sn = pa.get("nearest_to_boundary", [])
    B.same(P, "decision.json/part_a/nearest_to_boundary (length)", len(sn), len(top))
    sv = sorted(abs(e.get("worst_um2", float("nan"))) for e in sn)
    mv = sorted(abs(near[k][0]) for k in top)
    B.same(P, "decision.json/part_a/nearest_to_boundary (values)", sv, mv)
    seen = set()
    for i, e in enumerate(sn):
        k = tuple(e.get("case", []))
        B.count(P)
        if k in seen or k not in near:
            B.bad(P, "decision.json/part_a/nearest_to_boundary[%d]" % i, e, None,
                  "duplicate or no case with a co-design region")
            continue
        seen.add(k)
        B.same(P, "decision.json/part_a/nearest_to_boundary[%s]" % jkey(k),
               {"case": e.get("case"), "worst_um2": e.get("worst_um2"), "robust": e.get("robust")},
               {"case": list(k), "worst_um2": near[k][0], "robust": near[k][1]})
    if top:
        cut = abs(near[top[-1]][0])
        must = {k for k in near if abs(near[k][0]) < cut}
        B.same(P, "decision.json/part_a/nearest_to_boundary (cases below the tenth value)",
               sorted(jkey(k) for k in must - seen), [])

    # ---------------------------------------------------------- 6. labels
    P = "6_labels"
    my_q1 = {}
    for s in scenarios:
        tot = len(groups_of[s])
        for b in bounds:
            for d in datasets:
                ks = [k for k in rows if k[0] == s and k[2] == d and k[3] == b]

                def n(box, flag):
                    return sum(1 for k in ks if rows[k][box].get(flag) is True)
                n5 = sum(1 for k in ks if is_num(rows[k].get("r_eff_s5f_lut8"))
                         and rows[k]["r_eff_s5f_lut8"] <= r_max)
                my_q1["%s|%s|%s" % (s, b, d)] = (
                    "ARRAY_ADVANTAGE_ROBUST_%d/%d; POSSIBLE_%d/%d (external supplies %d/%d; "
                    "low corner %d/%d; high corner %d/%d; S5f %d/%d)" % (
                        n("full", "robust"), tot, n("full", "possible"), tot,
                        n("external_supplies", "robust"), tot, n("low_corner", "robust"), tot,
                        n("high_corner", "robust"), tot, n5, tot))

    def cmp_labels(path, stored, prefix):
        mine = {prefix + k: {"k": prefix + k, "v": v} for k, v in my_q1.items()}
        B.keyed(P, path, [{"k": k, "v": v} for k, v in (stored or {}).items()], mine,
                lambda e: e["k"])

    ag_ = arr["gate"]
    arr_gate = (ag_.get("R1h", {}).get("pass") is True and ag_.get("R2h", {}).get("pass") is True
                and not ag_.get("layout_conflicts"))
    cmp_labels("arrays/decision.json/labels_if_gate_passed", arr.get("labels_if_gate_passed"), "Q1h|")
    if arr_gate:
        cmp_labels("arrays/decision.json/labels", arr.get("labels"), "Q1h|")
    else:
        B.same(P, "arrays/decision.json/labels (gate failed)", arr.get("labels"), {})
    dg = dec["gate"]
    dec_gate = (all(dg.get(x, {}).get("pass") is True for x in ("R1l", "R2l", "R4l"))
                and not dg.get("R2l", {}).get("layout_conflicts"))
    cmp_labels("decision.json/labels_if_gate_passed", dec.get("labels_if_gate_passed"), "Q1l|")
    if dec_gate:
        cmp_labels("decision.json/labels", dec.get("labels"), "Q1l|")
    else:
        B.same(P, "decision.json/labels (gate failed)", dec.get("labels"), {})
    pre = "S5t|%s|Q1l|" % form
    cmp_labels("decision_s5t.json/labels_if_gate_passed", s5t.get("labels_if_gate_passed"), pre)

    # ---------------------------------------------------------- 7. gate
    P = "7_gate"
    g = s5t.get("gate", {})
    chosen8 = sum(1 for k in rows if src_lut8.get(k, {}).get("status") == "chosen")
    B.same(P, "decision.json/gate/R1l/compared", dg.get("R1l", {}).get("compared"), 2 * len(rows))
    B.same(P, "decision.json/gate/R2l/compared", dg.get("R2l", {}).get("compared"), len(rows))
    B.same(P, "decision.json/gate/R4l/compared", dg.get("R4l", {}).get("compared"), chosen8)
    B.same(P, "decision.json/gate/R4l/pass (my R4t)", dg.get("R4l", {}).get("pass"), r4_ok)
    B.same(P, "decision.json/gate/R2l/layout_conflicts (mine)",
           dg.get("R2l", {}).get("layout_conflicts"), sorted(set(conflicts)))
    B.same(P, "arrays gate R1h/R2h against decision gate R1l/R2l",
           [ag_.get("R1h", {}).get("pass"), ag_.get("R2h", {}).get("pass")],
           [dg.get("R1l", {}).get("pass"), dg.get("R2l", {}).get("pass")])
    r1 = dg.get("R1l", {}).get("pass") is True
    r2 = dg.get("R2l", {}).get("pass") is True and not dg.get("R2l", {}).get("layout_conflicts")
    r4 = dg.get("R4l", {}).get("pass") is True and r4_ok
    B.same(P, "decision_s5t.json/gate/R1t", g.get("R1t"), r1)
    B.same(P, "decision_s5t.json/gate/R2t", g.get("R2t"), r2)
    B.same(P, "decision_s5t.json/gate/R4t", g.get("R4t"), r4)
    if ref:
        B.same(P, "decision_s5t.json/gate (keys, reference run)", sorted(g),
               sorted(["R1t", "R2t", "R4t", "R5t", "pass"]))
        r5 = r5t(run, plan, B)
        sg = g.get("R5t", {})
        B.same(P, "decision_s5t.json/gate/R5t/reference", sg.get("reference"), plan["s5l_run"])
        B.same(P, "decision_s5t.json/gate/R5t/pass", sg.get("pass"), r5 == 0)
        if r5 == 0:
            B.same(P, "decision_s5t.json/gate/R5t/differences", sg.get("differences"), 0)
            B.same(P, "decision_s5t.json/gate/R5t/first", sg.get("first"), [])
        info["R5t_differences"] = r5
        gpass = r1 and r2 and r4 and r5 == 0
    else:
        B.same(P, "decision_s5t.json/gate (keys)", sorted(g),
               sorted(["R1t", "R2t", "R4t", "R6t", "pass"]))
        my6 = r6t(form, plan)
        B.keyed(P, "decision_s5t.json/gate/R6t", [{"k": k, "v": v} for k, v in g.get("R6t", {}).items()],
                {k: {"k": k, "v": v} for k, v in my6.items()}, lambda e: e["k"])
        info["R6t"] = my6
        gpass = r1 and r2 and r4 and my6["pass"]
    B.same(P, "decision_s5t.json/gate/pass", g.get("pass"), gpass)

    P = "6_labels"
    if gpass and not ref:
        cmp_labels("decision_s5t.json/labels", s5t.get("labels"), pre)
    else:
        B.same(P, "decision_s5t.json/labels (empty: reference run or gate failed)",
               s5t.get("labels"), {})


def r6t(form, plan):
    base = rp(plan["forms"][form])
    d = load(base / "decision_s5p.json")
    state = load(base / "state.json")
    checks = {}
    for name, f in plan["source_checks"].items():
        j = load(base / f)
        checks[name] = (j.get("gate", {}).get("pass") is True) if name == "gate" else (j.get("pass") is True)
    l_dir = rp(plan["s5l_run"])
    ld = load(l_dir / "decision.json")
    lg = ld.get("gate", {})
    lgate = (all(lg.get(x, {}).get("pass") is True for x in ("R1l", "R2l", "R4l"))
             and not lg.get("R2l", {}).get("layout_conflicts"))
    r3l = load(l_dir / "arrays" / "independent_check.json").get("pass") is True
    status = state.get("status")
    if d.get("gate", {}).get("status") not in (None, status):
        status = "%s (state.json) / %s (decision_s5p.json)" % (status, d["gate"]["status"])
    out = {"form": form, "form_of_source": d.get("form"), "source_status": status,
           "source_checks_passed": checks, "s5l_checks_passed": {"gate": lgate, "R3l": r3l}}
    out["pass"] = (d.get("form") == form and status == "confirmed" and all(checks.values())
                   and lgate and r3l)
    return out


def r5t(run, plan, B):
    """Field-for-field comparison with the stored S5l run, dates left out."""
    P = "8_R5t"
    l_dir = rp(plan["s5l_run"])
    before = B.mism.get(P, 0)
    for rel in ("arrays/decision.json", "decision.json"):
        B.deep_walk(P, rel, load(run / rel), load(l_dir / rel), skip=DATE_KEYS)
    return B.mism.get(P, 0) - before


if __name__ == "__main__":
    main()
