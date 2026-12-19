#!/usr/bin/env python3
"""Independent check of S5w (R3w): the chosen co-design cells of S5p under tighter
leakage limits.

I rebuild every value of decision_s5w.json from the input files and the S5w protocol
alone, in my own code, and compare. Standard library only.

Usage:
  python3 s5w_limit_check.py --run results/S5w_<stamp> [--root <repo>] [--out f.json] [--no-write]
"""
import argparse
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

REL = 1e-12


def load(p):
    with open(p) as f:
        return json.load(f)


def close(a, b, rel=REL):
    return abs(a - b) <= rel * max(abs(a), abs(b))


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rng(vals):
    vals = list(vals)
    return [min(vals), max(vals)] if vals else None


class Cmp:
    """I walk my rebuilt value and the stored value side by side."""

    def __init__(self):
        self.n = 0
        self.diffs = []
        self.uncovered = []

    def diff(self, path, exp, got):
        self.diffs.append({"path": path, "expected": exp, "found": got})

    def __call__(self, path, exp, got, uncovered_ok=False):
        if isinstance(exp, dict):
            if not isinstance(got, dict):
                return self.diff(path, exp, got)
            for k in exp:
                if k not in got:
                    self.diff(f"{path}.{k}", exp[k], "<missing>")
                else:
                    self(f"{path}.{k}", exp[k], got[k])
            for k in got:
                if k not in exp:
                    self.uncovered.append(f"{path}.{k}")
            return
        if isinstance(exp, list):
            if not isinstance(got, list) or len(exp) != len(got):
                return self.diff(path, exp, got)
            for i, (a, b) in enumerate(zip(exp, got)):
                self(f"{path}[{i}]", a, b)
            return
        self.n += 1
        if isinstance(exp, float) and isinstance(got, (int, float)) and not isinstance(got, bool):
            if not close(exp, float(got)):
                self.diff(path, exp, got)
        elif type(exp) is not type(got) or exp != got:
            self.diff(path, exp, got)


def st_of(group):
    return group.split("|")[2]


def bias_diff(u, m):
    return "%+.2f" % (float(m.split("|")[2]) - float(u.split("|")[2]))


def rebuild_form(form, s5p, s5r_pairs, limits, r_max):
    rows = s5p["slots"]["rows"]
    chosen = [r for r in rows if r["status"] == "chosen"]
    key = lambda r: (r["scenario"], r["group"], r["U_node"], r["M_node"])
    # groups per scenario and target: all slot rows of the run
    groups = {}
    for r in rows:
        groups.setdefault(f"{r['scenario']}|{st_of(r['group'])}", set()).add((r["scenario"], r["group"]))
    # S5r pairs indexed by slot key
    pair_of = {}
    for p in s5r_pairs:
        pair_of.setdefault(key(p), []).append(p)
    ratio = {key(r): r["leak"][form] for r in chosen}

    def s5r_entry(r):
        ps = pair_of.get(key(r), [])
        if len(ps) != 1:
            return None
        p = ps[0]
        return {k: p[k] for k in ("fails_by_leakage", "Q1r", "Q2r", "largest_cost_diff_pp", "failing_points")}

    slot_rows = {}
    for r in chosen:
        slot_rows[key(r)] = {
            "scenario": r["scenario"], "group": r["group"], "U_node": r["U_node"], "M_node": r["M_node"],
            "U": r["U"], "M": r["M"], "r_slot": r["r_slot"], "smallest_U": r["smallest_U"],
            "ratio": r["leak"][form], "ratio_each": r["leak"]["each"], "ratio_life": r["leak"]["life"],
            "bias_difference": bias_diff(r["U"], r["M"]), "s5r": s5r_entry(r)}
    # the evaluated pairs, each with the ratio of its slot in this form
    ev = []
    for p in s5r_pairs:
        k = key(p)
        if k in ratio:
            ev.append((ratio[k], p, slot_rows[k]))

    per_limit = {}
    for L in limits:
        kept = [r for r in chosen if ratio[key(r)] <= L]
        q2 = {}
        for st in sorted(groups):
            best_s, best_n = {}, {}
            for r in kept:
                if f"{r['scenario']}|{st_of(r['group'])}" != st:
                    continue
                g = (r["scenario"], r["group"])
                if r["smallest_U"]:
                    best_s[g] = min(best_s.get(g, 9e9), r["r_slot"])
                if r["U_node"] == r["M_node"]:
                    best_n[g] = min(best_n.get(g, 9e9), r["r_slot"])
            q2[st] = {"groups": len(groups[st]),
                      "against_smallest_baseline": sum(v <= r_max for v in best_s.values()),
                      "same_node": sum(v <= r_max for v in best_n.values())}
        pk = [(x, p) for x, p, _ in ev if x <= L]
        pr = [(x, p) for x, p, _ in ev if x > L]
        costs = [p["largest_cost_diff_pp"] for _, p in pk]
        per_limit["%.2f" % L] = {
            "slots_kept": len(kept),
            "slots_removed": len(chosen) - len(kept),
            "slots_kept_per_scenario_target": dict(Counter(f"{r['scenario']}|{st_of(r['group'])}" for r in kept)),
            "slots_kept_by_type": dict(Counter(f"{r['U_node']}>{r['M_node']}" for r in kept)),
            "cells_kept": len({r["M"] for r in kept}),
            "q2": q2,
            "s5r_pairs_kept": len(pk),
            "s5r_pairs_removed": len(pr),
            "s5r_cell_pairs_kept": len({(p["U"], p["M"]) for _, p in pk}),
            "kept_failing_by_leakage": sum(p["fails_by_leakage"] for _, p in pk),
            "removed_failing_by_leakage": sum(p["fails_by_leakage"] for _, p in pr),
            "kept_failing_per_scenario_target": dict(Counter(
                f"{p['scenario']}|{st_of(p['group'])}" for _, p in pk if p["fails_by_leakage"])),
            "kept_Q1r": dict(Counter(p["Q1r"] for _, p in pk)),
            "kept_Q2r": dict(Counter(p["Q2r"] for _, p in pk)),
            "kept_largest_cost_diff_pp": max(costs) if costs else None,
        }

    fail = [x for x, p, _ in ev if p["fails_by_leakage"]]
    other = [x for x, p, _ in ev if not p["fails_by_leakage"]]
    smin = min(fail) if fail else None
    separation = {
        "ratio_of_failing_pairs": rng(fail), "ratio_of_other_pairs": rng(other),
        "smallest_ratio_of_a_failing_pair": smin,
        "other_pairs_at_or_above_it": sum(x >= smin for x in other) if fail else 0,
        "other_pairs_below_it": sum(x < smin for x in other) if fail else 0}
    by_bias = {}
    for b in sorted({s["bias_difference"] for s in slot_rows.values()}, key=float):
        sl = [s for s in slot_rows.values() if s["bias_difference"] == b]
        evb = [(x, p) for x, p, s in ev if s["bias_difference"] == b]
        fb = [x for x, p in evb if p["fails_by_leakage"]]
        by_bias[b] = {"slots": len(sl), "ratio": rng(s["ratio"] for s in sl), "s5r_pairs": len(evb),
                      "failing_by_leakage": len(fb), "ratio_of_failing": rng(fb)}
    out = {
        "chosen_slots": len(chosen),
        "ratio": rng(ratio.values()),
        "s5r_pairs": len(s5r_pairs),
        "s5r_failing_by_leakage": sum(p["fails_by_leakage"] for p in s5r_pairs),
        "separation": separation,
        "by_bias_difference": by_bias,
        "per_limit": per_limit,
    }
    # R2w on my side: every pair is exactly one chosen slot with the same cells and 'each' ratio
    found_once = same_cells = 0
    missing, differ = [], []
    for p in s5r_pairs:
        hits = [r for r in chosen if key(r) == key(p)]
        if len(hits) != 1:
            missing.append(list(key(p)))
            continue
        found_once += 1
        h = hits[0]
        if h["U"] == p["U"] and h["M"] == p["M"]:
            same_cells += 1
        else:
            differ.append(list(key(p)))
        if not close(h["leak"]["each"], p["record_weight_ratio_each"]):
            differ.append(list(key(p)) + ["each_ratio"])
    two = [k for k, v in pair_of.items() if len(v) > 1]
    r2 = {"pairs": len(s5r_pairs), "found_once": found_once, "same_cells": same_cells,
          "missing": len(missing), "differ": len(differ), "slot_with_two_pairs": len(two),
          "pass": not missing and not differ and not two}
    return out, slot_rows, groups, chosen, r2


def record_weights(root, files, conds, ends):
    """I read the usable records of each file: cell -> list of leak weights (fixed order)."""
    per_file, issues = {}, []
    for f in files:
        p = root / f
        if not p.exists():
            issues.append(f"missing record file {f}")
            continue
        d, w = load(p), {}
        for cell, rec in d.items():
            if not isinstance(rec, dict) or rec.get("failed"):
                continue
            try:
                w[cell] = [rec["metrics"][f"{c}|{e}"]["leak_weight"] for c in conds for e in ends]
            except (KeyError, TypeError):
                continue
        per_file[f] = w
    union, disagree, multi = {}, [], 0
    cells = set().union(*[set(w) for w in per_file.values()]) if per_file else set()
    for cell in sorted(cells):
        vals = [(f, w[cell]) for f, w in per_file.items() if cell in w]
        union[cell] = vals[0][1]
        if len(vals) > 1:
            multi += 1
            for f, v in vals[1:]:
                if not all(close(a, b) for a, b in zip(v, vals[0][1])):
                    disagree.append({"cell": cell, "files": [vals[0][0], f]})
    return union, {"cells": len(cells), "in_more_than_one_file": multi, "disagree": disagree,
                   "issues": issues, "pass": not disagree and not issues}


def record_ratios(wu, wm, nc, ne):
    each = max(wm[i] / wu[i] for i in range(nc * ne))
    life = max(max(wm[c * ne:(c + 1) * ne]) / max(wu[c * ne:(c + 1) * ne]) for c in range(nc))
    return each, life


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--root", default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument("--out", default="independent_check.json")
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--allow-missing-inputs", action="store_true",
                    help="do not fail when an input listed in the result is absent under the root")
    a = ap.parse_args()
    root = Path(a.root).resolve()
    run = Path(a.run)
    run = run if run.is_absolute() else root / run
    plan = load(run / "config_used.json")
    res = load(run / "decision_s5w.json")
    cmp = Cmp()
    checks = {}

    r_max = load(root / plan["r_max_from"])["r_max"]
    limits = plan["limits"]
    s5r = load(root / plan["s5r_run"] / "decision.json")
    cmp("experiment", plan["experiment"], res.get("experiment"))
    cmp("r_max", r_max, res.get("r_max"))
    cmp("limits", limits, res.get("limits"))
    checks["s5r_gate_pass"] = s5r["gate"].get("pass") is True
    cmp("gate.R0w.s5r_gate_pass", s5r["gate"].get("pass"), res["gate"]["R0w"].get("s5r_gate_pass"))

    union, agree = record_weights(root, plan["record_files"], plan["conditions"], plan["ends"])
    checks["R1w_d_records_agree"] = agree["pass"]
    nc, ne = len(plan["conditions"]), len(plan["ends"])
    coverage = {}
    for k in res.get("forms", {}):
        if k not in plan["sources"]:
            cmp.uncovered.append(f"forms.{k}")
    for form, src in plan["sources"].items():
        s5p = load(root / src / "decision_s5p.json")
        pairs = s5r["sources"][form]["pairs"]
        out, slot_rows, groups, chosen, r2 = rebuild_form(form, s5p, pairs, limits, r_max)
        found = res["forms"].get(form, {})
        out = {"run": src, **out}
        slots_found = found.get("slots", [])
        cmp(f"forms.{form}", out, {k: v for k, v in found.items() if k != "slots"})
        # slot rows: matched by scenario, group, U node, M node
        seen = set()
        for i, s in enumerate(slots_found):
            k = (s.get("scenario"), s.get("group"), s.get("U_node"), s.get("M_node"))
            if k not in slot_rows or k in seen:
                cmp.diff(f"forms.{form}.slots[{i}]", None, s)
                continue
            seen.add(k)
            cmp(f"forms.{form}.slots[{i}]", slot_rows[k], s)
        for k in slot_rows:
            if k not in seen:
                cmp.diff(f"forms.{form}.slots", slot_rows[k], "<missing>")
        # R0w facts
        g = s5p["gate"]
        exp = plan["expected"][form]
        n_groups = len(set().union(*groups.values()))
        r0 = {"form": s5p["form"], "gate_pass": g.get("pass"), "status": g.get("status"),
              "chosen_slots": len(chosen), "s5r_pairs": len(pairs), "groups": n_groups}
        r0["pass"] = (s5p["form"] == form and s5p["slots"].get("form") == form and g.get("pass") is True
                      and g.get("status") == "confirmed" and r0["chosen_slots"] == exp["chosen_slots"]
                      and r0["s5r_pairs"] == exp["s5r_pairs"] and n_groups == exp["groups"])
        checks[f"R0w_{form}"] = r0["pass"]
        cmp(f"gate.R0w.{form}", r0, res["gate"]["R0w"].get(form, {}))
        # R1w (a): my counts at the limit of S5p against the stored slot_summary
        top = out["per_limit"]["%.2f" % plan["s5p_limit"]]["q2"]
        ss = s5p["slot_summary"]
        ok_a = set(top) == set(ss) and all(
            top[st]["against_smallest_baseline"] == ss[st]["against_smallest_baseline"]["le_r_max"]
            and top[st]["same_node"] == ss[st]["same_node"]["le_r_max"]
            and top[st]["groups"] == ss[st]["against_smallest_baseline"]["groups"] == ss[st]["same_node"]["groups"]
            for st in top)
        ok_b = all(r["leak"][form] <= plan["s5p_limit"] for r in chosen)
        checks[f"R1w_a_{form}"], checks[f"R1w_b_{form}"] = ok_a, ok_b
        cmp(f"gate.R1w.{form}.counts_equal_stored", ok_a, res["gate"]["R1w"][form].get("counts_equal_stored"))
        cmp(f"gate.R1w.{form}.all_chosen_within_s5p_limit", ok_b,
            res["gate"]["R1w"][form].get("all_chosen_within_s5p_limit"))
        # R1w (c): both ratios from the delay records, where both cells have one
        cov, bad = 0, []
        for r in chosen:
            if r["U"] in union and r["M"] in union:
                cov += 1
                e, l = record_ratios(union[r["U"]], union[r["M"]], nc, ne)
                if not (close(e, r["leak"]["each"]) and close(l, r["leak"]["life"])):
                    bad.append({"slot": [r["scenario"], r["group"], r["U_node"], r["M_node"]],
                                "records": [e, l], "row": [r["leak"]["each"], r["leak"]["life"]]})
        coverage[form] = {"chosen": len(chosen), "covered_both_forms": cov, "differ": bad}
        checks[f"R1w_c_{form}"] = not bad
        # R2w
        checks[f"R2w_{form}"] = r2["pass"]
        sr = res["gate"]["R2w"].get(form, {})
        for k in ("pairs", "found_once", "same_cells", "pass"):
            cmp(f"gate.R2w.{form}.{k}", r2[k], sr.get(k))
        for k in ("missing", "differ"):
            cmp(f"gate.R2w.{form}.{k}(count)", r2[k], len(sr.get(k, [])))

    # input hashes
    hashes = {"compared": 0, "not_found": [], "differ": []}
    for f, h in res.get("inputs", {}).items():
        p = root / f
        if not p.exists():
            hashes["not_found"].append(f)
            continue
        hashes["compared"] += 1
        cmp.n += 1
        if sha256(p) != h:
            hashes["differ"].append(f)
            cmp.diff(f"inputs.{f}", "<sha256 of file under root>", h)
    checks["hashes_found"] = hashes["compared"] > 0
    checks["inputs_all_found"] = a.allow_missing_inputs or not hashes["not_found"]
    uncovered = [u for u in cmp.uncovered if u.startswith("forms")]
    ok = not cmp.diffs and not uncovered and all(checks.values())
    # I store the run folder relative to the root, or only its name, never an absolute path
    try:
        run_name = run.resolve().relative_to(root).as_posix()
    except ValueError:
        run_name = run.resolve().name
    summary = {"run": run_name, "values_compared": cmp.n,
               "differences": cmp.diffs, "uncovered_forms_keys": uncovered,
               "not_rebuilt_outside_forms": [u for u in cmp.uncovered if not u.startswith("forms")],
               "checks": checks, "record_files": agree, "record_coverage": coverage,
               "hashes": hashes, "pass": ok}
    print(f"S5w independent check: {cmp.n} values compared, {len(cmp.diffs)} differences, "
          f"{len(uncovered)} uncovered keys in forms")
    for d in cmp.diffs[:40]:
        print(f"  DIFF {d['path']}: expected {json.dumps(d['expected'])[:120]} found {json.dumps(d['found'])[:120]}")
    if len(cmp.diffs) > 40:
        print(f"  ... {len(cmp.diffs) - 40} more")
    for u in uncovered:
        print(f"  UNCOVERED {u}")
    for form, c in coverage.items():
        print(f"  records {form}: {c['covered_both_forms']} of {c['chosen']} slots recomputed, "
              f"{len(c['differ'])} differ")
    print(f"  record files: {agree['cells']} cells, {agree['in_more_than_one_file']} in more than one, "
          f"{len(agree['disagree'])} disagree")
    print(f"  hashes: {hashes['compared']} compared, {len(hashes['differ'])} differ, "
          f"{len(hashes['not_found'])} not under root")
    for k, v in checks.items():
        if not v:
            print(f"  CHECK FAILED {k}")
    print("PASS" if ok else "FAIL")
    if not a.no_write:
        out = Path(a.out)
        out = out if out.is_absolute() else run / out
        with open(out, "w") as f:
            json.dump(summary, f, indent=1)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
