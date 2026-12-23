"""S5w: the chosen co-design cells of S5p under tighter leakage limits, read from the stored records.

For each form of the leakage condition (each, life) and each limit L of the plan I count
  - the chosen slots of the S5p run whose leakage ratio (in the form of the run) is at most L,
  - the groups that keep a co-design cell at r_slot <= r_max against the smallest baseline of the group and against
    a baseline at the same node (the two counts of Q2p, with "chosen" replaced by "chosen and ratio <= L"),
  - among the pairs that S5r evaluated, the kept and the removed ones and how S5r read them.
No selection is run here. A slot above L counts as having no co-design cell, so a kept count is a lower bound of what
a selection at limit L would give.

    python experiments/S5w_limit_reading.py run
"""
import argparse
import hashlib
import json
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

import S5e_reselect as E  # only for the stored S5a metric records (s5a_metrics); nothing of it is changed

ROOT = Path(__file__).resolve().parents[1]
CFG_PATH = ROOT / "experiments" / "S5w_config.json"
CFG = json.loads(CFG_PATH.read_text())
JST = timezone(timedelta(hours=9))
FORMS = ("each", "life")


def now() -> str:
    return datetime.now(JST).strftime("%Y-%m-%d %H:%M:%S")


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def input_files() -> list:
    v = [f"{CFG['sources'][f]}/decision_s5p.json" for f in FORMS]
    v += [f"{CFG['s5r_run']}/decision.json", CFG["r_max_from"], "experiments/S5w_config.json"]
    v += [f"{CFG['s5a_run']}/extraction.json", f"{CFG['s5a_run']}/results.jsonl"]
    return v + list(CFG["record_files"])


def hashes() -> dict:
    return {p: sha(ROOT / p) for p in input_files()}


def count(v) -> dict:
    out: dict = {}
    for x in v:
        out[x] = out.get(x, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: str(kv[0])))


def rng(v) -> list:
    v = sorted(v)
    return [v[0], v[-1]] if v else None


def target_of(r: dict) -> str:
    """Scenario and error target of a slot row or a pair, as S5p keys them."""
    return f"{r['scenario']}|{r['group'].split('|')[2]}"


def slot_key(r: dict) -> tuple:
    return (r["scenario"], r["group"], r["U_node"], r["M_node"])


def bias(ks: str) -> float:
    return float(ks.split("|")[2])


def bias_class(r: dict) -> str:
    return f"{bias(r['M']) - bias(r['U']):+.2f}"


def q2(rows: list, keep, r_max: float) -> dict:
    """Per scenario and target the two counts of Q2p for the slots that 'keep' accepts: groups with a kept cell at
    r_slot <= r_max against the smallest baseline of the group, and against a baseline at the same node."""
    out = {}
    for k in sorted({target_of(r) for r in rows}):
        rs = [r for r in rows if target_of(r) == k]
        groups = sorted({r["group"] for r in rs})
        small = same = 0
        for g in groups:
            a = [r["r_slot"] for r in rs if r["group"] == g and keep(r) and r["smallest_U"]]
            b = [r["r_slot"] for r in rs if r["group"] == g and keep(r) and r["U_node"] == r["M_node"]]
            small += int(bool(a) and min(a) <= r_max)
            same += int(bool(b) and min(b) <= r_max)
        out[k] = {"groups": len(groups), "against_smallest_baseline": small, "same_node": same}
    return out


def record_ratio(wm: dict, wu: dict) -> dict:
    """Both forms of the ratio from the leak weights of two delay records (the definition of S5p_leak_model.ratio,
    written out again): each = the largest M/U over the conditions and drift ends; life = the largest over the
    conditions of (larger drift end of M) / (larger drift end of U)."""
    cs, es = CFG["conditions"], CFG["ends"]
    w = lambda rec, c, e: float(rec["metrics"][f"{c}|{e}"]["leak_weight"])
    each = max(w(wm, c, e) / w(wu, c, e) for c in cs for e in es)
    life = max(max(w(wm, c, e) for e in es) / max(w(wu, c, e) for e in es) for c in cs)
    return {"each": each, "life": life}


def usable(rec) -> bool:
    return isinstance(rec, dict) and not rec.get("failed") and "metrics" in rec and all(
        "leak_weight" in rec["metrics"].get(f"{c}|{e}", {}) for c in CFG["conditions"] for e in CFG["ends"])


def read_form(form: str, s5r: dict, records: dict, r_max: float) -> tuple:
    """The reading of one form. Returns (gate entries, result)."""
    run = CFG["sources"][form]
    dp = json.loads((ROOT / run / "decision_s5p.json").read_text())
    rows = dp["slots"]["rows"]
    chosen = [r for r in rows if r["status"] == "chosen"]
    ratio = lambda r: float(r["leak"][form])
    pairs = s5r["sources"][form]["pairs"]
    tol = float(CFG["tolerance"]["ratio_rel"])
    exp = CFG["expected"][form]

    # R0w: the run is the confirmed run of this form, with the totals of the plan
    g = dp["gate"]
    r0 = {"form": dp["form"], "gate_pass": bool(g.get("pass")), "status": g.get("status"),
          "chosen_slots": len(chosen), "s5r_pairs": len(pairs), "groups": len({(r["scenario"], r["group"]) for r in rows})}
    r0["pass"] = bool(r0["form"] == form and r0["gate_pass"] and r0["status"] == "confirmed"
                      and all(r0[k] == exp[k] for k in ("chosen_slots", "s5r_pairs", "groups")))

    # R1w: at the limit of S5p my counts are those S5p stored; every chosen slot is within it; record ratios
    lim0 = float(CFG["s5p_limit"])
    mine = q2(rows, lambda r: r["status"] == "chosen" and ratio(r) <= lim0, r_max)
    stored = {k: {"groups": v["same_node"]["groups"], "against_smallest_baseline": v["against_smallest_baseline"]["le_r_max"],
                  "same_node": v["same_node"]["le_r_max"]} for k, v in dp["slot_summary"].items()}
    rec = {"slots_with_both_records": 0, "largest_rel_dev": 0.0, "differ": []}
    for r in chosen:
        if usable(records.get(r["U"])) and usable(records.get(r["M"])):
            rec["slots_with_both_records"] += 1
            rr = record_ratio(records[r["M"]], records[r["U"]])
            for f in FORMS:
                dev = abs(rr[f] / float(r["leak"][f]) - 1.0)
                rec["largest_rel_dev"] = max(rec["largest_rel_dev"], dev)
                if dev > tol:
                    rec["differ"].append([list(slot_key(r)), f, rr[f], r["leak"][f]])
    r1 = {"counts_equal_stored": mine == stored, "all_chosen_within_s5p_limit": all(ratio(r) <= lim0 for r in chosen),
          "records": rec}
    r1["pass"] = bool(r1["counts_equal_stored"] and r1["all_chosen_within_s5p_limit"] and not rec["differ"]
                      and rec["slots_with_both_records"] == len(chosen))

    # R2w: every pair of S5r is a chosen slot of this run with the same cells and the same 'each' ratio
    by_key = {}
    for r in chosen:
        by_key.setdefault(slot_key(r), []).append(r)
    r2 = {"pairs": len(pairs), "found_once": 0, "same_cells": 0, "largest_rel_dev_each": 0.0, "missing": [], "differ": []}
    s5r_of = {}
    for p in pairs:
        hit = by_key.get(slot_key(p), [])
        if len(hit) != 1:
            r2["missing"].append(list(slot_key(p)))
            continue
        s = hit[0]
        r2["found_once"] += 1
        same = (s["U"], s["M"]) == (p["U"], p["M"])
        r2["same_cells"] += int(same)
        dev = abs(float(p["record_weight_ratio_each"]) / float(s["leak"]["each"]) - 1.0)
        r2["largest_rel_dev_each"] = max(r2["largest_rel_dev_each"], dev)
        if not same or dev > tol:
            r2["differ"].append(list(slot_key(p)))
        if slot_key(p) in s5r_of:
            r2["differ"].append(list(slot_key(p)) + ["twice"])
        s5r_of[slot_key(p)] = p
    r2["pass"] = bool(r2["found_once"] == len(pairs) and r2["same_cells"] == len(pairs) and not r2["differ"]
                      and not r2["missing"])

    # the slots, one row each
    table = []
    for r in chosen:
        p = s5r_of.get(slot_key(r))
        table.append({"scenario": r["scenario"], "group": r["group"], "U_node": r["U_node"], "M_node": r["M_node"],
                      "U": r["U"], "M": r["M"], "r_slot": r["r_slot"], "smallest_U": bool(r["smallest_U"]),
                      "ratio": ratio(r), "ratio_each": float(r["leak"]["each"]), "ratio_life": float(r["leak"]["life"]),
                      "bias_difference": bias_class(r),
                      "s5r": None if p is None else {
                          "fails_by_leakage": bool(p["fails_by_leakage"]), "Q1r": p["Q1r"], "Q2r": p["Q2r"],
                          "largest_cost_diff_pp": p["largest_cost_diff_pp"],
                          "failing_points": p["failing_points"]}})
    ev = [t for t in table if t["s5r"] is not None]
    fail = [t for t in ev if t["s5r"]["fails_by_leakage"]]
    other = [t for t in ev if not t["s5r"]["fails_by_leakage"]]

    by_bias = {}
    for b in sorted({t["bias_difference"] for t in table}, key=float):
        v = [t for t in table if t["bias_difference"] == b]
        pv = [t for t in v if t["s5r"] is not None]
        by_bias[b] = {"slots": len(v), "ratio": rng(t["ratio"] for t in v), "s5r_pairs": len(pv),
                      "failing_by_leakage": sum(t["s5r"]["fails_by_leakage"] for t in pv),
                      "ratio_of_failing": rng(t["ratio"] for t in pv if t["s5r"]["fails_by_leakage"])}

    per_limit = {}
    for lim in CFG["limits"]:
        lim = float(lim)
        kept = [t for t in table if t["ratio"] <= lim]
        pk = [t for t in ev if t["ratio"] <= lim]
        pr = [t for t in ev if t["ratio"] > lim]
        per_limit[f"{lim:.2f}"] = {
            "slots_kept": len(kept), "slots_removed": len(table) - len(kept),
            "slots_kept_per_scenario_target": count(f"{t['scenario']}|{t['group'].split('|')[2]}" for t in kept),
            "slots_kept_by_type": count(f"{t['U_node']}>{t['M_node']}" for t in kept),
            "cells_kept": len({t["M"] for t in kept}),
            "q2": q2(rows, lambda r, lim=lim: r["status"] == "chosen" and ratio(r) <= lim, r_max),
            "s5r_pairs_kept": len(pk), "s5r_pairs_removed": len(pr),
            "s5r_cell_pairs_kept": len({(t["U"], t["M"]) for t in pk}),
            "kept_failing_by_leakage": sum(t["s5r"]["fails_by_leakage"] for t in pk),
            "removed_failing_by_leakage": sum(t["s5r"]["fails_by_leakage"] for t in pr),
            "kept_failing_per_scenario_target": count(target_of(t) for t in pk if t["s5r"]["fails_by_leakage"]),
            "kept_Q1r": count(t["s5r"]["Q1r"] for t in pk), "kept_Q2r": count(t["s5r"]["Q2r"] for t in pk),
            "kept_largest_cost_diff_pp": max((t["s5r"]["largest_cost_diff_pp"] for t in pk), default=None)}

    res = {"run": run, "chosen_slots": len(table), "ratio": rng(t["ratio"] for t in table),
           "s5r_pairs": len(ev), "s5r_failing_by_leakage": len(fail),
           "separation": {"ratio_of_failing_pairs": rng(t["ratio"] for t in fail),
                          "ratio_of_other_pairs": rng(t["ratio"] for t in other),
                          "smallest_ratio_of_a_failing_pair": min((t["ratio"] for t in fail), default=None),
                          "other_pairs_at_or_above_it": sum(
                              1 for t in other if fail and t["ratio"] >= min(x["ratio"] for x in fail)),
                          "other_pairs_below_it": sum(
                              1 for t in other if fail and t["ratio"] < min(x["ratio"] for x in fail))},
           "by_bias_difference": by_bias, "per_limit": per_limit, "slots": table}
    return {"R0w": r0, "R1w": r1, "R2w": r2}, res


def phase_run(args) -> int:
    start = hashes()
    stamp = datetime.now(JST).strftime("%Y%m%d_%H%M")
    run = ROOT / "results" / f"S5w_{stamp}"
    run.mkdir(parents=True, exist_ok=False)
    log = lambda s: (print(f"[{now()}] {s}"), open(run / "run.log", "a").write(f"[{now()}] {s}\n"))
    log(f"S5w: start ({run.relative_to(ROOT)})")
    (run / "config_used.json").write_text(json.dumps(CFG, indent=1))
    s5r = json.loads((ROOT / CFG["s5r_run"] / "decision.json").read_text())
    r_max = float(json.loads((ROOT / CFG["r_max_from"]).read_text())["r_max"])
    # the stored post-layout records, as S5p collected them: the S5a metrics first, then the delay records of the plan.
    # A cell that has usable records in more than one of these sources must have the same leak weights in all of them,
    # so the order in which I merge them cannot matter.
    sources = [("S5a metrics", dict(E.s5a_metrics()))]
    sources += [(p, json.loads((ROOT / p).read_text())) for p in CFG["record_files"]]
    records, seen = {}, {}
    agree = {"cells": 0, "in_more_than_one_source": 0, "largest_rel_dev": 0.0, "differ": []}
    for name, d in sources:
        for ks, rec in d.items():
            if not usable(rec):
                continue
            w = [float(rec["metrics"][f"{c}|{e}"]["leak_weight"]) for c in CFG["conditions"] for e in CFG["ends"]]
            if ks in seen:
                seen[ks][1] += 1
                dev = max(abs(a / b - 1.0) for a, b in zip(w, seen[ks][0]))
                agree["largest_rel_dev"] = max(agree["largest_rel_dev"], dev)
                if dev > float(CFG["tolerance"]["ratio_rel"]):
                    agree["differ"].append([ks, name, dev])
            else:
                seen[ks] = [w, 1]
            records[ks] = rec
    agree["cells"] = len(seen)
    agree["in_more_than_one_source"] = sum(1 for v in seen.values() if v[1] > 1)
    agree["pass"] = not agree["differ"]
    gate = {"R0w": {"s5r_gate_pass": bool(s5r["gate"].get("pass")),
                    "s5a_run_of_the_plan": E.CFG["reuse"]["s5a_run"] == CFG["s5a_run"]},
            "R1w": {"records_agree": agree}, "R2w": {}}
    forms = {}
    for f in FORMS:
        g, forms[f] = read_form(f, s5r, records, r_max)
        for k in ("R0w", "R1w", "R2w"):
            gate[k][f] = g[k]
    gate["R0w"]["pass"] = bool(gate["R0w"]["s5r_gate_pass"] and gate["R0w"]["s5a_run_of_the_plan"]
                               and all(gate["R0w"][f]["pass"] for f in FORMS))
    gate["R1w"]["pass"] = bool(agree["pass"] and all(gate["R1w"][f]["pass"] for f in FORMS))
    gate["R2w"]["pass"] = all(gate["R2w"][f]["pass"] for f in FORMS)
    end = hashes()
    gate["R4w"] = {"files": len(start), "changed": sorted(p for p in start if start[p] != end[p])}
    gate["R4w"]["pass"] = not gate["R4w"]["changed"]
    gate["pass"] = all(gate[k]["pass"] for k in ("R0w", "R1w", "R2w", "R4w"))
    out = {"experiment": "S5w", "r_max": r_max, "limits": [float(x) for x in CFG["limits"]], "gate": gate,
           "forms": forms, "inputs": start, "end_jst": now()}
    (run / "decision_s5w.json").write_text(json.dumps(out, indent=1))
    for f in FORMS:
        o = forms[f]
        log(f"{f}: {o['chosen_slots']} chosen slots, ratio {o['ratio'][0]:.4f}-{o['ratio'][1]:.4f}; "
            f"{o['s5r_pairs']} S5r pairs, {o['s5r_failing_by_leakage']} failing by leakage")
        for lim, v in o["per_limit"].items():
            q = v["q2"]
            log(f"  L {lim}: slots kept {v['slots_kept']}; Q2 smallest baseline "
                f"{[q[k]['against_smallest_baseline'] for k in sorted(q)]}, same node {[q[k]['same_node'] for k in sorted(q)]}"
                f" of {[q[k]['groups'] for k in sorted(q)]}; S5r pairs kept {v['s5r_pairs_kept']} "
                f"(failing {v['kept_failing_by_leakage']}), removed failing {v['removed_failing_by_leakage']}")
    log(f"gate: " + ", ".join(f"{k} {gate[k]['pass']}" for k in ("R0w", "R1w", "R2w", "R4w")) + f"; pass {gate['pass']}")
    print(run.relative_to(ROOT))
    return 0 if gate["pass"] else 1


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("run")
    args = ap.parse_args()
    return phase_run(args)


if __name__ == "__main__":
    sys.exit(main())
