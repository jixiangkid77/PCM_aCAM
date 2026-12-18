"""S5s: what the final cells of S5p tolerate (protocol: experiments/S5s_protocol.md).

The S5k step (update threshold, activation-energy spread in the cell budget, PCM temperature factor) on the final
conditions of a confirmed S5p run. The S5k code (S5k_sensitivity.py) runs unchanged, with the S5p run in the place of
the S5i run. This file adds the check of the source run (R6s), the comparison with the S5k run on the conditions that
both hold (R5s), the reading of the conditions that S5k did not hold, and the three conditions of the restatement.

    python experiments/S5s_tolerance.py run --form each [--smoke]     # prints results/S5s_each_<stamp>
    python experiments/S5s_tolerance.py run --form life [--smoke]
    python experiments/S5s_tolerance.py decide --run results/S5s_<form>_<stamp>   # the reading again, from the files
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5n_relaxed as R  # noqa: E402  (as in the S5p runs: the range records of the S5i selection folder are read too)
import S5k_sensitivity as K  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import now_jst, sha256_file, write_json  # noqa: E402

CFG = json.loads((ROOT / "experiments" / "S5s_config.json").read_text())
FILES = ["experiments/S5s_config.json", "experiments/S5s_tolerance.py", "experiments/S5s_protocol.md",
         "experiments/S5n_relaxed.py", "experiments/S5n_config.json"]
REP = CFG["reproduction"]


def key_of(c: dict) -> tuple:
    return tuple(round(float(c[k]), 9) if k == "L" else c[k] for k in REP["key"])


def name_of(c: dict) -> str:
    return " ".join(str(c[k]) for k in REP["key"])


def source_check(src: Path, form: str) -> Tuple[dict, List[dict]]:
    """R6s: the S5p run is of the form, confirmed and checked; the conditions hold its chosen slots, each once."""
    st = json.loads((src / "state.json").read_text())
    rows = json.loads((src / f"confirm_r{st['round']}.json").read_text())["rows"]
    dec_p = json.loads((src / "decision_s5p.json").read_text())
    slots_rows = [(r["scenario"], s) for r in rows for s in r["slots"]]
    chosen = set()
    for g, v in dec_p["selection_statuses"]["groups"].items():
        scn, group = g.split("|", 1)
        for fam in ("U", "M"):
            for node, s in v[fam].items():
                if s == "chosen":
                    chosen.add((scn, f"{group} {fam} {node}"))
    passed = {}
    for k, f in CFG["source_checks"].items():
        d = json.loads((src / f).read_text())
        passed[k] = bool(d["gate"]["pass"] if k == "gate" else d["pass"])
    k_run = ROOT / CFG["s5k_run"]
    k_passed = {}
    for k, f in CFG["s5k_checks"].items():
        d = json.loads((k_run / f).read_text())
        k_passed[k] = bool(d["gate"]["pass"] if k == "gate" else d["pass"])
    out = {"form": form, "form_of_source": dec_p["form"], "source_status": st["status"], "round": st["round"],
           "conditions": len(rows), "slots": len(set(slots_rows)), "chosen_slots_of_the_selections": len(chosen),
           "slots_equal_chosen": set(slots_rows) == chosen, "slots_held_once": len(slots_rows) == len(set(slots_rows)),
           "conditions_distinct": len({key_of(r) for r in rows}) == len(rows),
           "source_checks_passed": passed, "s5k_checks_passed": k_passed}
    out["pass"] = bool(out["form_of_source"] == form and out["source_status"] == "confirmed"
                       and out["slots_equal_chosen"] and out["slots_held_once"] and out["conditions_distinct"]
                       and all(passed.values()) and all(k_passed.values()))
    return out, rows


def leaves(o, path: str = "") -> Iterator[Tuple[str, object]]:
    if isinstance(o, dict):
        for k in sorted(o):
            yield from leaves(o[k], f"{path}/{k}")
    elif isinstance(o, (list, tuple)):
        yield f"{path}/#", len(o)
        for i, v in enumerate(o):
            yield from leaves(v, f"{path}/{i}")
    else:
        yield path, o


def same(a, b) -> Tuple[bool, float]:
    """Equal within the tolerance of the plan; (equal, relative deviation of two numbers or 0)."""
    num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
    if num(a) and num(b):
        if math.isnan(a) or math.isnan(b):
            return (math.isnan(a) and math.isnan(b)), 0.0
        if math.isinf(a) or math.isinf(b):
            return a == b, 0.0
        dev = abs(a - b) / max(1.0, abs(a), abs(b))
        return dev <= REP["tolerance_rel"], dev
    return (type(a) is type(b) and a == b), 0.0


def reproduction(conds: List[dict], old: Dict[tuple, dict]) -> dict:
    """R5s: the conditions that the S5k run also holds, value for value (the slot lists are not compared)."""
    out = {"shared": 0, "values": 0, "numbers": 0, "mismatch": [], "largest_rel_dev": 0.0, "slot_lists_differ": 0}
    skip = set(REP["not_compared"])
    for c in conds:
        o = old.get(key_of(c))
        if o is None:
            continue
        out["shared"] += 1
        out["slot_lists_differ"] += int(sorted(c.get("slots", [])) != sorted(o.get("slots", [])))
        mine = dict(leaves({k: v for k, v in c.items() if k not in skip}))
        theirs = dict(leaves({k: v for k, v in o.items() if k not in skip}))
        for p in sorted(set(mine) | set(theirs)):
            out["values"] += 1
            if p not in mine or p not in theirs:
                out["mismatch"].append({"condition": name_of(c), "path": p, "here": mine.get(p, "absent"),
                                        "s5k": theirs.get(p, "absent")})
                continue
            ok, dev = same(mine[p], theirs[p])
            out["numbers"] += int(isinstance(mine[p], (int, float)) and not isinstance(mine[p], bool))
            out["largest_rel_dev"] = max(out["largest_rel_dev"], dev)
            if not ok:
                out["mismatch"].append({"condition": name_of(c), "path": p, "here": mine[p], "s5k": theirs[p]})
    out["mismatches"] = len(out["mismatch"])
    out["mismatch"] = out["mismatch"][:50]
    out["pass"] = out["mismatches"] == 0
    return out


def summary(conds: List[dict]) -> Optional[dict]:
    """The counts and quartiles of S5k (its definitions) over a set of conditions."""
    if not conds:
        return None
    pt = K.PT
    upd = {}
    for r in K.CFG["update_thresholds_r"]:
        k_ = f"{r:g}"
        pr = [c["update"]["per_r"][k_] for c in conds]
        upd[k_] = {"within": sum(max(x["model_over_L"], x["pool_over_L"]) <= 1.0 for x in pr),
                   "within_one_sided": sum(max(x["model_over_L_one_sided"], x["pool_over_L_one_sided"]) <= 1.0
                                           for x in pr),
                   "worst_over_L": max(max(x["model_over_L"], x["pool_over_L"]) for x in pr)}
    lit = pt["literature_sigma_meV"]
    ea = [c["ea"] for c in conds if c["ea"]]
    fac = {}
    for nm in pt["options"]:
        fac[nm] = {}
        for lab, sel in (("linear_read", [c for c in conds if c["factor"]["linear_read"]]),
                         ("nonlinear_read", [c for c in conds if not c["factor"]["linear_read"]])):
            two = [c for c in sel if c["factor"]["temps_c"][0] != c["factor"]["temps_c"][1]]
            fac[nm][lab] = {"conditions": len(sel), "pair_with_two_temperatures": len(two),
                            "within_at_own_pair": sum(c["factor"]["options"][nm]["own_pair"]["within"] for c in two),
                            "within_at_every_factor_of_the_scenario": sum(
                                c["factor"]["options"][nm]["all_scenario_factors_within"] for c in sel)}
    tol = [c["factor"]["tolerated"] for c in conds]
    return {"conditions": len(conds),
            "by_scenario_and_family": {f"{scn} {fam}": sum(c["scenario"] == scn and c["ks"].startswith(fam)
                                                           for c in conds) for scn in ("C", "G") for fam in ("U", "M")},
            "update_threshold": upd,
            "r_tolerated": K.quart([c["update"]["r_tolerated"] for c in conds]),
            "ea_in_cell_budget": {"conditions_with_a_record": len(ea),
                                  "sigma_meV": K.quart([e["tolerated"]["sigma_meV"] for e in ea]),
                                  "tolerating_literature_sigma": sum(e["tolerated"]["sigma_meV"] >= lit for e in ea),
                                  "smallest_span_K": K.quart([e["smallest_span"]["span_K"] for e in ea])},
            "temperature_factor": fac,
            "tolerated_factor_range": {"not_within_at_factor_1": sum(t is None for t in tol),
                                       "low": K.quart([t["low"] for t in tol if t]),
                                       "high": K.quart([t["high"] for t in tol if t]),
                                       "low_at_grid_end": sum(t["low_at_grid_end"] for t in tol if t),
                                       "high_at_grid_end": sum(t["high_at_grid_end"] for t in tol if t)},
            "replica_array_temperature_difference_K": {
                nm: K.quart([c["factor"]["replica_array_difference_K"][nm] for c in conds]) for nm in pt["options"]}}


def consistent(all_: dict, dec: dict) -> dict:
    """The summary over all conditions against the decision that the S5k code wrote (the same definitions)."""
    bad = []
    for k_, v in dec["update_threshold"].items():
        if all_["update_threshold"][k_]["within"] != dec["conditions"] - v["exceed_either"]:
            bad.append(f"update threshold {k_}")
        if all_["update_threshold"][k_]["within_one_sided"] != dec["conditions"] - v["exceed_either_one_sided"]:
            bad.append(f"update threshold {k_}, one-sided")
    if all_["r_tolerated"] != dec["r_tolerated"]["all"]:
        bad.append("r_tolerated")
    for nm, d in dec["temperature_factor"].items():
        for lab, e in d.items():
            m = all_["temperature_factor"][nm][lab]
            if any(m[q] != e[q] for q in m):
                bad.append(f"temperature factor {nm} {lab}")
    for q in ("not_within_at_factor_1", "low", "high", "low_at_grid_end", "high_at_grid_end"):
        if all_["tolerated_factor_range"][q] != dec["tolerated_factor_range"][q]:
            bad.append(f"tolerated factor range {q}")
    if all_["replica_array_temperature_difference_K"] != dec["replica_array_temperature_difference_K"]:
        bad.append("replica-array temperature difference")
    n_of = lambda x: 0 if x is None else x["n"]
    for g, n in all_["by_scenario_and_family"].items():
        if n != n_of(dec["r_tolerated"][g]):
            bad.append(f"conditions of {g}")
    ea = all_["ea_in_cell_budget"]
    if ea["conditions_with_a_record"] != sum(n_of(v["sigma_meV"]) for v in dec["ea_in_cell_budget"].values()):
        bad.append("conditions with an activation-energy record")
    q2 = (f"S4T_BOOKKEEPING_CELLS_TOLERATING_{K.PT['literature_sigma_meV']:g}MEV_"
          f"{ea['tolerating_literature_sigma']}/{ea['conditions_with_a_record']}")
    if q2 != dec["labels_if_gate_passed"]["Q2k"]:
        bad.append("Q2k")
    return {"differences": bad, "pass": not bad}


def criteria(all_: dict) -> dict:
    """The three conditions of the restatement (protocol, Criteria), over all conditions of the run."""
    cr, n = CFG["criteria"], all_["conditions"]
    upd = {r: all_["update_threshold"][r]["within"] for r in cr["i_update_thresholds_r"]}
    ea = all_["ea_in_cell_budget"]
    every = {nm: sum(all_["temperature_factor"][nm][lab]["within_at_every_factor_of_the_scenario"]
                     for lab in ("linear_read", "nonlinear_read"))
             for nm in (cr["iii_none_within_at_every_factor"], cr["iii_fewer_than_half_within_at_every_factor"])}
    out = {"conditions": n,
           "i": {"within_centred": upd, "holds": all(v == n for v in upd.values())},
           "ii": {"tolerating_literature_sigma": ea["tolerating_literature_sigma"],
                  "conditions_with_a_record": ea["conditions_with_a_record"],
                  "holds": ea["tolerating_literature_sigma"] == 0},
           "iii": {"within_at_every_factor_of_the_scenario": every,
                   "holds": bool(every[cr["iii_none_within_at_every_factor"]] == 0
                                 and 2 * every[cr["iii_fewer_than_half_within_at_every_factor"]] < n)}}
    out["all_hold"] = bool(out["i"]["holds"] and out["ii"]["holds"] and out["iii"]["holds"])
    return out


def detail(c: dict) -> dict:
    """One condition, with what it tolerates (for the list of the new conditions)."""
    ea, tol = c["ea"], c["factor"]["tolerated"]
    return {"condition": name_of(c), "r_tolerated": c["update"]["r_tolerated"],
            "sigma_meV": ea["tolerated"]["sigma_meV"] if ea else None,
            "smallest_span_K": ea["smallest_span"]["span_K"] if ea else None,
            "factor_low": tol["low"] if tol else None, "factor_high": tol["high"] if tol else None,
            "within_at_every_factor_of_the_scenario": {
                nm: bool(c["factor"]["options"][nm]["all_scenario_factors_within"]) for nm in K.PT["options"]}}


def decide(run: Path, form: str, r6: dict) -> dict:
    """R5s, the reading and the labels, from the files that the S5k code wrote into the run folder."""
    conds = json.loads((run / "conditions.json").read_text())["conditions"]
    dec = json.loads((run / "decision.json").read_text())
    smoke = bool(json.loads((run / "run_info.json").read_text())["smoke"])
    k_run = ROOT / CFG["s5k_run"]
    old = {key_of(c): c for c in json.loads((k_run / "conditions.json").read_text())["conditions"]}
    r5 = reproduction(conds, old)
    shared = [c for c in conds if key_of(c) in old]
    new = [c for c in conds if key_of(c) not in old]
    subsets = {"all": summary(conds), "shared_with_s5k": summary(shared), "new": summary(new),
               "new_M": summary([c for c in new if c["ks"].startswith("M")]),
               "new_U": summary([c for c in new if c["ks"].startswith("U")])}
    cons = consistent(subsets["all"], dec)
    gk = dec["gate"]
    gate = {"R1s": gk["R1k"]["pass"], "R2s": gk["R2k"]["pass"], "R3s": gk["R3k"]["pass"], "R5s": r5, "R6s": r6,
            "summary_equals_the_s5k_decision": cons}
    gate["pass"] = bool(gk["pass"] and r5["pass"] and r6["pass"] and cons["pass"])
    labels = {f"S5s|{form}|{q}|{k_}": v for q in ("Q1k",) for k_, v in dec["labels_if_gate_passed"][q].items()}
    labels.update({f"S5s|{form}|{q}": dec["labels_if_gate_passed"][q] for q in ("Q2k", "Q3k")})
    out = {"experiment": "S5s", "form": form, "smoke": smoke, "source_run": CFG["source_runs"][form],
           "s5k_run": CFG["s5k_run"], "gate": gate, "labels": labels if gate["pass"] else {},
           "labels_if_gate_passed": labels, "conditions": len(conds), "shared_with_s5k": len(shared),
           "new": len(new), "new_conditions": [name_of(c) for c in new],
           "new_conditions_detail": [detail(c) for c in new], "criteria": criteria(subsets["all"]),
           "subsets": subsets, "s5k_run_all": summary(list(old.values())),
           "sha256": {f: sha256_file(ROOT / f) for f in FILES if (ROOT / f).exists()},
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision_s5s.json", out, indent=1)
    print(json.dumps({"gate": {k: (v["pass"] if isinstance(v, dict) else v) for k, v in gate.items()},
                      "conditions": len(conds), "shared_with_s5k": len(shared), "new": len(new),
                      "R5s": {k: r5[k] for k in ("shared", "values", "mismatches", "largest_rel_dev",
                                                 "slot_lists_differ")},
                      "criteria": {k: (v["holds"] if isinstance(v, dict) else v)
                                   for k, v in out["criteria"].items()}}, indent=1))
    return out


def phase_run(args) -> int:
    form, smoke = args.form, bool(args.smoke)
    src = ROOT / CFG["source_runs"][form]
    r6, _ = source_check(src, form)
    if not r6["pass"]:
        raise SystemExit(f"R6s fails: {json.dumps(r6)}")
    # the S5k code, unchanged, with the S5p run in the place of the S5i run
    K.CFG["s5i_run"] = K.CFG["s5i_smoke_run"] = CFG["source_runs"][form]
    R.use_space_run(src)
    made, make = [], K.make_run_dir

    def make_run_dir(base, name, sm):
        made.append(make(base, f"S5s_{form}", sm))
        return made[-1]
    K.make_run_dir = make_run_dir
    rc = K.phase_run(argparse.Namespace(smoke=smoke))
    decide(made[0], form, r6)
    return rc


def phase_decide(args) -> int:
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    used = json.loads((run / "config_used.json").read_text())["s5i_run"]
    forms = [f for f, v in CFG["source_runs"].items() if v == used]
    if len(forms) != 1:
        raise SystemExit(f"{run.name}: its source run {used} is not one of the plan")
    r6, _ = source_check(ROOT / used, forms[0])
    out = decide(run, forms[0], r6)
    return 0 if out["gate"]["pass"] else 1


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("run")
    p.add_argument("--form", required=True, choices=sorted(CFG["source_runs"]))
    p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    return phase_run(args) if args.phase == "run" else phase_decide(args)


if __name__ == "__main__":
    sys.exit(main())
