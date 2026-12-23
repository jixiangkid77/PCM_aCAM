"""S5v: forest accuracy of the cells chosen with the leakage condition at the relaxed targets
(protocol: experiments/S5v_protocol.md).

S5u ran the selection of S5p at 0.4 and 0.6 LSB. 33 of its 164 final conditions are cells that S5o never evaluated.
Here the S5q code (S5q_accuracy.py, with S5j_system.py and S5o_relaxed_accuracy.py behind it, all unchanged) runs on
the final conditions of the confirmed S5u run, with this plan handed to the three modules. The stored run that the S5q
code compares with (its plan key reproduction.s5j_run) is here the S5o main run. This file sets the plan, names the
run folder, checks the plan against the S5q plan and the new conditions against the S5u records, and writes
decision_s5v.json: the decision of the S5q code under the names of this step, the reading of the conditions shared
with S5o next to that of the new ones, and the reading against S5o.

    python experiments/S5v_relaxed_leak_accuracy.py init [--smoke]                    # prints results/S5v_each_<stamp>
    python experiments/S5v_relaxed_leak_accuracy.py run --run results/S5v_each_<stamp> --budget-min 70     # repeat
    python experiments/S5v_relaxed_leak_accuracy.py decide --run results/S5v_each_<stamp>
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5q_accuracy as Qm  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import now_jst, sha256_file, write_json  # noqa: E402

J, O = Qm.J, Qm.O
CFG = json.loads((ROOT / "experiments" / "S5v_config.json").read_text())
S5Q_CFG = Qm.CFG                                  # the S5q plan, as the S5q module loaded it
FORM = "each"
STORED = ROOT / CFG["reproduction"]["s5j_run"]    # the S5o main run
POINT = f"{CFG['label_point']['time']}|{CFG['label_point']['noise']}"

# The S5q code and the modules behind it read their plan from the module attribute CFG; I hand all three this plan.
# The label point is read by S5q and S5o when they are loaded, so it must be the one of their own plans.
assert tuple(CFG["source_runs"]) == (FORM,)
assert (Qm.TL, Qm.NL) == (O.TL, O.NL) == (CFG["label_point"]["time"], CFG["label_point"]["noise"])
Qm.CFG = J.CFG = O.CFG = CFG
Qm.FILES = ["experiments/S5v_config.json", "experiments/S5v_relaxed_leak_accuracy.py"] + list(Qm.FILES)
_MADE: List[Path] = []
_make_run_dir = Qm.make_run_dir


def make_run_dir(base, name, smoke):
    _MADE.append(_make_run_dir(base, name.replace("S5q_", "S5v_", 1), smoke))
    return _MADE[-1]


Qm.make_run_dir = make_run_dir


def flat(d: dict, prefix: str = "") -> dict:
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flat(v, f"{prefix}{k}."))
        else:
            out[f"{prefix}{k}"] = v
    return out


def plan_against_s5q() -> dict:
    """This plan is the S5q plan but for the keys named in differs_from_s5q: every leaf that differs lies under a
    named key, and every named key holds a leaf that differs."""
    a, b = flat(S5Q_CFG), flat(CFG)
    differ = sorted(k for k in set(a) | set(b) if k not in a or k not in b or a[k] != b[k])
    named = list(CFG["differs_from_s5q"])
    under = lambda leaf, key: leaf == key or leaf.startswith(key + ".")
    not_named = [k for k in differ if not any(under(k, n) for n in named)]
    unused = [n for n in named if not any(under(k, n) for k in differ)]
    return {"leaves_that_differ": len(differ), "not_named": not_named, "named_without_a_difference": unused,
            "pass": not not_named and not unused}


def s5u_id(job: dict) -> str:
    """A condition the way decision_s5u.json names it."""
    return f"{job['scenario']} {job['ks']} {job['col']} {job['L']:g} {job['pair']}"


def scenario_target(job: dict) -> str:
    return f"{job['scenario']}|{O.target_of(job['slots'][0])}"


def new_conditions(run: Path) -> dict:
    """The conditions of the run without an S5o condition job of their name (new) and with one (shared), and the new
    ones against the list of decision_s5u.json (the final conditions of S5u that are not final conditions of S5n)."""
    jobs = [j for j in json.loads((run / "jobs.json").read_text())["jobs"] if j["part"] == "A"]
    old = Qm.s5j_condition_names()                # the condition jobs of the stored run
    new = [j for j in jobs if j["name"] not in old]
    src = ROOT / CFG["source_runs"][FORM]
    listed = set(json.loads((src / "decision_s5u.json").read_text())["final_conditions"]["new_conditions"])
    return {"conditions": len(jobs), "evaluated_by_s5o": len(jobs) - len(new), "new": len(new),
            "new_per_scenario_target": dict(sorted(Counter(scenario_target(j) for j in new).items())),
            "new_names": sorted(j["name"] for j in new),
            "new_are_those_of_decision_s5u": {s5u_id(j) for j in new} == {s5u_id(j) for j in jobs} & listed,
            "new_listed_by_decision_s5u": len(listed)}


def counts_as_expected(nc: dict) -> bool:
    exp = CFG["expected_new"]
    return all(nc[k] == exp[k] for k in ("conditions", "evaluated_by_s5o", "new", "new_per_scenario_target"))


# ----------------------------------------------------------------------------------------------- init
def phase_init(args) -> int:
    smoke = bool(args.smoke)
    src = ROOT / CFG["source_runs"][FORM]
    du = json.loads((src / "decision_s5u.json").read_text())
    pre = {"plan_against_s5q": plan_against_s5q(),
           "source": {"experiment": du["experiment"], "form": du["form"], "smoke": du["smoke"],
                      "pass": bool(du["experiment"] == "S5u" and du["form"] == FORM and du["smoke"] is False)},
           "stored_run_gate_passed": bool(json.loads((STORED / "decision_s5o.json").read_text())["gate"]["pass"])}
    if not (pre["plan_against_s5q"]["pass"] and pre["source"]["pass"] and pre["stored_run_gate_passed"]):
        raise SystemExit(f"R4v fails before the jobs are written: {json.dumps(pre)}")
    Qm.phase_init(argparse.Namespace(form=FORM, smoke=smoke, reuse=None))      # R4q of the S5q code; prints the run
    run = _MADE[-1]
    nc = new_conditions(run)
    r4 = dict(pre, new_conditions=nc, counts_as_expected=counts_as_expected(nc))
    # a smoke run holds the conditions of its groups only, so its counts are not those of the plan
    r4["pass"] = bool(nc["new_are_those_of_decision_s5u"] and nc["new"] > 0 and nc["evaluated_by_s5o"] > 0
                      and (smoke or r4["counts_as_expected"]))
    write_json(run / "s5v.json", {
        "experiment": "S5v", "form": FORM, "smoke": smoke, "source_run": str(src.relative_to(ROOT)),
        "stored_run": str(STORED.relative_to(ROOT)),
        "names": "run_info_init.json, decision.json and decision_s5q.json are written by the S5q code and keep its "
                 "names: R1q...R6q are R1v...R6v, S5j stands for the stored run (S5o), and the labels S5q|each|... are "
                 "the labels S5v|each|... of decision_s5v.json, which carries the source tags 'S5v each' and 'S5o'",
        "R4v": r4, "sha256": {f: sha256_file(ROOT / f) for f in Qm.FILES[:2]},
        "start_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    if not r4["pass"]:
        raise SystemExit(f"R4v fails: {json.dumps({k: v for k, v in r4.items() if k != 'new_conditions'})}")
    return 0


# ----------------------------------------------------------------------------------------------- decide
def against_s5o(per: Dict[str, dict], new_at: Dict[str, dict], shared_at: Dict[str, dict]) -> dict:
    """Per scenario and target: the label-point reading of S5o (its own conditions and slots, from decision_s5o.json)
    next to that of this run, with the conditions and slots of this run split into shared and new."""
    theirs = json.loads((STORED / "decision_s5o.json").read_text())["per_scenario_target"]
    keys = ("verdict", "conditions", "slots", "Q1_within_0.5pp", "Q1_within_0.25pp", "Q2_at_most_0.25pp",
            "Q2_at_most_0.1pp")
    out = {}
    for k, v in per.items():
        o = theirs[k]
        part = lambda e: {x: e[x] for x in ("conditions", "slots", "Q1_within_0.5pp", "Q1_within_0.25pp",
                                              "Q2_at_most_0.25pp", "Q2_at_most_0.1pp")}
        out[k] = {"s5o": {x: o[x] for x in keys}, "this_run": {x: v[x] for x in keys},
                  "this_run_shared_with_s5o": part(shared_at[k]), "this_run_new": part(new_at[k]),
                  "above_0.25pp": [{"name": c["name"], "family": c["family"], "added_loss_pp": c["added_loss_pp"],
                                    "ci95": c["ci95"], "evaluated_by_s5o": c["name"] not in new_at[k]["condition_names"]}
                                   for c in v["above"]],
                  "different_0.5pp": [{"slot": f"{s['scenario']} {s['slot']}", "direction": s["direction"],
                                       "diff_loss_pp": s["diff_loss_pp"], "ci95": s["ci95"],
                                       "new_M": f"{s['scenario']} {s['slot']}" in new_at[k]["slot_names"]}
                                      for s in v["different"]]}
    return out


def phase_decide(args) -> int:
    run = ROOT / args.run
    smoke = O.is_smoke(run)
    Qm.phase_decide(args)                         # decision.json (S5j format) and decision_s5q.json
    d = json.loads((run / "decision_s5q.json").read_text())
    dec = json.loads((run / "decision.json").read_text())
    meta = json.loads((run / "s5v.json").read_text())
    g = d["gate"]
    nc = new_conditions(run)
    new = set(nc["new_names"])
    shared = {c["name"] for c in dec["conditions"]} - new
    # the reading of the S5q code for the new conditions, and the same function for the others
    new_cells = d["new_cells"]
    shared_cells = Qm.new_cells(dec, d["points"], new)
    names_ok = all(set(n for e in new_cells[pk].values() for n in e["condition_names"]) == new
                   and set(n for e in shared_cells[pk].values() for n in e["condition_names"]) == shared
                   for pk in d["points"])
    r6 = g["R6q"]
    gate = {"R1v": g["R1q"], "R2v": g["R2q"],
            "R4v": {"of_the_s5q_code": g["R4q"], "of_this_file": meta["R4v"]["pass"],
                    "new_conditions_as_at_init": {k: v for k, v in nc.items() if k != "new_names"}
                    == {k: v for k, v in meta["R4v"]["new_conditions"].items() if k != "new_names"}
                    and nc["new_names"] == meta["R4v"]["new_conditions"]["new_names"]},
            "R6v": {"a_reference_and_reproduction_jobs": r6["s5o_form"], "b_conditions_shared_with_s5o":
                    r6["common_conditions"], "b_holds_every_shared_condition":
                    r6["common_conditions"]["conditions"] == nc["evaluated_by_s5o"], "pass": r6["pass"]},
            "complete": g["complete"], "reading": g["reading"], "reading_s5o": g["reading_s5j"],
            "reading_shared": g["reading_shared"],
            "new_and_shared_cells": {"new": len(new), "shared": len(shared), "names_at_every_point": names_ok,
                                     "pass": bool(names_ok and len(new) + len(shared) == len(dec["conditions"]))},
            "of_the_s5q_code": g["pass"]}
    gate["R4v"]["pass"] = bool(all(gate["R4v"][k] for k in ("of_the_s5q_code", "of_this_file",
                                                            "new_conditions_as_at_init")))
    gate["R6v"]["pass"] = bool(gate["R6v"]["pass"] and gate["R6v"]["b_holds_every_shared_condition"])
    gate["pass"] = bool(g["pass"] and gate["R1v"] and gate["R2v"] and gate["R4v"]["pass"] and gate["R6v"]["pass"]
                        and gate["complete"]["pass"] and gate["reading"]["pass"] and gate["reading_s5o"]["pass"]
                        and gate["reading_shared"]["pass"] and gate["new_and_shared_cells"]["pass"]
                        and g["copies"] == {"copies": 0, "pass": True})
    rename = lambda k: k.replace("S5q|", "S5v|", 1)
    labels = {rename(k): v for k, v in d["labels_if_gate_passed"].items()}
    # the readings of the S5q code under the names of this step: its tag "S5q each" and its tag "S5j" for the stored run
    tagged = lambda point, tag: {k: dict(e, source=tag) for k, e in point.items()}
    per = tagged(d["per_scenario_target"], f"S5v {FORM}")
    points = {pk: tagged(point, f"S5v {FORM}") for pk, point in d["points"].items()}
    stored_reading = {pk: tagged(point, "S5o") for pk, point in d["s5j_same_reading"].items()}
    out = {"experiment": "S5v", "form": FORM, "smoke": smoke, "source_run": meta["source_run"],
           "stored_run": meta["stored_run"], "gate": gate,
           "labels": labels if gate["pass"] and not smoke else {}, "labels_if_gate_passed": labels,
           "per_scenario_target": per, "points": points,
           "new_cells": new_cells, "shared_cells": shared_cells,
           "against_s5o": against_s5o(per, new_cells[POINT], shared_cells[POINT]),
           "s5o_same_reading": stored_reading, "pass_rule": CFG["pass_rule"]["text"],
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision_s5v.json", out, indent=1)
    print(json.dumps({"gate": {k: (v["pass"] if isinstance(v, dict) else v) for k, v in gate.items()},
                      "labels_if_gate_passed": labels}, indent=1))
    return 0


def main() -> int:
    os.chdir(ROOT)                  # the stored job paths are relative to the repository
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("init")
    p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("run")
    p.add_argument("--run", required=True)
    p.add_argument("--budget-min", type=float, default=70.0)
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": O.phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
