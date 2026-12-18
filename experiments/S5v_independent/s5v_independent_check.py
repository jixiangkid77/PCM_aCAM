"""S5v checks R3v and R5v: the S5q independent check (imported, unchanged) with what the S5v protocol fixes in place of
what it fixes for S5q, run on an S5v run, and then the comparisons that exist only in S5v: decision_s5v.json (labels
under their S5v names, the points, the new and the shared cells, the reading against S5o, the same reading of the S5o
run and its gate), the record s5v.json that init writes (R4v), the plan of the run against the S5v and S5q plans, and
the counted facts of the S5v protocol (reported apart; they do not decide R5v).

Written from experiments/S5v_protocol.md, experiments/S5v_config.json, experiments/S5q_protocol.md,
experiments/S5q_config.json, experiments/S5o_protocol.md, experiments/S5j_protocol.md, the S5q independent check
experiments/S5q_independent/s5q_independent_check.py (imported, unchanged; through it the S5j independent check), the
stored records of the dev runs results/S5v_each_20261218_2012_smoke (earlier smoke groups),
results/S5v_each_20261218_2031_smoke, results/S5v_each_20261218_2019 and results/S5v_each_20261218_2034 (main-kind dev
runs on 9 conditions with narrowed source records), and the inputs they name (results/S5u_each_20261218_1321:
decision_s5p.json, decision_s5u.json, state.json, confirm_r<round>.json, the pool records and the outputs of its checks;
results/S5o_20261215_2159: decision.json, decision_s5o.json and jobs; results/S5n_20261213_1926: the last round, for
the facts only), without reading or importing experiments/S5j_system.py, experiments/S5o_relaxed_accuracy.py,
experiments/S5q_accuracy.py, experiments/S5v_relaxed_leak_accuracy.py, experiments/S5i_poolsignoff.py,
experiments/S5p_leakage.py, experiments/S5p_leak_model.py, experiments/S5n_relaxed.py or
experiments/S5u_relaxed_leakage.py. The points the protocol leaves open are listed in READINGS and in the output.

    OMP_NUM_THREADS=1 python3 experiments/S5v_independent/s5v_independent_check.py --run results/S5v_each_<stamp>
        [--names NAME [NAME ...]] [--all-units] [--jobs N] [--units N] [--out FILE]

--names takes job names separated by blanks or commas. The summary prints the two further runs of the protocol ready
to use: the conditions that S5o did not evaluate (--names ... --out <run>/independent_check_new.json) and the extended
R3v (--names ... --all-units --out <run>/independent_check_extended.json).
Writes <run>/independent_check.json (or FILE) and prints a summary; exit code 0 if R3v and R5v pass. One process, no
circuit simulation, nothing else is written.

The run folder may be a copy placed elsewhere if it keeps its name (S5v_each_<stamp>[_smoke]): the smoke flag and the
form are read from the name, the results of the run from the folder, and everything else (pools, the S5u, S5o and S5n
runs, the plans) from this repository at the paths the run records.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import re
import sys
import time
from collections import Counter
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
S5Q_CHECK = ROOT / "experiments" / "S5q_independent" / "s5q_independent_check.py"


def _load_s5q_check():
    """The S5q independent check as a module (its file is not changed); it loads the S5j check."""
    spec = importlib.util.spec_from_file_location("s5q_independent_check", S5Q_CHECK)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


Q = _load_s5q_check()
S5J = Q.S5J

# ------------------------------------------------------------------------------------------------ what S5v fixes
EXPERIMENT = "S5v"
FORM = "each"                                      # only the form each exists at the relaxed targets
S5U_RUN = "results/S5u_each_20261218_1321"         # the source run
S5O_RUN = "results/S5o_20261215_2159"              # the stored run (reproduction, R6v, the S5o reading)
S5N_RUN = "results/S5n_20261213_1926"              # the source of S5o (facts only: binding points, shares)
S5Q_RUNS = ("results/S5q_each_20261217_0136", "results/S5q_life_20261217_0556")  # facts only (S5q Record)
PLAN_V = ROOT / "experiments" / "S5v_config.json"
PLAN_Q = ROOT / "experiments" / "S5q_config.json"
SOURCE_CHECK_NAMES = ["R10u", "R11u", "R12u", "R7u", "R8u", "gate"]
SAME_AS_S5J = ["time_label_ref", "units", "replicas", "pcm_temperature", "rng_streams", "tie_dataset", "r1j",
               "bootstrap"]
# protocol R4v: units ... bootstrap; grid, criteria, thresholds of the pass rule, label point, reported points (the
# reproduction keys of S5q are not keys of S5o's plan that S5v must share: S5v names other reproduction jobs)
SAME_AS_S5O = ["part_a", "part_b", "reference", "criteria", "pass_rule.q1_margin_pp", "pass_rule.q2_added_loss_pp",
               "also_reported_added_loss_pp", "label_point", "reported_points.times", "reported_points.noise"]
EXPECTED_NEW = {"conditions": 164, "evaluated_by_s5o": 131, "new": 33,
                "new_per_scenario_target": {"C|0.4": 15, "C|0.6": 4, "G|0.4": 13, "G|0.6": 1}}
EXPECTED_TOTALS = {"C|0.4": [39, 16], "C|0.6": [44, 20], "G|0.4": [39, 17], "G|0.6": [42, 18]}

# What I set in the S5q check: the stored run in place of the S5j main run, the single form, the count of R6q (b) in
# a main run, and the modules it must not find imported.
Q.S5J_MAIN_RUN = S5O_RUN
Q.FORMS = (FORM,)
Q.PROTOCOL_FACTS = {FORM: {"conditions evaluated by S5j": EXPECTED_NEW["evaluated_by_s5o"]}}
Q.FORBIDDEN = tuple(Q.FORBIDDEN) + ("S5v_relaxed_leak_accuracy", "S5u_relaxed_leakage")
FORBIDDEN = Q.FORBIDDEN

# Counted facts of the S5v protocol (sections Why, What is done, Known before the freeze). I recompute them from the
# S5u, S5o, S5n and S5q records; they are reported apart and do not enter R5v.
PROTOCOL_FACTS = {
    "conditions": 164, "U slots": 93, "M slots": 71,
    "M slots dac_remap>dac_remap": 42, "M slots supply>supply": 18, "M slots supply>dac_remap": 11,
    "every condition holds one slot": True,
    "conditions evaluated by S5o": 131, "of them U": 93, "of them M": 38,
    "new conditions (no S5o condition job of their name)": 33, "new: of them M": 33,
    "new: distinct cells (cell keys)": 10, "new: distinct (scenario, cell key)": 11,
    "new: cells in both scenarios": 1, "new: with the nonlinear read": 27,
    "new per scenario and target": {"C|0.4": 15, "C|0.6": 4, "G|0.4": 13, "G|0.6": 1},
    "new: slots holding a new M": 33,
    "conditions binding at one year": 164,
    "budget over L, new at 0.4 LSB, min/median/max (2 digits)": [0.59, 0.76, 0.97],
    "budget over L, new at 0.6 LSB, min/median/max (2 digits)": [0.61, 0.78, 0.88],
    "budget over L, shared at 0.4 LSB, min/median/max (2 digits)": [0.54, 0.88, 1.0],
    "budget over L, shared at 0.6 LSB, min/median/max (2 digits)": [0.36, 0.67, 1.0],
    "largest share beyond 0.5 LSB at 0.4 LSB (3 digits)": 0.211,
    "largest share beyond 0.5 LSB at 0.6 LSB (3 digits)": 0.5,
    "S5n: largest share beyond 0.5 LSB at 0.4 LSB (3 digits)": 0.211,
    "S5n: largest share beyond 0.5 LSB at 0.6 LSB (3 digits)": 0.5,
    "new: largest share beyond 0.5 LSB at 0.4 LSB (3 digits)": 0.156,
    "new: largest share beyond 0.5 LSB at 0.6 LSB (3 digits)": 0.262,
    "new: read at -40 C": 31, "new: read at 85 C": 2, "new: at the input remap": 24, "new: at the supply node": 9,
    "S5o: M conditions of C binding at t0 (S5n records)": 26, "of them final conditions of S5u": 0,
    "S5o: conditions": 221, "S5o: slots": 131,
    "S5o: verdicts": {"C|0.4": "PASS", "C|0.6": "PASS", "G|0.4": "PASS", "G|0.6": "FAIL"},
    "S5o: G|0.6 conditions above 0.25 pp": 4,
    "S5o: G|0.6 above 0.25 pp, added loss min/max (2 digits)": [0.55, 0.64],
    "S5o: G|0.6 above 0.25 pp, cells and limits": sorted(["G U|dac_remap|0.3|10|INV_Sn2|1.3282|0.4743 e14 0.66",
                                                          "G U|dac_remap|0.3|10|INV_Sn2|1.3282|0.4743 e14_nl 0.66",
                                                          "G M|dac_remap|0.2|4|INV_S|0.42|1 e14 0.6",
                                                          "G M|dac_remap|0.2|4|INV_S|0.42|1 e14_nl 0.6"]),
    "S5o: G|0.6 above 0.25 pp, U conditions held by S5u": 2,
    "S5o: G|0.6 above 0.25 pp, M conditions held by S5u": 0,
    "S5o: G|0.6 above 0.25 pp, M conditions = the reproduction jobs": True,
    "reproduction jobs: not conditions of S5u": True,
    "S5u: Q1u classes": {"C|0.4": "REDUCED", "C|0.6": "REDUCED", "G|0.4": "REDUCED", "G|0.6": "REDUCED"},
    "S5u: pairs": 44, "S5u: new final conditions (decision_s5u.json)": 33,
    # the table "What the stored S5o values fix": [conditions, shared, shared at most / open / above 0.25 pp, new,
    # M slots, slots with U and M as in S5o, of them equal / open / different at +-0.5 pp, slots with a new M]
    "table: C|0.4": [39, 24, 7, 17, 0, 15, 16, 1, 1, 0, 0, 15],
    "table: C|0.6": [44, 40, 5, 35, 0, 4, 20, 16, 16, 0, 0, 4],
    "table: G|0.4": [39, 26, 11, 15, 0, 13, 17, 4, 4, 0, 0, 13],
    "table: G|0.6": [42, 41, 15, 24, 2, 1, 18, 17, 15, 2, 0, 1],
    "new conditions and slots with a new M in C|0.4, C|0.6 and G|0.4": [32, 32],
    "smoke: conditions": 19, "smoke: new": 4, "smoke: with the linear read": 12, "smoke: M slots": 7,
    "smoke: M slots whose M S5o evaluated": 3, "smoke: M slots supply>dac_remap": 1,
    "new conditions at 0.6 LSB": 5,
    "jobs of the main run (conditions, reference, reproduction)": 168,
    "S5q Record: every form, scenario and target passes": True,
    "S5q Record: each, every new condition shown at most 0.25 pp": True,
}

# Rules the S5v protocol fixes that this check applies as written.
PROTOCOL_RULES = [
    {"topic": "the S5q check with the S5v settings",
     "rule": "the S5q independent check runs unchanged with: the plan experiments/S5v_config.json (and config_used.json "
             "of the run); the stored run results/S5o_20261215_2159 in place of the S5j main run; the single form each; "
             "the S5u run and its records (decision_s5p.json, state.json, confirm_r<round>.json; decision_s5u.json for "
             "the gate); the source checks of the plan key source_checks (gate, R7u, R8u, R10u, R11u, R12u); "
             "same_as_s5o without the two reproduction keys; 131 conditions of R6v (b) in a main run",
     "source": "S5v protocol R3v, R4v, R5v; plan source_checks, same_as_s5o, expected_new"},
    {"topic": "gate of decision_s5v.json",
     "rule": "pass = R1v and R2v and R4v and R6v and complete and the readings (reading, reading_s5o, reading_shared) "
             "and the new and shared cells and the S5q gate (of_the_s5q_code), and no copy (run_info_init.json/reuse is "
             "null); labels only if the gate passes and the run is not a smoke",
     "source": "S5v protocol, Checks (last paragraph)"},
    {"topic": "R4v",
     "rule": "plan against S5q (every leaf that differs lies under a listed key of differs_from_s5q and every listed key "
             "holds a difference); the source run is an S5u main run of the form each; the gate of decision_s5o.json "
             "passed; R4q of the S5q code; the new conditions of the job list are exactly the conditions of the run "
             "listed in decision_s5u.json final_conditions.new_conditions, at least one new and one shared; in a main "
             "run the counts of expected_new; decide: the new conditions counted again equal those of s5v.json",
     "source": "S5v protocol R4v"},
    {"topic": "R6v",
     "rule": "(a) and (b) of the S5q code; and every shared condition is compared: the rows of the S5u records of this "
             "run (smoke subset in a smoke run) that have an S5o condition job of their name are exactly the "
             "conditions compared under (b), and in a main run they are 131",
     "source": "S5v protocol R6v"},
    {"topic": "new and shared cells",
     "rule": "at every point and scenario and target the condition names of new_cells are the conditions of the point "
             "without an S5o condition job of their name and those of shared_cells the others; the slots of each are "
             "the slots whose M is one of its conditions",
     "source": "S5v protocol (Reported; Checks, New and shared cells)"},
]

# Points that the S5v protocol does not fix; "dev_run" says what the dev runs show.
READINGS = [
    {"topic": "functions of the S5q check replaced",
     "reading": "two functions of the imported S5q check fix S5q-specific values inside their bodies, so I set the "
                "module names to my versions (the file is unchanged): s5p_records (source-check names R7p...R11p, "
                "same_as_s5o with the reproduction keys, the gate of decision_s5p.json) by s5u_records, and "
                "common_conditions (common times one year only) by a version that requires t0 and one year and counts "
                "a unit of the run that the S5o job lacks as a difference (the S5q check skips it). Everything else "
                "runs as written, with the module constants S5J_MAIN_RUN, FORMS, PROTOCOL_FACTS and FORBIDDEN set",
     "source": "S5v protocol R3v, R4v, R6v (b) ('at every time (t0, one year)')", "decides": True,
     "dev_run": "with the unchanged common_conditions every smoke job fails the S5q grid assertion"},
    {"topic": "names of the S5q code",
     "reading": "run_info_init.json, decision.json and decision_s5q.json keep the names of the S5q code (experiment "
                "'S5q', gate R1q...R6q, labels 'S5q|each|...', source tags 'S5q each' of the points and 'S5j' of the "
                "same reading of the stored run). The S5q check compares them under these names. In decision_s5v.json "
                "per_scenario_target and every point carry the source 'S5v each', the same reading of the S5o run "
                "carries 'S5o', the labels are 'S5v|each|<scenario>|<target>'; apart from these the readings equal "
                "those of decision_s5q.json",
     "source": "S5v protocol (Names) and the stored layout", "decides": True,
     "dev_run": "smoke 2012: as described"},
    {"topic": "gate of decision_s5v.json",
     "reading": "R1v, R2v: R1q, R2q of the S5q gate. R4v: {of_the_s5q_code: R4q recomputed (source confirmed, the slots "
                "of the selections held once by the rows, source checks passed, no pool failed, the listed keys equal "
                "the S5j and S5o plans, the run's conditions are the rows of the last round), of_this_file: R4v of "
                "s5v.json recomputed, new_conditions_as_at_init: the new names of the job list equal those of s5v.json, "
                "pass}. R6v: {a_reference_and_reproduction_jobs: R6q (a), b_conditions_shared_with_s5o: R6q (b), "
                "b_holds_every_shared_condition (every condition job of the run with the name of an S5o condition job is "
                "compared under (b) and none is another condition), pass}. complete, reading, reading_shared: those of "
                "the S5q gate; reading_s5o: reading_s5j of the S5q gate; new_and_shared_cells: {new, shared (counts of "
                "the job list), names_at_every_point (the stored sections of decision_s5v.json against the rows of my "
                "reading), pass = names_at_every_point}; of_the_s5q_code: the gate of the S5q code by my numbers",
     "source": "S5v protocol, Checks; field names of the stored file", "decides": True, "dev_run": "smoke: all agree"},
    {"topic": "s5v.json",
     "reading": "{experiment 'S5v', form, smoke, source_run, stored_run, names (text, not compared), R4v: "
                "{plan_against_s5q: {leaves_that_differ (leaves of the two plans that differ, lists as leaves, a key on "
                "one side only counts as a leaf), not_named, named_without_a_difference, pass}, source: {experiment, "
                "form, smoke (of decision_s5u.json), pass}, stored_run_gate_passed, new_conditions: {conditions, "
                "evaluated_by_s5o, new, new_per_scenario_target (targets without a new condition left out), new_names "
                "(sorted), new_are_those_of_decision_s5u, new_listed_by_decision_s5u}, counts_as_expected, pass}, "
                "sha256 (only the plan's hash is compared: I do not open the code of the step), start_jst}",
     "source": "stored layout of the dev runs", "decides": True, "dev_run": "smoke and main-kind: as described"},
    {"topic": "new conditions of decision_s5u.json",
     "reading": "a listed condition '<scenario> <cell key> <error column> <limit> <binding pair>' is split at blanks "
                "into five fields; the limit is compared within 1e-9; a condition of the run is listed if (scenario, "
                "cell, error column, limit, binding pair) of its job equals a listed entry",
     "source": "S5v protocol R4v and decision_s5u.json", "decides": True, "dev_run": "33 entries, all parse"},
    {"topic": "against_s5o",
     "reading": "per scenario and target: s5o = {verdict, conditions, slots, the counts of Q1 at +-0.5 and +-0.25 pp and "
                "of Q2 at 0.25 and 0.1 pp} of decision_s5o.json per_scenario_target (checked against my same reading "
                "of the S5o run); this_run = the same of my reading at one year with s = 1; this_run_shared_with_s5o "
                "and this_run_new = {conditions, slots, the same counts} of my shared and new cells at that point; "
                "above_0.25pp = {name, family, added_loss_pp, ci95, evaluated_by_s5o} of each condition above; "
                "different_0.5pp = {slot '<scenario> <slot>', direction, diff_loss_pp, ci95, new_M}; the lists are "
                "compared as sets keyed by name or slot",
     "source": "S5v protocol (Reported, Against S5o) and the stored layout", "decides": True,
     "dev_run": "smoke: agrees"},
    {"topic": "shared_cells",
     "reading": "the function of the S5q check for new_cells, applied to the conditions of the job list with an S5o "
                "condition job of their name and the slots whose M is one of them",
     "source": "S5v protocol (Reported, The shared cells)", "decides": True, "dev_run": "smoke: agrees"},
    {"topic": "facts of the protocol",
     "reading": "the counted statements of the S5v protocol, recomputed from the S5u, S5o, S5n and S5q records; the "
                "target of a condition is that of its slot; budget values from budget_sys_over_L, shares from "
                "tails_at_binding share_gt_0.5 over both branch types; read temperature = second tag of the binding "
                "pair; binding at t0 = binding_point '1' (drift factor 1) in the S5n last round; the cell of a "
                "condition is its cell key (ks); reported apart, not in R5v",
     "source": "S5v protocol (Why, What is done, Known)", "decides": False, "dev_run": "see the output"},
]


# ================================================================================================ the S5u records
_LAST = {}          # what s5u_records returned, kept for the S5v additions


def load(path: Path):
    return json.loads(Path(path).read_text())


def parse_listed(s: str):
    """'<scenario> <cell key> <error column> <limit> <binding pair>' -> (scenario, ks, col, L to 1e-9, pair)."""
    parts = s.split(" ")
    if len(parts) != 5:
        return None
    sc, ks, col, lim, pair = parts
    return (sc, ks, col, round(float(lim), 9), pair)


def s5u_records(t: S5J.Tally, cfg: dict, plan: dict, info: dict, form: str, smoke: bool, notes: list) -> dict:
    """In place of s5p_records of the S5q check: the S5u records of the source run, read the same way (the S5u run
    writes the S5p-format files), with the source checks and keys of the S5v plan and the S5u record
    decision_s5u.json. From the records, not from the job list: the chosen slots, the rows of the last round, the
    pairing of every chosen M slot with the U it replaces, the totals per scenario and target, the groups with
    advantage, the source checks and the R4q record of init."""
    src = Q.source_of(cfg, plan, form)
    dp = load(src / "decision_s5p.json")
    du = load(src / "decision_s5u.json")
    q = "form"
    t.exact(q, "decision_s5p.json/form of the source run", form, dp.get("form"))
    t.exact(q, "run_info_init.json/form of the source run", form, load(src / "run_info_init.json").get("form"))
    t.exact(q, "run_info_init.json/source_run is the source run of the form", src.name,
            Path(str(info.get("source_run"))).name)
    q = "source run: an S5u main run of the form each"
    t.exact(q, "source_runs[each] is the S5u run of the protocol", S5U_RUN, (cfg.get("source_runs") or {}).get(form))
    t.exact(q, "decision_s5u.json/experiment", "S5u", du.get("experiment"))
    t.exact(q, "decision_s5u.json/form", form, du.get("form"))
    t.exact(q, "decision_s5u.json/smoke", False, du.get("smoke"))
    t.exact(q, "folder name S5u_each_<stamp> without _smoke", True,
            src.name.startswith("S5u_each_") and not src.name.endswith("_smoke"))
    t.exact(q, "decision_s5u.json/gate/pass", True, du.get("gate", {}).get("pass"))
    t.exact(q, "decision_s5u.json/gate/status", "confirmed", du.get("gate", {}).get("status"))
    ss = dp["selection_statuses"]
    q = "S5u selections"
    t.exact(q, "selection_statuses/status", "decided", ss.get("status"))
    chosen, groups_of_target = [], {}
    for gkey, g in ss["groups"].items():
        scen, grp = gkey.split("|", 1)
        groups_of_target.setdefault(f"{scen}|{Q.target_of(grp)}", set()).add(grp)
        t.exact(q, f"{gkey}/status", "decided", g.get("status"))
        for node, st in g.get("U", {}).items():
            if st == "chosen":
                chosen.append((scen, f"{grp} U {node}"))
        for pos, st in g.get("M", {}).items():
            if st == "chosen":
                chosen.append((scen, f"{grp} M {pos}"))
                t.exact(q, f"{gkey}/M {pos}: U chosen at node {pos.split('>')[0]}", "chosen",
                        g.get("U", {}).get(pos.split(">")[0]))
    hist = dp["pool_signoff"]["history"]
    rnd = hist[-1]["round"]
    conf = load(src / f"confirm_r{rnd}.json")
    rows = conf["rows"]
    q = "S5u last round"
    t.exact(q, f"confirm_r{rnd}.json/round", rnd, conf.get("round"))
    t.exact(q, f"confirm_r{rnd}.json/exceeding is empty", [], conf.get("exceeding"))
    t.exact(q, f"confirm_r{rnd}.json/rows: number as in the history", hist[-1]["conditions"], len(rows))
    t.exact(q, "decision_s5p.json/gate/pass", True, dp["gate"].get("pass"))
    t.exact(q, "decision_s5p.json/gate/status", "confirmed", dp["gate"].get("status"))
    state = load(src / "state.json")
    t.exact(q, "state.json/status", "confirmed", state.get("status"))
    t.exact(q, "state.json/round is the last round of the history", rnd, state.get("round"))
    t.exact(q, "run_info_init.json/source_state equals state.json of the source run", state, info.get("source_state"))

    q = "S5u records: slots of the last round against the chosen slots"
    held = Counter((r["scenario"], sl) for r in rows for sl in r["slots"])
    want = set(chosen)
    for s in sorted(want):
        t.exact(q, f"chosen {s[0]} {s[1]}: held by a row", True, s in held)
    for s in sorted(held):
        t.exact(q, f"row slot {s[0]} {s[1]}: chosen", True, s in want)
        t.exact(q, f"row slot {s[0]} {s[1]}: held once", 1, held[s])

    q = "S5u records: pairing of M slots with the U they replace"
    holder = {(r["scenario"], sl): r for r in rows for sl in r["slots"]}
    pairs = {}
    for sc, sl in sorted(s for s in chosen if Q.family_of(s[1]) == "M"):
        u = sl.split(" ")[2].split(">")[0]
        m_row, u_row = holder.get((sc, sl)), holder.get((sc, f"{Q.group_of(sl)} U {u}"))
        t.exact(q, f"{sc} {sl}: held by an M row", True, m_row is not None and m_row["ks"].split("|")[0] == "M")
        t.exact(q, f"{sc} {sl}: the U at node {u} is held by a U row", True,
                u_row is not None and u_row["ks"].split("|")[0] == "U")
        if m_row is not None and u_row is not None:
            pairs[(sc, sl)] = (m_row, u_row)

    totals = {}
    for r in rows:
        tgs = {Q.target_of(sl) for sl in r["slots"]}
        if len(tgs) != 1:
            notes.append(S5J.note("targets", f"S5u row {Q.cond_key(r)}: slots of {len(tgs)} targets; counted in each",
                                  True))
        for tg in tgs:
            totals.setdefault(f"{r['scenario']}|{tg}", [0, 0])[0] += 1
    for sc, sl in pairs:
        totals.setdefault(f"{sc}|{Q.target_of(sl)}", [0, 0])[1] += 1
    exp_src = "config_used.json"
    expected = (cfg.get("expected_totals") or {}).get(form)
    if expected is None:
        expected, exp_src = (plan.get("expected_totals") or {}).get(form, {}), "experiments/S5v_config.json"
        notes.append(S5J.note("totals", f"config_used.json of the run has no expected_totals[{form}]; they are taken "
                              "from experiments/S5v_config.json", False))
    expected = {k: v for k, v in expected.items() if k != "note"}
    q = "S5u records: totals per scenario and target"
    for k in sorted(set(totals) | set(expected)):
        t.exact(q, f"{k}: [conditions, M slots] against expected_totals[{form}] ({exp_src})", totals.get(k),
                expected.get(k))
    for k in sorted(set(totals) | set(EXPECTED_TOTALS)):
        t.exact(q, f"{k}: [conditions, M slots] against the totals of the protocol (Complete)", totals.get(k),
                EXPECTED_TOTALS.get(k))
    t.exact(q, "all conditions = rows of the last round", len(rows), sum(v[0] for v in totals.values()))
    t.exact(q, "all M slots = chosen M slots", sum(1 for s in chosen if Q.family_of(s[1]) == "M"),
            sum(v[1] for v in totals.values()))
    t.exact(q, "run_info_init.json/expected_per_scenario_target",
            {k: {"conditions": v[0], "slots": v[1]} for k, v in totals.items()},
            info.get("expected_per_scenario_target"))

    q = "S5u records: groups with advantage"
    bst = dp["part_b"]["s5p"]["by_scenario_target"]
    without = {}
    for k, v in bst.items():
        without[k] = set(v.get("without_advantage", {}))
        t.exact(q, f"{k}: groups = groups of the selections", len(groups_of_target.get(k, ())), v.get("groups"))
        t.exact(q, f"{k}: advantage_groups = groups - groups without advantage", v.get("groups", 0) - len(without[k]),
                v.get("advantage_groups"))
        for grp in sorted(without[k]):
            t.exact(q, f"{k}: {grp} (without advantage) is a group of the selections", True,
                    grp in groups_of_target.get(k, ()))

    # the source checks of the S5v plan: the S5u gate (decision_s5u.json), R7u, R8u, R10u, R11u and R12u passed
    q = "source checks passed"
    checks = cfg.get("source_checks") or plan.get("source_checks", {})
    t.exact(q, "source_checks names the gate, R7u, R8u, R10u, R11u and R12u", SOURCE_CHECK_NAMES, sorted(checks))
    t.exact(q, "source_checks/gate is decision_s5u.json", "decision_s5u.json", checks.get("gate"))
    passed = {}
    for name, rel in checks.items():
        f = src / str(rel)
        t.exact(q, f"{name} ({rel}): file present", True, f.is_file())
        passed[name] = (load(f).get("gate", {}).get("pass") if name == "gate" else load(f).get("pass")) \
            if f.is_file() else None
    for name, v in passed.items():
        t.exact(q, f"{name} ({checks.get(name)}) passed", True, v)

    # the R4q record of init against the S5u files and the plans
    r4 = info.get("R4q", {})
    q = "R4q record of init against the S5u files and the plans"
    t.exact(q, "R4q/form", form, r4.get("form"))
    t.exact(q, "R4q/form_of_source", dp.get("form"), r4.get("form_of_source"))
    t.exact(q, "R4q/conditions", len(rows), r4.get("conditions"))
    t.exact(q, "R4q/slots", sum(held.values()), r4.get("slots"))
    t.exact(q, "R4q/chosen_slots_of_the_selections", len(chosen), r4.get("chosen_slots_of_the_selections"))
    slots_equal = set(held) == want and len(want) == len(chosen)
    held_once = all(n == 1 for n in held.values())
    t.exact(q, "R4q/slots_equal_chosen", slots_equal, r4.get("slots_equal_chosen"))
    t.exact(q, "R4q/slots_held_once", held_once, r4.get("slots_held_once"))
    t.exact(q, "R4q/source_status", dp["gate"].get("status"), r4.get("source_status"))
    t.exact(q, "R4q/source_checks_passed", passed, r4.get("source_checks_passed"))
    t.exact(q, "R4q/pools_failed", [], r4.get("pools_failed"))
    s5j_plan = load(ROOT / "experiments" / "S5j_config.json")
    s5o_plan = load(ROOT / "experiments" / "S5o_config.json")
    as_j = {k: cfg.get(k, "missing") == s5j_plan.get(k, "absent") for k in cfg.get("same_as_s5j", [])}
    as_o = {k: Q.dotted(cfg, k) == Q.dotted(s5o_plan, k) and Q.dotted(cfg, k) != "missing"
            for k in cfg.get("same_as_s5o", [])}
    t.exact(q, "same_as_s5j: the evaluation keys of the protocol", sorted(SAME_AS_S5J), sorted(as_j))
    t.exact(q, "same_as_s5o: the grid, criteria, pass rule, label and reported points", sorted(SAME_AS_S5O),
            sorted(as_o))
    for k, v in as_j.items():
        t.exact(q, f"{k} equals experiments/S5j_config.json", True, v)
    for k, v in as_o.items():
        t.exact(q, f"{k} equals experiments/S5o_config.json", True, v)
    t.exact(q, "R4q/keys_as_s5j", as_j, r4.get("keys_as_s5j"))
    t.exact(q, "R4q/keys_as_s5o", as_o, r4.get("keys_as_s5o"))
    t.exact(q, "R4q/pass", True, r4.get("pass"))

    # the final conditions of decision_s5u.json: consistent and rows of the last round
    q = "S5u records: final conditions of decision_s5u.json"
    fc = du.get("final_conditions", {})
    listed = [parse_listed(s) for s in fc.get("new_conditions", [])]
    row_keys = {Q.cond_key(r) for r in rows}
    t.exact(q, "every listed new condition parses", True, all(x is not None for x in listed))
    t.exact(q, "every listed new condition is a row of the last round", True,
            all(x in row_keys for x in listed if x is not None))
    t.exact(q, "listed new conditions held once", len(listed), len(set(listed)))
    t.exact(q, "final_conditions/conditions = rows", len(rows), fc.get("conditions"))
    t.exact(q, "final_conditions/new = listed", len(listed), fc.get("new"))
    t.exact(q, "final_conditions/in_the_final_conditions_of_s5n = rows - new", len(rows) - len(listed),
            fc.get("in_the_final_conditions_of_s5n"))
    by_t = Counter()
    holder_key = {Q.cond_key(r): r for r in rows}
    for x in listed:
        r = holder_key.get(x)
        if r is not None:
            for tg in sorted({Q.target_of(sl) for sl in r["slots"]}):
                by_t[f"{r['scenario']}|{tg}"] += 1
    t.exact(q, "final_conditions/new_by_scenario_and_target", dict(sorted(by_t.items())),
            dict(sorted((fc.get("new_by_scenario_and_target") or {}).items())))

    if smoke:
        sg = set(cfg["smoke"]["groups"])
        rows_run = [r for r in rows if any(Q.group_of(sl) in sg for sl in r["slots"])]
        chosen_run = [s for s in chosen if Q.group_of(s[1]) in sg]
        pairs_run = {k: v for k, v in pairs.items() if Q.group_of(k[1]) in sg}
    else:
        rows_run, chosen_run, pairs_run = rows, chosen, pairs
    out = {"src": src, "rows": rows, "rows_run": rows_run, "chosen": chosen, "chosen_run": chosen_run,
           "pairs": pairs, "pairs_run": pairs_run, "totals": totals, "expected": expected, "without": without,
           "round": rnd, "pools": conf.get("pools", {}), "listed_new": [x for x in listed if x is not None],
           "du": du, "passed": passed, "as_j": as_j, "as_o": as_o, "slots_equal": slots_equal,
           "held_once": held_once, "status": dp["gate"].get("status"),
           "n_instances": load(src / "config_used.json").get("n_instances"),
           "summary": {"form": form, "source_run": rel_of(src), "round": rnd,
                       "rows": len(rows), "chosen_slots": len(chosen), "M_slots_paired": len(pairs),
                       "totals": totals, "expected_totals_from": exp_src, "rows_for_this_run": len(rows_run),
                       "chosen_slots_for_this_run": len(chosen_run), "M_slots_for_this_run": len(pairs_run),
                       "source_checks_passed": passed, "new_listed_by_decision_s5u": len(listed),
                       "smoke_groups": sorted(cfg["smoke"]["groups"]) if smoke else None}}
    _LAST.clear()
    _LAST.update(out)
    return out


Q.s5p_records = s5u_records       # the S5q check calls it by its module name


def common_conditions(t: S5J.Tally, cfg: dict, plan: dict, jobs: list, results: dict, rec: dict) -> dict:
    """In place of common_conditions of the S5q check, whose only S5q-specific part is that the common times with the
    S5j run are one year alone: R6v (b) compares every condition of the run that has the name of an S5o condition job
    with that job at every time (t0, one year), PCM setting (unif, 0.25, 1) and kappa (0, 1): the condition fields,
    and per common unit n_test, c_ref, a_hat, correct and changed. Same entry layout as R6q (b)."""
    rp = cfg.get("reproduction") or plan.get("reproduction", {})
    s5o = ROOT / rp.get("s5j_run", S5O_RUN)
    s5o_cond = {j["name"]: j for j in load(s5o / "jobs.json")["jobs"] if j["part"] != "ref"}
    conditions, values, differ, other = 0, 0, [], []
    compared_names, grids = [], []
    for j in jobs:
        if j["part"] == "ref" or j["name"] not in s5o_cond:
            continue
        sj = s5o_cond[j["name"]]
        conditions += 1
        same = all((round(float(j.get(k)), 9) == round(float(sj.get(k)), 9)) if k == "L" else
                   Q.same_json(j.get(k), sj.get(k)) for k in Q.R6Q_SAME)
        if not same:
            other.append(j["name"])
            continue
        compared_names.append(j["name"])
        a = results.get(j["name"])
        fb = s5o / "jobs" / f"{j['name']}.json"
        if a is None or not fb.exists():
            differ.append(f"{j['name']}: result or S5o job missing")
            continue
        b = load(fb)
        ga, gb = a["grid"], b["grid"]
        times = [x for x in ga["times"] if x in gb["times"]]
        noise = [x for x in ga["noise"] if x in gb["noise"]]
        kappa = [x for x in ga["kappa"] if any(float(x) == float(y) for y in gb["kappa"])]
        grids.append(times == list(Q.POINT_TIMES) and noise == list(Q.POINT_NOISE)
                     and [float(x) for x in kappa] == [float(x) for x in Q.R6Q_KAPPA])
        pos = {tuple(u): i for i, u in enumerate(b["units"])}
        for ui, u in enumerate(a["units"]):
            bi = pos.get(tuple(u))
            tag = f"{j['name']}|" + "|".join(str(x) for x in u)
            if bi is None:
                differ.append(f"{tag}|-|-|-|unit not in the S5o job")
                continue
            for field in ("n_test", "c_ref"):
                values += 1
                if a[field][ui] != b[field][bi]:
                    differ.append(f"{tag}|-|-|-|{field}")
            for tl in times:
                ta, tb = ga["times"].index(tl), gb["times"].index(tl)
                for nz in noise:
                    na, nb = ga["noise"].index(nz), gb["noise"].index(nz)
                    values += 1
                    if a["a_hat"][ui][ta][na] != b["a_hat"][bi][tb][nb]:
                        differ.append(f"{tag}|{tl}|{nz}|-|a_hat")
                    for kp in kappa:
                        ka = [float(x) for x in ga["kappa"]].index(float(kp))
                        kb = [float(x) for x in gb["kappa"]].index(float(kp))
                        for field in ("correct", "changed"):
                            values += 1
                            if a[field][ui][ta][na][ka] != b[field][bi][tb][nb][kb]:
                                differ.append(f"{tag}|{tl}|{nz}|{kp:g}|{field}")
    out = {"conditions": conditions, "values": values, "n_differ": len(differ), "differ": differ,
           "other_condition": other, "pass": bool(not differ and not other and conditions > 0)}
    by_cell = {Q.cell_key(sj): n for n, sj in s5o_cond.items()}
    want = sorted(by_cell[Q.cell_key(r)] for r in rec["rows_run"] if Q.cell_key(r) in by_cell)
    t.exact("R6v (b) against the S5u records", "names of the S5u rows of this run that S5o evaluated = conditions "
            "compared", want, sorted(compared_names + other))
    t.exact("R6v (b) against the S5u records", "every compared job: the common points are t0 and one year; unif, "
            "0.25 and 1; kappa 0 and 1", [True] * len(grids), grids)
    return out


Q.common_conditions = common_conditions


# ================================================================================================ helpers
def leaves(x, prefix: str = "") -> dict:
    """Dotted path -> leaf of a JSON object (lists and empty objects are leaves)."""
    if isinstance(x, dict) and x:
        out = {}
        for k, v in x.items():
            out.update(leaves(v, f"{prefix}{k}."))
        return out
    return {prefix.rstrip("."): x}


ABSENT = "<absent>"


def under(path: str, key: str) -> bool:
    return path == key or path.startswith(key + ".")


def plan_against_s5q(cfg: dict, plan_q: dict) -> dict:
    """R4v (first part): the leaves at which the plan differs from the S5q plan, the leaves not under a listed key, and
    the listed keys without a difference."""
    lv, lq = leaves(cfg), leaves(plan_q)
    diff = sorted(k for k in set(lv) | set(lq) if lv.get(k, ABSENT) != lq.get(k, ABSENT))
    listed = list(cfg.get("differs_from_s5q", []))
    not_named = [k for k in diff if not any(under(k, n) for n in listed)]
    named_without = [n for n in listed if not any(under(k, n) for k in diff)]
    return {"leaves_that_differ": len(diff), "not_named": not_named, "named_without_a_difference": named_without,
            "pass": bool(not not_named and not named_without)}


def counts_of(e: dict) -> dict:
    keys = ("conditions", "slots", "Q1_within_0.5pp", "Q1_within_0.25pp", "Q2_at_most_0.25pp", "Q2_at_most_0.1pp")
    return {k: e.get(k) for k in keys}


def keyed_list(t: S5J.Tally, q: str, where: str, lst, field: str) -> dict:
    """A list of records as a dict keyed by one field; a repeated key is a mismatch."""
    if not isinstance(lst, list):
        t.exact(q + " (structure)", where, "list", type(lst).__name__)
        return {}
    keys = [str(x.get(field)) if isinstance(x, dict) else repr(x) for x in lst]
    t.exact(q + " (structure)", f"{where}: keys unique", len(keys), len(set(keys)))
    return {k: x for k, x in zip(keys, lst)}


def rel_of(run: Path) -> str:
    return str(run.relative_to(ROOT)) if run.is_relative_to(ROOT) else str(run)


# ================================================================================================ R5v: S5v additions
def s5v_additions(t: S5J.Tally, run: Path, cfg: dict, info: dict, smoke: bool, jobs: list, res5: dict,
                  notes: list) -> dict:
    """The comparisons that exist only in S5v: plan files, s5v.json (R4v at init), and decision_s5v.json."""
    rec = _LAST
    plan_v, plan_q = load(PLAN_V), load(PLAN_Q)
    cells = [j for j in jobs if j["part"] != "ref"]
    s5o = ROOT / S5O_RUN
    s5o_jobs = [j for j in load(s5o / "jobs.json")["jobs"] if j["part"] != "ref"]
    s5o_names = {j["name"] for j in s5o_jobs}
    new_names = sorted(j["name"] for j in cells if j["name"] not in s5o_names)
    shared_names = sorted(j["name"] for j in cells if j["name"] in s5o_names)
    target = {j["name"]: sorted({Q.target_of(sl) for sl in j["slots"]}) for j in cells}

    # ---- the plan of the run
    q = "plan of the run (config_used.json)"
    t.exact(q, "config_used.json equals experiments/S5v_config.json", True, Q.same_json(cfg, plan_v))
    if not Q.same_json(cfg, plan_v):
        t.exact(q, "paths at which config_used.json differs from experiments/S5v_config.json", [],
                Q.differing_paths(cfg, plan_v))
    pa = plan_against_s5q(cfg, plan_q)
    t.exact(q, "every leaf that differs from experiments/S5q_config.json lies under a key of differs_from_s5q", [],
            pa["not_named"])
    t.exact(q, "every key of differs_from_s5q holds a difference", [], pa["named_without_a_difference"])
    t.exact(q, "expected_new is that of the protocol",
            EXPECTED_NEW, {k: v for k, v in (cfg.get("expected_new") or {}).items() if k != "note"})
    t.exact(q, "expected_totals[each] is that of the protocol", EXPECTED_TOTALS,
            {k: v for k, v in ((cfg.get("expected_totals") or {}).get(FORM) or {}).items() if k != "note"})
    t.exact(q, "reproduction/s5j_run is the stored run S5o", S5O_RUN, (cfg.get("reproduction") or {}).get("s5j_run"))
    t.exact(q, "source_runs holds the form each only", [FORM], sorted(cfg.get("source_runs") or {}))
    t.exact(q, "run_info_init.json/sha256 of experiments/S5v_config.json is the hash of the plan file",
            Q.sha256_of(PLAN_V), (info.get("sha256") or {}).get("experiments/S5v_config.json"))

    # ---- no copies
    t.exact("no copies", "run_info_init.json/reuse is null", None, info.get("reuse", "key missing"))

    # ---- R4v recomputed from the files
    du = rec["du"]
    listed = set(rec["listed_new"])
    q = "R4v from the files"
    s5o_dec = load(s5o / "decision_s5o.json")
    stored_gate = bool((s5o_dec.get("gate") or {}).get("pass"))
    src_ok = bool(du.get("experiment") == "S5u" and du.get("form") == FORM and du.get("smoke") is False
                  and (du.get("gate") or {}).get("pass") is True)
    of_listed = sorted(j["name"] for j in cells if Q.cond_key(j) in listed)
    new_are = of_listed == new_names
    t.exact(q, "conditions without an S5o condition job of their name = conditions of the run listed in "
            "decision_s5u.json final_conditions.new_conditions", of_listed, new_names)
    per_t = Counter()
    for n in new_names:
        for tg in target[n]:
            per_t[f"{next(j['scenario'] for j in cells if j['name'] == n)}|{tg}"] += 1
    new_rec = {"conditions": len(cells), "evaluated_by_s5o": len(shared_names), "new": len(new_names),
               "new_per_scenario_target": dict(sorted(per_t.items())), "new_names": new_names,
               "new_are_those_of_decision_s5u": new_are,
               "new_listed_by_decision_s5u": len(du.get("final_conditions", {}).get("new_conditions", []))}
    counts_ok = ({k: new_rec[k] for k in ("conditions", "evaluated_by_s5o", "new")} ==
                 {k: EXPECTED_NEW[k] for k in ("conditions", "evaluated_by_s5o", "new")}
                 and new_rec["new_per_scenario_target"] == EXPECTED_NEW["new_per_scenario_target"])
    of_file_pass = bool(pa["pass"] and src_ok and stored_gate and new_are and new_names and shared_names
                        and (smoke or counts_ok))
    r4v_file = {"plan_against_s5q": pa,
                "source": {"experiment": du.get("experiment"), "form": du.get("form"), "smoke": du.get("smoke"),
                           "pass": src_ok},
                "stored_run_gate_passed": stored_gate, "new_conditions": new_rec, "counts_as_expected": counts_ok,
                "pass": of_file_pass}
    t.exact(q, "at least one new and one shared condition", [True, True], [bool(new_names), bool(shared_names)])
    if not smoke:
        t.exact(q, "main run: counts of expected_new", True, counts_ok)
    t.exact(q, "the gate of the stored S5o run passed", True, stored_gate)
    t.exact(q, "the source is an S5u main run of the form each that passed its gate", True, src_ok)

    # ---- s5v.json, written at init
    q = "s5v.json (init)"
    f5 = run / "s5v.json"
    t.exact(q, "present", True, f5.is_file())
    s5v = load(f5) if f5.is_file() else {}
    for k, v in (("experiment", EXPERIMENT), ("form", FORM), ("smoke", smoke),
                 ("source_run", (cfg.get("source_runs") or {}).get(FORM)),
                 ("stored_run", (cfg.get("reproduction") or {}).get("s5j_run"))):
        t.exact(q, f"s5v.json/{k}", v, s5v.get(k))
    t.exact(q, "s5v.json/names is a non-empty text", True, isinstance(s5v.get("names"), str) and bool(s5v.get("names")))
    t.exact(q, "s5v.json/sha256 of experiments/S5v_config.json", Q.sha256_of(PLAN_V),
            (s5v.get("sha256") or {}).get("experiments/S5v_config.json"))
    Q.compare(t, q, "s5v.json/R4v", r4v_file, s5v.get("R4v"))
    known = {"experiment", "form", "smoke", "source_run", "stored_run", "names", "R4v", "sha256", "start_jst"}
    other = sorted(k for k in s5v if k not in known)
    if other:
        notes.append(S5J.note("s5v.json", f"sections that this check does not know and did not compare: {other}",
                              False))
    init_names = ((s5v.get("R4v") or {}).get("new_conditions") or {}).get("new_names")

    # ---- my reading of the shared cells, and the pairing slot -> M job
    name_of = {Q.cond_key(j): j["name"] for j in cells}
    m_name = {k: name_of.get(Q.cond_key(m_row)) for k, (m_row, _) in rec["pairs_run"].items()}
    points = res5["points"]
    new_cells = res5["new_cells"]
    shared_cells = {pk: {k: Q.new_cells_entry(e, set(shared_names), m_name) for k, e in block.items()}
                    for pk, block in points.items()}
    label_pk = f"{Q.LABEL_POINT[0]}|{Q.LABEL_POINT[1]}"
    per_target = res5["per_scenario_target"]
    labels = {f"{EXPERIMENT}|{FORM}|{k}": Q.label_of(v) for k, v in per_target.items()}
    # decision_s5v.json carries the readings of this run under the source tag 'S5v each' (S5v protocol, Names)
    tag = f"{EXPERIMENT} {FORM}"
    per_target_v = {k: dict(e, source=tag) for k, e in per_target.items()}
    points_v = {pk: {k: dict(e, source=tag) for k, e in blk.items()} for pk, blk in points.items()}

    # ---- against S5o
    pst_o = s5o_dec.get("per_scenario_target") or {}
    same_o = {pk: {k: dict(e, source="S5o") for k, e in blk.items()} for pk, blk in res5["s5j_same_reading"].items()}
    q = "against S5o: decision_s5o.json against my same reading of the S5o run"
    for k in sorted(set(pst_o) | set(same_o.get(label_pk, {}))):
        a, b = same_o.get(label_pk, {}).get(k), pst_o.get(k)
        t.exact(q, f"{k}: verdict and counts", None if a is None else dict(counts_of(a), verdict=a["verdict"]),
                None if b is None else dict(counts_of(b), verdict=b.get("verdict")))
    against = {}
    for k, e in per_target.items():
        o = pst_o.get(k)
        new_set = set(new_names)
        against[k] = {
            "s5o": None if o is None else dict(counts_of(o), verdict=o.get("verdict")),
            "this_run": dict(counts_of(e), verdict=e["verdict"]),
            "this_run_shared_with_s5o": counts_of(shared_cells[label_pk][k]),
            "this_run_new": counts_of(new_cells[label_pk][k]),
            "above_0.25pp": [{"name": r["name"], "family": r["family"], "added_loss_pp": r["added_loss_pp"],
                              "ci95": r["ci95"], "evaluated_by_s5o": r["name"] not in new_set} for r in e["above"]],
            "different_0.5pp": [{"slot": f"{r['scenario']} {r['slot']}", "direction": r["direction"],
                                 "diff_loss_pp": r["diff_loss_pp"], "ci95": r["ci95"],
                                 "new_M": m_name.get((r["scenario"], r["slot"])) in new_set}
                                for r in e["different"]]}

    # ---- the gate of decision_s5v.json
    g5 = res5["gate"]
    rq = g5["R6q"]
    want_shared = sorted(name_of[Q.cond_key(r)] if Q.cond_key(r) in name_of else str(Q.cond_key(r))
                         for r in rec["rows_run"] if Q.cell_key(r) in {Q.cell_key(j) for j in s5o_jobs})
    cc = rq["common_conditions"]
    compared = sorted(set(shared_names) - set(cc["other_condition"]))
    # protocol R6v (b): every condition job of the run that has the name of an S5o condition job is compared (their
    # number in a main run, 131, is fixed by R4v); apart, in the tally, the same set from the S5u records
    holds_every = bool(compared == sorted(shared_names) and not cc["other_condition"]
                       and cc["conditions"] == len(shared_names))
    t.exact("R6v: every shared condition compared", "rows of the S5u records of this run with an S5o name = "
            "conditions compared under (b)", want_shared, compared)
    r6v = {"a_reference_and_reproduction_jobs": rq["s5o_form"], "b_conditions_shared_with_s5o": cc,
           "b_holds_every_shared_condition": holds_every,
           "pass": bool(rq["s5o_form"]["pass"] and cc["pass"] and holds_every)}
    pools_bad = Q_TALLY_COUNTS.get("pools of the jobs", 0)
    run_rows_bad = sum(Q_TALLY_COUNTS.get(n, 0) for n in Q_TALLY_COUNTS
                       if n.startswith("conditions of the run against confirm_r")
                       or n.startswith("slots of the run against the chosen slots"))
    r4q_ours = bool(rec["status"] == "confirmed" and rec["slots_equal"] and rec["held_once"]
                    and all(v is True for v in rec["passed"].values())
                    and sorted(rec["as_j"]) == sorted(SAME_AS_S5J) and all(rec["as_j"].values())
                    and sorted(rec["as_o"]) == sorted(SAME_AS_S5O) and all(rec["as_o"].values())
                    and pools_bad == 0 and run_rows_bad == 0)
    r4v = {"of_the_s5q_code": r4q_ours, "of_this_file": of_file_pass,
           "new_conditions_as_at_init": bool(init_names == new_names)}
    r4v["pass"] = bool(all(r4v.values()))

    dec_v_path = run / "decision_s5v.json"
    stored = load(dec_v_path) if dec_v_path.is_file() else None
    names_ok = True
    if stored is not None:
        for pk, blk in points.items():
            for k, e in blk.items():
                sn = ((stored.get("new_cells") or {}).get(pk) or {}).get(k) or {}
                ss = ((stored.get("shared_cells") or {}).get(pk) or {}).get(k) or {}
                rows_names = {r["name"] for r in e["condition_rows"]}
                want_new = sorted(n for n in rows_names if n in set(new_names))
                want_sh = sorted(n for n in rows_names if n not in set(new_names))
                sl_new = sorted(f"{r['scenario']} {r['slot']}" for r in e["slot_rows"]
                                if m_name.get((r["scenario"], r["slot"])) in set(new_names))
                sl_sh = sorted(f"{r['scenario']} {r['slot']}" for r in e["slot_rows"]
                               if m_name.get((r["scenario"], r["slot"])) not in set(new_names))
                if [sn.get("condition_names"), ss.get("condition_names"), sn.get("slot_names"),
                        ss.get("slot_names")] != [want_new, want_sh, sl_new, sl_sh]:
                    names_ok = False
    else:
        names_ok = False
    nsc = {"new": len(new_names), "shared": len(shared_names), "names_at_every_point": names_ok, "pass": names_ok}
    gate = {"R1v": g5["R1q"], "R2v": g5["R2q"], "R4v": r4v, "R6v": r6v, "complete": g5["complete"],
            "reading": g5["reading"], "reading_s5o": g5["reading_s5j"], "reading_shared": g5["reading_shared"],
            "new_and_shared_cells": nsc, "of_the_s5q_code": g5["pass"]}
    no_copies = info.get("reuse") is None and g5["copies"].get("copies", 0) == 0
    gate["pass"] = bool(gate["R1v"] and gate["R2v"] and r4v["pass"] and r6v["pass"] and g5["complete"]["pass"]
                        and g5["reading"]["pass"] and g5["reading_s5j"]["pass"] and g5["reading_shared"]["pass"]
                        and nsc["pass"] and g5["pass"] and no_copies)
    labels_now = {} if (smoke or not gate["pass"]) else labels

    # ---- decision_s5v.json against all of this
    q = "decision_s5v.json"
    if stored is None:
        t.exact(q, "present", True, False)
    else:
        for k, v in (("experiment", EXPERIMENT), ("form", FORM), ("smoke", smoke),
                     ("source_run", (cfg.get("source_runs") or {}).get(FORM)),
                     ("stored_run", (cfg.get("reproduction") or {}).get("s5j_run")),
                     ("pass_rule", (cfg.get("pass_rule") or {}).get("text"))):
            t.exact(q + " (top level)", k, v, stored.get(k))
        t.exact(q + " (top level)", "end_jst is a text", True, isinstance(stored.get("end_jst"), str))
        Q.compare(t, q + ": gate", "gate", gate, stored.get("gate"))
        Q.compare(t, q + ": labels", "labels_if_gate_passed", labels, stored.get("labels_if_gate_passed"))
        Q.compare(t, q + ": labels", "labels" + (" (smoke run: none)" if smoke else ""), labels_now,
                  stored.get("labels"))
        Q.compare_points(t, q + ": per scenario and target", "per_scenario_target", per_target_v,
                         stored.get("per_scenario_target"))
        Q.compare_points(t, q + ": points", "points", points_v, stored.get("points"))
        Q.compare_points(t, q + ": S5o same reading", "s5o_same_reading", same_o, stored.get("s5o_same_reading"))
        Q.compare(t, q + ": new cells", "new_cells", new_cells, stored.get("new_cells"))
        Q.compare(t, q + ": shared cells", "shared_cells", shared_cells, stored.get("shared_cells"))
        st_ag = stored.get("against_s5o")
        if not isinstance(st_ag, dict):
            t.exact(q + ": against S5o (structure)", "against_s5o", "dict", type(st_ag).__name__)
        else:
            def kd(block: dict, where: str) -> dict:
                out = {}
                for k, v in block.items():
                    if not isinstance(v, dict):
                        out[k] = v
                        continue
                    out[k] = dict(v)
                    out[k]["above_0.25pp"] = keyed_list(t, q + ": against S5o", f"{where}/{k}/above_0.25pp",
                                                        v.get("above_0.25pp"), "name")
                    out[k]["different_0.5pp"] = keyed_list(t, q + ": against S5o", f"{where}/{k}/different_0.5pp",
                                                           v.get("different_0.5pp"), "slot")
                return out
            Q.compare(t, q + ": against S5o", "against_s5o", kd(against, "ours"), kd(st_ag, "against_s5o"))
        known_v = {"experiment", "form", "smoke", "source_run", "stored_run", "gate", "labels", "labels_if_gate_passed",
                   "per_scenario_target", "points", "new_cells", "shared_cells", "against_s5o", "s5o_same_reading",
                   "pass_rule", "end_jst"}
        other = sorted(k for k in stored if k not in known_v)
        t.exact(q + " (top level)", "no section that this check does not know", [], other)
        # decision_s5v.json repeats decision_s5q.json under the S5v names
        dq = load(run / "decision_s5q.json") if (run / "decision_s5q.json").is_file() else {}
        for k in ("new_cells", "pass_rule"):
            t.exact(q + ": the same as decision_s5q.json", k, True, Q.same_json(stored.get(k), dq.get(k)))
        # per_scenario_target and points: equal to decision_s5q.json but the source tag, which is 'S5q each' there
        # and 'S5v each' here
        t.exact(q + ": the same as decision_s5q.json", "per_scenario_target = decision_s5q.json with the source "
                f"'{tag}'", True, Q.same_json({k: dict(e, source=tag) for k, e in
                                                (dq.get("per_scenario_target") or {}).items()},
                                               stored.get("per_scenario_target")))
        t.exact(q + ": the same as decision_s5q.json", f"points = decision_s5q.json with the source '{tag}'", True,
                Q.same_json({pk: {k: dict(e, source=tag) for k, e in b.items()}
                             for pk, b in (dq.get("points") or {}).items()}, stored.get("points")))
        t.exact(q + ": source tags", "decision_s5q.json: per_scenario_target and points carry 'S5q each'", True,
                all(e.get("source") == f"S5q {FORM}" for e in (dq.get("per_scenario_target") or {}).values())
                and all(e.get("source") == f"S5q {FORM}" for b in (dq.get("points") or {}).values()
                        for e in b.values()))
        t.exact(q + ": the same as decision_s5q.json", "labels_if_gate_passed under the S5v names",
                {k.replace("S5q|", "S5v|", 1): v for k, v in (dq.get("labels_if_gate_passed") or {}).items()},
                stored.get("labels_if_gate_passed"))
        t.exact(q + ": the same as decision_s5q.json", "s5o_same_reading = s5j_same_reading with the source S5o",
                True, Q.same_json({pk: {k: dict(e, source="S5o") for k, e in b.items()}
                                   for pk, b in (dq.get("s5j_same_reading") or {}).items()},
                                  stored.get("s5o_same_reading")))
    return {"gate": gate, "labels_if_gate_passed": labels, "labels": labels_now, "shared_cells": shared_cells,
            "against_s5o": against, "s5o_same_reading": same_o, "R4v_of_s5v_json": r4v_file,
            "new_conditions": new_names, "shared_conditions": len(shared_names),
            "decision_s5v_present": stored is not None}


Q_TALLY_COUNTS = {}       # mismatches per quantity of the S5q part of R5v, filled before the S5v additions


# ================================================================================================ facts
def protocol_facts() -> tuple:
    """The counted facts of the S5v protocol from the S5u, S5o, S5n and S5q records (reported, not in R5v)."""
    tf = S5J.Tally()
    src = ROOT / S5U_RUN
    dp = load(src / "decision_s5p.json")
    du = load(src / "decision_s5u.json")
    rows = load(src / f"confirm_r{dp['pool_signoff']['history'][-1]['round']}.json")["rows"]
    o_run = ROOT / S5O_RUN
    o_jobs = [j for j in load(o_run / "jobs.json")["jobs"] if j["part"] != "ref"]
    o_cells = {Q.cell_key(j): j for j in o_jobs}
    o_dec = load(o_run / "decision_s5o.json")
    plan = load(PLAN_V)
    tg = lambda r: Q.target_of(r["slots"][0])                    # noqa: E731
    new = [r for r in rows if Q.cell_key(r) not in o_cells]
    shared = [r for r in rows if Q.cell_key(r) in o_cells]
    slots = [(r["scenario"], sl) for r in rows for sl in r["slots"]]

    def b3(rs):
        v = [float(r["budget_sys_over_L"]) for r in rs]
        return [round(min(v), 2), round(float(np.median(v)), 2), round(max(v), 2)] if v else None

    def tail(rs):
        return round(max(float(v["share_gt_0.5"]) for r in rs for v in r["tails_at_binding"].values()), 3) \
            if rs else None

    ours = {"conditions": len(rows),
            "U slots": sum(1 for _, s in slots if Q.family_of(s) == "U"),
            "M slots": sum(1 for _, s in slots if Q.family_of(s) == "M"),
            "every condition holds one slot": all(len(r["slots"]) == 1 for r in rows)}
    for ty in ("dac_remap>dac_remap", "supply>supply", "supply>dac_remap"):
        ours[f"M slots {ty}"] = sum(1 for _, s in slots if s.endswith(f" M {ty}"))
    ours.update({"conditions evaluated by S5o": len(shared),
                 "of them U": sum(1 for r in shared if r["ks"].startswith("U|")),
                 "of them M": sum(1 for r in shared if r["ks"].startswith("M|")),
                 "new conditions (no S5o condition job of their name)": len(new),
                 "new: of them M": sum(1 for r in new if r["ks"].startswith("M|")),
                 "new: distinct cells (cell keys)": len({r["ks"] for r in new}),
                 "new: distinct (scenario, cell key)": len({(r["scenario"], r["ks"]) for r in new}),
                 "new: cells in both scenarios": sum(1 for n in Counter(ks for _, ks in {(r["scenario"], r["ks"])
                                                                            for r in new}).values() if n > 1),
                 "new: with the nonlinear read": sum(1 for r in new if r.get("read") is not None),
                 "new per scenario and target": dict(sorted(Counter(f"{r['scenario']}|{tg(r)}" for r in new).items())),
                 "new: slots holding a new M": sum(1 for r in new for s in r["slots"] if Q.family_of(s) == "M"),
                 "conditions binding at one year": sum(1 for r in rows if r.get("binding_point") == "1y")})
    for t_ in ("0.4", "0.6"):
        ours[f"budget over L, new at {t_} LSB, min/median/max (2 digits)"] = b3([r for r in new if tg(r) == t_])
        ours[f"budget over L, shared at {t_} LSB, min/median/max (2 digits)"] = b3([r for r in shared if tg(r) == t_])
        ours[f"largest share beyond 0.5 LSB at {t_} LSB (3 digits)"] = tail([r for r in rows if tg(r) == t_])
        ours[f"new: largest share beyond 0.5 LSB at {t_} LSB (3 digits)"] = tail([r for r in new if tg(r) == t_])
    temps = Counter(S5J.temp_of(r["pair"].split(">")[1]) for r in new)
    ours["new: read at -40 C"], ours["new: read at 85 C"] = temps.get(-40.0, 0), temps.get(85.0, 0)
    ours["new: at the input remap"] = sum(1 for r in new if r["ks"].split("|")[1] == "dac_remap")
    ours["new: at the supply node"] = sum(1 for r in new if r["ks"].split("|")[1] == "supply")
    # S5n: the source of S5o
    n_run = ROOT / S5N_RUN
    n_rows = load(n_run / f"confirm_r{load(n_run / 'state.json')['round']}.json")["rows"]
    keys_u = {Q.cell_key(r) for r in rows}
    t0m = [r for r in n_rows if r["scenario"] == "C" and r["ks"].startswith("M|") and r.get("binding_point") == "1"]
    ours["S5o: M conditions of C binding at t0 (S5n records)"] = len(t0m)
    ours["of them final conditions of S5u"] = sum(1 for r in t0m if Q.cell_key(r) in keys_u)
    ours["S5o conditions = the S5n last round (by name fields)"] = {Q.cell_key(r) for r in n_rows} == set(o_cells)
    for t_ in ("0.4", "0.6"):
        ours[f"S5n: largest share beyond 0.5 LSB at {t_} LSB (3 digits)"] = tail([r for r in n_rows if tg(r) == t_])
    # S5o decision
    pst = o_dec["per_scenario_target"]
    ours["S5o: conditions"] = sum(e["conditions"] for e in pst.values())
    ours["S5o: slots"] = sum(e["slots"] for e in pst.values())
    ours["S5o: verdicts"] = {k: e["verdict"] for k, e in sorted(pst.items())}
    above = pst.get("G|0.6", {}).get("above", [])
    o_by_name = {j["name"]: j for j in o_jobs}
    ours["S5o: G|0.6 conditions above 0.25 pp"] = len(above)
    ours["S5o: G|0.6 above 0.25 pp, added loss min/max (2 digits)"] = (
        [round(min(r["added_loss_pp"] for r in above), 2), round(max(r["added_loss_pp"] for r in above), 2)]
        if above else None)
    ab_jobs = [o_by_name[r["name"]] for r in above if r["name"] in o_by_name]
    ours["S5o: G|0.6 above 0.25 pp, cells and limits"] = sorted(f"{j['scenario']} {j['ks']} {j['col']} {j['L']:g}"
                                                                for j in ab_jobs)
    ours["S5o: G|0.6 above 0.25 pp, U conditions held by S5u"] = sum(1 for j in ab_jobs if j["ks"].startswith("U|")
                                                                     and Q.cell_key(j) in keys_u)
    ours["S5o: G|0.6 above 0.25 pp, M conditions held by S5u"] = sum(1 for j in ab_jobs if j["ks"].startswith("M|")
                                                                     and Q.cell_key(j) in keys_u)
    rep = list((plan.get("reproduction") or {}).get("jobs", []))
    ours["S5o: G|0.6 above 0.25 pp, M conditions = the reproduction jobs"] = sorted(
        j["name"] for j in ab_jobs if j["ks"].startswith("M|")) == sorted(rep)
    ours["reproduction jobs: not conditions of S5u"] = all(o_by_name.get(n) is not None
                                                           and Q.cell_key(o_by_name[n]) not in keys_u for n in rep)
    # S5u record
    ours["S5u: Q1u classes"] = {k.split("|", 1)[1]: v.split(":")[0] for k, v in sorted(du["labels"].items())
                                if k.startswith("Q1u|")}
    ours["S5u: pairs"] = sum(int(m.group(1)) for k, v in du["labels"].items() if k.startswith("Q1u|")
                             for m in [re.search(r"pairs (\d+)", v)] if m)
    ours["S5u: new final conditions (decision_s5u.json)"] = len(du["final_conditions"]["new_conditions"])
    # the table "What the stored S5o values fix"
    holder = {(r["scenario"], sl): r for r in rows for sl in r["slots"]}
    tot_new = [0, 0]
    for k in sorted(pst):
        sc, t_ = k.split("|")
        rs = [r for r in rows if r["scenario"] == sc and tg(r) == t_]
        e = pst[k]
        crow = {c["name"]: c for c in e["condition_rows"]}
        srow = {(x["scenario"], x["slot"]): x for x in e["slot_rows"]}
        sh = [r for r in rs if Q.cell_key(r) in o_cells]
        q2 = Counter(crow[o_cells[Q.cell_key(r)]["name"]]["q2"] for r in sh if o_cells[Q.cell_key(r)]["name"] in crow)
        ms = [(sc, sl) for r in rs for sl in r["slots"] if Q.family_of(sl) == "M"]
        same, new_m = [], 0
        for key in ms:
            m = holder[key]
            u = holder.get((sc, f"{Q.group_of(key[1])} U {key[1].split(' ')[2].split('>')[0]}"))
            if Q.cell_key(m) not in o_cells:
                new_m += 1
            x = srow.get(key)
            if x is not None and u is not None and x["U"] == u["ks"] and x["M"] == m["ks"]:
                same.append(x["q1"])
        sq = Counter(same)
        ours[f"table: {k}"] = [len(rs), len(sh), q2.get("at_most", 0), q2.get("open", 0), q2.get("above", 0),
                               len(rs) - len(sh), len(ms), len(same), sq.get("equal", 0), sq.get("open", 0),
                               sq.get("different", 0), new_m]
        if k != "G|0.6":
            tot_new[0] += len(rs) - len(sh)
            tot_new[1] += new_m
    ours["new conditions and slots with a new M in C|0.4, C|0.6 and G|0.4"] = tot_new
    # smoke subset
    sg = set(plan["smoke"]["groups"])
    sm = [r for r in rows if any(Q.group_of(sl) in sg for sl in r["slots"])]
    ours["smoke: conditions"] = len(sm)
    ours["smoke: new"] = sum(1 for r in sm if Q.cell_key(r) not in o_cells)
    ours["smoke: with the linear read"] = sum(1 for r in sm if r.get("read") is None)
    sm_m = [(r, sl) for r in sm for sl in r["slots"] if Q.family_of(sl) == "M" and Q.group_of(sl) in sg]
    ours["smoke: M slots"] = len(sm_m)
    ours["smoke: M slots whose M S5o evaluated"] = sum(1 for r, _ in sm_m if Q.cell_key(r) in o_cells)
    ours["smoke: M slots supply>dac_remap"] = sum(1 for _, sl in sm_m if sl.endswith(" M supply>dac_remap"))
    ours["new conditions at 0.6 LSB"] = sum(1 for r in new if tg(r) == "0.6")
    ours["jobs of the main run (conditions, reference, reproduction)"] = len(rows) + 2 + len(rep)
    # S5q Record
    labels_q, new_ok = [], True
    for rq in S5Q_RUNS:
        dq = load(ROOT / rq / "decision_s5q.json")
        labels_q += list(dq["labels"].values())
        if "_each_" in rq:
            for e in dq["new_cells"]["1y|1"].values():
                new_ok = new_ok and e["Q2_at_most_0.25pp"]["at_most"] == e["conditions"]
    ours["S5q Record: every form, scenario and target passes"] = bool(labels_q) and all(
        v.startswith("PASS") for v in labels_q)
    ours["S5q Record: each, every new condition shown at most 0.25 pp"] = new_ok
    for k, v in PROTOCOL_FACTS.items():
        tf.exact("facts of the protocol", k, ours.get(k, "not counted"), v)
    return tf, ours


# ================================================================================================ main
class Args:
    """The options the S5q functions read."""

    def __init__(self, names, jobs, units, all_units):
        self.names, self.jobs, self.units, self.all_units = names, jobs, units, all_units


def main() -> int:
    ap = argparse.ArgumentParser(description="S5v independent check (R3v and R5v)")
    ap.add_argument("--run", required=True, help="results/S5v_each_<stamp>[_smoke]")
    ap.add_argument("--names", nargs="+", help="recompute exactly these cell jobs from the pools (blank- or "
                                               "comma-separated names)")
    ap.add_argument("--all-units", action="store_true", help="every unit (the stored error sums are then compared)")
    ap.add_argument("--jobs", type=int, default=0, help="at most N cell jobs are recomputed from the pools")
    ap.add_argument("--units", type=int, default=0, help="at most N units per job are recomputed from the pools")
    ap.add_argument("--out", help="file for the result (default <run>/independent_check.json)")
    a = ap.parse_args()
    t_start = time.time()
    run = Path(a.run)
    if not run.is_absolute():
        run = ROOT / run if (ROOT / run).is_dir() else Path.cwd() / run
    run = run.resolve()
    names = ",".join(n for tok in (a.names or []) for n in tok.split(",") if n.strip()) or None
    args = Args(names, a.jobs, a.units, a.all_units)
    run_label = rel_of(run)

    cfg = load(run / "config_used.json")
    info = load(run / "run_info_init.json")
    smoke = bool(info.get("smoke", run.name.endswith("_smoke")))
    form = str(info.get("form"))
    jobs = load(run / "jobs.json")["jobs"]
    notes = []
    plan = load(PLAN_V)
    if plan != cfg:
        notes.append(S5J.note("plan", "config_used.json of the run differs from experiments/S5v_config.json at "
                              f"{Q.differing_paths(cfg, plan)}; the check uses config_used.json", False))
    results, missing = {}, []
    for j in jobs:
        f = run / "jobs" / f"{j['name']}.json"
        if f.exists():
            results[j["name"]] = load(f)
        else:
            missing.append(j["name"])
    dec = load(run / "decision.json") if (run / "decision.json").exists() else None
    complete = not missing and dec is not None
    if missing:
        notes.append(S5J.note("run", f"{len(missing)} of {len(jobs)} jobs have no stored result: {missing[:10]}", False))

    # ------------------------------------------------------------------------------------------ R3v
    tally, D, summary, r1j, from_pools, absence = Q.r3q(args, cfg, smoke, jobs, results, dec, notes)
    part_b_notes = [n for n in notes if n.get("topic") in Q.PART_B_NOTE_TOPICS]
    notes = [n for n in notes if n.get("topic") not in Q.PART_B_NOTE_TOPICS]
    n_cmp = sum(e["compared"] for e in tally.q.values())
    n_pb = sum(e["compared"] for e in tally.part_b.q.values())
    ok3 = bool(tally.n_mismatched == 0 and complete and n_cmp > 0)

    # ------------------------------------------------------------------------------------------ R5v
    t5, res5, tv, resv = S5J.Tally(), None, S5J.Tally(), None
    q = "the run"
    t5.exact(q, "run_info_init.json/form is each", FORM, form)
    t5.exact(q, "folder name S5v_each_<stamp>[_smoke]", True, run.name.startswith(f"{EXPERIMENT}_{FORM}_"))
    if D is None:
        t5.exact("evaluation errors", "R5v", "no decision.json: the values of the check are not there", None)
    else:
        try:
            t5, res5 = Q.r5q(cfg, plan, info, form, smoke, jobs, results, D, dec, (r1j or {}).get("pass"),
                             (summary or {}).get("r2j_pass"), run, notes)
            t5.exact(q, "run_info_init.json/form is each", FORM, form)
            t5.exact(q, "folder name S5v_each_<stamp>[_smoke]", True, run.name.startswith(f"{EXPERIMENT}_{FORM}_"))
        except Exception as exc:  # noqa: BLE001  (a part that cannot be evaluated counts as a mismatch)
            t5.exact("evaluation errors", "R5v (the S5q part)", f"{type(exc).__name__}: {exc}", None)
        if res5 is not None:
            Q_TALLY_COUNTS.update({k: e["mismatched"] for k, e in t5.q.items()})
            try:
                resv = s5v_additions(tv, run, cfg, info, smoke, jobs, res5, notes)
            except Exception as exc:  # noqa: BLE001
                tv.exact("evaluation errors", "R5v (the S5v additions)", f"{type(exc).__name__}: {exc}", None)
    n5, nv = sum(e["compared"] for e in t5.q.values()), sum(e["compared"] for e in tv.q.values())
    ok5 = bool(t5.n_mismatched == 0 and tv.n_mismatched == 0 and n5 > 0 and nv > 0 and res5 is not None
               and res5["decision_s5q_present"] and resv is not None and resv["decision_s5v_present"] and complete)

    try:
        tf, facts = protocol_facts()
    except Exception as exc:  # noqa: BLE001
        tf, facts = S5J.Tally(), None
        tf.exact("evaluation errors", "facts", f"{type(exc).__name__}: {exc}", None)
    nf = sum(e["compared"] for e in tf.q.values())

    # the further runs of the check
    new_run = ext_run = None
    if res5 is not None:
        nn = res5["new_conditions_r3q"]["names"]
        new_run = {"names": nn, "option": (f"--names {','.join(nn)} --out {run_label}/independent_check_new.json"
                                           if nn else None)}
        en = res5["extended_r3q"]["names"]
        ext_run = {"per_scenario_target": res5["extended_r3q"]["per_scenario_target"], "names": en,
                   "option": (f"--names {','.join(en)} --all-units --out {run_label}/independent_check_extended.json"
                              if en else None),
                   "rule": "S5v protocol, Extended R3v (as the S5q check reads it: from my reading at one year, s = 1)"}

    n_findings = len(notes)
    readings = [{"kind": "reading", "topic": r["topic"], "note": f"{r['reading']} [{r['source']}]",
                 "result_depends_on_reading": r["decides"], "dev_runs": r["dev_run"]} for r in READINGS]
    readings_q = [{"kind": "reading of the S5q check", "topic": r["topic"], "note": f"{r['reading']} [{r['source']}]",
                   "result_depends_on_reading": r["decides"]} for r in Q.READINGS]
    readings_j = [{"kind": "reading of the S5j check", "topic": r["topic"], "note": f"{r['reading']} [{r['source']}]",
                   "result_depends_on_reading": r["decides"]} for r in S5J.READINGS]
    rules = [{"kind": "rule of the protocol", "topic": r["topic"], "note": f"{r['rule']} [{r['source']}]"}
             for r in PROTOCOL_RULES]
    res5_out = dict(res5 or {})
    for k in ("new_conditions_r3q", "extended_r3q", "computed_jobs_r3q"):
        res5_out.pop(k, None)
    mism = ([dict(m, check="R3v") for m in tally.mismatches] + [dict(m, check="R5v (S5q part)") for m in t5.mismatches]
            + [dict(m, check="R5v (S5v additions)") for m in tv.mismatches])
    out = {"check": "R3v and R5v", "experiment": EXPERIMENT, "form": form, "run": run_label, "smoke": smoke,
           "names": names, "all_units": bool(a.all_units), "date_jst": S5J.now_jst().isoformat(timespec="seconds"),
           "pass": bool(ok3 and ok5),
           "values_compared": {"R3v": n_cmp, "R5v (S5q part)": n5, "R5v (S5v additions)": nv,
                               "facts (not in R5v)": nf, "part_b_only_set_apart": n_pb},
           "values_mismatched": {"R3v": tally.n_mismatched, "R5v (S5q part)": t5.n_mismatched,
                                 "R5v (S5v additions)": tv.n_mismatched, "facts (not in R5v)": tf.n_mismatched},
           "mismatches": mism,
           "R3v": {"pass": ok3, "complete": complete, "values_compared": n_cmp, "values_mismatched": tally.n_mismatched,
                   "quantities": tally.q, "mismatches": tally.mismatches,
                   "part_b_only_set_apart": {
                       "values": n_pb, "mismatched": tally.part_b.n_mismatched,
                       "why": "these items exist only with Part B jobs (S5v protocol R3v: no Part B by design); the "
                              "unchanged S5j functions made the comparisons, which are counted here and not in R3v",
                       "quantities": tally.part_b.q, "mismatches": tally.part_b.mismatches, "notes": part_b_notes},
                   "absence_of_part_b": absence, "from_pools": from_pools, "from_counts": summary, "r1j": r1j},
           "R5v": {"pass": ok5,
                   "of_the_s5q_check": {"values_compared": n5, "values_mismatched": t5.n_mismatched,
                                        "quantities": t5.q, "mismatches": t5.mismatches, **res5_out},
                   "s5v_additions": {"values_compared": nv, "values_mismatched": tv.n_mismatched, "quantities": tv.q,
                                     "mismatches": tv.mismatches, **(resv or {})}},
           "further_runs": {"new_conditions": new_run, "extended_r3v": ext_run},
           "facts": {"in_R5v": False, "values_compared": nf, "values_mismatched": tf.n_mismatched, "ours": facts,
                     "protocol": PROTOCOL_FACTS, "mismatches": tf.mismatches},
           "imported_checks_sha256": {"experiments/S5q_independent/s5q_independent_check.py": Q.sha256_of(S5Q_CHECK),
                                      "experiments/S5j_independent/s5j_independent_check.py":
                                          Q.sha256_of(Q.S5J_CHECK)},
           "tolerances": {"S5j check": {"means": S5J.TOL_MEAN, "intervals": S5J.TOL_CI, "a_hat": S5J.TOL_AHAT,
                                        "counts_labels_flags": "exact"},
                          "R5v": {"numbers": Q.TOL, "counts_verdicts_labels_names": "exact"}},
           "notes": notes + rules + readings + readings_q + readings_j,
           "modules_imported": {m: m in sys.modules for m in FORBIDDEN},
           "seconds": round(time.time() - t_start, 1)}
    out_path = Path(a.out) if a.out else run / "independent_check.json"
    S5J.write_json(out_path, S5J._plain(out), indent=1)

    print(f"S5v independent check (R3v, R5v) of {run_label}{' (smoke)' if smoke else ''}")
    fp = from_pools
    print(f"  R3v, from the pools: {sum(1 for p in fp['jobs'] if p['part'] == 'ref')} ref jobs and "
          f"{fp['cell_jobs_recomputed']} of {fp['cell_jobs_in_run']} cell jobs ({fp['selection']}), units: "
          f"{fp['units_rule']}; classes {len(fp['classes_recomputed'])} of {len(fp['classes_in_run'])} "
          f"({fp['seconds']:.0f} s)")
    Q.print_tally(tally)
    print(f"  Part-B-only items of the S5j check, set apart: {n_pb} values")
    Q.print_mismatches(tally, "R3v")
    print("  R5v, the S5q part (against decision_s5q.json, the S5u records and the files):")
    Q.print_tally(t5)
    Q.print_mismatches(t5, "R5v")
    print("  R5v, the S5v additions (plans, s5v.json, decision_s5v.json):")
    Q.print_tally(tv)
    Q.print_mismatches(tv, "R5v")
    if resv is not None:
        g = resv["gate"]
        print(f"  gate of decision_s5v.json (ours): R1v {g['R1v']}, R2v {g['R2v']}, R4v {g['R4v']}, R6v "
              f"{g['R6v']['pass']} (every shared condition compared: {g['R6v']['b_holds_every_shared_condition']}), "
              f"complete {g['complete']['pass']}, readings {g['reading']['pass']}/{g['reading_s5o']['pass']}/"
              f"{g['reading_shared']['pass']}, new and shared cells {g['new_and_shared_cells']}, S5q gate "
              f"{g['of_the_s5q_code']}, pass {g['pass']}")
        lp = f"{Q.LABEL_POINT[0]}|{Q.LABEL_POINT[1]}"
        for k, e in resv["against_s5o"].items():
            tr = e["this_run"]
            print(f"    {k}: S5o {e['s5o']['verdict'] if e['s5o'] else None}, this run {tr['verdict']} "
                  f"(Q1 +-0.5 {tr['Q1_within_0.5pp']}, Q2 0.25 {tr['Q2_at_most_0.25pp']}); new "
                  f"{e['this_run_new']['conditions']} conditions, {e['this_run_new']['slots']} slots; above "
                  f"{[r['name'] for r in e['above_0.25pp']]}, different {[r['slot'] for r in e['different_0.5pp']]}")
        print(f"  labels (ours, written if the gate passes and not a smoke): {json.dumps(resv['labels'])}")
        print(f"  new cells at {lp}: " + "; ".join(f"{k} {v['conditions']} conditions, {v['slots']} slots"
                                                   for k, v in res5["new_cells"][lp].items()))
    if new_run is not None:
        print(f"  R3v on the conditions that S5o did not evaluate ({len(new_run['names'])}): {new_run['option']}")
        print(f"  extended R3v (after the main run), {len(ext_run['names'])} cell jobs: {ext_run['option']}")
    print(f"  facts of the protocol (not in R5v): {nf} compared, {tf.n_mismatched} differ")
    Q.print_mismatches(tf, "facts", 20)
    for nt in notes[:n_findings]:
        print(f"  note ({nt['topic']}): {nt['note']}")
    if not complete:
        print("  the run is not complete (jobs or decision.json missing): R3v cannot pass")
    print(f"  R3v: {n_cmp} values compared, {tally.n_mismatched} differ; Part-B-only items set apart: {n_pb}")
    print(f"  R5v: {n5} + {nv} values compared, {t5.n_mismatched} + {tv.n_mismatched} differ")
    print(f"R3v: {'PASS' if ok3 else 'FAIL'}; R5v: {'PASS' if ok5 else 'FAIL'} ({out['seconds']} s; written "
          f"{rel_of(out_path.resolve())})")
    return 0 if (ok3 and ok5) else 1


if __name__ == "__main__":
    raise SystemExit(main())
