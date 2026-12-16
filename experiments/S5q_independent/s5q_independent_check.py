"""S5q checks R3q and R5q: the flow of the S5j independent check on an S5q run, without its Part-B-only items and with
the absence of Part B; the S5p records of the run's form, the counts, verdicts, rows and labels of decision_s5q.json
at all six points, the reading of the new cells (new_cells), the same reading of the S5j decision, and the gate
entries R6q (both parts), complete, copies and reading_shared, recomputed from the files.

Written from experiments/S5q_protocol.md, experiments/S5q_config.json, experiments/S5o_protocol.md,
experiments/S5o_config.json, experiments/S5j_protocol.md, experiments/S5j_config.json, experiments/S5p_protocol.md,
the S5o independent check experiments/S5o_independent/s5o_independent_check.py (its code adapted here), the S5j
independent check experiments/S5j_independent/s5j_independent_check.py (imported, unchanged), the stored records of
the dev runs results/S5q_each_20261217_0108_smoke, results/S5q_life_20261217_0112_smoke (started with --reuse of the
first) and results/S5q_each_20261217_0106 (a main-kind dev run on 6 conditions, with narrowed source records), and of
the earlier dev smoke runs results/S5q_each_20261217_0050_smoke and results/S5q_life_20261217_0052_smoke, and the
inputs they name (results/S5p_each_20261216_1142 and results/S5p_life_20261216_1441: decision_s5p.json, state.json,
confirm_r<round>.json, pool records and the outputs of their checks; results/S5j_20261211_1528: decision.json and
jobs), without reading or importing experiments/S5j_system.py, experiments/S5o_relaxed_accuracy.py,
experiments/S5q_accuracy.py, experiments/S5i_poolsignoff.py, experiments/S5p_leakage.py, experiments/S5p_leak_model.py
or experiments/S5n_relaxed.py. The points the protocol leaves open are listed in READINGS and in the output.

    OMP_NUM_THREADS=1 python3 experiments/S5q_independent/s5q_independent_check.py --run results/S5q_<form>_<stamp>
        [--jobs N] [--units N] [--all-units] [--names NAME[,NAME...]] [--out FILE]

--jobs, --units and --all-units go to the S5j check (cell jobs and units recomputed from the pools); --names
recomputes exactly the named cell jobs (with the two reference jobs): on every condition that S5j did not evaluate
(output independent_check_new.json, via --out), for a run started with --reuse on the jobs that are not copies (output
independent_check_computed.json, via --out), and with --all-units for the extended R3q. The summary prints these
options ready to use.
Writes <run>/independent_check.json (or FILE) and prints a summary; exit code 0 if R3q and R5q pass. One process,
no circuit simulation, nothing else is written.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
S5J_CHECK = ROOT / "experiments" / "S5j_independent" / "s5j_independent_check.py"


def _load_s5j_check():
    """The S5j independent check as a module (its file is not changed)."""
    spec = importlib.util.spec_from_file_location("s5j_independent_check", S5J_CHECK)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


S5J = _load_s5j_check()

# What the protocol fixes; I compare the plan of the run with it.
FORMS = ("each", "life")
S5J_MAIN_RUN = "results/S5j_20261211_1528"       # the S5j main run: reproduction checks and the S5j reading
POINT_TIMES = ("t0", "1y")                       # Part A and the ideal cell: t0 and one year
POINT_NOISE = ("unif", "0.25", "1")              # uniform drift, s = 0.25 and s = 1
LABEL_POINT = ("1y", "1")                        # the labels use one year with s = 1
Q1_MARGINS = (0.5, 0.25)                         # pp; +-0.5 pp decides, +-0.25 pp is reported
Q2_THRESHOLDS = (0.25, 0.1)                      # pp; 0.25 pp decides, 0.1 pp is reported
POINT_PP = 0.25                                  # pp; "the point estimates within 0.25 pp"
R6Q_KAPPA = (0, 1)                               # R6q (b): kappa 0 (the ideal cell) and 1 (the cell)
# R6q (b): "the same binding pair, read law, node, encoding top, instances, replicas and pool hashes", besides the
# fields that make the name of a condition (scenario, cell, error column, limit)
R6Q_SAME = ("scenario", "ks", "col", "L", "pair", "read", "node", "top", "n", "replicas", "sha_p", "sha_r")
TOL = 1e-9
FORBIDDEN = ("S5j_system", "S5o_relaxed_accuracy", "S5q_accuracy", "S5i_poolsignoff", "S5p_leakage",
             "S5p_leak_model", "S5n_relaxed")

# Facts of the protocol (Why, What is done, R6q, Known before the freeze) that can be counted from the S5p records of
# both forms and the S5j jobs. They are checked and reported apart; they do not enter R5q (see READINGS).
PROTOCOL_FACTS = {
    "each": {"conditions": 144, "U slots": 79, "M slots": 65, "conditions evaluated by S5j": 94,
             "conditions not evaluated by S5j": 50, "of them M": 50, "of them with the nonlinear read": 44,
             "conditions binding at one year": 144, "M slots supply>dac_remap": 11,
             "budget over L, min/median/max (2 digits)": [0.71, 0.95, 1.0],
             "largest share of instance-levels beyond 0.5 LSB at the binding point (3 digits)": 0.125},
    "life": {"conditions": 164, "U slots": 79, "M slots": 85, "conditions evaluated by S5j": 108,
             "conditions not evaluated by S5j": 56, "of them M": 56, "of them with the nonlinear read": 44,
             "conditions binding at one year": 164, "M slots supply>dac_remap": 31,
             "budget over L, min/median/max (2 digits)": [0.69, 0.95, 1.0],
             "largest share of instance-levels beyond 0.5 LSB at the binding point (3 digits)": 0.125},
    "both forms": {"conditions in both forms": 139},
}

# Items of the S5j check that exist only with Part B jobs: the names under which it compares them (with the suffixes
# ' (intervals)' and ' (flags and strings)' of its tree comparison), and the sections whose evaluation errors belong
# to them.
PART_B_QUANTITIES = ("maps", "parts", "equivalent times", "pooled maps", "error-scale check")
PART_B_SECTIONS = ("maps", "pooled maps", "error-scale check")
PART_B_NOTE_TOPICS = ("equivalent time", "pooled maps", "error-scale check")

# Rules that the S5q protocol fixes (sections What is done and Checks; the criteria are those of S5o) and that this
# check applies as written; "dev_run" says what the dev smoke runs (each 20261217_0050, life 20261217_0052) show.
PROTOCOL_RULES = [
    {"topic": "gate",
     "rule": "the labels of a run are written only if R1q, R2q, R4q and R6q pass, the run is complete, the copies "
             "are intact and the readings agree: pass = R1q and R2q and R4q and R6q and complete and copies and "
             "reading and reading_s5j",
     "source": "S5q protocol, Checks", "dev_run": "all pass in both forms"},
    {"topic": "R6q",
     "rule": "(a) the reference jobs equal the S5j reference jobs at every common time and PCM setting (counts and "
             "a_hat of every unit), the two reproduction jobs equal the stored S5j jobs in every field but the run "
             "time; (b) every condition of the run with the name of an S5j condition job is that condition, and its "
             "counts of correct and changed predictions, a_hat, n_test and c_ref equal those of the S5j job for "
             "every common unit at every common time, PCM setting and kappa; pass = (a) and (b)",
     "source": "S5q protocol R6q", "dev_run": "(a) 288 values and 27 and 28 fields; (b) 10 conditions and 1360 "
                                             "values (each), 12 and 1632 (life)"},
    {"topic": "copies",
     "rule": "every copied result file equals its source file and the hash recorded at init; a copy is taken for a "
             "job whose plan entry equals an entry of the source run in every field but the output path, matched "
             "per list (jobs, reproduction jobs); the source run has the same code and plan hashes and its gate "
             "passed",
     "source": "S5q protocol (Copies between the forms; Checks, Copies)", "dev_run": "life: 17 copies, intact"},
    {"topic": "computed jobs of a run with --reuse",
     "rule": "the check runs a second time on exactly the cell jobs that are not copies, with the two reference "
             "jobs (--names, output independent_check_computed.json); the option is written to the output",
     "source": "S5q protocol R3q", "dev_run": "life: 4 cell jobs"},
    {"topic": "readings",
     "rule": "the reading per scenario and target uses the same means and intervals as decision.json (this run) "
             "and as the S5j decision",
     "source": "S5q protocol, Checks (Readings)", "dev_run": "26 (life) and 22 (each), 266 of S5j, deviation 0"},
    {"topic": "smoke run",
     "rule": "a smoke run holds only the conditions of its groups; only the totals are checked and its verdicts are "
             "not read (they are compared as stored values, not used)",
     "source": "S5q protocol, Checks (Complete)", "dev_run": "complete passes"},
    {"topic": "forest rms at every point",
     "rule": "e_forest_lsb, and e_forest_lsb over L, is the one-year value under unif at all six points (the rule "
             "of S5o, whose criteria and reporting S5q takes over)",
     "source": "S5o protocol, Reported; S5q protocol, What is done", "dev_run": "agrees"},
    {"topic": "ties in the largest dataset value",
     "rule": "within a condition the first dataset in the order of E4; across conditions the larger (value, "
             "dataset, condition name) (the rule of S5o)",
     "source": "S5o protocol, Reported", "dev_run": "agrees"},
    {"topic": "jobs of the extended R3q",
     "rule": "every condition above 0.25 pp and the U and M conditions of every slot different at +-0.5 pp; where "
             "a scenario and target passes, its condition with the highest lower interval end of the added loss "
             "and the U and M conditions of its slot whose interval comes nearest to the margin, min(0.5 pp - "
             "upper end, lower end + 0.5 pp) smallest. Written to the output as a --names option, from our reading "
             "at one year with s = 1. A tie (our rule, not the protocol's) goes to the first condition in the order "
             "of the last S5p round and to the first slot in alphabetical order",
     "source": "S5q protocol, Checks (Extended R3q)", "dev_run": "listed, not run (smoke)"},
]

# Points that the S5q, S5o and S5j protocols do not fix. "dev_run" says what the dev smoke runs say about each.
READINGS = [
    {"topic": "Part-B-only items of the S5j check",
     "reading": "the quantities 'maps', 'parts', 'equivalent times', 'pooled maps' and 'error-scale check' (with "
                "their intervals and strings) and the evaluation errors of the sections that derive them; the "
                "unchanged S5j functions still run, their comparisons are counted apart and do not enter R3q. Kept "
                "in R3q: the Q3j label and its point-estimate count (stored without Part B as '0 of 0'), and the "
                "pool comparisons of parts and level means, which exist for Part B jobs only and are empty here",
     "source": "S5q protocol R3q (as R3o)", "decides": True,
     "dev_run": "the differences of the unchanged S5j check are all in these items; no other item differs"},
    {"topic": "absence of Part B",
     "reading": "decision.json holds maps = [], pooled = {} and error_scale_check = []; every job of jobs.json is a "
                "ref or Part A job and neither it nor its result has a parts grid; config_used.json part_b has no "
                "groups and no extra cell. The reproduction jobs (repro.json) are not jobs of this plan and are "
                "checked under R6q (a) only",
     "source": "S5q protocol R3q and the layout of the S5j plan kept by config_used.json", "decides": True,
     "dev_run": "all hold"},
    {"topic": "coverage of the grid",
     "reading": "every job's grid equals the plan (cell jobs: part_a; reference jobs: reference); from the pools, "
                "every (time, PCM setting) of the grid of each recomputed job is recomputed for each of its "
                "recomputed units",
     "source": "S5q protocol R3q ('at every time and PCM setting of the grid')", "decides": False,
     "dev_run": "both reference jobs and every cell job at t0 and one year, unif, 0.25 and 1"},
    {"topic": "--names",
     "reading": "exactly the named cell jobs are recomputed from the pools, always with the two reference jobs (the "
                "protocol names them); a name that is not a cell job of the run is a mismatch. A name is looked up "
                "in jobs.json only: a reproduction job that has the name of a condition job is not recomputed by "
                "name (it is checked under R6q (a))",
     "source": "S5q protocol R3q", "decides": False,
     "dev_run": "life with the 4 computed jobs: passes"},
    {"topic": "form",
     "reading": "the form of the run is run_info_init.json/form; it must be one of each and life, name the run "
                "folder (S5q_<form>_...), equal R4q/form, R4q/form_of_source, decision_s5q.json/form, the form of "
                "decision_s5p.json and of run_info_init.json of the source run; the source run is "
                "config_used.json/source_runs[form] and run_info_init.json/source_run is its folder name; the totals "
                "are expected_totals[form]",
     "source": "S5q protocol (One run per form; R4q, R5q) and the stored layout", "decides": True,
     "dev_run": "all agree in both forms"},
    {"topic": "target of a slot and of a condition",
     "reading": "the last '|' field of the group label (first token of the slot string), as written; key "
                "'<scenario>|<target>'. A condition counts in every target its slots carry",
     "source": "S5q protocol (per scenario and target) and the keys of decision_s5q.json", "decides": True,
     "dev_run": "no row of the last S5p round of either form carries slots of two targets"},
    {"topic": "S5p records",
     "reading": "chosen slots: '<group> U <node>' and '<group> M <u>><n>' with status 'chosen' in "
                "decision_s5p.json selection_statuses; last round: the last entry of pool_signoff.history, file "
                "confirm_r<round>.json; a condition is (scenario, ks, col, L within 1e-9, pair), its slots and read "
                "law must agree with the job, its node is the second field of ks, its encoding top the digits after "
                "'e' in col, its instances n_instances of the S5p config_used.json; the M slot '<group> M <u>><n>' "
                "of a scenario replaces the U of the row that holds '<group> U <u>' in the same scenario; totals "
                "per scenario and target: [rows with a slot of the target, chosen M slots with that U]; "
                "run_info_init.json/source_state equals state.json of the source run",
     "source": "S5q protocol (R5q, Complete, Q1q: 'the U at node u that it replaces'; slot type u>n)",
     "decides": True,
     "dev_run": "144 and 164 chosen slots held once by the 144 and 164 rows; 65 and 85 M slots paired; totals equal "
                "expected_totals"},
    {"topic": "pools of the jobs",
     "reading": "for every cell job, each of its two pool files is a pool of the last S5p round that passed its "
                "check (confirm_r<round>.json/pools), has a record <pool>.json next to it whose sha256 equals the "
                "job's hash and the SHA-256 of the file and whose n equals the job's instances. Checked for every "
                "job, not only the recomputed ones",
     "source": "S5q protocol R4q ('every pool passed its check and its SHA-256 equals the hash in its pool record')",
     "decides": True, "dev_run": "all hold"},
    {"topic": "smoke subset",
     "reading": "the rows of the last round with at least one slot in a group of smoke.groups, and the chosen slots "
                "of those groups; a run is a smoke run if run_info_init.json says so, which must agree with the "
                "suffix '_smoke' of the folder and with the units of every job (smoke: datasets x split seeds x "
                "device seeds of the smoke plan; main: 5 datasets x 10 splits x 6 seeds = 300)",
     "source": "S5q protocol (Smoke)", "decides": True,
     "dev_run": "each 15 conditions, life 17 conditions; 8 units"},
    {"topic": "values at the six points",
     "reading": "the per-condition and per-slot functions of the S5j check (its Decision.condition and "
                "Decision.slots, unchanged) with the time switched to t0 or one year, read at unif, 0.25 and 1; at "
                "one year these are the values the S5j check compares with decision.json",
     "source": "S5q protocol (What is done)", "decides": True, "dev_run": "all values at the six points agree"},
    {"topic": "verdicts",
     "reading": "the functions of the S5j check: equal if the interval lies within +-margin (ends included), "
                "different if it lies entirely beyond +-margin, else open; at_most if the upper end is at or below "
                "the threshold, above if the lower end is above it, else open",
     "source": "S5q, S5o and S5j protocols (Criteria) and the S5j check", "decides": True,
     "dev_run": "not decided: no interval end on a margin or threshold (counted in the output)"},
    {"topic": "point estimates within 0.25 pp",
     "reading": "the number of conditions whose mean added loss at the point is at most 0.25 pp (one-sided, as "
                "q2_point of S5j and as the S5o check)",
     "source": "S5o protocol (Reported) and the keys of decision_s5q.json", "decides": True,
     "dev_run": "agrees in both forms"},
    {"topic": "summaries per scenario and target",
     "reading": "n, min, median (numpy), max of the per-condition means (added loss, all, U and M; without the tie "
                "dataset; e_forest_lsb; e_forest_lsb over the condition's own L) and of the per-slot means of M - U; "
                "values that are not defined are left out; an empty set gives n = 0 and nulls",
     "source": "S5o protocol (Reported) and the keys of decision_s5q.json", "decides": True,
     "dev_run": "agrees in both forms"},
    {"topic": "rows and the failing lists",
     "reading": "condition_rows and slot_rows hold every condition and slot of the scenario and target; 'above' the "
                "conditions above 0.25 pp, 'different' the slots different at +-0.5 pp with direction 'M higher "
                "loss' (mean M - U > 0) or 'M lower loss'; compared as sets keyed by condition name or slot. "
                "groups_have_advantage: one flag per slot of the condition; group_has_advantage: the flag of the "
                "slot's group; null for the S5j reading",
     "source": "S5q protocol (Criteria: 'listed with the direction of the difference, the interval, and whether "
               "their group counts among the groups with advantage'); field names of the stored file",
     "decides": True, "dev_run": "all rows and lists agree"},
    {"topic": "groups with advantage",
     "reading": "a group has advantage unless its group label is a key of decision_s5p.json part_b.s5p."
                "by_scenario_target[<scenario>|<target>].without_advantage; checked against advantage_groups = "
                "groups - listed groups",
     "source": "S5q protocol (Criteria) and decision_s5p.json", "decides": True,
     "dev_run": "each C|0.2 lists W15|linear|0.2 (a smoke group: flags false) and three more; life lists none"},
    {"topic": "label strings",
     "reading": "'S5q|<form>|<scenario>|<target>': '<PASS|FAIL>: Q1 different <d> of <n> slots (equal <e>, open "
                "<o>; at +-0.25 pp equal <e2>), Q2 above <a> of <m> conditions (at most <am>, open <o2>)' at one "
                "year with s = 1; the point entries carry source 'S5q <form>' (S5j reading: 'S5j'); the format is "
                "taken from the stored strings, the numbers and the verdict are ours",
     "source": "stored labels_if_gate_passed of the dev runs", "decides": True, "dev_run": "4 labels agree per form"},
    {"topic": "verdict and completeness",
     "reading": "a verdict is computed for every scenario and target with values and compared with the stored one; "
                "whether all conditions and slots of the S5p records have an outcome is checked in 'complete' "
                "(main run: counts equal the totals)",
     "source": "S5q protocol (Complete)", "decides": False, "dev_run": "smoke: verdicts on the subset (not read)"},
    {"topic": "R6q (a)",
     "reading": "the R6o entry of the S5o check, unchanged, stored as R6q/s5o_form: reference jobs matched by unit "
                "(dataset, split, seed), common times and settings by label; per unit and common point correct and "
                "changed at kappa 0 and a_hat, compared exactly; 'differ' holds '<dataset>|<split>|<seed>|<time>|"
                "<setting>|<field>'. Reproduction jobs: every top-level field of both records but elapsed_s, "
                "compared as JSON text; the job specifications of repro.json equal those of the S5j jobs.json but "
                "'out'",
     "source": "S5q protocol R6q (a) ('R6o of S5o') and config reproduction.rule", "decides": True,
     "dev_run": "288 values of the reference jobs, 27 and 28 fields"},
    {"topic": "R6q (b)",
     "reading": "the S5j condition jobs are the jobs of the S5j jobs.json with part A or B (171); a condition of "
                "this run (jobs.json, not repro.json) is compared if its name is one of them. 'Same condition': the "
                "fields scenario, ks, col, L (within 1e-9), pair, read, node, top, n, replicas, sha_p and sha_r are "
                "equal; else its name goes to other_condition and its values are not compared. Values: per common "
                "unit (matched by dataset, split, seed) n_test and c_ref once, and at every common time and PCM "
                "setting (by label) a_hat and, at every common kappa (by value), correct and changed. 'conditions' "
                "counts the name matches (other_condition included); 'differ' holds '<name>|<dataset>|<split>|"
                "<seed>|<time>|<setting>|<kappa or ->|<field>' (the stored format of a non-empty list is not known: "
                "a run with differences fails either way); pass if nothing differs, other_condition is empty and at "
                "least one condition was compared",
     "source": "S5q protocol R6q (b) and config reproduction.rule", "decides": True,
     "dev_run": "each 10 conditions and 1360 values, life 12 and 1632 (17 values per unit: 2 + 3 x (1 + 2 x 2))"},
    {"topic": "R6q (b) against the S5p records",
     "reading": "the conditions compared under (b) must be exactly the rows of the S5p records of this run (the "
                "smoke subset in a smoke run) whose condition (scenario, ks, col, L) is an S5j condition job; this "
                "ties the count (94 each, 108 life in a main run) to the S5p records, not to the job list",
     "source": "S5q protocol R6q ('94 conditions of each and 108 of life')", "decides": True,
     "dev_run": "10 (each) and 12 (life) rows of the smoke groups"},
    {"topic": "copies",
     "reading": "stored layout: without --reuse {copies: 0, pass: true}; with it {copies, from = reuse.run, changed, "
                "pass}. 'changed' lists the output paths (keys of reuse.copies) whose file is missing or whose "
                "SHA-256, or that of its source file, differs from the recorded hash; pass if it is empty. Apart "
                "(in R5q, not in the stored entry): each copy is a file of this run that is the output of a job of "
                "jobs.json or repro.json, and its source is the output of an entry of the same list of the source "
                "run that equals the job in every field but 'out'; the jobs with such an entry are exactly the "
                "copies; the source run is an S5q run whose gate passed, whose code and plan hashes "
                "(run_info_init.json/sha256) equal those of this run",
     "source": "S5q protocol (Copies between the forms; Checks, Copies) and the stored layout", "decides": True,
     "dev_run": "life: 17 copies (13 cell jobs, 2 reference jobs, 2 reproduction jobs), intact; each: none"},
    {"topic": "complete",
     "reading": "pass if every job of jobs.json and of repro.json has a result, the totals of the S5p records equal "
                "expected_totals[form], and (main run) the conditions and slots with an outcome per scenario and "
                "target equal the totals; per_scenario_target holds [conditions with an outcome, slots with an "
                "outcome, total conditions, total M slots]",
     "source": "S5q protocol (Complete) and the stored layout", "decides": True,
     "dev_run": "smoke: pass in both forms"},
    {"topic": "gate entries",
     "reading": "R1q and R2q are R1j and R2j of the S5j check; R4q is the init record, whose counts, form, source "
                "checks and key comparisons are compared with the S5p files and the plans. 'reading' and "
                "'reading_s5j': compared = the number of distinct conditions and slots in our reading at one year; "
                "max_dev_pp = the largest deviation of the added loss and of M - U (means and interval ends) in our "
                "rows at one year (unif, 0.25 and 1) from decision.json of this run, resp. from the S5j decision; a "
                "row without its record there, or a record there without its row, makes the deviation infinite; "
                "pass if max_dev_pp <= 1e-9. Labels are {} in a smoke run, equal to labels_if_gate_passed in a main "
                "run whose gate passes, else {}",
     "source": "S5q protocol, Checks (Readings); the count and the tolerance are ours (as in the S5o check)",
     "decides": True, "dev_run": "agree in both forms"},
    {"topic": "S5j same reading",
     "reading": "from the stored conditions (171, Part A and B) and slots (95) of the S5j main decision.json at one "
                "year, unif, 0.25 and 1, with the functions used for S5q; its stored verdicts (q2 at the 0.1 pp of "
                "its plan, slot verdicts at s = 1 at both margins) are compared with ours",
     "source": "S5q protocol (R5q, Reported)", "decides": True, "dev_run": "agrees"},
    {"topic": "new cells",
     "reading": "new_cells[<time>|<setting>][<scenario>|<target>] from our point entry of the same key: the condition "
                "rows whose name is not the name of an S5j job with part A or B (S5j jobs.json), and the slot rows "
                "whose M condition (the job of the M row that the S5p pairing gives) is one of them; counts of Q2 at "
                "0.25 and 0.1 pp and of Q1 at +-0.5 and +-0.25 pp; summaries n/min/median/max as for the points, "
                "{'n': 0} when empty; sorted names, slots as '<scenario> <slot>'. Compared both ways with the stored "
                "section. The names must equal the rows of the S5p records of this run whose (scenario, ks, col, L) "
                "no S5j condition job holds",
     "source": "plan checks.new_cells; S5q protocol (Reported: 'the conditions that S5j did not evaluate')",
     "decides": True, "dev_run": "each 0108 smoke: 5 conditions; life 0112 smoke: 5; all values agree"},
    {"topic": "reading_shared",
     "reading": "main run: at one year with unif, 0.25 and 1, every condition row of our reading of this run whose "
                "name is a condition row of our same reading of the S5j run, compared by mean and interval of the "
                "added loss; every slot row with the same (scenario, slot) and the same U and M cells there, by mean "
                "and interval of M - U; rows of several targets count once per setting; conditions and slots count "
                "these comparisons over the three settings, compared = their sum; max_dev_pp is the largest "
                "deviation (null if nothing is compared); pass if at least one condition is compared and the "
                "largest deviation is exactly 0 (as the plan says of decide). Smoke: {compared: 0, max_dev_pp: "
                "null, pass: true, note}; the note must be a non-empty string, its text is not compared",
     "source": "plan checks.readings and the stored layout", "decides": True,
     "dev_run": "smoke: the not-compared form; main-kind dev run 0106: see the output"},
    {"topic": "runs of R3q",
     "reading": "the seeded sample (default); --names on every condition job whose name is not the name of an S5j "
                "condition job (output independent_check_new.json); with --reuse, --names on every cell job whose "
                "output is not a key of reuse.copies (output independent_check_computed.json). Both name lists and "
                "options are written to the output; an empty list gives no option",
     "source": "plan checks.R3q", "decides": False, "dev_run": "each 0108: 5 new; life 0112: 5 new, 4 computed"},
    {"topic": "facts of the protocol",
     "reading": "the counts of the S5q protocol (Why, What is done, R6q, Known before the freeze) that follow from "
                "the S5p records of both forms and the S5j jobs are recomputed and listed under 'facts'; they are "
                "statements about the inputs, not about the run, and do not enter R5q",
     "source": "S5q protocol", "decides": False, "dev_run": "all agree"},
    {"topic": "plan against the protocol",
     "reading": "the thresholds, the six points, the label point and the grids are taken from the protocol and "
                "compared with config_used.json; the keys of same_as_s5j and same_as_s5o are compared with "
                "experiments/S5j_config.json and experiments/S5o_config.json (dotted keys) and with R4q/keys_as_*",
     "source": "S5q protocol (What is done, Criteria, R4q)", "decides": True, "dev_run": "they agree"},
]


# ================================================================================================ R3q
class SplitTally(S5J.Tally):
    """The tally of the S5j check with the Part-B-only items set apart. I route every comparison of a Part-B-only
    quantity, and every evaluation error of a section that derives one, to self.part_b: the unchanged S5j
    functions make these comparisons, I count them there, and they do not enter R3q."""

    def __init__(self):
        super().__init__()
        self.part_b = S5J.Tally()

    @staticmethod
    def part_b_only(name: str, where: str) -> bool:
        if name == "evaluation errors":
            return where in PART_B_SECTIONS
        for suffix in (" (intervals)", " (flags and strings)"):
            if name.endswith(suffix):
                name = name[:-len(suffix)]
        return name in PART_B_QUANTITIES

    def exact(self, name, where, ours, stored):
        if self.part_b_only(name, where):
            return self.part_b.exact(name, where, ours, stored)
        return super().exact(name, where, ours, stored)

    def counts(self, name, where, ours, stored):
        if self.part_b_only(name, where):
            return self.part_b.counts(name, where, ours, stored)
        return super().counts(name, where, ours, stored)

    def close(self, name, where, ours, stored, tol):
        if self.part_b_only(name, where):
            return self.part_b.close(name, where, ours, stored, tol)
        return super().close(name, where, ours, stored, tol)

    def tree(self, name, where, ours, stored, tol=S5J.TOL_MEAN):
        if self.part_b_only(name, where):
            return self.part_b.tree(name, where, ours, stored, tol)
        return super().tree(name, where, ours, stored, tol)


class KeptDecision(S5J.Decision):
    """The statistics of the S5j check, keeping the per-condition and per-slot values it compares with
    decision.json; R5q starts from these."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.kept_conditions = {}
        self.kept_slots = None

    def condition(self, s):
        out = super().condition(s)
        self.kept_conditions[s.name] = out
        return out

    def slots(self):
        out = super().slots()
        self.kept_slots = out
        return out


def absence_of_part_b(tally: S5J.Tally, cfg: dict, jobs: list, results: dict, dec) -> dict:
    """I check that the run holds no Part B: no Part B job, no parts grid, no Part B cell in the plan, and in
    decision.json no map, no pooled map and no error-scale check."""
    q = "absence of Part B"
    for key, empty in (("maps", []), ("pooled", {}), ("error_scale_check", [])):
        stored = dec.get(key, "key missing") if dec is not None else "no decision.json"
        tally.exact(q, f"decision.json/{key} is empty", empty, stored)
    pb = cfg.get("part_b", {})
    tally.exact(q, "config_used.json/part_b/groups is empty", [], pb.get("groups", "key missing"))
    tally.exact(q, "config_used.json/part_b has no extra cell", False, "extra" in pb)
    parts = Counter(j["part"] for j in jobs)
    for j in jobs:
        tally.exact(q, f"jobs.json/{j['name']}: part is ref or A", True, j["part"] in ("ref", "A"))
        tally.exact(q, f"jobs.json/{j['name']}: no parts grid", False, "components" in j.get("grid", {}))
        res = results.get(j["name"])
        if res is not None:
            tally.exact(q, f"jobs/{j['name']}.json: no parts grid or parts counts", False,
                        "components" in res.get("grid", {}) or "components" in res)
    return {"jobs_by_part": dict(parts), "part_b_jobs": parts.get("B", 0),
            "maps": len(dec.get("maps") or []) if dec else None,
            "pooled": len(dec.get("pooled") or {}) if dec else None,
            "error_scale_check": len(dec.get("error_scale_check") or []) if dec else None}


def grid_of_plan(tally: S5J.Tally, cfg: dict, jobs: list) -> None:
    """I check that the grid of every job is the grid of the plan."""
    q = "grid of the plan"
    pa, ref = cfg.get("part_a", {}), cfg.get("reference", {})
    want_a = {"times": pa.get("times"), "noise": pa.get("noise"), "kappa": pa.get("kappa")}
    want_r = {"times": ref.get("times"), "noise": ref.get("noise")}
    for j in jobs:
        tally.exact(q, f"jobs.json/{j['name']}/grid", want_r if j["part"] == "ref" else want_a, j.get("grid"))


def r3q(args, cfg: dict, smoke: bool, jobs: list, results: dict, dec, notes: list):
    """The flow of the S5j check (its main(), parts 1 to 3) with the Part-B-only items set apart, then the absence
    of Part B. Returns the tally, the decision object and the summaries."""
    tally = SplitTally()
    env = S5J.Env(cfg)
    have = [j for j in jobs if j["name"] in results]
    if args.names:
        cells = {j["name"]: j for j in have if j["part"] in ("A", "B")}
        names = list(dict.fromkeys(n.strip() for n in args.names.split(",") if n.strip()))
        for n in names:
            tally.exact("named jobs", f"{n}: a cell job of the run with a result", True, n in cells)
        chosen = [cells[n] for n in names if n in cells]
    else:
        chosen = S5J.choose_jobs(have, smoke, args.jobs)
    refs = [j for j in jobs if j["part"] == "ref" and j["name"] in results]
    part1, tie_reading = [], {}
    t1 = time.time()

    def one_job(j: dict) -> None:
        t_j = time.time()
        res = results[j["name"]]
        sel = S5J.pick_units(res["units"], args.units, args.all_units)
        units = [tuple(res["units"][i]) for i in sel]
        rec = {"job": j["name"], "part": j["part"]}
        if j["part"] == "ref":
            ours = S5J.compute_ref_job(env, j, units)
        else:
            times = list(j["grid"]["times"])
            if j["part"] == "B" and not smoke:            # as the S5j check without --all-times
                times = [cfg["time_label_ref"]]
            rec.update({"node": j["node"], "read": j["read"], "top": j["top"], "times": times})
            ours = S5J.compute_cell_job(env, j, units, times)
        S5J.compare_job(tally, j, ours, res, sel, tie_reading)
        # I check that every (time, PCM setting) of the grid was recomputed for every recomputed unit
        g = j["grid"]
        want = [[tl, nz] for tl in g["times"] for nz in g["noise"]]
        got = [[tl, nz] for ti, tl in enumerate(g["times"]) for ni, nz in enumerate(g["noise"])
               if all(ours["correct"][k][ti] is not None and len(ours["correct"][k][ti]) > ni
                      for k in range(len(sel)))]
        tally.exact("coverage of the grid", f"{j['name']}: (time, PCM setting) recomputed from the pools", got, want)
        rec.update({"units": len(sel), "points": len(got), "evaluations": ours["evaluations"],
                    "seconds": round(time.time() - t_j, 1)})
        part1.append(rec)
        print(f"  {j['name']}: part {j['part']}, {len(sel)} units, {len(got)} points, {ours['evaluations']} "
              f"evaluations ({rec['seconds']} s)", flush=True)

    for j in refs + chosen:
        S5J.guarded(tally, f"job {j['name']}", lambda j=j: one_job(j))
    if tally.zero_differs:
        notes.append(S5J.note("error sums", f"{len(tally.zero_differs)} stored sums of squares are exactly zero where "
                              f"ours are not, or the reverse (both below the tolerance): {tally.zero_differs[:5]}",
                              False))
    if tie_reading:
        fits = [rd for rd, rows in tie_reading.items() if all(r[1] for r in rows)]
        use = fits[0] if fits else "analog bounds"
        for where, _, v, st in tie_reading[use]:
            tally.close("tie shares", f"{where}/pairs", v["pairs"], st["pairs"], S5J.TOL_MEAN)
            tally.close("tie shares", f"{where}/inputs", v["inputs"], st["inputs"], S5J.TOL_MEAN)
        notes.append(S5J.note("tie shares", f"readings that reproduce every stored share of the recomputed forests: "
                              f"{fits if fits else 'none'}; compared with '{use}'", len(fits) != len(tie_reading)))
    seconds_pools = time.time() - t1

    def class_name(j: dict) -> str:
        return f"read {'linear' if j['read'] is None else list(j['read'])}, {j['node']}, top level {j['top']}"

    from_pools = {"jobs": part1, "cell_jobs_recomputed": sum(1 for p in part1 if p["part"] != "ref"),
                  "cell_jobs_in_run": sum(1 for j in jobs if j["part"] != "ref"),
                  "classes_recomputed": sorted({class_name(p) for p in part1 if p["part"] != "ref"}),
                  "classes_in_run": sorted({class_name(j) for j in jobs if j["part"] != "ref"}),
                  "selection": "named" if args.names else ("all (smoke)" if smoke and not args.jobs else "sample"),
                  "units_rule": "all" if args.all_units else "split seed 0, device seeds 0 and 1"
                                + (f", first {args.units}" if args.units else ""),
                  "error_sums_compared": bool(args.all_units), "limited_by_options": bool(args.jobs or args.units),
                  "seconds": round(seconds_pools, 1)}

    D, summary, r1j = None, None, None
    if dec is not None:
        D = KeptDecision(cfg, env.cfg4, smoke, jobs, results, notes)
        summary = S5J.compare_decision(dec, D, tally, notes)
        r1j = S5J.guarded(tally, "R1j records", lambda: S5J.check_r1j(dec, jobs, results, tally, notes, cfg, smoke),
                          {"pass": None})
        gate_pass = bool(r1j["pass"] and summary["r2j_pass"])
        tally.exact("gate", "gate/pass", gate_pass, dec["gate"]["pass"])
        if gate_pass:
            tally.tree("labels", "labels", summary["labels"] or {}, dec["labels"])
        else:
            notes.append(S5J.note("labels", "the gate does not pass by our numbers: 'labels' of decision.json was not "
                                  f"compared (stored: {json.dumps(dec.get('labels'))[:200]})", False))
    else:
        notes.append(S5J.note("run", "no decision.json: only the counts from the pools were compared", False))
    absence = absence_of_part_b(tally, cfg, jobs, results, dec)
    grid_of_plan(tally, cfg, jobs)
    for name in FORBIDDEN:
        tally.exact("independence", f"{name} not imported", False, name in sys.modules)
    return tally, D, summary, r1j, from_pools, absence


# ================================================================================================ R5q: S5p records
def target_of(slot: str) -> str:
    """Target of a slot: the last '|' field of its group label (first token), as written."""
    return slot.split(" ")[0].split("|")[-1]


def group_of(slot: str) -> str:
    return slot.split(" ")[0]


def family_of(slot: str) -> str:
    return slot.split(" ")[1]


def cond_key(r: dict) -> tuple:
    return (r["scenario"], r["ks"], r["col"], round(float(r["L"]), 9), r["pair"])


def cell_key(r: dict) -> tuple:
    """The fields of the name of a condition: scenario, cell, error column, limit."""
    return (r["scenario"], r["ks"], r["col"], round(float(r["L"]), 9))


def load(path: Path):
    return json.loads(path.read_text())


def same_json(a, b) -> bool:
    """Equality of two JSON values as text (a NaN equals a NaN)."""
    return json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def dotted(d: dict, key: str):
    """d['a']['b'] for the key 'a.b'; a missing key gives the string 'missing'."""
    for part in key.split("."):
        if not isinstance(d, dict) or part not in d:
            return "missing"
        d = d[part]
    return d


_SHA = {}


def sha256_of(path: Path) -> str:
    """SHA-256 of a file, once per path in this process."""
    key = str(path)
    if key not in _SHA:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for blk in iter(lambda: f.read(1 << 20), b""):
                h.update(blk)
        _SHA[key] = h.hexdigest()
    return _SHA[key]


def source_of(cfg: dict, plan: dict, form: str) -> Path:
    return ROOT / ((cfg.get("source_runs") or plan.get("source_runs", {})).get(form) or "missing")


def s5p_records(t: S5J.Tally, cfg: dict, plan: dict, info: dict, form: str, smoke: bool, notes: list) -> dict:
    """From the S5p records of the form, not from the job list: the chosen slots, the rows of the last round, the
    pairing of every chosen M slot with the U it replaces, the totals per scenario and target and the groups with
    advantage. I check them against each other, against expected_totals[form] and against the R4q record of init."""
    src = source_of(cfg, plan, form)
    dp = load(src / "decision_s5p.json")
    q = "form"
    t.exact(q, "decision_s5p.json/form of the source run", form, dp.get("form"))
    t.exact(q, "run_info_init.json/form of the source run", form, load(src / "run_info_init.json").get("form"))
    t.exact(q, "run_info_init.json/source_run is the source run of the form", src.name,
            Path(str(info.get("source_run"))).name)
    ss = dp["selection_statuses"]
    q = "S5p selections"
    t.exact(q, "selection_statuses/status", "decided", ss.get("status"))
    chosen, groups_of_target = [], {}
    for gkey, g in ss["groups"].items():
        scen, grp = gkey.split("|", 1)
        groups_of_target.setdefault(f"{scen}|{target_of(grp)}", set()).add(grp)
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
    q = "S5p last round"
    t.exact(q, f"confirm_r{rnd}.json/round", rnd, conf.get("round"))
    t.exact(q, f"confirm_r{rnd}.json/exceeding is empty", [], conf.get("exceeding"))
    t.exact(q, f"confirm_r{rnd}.json/rows: number as in the history", hist[-1]["conditions"], len(rows))
    t.exact(q, "decision_s5p.json/gate/pass", True, dp["gate"].get("pass"))
    t.exact(q, "decision_s5p.json/gate/status", "confirmed", dp["gate"].get("status"))
    state = load(src / "state.json")
    t.exact(q, "state.json/status", "confirmed", state.get("status"))
    t.exact(q, "run_info_init.json/source_state equals state.json of the source run", state, info.get("source_state"))

    # the rows hold the chosen slots, each once
    q = "S5p records: slots of the last round against the chosen slots"
    held = Counter((r["scenario"], sl) for r in rows for sl in r["slots"])
    want = set(chosen)
    for s in sorted(want):
        t.exact(q, f"chosen {s[0]} {s[1]}: held by a row", True, s in held)
    for s in sorted(held):
        t.exact(q, f"row slot {s[0]} {s[1]}: chosen", True, s in want)
        t.exact(q, f"row slot {s[0]} {s[1]}: held once", 1, held[s])

    # the pairing of every chosen M slot with the U at node u that it replaces
    q = "S5p records: pairing of M slots with the U they replace"
    holder = {(r["scenario"], sl): r for r in rows for sl in r["slots"]}
    pairs = {}
    for sc, sl in sorted(s for s in chosen if family_of(s[1]) == "M"):
        u = sl.split(" ")[2].split(">")[0]
        m_row, u_row = holder.get((sc, sl)), holder.get((sc, f"{group_of(sl)} U {u}"))
        t.exact(q, f"{sc} {sl}: held by an M row", True, m_row is not None and m_row["ks"].split("|")[0] == "M")
        t.exact(q, f"{sc} {sl}: the U at node {u} is held by a U row", True,
                u_row is not None and u_row["ks"].split("|")[0] == "U")
        if m_row is not None and u_row is not None:
            pairs[(sc, sl)] = (m_row, u_row)

    # totals per scenario and target
    totals = {}
    for r in rows:
        tgs = {target_of(sl) for sl in r["slots"]}
        if len(tgs) != 1:
            notes.append(S5J.note("targets", f"S5p row {cond_key(r)}: slots of {len(tgs)} targets; counted in each",
                                  True))
        for tg in tgs:
            totals.setdefault(f"{r['scenario']}|{tg}", [0, 0])[0] += 1
    for sc, sl in pairs:
        totals.setdefault(f"{sc}|{target_of(sl)}", [0, 0])[1] += 1
    exp_src = "config_used.json"
    expected = (cfg.get("expected_totals") or {}).get(form)
    if expected is None:
        expected, exp_src = (plan.get("expected_totals") or {}).get(form, {}), "experiments/S5q_config.json"
        notes.append(S5J.note("totals", f"config_used.json of the run has no expected_totals[{form}]; they are taken "
                              "from experiments/S5q_config.json", False))
    expected = {k: v for k, v in expected.items() if k != "note"}
    q = "S5p records: totals per scenario and target"
    for k in sorted(set(totals) | set(expected)):
        t.exact(q, f"{k}: [conditions, M slots] against expected_totals[{form}] ({exp_src})", totals.get(k),
                expected.get(k))
    t.exact(q, "all conditions = rows of the last round", len(rows), sum(v[0] for v in totals.values()))
    t.exact(q, "all M slots = chosen M slots", sum(1 for s in chosen if family_of(s[1]) == "M"),
            sum(v[1] for v in totals.values()))
    t.exact(q, "run_info_init.json/expected_per_scenario_target",
            {k: {"conditions": v[0], "slots": v[1]} for k, v in totals.items()},
            info.get("expected_per_scenario_target"))

    # groups with advantage
    q = "S5p records: groups with advantage"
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

    # the source checks of the protocol: the S5p gate, R7p, R8p, R10p and R11p passed
    q = "source checks passed"
    checks = cfg.get("source_checks") or plan.get("source_checks", {})
    t.exact(q, "source_checks names the gate, R7p, R8p, R10p and R11p", ["R10p", "R11p", "R7p", "R8p", "gate"],
            sorted(checks))
    passed = {"gate": dp["gate"].get("pass")}
    for name, rel in checks.items():
        if name != "gate":
            f = src / rel
            passed[name] = load(f).get("pass") if f.exists() else None
    for name, v in passed.items():
        t.exact(q, f"{name} ({checks.get(name)}) passed", True, v)

    # the R4q record of init against the S5p files and the plans
    r4 = info.get("R4q", {})
    q = "R4q record of init against the S5p files and the plans"
    t.exact(q, "R4q/form", form, r4.get("form"))
    t.exact(q, "R4q/form_of_source", dp.get("form"), r4.get("form_of_source"))
    t.exact(q, "R4q/conditions", len(rows), r4.get("conditions"))
    t.exact(q, "R4q/slots", sum(held.values()), r4.get("slots"))
    t.exact(q, "R4q/chosen_slots_of_the_selections", len(chosen), r4.get("chosen_slots_of_the_selections"))
    t.exact(q, "R4q/slots_equal_chosen", set(held) == want and len(want) == len(chosen), r4.get("slots_equal_chosen"))
    t.exact(q, "R4q/slots_held_once", all(n == 1 for n in held.values()), r4.get("slots_held_once"))
    t.exact(q, "R4q/source_status", dp["gate"].get("status"), r4.get("source_status"))
    t.exact(q, "R4q/source_checks_passed", passed, r4.get("source_checks_passed"))
    t.exact(q, "R4q/pools_failed", [], r4.get("pools_failed"))
    s5j_plan = load(ROOT / "experiments" / "S5j_config.json")
    s5o_plan = load(ROOT / "experiments" / "S5o_config.json")
    as_j = {k: cfg.get(k, "missing") == s5j_plan.get(k, "absent") for k in cfg.get("same_as_s5j", [])}
    as_o = {k: dotted(cfg, k) == dotted(s5o_plan, k) and dotted(cfg, k) != "missing"
            for k in cfg.get("same_as_s5o", [])}
    t.exact(q, "same_as_s5j: the evaluation keys of the protocol", sorted(["time_label_ref", "units", "replicas",
            "pcm_temperature", "rng_streams", "tie_dataset", "r1j", "bootstrap"]), sorted(as_j))
    t.exact(q, "same_as_s5o: the grid, criteria, pass rule, label and reported points and reproduction jobs", sorted(
        ["part_a", "part_b", "reference", "criteria", "pass_rule.q1_margin_pp", "pass_rule.q2_added_loss_pp",
         "also_reported_added_loss_pp", "label_point", "reported_points.times", "reported_points.noise",
         "reproduction.s5j_run", "reproduction.jobs"]), sorted(as_o))
    for k, v in as_j.items():
        t.exact(q, f"{k} equals experiments/S5j_config.json", True, v)
    for k, v in as_o.items():
        t.exact(q, f"{k} equals experiments/S5o_config.json", True, v)
    t.exact(q, "R4q/keys_as_s5j", as_j, r4.get("keys_as_s5j"))
    t.exact(q, "R4q/keys_as_s5o", as_o, r4.get("keys_as_s5o"))
    t.exact(q, "R4q/pass", True, r4.get("pass"))

    # the subset of a smoke run
    if smoke:
        sg = set(cfg["smoke"]["groups"])
        rows_run = [r for r in rows if any(group_of(sl) in sg for sl in r["slots"])]
        chosen_run = [s for s in chosen if group_of(s[1]) in sg]
        pairs_run = {k: v for k, v in pairs.items() if group_of(k[1]) in sg}
    else:
        rows_run, chosen_run, pairs_run = rows, chosen, pairs
    return {"src": src, "rows": rows, "rows_run": rows_run, "chosen": chosen, "chosen_run": chosen_run,
            "pairs": pairs, "pairs_run": pairs_run, "totals": totals, "expected": expected, "without": without,
            "round": rnd, "pools": conf.get("pools", {}),
            "n_instances": load(src / "config_used.json").get("n_instances"),
            "summary": {"form": form, "source_run": str(src.relative_to(ROOT)), "round": rnd, "rows": len(rows),
                        "chosen_slots": len(chosen), "M_slots_paired": len(pairs), "totals": totals,
                        "expected_totals_from": exp_src, "rows_for_this_run": len(rows_run),
                        "chosen_slots_for_this_run": len(chosen_run), "M_slots_for_this_run": len(pairs_run),
                        "source_checks_passed": passed,
                        "smoke_groups": sorted(cfg["smoke"]["groups"]) if smoke else None}}


def run_against_s5p(t: S5J.Tally, rec: dict, jobs: list, smoke: bool) -> dict:
    """The run's conditions and slots against the S5p records (the smoke subset in a smoke run), and the pools of
    every cell job against the pools of the last round and their records. Returns the job name of every row of the
    run."""
    cells = [j for j in jobs if j["part"] != "ref"]
    run_slots = Counter((j["scenario"], sl) for j in cells for sl in j["slots"])
    q = "slots of the run against the chosen slots of S5p"
    want = set(rec["chosen_run"])
    for s in sorted(want):
        t.exact(q, f"chosen {s[0]} {s[1]}: held by the run", True, s in run_slots)
    for s in sorted(run_slots):
        t.exact(q, f"run {s[0]} {s[1]}: chosen", True, s in want)
        t.exact(q, f"run {s[0]} {s[1]}: held once", 1, run_slots[s])
    q = f"conditions of the run against confirm_r{rec['round']}.json"
    by_key = {}
    for j in cells:
        if cond_key(j) in by_key:
            t.exact(q, f"job {j['name']}: condition held once", 1, 2)
        by_key[cond_key(j)] = j
    name_of, row_keys = {}, set()
    for r in rec["rows_run"]:
        k = cond_key(r)
        row_keys.add(k)
        j = by_key.get(k)
        t.exact(q, f"row {k}: a job of the run", True, j is not None)
        if j is not None:
            name_of[k] = j["name"]
            t.exact(q, f"row {k}: slots", sorted(r["slots"]), sorted(j["slots"]))
            t.exact(q, f"row {k}: read law", r.get("read"), j.get("read"))
            t.exact(q, f"row {k}: node (second field of ks)", r["ks"].split("|")[1], j.get("node"))
            t.exact(q, f"row {k}: encoding top (col)", int(r["col"].split("|")[0][1:3]), j.get("top"))
            t.exact(q, f"row {k}: instances (n_instances of the S5p plan)", rec["n_instances"], j.get("n"))
    for k, j in by_key.items():
        t.exact(q, f"job {j['name']}: a row of the last round" + (" in the smoke groups" if smoke else ""), True,
                k in row_keys)
    # pools: a pool of the last round that passed, its record and its hash
    q = "pools of the jobs"
    passed = {v.get("file"): v.get("pass") for v in rec["pools"].values()}
    for j in cells:
        for w in ("p", "r"):
            path = j.get(f"pool_{w}")
            where = f"{j['name']}/pool_{w}"
            t.exact(q, f"{where}: a pool of the last S5p round that passed its check", True, passed.get(path))
            f = ROOT / str(path)
            rf = f.with_suffix(".json")
            t.exact(q, f"{where}: file and record present", [True, True], [f.exists(), rf.exists()])
            if f.exists() and rf.exists():
                pr = load(rf)
                t.exact(q, f"{where}: record sha256 = job hash = SHA-256 of the file",
                        [j.get(f"sha_{w}"), j.get(f"sha_{w}")], [pr.get("sha256"), sha256_of(f)])
                t.exact(q, f"{where}: record n = job instances", j.get("n"), pr.get("n"))
    return name_of


def smoke_and_units(t: S5J.Tally, run: Path, cfg: dict, info: dict, smoke: bool, jobs: list, results: dict,
                    datasets_e4: list) -> None:
    """The smoke flag against the folder name and the units of every job against the units of the plan."""
    q = "smoke flag and units"
    t.exact(q, "run_info_init.json/smoke agrees with the suffix '_smoke' of the folder", run.name.endswith("_smoke"),
            smoke)
    if smoke:
        sm = cfg["smoke"]
        want = sorted([ds, sp, sd] for ds in sm["datasets"] for sp in sm["split_seeds"]
                      for sd in range(sm["device_seeds"]))
    else:
        u = cfg["units"]
        want = sorted([ds, sp, sd] for ds in datasets_e4 for sp in u["split_seeds"] for sd in range(u["device_seeds"]))
    for j in jobs:
        t.exact(q, f"jobs.json/{j['name']}/units", want, sorted(j["units"]))
        if j["name"] in results:
            t.exact(q, f"jobs/{j['name']}.json/units = jobs.json", j["units"], results[j["name"]].get("units"))
    t.exact(q, "run_info_init.json/units", len(want), info.get("units"))
    t.exact(q, "run_info_init.json/n_instances", 2000, info.get("n_instances"))


# ================================================================================================ R5q: the reading
def own_values(D, times: tuple) -> dict:
    """Per time: (per-condition values by job name, per-slot values by (scenario, slot)), from the functions of the
    S5j check with its reference time switched. At the time of the S5j check I take the values it compared with
    decision.json."""
    out = {}
    for tl in times:
        if tl == D.t_ref and D.kept_slots is not None:
            out[tl] = (dict(D.kept_conditions), dict(D.kept_slots))
            continue
        saved = (D.t_ref, D.notes)
        D.t_ref, D.notes = tl, []
        try:
            conds = {s.name: S5J.Decision.condition(D, s) for s in D.cells}
            slots = S5J.Decision.slots(D)
        finally:
            D.t_ref, D.notes = saved
        out[tl] = (conds, slots)
    return out


def spread(values: list) -> dict:
    """n, min, median, max of the defined numbers of a list."""
    v = [float(x) for x in values if x is not None]
    if not v:
        return {"n": 0, "min": None, "median": None, "max": None}
    return {"n": len(v), "min": min(v), "median": float(np.median(v)), "max": max(v)}


def point_entry(source: str, tl: str, nz: str, conds: list, slots: list, e_forest: dict, adv, order: list) -> dict:
    """The reading of one scenario and target at one point: conds are per-condition records and slots per-slot
    records in the S5j layout; e_forest maps a condition name to its forest rms (one year, unif); adv maps a group
    label to its advantage flag, or is None (no advantage defined); order is the dataset order of E4."""
    (m0, m1), (t0_, t1_) = Q1_MARGINS, Q2_THRESHOLDS
    crow = []
    for c in conds:
        a = c[nz]["added_loss_pp"]
        pd = a["per_dataset"]
        # protocol: a tie goes to the first dataset in the order of E4
        ds = max([d for d in order if d in pd] + [d for d in pd if d not in order], key=lambda k: pd[k])
        crow.append({"name": c["name"], "family": c["family"], "L": c["L"], "pair": c["pair"],
                     "slots": list(c["slots"]), "added_loss_pp": a["mean"], "ci95": a["ci95"],
                     "q2": S5J.verdict_at_most(a["ci95"], t0_),
                     f"q2_at_{t1_:g}": S5J.verdict_at_most(a["ci95"], t1_),
                     "largest_dataset": [ds, pd[ds]], "without_tie_dataset_pp": a["without_tie_dataset"]["mean"],
                     "e_forest_lsb": e_forest[c["name"]],
                     "groups_have_advantage": None if adv is None else [adv(group_of(sl)) for sl in c["slots"]]})
    srow = []
    for r in slots:
        d = r[nz]["diff_loss_pp"]
        srow.append({"scenario": r["scenario"], "slot": r["slot"], "U": r["U"], "M": r["M"],
                     "diff_loss_pp": d["mean"], "ci95": d["ci95"], "q1": S5J.verdict_equal(d["ci95"], m0),
                     f"q1_at_{m1:g}": S5J.verdict_equal(d["ci95"], m1),
                     "group_has_advantage": None if adv is None else adv(group_of(r["slot"]))})
    rec = {"source": source, "time": tl, "noise": nz, "conditions": len(crow), "slots": len(srow)}
    for m, k in ((m0, "q1"), (m1, f"q1_at_{m1:g}")):
        rec[f"Q1_within_{m:g}pp"] = {o: sum(1 for r in srow if r[k] == o) for o in ("equal", "open", "different")}
    for x, k in ((t0_, "q2"), (t1_, f"q2_at_{t1_:g}")):
        rec[f"Q2_at_most_{x:g}pp"] = {o: sum(1 for r in crow if r[k] == o) for o in ("at_most", "open", "above")}
    rec[f"Q2_point_estimates_within_{POINT_PP:g}pp"] = sum(1 for r in crow if r["added_loss_pp"] <= POINT_PP)
    rec["added_loss_pp"] = spread([r["added_loss_pp"] for r in crow])
    for fam in ("U", "M"):
        rec[f"added_loss_pp_{fam}"] = spread([r["added_loss_pp"] for r in crow if r["family"] == fam])
    rec["added_loss_without_tie_dataset_pp"] = spread([r["without_tie_dataset_pp"] for r in crow])
    rec["largest_dataset_added_loss"] = (max([r["largest_dataset"][1], r["largest_dataset"][0], r["name"]]
                                             for r in crow) if crow else None)
    rec["e_forest_lsb"] = spread([r["e_forest_lsb"] for r in crow])
    rec["e_forest_over_L"] = spread([r["e_forest_lsb"] / float(r["L"]) for r in crow if r["e_forest_lsb"] is not None])
    rec["diff_loss_M_minus_U_pp"] = spread([r["diff_loss_pp"] for r in srow])
    rec["verdict"] = ("PASS" if rec[f"Q1_within_{m0:g}pp"]["different"] == 0 and rec[f"Q2_at_most_{t0_:g}pp"]["above"]
                      == 0 else "FAIL")
    rec["condition_rows"] = crow
    rec["slot_rows"] = srow
    rec["above"] = [r for r in crow if r["q2"] == "above"]
    rec["different"] = [dict(r, direction="M higher loss" if r["diff_loss_pp"] > 0 else "M lower loss")
                        for r in srow if r["q1"] == "different"]
    return rec


def label_of(rec: dict) -> str:
    (m0, m1), t0_ = Q1_MARGINS, Q2_THRESHOLDS[0]
    q1, q1b, q2 = rec[f"Q1_within_{m0:g}pp"], rec[f"Q1_within_{m1:g}pp"], rec[f"Q2_at_most_{t0_:g}pp"]
    return (f"{rec['verdict']}: Q1 different {q1['different']} of {rec['slots']} slots (equal {q1['equal']}, open "
            f"{q1['open']}; at +-{m1:g} pp equal {q1b['equal']}), Q2 above {q2['above']} of {rec['conditions']} "
            f"conditions (at most {q2['at_most']}, open {q2['open']})")


def keyed(entry: dict) -> dict:
    """A point entry with its rows and lists keyed by condition name or slot."""
    out = dict(entry)
    for k, f in (("condition_rows", "name"), ("slot_rows", "slot"), ("above", "name"), ("different", "slot")):
        if isinstance(entry.get(k), list):
            out[k] = {str(e.get(f)): e for e in entry[k]}
    return out


def compare(t: S5J.Tally, q: str, where: str, ours, stored, tol: float = TOL) -> None:
    """Ours against stored, both ways: a key on one side only is a mismatch. Integers exactly, other numbers within
    tol, strings and flags exactly."""
    if isinstance(stored, dict) or isinstance(ours, dict):
        if not (isinstance(stored, dict) and isinstance(ours, dict)):
            t.exact(q + " (structure)", where, S5J._plain(ours), S5J._plain(stored))
            return
        for k in list(stored) + [k for k in ours if k not in stored]:
            w = f"{where}/{k}"
            if k not in ours:
                t.exact(q + " (structure)", w, None, "stored, not derived by this check")
            elif k not in stored:
                t.exact(q + " (structure)", w, "derived by this check", None)
            else:
                compare(t, q, w, ours[k], stored[k], tol)
        return
    if isinstance(stored, list) or isinstance(ours, (list, tuple)):
        if not (isinstance(stored, list) and isinstance(ours, (list, tuple))) or len(ours) != len(stored):
            t.exact(q + " (structure)", f"{where} (list)", S5J._plain(ours), S5J._plain(stored))
            return
        for i, (a, b) in enumerate(zip(ours, stored)):
            compare(t, q, f"{where}[{i}]", a, b, tol)
        return
    if isinstance(stored, (str, bool)) or isinstance(ours, (str, bool)):
        t.exact(q + " (strings and verdicts)", where, ours, stored)
    elif isinstance(stored, int) and isinstance(ours, (int, np.integer)):
        t.exact(q + " (counts)", where, int(ours), stored)
    else:
        t.close(q + " (numbers)", where, ours, stored, tol)


def compare_points(t: S5J.Tally, q: str, key: str, ours: dict, stored) -> None:
    """Points or per-target entries: the rows keyed, every key unique."""
    if not isinstance(stored, dict):
        t.exact(q + " (structure)", key, "dict", type(stored).__name__)
        return
    for k, v in stored.items():
        entries = v.values() if isinstance(v, dict) and "source" not in v else [v]
        for e in entries:
            for lst, f in (("condition_rows", "name"), ("slot_rows", "slot"), ("above", "name"), ("different", "slot")):
                if isinstance(e, dict) and isinstance(e.get(lst), list):
                    t.exact(q + " (structure)", f"{key}/{k}/{e.get('source')}|{e.get('time')}|{e.get('noise')}/"
                            f"{lst}: keys unique", len(e[lst]), len({str(x.get(f)) for x in e[lst]}))

    def kd(block):
        return {k: ({kk: keyed(vv) for kk, vv in v.items()} if isinstance(v, dict) and "source" not in v else keyed(v))
                for k, v in block.items()}
    compare(t, q, key, kd(ours), kd(stored))


# ================================================================================================ R5q: gate facts
def r6o_form(t: S5J.Tally, run: Path, cfg: dict, plan: dict, jobs: list, results: dict):
    """R6q (a), the R6o entry of S5o: the reference jobs against the S5j reference jobs, the reproduction jobs
    against the stored S5j jobs."""
    rp = cfg.get("reproduction") or plan.get("reproduction", {})
    s5j = ROOT / rp.get("s5j_run", S5J_MAIN_RUN)
    q = "R6q (a) inputs"
    t.exact(q, "reproduction/s5j_run is the S5j main run of the protocol", S5J_MAIN_RUN, rp.get("s5j_run"))
    out = {"ref": {}, "repro": {}}
    ok = True
    a_hat_dev = 0.0
    for j in [j for j in jobs if j["part"] == "ref"]:
        a = results.get(j["name"])
        fb = s5j / "jobs" / f"{j['name']}.json"
        if a is None or not fb.exists():
            t.exact(q, f"{j['name']}: result and S5j reference job present", True, False)
            out["ref"][j["name"]] = None
            ok = False
            continue
        b = load(fb)
        ga, gb = a["grid"], b["grid"]
        times = [x for x in ga["times"] if x in gb["times"]]
        noise = [x for x in ga["noise"] if x in gb["noise"]]
        pos = {tuple(u): i for i, u in enumerate(b["units"])}
        compared, differ = 0, []
        for ui, u in enumerate(a["units"]):
            bi = pos.get(tuple(u))
            tag = "|".join(str(x) for x in u)
            if bi is None:
                differ.append(f"{tag}: unit not in the S5j job")
                continue
            for tl in times:
                ta, tb = ga["times"].index(tl), gb["times"].index(tl)
                for nz in noise:
                    na, nb = ga["noise"].index(nz), gb["noise"].index(nz)
                    for field, va, vb in (("correct", a["correct"][ui][ta][na][0], b["correct"][bi][tb][nb][0]),
                                          ("changed", a["changed"][ui][ta][na][0], b["changed"][bi][tb][nb][0]),
                                          ("a_hat", a["a_hat"][ui][ta][na], b["a_hat"][bi][tb][nb])):
                        compared += 1
                        if field == "a_hat":
                            a_hat_dev = max(a_hat_dev, abs(float(va) - float(vb)))
                        if va != vb:
                            differ.append(f"{tag}|{tl}|{nz}|{field}")
        out["ref"][j["name"]] = {"compared": compared, "differ": differ, "n_differ": len(differ)}
        ok = ok and not differ and compared > 0
    fr = run / "repro.json"
    rj = load(fr) if fr.exists() else {"jobs": []}
    t.exact(q, "repro.json present", True, fr.exists())
    t.exact(q, "repro.json/s5j_run", rp.get("s5j_run"), rj.get("s5j_run"))
    t.exact(q, "repro.json jobs are the reproduction jobs of the plan", rp.get("jobs"), [j["name"] for j in rj["jobs"]])
    s5j_jobs = {j["name"]: j for j in load(s5j / "jobs.json")["jobs"]}
    for j in rj["jobs"]:
        sj = s5j_jobs.get(j["name"])
        t.exact(q, f"{j['name']}: specification equals the S5j job but 'out'",
                {k: v for k, v in j.items() if k != "out"}, {k: v for k, v in (sj or {}).items() if k != "out"})
        fa, fb = run / "repro" / f"{j['name']}.json", s5j / "jobs" / f"{j['name']}.json"
        if not fa.exists() or not fb.exists():
            t.exact(q, f"{j['name']}: reproduction result and S5j job present", True, False)
            out["repro"][j["name"]] = None
            ok = False
            continue
        a, b = load(fa), load(fb)
        keys = sorted((set(a) | set(b)) - {"elapsed_s"})
        differ = [k for k in keys if k not in a or k not in b or not same_json(a[k], b[k])]
        out["repro"][j["name"]] = {"fields_compared": len(keys), "fields_differ": differ}
        ok = ok and not differ
    out["pass"] = bool(ok and out["ref"] and out["repro"])
    return out, a_hat_dev


def common_conditions(t: S5J.Tally, cfg: dict, plan: dict, jobs: list, results: dict, rec: dict) -> dict:
    """R6q (b): every condition of the run that has the name of an S5j condition job is that condition, and its
    counts of correct and changed predictions, a_hat, test-set sizes and reference counts equal those of the stored
    S5j job for every common unit at every common time, PCM setting and kappa."""
    rp = cfg.get("reproduction") or plan.get("reproduction", {})
    s5j = ROOT / rp.get("s5j_run", S5J_MAIN_RUN)
    s5j_cond = {j["name"]: j for j in load(s5j / "jobs.json")["jobs"] if j["part"] != "ref"}
    conditions, values, differ, other = 0, 0, [], []
    compared_names, grids = [], []
    for j in jobs:
        if j["part"] == "ref" or j["name"] not in s5j_cond:
            continue
        sj = s5j_cond[j["name"]]
        conditions += 1
        same = all((round(float(j.get(k)), 9) == round(float(sj.get(k)), 9)) if k == "L" else
                   same_json(j.get(k), sj.get(k)) for k in R6Q_SAME)
        if not same:
            other.append(j["name"])
            continue
        compared_names.append(j["name"])
        a = results.get(j["name"])
        fb = s5j / "jobs" / f"{j['name']}.json"
        if a is None or not fb.exists():
            differ.append(f"{j['name']}: result or S5j job missing")
            continue
        b = load(fb)
        ga, gb = a["grid"], b["grid"]
        times = [x for x in ga["times"] if x in gb["times"]]
        noise = [x for x in ga["noise"] if x in gb["noise"]]
        kappa = [x for x in ga["kappa"] if any(float(x) == float(y) for y in gb["kappa"])]
        grids.append(times == [LABEL_POINT[0]] and noise == list(POINT_NOISE)
                     and [float(x) for x in kappa] == [float(x) for x in R6Q_KAPPA])
        pos = {tuple(u): i for i, u in enumerate(b["units"])}
        for ui, u in enumerate(a["units"]):
            bi = pos.get(tuple(u))
            tag = f"{j['name']}|" + "|".join(str(x) for x in u)
            if bi is None:
                continue                                 # not a common unit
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
    # the conditions compared are the rows of the S5p records of this run that S5j evaluated
    by_cell = {cell_key(sj): n for n, sj in s5j_cond.items()}
    want = sorted(by_cell[cell_key(r)] for r in rec["rows_run"] if cell_key(r) in by_cell)
    t.exact("R6q (b) against the S5p records", "names of the S5p rows of this run that S5j evaluated = conditions "
            "compared", want, sorted(compared_names + other))
    t.exact("R6q (b) against the S5p records", "every compared job: the common points are one year; unif, 0.25 and "
            "1; kappa 0 and 1", [True] * len(grids), grids)
    return out


def copies_entry(t: S5J.Tally, run: Path, info: dict, jobs: list) -> dict:
    """copies: every copied result file equals its source file and the hash recorded at init. Apart, in the tally:
    each copy is the output of a job of this run whose plan entry equals the source entry in every field but 'out',
    the copies are exactly the jobs with such an entry, and the source run has the same code and plan hashes and a
    passing gate."""
    reuse = info.get("reuse")
    q = "copies"
    if not reuse:
        return {"copies": 0, "pass": True}
    copies = reuse.get("copies", {})
    changed = []
    for dest, c in copies.items():
        fd, fs = ROOT / dest, ROOT / c.get("from", "missing")
        if not (fd.is_file() and fs.is_file() and sha256_of(fd) == c.get("sha256")
                and sha256_of(fs) == c.get("sha256")):
            changed.append(dest)
    entry = {"copies": len(copies), "from": reuse.get("run"), "changed": changed, "pass": not changed}

    src = ROOT / str(reuse.get("run"))
    rel = str(run.relative_to(ROOT)) if run.is_relative_to(ROOT) else str(run)
    sinfo = load(src / "run_info_init.json") if (src / "run_info_init.json").exists() else {}
    t.exact(q, "source run: an S5q run", "S5q", sinfo.get("experiment"))
    t.exact(q, "source run: of the same kind (main or smoke)", bool(info.get("smoke")), bool(sinfo.get("smoke")))
    t.exact(q, "source run: same code and plan hashes (run_info_init.json/sha256)", info.get("sha256"),
            sinfo.get("sha256"))
    sdec = load(src / "decision_s5q.json") if (src / "decision_s5q.json").exists() else {}
    t.exact(q, "source run: gate of decision_s5q.json passed", True, (sdec.get("gate") or {}).get("pass"))
    for dest, c in copies.items():
        t.exact(q, f"{dest}: a file of this run", True, dest.startswith(rel + "/"))
        t.exact(q, f"{dest}: source is a file of the source run", True,
                str(c.get("from", "")).startswith(str(reuse.get("run")) + "/"))
    # per list: the jobs with an entry of the source run equal in every field but 'out' are exactly the copies
    for lst, fname in (("jobs", "jobs.json"), ("repro", "repro.json")):
        mine = load(run / fname)["jobs"] if (run / fname).exists() else []
        theirs = load(src / fname)["jobs"] if (src / fname).exists() else []
        by_out = {j.get("out"): j for j in theirs}
        for j in mine:
            plain = {k: v for k, v in j.items() if k != "out"}
            eq = [s for s in theirs if same_json({k: v for k, v in s.items() if k != "out"}, plain)]
            c = copies.get(j.get("out"))
            where = f"{fname}/{j['name']}"
            t.exact(q, f"{where}: copied iff the source run has an entry equal but 'out'", bool(eq), c is not None)
            if c is not None:
                s = by_out.get(c.get("from"))
                t.exact(q, f"{where}: the source of the copy is the output of an entry of the same list of the "
                        f"source run, equal in every field but 'out'", True,
                        s is not None and same_json({k: v for k, v in s.items() if k != "out"}, plain))
        outs = {j.get("out") for j in mine}
        for dest in copies:
            if dest.split("/")[-2:-1] == [lst]:
                t.exact(q, f"{dest}: the output of a job of {fname}", True, dest in outs)
    return entry


def complete_entry(run: Path, jobs: list, results: dict, rec: dict, at_label: dict, smoke: bool) -> dict:
    """complete: every job and reproduction job has a result; the totals of the S5p records are those of the plan;
    in a main run every condition and slot of the S5p records has an outcome."""
    rj = load(run / "repro.json") if (run / "repro.json").exists() else {"jobs": []}
    have = all(j["name"] in results for j in jobs) and all((run / "repro" / f"{j['name']}.json").exists()
                                                           for j in rj["jobs"])
    totals, expected = rec["totals"], rec["expected"]
    as_planned = set(totals) == set(expected) and all(list(totals[k]) == list(expected[k]) for k in totals)
    per = {}
    for k in sorted(set(totals) | set(at_label)):
        e = at_label.get(k, {})
        per[k] = [e.get("conditions", 0), e.get("slots", 0)] + list(totals.get(k, [0, 0]))
    full = all(v[0] == v[2] and v[1] == v[3] for v in per.values())
    return {"pass": bool(have and as_planned and (smoke or full)), "totals_as_planned": as_planned,
            "per_scenario_target": per}


def summary_or_n0(values: list) -> dict:
    """n, min, median, max of the defined numbers of a list; {'n': 0} for none (the layout of new_cells)."""
    s = spread(values)
    return {"n": 0} if s["n"] == 0 else s


def new_cells_entry(e: dict, new_names: set, m_name: dict) -> dict:
    """The reading of the new cells of one scenario and target at one point: the conditions of the point entry e
    whose name is not the name of an S5j condition job, and the slots whose M condition is one of them."""
    (m0, m1), (t0_, t1_) = Q1_MARGINS, Q2_THRESHOLDS
    crow = [r for r in e["condition_rows"] if r["name"] in new_names]
    srow = [r for r in e["slot_rows"] if m_name.get((r["scenario"], r["slot"])) in new_names]
    out = {"conditions": len(crow), "slots": len(srow)}
    for x, k in ((t0_, "q2"), (t1_, f"q2_at_{t1_:g}")):
        out[f"Q2_at_most_{x:g}pp"] = {o: sum(1 for r in crow if r[k] == o) for o in ("at_most", "open", "above")}
    for m, k in ((m0, "q1"), (m1, f"q1_at_{m1:g}")):
        out[f"Q1_within_{m:g}pp"] = {o: sum(1 for r in srow if r[k] == o) for o in ("equal", "open", "different")}
    out["added_loss_pp"] = summary_or_n0([r["added_loss_pp"] for r in crow])
    out["diff_loss_M_minus_U_pp"] = summary_or_n0([r["diff_loss_pp"] for r in srow])
    out["condition_names"] = sorted(r["name"] for r in crow)
    out["slot_names"] = sorted(f"{r['scenario']} {r['slot']}" for r in srow)
    return out


def shared_entry(points: dict, s5j_reading: dict, smoke: bool, stored) -> dict:
    """reading_shared: at one year (unif, 0.25 and 1), every condition of this run that our same reading of the S5j
    run also holds (by name) against its added-loss mean and interval there, and every slot held there with the same
    (scenario, slot) and the same U and M cells against its M - U mean and interval. A smoke run has other units and
    is not compared."""
    if smoke:
        note = stored.get("note") if isinstance(stored, dict) and isinstance(stored.get("note"), str) \
            and stored.get("note") else "a note saying why it is not compared"
        return {"compared": 0, "max_dev_pp": None, "pass": True, "note": note}
    nc, ns, dev = 0, 0, 0.0
    for nz in POINT_NOISE:
        pk = f"{LABEL_POINT[0]}|{nz}"
        mine_c = {r["name"]: r for e in points.get(pk, {}).values() for r in e["condition_rows"]}
        theirs_c = {r["name"]: r for e in s5j_reading.get(pk, {}).values() for r in e["condition_rows"]}
        for n, r in mine_c.items():
            b = theirs_c.get(n)
            if b is None:
                continue
            nc += 1
            dev = max(dev, abs(r["added_loss_pp"] - b["added_loss_pp"]),
                      *(abs(x - y) for x, y in zip(r["ci95"], b["ci95"])))
        mine_s = {(r["scenario"], r["slot"]): r for e in points.get(pk, {}).values() for r in e["slot_rows"]}
        theirs_s = {(r["scenario"], r["slot"]): r for e in s5j_reading.get(pk, {}).values() for r in e["slot_rows"]}
        for k, r in mine_s.items():
            b = theirs_s.get(k)
            if b is None or b["U"] != r["U"] or b["M"] != r["M"]:
                continue
            ns += 1
            dev = max(dev, abs(r["diff_loss_pp"] - b["diff_loss_pp"]),
                      *(abs(x - y) for x, y in zip(r["ci95"], b["ci95"])))
    # protocol (plan, checks.readings): pass needs at least one condition and a largest deviation of exactly 0
    return {"compared": nc + ns, "conditions": nc, "slots": ns, "max_dev_pp": dev if nc + ns else None,
            "pass": bool(nc > 0 and dev == 0.0)}


def reading_entry(points: dict, source: dict) -> dict:
    """The check 'readings': the means and intervals in the rows of our reading at one year (added loss of every
    condition, M - U of every slot, at unif, 0.25 and 1) against the records they come from (decision.json of this
    run, or the S5j decision). A row without its record, or a record without its row, makes the deviation
    infinite."""
    conds = {c["name"]: c for c in source.get("conditions", [])}
    slots = {(r["scenario"], r["slot"]): r for r in source.get("slots", [])}
    seen_c, seen_s, dev = set(), set(), 0.0
    for nz in POINT_NOISE:
        for e in points.get(f"{LABEL_POINT[0]}|{nz}", {}).values():
            for row in e["condition_rows"]:
                seen_c.add(row["name"])
                c = conds.get(row["name"])
                if c is None or nz not in c:
                    dev = float("inf")
                    continue
                b = c[nz]["added_loss_pp"]
                dev = max(dev, abs(row["added_loss_pp"] - b["mean"]),
                          *(abs(x - y) for x, y in zip(row["ci95"], b["ci95"])))
            for row in e["slot_rows"]:
                seen_s.add((row["scenario"], row["slot"]))
                r = slots.get((row["scenario"], row["slot"]))
                if r is None or nz not in r:
                    dev = float("inf")
                    continue
                b = r[nz]["diff_loss_pp"]
                dev = max(dev, abs(row["diff_loss_pp"] - b["mean"]),
                          *(abs(x - y) for x, y in zip(row["ci95"], b["ci95"])))
    if set(conds) != seen_c or set(slots) != seen_s:
        dev = float("inf")
    return {"compared": len(seen_c) + len(seen_s), "max_dev_pp": dev, "pass": bool(dev <= TOL)}


# ================================================================================================ facts
def protocol_facts(cfg: dict, plan: dict) -> tuple:
    """The counts of the protocol that follow from the S5p records of both forms and the S5j jobs (reported, not in
    R5q)."""
    tf = S5J.Tally()
    s5j_cells = {cell_key(j) for j in load(ROOT / S5J_MAIN_RUN / "jobs.json")["jobs"] if j["part"] != "ref"}
    ours, keys = {}, {}
    for form in FORMS:
        src = source_of(cfg, plan, form)
        dp = load(src / "decision_s5p.json")
        rows = load(src / f"confirm_r{dp['pool_signoff']['history'][-1]['round']}.json")["rows"]
        keys[form] = {cond_key(r) for r in rows}
        new = [r for r in rows if cell_key(r) not in s5j_cells]
        slots = [sl for r in rows for sl in r["slots"]]
        b = [float(r["budget_sys_over_L"]) for r in rows]
        tails = max(float(v["share_gt_0.5"]) for r in rows for v in r["tails_at_binding"].values())
        ours[form] = {"conditions": len(rows), "U slots": sum(1 for s in slots if family_of(s) == "U"),
                      "M slots": sum(1 for s in slots if family_of(s) == "M"),
                      "conditions evaluated by S5j": len(rows) - len(new), "conditions not evaluated by S5j": len(new),
                      "of them M": sum(1 for r in new if r["ks"].split("|")[0] == "M"),
                      "of them with the nonlinear read": sum(1 for r in new if r.get("read") is not None),
                      "conditions binding at one year": sum(1 for r in rows if r.get("binding_point") == "1y"),
                      "M slots supply>dac_remap": sum(1 for s in slots if s.endswith(" M supply>dac_remap")),
                      "budget over L, min/median/max (2 digits)": [round(min(b), 2), round(float(np.median(b)), 2),
                                                                   round(max(b), 2)],
                      "largest share of instance-levels beyond 0.5 LSB at the binding point (3 digits)":
                          round(tails, 3)}
    ours["both forms"] = {"conditions in both forms": len(keys["each"] & keys["life"])}
    for grp, want in PROTOCOL_FACTS.items():
        for k, v in want.items():
            tf.exact("facts of the protocol", f"{grp}: {k}", ours[grp][k], v)
    return tf, ours


# ================================================================================================ R5q
def r5q(cfg: dict, plan: dict, info: dict, form: str, smoke: bool, jobs: list, results: dict, D, dec: dict,
        r1j_pass, r2j_pass, run: Path, notes: list):
    """R5q and the gate entries that are checks of facts, against decision_s5q.json."""
    t = S5J.Tally()
    # the plan of the run against the protocol
    q = "plan of the run against the protocol"
    crit, pr = cfg.get("criteria", {}), cfg.get("pass_rule", {})
    t.exact(q, "criteria/equal_margins_pp", list(Q1_MARGINS), crit.get("equal_margins_pp"))
    t.exact(q, "criteria/added_loss_pp", Q2_THRESHOLDS[0], crit.get("added_loss_pp"))
    t.exact(q, "also_reported_added_loss_pp", Q2_THRESHOLDS[1], cfg.get("also_reported_added_loss_pp"))
    t.exact(q, "pass_rule/q1_margin_pp", Q1_MARGINS[0], pr.get("q1_margin_pp"))
    t.exact(q, "pass_rule/q2_added_loss_pp", Q2_THRESHOLDS[0], pr.get("q2_added_loss_pp"))
    t.exact(q, "time_label_ref", LABEL_POINT[0], cfg.get("time_label_ref"))
    t.exact(q, "label_point", {"time": LABEL_POINT[0], "noise": LABEL_POINT[1]}, cfg.get("label_point"))
    for key in ("part_a", "reference", "reported_points"):
        b = cfg.get(key, {})
        t.exact(q, f"{key}: times and settings", [list(POINT_TIMES), list(POINT_NOISE)], [b.get("times"),
                                                                                          b.get("noise")])
    t.exact(q, "part_a/kappa", list(R6Q_KAPPA), cfg.get("part_a", {}).get("kappa"))
    t.exact(q, "replicas", 1024, cfg.get("replicas"))

    # the form
    q = "form"
    t.exact(q, "run_info_init.json/form is a form of the protocol", True, form in FORMS)
    t.exact(q, "run_info_init.json/experiment", "S5q", info.get("experiment"))
    t.exact(q, "the folder name names the form (S5q_<form>_...)", form,
            run.name.split("_")[1] if run.name.count("_") >= 1 else None)
    order = list(D.cfg4["datasets"])                  # the dataset order of E4 (its config)
    smoke_and_units(t, run, cfg, info, smoke, jobs, results, order)

    rec = s5p_records(t, cfg, plan, info, form, smoke, notes)
    name_of = run_against_s5p(t, rec, jobs, smoke)
    values = own_values(D, POINT_TIMES)
    # protocol: the forest rms at every point is the one-year value under unif
    e1y = {n: c["e_forest_lsb"] for n, c in values[LABEL_POINT[0]][0].items()}

    # the pairing of the S5p records is the pairing of the slot values
    q = "slot values against the pairing of the S5p records"
    slots_1y = values[LABEL_POINT[0]][1]
    for (sc, sl), (m_row, u_row) in sorted(rec["pairs_run"].items()):
        v = slots_1y.get((sc, sl))
        t.exact(q, f"{sc} {sl}: [M, pair of M, U, pair of U]", [m_row["ks"], m_row["pair"], u_row["ks"], u_row["pair"]],
                None if v is None else [v["M"], v["pair_M"], v["U"], v["pair_U"]])

    # the reading at the six points, per scenario and target, from the S5p records and our values
    rows_by, slots_by = {}, {}
    for r in rec["rows_run"]:
        for tg in sorted({target_of(sl) for sl in r["slots"]}):
            rows_by.setdefault(f"{r['scenario']}|{tg}", []).append(r)
    for sc, sl in sorted(rec["pairs_run"]):
        slots_by.setdefault(f"{sc}|{target_of(sl)}", []).append((sc, sl))
    points = {}
    source = f"S5q {form}"
    for tl in POINT_TIMES:
        conds_t, slots_t = values[tl]
        for nz in POINT_NOISE:
            pk = f"{tl}|{nz}"
            points[pk] = {}
            for key in sorted(set(rows_by) | set(slots_by)):
                cs = [conds_t[name_of[cond_key(r)]] for r in rows_by.get(key, [])
                      if cond_key(r) in name_of and name_of[cond_key(r)] in conds_t]
                ss = [slots_t[k] for k in slots_by.get(key, []) if k in slots_t]
                wo = rec["without"].get(key, set())
                points[pk][key] = point_entry(source, tl, nz, cs, ss, e1y, lambda g, wo=wo: g not in wo, order)
    label_pk = f"{LABEL_POINT[0]}|{LABEL_POINT[1]}"
    per_target = points[label_pk]
    labels = {f"S5q|{form}|{k}": label_of(v) for k, v in per_target.items()}

    # the cell jobs of the extended R3q (to be run with --names ... --all-units), from our reading at the label point
    m0 = Q1_MARGINS[0]
    extended = {}
    for k, e in per_target.items():
        if e["verdict"] == "FAIL":
            c_sel, s_sel = [r["name"] for r in e["above"]], [(r["scenario"], r["slot"]) for r in e["different"]]
        else:
            c_sel = [max(e["condition_rows"], key=lambda r: r["ci95"][0])["name"]] if e["condition_rows"] else []
            # protocol: the slot whose interval comes nearest to the margin, min(0.5 - upper end, lower end + 0.5)
            near = (min(e["slot_rows"], key=lambda r: min(m0 - r["ci95"][1], r["ci95"][0] + m0))
                    if e["slot_rows"] else None)
            s_sel = [] if near is None else [(near["scenario"], near["slot"])]
        names = list(c_sel)
        for s in s_sel:
            m_row, u_row = rec["pairs_run"][s]
            names += [name_of.get(cond_key(m_row)), name_of.get(cond_key(u_row))]
        extended[k] = {"conditions": c_sel, "slots": [s[1] for s in s_sel],
                       "jobs": sorted({n for n in names if n is not None})}
    extended_names = sorted({n for v in extended.values() for n in v["jobs"]})

    # the S5j main run read the same way
    s5j_run = ROOT / S5J_MAIN_RUN
    dj, cj = load(s5j_run / "decision.json"), load(s5j_run / "config_used.json")
    q = "S5j decision: stored verdicts against our reading"
    thr_j = cj["criteria"]["added_loss_pp"]
    for c in dj["conditions"]:
        t.exact(q, f"{c['name']}/q2 at {thr_j:g} pp", S5J.verdict_at_most(c["1"]["added_loss_pp"]["ci95"], thr_j),
                c["q2"])
    for r in dj["slots"]:
        for m in cj["criteria"]["equal_margins_pp"]:
            t.exact(q, f"{r['scenario']} {r['slot']}/verdict at +-{m:g} pp",
                    S5J.verdict_equal(r["1"]["diff_loss_pp"]["ci95"], m), r["1"]["verdicts"][f"{m:g}"])
    cj_by, sj_by = {}, {}
    for c in dj["conditions"]:
        tgs = sorted({target_of(sl) for sl in c["slots"]})
        if len(tgs) != 1:
            notes.append(S5J.note("targets", f"S5j {c['name']}: slots of {len(tgs)} targets; counted in each", True))
        for tg in tgs:
            cj_by.setdefault(f"{c['scenario']}|{tg}", []).append(c)
    for r in dj["slots"]:
        sj_by.setdefault(f"{r['scenario']}|{target_of(r['slot'])}", []).append(r)
    e_j = {c["name"]: c["e_forest_lsb"] for c in dj["conditions"]}
    s5j_reading = {f"{LABEL_POINT[0]}|{nz}": {k: point_entry("S5j", LABEL_POINT[0], nz, cj_by.get(k, []),
                                                             sj_by.get(k, []), e_j, None, order)
                                              for k in sorted(set(cj_by) | set(sj_by))} for nz in POINT_NOISE}

    # the gate
    r6a, a_hat_dev = r6o_form(t, run, cfg, plan, jobs, results)
    r6b = common_conditions(t, cfg, plan, jobs, results, rec)
    r6 = {"s5o_form": r6a, "common_conditions": r6b, "pass": bool(r6a["pass"] and r6b["pass"])}
    comp = complete_entry(run, jobs, results, rec, per_target, smoke)
    cop = copies_entry(t, run, info, jobs)

    # the new cells: the conditions whose name is not the name of an S5j condition job (from the S5j job list), and
    # the slots whose M condition is one of them
    s5j_names = {j["name"] for j in load(s5j_run / "jobs.json")["jobs"] if j["part"] != "ref"}
    s5j_cells = {cell_key(j) for j in load(s5j_run / "jobs.json")["jobs"] if j["part"] != "ref"}
    new_names = {j["name"] for j in jobs if j["part"] != "ref" and j["name"] not in s5j_names}
    t.exact("new cells against the S5p records", "names of the S5p rows of this run that S5j did not evaluate = "
            "conditions of the run without an S5j name", sorted(name_of.get(cond_key(r)) or str(cond_key(r))
                                                               for r in rec["rows_run"]
                                                               if cell_key(r) not in s5j_cells), sorted(new_names))
    m_name = {k: name_of.get(cond_key(m_row)) for k, (m_row, _) in rec["pairs_run"].items()}
    new_cells = {pk: {k: new_cells_entry(e, new_names, m_name) for k, e in block.items()}
                 for pk, block in points.items()}
    path = run / "decision_s5q.json"
    stored = load(path) if path.exists() else None

    gate = {"R1q": bool(r1j_pass), "R2q": bool(r2j_pass), "R4q": bool(info.get("R4q", {}).get("pass")), "R6q": r6,
            "complete": comp, "copies": cop, "reading": reading_entry(points, dec),
            "reading_s5j": reading_entry(s5j_reading, dj),
            "reading_shared": shared_entry(points, s5j_reading, smoke,
                                           ((stored or {}).get("gate") or {}).get("reading_shared"))}
    # protocol: R1q, R2q, R4q and R6q pass, the run is complete, the copies are intact and the readings agree (this
    # run, the S5j run, and the conditions and slots shared with S5j)
    gate["pass"] = bool(gate["R1q"] and gate["R2q"] and gate["R4q"] and r6["pass"] and comp["pass"] and cop["pass"]
                        and gate["reading"]["pass"] and gate["reading_s5j"]["pass"]
                        and gate["reading_shared"]["pass"])
    if not smoke:
        t.exact("R6q (b) against the S5p records", "main run: conditions compared as in the protocol",
                PROTOCOL_FACTS[form]["conditions evaluated by S5j"], r6b["conditions"])
        t.exact("reading_shared", "main run: at least one condition compared", True,
                gate["reading_shared"]["conditions"] > 0)
    if stored is None:
        t.exact("decision_s5q.json", "present", True, False)
    else:
        known = {"form", "gate", "labels", "labels_if_gate_passed", "per_scenario_target", "points", "new_cells",
                 "s5j_same_reading", "pass_rule", "end_jst"}
        other = sorted(k for k in stored if k not in known)
        if other:
            notes.append(S5J.note("decision_s5q.json", f"sections that this check does not know and did not "
                                  f"compare: {other}", False))
        t.exact("form", "decision_s5q.json/form", form, stored.get("form"))
        compare(t, "gate", "gate", gate, stored.get("gate"))
        compare_points(t, "points", "points", points, stored.get("points"))
        compare_points(t, "per scenario and target (= the label point)", "per_scenario_target", per_target,
                       stored.get("per_scenario_target"))
        compare_points(t, "S5j same reading", "s5j_same_reading", s5j_reading, stored.get("s5j_same_reading"))
        compare(t, "new cells", "new_cells", new_cells, stored.get("new_cells"))
        compare(t, "labels", "labels_if_gate_passed", labels, stored.get("labels_if_gate_passed"))
        if smoke:
            compare(t, "labels", "labels (smoke run: none)", {}, stored.get("labels"))
        elif gate["pass"]:
            compare(t, "labels", "labels (gate passes: labels_if_gate_passed)", labels, stored.get("labels"))
        else:
            compare(t, "labels", "labels (gate does not pass: none)", {}, stored.get("labels"))
        t.exact("labels (strings and verdicts)", "pass_rule as in config_used.json", pr.get("text"),
                stored.get("pass_rule"))
    ends = sum(1 for blk in list(points.values()) + list(s5j_reading.values()) for e in blk.values()
               for r in e["condition_rows"] if any(abs(x - y) < 1e-12 for x in r["ci95"] for y in Q2_THRESHOLDS)) + \
        sum(1 for blk in list(points.values()) + list(s5j_reading.values()) for e in blk.values()
            for r in e["slot_rows"] if any(abs(abs(x) - y) < 1e-12 for x in r["ci95"] for y in Q1_MARGINS))

    # the further runs of the check: on every condition that S5j did not evaluate, and on the jobs computed in this
    # run (a run started with --reuse)
    rel = str(run.relative_to(ROOT)) if run.is_relative_to(ROOT) else str(run)
    names_new = [j["name"] for j in jobs if j["name"] in new_names]
    new_run = {"names": names_new,
               "option": f"--names {','.join(names_new)} --out {rel}/independent_check_new.json" if names_new else None}
    computed = None
    if info.get("reuse"):
        copied = set(info["reuse"].get("copies", {}))
        names = [j["name"] for j in jobs if j["part"] != "ref" and j.get("out") not in copied]
        computed = {"names": names, "option": (f"--names {','.join(names)} --out {rel}/independent_check_computed.json"
                                               if names else None)}
    return t, {"s5p_records": rec["summary"], "gate": gate, "a_hat_max_dev_R6q_a": a_hat_dev,
               "per_scenario_target": per_target, "points": points, "s5j_same_reading": s5j_reading,
               "dataset_order_of_E4": order,
               "labels_if_gate_passed": labels, "labels": {} if (smoke or not gate["pass"]) else labels,
               "extended_r3q": {"per_scenario_target": extended, "names": extended_names,
                                "option": "--names " + ",".join(extended_names) + " --all-units"},
               "new_cells": new_cells, "new_conditions_r3q": new_run, "computed_jobs_r3q": computed,
               "interval_ends_on_a_margin_or_threshold": ends, "decision_s5q_present": stored is not None}


# ================================================================================================ main
def differing_paths(a, b, prefix: str = "") -> list:
    """Key paths at which two JSON structures differ."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b), key=str):
            if k not in a or k not in b:
                out.append(f"{prefix}{k}")
            else:
                out += differing_paths(a[k], b[k], f"{prefix}{k}/")
        return out
    return [] if a == b else [prefix.rstrip("/")]


def print_tally(tally: S5J.Tally, indent: str = "    ") -> None:
    for name, e in tally.q.items():
        dev = "" if e["tolerance"] == "exact" else (f", largest deviation {e['max_dev']:.3g} (tolerance "
                                                    f"{e['tolerance']:g})")
        print(f"{indent}{'ok  ' if e['mismatched'] == 0 else 'DIFF'} {name}: {e['compared']} compared{dev}"
              + (f", {e['mismatched']} differ" if e["mismatched"] else ""))


def print_mismatches(tally: S5J.Tally, label: str, n: int = 30) -> None:
    for mm in tally.mismatches[:n]:
        print(f"  {label} mismatch {mm['quantity']} at {mm['where']}: stored {repr(mm['stored'])[:120]}, ours "
              f"{repr(mm['ours'])[:120]}" + (f" ({mm['why']})" if mm.get("why") else ""))
    if tally.n_mismatched > n:
        print(f"  ... {tally.n_mismatched - n} more (the first 300 in the output file)")


def main() -> int:
    ap = argparse.ArgumentParser(description="S5q independent check (R3q and R5q)")
    ap.add_argument("--run", required=True, help="results/S5q_<form>_<stamp>")
    ap.add_argument("--jobs", type=int, default=0, help="at most N cell jobs are recomputed from the pools")
    ap.add_argument("--units", type=int, default=0, help="at most N units per job are recomputed from the pools")
    ap.add_argument("--all-units", action="store_true", help="every unit (the stored error sums are then compared)")
    ap.add_argument("--names", help="recompute exactly these cell jobs from the pools (comma-separated names)")
    ap.add_argument("--out", help="file for the result (default <run>/independent_check.json)")
    args = ap.parse_args()
    t_start = time.time()
    run = Path(args.run)
    if not run.is_absolute():
        run = ROOT / run if (ROOT / run).is_dir() else Path.cwd() / run
    run = run.resolve()
    cfg = load(run / "config_used.json")
    info = load(run / "run_info_init.json")
    smoke = bool(info.get("smoke", run.name.endswith("_smoke")))
    form = str(info.get("form"))
    jobs = load(run / "jobs.json")["jobs"]
    notes = []

    plan = load(ROOT / "experiments" / "S5q_config.json")
    if plan != cfg:
        notes.append(S5J.note("plan", "config_used.json of the run differs from experiments/S5q_config.json at "
                              f"{differing_paths(cfg, plan)}; the check uses config_used.json", False))
    results, missing = {}, []
    for j in jobs:
        f = run / "jobs" / f"{j['name']}.json"
        if f.exists():
            results[j["name"]] = load(f)
        else:
            missing.append(j["name"])
    dec_path = run / "decision.json"
    dec = load(dec_path) if dec_path.exists() else None
    complete = not missing and dec is not None
    if missing:
        notes.append(S5J.note("run", f"{len(missing)} of {len(jobs)} jobs have no stored result: {missing[:10]}",
                              False))

    # ------------------------------------------------------------------------------------------ R3q
    tally, D, summary, r1j, from_pools, absence = r3q(args, cfg, smoke, jobs, results, dec, notes)
    part_b_notes = [n for n in notes if n.get("topic") in PART_B_NOTE_TOPICS]
    notes = [n for n in notes if n.get("topic") not in PART_B_NOTE_TOPICS]
    n_cmp = sum(e["compared"] for e in tally.q.values())
    n_pb = sum(e["compared"] for e in tally.part_b.q.values())
    ok3 = bool(tally.n_mismatched == 0 and complete and n_cmp > 0)

    # ------------------------------------------------------------------------------------------ R5q
    t5, res5 = S5J.Tally(), None
    if D is None:
        t5.exact("evaluation errors", "R5q", "no decision.json: the values of the check are not there", None)
    else:
        try:
            t5, res5 = r5q(cfg, plan, info, form, smoke, jobs, results, D, dec, (r1j or {}).get("pass"),
                           (summary or {}).get("r2j_pass"), run, notes)
        except Exception as exc:  # noqa: BLE001  (a part that cannot be evaluated counts as a mismatch)
            t5.exact("evaluation errors", "R5q", f"{type(exc).__name__}: {exc}", None)
    n5 = sum(e["compared"] for e in t5.q.values())
    ok5 = bool(t5.n_mismatched == 0 and n5 > 0 and res5 is not None and res5["decision_s5q_present"] and complete)

    # facts of the protocol (reported, not in R5q)
    try:
        tf, facts = protocol_facts(cfg, plan)
    except Exception as exc:  # noqa: BLE001
        tf, facts = S5J.Tally(), None
        tf.exact("evaluation errors", "facts", f"{type(exc).__name__}: {exc}", None)

    n_findings = len(notes)
    readings = [{"kind": "reading", "topic": r["topic"], "note": f"{r['reading']} [{r['source']}]",
                 "result_depends_on_reading": r["decides"], "dev_runs": r["dev_run"]} for r in READINGS]
    readings_s5j = [{"kind": "reading of the S5j check", "topic": r["topic"], "note": f"{r['reading']} [{r['source']}]",
                     "result_depends_on_reading": r["decides"]} for r in S5J.READINGS]
    rules = [{"kind": "rule of the protocol", "topic": r["topic"], "note": f"{r['rule']} [{r['source']}]",
              "dev_runs": r["dev_run"]} for r in PROTOCOL_RULES]

    out = {"check": "R3q and R5q", "experiment": "S5q", "form": form, "run": str(args.run), "smoke": smoke,
           "names": args.names, "date_jst": S5J.now_jst().isoformat(timespec="seconds"), "pass": bool(ok3 and ok5),
           "R3q": {"pass": ok3, "complete": complete, "values_compared": n_cmp, "values_mismatched": tally.n_mismatched,
                   "quantities": tally.q, "mismatches": tally.mismatches,
                   "part_b_only_set_apart": {
                       "values": n_pb, "mismatched": tally.part_b.n_mismatched,
                       "why": "these items exist only with Part B jobs (S5q protocol R3q: no Part B by design); the "
                              "unchanged S5j functions made the comparisons, which are counted here and not in R3q; "
                              "their absence is checked under 'absence of Part B'",
                       "quantities": tally.part_b.q, "mismatches": tally.part_b.mismatches, "notes": part_b_notes},
                   "absence_of_part_b": absence,
                   "from_pools": from_pools, "from_counts": summary, "r1j": r1j,
                   "s5j_check_file_sha256": sha256_of(S5J_CHECK)},
           "R5q": {"pass": ok5, "values_compared": n5, "values_mismatched": t5.n_mismatched, "quantities": t5.q,
                   "mismatches": t5.mismatches, **(res5 or {})},
           "facts": {"in_R5q": False, "values_compared": sum(e["compared"] for e in tf.q.values()),
                     "values_mismatched": tf.n_mismatched, "ours": facts, "protocol": PROTOCOL_FACTS,
                     "mismatches": tf.mismatches},
           "tolerances": {"S5j check": {"means": S5J.TOL_MEAN, "intervals": S5J.TOL_CI, "a_hat": S5J.TOL_AHAT,
                                        "level_means_lsb": S5J.TOL_LEVEL, "error_sums_relative": S5J.TOL_SUM,
                                        "counts_labels_flags": "exact"},
                          "R5q": {"numbers": TOL, "counts_verdicts_labels_R6q_copies": "exact"}},
           "notes": notes + rules + readings + readings_s5j,
           "modules_imported": {m: m in sys.modules for m in FORBIDDEN},
           "seconds": round(time.time() - t_start, 1)}
    out_path = Path(args.out) if args.out else run / "independent_check.json"
    S5J.write_json(out_path, S5J._plain(out), indent=1)

    print(f"S5q independent check (R3q, R5q) of {args.run}, form {form}{' (smoke)' if smoke else ''}")
    fp = from_pools
    print(f"  R3q, from the pools: {sum(1 for p in fp['jobs'] if p['part'] == 'ref')} ref jobs and "
          f"{fp['cell_jobs_recomputed']} of {fp['cell_jobs_in_run']} cell jobs ({fp['selection']}), units: "
          f"{fp['units_rule']}; classes (read law, node, encoding) {len(fp['classes_recomputed'])} of "
          f"{len(fp['classes_in_run'])} ({fp['seconds']:.0f} s)")
    print_tally(tally)
    print(f"  Part-B-only items of the S5j check, set apart ({n_pb} values, {tally.part_b.n_mismatched} of them "
          "differ from what the S5j check expects of a run with Part B):")
    print_tally(tally.part_b, "      ")
    print_mismatches(tally, "R3q")
    print("  R5q:")
    print_tally(t5)
    print_mismatches(t5, "R5q")
    if res5 is not None:
        print("  ours per point and scenario-target: verdict; Q1 +-0.5 / +-0.25 (equal/open/different); Q2 0.25 / 0.1 "
              "(at_most/open/above); point estimates within 0.25 pp")
        blocks = [(f"S5q {form}", pk, b) for pk, b in res5["points"].items()] + \
                 [("S5j", pk, b) for pk, b in res5["s5j_same_reading"].items()]
        for src, pk, block in blocks:
            for k, v in block.items():
                c = [v[f"Q1_within_{m:g}pp"] for m in Q1_MARGINS] + [v[f"Q2_at_most_{x:g}pp"] for x in Q2_THRESHOLDS]
                print(f"    {src} {pk} {k}: {v['verdict']}, {v['slots']} slots, {v['conditions']} conditions; "
                      + "; ".join("/".join(str(n) for n in d.values()) for d in c)
                      + f"; {v[f'Q2_point_estimates_within_{POINT_PP:g}pp']}/{v['conditions']}")
        g = res5["gate"]
        cc = g["R6q"]["common_conditions"]
        print(f"  gate (ours): R1q {g['R1q']}, R2q {g['R2q']}, R4q {g['R4q']}, R6q {g['R6q']['pass']} ((a) "
              f"{g['R6q']['s5o_form']['pass']}; (b) {cc['conditions']} conditions, {cc['values']} values, "
              f"{cc['n_differ']} differ, other condition {cc['other_condition']}), complete {g['complete']['pass']} "
              f"{g['complete']['per_scenario_target']}, copies {g['copies']}, pass {g['pass']}; labels (ours): "
              f"{json.dumps(res5['labels'])}")
        print(f"  interval ends on a margin or threshold: {res5['interval_ends_on_a_margin_or_threshold']}")
        print(f"  extended R3q (after the main run), {len(res5['extended_r3q']['names'])} cell jobs: "
              f"{res5['extended_r3q']['option']}")
        rs = g["reading_shared"]
        print(f"  reading_shared (ours): {rs}")
        nc1 = res5["new_cells"].get(f"{LABEL_POINT[0]}|{LABEL_POINT[1]}", {})
        print("  new cells at one year, s = 1: " + "; ".join(f"{k} {v['conditions']} conditions, {v['slots']} slots"
                                                           for k, v in nc1.items()))
        print(f"  R3q on the conditions that S5j did not evaluate ({len(res5['new_conditions_r3q']['names'])}): "
              f"{res5['new_conditions_r3q']['option']}")
        if res5["computed_jobs_r3q"] is not None:
            print(f"  R3q on the jobs computed in this run ({len(res5['computed_jobs_r3q']['names'])}): "
                  f"{res5['computed_jobs_r3q']['option']}")
    nf = sum(e["compared"] for e in tf.q.values())
    print(f"  facts of the protocol (not in R5q): {nf} compared, {tf.n_mismatched} differ")
    print_mismatches(tf, "facts", 10)
    for nt in notes[:n_findings]:
        print(f"  note ({nt['topic']}): {nt['note']}")
    print(f"  {len(PROTOCOL_RULES)} rules of the protocol applied, {len(READINGS)} readings of this check and "
          f"{len(S5J.READINGS)} of the S5j check are listed in {out_path.name} (notes)")
    if not complete:
        print("  the run is not complete (jobs or decision.json missing): R3q cannot pass")
    print(f"  R3q: {n_cmp} values compared, {tally.n_mismatched} differ; Part-B-only items set apart: {n_pb}")
    print(f"  R5q: {n5} values compared, {t5.n_mismatched} differ")
    print(f"R3q: {'PASS' if ok3 else 'FAIL'}; R5q: {'PASS' if ok5 else 'FAIL'} ({out['seconds']} s; "
          f"written {out_path})")
    return 0 if (ok3 and ok5) else 1


if __name__ == "__main__":
    raise SystemExit(main())
