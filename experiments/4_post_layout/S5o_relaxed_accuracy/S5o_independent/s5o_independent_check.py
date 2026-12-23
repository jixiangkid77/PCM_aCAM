"""S5o checks R3o and R5o: the flow of the S5j independent check on an S5o run, without its Part-B-only items and with
the absence of Part B; the S5n records, the counts, verdicts, rows and labels of decision_s5o.json at all six points,
the same reading of the S5j decision, and the gate entries R6o and complete, recomputed from the values of the check.

Written from experiments/S5o_protocol.md, experiments/S5o_config.json, experiments/S5j_protocol.md,
experiments/S5j_config.json, the S5j independent check experiments/S5j_independent/s5j_independent_check.py
(imported, unchanged), the stored records of the dev runs results/S5o_20261215_2116_smoke and
results/S5o_20261215_2132_smoke and the inputs they name (results/S5n_20261213_1926: decision_s5n.json,
confirm_r<round>.json and the outputs of its checks; results/S5j_20261211_1528: decision.json and jobs), without
reading or importing experiments/S5j_system.py, experiments/S5o_relaxed_accuracy.py or experiments/S5i_poolsignoff.py.
The points the protocol leaves open are listed in READINGS and in the output.

    OMP_NUM_THREADS=1 python3 experiments/S5o_independent/s5o_independent_check.py --run results/S5o_<stamp>
        [--jobs N] [--units N] [--all-units] [--names NAME[,NAME...]] [--out FILE]

--jobs, --units and --all-units go to the S5j check (cell jobs and units recomputed from the pools); --names
recomputes exactly the named cell jobs (with the two reference jobs), e.g. with --all-units for the extended R3o.
Writes <run>/independent_check.json (or FILE) and prints a summary; exit code 0 if R3o and R5o pass. One process,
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
S5J_MAIN_RUN = "results/S5j_20261211_1528"       # the S5j main run: reproduction check and the reading at 0.2/0.3 LSB
POINT_TIMES = ("t0", "1y")                       # Part A and the ideal cell: t0 and one year
POINT_NOISE = ("unif", "0.25", "1")              # uniform drift, s = 0.25 and s = 1
LABEL_POINT = ("1y", "1")                        # the labels use one year with s = 1
Q1_MARGINS = (0.5, 0.25)                         # pp; +-0.5 pp decides, +-0.25 pp is reported
Q2_THRESHOLDS = (0.25, 0.1)                      # pp; 0.25 pp decides, 0.1 pp (the S5j threshold) is reported
POINT_PP = 0.25                                  # pp; "the point estimates within 0.25 pp"
TOL = 1e-9
FORBIDDEN = ("S5j_system", "S5o_relaxed_accuracy", "S5i_poolsignoff")

# Items of the S5j check that exist only with Part B jobs: the names under which it compares them (with the suffixes
# ' (intervals)' and ' (flags and strings)' of its tree comparison), and the sections whose evaluation errors belong
# to them.
PART_B_QUANTITIES = ("maps", "parts", "equivalent times", "pooled maps", "error-scale check")
PART_B_SECTIONS = ("maps", "pooled maps", "error-scale check")
PART_B_NOTE_TOPICS = ("equivalent time", "pooled maps", "error-scale check")

# Rules that the S5o protocol fixes (sections Checks and Reported) and that this check applies as written; "dev_run"
# says what the dev run results/S5o_20261215_2132_smoke shows of each.
PROTOCOL_RULES = [
    {"topic": "gate",
     "rule": "the labels are written only if R1o, R2o, R4o and R6o pass, the run is complete and the readings agree: "
             "pass = R1o and R2o and R4o and R6o and complete and reading and reading_s5j",
     "source": "S5o protocol, Checks", "dev_run": "all pass"},
    {"topic": "readings",
     "rule": "the reading per scenario and target uses the same means and intervals as decision.json (this run) "
             "and as the S5j decision",
     "source": "S5o protocol, Checks (Readings)", "dev_run": "31 and 266 conditions and slots, deviation 0"},
    {"topic": "smoke run",
     "rule": "a smoke run holds only the conditions of its groups; only the totals are checked and its verdicts are "
             "not read (they are compared as stored values, not used)",
     "source": "S5o protocol, Checks (Complete)", "dev_run": "complete passes with [5, 3, 54, 32] and the like"},
    {"topic": "forest rms at every point",
     "rule": "e_forest_lsb, and e_forest_lsb over L, is the one-year value under unif at all six points",
     "source": "S5o protocol, Reported", "dev_run": "the forest rms at t0 would differ from the stored t0 values"},
    {"topic": "ties in the largest dataset value",
     "rule": "within a condition the first dataset in the order of E4; across conditions the larger (value, "
             "dataset, condition name)",
     "source": "S5o protocol, Reported", "dev_run": "21 ties within conditions and 5 between conditions agree"},
    {"topic": "jobs of the extended R3o",
     "rule": "every condition above 0.25 pp and the U and M conditions of every slot different at +-0.5 pp; where "
             "a scenario and target passes, its condition with the highest lower interval end of the added loss "
             "and the U and M conditions of its slot whose interval comes nearest to the margin, min(0.5 pp - "
             "upper end, lower end + 0.5 pp) smallest. Written to the output as a --names option, from our reading "
             "at one year with s = 1. A tie (our rule, not the protocol's) goes to the first condition in the order "
             "of the last S5n round and to the first slot in alphabetical order",
     "source": "S5o protocol, Checks (Extended R3o)", "dev_run": "listed, not run (smoke)"},
]

# Points that the S5o and S5j protocols do not fix. "dev_run" says what the dev run results/S5o_20261215_2132_smoke
# says about each (the alternative reading was tried where one is named).
READINGS = [
    {"topic": "Part-B-only items of the S5j check",
     "reading": "the quantities 'maps', 'parts', 'equivalent times', 'pooled maps' and 'error-scale check' (with "
                "their intervals and strings) and the evaluation errors of the sections that derive them; the "
                "unchanged S5j functions still run, their comparisons are counted apart and do not enter R3o. Kept "
                "in R3o: the Q3j label and its point-estimate count (stored without Part B as '0 of 0'), and the "
                "pool comparisons of parts and level means, which exist for Part B jobs only and are empty here",
     "source": "S5o protocol R3o", "decides": True,
     "dev_run": "the differences of the unchanged S5j check are all in these items; no other item differs"},
    {"topic": "absence of Part B",
     "reading": "decision.json holds maps = [], pooled = {} and error_scale_check = []; every job of jobs.json is a "
                "ref or Part A job and neither it nor its result has a parts grid; config_used.json part_b has no "
                "groups and no extra cell. The reproduction jobs (repro.json) are not jobs of this plan and are "
                "checked under R6o only",
     "source": "S5o protocol R3o and the layout of the S5j plan kept by config_used.json", "decides": True,
     "dev_run": "all hold"},
    {"topic": "coverage of the grid",
     "reading": "every job's grid equals the plan (cell jobs: part_a; reference jobs: reference); from the pools, "
                "every (time, PCM setting) of the grid of each recomputed job is recomputed for each of its "
                "recomputed units",
     "source": "S5o protocol R3o ('at every time and PCM setting of the grid')", "decides": False,
     "dev_run": "both reference jobs and the 19 cell jobs at t0 and one year, unif, 0.25 and 1"},
    {"topic": "--names",
     "reading": "exactly the named cell jobs are recomputed from the pools, always with the two reference jobs (the "
                "R3o sample holds them); a name that is not a cell job of the run is a mismatch",
     "source": "S5o protocol (extended R3o)", "decides": False,
     "dev_run": "two names with --all-units: every unit, the error sums compared, nothing differs; an unknown name "
                "fails R3o"},
    {"topic": "target of a slot and of a condition",
     "reading": "the last '|' field of the group label (first token of the slot string), as written; key "
                "'<scenario>|<target>'. A condition counts in every target its slots carry",
     "source": "S5o protocol (per scenario and target) and the keys of decision_s5o.json", "decides": True,
     "dev_run": "no row of the last S5n round and no S5j condition carries slots of two targets"},
    {"topic": "S5n records",
     "reading": "chosen slots: '<group> U <node>' and '<group> M <u>><n>' with status 'chosen' in selection_statuses; "
                "last round: the last entry of pool_signoff.history, file confirm_r<round>.json; a condition is "
                "(scenario, ks, col, L within 1e-9, pair), its slots and read law must agree with the job; the M "
                "slot '<group> M <u>><n>' of a scenario replaces the U of the row that holds '<group> U <u>' in the "
                "same scenario; totals per scenario and target: [rows with a slot of the target, chosen M slots with "
                "that U]; expected_totals from config_used.json, else from experiments/S5o_config.json",
     "source": "S5o protocol (R5o, Complete, Q1o: 'the U at node u that it replaces'; slot type u>n)",
     "decides": True,
     "dev_run": "224 chosen slots held once by the 221 rows; 131 M slots paired; totals equal expected_totals; "
                "config_used.json of the dev run has no expected_totals (taken from the plan)"},
    {"topic": "smoke subset",
     "reading": "the rows of the last round with at least one slot in a group of smoke.groups, and the chosen slots "
                "of those groups",
     "source": "S5o protocol (dev runs)", "decides": True, "dev_run": "19 conditions, 20 slots (8 U, 12 M)"},
    {"topic": "values at the six points",
     "reading": "the per-condition and per-slot functions of the S5j check (its Decision.condition and "
                "Decision.slots, unchanged) with the time switched to t0 or one year, read at unif, 0.25 and 1; at "
                "one year these are the values the S5j check compares with decision.json",
     "source": "S5o protocol (What is done)", "decides": True, "dev_run": "all values at the six points agree"},
    {"topic": "verdicts",
     "reading": "the functions of the S5j check: equal if the interval lies within +-margin (ends included), "
                "different if it lies entirely beyond +-margin, else open; at_most if the upper end is at or below "
                "the threshold, above if the lower end is above it, else open",
     "source": "S5o and S5j protocols (Criteria) and the S5j check", "decides": True,
     "dev_run": "not decided: no interval end lies on a margin or threshold at any of the six points or in the "
                "S5j reading (counted in the output)"},
    {"topic": "point estimates within 0.25 pp",
     "reading": "the number of conditions whose mean added loss at the point is at most 0.25 pp (one-sided, as "
                "q2_point of S5j)",
     "source": "S5o protocol (Reported) and the keys of decision_s5o.json", "decides": True,
     "dev_run": "decided: two-sided gives 0 instead of 5, 2, 4 and 3 at one year with s = 1 (same values as the "
                "first dev run)"},
    {"topic": "summaries per scenario and target",
     "reading": "n, min, median (numpy), max of the per-condition means (added loss, all, U and M; without the tie "
                "dataset; e_forest_lsb; e_forest_lsb over the condition's own L) and of the per-slot means of M - U; "
                "values that are not defined are left out; an empty set gives n = 0 and nulls",
     "source": "S5o protocol (Reported) and the keys of decision_s5o.json", "decides": True,
     "dev_run": "decided: over the target instead of the condition's L, e_forest_over_L differs in every scenario "
                "and target (U conditions); summaries with an even n agree"},
    {"topic": "largest added loss of one dataset",
     "reading": "stored as [dataset, value] per condition and [value, dataset, condition name] per scenario and "
                "target (the tie rules are those of the protocol)",
     "source": "field layout of the stored file", "decides": False, "dev_run": "all agree"},
    {"topic": "rows and the failing lists",
     "reading": "condition_rows and slot_rows hold every condition and slot of the scenario and target; 'above' the "
                "conditions above 0.25 pp, 'different' the slots different at +-0.5 pp with direction 'M higher "
                "loss' (mean M - U > 0) or 'M lower loss'; compared as sets keyed by condition name or slot (the "
                "order is not compared). groups_have_advantage: one flag per slot of the condition, in the order of "
                "its slots; group_has_advantage: the flag of the slot's group; null for the S5j reading",
     "source": "S5o protocol (Criteria: 'listed with the direction of the difference, the interval, and whether "
               "their group counts among the groups with advantage'); field names of the stored file",
     "decides": True, "dev_run": "all rows and lists agree"},
    {"topic": "groups with advantage",
     "reading": "a group has advantage unless its group label is a key of decision_s5n.json part_b.s5n."
                "by_scenario_target[<scenario>|<target>].without_advantage; checked against advantage_groups = "
                "groups - listed groups. The group G W14|nonlinear|0.4, listed there with 'not_chosen' (the "
                "'undetermined' group of the S5n label), does not count among the groups with advantage of Q1n "
                "(flag false), as the protocol asks",
     "source": "S5o protocol (Criteria: 'whether their group counts among the groups with advantage of Q1n') "
               "and decision_s5n.json", "decides": True,
     "dev_run": "decided for G W14|nonlinear|0.6 (False) and the groups of the smoke (True); the undetermined group "
                "is not in the smoke"},
    {"topic": "label strings",
     "reading": "'S5o|<scenario>|<target>': '<PASS|FAIL>: Q1 different <d> of <n> slots (equal <e>, open <o>; at "
                "+-0.25 pp equal <e2>), Q2 above <a> of <m> conditions (at most <am>, open <o2>)' at one year with "
                "s = 1; the format is taken from the stored strings, the numbers and the verdict are ours",
     "source": "stored labels_if_gate_passed of the dev run", "decides": True, "dev_run": "4 labels agree"},
    {"topic": "verdict and completeness",
     "reading": "a verdict is computed for every scenario and target with values and compared with the stored one; "
                "whether all conditions and slots of the S5n records have an outcome is checked in 'complete' "
                "(main run: counts equal the totals)",
     "source": "S5o protocol (Complete)", "decides": False,
     "dev_run": "smoke: verdicts for 5 of 54, 4 of 58, 5 of 50 and 5 of 59 conditions (not read)"},
    {"topic": "R6o",
     "reading": "reference jobs: units matched by (dataset, split, seed), common times and settings by label; per "
                "unit and common point correct and changed at kappa 0 and a_hat, compared exactly ('equal'); "
                "'compared' counts these values, 'differ' holds '<dataset>|<split>|<seed>|<time>|<setting>|<field>' "
                "(the stored format of a non-empty list is not known: then only the numbers are compared as such). "
                "Reproduction jobs: every top-level field of both records but elapsed_s, compared as JSON text "
                "(a NaN equals a NaN); the job specifications of repro.json equal those of the S5j jobs.json but "
                "'out'; pass if nothing differs and every reference and reproduction result is present",
     "source": "S5o protocol R6o and config reproduction.rule", "decides": True,
     "dev_run": "288 values of the reference jobs (144 each) and 27 and 28 fields agree with the stored counts"},
    {"topic": "complete",
     "reading": "pass if every job of jobs.json and of repro.json has a result, the totals of the S5n records equal "
                "expected_totals, and (main run) the conditions and slots with an outcome per scenario and target "
                "equal the totals; per_scenario_target holds [conditions with an outcome, slots with an outcome, "
                "total conditions, total M slots]",
     "source": "S5o protocol (Complete) and the stored layout", "decides": True,
     "dev_run": "smoke: pass, [5, 3, 54, 32], [4, 3, 58, 36], [5, 3, 50, 28], [5, 3, 59, 35]"},
    {"topic": "gate entries",
     "reading": "R1o and R2o are R1j and R2j of the S5j check; R4o is the init record, whose counts and source "
                "checks are compared with the S5n files. 'reading' and 'reading_s5j': compared = the number of "
                "distinct conditions and slots in our reading at one year; max_dev_pp = the largest deviation of "
                "the added loss and of M - U (means and interval ends) in our rows at one year (unif, 0.25 and 1) "
                "from decision.json of this run, resp. from the S5j decision; a row without its record there, or a "
                "record there without its row, makes the deviation infinite; pass if max_dev_pp <= 1e-9. Labels "
                "are {} in a smoke run, equal to labels_if_gate_passed in a main run whose gate passes, else {}",
     "source": "S5o protocol, Checks (Readings); the count and the tolerance are ours", "decides": True,
     "dev_run": "31 and 266 agree with the stored counts, deviation 0"},
    {"topic": "S5j same reading",
     "reading": "from the stored conditions (171, Part A and B) and slots (95) of the S5j main decision.json (its "
                "R3j checked them) at one year, unif, 0.25 and 1, with the functions used for S5o; its stored "
                "verdicts (q2 at the 0.1 pp of its plan, slot verdicts at s = 1 at both margins) are compared with "
                "ours",
     "source": "S5o protocol (R5o, Reported)", "decides": True, "dev_run": "12 entries agree"},
    {"topic": "plan against the protocol",
     "reading": "the thresholds, the six points, the label point and the grids are taken from the protocol and "
                "compared with config_used.json",
     "source": "S5o protocol (What is done, Criteria)", "decides": False, "dev_run": "they agree"},
]


# ================================================================================================ R3o
class SplitTally(S5J.Tally):
    """The tally of the S5j check with the Part-B-only items set apart. I route every comparison of a Part-B-only
    quantity, and every evaluation error of a section that derives one, to self.part_b: the unchanged S5j
    functions make these comparisons, I count them there, and they do not enter R3o."""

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
    decision.json; R5o starts from these."""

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


def r3o(args, cfg: dict, smoke: bool, jobs: list, results: dict, dec, notes: list):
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


# ================================================================================================ R5o: S5n records
def target_of(slot: str) -> str:
    """Target of a slot: the last '|' field of its group label (first token), as written."""
    return slot.split(" ")[0].split("|")[-1]


def group_of(slot: str) -> str:
    return slot.split(" ")[0]


def family_of(slot: str) -> str:
    return slot.split(" ")[1]


def cond_key(r: dict) -> tuple:
    return (r["scenario"], r["ks"], r["col"], round(float(r["L"]), 9), r["pair"])


def load(path: Path):
    return json.loads(path.read_text())


def same_json(a, b) -> bool:
    """Equality of two JSON values as text (a NaN equals a NaN)."""
    return json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def s5n_records(t: S5J.Tally, cfg: dict, plan: dict, info: dict, smoke: bool, notes: list) -> dict:
    """From the S5n records, not from the job list: the chosen slots, the rows of the last round, the pairing of every
    chosen M slot with the U it replaces, the totals per scenario and target and the groups with advantage. I check
    them against each other, against expected_totals and against the R4o record of init."""
    src = ROOT / cfg["source_run"]
    dn = load(src / "decision_s5n.json")
    ss = dn["selection_statuses"]
    q = "S5n selections"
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
    hist = dn["pool_signoff"]["history"]
    rnd = hist[-1]["round"]
    conf = load(src / f"confirm_r{rnd}.json")
    rows = conf["rows"]
    q = "S5n last round"
    t.exact(q, f"confirm_r{rnd}.json/round", rnd, conf.get("round"))
    t.exact(q, f"confirm_r{rnd}.json/exceeding is empty", [], conf.get("exceeding"))
    t.exact(q, f"confirm_r{rnd}.json/rows: number as in the history", hist[-1]["conditions"], len(rows))
    t.exact(q, "decision_s5n.json/gate/pass", True, dn["gate"].get("pass"))
    t.exact(q, "decision_s5n.json/gate/status", "confirmed", dn["gate"].get("status"))

    # the rows hold the chosen slots, each once
    q = "S5n records: slots of the last round against the chosen slots"
    held = Counter((r["scenario"], sl) for r in rows for sl in r["slots"])
    want = set(chosen)
    for s in sorted(want):
        t.exact(q, f"chosen {s[0]} {s[1]}: held by a row", True, s in held)
    for s in sorted(held):
        t.exact(q, f"row slot {s[0]} {s[1]}: chosen", True, s in want)
        t.exact(q, f"row slot {s[0]} {s[1]}: held once", 1, held[s])

    # the pairing of every chosen M slot with the U at node u that it replaces
    q = "S5n records: pairing of M slots with the U they replace"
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
            notes.append(S5J.note("targets", f"S5n row {cond_key(r)}: slots of {len(tgs)} targets; counted in each",
                                  True))
        for tg in tgs:
            totals.setdefault(f"{r['scenario']}|{tg}", [0, 0])[0] += 1
    for sc, sl in pairs:
        totals.setdefault(f"{sc}|{target_of(sl)}", [0, 0])[1] += 1
    exp_src = "config_used.json"
    expected = cfg.get("expected_totals")
    if expected is None:
        expected, exp_src = plan.get("expected_totals", {}), "experiments/S5o_config.json"
        notes.append(S5J.note("totals", "config_used.json of the run has no expected_totals; they are taken from "
                              "experiments/S5o_config.json", False))
    expected = {k: v for k, v in expected.items() if k != "note"}
    q = "S5n records: totals per scenario and target"
    for k in sorted(set(totals) | set(expected)):
        t.exact(q, f"{k}: [conditions, M slots] against expected_totals ({exp_src})", totals.get(k), expected.get(k))
    t.exact(q, "all conditions = rows of the last round", len(rows), sum(v[0] for v in totals.values()))
    t.exact(q, "all M slots = chosen M slots", sum(1 for s in chosen if family_of(s[1]) == "M"),
            sum(v[1] for v in totals.values()))
    exp_init = info.get("expected_per_scenario_target")
    if exp_init is not None:
        t.exact(q, "run_info_init.json/expected_per_scenario_target",
                {k: {"conditions": v[0], "slots": v[1]} for k, v in totals.items()}, exp_init)

    # groups with advantage
    q = "S5n records: groups with advantage"
    bst = dn["part_b"]["s5n"]["by_scenario_target"]
    without = {}
    for k, v in bst.items():
        without[k] = set(v.get("without_advantage", {}))
        t.exact(q, f"{k}: groups = groups of the selections", len(groups_of_target.get(k, ())), v.get("groups"))
        t.exact(q, f"{k}: advantage_groups = groups - groups without advantage", v.get("groups", 0) - len(without[k]),
                v.get("advantage_groups"))
        for grp in sorted(without[k]):
            t.exact(q, f"{k}: {grp} (without advantage) is a group of the selections", True,
                    grp in groups_of_target.get(k, ()))

    # the R4o record of init against the S5n files
    r4 = info.get("R4o", {})
    q = "R4o record of init against the S5n files"
    t.exact(q, "R4o/conditions", len(rows), r4.get("conditions"))
    t.exact(q, "R4o/slots", sum(held.values()), r4.get("slots"))
    t.exact(q, "R4o/chosen_slots_of_the_selections", len(chosen), r4.get("chosen_slots_of_the_selections"))
    t.exact(q, "R4o/slots_equal_chosen", set(held) == want and len(want) == len(chosen), r4.get("slots_equal_chosen"))
    t.exact(q, "R4o/slots_held_once", all(n == 1 for n in held.values()), r4.get("slots_held_once"))
    t.exact(q, "R4o/source_status", dn["gate"].get("status"), r4.get("source_status"))
    checks = cfg.get("source_checks") or plan.get("source_checks", {})
    passed = {"gate": dn["gate"].get("pass")}
    for name, rel in checks.items():
        if name != "gate":
            f = src / rel
            passed[name] = load(f).get("pass") if f.exists() else None
    t.exact(q, "R4o/source_checks_passed", passed, r4.get("source_checks_passed"))
    t.exact(q, "source_state/selected_round", rnd, info.get("source_state", {}).get("selected_round"))

    # the subset of a smoke run
    if smoke:
        sg = set(cfg["smoke"]["groups"])
        rows_run = [r for r in rows if any(group_of(sl) in sg for sl in r["slots"])]
        chosen_run = [s for s in chosen if group_of(s[1]) in sg]
        pairs_run = {k: v for k, v in pairs.items() if group_of(k[1]) in sg}
    else:
        rows_run, chosen_run, pairs_run = rows, chosen, pairs
    return {"rows": rows, "rows_run": rows_run, "chosen": chosen, "chosen_run": chosen_run, "pairs": pairs,
            "pairs_run": pairs_run, "totals": totals, "expected": expected, "without": without, "round": rnd,
            "summary": {"source_run": cfg["source_run"], "round": rnd, "rows": len(rows), "chosen_slots": len(chosen),
                        "M_slots_paired": len(pairs), "totals": totals, "expected_totals_from": exp_src,
                        "rows_for_this_run": len(rows_run), "chosen_slots_for_this_run": len(chosen_run),
                        "M_slots_for_this_run": len(pairs_run),
                        "smoke_groups": sorted(cfg["smoke"]["groups"]) if smoke else None}}


def run_against_s5n(t: S5J.Tally, rec: dict, jobs: list, smoke: bool) -> dict:
    """The run's conditions and slots against the S5n records (the smoke subset in a smoke run). Returns the job
    name of every row of the run."""
    cells = [j for j in jobs if j["part"] != "ref"]
    run_slots = Counter((j["scenario"], sl) for j in cells for sl in j["slots"])
    q = "slots of the run against the chosen slots of S5n"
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
    for k, j in by_key.items():
        t.exact(q, f"job {j['name']}: a row of the last round" + (" in the smoke groups" if smoke else ""), True,
                k in row_keys)
    return name_of


# ================================================================================================ R5o: the reading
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


# ================================================================================================ R5o: gate facts
def r6o(t: S5J.Tally, run: Path, cfg: dict, plan: dict, jobs: list, results: dict) -> dict:
    """R6o from the stored files: the reference jobs against the S5j reference jobs, the reproduction jobs against
    the stored S5j jobs."""
    rp = cfg.get("reproduction") or plan.get("reproduction", {})
    s5j = ROOT / rp.get("s5j_run", S5J_MAIN_RUN)
    q = "R6o inputs"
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


def complete_entry(run: Path, jobs: list, results: dict, rec: dict, at_label: dict, smoke: bool) -> dict:
    """complete: every job and reproduction job has a result; the totals of the S5n records are those of the plan;
    in a main run every condition and slot of the S5n records has an outcome."""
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


# ================================================================================================ R5o
def r5o(cfg: dict, plan: dict, info: dict, smoke: bool, jobs: list, results: dict, D, dec: dict, r1j_pass, r2j_pass,
        run: Path, notes: list):
    """R5o and the gate entries that are checks of facts, against decision_s5o.json."""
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
    t.exact(q, "part_a/kappa", [0, 1], cfg.get("part_a", {}).get("kappa"))

    rec = s5n_records(t, cfg, plan, info, smoke, notes)
    name_of = run_against_s5n(t, rec, jobs, smoke)
    values = own_values(D, POINT_TIMES)
    # protocol: the forest rms at every point is the one-year value under unif
    e1y = {n: c["e_forest_lsb"] for n, c in values[LABEL_POINT[0]][0].items()}
    order = list(D.cfg4["datasets"])                  # the dataset order of E4 (its config)

    # the pairing of the S5n records is the pairing of the slot values
    q = "slot values against the pairing of the S5n records"
    slots_1y = values[LABEL_POINT[0]][1]
    for (sc, sl), (m_row, u_row) in sorted(rec["pairs_run"].items()):
        v = slots_1y.get((sc, sl))
        t.exact(q, f"{sc} {sl}: [M, pair of M, U, pair of U]", [m_row["ks"], m_row["pair"], u_row["ks"], u_row["pair"]],
                None if v is None else [v["M"], v["pair_M"], v["U"], v["pair_U"]])

    # the reading at the six points, per scenario and target, from the S5n records and our values
    rows_by, slots_by = {}, {}
    for r in rec["rows_run"]:
        for tg in sorted({target_of(sl) for sl in r["slots"]}):
            rows_by.setdefault(f"{r['scenario']}|{tg}", []).append(r)
    for sc, sl in sorted(rec["pairs_run"]):
        slots_by.setdefault(f"{sc}|{target_of(sl)}", []).append((sc, sl))
    points = {}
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
                points[pk][key] = point_entry("S5o", tl, nz, cs, ss, e1y, lambda g, wo=wo: g not in wo, order)
    label_pk = f"{LABEL_POINT[0]}|{LABEL_POINT[1]}"
    per_target = points[label_pk]
    labels = {f"S5o|{k}": label_of(v) for k, v in per_target.items()}

    # the cell jobs of the extended R3o (to be run with --names ... --all-units), from our reading at the label point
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
    r6, a_hat_dev = r6o(t, run, cfg, plan, jobs, results)
    comp = complete_entry(run, jobs, results, rec, per_target, smoke)
    gate = {"R1o": bool(r1j_pass), "R2o": bool(r2j_pass), "R4o": bool(info.get("R4o", {}).get("pass")), "R6o": r6,
            "complete": comp, "reading": reading_entry(points, dec), "reading_s5j": reading_entry(s5j_reading, dj)}
    # protocol: R1o, R2o, R4o and R6o pass, the run is complete and the readings agree
    gate["pass"] = bool(gate["R1o"] and gate["R2o"] and gate["R4o"] and r6["pass"] and comp["pass"]
                        and gate["reading"]["pass"] and gate["reading_s5j"]["pass"])

    path = run / "decision_s5o.json"
    stored = load(path) if path.exists() else None
    if stored is None:
        t.exact("decision_s5o.json", "present", True, False)
    else:
        known = {"gate", "labels", "labels_if_gate_passed", "per_scenario_target", "points", "s5j_same_reading",
                 "pass_rule", "end_jst"}
        other = sorted(k for k in stored if k not in known)
        if other:
            notes.append(S5J.note("decision_s5o.json", f"sections that this check does not know and did not "
                                  f"compare: {other}", False))
        compare(t, "gate", "gate", gate, stored.get("gate"))
        compare_points(t, "points", "points", points, stored.get("points"))
        compare_points(t, "per scenario and target (= the label point)", "per_scenario_target", per_target,
                       stored.get("per_scenario_target"))
        compare_points(t, "S5j same reading", "s5j_same_reading", s5j_reading, stored.get("s5j_same_reading"))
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
    return t, {"s5n_records": rec["summary"], "gate": gate, "a_hat_max_dev_R6o": a_hat_dev,
               "per_scenario_target": per_target, "points": points, "s5j_same_reading": s5j_reading,
               "dataset_order_of_E4": order,
               "labels_if_gate_passed": labels, "labels": {} if (smoke or not gate["pass"]) else labels,
               "extended_r3o": {"per_scenario_target": extended, "names": extended_names,
                                "option": "--names " + ",".join(extended_names) + " --all-units"},
               "interval_ends_on_a_margin_or_threshold": ends, "decision_s5o_present": stored is not None}


# ================================================================================================ main
def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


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
    ap = argparse.ArgumentParser(description="S5o independent check (R3o and R5o)")
    ap.add_argument("--run", required=True, help="results/S5o_<stamp>")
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
    cfg = load(run / "config_used.json")
    info = load(run / "run_info_init.json")
    smoke = bool(info.get("smoke", run.name.endswith("_smoke")))
    jobs = load(run / "jobs.json")["jobs"]
    notes = []

    plan = load(ROOT / "experiments" / "S5o_config.json")
    if plan != cfg:
        notes.append(S5J.note("plan", "config_used.json of the run differs from experiments/S5o_config.json at "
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

    # ------------------------------------------------------------------------------------------ R3o
    tally, D, summary, r1j, from_pools, absence = r3o(args, cfg, smoke, jobs, results, dec, notes)
    part_b_notes = [n for n in notes if n.get("topic") in PART_B_NOTE_TOPICS]
    notes = [n for n in notes if n.get("topic") not in PART_B_NOTE_TOPICS]
    n_cmp = sum(e["compared"] for e in tally.q.values())
    n_pb = sum(e["compared"] for e in tally.part_b.q.values())
    ok3 = bool(tally.n_mismatched == 0 and complete and n_cmp > 0)

    # ------------------------------------------------------------------------------------------ R5o
    t5, res5 = S5J.Tally(), None
    if D is None:
        t5.exact("evaluation errors", "R5o", "no decision.json: the values of the check are not there", None)
    else:
        try:
            t5, res5 = r5o(cfg, plan, info, smoke, jobs, results, D, dec, (r1j or {}).get("pass"),
                           (summary or {}).get("r2j_pass"), run, notes)
        except Exception as exc:  # noqa: BLE001  (a part that cannot be evaluated counts as a mismatch)
            t5.exact("evaluation errors", "R5o", f"{type(exc).__name__}: {exc}", None)
    n5 = sum(e["compared"] for e in t5.q.values())
    ok5 = bool(t5.n_mismatched == 0 and n5 > 0 and res5 is not None and res5["decision_s5o_present"] and complete)

    n_findings = len(notes)
    readings = [{"kind": "reading", "topic": r["topic"], "note": f"{r['reading']} [{r['source']}]",
                 "result_depends_on_reading": r["decides"], "dev_run_20261215_2132": r["dev_run"]} for r in READINGS]
    readings_s5j = [{"kind": "reading of the S5j check", "topic": r["topic"], "note": f"{r['reading']} [{r['source']}]",
                     "result_depends_on_reading": r["decides"]} for r in S5J.READINGS]
    rules = [{"kind": "rule of the protocol", "topic": r["topic"], "note": f"{r['rule']} [{r['source']}]",
              "dev_run_20261215_2132": r["dev_run"]} for r in PROTOCOL_RULES]

    out = {"check": "R3o and R5o", "experiment": "S5o", "run": str(args.run), "smoke": smoke,
           "date_jst": S5J.now_jst().isoformat(timespec="seconds"), "pass": bool(ok3 and ok5),
           "R3o": {"pass": ok3, "complete": complete, "values_compared": n_cmp, "values_mismatched": tally.n_mismatched,
                   "quantities": tally.q, "mismatches": tally.mismatches,
                   "part_b_only_set_apart": {
                       "values": n_pb, "mismatched": tally.part_b.n_mismatched,
                       "why": "these items exist only with Part B jobs (S5o protocol R3o: no Part B by design); the "
                              "unchanged S5j functions made the comparisons, which are counted here and not in R3o; "
                              "their absence is checked under 'absence of Part B'",
                       "quantities": tally.part_b.q, "mismatches": tally.part_b.mismatches, "notes": part_b_notes},
                   "absence_of_part_b": absence,
                   "from_pools": from_pools, "from_counts": summary, "r1j": r1j,
                   "s5j_check_file_sha256": sha256_of(S5J_CHECK)},
           "R5o": {"pass": ok5, "values_compared": n5, "values_mismatched": t5.n_mismatched, "quantities": t5.q,
                   "mismatches": t5.mismatches, **(res5 or {})},
           "tolerances": {"S5j check": {"means": S5J.TOL_MEAN, "intervals": S5J.TOL_CI, "a_hat": S5J.TOL_AHAT,
                                        "level_means_lsb": S5J.TOL_LEVEL, "error_sums_relative": S5J.TOL_SUM,
                                        "counts_labels_flags": "exact"},
                          "R5o": {"numbers": TOL, "counts_verdicts_labels_R6o": "exact"}},
           "notes": notes + rules + readings + readings_s5j,
           "modules_imported": {m: m in sys.modules for m in FORBIDDEN},
           "seconds": round(time.time() - t_start, 1)}
    out_path = Path(args.out) if args.out else run / "independent_check.json"
    S5J.write_json(out_path, S5J._plain(out), indent=1)

    print(f"S5o independent check (R3o, R5o) of {args.run}{' (smoke)' if smoke else ''}")
    fp = from_pools
    print(f"  R3o, from the pools: {sum(1 for p in fp['jobs'] if p['part'] == 'ref')} ref jobs and "
          f"{fp['cell_jobs_recomputed']} of {fp['cell_jobs_in_run']} cell jobs ({fp['selection']}), units: "
          f"{fp['units_rule']}; classes (read law, node, encoding) {len(fp['classes_recomputed'])} of "
          f"{len(fp['classes_in_run'])} ({fp['seconds']:.0f} s)")
    print_tally(tally)
    print(f"  Part-B-only items of the S5j check, set apart ({n_pb} values, {tally.part_b.n_mismatched} of them "
          "differ from what the S5j check expects of a run with Part B):")
    print_tally(tally.part_b, "      ")
    print_mismatches(tally, "R3o")
    print("  R5o:")
    print_tally(t5)
    print_mismatches(t5, "R5o")
    if res5 is not None:
        print("  ours per point and scenario-target: verdict; Q1 +-0.5 / +-0.25 (equal/open/different); Q2 0.25 / 0.1 "
              "(at_most/open/above); point estimates within 0.25 pp")
        blocks = [("S5o", pk, b) for pk, b in res5["points"].items()] + \
                 [("S5j", pk, b) for pk, b in res5["s5j_same_reading"].items()]
        for src, pk, block in blocks:
            for k, v in block.items():
                c = [v[f"Q1_within_{m:g}pp"] for m in Q1_MARGINS] + [v[f"Q2_at_most_{x:g}pp"] for x in Q2_THRESHOLDS]
                print(f"    {src} {pk} {k}: {v['verdict']}, {v['slots']} slots, {v['conditions']} conditions; "
                      + "; ".join("/".join(str(n) for n in d.values()) for d in c)
                      + f"; {v[f'Q2_point_estimates_within_{POINT_PP:g}pp']}/{v['conditions']}")
        g = res5["gate"]
        print(f"  gate (ours): R1o {g['R1o']}, R2o {g['R2o']}, R4o {g['R4o']}, R6o {g['R6o']['pass']}, complete "
              f"{g['complete']['pass']} {g['complete']['per_scenario_target']}, pass {g['pass']}; labels (ours): "
              f"{json.dumps(res5['labels'])}")
        print(f"  interval ends on a margin or threshold: {res5['interval_ends_on_a_margin_or_threshold']}")
        print(f"  extended R3o (after the main run), {len(res5['extended_r3o']['names'])} cell jobs: "
              f"{res5['extended_r3o']['option']}")
    for nt in notes[:n_findings]:
        print(f"  note ({nt['topic']}): {nt['note']}")
    print(f"  {len(PROTOCOL_RULES)} rules of the protocol applied, {len(READINGS)} readings of this check and "
          f"{len(S5J.READINGS)} of the S5j check are listed in {out_path.name} (notes)")
    if not complete:
        print("  the run is not complete (jobs or decision.json missing): R3o cannot pass")
    print(f"  R3o: {n_cmp} values compared, {tally.n_mismatched} differ; Part-B-only items set apart: {n_pb}")
    print(f"  R5o: {n5} values compared, {t5.n_mismatched} differ")
    print(f"R3o: {'PASS' if ok3 else 'FAIL'}; R5o: {'PASS' if ok5 else 'FAIL'} ({out['seconds']} s; "
          f"written {out_path})")
    return 0 if (ok3 and ok5) else 1


if __name__ == "__main__":
    raise SystemExit(main())
