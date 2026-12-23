"""S5s check R7s: independent check of what the S5s step adds to the S5k step.

I wrote this check from experiments/S5s_protocol.md, experiments/S5s_config.json, experiments/S5k_protocol.md,
experiments/S5k_config.json, the S5k independent check (for the definitions of its counts and quartiles), and the
layouts of stored records (the S5k run, the S5p source runs and a smoke run of S5s). I did not read or import
experiments/S5s_tolerance.py or experiments/S5k_sensitivity.py.

    python3 experiments/S5s_independent/s5s_independent_check.py --run results/S5s_<form>_<stamp>[_smoke] [--out FILE]

It writes <run>/independent_check_s5s.json (or FILE), prints a short summary and exits with code 0 only if every
value agrees. JSON arithmetic only: no simulation, no pool evaluation, a few seconds.

What I recompute from the stored files, and compare with what the run stored:
  header        the form and the source run of the run, the smoke flag, the plan in config_used.json (the S5k plan
                with only s5i_run and s5i_smoke_run replaced by the S5p run of the form), run_info.json.
  R6s           from the S5p run: its form, its status, its gate and the checks named in the plan; the final conditions
                (rows of confirm_r<round>.json), distinct, holding exactly the chosen slots of decision_s5p.json, each
                once; the S5k run: its gate and its independent check. Compared with every entry of gate.R6s.
  conditions    the conditions of conditions.json against the final conditions of the S5p run (all of them, or the
                first smoke.max_conditions in a smoke run), by position, on identity and on the fields copied from
                the row (scenario, ks, col, L, pair, slots, read).
  pairing       the pairing with the S5k run by identity (scenario, ks, col, L, pair): the numbers of shared and new
                conditions, and the list new_conditions (by position: the order of the run).
  R5s           every shared condition against its S5k record: numbers within the relative tolerance of the plan
                (against the larger of 1 and the two magnitudes), flags, strings and list lengths equal, NaN equal to
                NaN, infinities equal, a value on one side only is a mismatch; the top-level slots are not compared,
                but I count the conditions whose slot lists differ. Compared with gate.R5s.
  subsets       every count and quartile of subsets (all, shared_with_s5k, new, new_M, new_U) from the records of the
                run, with the definitions of the S5k decision.
  detail        new_conditions_detail: every value listed with every new condition, by position.
  criteria      the three conditions of the restatement over all conditions of the run, with their counts.
  s5k_run_all   the same over the conditions of the S5k run; and, as a cross check, this summary against the S5k
                decision.json for the quantities both hold.
  summary       my summary over all conditions of the run against decision.json of the run, for the quantities both
                hold; my result against gate.summary_equals_the_s5k_decision.
  decision_json the rest of decision.json of the run from conditions.json (per scenario and family, per programming
                temperature, per node, the slot ratios, the maxima of the R1k and R3k deviations and the gate flags
                that follow from them, the labels in the S5k format). R2k values and the counts of amendment 2 need
                the S5i functions; I compare them with the plan only.
  gate          gate.R1s, R2s, R3s against the passes in decision.json, gate.pass, and the labels.

A part that cannot be evaluated counts as a mismatch. I store the first 100 mismatches and count all of them.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PLAN_S5S = ROOT / "experiments" / "S5s_config.json"
PLAN_S5K = ROOT / "experiments" / "S5k_config.json"
NOT_READ = ["experiments/S5s_tolerance.py", "experiments/S5k_sensitivity.py"]
TOL_DEC = 1e-9                     # counts exact, numbers of the decision files within 1e-9 relative
MAX_STORED = 100
GROUPS = [("C", "U"), ("C", "M"), ("G", "U"), ("G", "M")]
NODES = ("dac_remap", "supply")
TEMPS = (-40.0, 27.0, 85.0)
SUBSETS = ("all", "shared_with_s5k", "new", "new_M", "new_U")
ABSENT = "(absent)"
TAG = re.compile(r"^([a-z]+?)(m40|27|85)(?:_v(\d+))?$")

# The points the protocol and the plan leave open, and how I read them. Printed into the output.
READINGS = [
    {"topic": "final conditions of the S5p run",
     "reading": "the rows of confirm_r<selected_round>.json named by state.json; a smoke run holds the first "
                "smoke.max_conditions of them, in that order"},
    {"topic": "chosen slots",
     "reading": "decision_s5p.json selection_statuses.groups: for a group key '<scenario>|<group>' every node of U "
                "and M whose status is 'chosen' gives the slot '<group> <U or M> <node>' of that scenario; a row's "
                "slot is (row scenario, slot string)"},
    {"topic": "source checks",
     "reading": "gate: decision_s5p.json gate.pass is true and gate.status is 'confirmed'; R7p, R8p, R10p, R11p: the "
                "field 'pass' of the files named in the plan is true; S5k: decision.json gate.pass and "
                "independent_check.json pass"},
    {"topic": "R5s tolerance",
     "reading": "|a - b| <= tolerance_rel * max(1, |a|, |b|); ints and floats are both numbers; a bool is a flag "
                "and never equal to a number; lists element by element by position (the lists of a record, such as "
                "the factor grid and the factors of the scenario, have an order fixed by the S5k plan)"},
    {"topic": "R5s counts",
     "reading": "values: every leaf compared, every key present on one side only and the length of every list; "
                "numbers: leaves that are numbers on both sides and the list lengths (the protocol)"},
    {"topic": "decision quartiles",
     "reading": "numpy percentiles 25/50/75 (linear), minimum and maximum over the finite values; n their number; "
                "null if there is none (the S5k decision). A subset with no condition is null as a whole"},
    {"topic": "update threshold",
     "reading": "within: model_over_L <= 1 and pool_over_L <= 1 (centred); within_one_sided the same with the "
                "one-sided values; worst_over_L the largest centred model or pool value over L"},
    {"topic": "activation-energy spread",
     "reading": "sigma_meV over ea.tolerated, smallest_span_K over ea.smallest_span.span_K; tolerating the "
                "literature value: sigma >= literature_sigma_meV; all three over the conditions with an "
                "activation-energy record (ea not null in conditions.json); conditions_with_a_record is their "
                "number; a condition without a record has null spread and span in new_conditions_detail"},
    {"topic": "temperature factor",
     "reading": "linear read: the copied field read is null; pair_with_two_temperatures from the tags of the "
                "binding pair; within_at_own_pair (and in decision.json not_feasible_at_own_pair and the quartiles "
                "of the worst value at the own pair) over the pairs with two temperatures; within at every factor: "
                "all_scenario_factors_within is true"},
    {"topic": "tolerated factor range, replica-array difference",
     "reading": "over all conditions of the subset (not only the linear-read ones); not_within_at_factor_1 counts "
                "a null tolerated range"},
    {"topic": "shared conditions in subsets",
     "reading": "the values of the shared conditions are those of the run's records (equal to the S5k records "
                "when R5s passes)"},
    {"topic": "new_conditions",
     "reading": "the name '<scenario> <ks> <col> <L> <pair>' (single spaces; L as the shortest decimal, Python's "
                "repr); new_conditions and new_conditions_detail by position (order of the run)"},
    {"topic": "new_conditions_detail",
     "reading": "per new condition: r_tolerated = update.r_tolerated, sigma_meV = ea.tolerated.sigma_meV, "
                "smallest_span_K = ea.smallest_span.span_K, factor_low / factor_high from factor.tolerated (null if "
                "the range is null), and per device option factor.options.<o>.all_scenario_factors_within"},
    {"topic": "criteria",
     "reading": "over all conditions of the run: (i) within (centred, model and pool) at the thresholds of the plan "
                "block, holds if equal to the number of conditions; (ii) the count tolerating the literature spread "
                "over the conditions with an activation-energy record, holds if 0; (iii) within at every factor of the "
                "scenario per option, holds if the first named option has 0 and 2 x the count of the second is "
                "smaller than the number of conditions; all_hold = (i) and (ii) and (iii)"},
    {"topic": "updates in the first year",
     "reading": "ceil(|ln a(1 y)| / -ln(1 - r)) with a(1 y) of the stored points of the S5p rows of the run"},
    {"topic": "gate.pass and labels",
     "reading": "gate.pass = R1s and R2s and R3s and R5s and R6s and the summary equals the decision; labels are "
                "the S5k labels of decision.json under 'S5s|<form>|Q1k|r=...', 'S5s|<form>|Q2k', 'S5s|<form>|Q3k', "
                "and empty unless the gate passes"},
]


class Alt:
    """Two or more readings of a value that the protocol does not fix: (label, value)."""

    def __init__(self, *options):
        self.options = list(options)


# ------------------------------------------------------------------------------------------------ comparison
def is_num(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def scalar_eq(s, m, rel: float, floor: bool) -> bool:
    if s is None or m is None:
        return s is None and m is None
    if isinstance(s, bool) or isinstance(m, bool):
        return isinstance(s, bool) and isinstance(m, bool) and s == m
    if isinstance(s, str) or isinstance(m, str):
        return isinstance(s, str) and isinstance(m, str) and s == m
    if is_num(s) and is_num(m):
        if isinstance(s, int) and isinstance(m, int):
            return s == m
        a, b = float(s), float(m)
        if math.isnan(a) or math.isnan(b):
            return math.isnan(a) and math.isnan(b)
        if math.isinf(a) or math.isinf(b):
            return a == b
        scale = max(1.0, abs(a), abs(b)) if floor else max(abs(a), abs(b))
        return abs(a - b) <= rel * scale
    return False


def rel_dev(s, m) -> float:
    a, b = float(s), float(m)
    if not (math.isfinite(a) and math.isfinite(b)):
        return 0.0
    return abs(a - b) / max(1.0, abs(a), abs(b))


class Walk:
    """The result of one tree comparison: counts, the largest relative deviation, the differences and readings."""

    def __init__(self):
        self.values = self.numbers = self.lengths = 0
        self.largest = 0.0
        self.diffs: list = []
        self.readings: list = []

    def merge(self, o: "Walk"):
        self.values += o.values
        self.numbers += o.numbers
        self.lengths += o.lengths
        self.largest = max(self.largest, o.largest)
        self.diffs += o.diffs
        self.readings += o.readings


def walk(s, m, path: tuple, w: Walk, rel: float, floor: bool, skip_top=(), depth: int = 0) -> None:
    """Compare the stored tree s with mine m. Dicts by key (a key on one side only is a difference), lists by
    position, scalars with scalar_eq. skip_top: keys left out at the top level of this comparison (depth 0)."""
    if isinstance(m, Alt):
        tried = []
        for label, v in m.options:
            w2 = Walk()
            walk(s, v, path, w2, rel, floor, depth=depth)
            tried.append((label, w2))
            if not w2.diffs:
                break
        label, best = next(((lb, x) for lb, x in tried if not x.diffs), tried[0])
        w.merge(best)
        w.readings.append({"path": path_str(path), "reading": label if not best.diffs else "none agrees",
                           "readings_tried": [lb for lb, _ in tried]})
        return
    if isinstance(s, dict) and isinstance(m, dict):
        keys = list(s.keys()) + [k for k in m.keys() if k not in s]
        for k in keys:
            if depth == 0 and k in skip_top:
                continue
            if k not in m:
                w.values += 1
                w.diffs.append((path + (k,), s[k], ABSENT, "present only in the stored file"))
            elif k not in s:
                w.values += 1
                w.diffs.append((path + (k,), ABSENT, m[k], "absent from the stored file"))
            else:
                walk(s[k], m[k], path + (k,), w, rel, floor, depth=depth + 1)
        return
    if isinstance(s, list) and isinstance(m, (list, tuple)):
        w.lengths += 1
        if len(s) != len(m):
            w.diffs.append((path + ("len",), len(s), len(m), "list lengths differ"))
        for i in range(min(len(s), len(m))):
            walk(s[i], m[i], path + (i,), w, rel, floor, depth=depth + 1)
        return
    if isinstance(s, (dict, list)) or isinstance(m, (dict, list, tuple)):
        w.values += 1
        w.diffs.append((path, short(s), short(m), "types differ"))
        return
    w.values += 1
    if is_num(s) and is_num(m):
        w.numbers += 1
        w.largest = max(w.largest, rel_dev(s, m))
    if not scalar_eq(s, m, rel, floor):
        w.diffs.append((path, s, m, "values differ"))


def short(x):
    if isinstance(x, (dict, list, tuple)):
        return f"({type(x).__name__} of {len(x)})"
    return x


def path_str(path) -> str:
    out = ""
    for k in path:
        out += f"[{k}]" if isinstance(k, int) else (f".{k}" if out else str(k))
    return out


def plain(x):
    if isinstance(x, Alt):
        return {"readings": [[lb, plain(v)] for lb, v in x.options]}
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    if isinstance(x, float) and not math.isfinite(x):
        return repr(x)
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return plain(x.item())
    return x


class Report:
    """Values compared and mismatches per part."""

    def __init__(self):
        self.parts: dict = {}
        self.mismatches: list = []
        self.n_mis = 0
        self.notes: list = []
        self.readings_met: list = []

    def part(self, name: str) -> dict:
        return self.parts.setdefault(name, {"values": 0, "numbers": 0, "list_lengths": 0, "mismatches": 0})

    def miss(self, part: str, path, stored, mine, why: str) -> None:
        self.part(part)["mismatches"] += 1
        self.n_mis += 1
        if len(self.mismatches) < MAX_STORED:
            self.mismatches.append({"part": part, "path": path if isinstance(path, str) else path_str(path),
                                    "stored": plain(short(stored)), "ours": plain(short(mine)), "why": why})

    def compare(self, part: str, path: tuple, stored, mine, rel: float = TOL_DEC, floor: bool = False) -> Walk:
        w = Walk()
        walk(stored, mine, path, w, rel, floor)
        self.add(part, w)
        return w

    def add(self, part: str, w: Walk) -> None:
        p = self.part(part)
        p["values"] += w.values
        p["numbers"] += w.numbers
        p["list_lengths"] += w.lengths
        for path, s, m, why in w.diffs:
            self.miss(part, path, s, m, why)
        for r in w.readings:
            if r["reading"] != r["readings_tried"][0]:
                self.readings_met.append({"part": part, **r})

    def flag(self, part: str, path: str, stored, mine) -> None:
        """One scalar compared exactly (a count, a flag or a string)."""
        p = self.part(part)
        p["values"] += 1
        if not scalar_eq(stored, mine, 0.0, False):
            self.miss(part, path, stored, mine, "values differ")


# ------------------------------------------------------------------------------------------------ records
def load(p: Path):
    return json.loads(p.read_text())


def tag_temp(tag: str) -> float:
    m = TAG.match(tag)
    if not m:
        raise ValueError(f"PVT tag not understood: {tag}")
    return -40.0 if m.group(2) == "m40" else float(m.group(2))


def pair_temps(pair: str):
    tp, tr = pair.split(">")
    return tag_temp(tp), tag_temp(tr)


def ident(x: dict) -> tuple:
    return (x["scenario"], x["ks"], x["col"], float(x["L"]), x["pair"])


def ident_str(i: tuple) -> str:
    return f"{i[0]} {i[1]} {i[2]} {i[3]!r} {i[4]}"


def parse_ident(s: str) -> tuple:
    parts = s.split(" ")
    if len(parts) != 5:
        raise ValueError(f"entry not understood: {s!r}")
    return (parts[0], parts[1], parts[2], float(parts[3]), parts[4])


def quart(values):
    v = [float(x) for x in values if x is not None and is_num(x) and math.isfinite(x)]
    if not v:
        return None
    return {"n": len(v), "min": min(v), "q1": float(np.percentile(v, 25)), "median": float(np.percentile(v, 50)),
            "q3": float(np.percentile(v, 75)), "max": max(v)}


class Info:
    """What the summaries need from one condition record."""

    def __init__(self, rec: dict):
        self.rec = rec
        parts = rec["ks"].split("|")
        self.scn, self.fam, self.node = rec["scenario"], parts[0], parts[1]
        self.slots = list(rec.get("slots") or [])
        self.linear = rec["read"] is None
        tp, tr = pair_temps(rec["pair"])
        self.two = tp != tr
        self.per_r = rec["update"]["per_r"]
        self.r_tol = rec["update"]["r_tolerated"]
        ea = rec.get("ea")
        self.has_ea = ea is not None            # an activation-energy record is stored
        ea = ea or {}
        self.tol = ea.get("tolerated")
        self.sigma = None if self.tol is None else self.tol["sigma_meV"]
        self.small = ea.get("smallest_span")
        self.span = None if self.small is None else self.small["span_K"]
        self.span_tp = None if self.small is None else self.small["t_prog_c"]
        f = rec["factor"]
        self.trange = f["tolerated"]
        self.opt = f["options"]
        self.diff = f["replica_array_difference_K"]


def subset_summary(infos: list, plan_k: dict):
    """The block of decision_s5s.json for one subset, with the definitions of the S5k decision."""
    if not infos:
        return None
    pt = plan_k["pcm_temperature"]
    lit = float(pt["literature_sigma_meV"])
    upd = {}
    for r in plan_k["update_thresholds_r"]:
        key = str(r)
        mo = [s.per_r[key]["model_over_L"] for s in infos]
        po = [s.per_r[key]["pool_over_L"] for s in infos]
        m1 = [s.per_r[key]["model_over_L_one_sided"] for s in infos]
        p1 = [s.per_r[key]["pool_over_L_one_sided"] for s in infos]
        upd[key] = {"within": sum(a <= 1.0 and b <= 1.0 for a, b in zip(mo, po)),
                    "within_one_sided": sum(a <= 1.0 and b <= 1.0 for a, b in zip(m1, p1)),
                    "worst_over_L": max(mo + po)}
    tf = {}
    for name in pt["options"]:
        tf[name] = {}
        for kind, lin in (("linear_read", True), ("nonlinear_read", False)):
            cs = [s for s in infos if s.linear == lin]
            two = [s for s in cs if s.two]
            tf[name][kind] = {
                "conditions": len(cs), "pair_with_two_temperatures": len(two),
                "within_at_own_pair": sum(bool(s.opt[name]["own_pair"]["within"]) for s in two),
                "within_at_every_factor_of_the_scenario": sum(s.opt[name]["all_scenario_factors_within"] is True
                                                              for s in cs)}
    tol = [s for s in infos if s.trange is not None]
    # the protocol: the activation-energy part runs over the conditions with an activation-energy record (ea not
    # null in conditions.json)
    ae = [s for s in infos if s.has_ea]
    return {
        "conditions": len(infos),
        "by_scenario_and_family": {f"{c} {f}": sum(s.scn == c and s.fam == f for s in infos) for c, f in GROUPS},
        "update_threshold": upd,
        "r_tolerated": quart([s.r_tol for s in infos]),
        "ea_in_cell_budget": {
            "conditions_with_a_record": len(ae),
            "sigma_meV": quart([s.sigma for s in ae]),
            "tolerating_literature_sigma": sum(s.sigma is not None and s.sigma >= lit for s in ae),
            "smallest_span_K": quart([s.span for s in ae])},
        "temperature_factor": tf,
        "tolerated_factor_range": {
            "not_within_at_factor_1": len(infos) - len(tol),
            "low": quart([s.trange["low"] for s in tol]), "high": quart([s.trange["high"] for s in tol]),
            "low_at_grid_end": sum(bool(s.trange["low_at_grid_end"]) for s in tol),
            "high_at_grid_end": sum(bool(s.trange["high_at_grid_end"]) for s in tol)},
        "replica_array_temperature_difference_K": {name: quart([s.diff[name] for s in infos])
                                                   for name in pt["options"]}}


def first(x):
    return x.options[0][1] if isinstance(x, Alt) else x


def overlap(summ: dict, dec: dict, plan_k: dict) -> list:
    """(path, value of my summary, value of the S5k-format decision) for the quantities both hold."""
    out = []
    k = summ["conditions"]
    out.append(("conditions", k, dec.get("conditions", ABSENT)))
    for key, u in summ["update_threshold"].items():
        d = dec.get("update_threshold", {}).get(key, {})
        out.append((f"update_threshold.{key}.within", u["within"],
                    k - d["exceed_either"] if "exceed_either" in d else ABSENT))
        out.append((f"update_threshold.{key}.within_one_sided", u["within_one_sided"],
                    k - d["exceed_either_one_sided"] if "exceed_either_one_sided" in d else ABSENT))
        out.append((f"update_threshold.{key}.worst_over_L", u["worst_over_L"], d.get("worst_over_L", ABSENT)))
    out.append(("r_tolerated", summ["r_tolerated"], dec.get("r_tolerated", {}).get("all", ABSENT)))
    for g in (f"{c} {f}" for c, f in GROUPS):
        q = dec.get("r_tolerated", {}).get(g, ABSENT)
        out.append((f"by_scenario_and_family.{g} (n of r_tolerated)", summ["by_scenario_and_family"][g],
                    0 if q is None else (q["n"] if isinstance(q, dict) else ABSENT)))
    ea = dec.get("ea_in_cell_budget", {})
    n_ae = 0
    for g in (f"{c} {f}" for c, f in GROUPS):
        q = (ea.get(g) or {}).get("sigma_meV", ABSENT) if isinstance(ea.get(g, ABSENT), dict) else ABSENT
        n_ae = ABSENT if q is ABSENT or n_ae is ABSENT else n_ae + (0 if q is None else q["n"])
    out.append(("ea_in_cell_budget.conditions_with_a_record (sum of the n of sigma_meV per group)",
                summ["ea_in_cell_budget"]["conditions_with_a_record"], n_ae))
    out.append(("labels_if_gate_passed.Q2k",
                f"S4T_BOOKKEEPING_CELLS_TOLERATING_15MEV_{summ['ea_in_cell_budget']['tolerating_literature_sigma']}"
                f"/{k}", dec.get("labels_if_gate_passed", {}).get("Q2k", ABSENT)))
    for name, blk in summ["temperature_factor"].items():
        for kind, v in blk.items():
            d = dec.get("temperature_factor", {}).get(name, {}).get(kind, {})
            for f in v:
                out.append((f"temperature_factor.{name}.{kind}.{f}", v[f], d.get(f, ABSENT)))
    dtr = dec.get("tolerated_factor_range", {})
    for f, v in summ["tolerated_factor_range"].items():
        out.append((f"tolerated_factor_range.{f}", v, dtr.get(f, ABSENT)))
    for name, v in summ["replica_array_temperature_difference_K"].items():
        out.append((f"replica_array_temperature_difference_K.{name}", v,
                    dec.get("replica_array_temperature_difference_K", {}).get(name, ABSENT)))
    return out


def decision_like(infos: list, plan_k: dict, a1y: float, dec_stored: dict):
    """The S5k decision of the run from the records (everything besides the R2k values and amendment 2, which need
    the S5i functions and are taken from the stored file and checked against the plan)."""
    pt = plan_k["pcm_temperature"]
    lit = float(pt["literature_sigma_meV"])
    kk = len(infos)
    recs = [s.rec for s in infos]

    def top(vals):
        return max([float(v) for v in vals if v is not None] + [0.0])

    r1 = {"max_model_dev": top(r["r1k"]["model_dev"] for r in recs),
          "max_pool_dev": top(r["r1k"]["pool_dev"] for r in recs),
          "max_tolerated_r_dev": top(r["r1k"]["tolerated_r_dev"] for r in recs),
          "max_tolerated_sigma_dev": top((r.get("ea") or {})["tolerated"]["dev"] for r in recs
                                              if (r.get("ea") or {}).get("tolerated"))}
    r1_pass = all(v <= 1e-9 for v in r1.values())
    a2s = dec_stored.get("gate", {}).get("R1k", {}).get("amendment_2", {})
    ref = plan_k["amendment_2_counts"]
    if a2s.get("computed"):
        a2 = {"computed": True}
        if "records" in a2s:
            a2["records"] = a2s["records"]          # not recomputed (needs the S5f records and S5i functions)
        for key, v in ref.items():
            sv = a2s.get(key)
            ok = isinstance(sv, list) and len(sv) == 2 and sv[0] == v[0] and abs(float(sv[1]) - v[1]) <= 5e-5
            a2[key] = sv if ok else Alt(("the counts of the plan", list(v)))
            r1_pass = r1_pass and ok
    else:
        a2 = {**{k: list(v) for k, v in ref.items()}, "computed": False}
    r1["amendment_2"] = a2
    r1["pass"] = bool(r1_pass)
    r2v = dec_stored.get("gate", {}).get("R2k", {}).get("values", {})
    r2 = {"values": r2v, "pass": bool(set(r2v) == set(pt["s4t_lsb_per_mev"]) and all(
        abs(float(r2v[p]) - float(v)) <= 1e-3 for p, v in pt["s4t_lsb_per_mev"].items() if p in r2v))}
    r3 = {"max_dev_lsb": top(r["factor"].get("r3k_dev") for r in recs),
          "max_other_path_dev_lsb": top(r["factor"].get("r3k_other_path_dev") for r in recs),
          "max_dl_curve_dev": top(r["factor"].get("dl_curve_dev") for r in recs)}
    r3["pass"] = bool(r3["max_dev_lsb"] <= 1e-12 and r3["max_other_path_dev_lsb"] <= 1e-9
                      and r3["max_dl_curve_dev"] <= 0.02)
    gate = {"R1k": r1, "R2k": r2, "R3k": r3, "pass": bool(r1["pass"] and r2["pass"] and r3["pass"])}

    upd, q1 = {}, {}
    for r in plan_k["update_thresholds_r"]:
        key = str(r)
        n_upd = math.ceil(abs(math.log(a1y)) / -math.log(1.0 - r))
        mo = [s.per_r[key]["model_over_L"] for s in infos]
        po = [s.per_r[key]["pool_over_L"] for s in infos]
        one = [max(s.per_r[key]["model_over_L_one_sided"], s.per_r[key]["pool_over_L_one_sided"]) for s in infos]
        either = sum(m > 1.0 or p > 1.0 for m, p in zip(mo, po))
        upd[key] = {"updates_first_year_drift_only": n_upd, "exceed_model": sum(m > 1.0 for m in mo),
                    "exceed_pool": sum(p > 1.0 for p in po), "exceed_either": either,
                    "worst_over_L": max(mo + po), "exceed_either_one_sided": sum(v > 1.0 for v in one)}
        q1[f"r={key}"] = f"MEET_BUDGET_{kk - either}/{kk} ({n_upd} updates in the first year for drift alone)"
    r_tol = {"all": quart([s.r_tol for s in infos])}
    ea = {}
    for c, f in GROUPS:
        cs = [s for s in infos if s.scn == c and s.fam == f]
        r_tol[f"{c} {f}"] = quart([s.r_tol for s in cs])
        ea[f"{c} {f}"] = {
            "sigma_meV": quart([s.sigma for s in cs]), "smallest_span_K": quart([s.span for s in cs]),
            "smallest_span_K_by_programming_temperature": {
                str(int(t)): quart([s.span for s in cs if s.span_tp == t]) for t in TEMPS}}
    sig = {(s.scn, slot): s.sigma for s in infos for slot in s.slots}
    ratios = {}
    for s in infos:
        for slot in s.slots:
            grp, tab, name = slot.rsplit(" ", 2)
            if tab != "M":
                continue
            su = sig.get((s.scn, f"{grp} U {name.split('>')[0]}"))
            if su is None or not su > 0 or s.sigma is None:     # no ratio without both records
                continue
            ratios[(s.scn, slot)] = {"scenario": s.scn, "slot": slot, "sigma_U_meV": su, "sigma_M_meV": s.sigma,
                                     "ratio": s.sigma / su}

    def own_block(cs, name):
        return {"within_at_own_pair": sum(bool(s.opt[name]["own_pair"]["within"]) for s in cs),
                "not_feasible_at_own_pair": sum(not s.opt[name]["own_pair"]["feasible"] for s in cs),
                "worst_budget_over_L_at_own_pair": quart([s.opt[name]["own_pair"]["worst_budget_over_L"]
                                                          for s in cs])}

    tf = {}
    for name in pt["options"]:
        tf[name] = {}
        for kind, lin in (("linear_read", True), ("nonlinear_read", False)):
            cs = [s for s in infos if s.linear == lin]
            two = [s for s in cs if s.two]
            a_two = own_block(two, name)
            tf[name][kind] = {
                "conditions": len(cs), "pair_with_two_temperatures": len(two),
                "within_at_every_factor_of_the_scenario": sum(s.opt[name]["all_scenario_factors_within"] is True
                                                              for s in cs),
                "by_scenario": {c: {"conditions": sum(s.scn == c for s in cs),
                                    "within_at_every_factor": sum(s.opt[name]["all_scenario_factors_within"] is True
                                                                  for s in cs if s.scn == c)} for c in ("C", "G")},
                **a_two}
    tol = [s for s in infos if s.trange is not None]
    trange = {"not_within_at_factor_1": kk - len(tol),
              "low": quart([s.trange["low"] for s in tol]), "high": quart([s.trange["high"] for s in tol]),
              "low_at_grid_end": sum(bool(s.trange["low_at_grid_end"]) for s in tol),
              "high_at_grid_end": sum(bool(s.trange["high_at_grid_end"]) for s in tol),
              "by_node": {n: {"low": quart([s.trange["low"] for s in tol if s.node == n]),
                              "high": quart([s.trange["high"] for s in tol if s.node == n])} for n in NODES}}
    lin = [s for s in infos if s.linear]
    k3 = sum(s.opt[n]["all_scenario_factors_within"] is True for n, o in pt["options"].items() if "alpha_per_K" in o
             for s in lin)
    labels = {"Q1k": q1,
              "Q2k": f"S4T_BOOKKEEPING_CELLS_TOLERATING_15MEV_{sum(s.sigma >= lit for s in infos if s.sigma is not None)}"
                     f"/{kk}",
              "Q3k": ("PROJECTED_COEFFICIENT_AT_BINDING_PAIR_POOLS_WITHIN_BUDGET_AT_EVERY_FACTOR_OF_THE_SCENARIO_"
                      f"{k3}/{len(lin)} (linear read)")}
    out = {"gate": gate, "labels": labels if gate["pass"] else {}, "labels_if_gate_passed": labels,
           "conditions": kk, "update_threshold": upd, "r_tolerated": r_tol, "ea_in_cell_budget": ea,
           "ea_ratio_M_over_U": quart([v["ratio"] for v in ratios.values()]), "temperature_factor": tf,
           "tolerated_factor_range": trange,
           "replica_array_temperature_difference_K": {n: quart([s.diff[n] for s in infos]) for n in pt["options"]}}
    return out, ratios


# ------------------------------------------------------------------------------------------------ parts
def part_header(rep: Report, ctx: dict) -> None:
    P = "header"
    run, ds = ctx["run"], ctx["ds"]
    rep.flag(P, "decision_s5s.experiment", ds.get("experiment", ABSENT), "S5s")
    rep.flag(P, "decision_s5s.form", ds.get("form", ABSENT), ctx["form"])
    rep.flag(P, "decision_s5s.smoke", ds.get("smoke", ABSENT), ctx["smoke"])
    rep.flag(P, "run_info.smoke", ctx["run_info"].get("smoke", ABSENT), ctx["smoke"])
    rep.flag(P, "decision_s5s.source_run", ds.get("source_run", ABSENT), ctx["plan"]["source_runs"][ctx["form"]])
    rep.flag(P, "decision_s5s.s5k_run", ds.get("s5k_run", ABSENT), ctx["plan"]["s5k_run"])
    rep.flag(P, "run_info.s5i_run", ctx["run_info"].get("s5i_run", ABSENT),
             Path(ctx["plan"]["source_runs"][ctx["form"]]).name)
    rep.flag(P, "run_info.experiment", ctx["run_info"].get("experiment", ABSENT), "S5k")
    # the plan used: the S5k plan with only s5i_run and s5i_smoke_run replaced by the S5p run of the form
    src = ctx["plan"]["source_runs"][ctx["form"]]
    mine = dict(ctx["plan_k"])
    mine["s5i_run"] = src
    mine["s5i_smoke_run"] = src
    rep.compare(P, ("config_used",), ctx["cfg_used"], mine, rel=0.0)
    rep.flag(P, "decision_s5s.conditions", ds.get("conditions", ABSENT), len(ctx["conds"]))
    rep.flag(P, "decision.conditions", ctx["dec"].get("conditions", ABSENT), len(ctx["conds"]))


def part_r6s(rep: Report, ctx: dict) -> dict:
    P = "R6s"
    plan = ctx["plan"]
    src = ROOT / plan["source_runs"][ctx["form"]]
    st = load(src / "state.json")
    rnd = st.get("selected_round", st.get("round"))
    rows = load(src / f"confirm_r{rnd}.json")["rows"]
    d5p = load(src / "decision_s5p.json")
    slots = [(r["scenario"], s) for r in rows for s in r["slots"]]
    chosen = []
    for g, v in d5p["selection_statuses"]["groups"].items():
        scn, grp = g.split("|", 1)
        for tab in ("U", "M"):
            for node, status in (v.get(tab) or {}).items():
                if status == "chosen":
                    chosen.append((scn, f"{grp} {tab} {node}"))
    cnt = Counter(slots)
    ids = [ident(r) for r in rows]
    checks = {}
    for name, fn in plan["source_checks"].items():
        try:
            x = load(src / fn)
            if name == "gate":
                ok = x.get("gate", {}).get("pass") is True and x.get("gate", {}).get("status") == "confirmed"
            else:
                ok = x.get("pass") is True
        except Exception:
            ok = False
        checks[name] = bool(ok)
    k_checks = {}
    s5k = ROOT / plan["s5k_run"]
    for name, fn in plan["s5k_checks"].items():
        try:
            x = load(s5k / fn)
            ok = x.get("gate", {}).get("pass") is True if name == "gate" else x.get("pass") is True
        except Exception:
            ok = False
        k_checks[name] = bool(ok)
    mine = {"form": ctx["form"], "form_of_source": d5p.get("form"), "source_status": st.get("status"),
            "round": rnd, "conditions": len(rows), "slots": len(slots),
            "chosen_slots_of_the_selections": len(chosen),
            "slots_equal_chosen": set(slots) == set(chosen) and len(set(chosen)) == len(chosen),
            "slots_held_once": all(v == 1 for v in cnt.values()),
            "conditions_distinct": len(set(ids)) == len(ids),
            "source_checks_passed": checks, "s5k_checks_passed": k_checks}
    mine["pass"] = bool(mine["form"] == mine["form_of_source"] and mine["source_status"] == "confirmed"
                        and mine["slots_equal_chosen"] and mine["slots_held_once"] and mine["conditions_distinct"]
                        and all(checks.values()) and all(k_checks.values()))
    rep.compare(P, ("gate", "R6s"), ctx["ds"].get("gate", {}).get("R6s", ABSENT), mine, rel=0.0)
    ctx["rows"] = rows
    ctx["a1y"] = sorted({float(r["points"]["1y"]["a"]) for r in rows})
    return mine


def part_conditions(rep: Report, ctx: dict) -> None:
    P = "conditions"
    rows = ctx["rows"]
    n = int(ctx["cfg_used"].get("smoke", {}).get("max_conditions", 0)) if ctx["smoke"] else len(rows)
    want = rows[:n]
    conds = ctx["conds"]
    rep.flag(P, "conditions.len", len(conds), len(want))
    for i in range(min(len(conds), len(want))):
        for k in ("scenario", "ks", "col", "L", "pair", "slots", "read"):
            w = Walk()
            walk(conds[i].get(k, ABSENT), want[i].get(k, ABSENT), ("conditions", i, k), w, 0.0, False)
            rep.add(P, w)
    ids = [ident(c) for c in conds]
    dup = [i for i, c in Counter(ids).items() if c > 1]
    rep.flag(P, "conditions.distinct", len(dup) == 0, True)


def part_pairing(rep: Report, ctx: dict) -> dict:
    P = "pairing"
    ds = ctx["ds"]
    k_ids = {ident(c): j for j, c in enumerate(ctx["k_conds"])}
    if len(k_ids) != len(ctx["k_conds"]):
        rep.miss(P, "s5k.conditions", len(ctx["k_conds"]), len(k_ids), "the S5k run holds a condition twice")
    ids = [ident(c) for c in ctx["conds"]]
    shared = [i for i, x in enumerate(ids) if x in k_ids]
    new = [i for i, x in enumerate(ids) if x not in k_ids]
    rep.flag(P, "shared_with_s5k", ds.get("shared_with_s5k", ABSENT), len(shared))
    rep.flag(P, "new", ds.get("new", ABSENT), len(new))
    stored = ds.get("new_conditions", ABSENT)
    if isinstance(stored, list):
        # the protocol: names in the order of the run, the limit as the shortest decimal (Python's repr)
        w = Walk()
        walk(stored, [ident_str(ids[i]) for i in new], ("new_conditions",), w, 0.0, False)
        rep.add(P, w)
        for j, x in enumerate(stored):
            try:
                parse_ident(x)
            except Exception as exc:
                rep.miss(P, ("new_conditions", j), x, None, f"not understood: {exc}")
    else:
        rep.miss(P, "new_conditions", short(stored), None, "not a list")
    ctx["shared"], ctx["new"], ctx["k_ids"] = shared, new, k_ids
    return {"shared": len(shared), "new": len(new)}


def part_r5s(rep: Report, ctx: dict) -> dict:
    P = "R5s"
    tol = float(ctx["plan"]["reproduction"]["tolerance_rel"])
    skip = set(ctx["plan"]["reproduction"]["not_compared"])
    total = Walk()
    differ_order = differ_set = 0
    mism = []
    for i in ctx["shared"]:
        c = ctx["conds"][i]
        k = ctx["k_conds"][ctx["k_ids"][ident(c)]]
        w = Walk()
        walk(c, k, ("conditions", i), w, tol, True, skip_top=skip)
        total.merge(w)
        mism += w.diffs
        if list(c.get("slots") or []) != list(k.get("slots") or []):
            differ_order += 1
        if set(c.get("slots") or []) != set(k.get("slots") or []):
            differ_set += 1
    mine = {"shared": len(ctx["shared"]), "values": None, "numbers": None,
            "mismatches": len(mism), "largest_rel_dev": total.largest, "slot_lists_differ": differ_order,
            "pass": len(mism) == 0}
    stored = ctx["ds"].get("gate", {}).get("R5s", {})
    p = rep.part(P)
    # the mismatches of R5s in my comparison: these are values of the run that differ from the S5k run; they are
    # reported, and they are mismatches of this check only if the stored R5s does not report them
    rep.flag(P, "gate.R5s.shared", stored.get("shared", ABSENT), mine["shared"])
    rep.flag(P, "gate.R5s.mismatches", stored.get("mismatches", ABSENT), mine["mismatches"])
    rep.flag(P, "gate.R5s.pass", stored.get("pass", ABSENT), mine["pass"])
    rep.flag(P, "gate.R5s.slot_lists_differ", stored.get("slot_lists_differ", ABSENT), mine["slot_lists_differ"])
    sl = stored.get("largest_rel_dev", ABSENT)
    p["values"] += 1
    if not is_num(sl):
        rep.miss(P, "gate.R5s.largest_rel_dev", sl, mine["largest_rel_dev"], "not a number")
    elif (sl <= tol) != (mine["largest_rel_dev"] <= tol) or (
            sl > tol and not scalar_eq(sl, mine["largest_rel_dev"], 1e-6, False)):
        rep.miss(P, "gate.R5s.largest_rel_dev", sl, mine["largest_rel_dev"], "values differ")
    sm = stored.get("mismatch", ABSENT)
    p["values"] += 1
    if not isinstance(sm, list):
        rep.miss(P, "gate.R5s.mismatch", sm, None, "not a list")
    elif (len(sm) == 0) != (len(mism) == 0):
        rep.miss(P, "gate.R5s.mismatch.len", len(sm), len(mism), "a mismatch list is empty on one side only")
    # the protocol: values are the entries that are not lists or tables plus the length of every list; numbers
    # those of them that are numbers, the list lengths included
    mine["values"] = total.values + total.lengths
    mine["numbers"] = total.numbers + total.lengths
    rep.flag(P, "gate.R5s.values", stored.get("values", ABSENT), mine["values"])
    rep.flag(P, "gate.R5s.numbers", stored.get("numbers", ABSENT), mine["numbers"])
    if differ_set != differ_order:
        rep.notes.append(f"R5s: slot lists differ in {differ_order} shared conditions as lists and in {differ_set} "
                         "as sets")
    rep.parts["R5s (shared records)"] = {"values": total.values, "numbers": total.numbers,
                                         "list_lengths": total.lengths, "mismatches": 0,
                                         "differences_run_vs_s5k": len(mism)}
    mine["slot_lists_differ_as_sets"] = differ_set
    mine["list_lengths"] = total.lengths
    mine["first_differences"] = [{"path": path_str(a), "run": plain(short(b)), "s5k": plain(short(c)), "why": d}
                                 for a, b, c, d in mism[:20]]
    return mine


def part_subsets(rep: Report, ctx: dict) -> dict:
    P = "subsets"
    infos = [Info(c) for c in ctx["conds"]]
    sh = set(ctx["shared"])
    sets = {"all": infos, "shared_with_s5k": [infos[i] for i in ctx["shared"]],
            "new": [infos[i] for i in ctx["new"]]}
    sets["new_M"] = [s for s in sets["new"] if s.fam == "M"]
    sets["new_U"] = [s for s in sets["new"] if s.fam == "U"]
    stored = ctx["ds"].get("subsets", ABSENT)
    mine = {k: subset_summary(sets[k], ctx["plan_k"]) for k in SUBSETS}
    rep.compare(P, ("subsets",), stored, mine)
    ctx["infos"] = infos
    del sh
    return mine


def part_detail(rep: Report, ctx: dict) -> None:
    """new_conditions_detail: one entry per new condition, in the order of the run (compared by position)."""
    P = "new_conditions_detail"
    options = list(ctx["plan_k"]["pcm_temperature"]["options"])
    mine = []
    for i in ctx["new"]:
        c = ctx["conds"][i]
        tol = (c.get("ea") or {}).get("tolerated")
        small = (c.get("ea") or {}).get("smallest_span")
        tr = c["factor"]["tolerated"]
        mine.append({"condition": ident_str(ident(c)),
                     "r_tolerated": c["update"]["r_tolerated"],
                     "sigma_meV": None if tol is None else tol["sigma_meV"],
                     "smallest_span_K": None if small is None else small["span_K"],
                     "factor_low": None if tr is None else tr["low"],
                     "factor_high": None if tr is None else tr["high"],
                     "within_at_every_factor_of_the_scenario": {
                         o: c["factor"]["options"][o]["all_scenario_factors_within"] for o in options}})
    rep.compare(P, ("new_conditions_detail",), ctx["ds"].get("new_conditions_detail", ABSENT), mine)


def part_criteria(rep: Report, ctx: dict) -> dict:
    """The three conditions of the restatement over all conditions of the run (plan block 'criteria')."""
    P = "criteria"
    cr = ctx["plan"]["criteria"]
    infos = ctx["infos"]
    lit = float(ctx["plan_k"]["pcm_temperature"]["literature_sigma_meV"])
    k = len(infos)
    wc = {r: sum(s.per_r[r]["model_over_L"] <= 1.0 and s.per_r[r]["pool_over_L"] <= 1.0 for s in infos)
          for r in cr["i_update_thresholds_r"]}
    ae = [s for s in infos if s.has_ea]
    tol15 = sum(s.sigma is not None and s.sigma >= lit for s in ae)
    o_none, o_half = cr["iii_none_within_at_every_factor"], cr["iii_fewer_than_half_within_at_every_factor"]
    every = {o: sum(s.opt[o]["all_scenario_factors_within"] is True for s in infos) for o in (o_none, o_half)}
    mine = {"conditions": k,
            "i": {"within_centred": wc, "holds": all(v == k for v in wc.values())},
            "ii": {"tolerating_literature_sigma": tol15, "conditions_with_a_record": len(ae),
                   "holds": tol15 == 0},
            "iii": {"within_at_every_factor_of_the_scenario": every,
                    "holds": every[o_none] == 0 and 2 * every[o_half] < k}}
    mine["all_hold"] = mine["i"]["holds"] and mine["ii"]["holds"] and mine["iii"]["holds"]
    rep.compare(P, ("criteria",), ctx["ds"].get("criteria", ABSENT), mine)
    return mine


def part_s5k_all(rep: Report, ctx: dict) -> None:
    P = "s5k_run_all"
    infos = [Info(c) for c in ctx["k_conds"]]
    mine = subset_summary(infos, ctx["plan_k"])
    rep.compare(P, ("s5k_run_all",), ctx["ds"].get("s5k_run_all", ABSENT), mine)
    for path, a, b in overlap(mine, ctx["k_dec"], ctx["plan_k"]):
        w = Walk()
        walk(b, a, ("s5k_decision",) + tuple(path.split(".")), w, TOL_DEC, False)
        rep.add(P, w)


def part_summary(rep: Report, ctx: dict, subsets_mine: dict) -> bool:
    P = "summary"
    diffs = []
    for path, a, b in overlap(subsets_mine["all"], ctx["dec"], ctx["plan_k"]):
        w = Walk()
        walk(b, a, ("decision",) + tuple(path.split(".")), w, TOL_DEC, False)
        rep.part(P)["values"] += w.values
        rep.part(P)["numbers"] += w.numbers
        diffs += w.diffs
    equal = not diffs
    st = ctx["ds"].get("gate", {}).get("summary_equals_the_s5k_decision", {})
    rep.flag(P, "gate.summary_equals_the_s5k_decision.pass", st.get("pass", ABSENT), equal)
    sd = st.get("differences", ABSENT)
    rep.part(P)["values"] += 1
    if not isinstance(sd, list) or (len(sd) == 0) != equal:
        rep.miss(P, "gate.summary_equals_the_s5k_decision.differences", short(sd), len(diffs),
                 "the list of differences does not agree with my comparison")
    if diffs:
        rep.notes.append(f"my summary differs from decision.json in {len(diffs)} values, first: "
                         f"{path_str(diffs[0][0])} decision {diffs[0][1]!r}, mine {diffs[0][2]!r}")
    return equal


def part_decision(rep: Report, ctx: dict) -> dict:
    P = "decision_json"
    if len(ctx["a1y"]) != 1:
        rep.notes.append(f"a(1 y) of the S5p rows is not one value: {ctx['a1y']}")
    mine, ratios = decision_like(ctx["infos"], ctx["plan_k"], ctx["a1y"][0], ctx["dec"])
    dec = ctx["dec"]
    stored = {k: v for k, v in dec.items() if k in mine}
    rep.compare(P, ("decision",), stored, mine)
    for k in dec:
        if k not in mine and k not in ("ea_slot_ratios", "update_threshold_of_the_run", "end_jst"):
            rep.miss(P, ("decision", k), short(dec[k]), ABSENT, "a stored entry I do not recompute")
    # the slot ratios: a list whose order the protocol does not fix; paired by scenario and slot
    sr = dec.get("ea_slot_ratios", ABSENT)
    if not isinstance(sr, list):
        rep.miss(P, "decision.ea_slot_ratios", short(sr), len(ratios), "not a list")
    else:
        keys = [(x.get("scenario"), x.get("slot")) for x in sr]
        rep.flag(P, "decision.ea_slot_ratios.len", len(sr), len(ratios))
        for k_, c in Counter(keys).items():
            if c > 1:
                rep.miss(P, f"decision.ea_slot_ratios[{k_}]", c, 1, "listed more than once")
        for x, k_ in zip(sr, keys):
            if k_ in ratios:
                rep.compare(P, ("decision", "ea_slot_ratios", f"{k_[0]} {k_[1]}"), x, ratios[k_])
            else:
                rep.miss(P, f"decision.ea_slot_ratios[{k_}]", "listed", "no ratio", "not among mine")
        for k_ in ratios:
            if k_ not in keys:
                rep.miss(P, f"decision.ea_slot_ratios[{k_}]", "not listed", ratios[k_]["ratio"], "missing")
    r_run = sorted({float(r["loop"]["r_stale"]) for r in ctx["rows"] if "loop" in r and "r_stale" in r["loop"]})
    if len(r_run) == 1:
        rep.flag(P, "decision.update_threshold_of_the_run", dec.get("update_threshold_of_the_run", ABSENT), r_run[0])
    else:
        rep.notes.append(f"update threshold of the S5p rows not one value ({r_run}); not compared")
    return mine


def part_gate(rep: Report, ctx: dict, my_r5s: dict, my_r6s: dict, summary_equal: bool, my_dec: dict) -> dict:
    P = "gate"
    ds, dec = ctx["ds"], ctx["dec"]
    g = ds.get("gate", {})
    dg = dec.get("gate", {})
    for s_, k_ in (("R1s", "R1k"), ("R2s", "R2k"), ("R3s", "R3k")):
        rep.flag(P, f"gate.{s_} (against decision.json)", g.get(s_, ABSENT), dg.get(k_, {}).get("pass", ABSENT))
        rep.flag(P, f"gate.{s_} (against my recomputation)", g.get(s_, ABSENT), my_dec["gate"][k_]["pass"])
    mine_pass = bool(my_dec["gate"]["R1k"]["pass"] and my_dec["gate"]["R2k"]["pass"]
                     and my_dec["gate"]["R3k"]["pass"] and my_r5s["pass"] and my_r6s["pass"] and summary_equal)
    rep.flag(P, "gate.pass", g.get("pass", ABSENT), mine_pass)
    form = ctx["form"]

    def s5s_labels(k_labels: dict) -> dict:
        out = {}
        for r, v in (k_labels.get("Q1k") or {}).items():
            out[f"S5s|{form}|Q1k|{r}"] = v
        for q in ("Q2k", "Q3k"):
            if q in k_labels:
                out[f"S5s|{form}|{q}"] = k_labels[q]
        return out

    from_dec = s5s_labels(dec.get("labels_if_gate_passed", {}))
    from_mine = s5s_labels(my_dec["labels_if_gate_passed"])
    rep.compare(P, ("labels_if_gate_passed", "from decision.json"), ds.get("labels_if_gate_passed", ABSENT),
                from_dec, rel=0.0)
    rep.compare(P, ("labels_if_gate_passed", "from my counts"), ds.get("labels_if_gate_passed", ABSENT),
                from_mine, rel=0.0)
    rep.compare(P, ("labels",), ds.get("labels", ABSENT), from_mine if mine_pass else {}, rel=0.0)
    return {"pass": mine_pass}


# ------------------------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser(description="S5s check R7s (independent check)")
    ap.add_argument("--run", required=True, help="results/S5s_<form>_<stamp>[_smoke]")
    ap.add_argument("--out", default=None, help="output file (default <run>/independent_check_s5s.json)")
    args = ap.parse_args()
    t0 = time.time()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    rep = Report()
    m = re.match(r"^S5s_([a-z]+)_(.+)$", run.name)
    ctx: dict = {"run": run, "smoke": run.name.endswith("_smoke")}
    results: dict = {}
    try:
        ctx["plan"] = load(PLAN_S5S)
        ctx["plan_k"] = load(PLAN_S5K)
        ctx["form"] = m.group(1) if m else None
        if ctx["form"] not in ctx["plan"]["source_runs"]:
            raise ValueError(f"form of the run not understood from its name: {run.name}")
        ctx["ds"] = load(run / "decision_s5s.json")
        ctx["dec"] = load(run / "decision.json")
        ctx["run_info"] = load(run / "run_info.json")
        ctx["cfg_used"] = load(run / "config_used.json")
        ctx["conds"] = load(run / "conditions.json")["conditions"]
        s5k = ROOT / ctx["plan"]["s5k_run"]
        ctx["k_conds"] = load(s5k / "conditions.json")["conditions"]
        ctx["k_dec"] = load(s5k / "decision.json")
    except Exception as exc:
        rep.miss("header", "(files)", "(stored)", None, f"could not be read: {type(exc).__name__}: {exc}")
        ctx = None

    def guarded(name, fn, *a):
        try:
            return fn(*a)
        except Exception as exc:                       # a part that cannot be evaluated is a mismatch
            rep.miss(name, f"({name})", "(stored)", None, f"could not be evaluated: {type(exc).__name__}: {exc}")
            return None

    if ctx is not None:
        guarded("header", part_header, rep, ctx)
        r6 = guarded("R6s", part_r6s, rep, ctx)
        if "rows" in ctx:
            guarded("conditions", part_conditions, rep, ctx)
        pr = guarded("pairing", part_pairing, rep, ctx)
        r5 = guarded("R5s", part_r5s, rep, ctx) if pr is not None else None
        sub = guarded("subsets", part_subsets, rep, ctx) if pr is not None else None
        if pr is not None:
            guarded("new_conditions_detail", part_detail, rep, ctx)
        if sub is not None:
            crit = guarded("criteria", part_criteria, rep, ctx)
        guarded("s5k_run_all", part_s5k_all, rep, ctx)
        eq = guarded("summary", part_summary, rep, ctx, sub) if sub is not None else None
        dl = guarded("decision_json", part_decision, rep, ctx) if sub is not None and "a1y" in ctx else None
        if None in (r5, r6, eq, dl):
            rep.miss("gate", "(gate)", "(stored)", None, "a part it needs could not be evaluated")
        else:
            guarded("gate", part_gate, rep, ctx, r5, r6, eq, dl)
        results = {"R5s_ours": r5, "R6s_ours": r6, "summary_equals_the_decision_ours": eq,
                   "criteria_ours": crit if sub is not None else None,
                   "pairing_ours": pr}
    ok = rep.n_mis == 0
    out = {"check": "R7s", "experiment": "S5s", "run": str(run.relative_to(ROOT)) if run.is_relative_to(ROOT)
           else run.name, "written_without_reading": NOT_READ, "pass": ok,
           "values_compared": sum(p["values"] for p in rep.parts.values()),
           "n_mismatches": rep.n_mis, "parts": rep.parts, "mismatches": rep.mismatches,
           "compared_by_position": ["conditions.json against the rows of the S5p run (the order is that of the run)",
                                    "lists inside a condition record (factor grid, factors of the scenario, temps, "
                                    "read, slots in the copied fields)",
                                    "new_conditions and new_conditions_detail (order of the run, fixed by the protocol)",
                                    "nothing else: ea_slot_ratios is paired by scenario and slot"],
           "notes": rep.notes, "readings": READINGS, "readings_met": rep.readings_met[:200],
           **plain(results), "seconds": round(time.time() - t0, 2)}
    dest = Path(args.out) if args.out else run / "independent_check_s5s.json"
    dest.write_text(json.dumps(out, indent=1, allow_nan=False))
    print(f"S5s check R7s: {run.name} (written without reading {', '.join(NOT_READ)})")
    for name, p in rep.parts.items():
        print(f"  {name:14s} values {p['values']:6d}  numbers {p['numbers']:6d}  lists {p['list_lengths']:5d}  "
              f"mismatches {p['mismatches']}")
    for x in rep.mismatches[:10]:
        print(f"  MISMATCH {x['part']}: {x['path']}: stored {x['stored']!r}, ours {x['ours']!r} ({x['why']})")
    for n in rep.notes:
        print(f"  note: {n}")
    print(f"  {out['values_compared']} values, {rep.n_mis} mismatches: {'PASS' if ok else 'FAIL'} -> {dest}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
