"""S5k check R4k: independent check of conditions.json and decision.json of an S5k run.

Written from experiments/S5k_protocol.md, experiments/S5k_config.json, the stored records of the smoke run
(conditions.json, decision.json, run_info.json), the records of the S5i run it analyses and the earlier code
(S5i_poolsignoff: levels_any, enc_rms, tails, scenario_pairs; S5f_terms: Terms; S4p: cell_levels_2; S4n: pool loader
and cell configuration; E4: CellModel, map_voltage), without reading or importing experiments/S5k_sensitivity.py.
The points the protocol leaves open were taken from a written note on the conventions of the analysis; each of them
is listed in READINGS and in the output.

    OMP_NUM_THREADS=1 nice -n 10 python3 experiments/S5k_independent/s5k_independent_check.py --run results/S5k_<stamp>
        [--all] [--sample N] [--amendment-2] [--out FILE]

Writes <run>/independent_check.json (or FILE) and prints a summary; exit code 0 if R4k passes. One process, no
circuit simulation, nothing else is written. Inputs, read only: the run folder; the S5i run it names (state.json,
confirm_r*.json, the selection folder with terms.json, terms_s5f.json, edl.json, range.json, and the pool files of the
confirmation records); range.json of the S5i range_runs; the S4q plan (combos); the S4 guards; for the counts of
amendment 2 the selections of the S5f run and the records of the main S5i run.

What is recomputed (the stored value is compared with ours):
  header   scenario, cell, error column, L, pair, slots and read of every condition against the rows of the last
           confirmation round of the S5i run.
  A        update threshold: the model lower bound and the pool value per threshold (centred and one-sided), the
           tolerated threshold of model and pools, the R1k deviations. From the S5i records.
  B        activation-energy spread in the cell budget: the tolerated spread and the smallest span with their
           points. From the S5i records.
  C        temperature factor: the grid table, the tolerated range with its ends and coefficients, the two options at
           the own pair and at every factor of the scenario, the replica-array difference, the R3k deviations.
             - conditions evaluated on the pools (all in a smoke run or with --all; otherwise a seeded sample of
               --sample conditions that holds every class of scenario, family, node, read and level set): e_sys, the
               share of usable instance-levels, the data-line term and the line voltage come from our own evaluation
               of the device pools, and everything else follows from them;
             - the other conditions: the same four quantities are taken from the stored table, and the budget values,
               flags, ranges, coefficients and replica-array differences are recomputed from them.
  decision every count, quartile, gate value and label of decision.json from our per-condition values.
           With --amendment-2, or when the run says it computed them, the counts of S5i amendment 2 on the S5f
           records as well.

Tolerances: numbers 1e-9 relative (or 1e-12 absolute, for values that are zero up to rounding); pool errors 1e-9 LSB;
the deviations of the checks R1k and R3k within the tolerance of the check itself; flags, counts and strings exactly.
A part that cannot be evaluated counts as a mismatch. Where the protocol leaves two readings of a stored value open
and the smoke run cannot tell them apart, either is accepted and the one that agrees is reported.

Run time (one process beside two busy ones): the smoke run 25 s. With pools of 2000 instances one pool evaluation
takes about 0.2 s, a condition of scenario C 60 evaluations (13 s) and one of scenario G 92 (21 s): about 12 min for
the default sample of 40 conditions and about 50 min with --all for 171 conditions.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import sys
import time
import warnings
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S5i_poolsignoff as S5I  # noqa: E402  (the earlier step: levels_any, enc_rms, tails, scenario_pairs)

sys.argv = _ARGV

T = S5I.T                                    # S5f_terms
N, P, Q, E4 = S5I.N, S5I.P, S5I.Q, S5I.E4    # S4n_system_pvt, S4p_nonisothermal, S4q_noniso, E4_forest_system

NOT_READ = "experiments/S5k_sensitivity.py"
DRIFT = ("1", "1d", "30d", "1y")
TEMPS = (-40.0, 27.0, 85.0)
TOL_REL = 1e-9
TOL_ABS = 1e-12                    # values that are zero up to rounding
TOL_LSB = 1e-9                     # pool errors
TOL_GRID = 1e-12                   # a drift factor is on the grid
SAMPLE = 40
SAMPLE_SEED = [20261211, 11]
LSB_KEYS = {"e_sys"}
POOL_KEYS = {"e_sys", "share_ok", "e_DL", "line_voltage_v", "r3k_dev", "r3k_other_path_dev", "dl_curve_dev"}
# deviations stored by the checks R1k and R3k: compared within the tolerance of the check itself
CHECK_TOL = {"model_dev": 1e-9, "pool_dev": 1e-9, "tolerated_r_dev": 1e-9, "dev": 1e-9, "r3k_dev": 1e-12,
             "r3k_other_path_dev": 1e-9, "dl_curve_dev": 1e-9, "max_model_dev": 1e-9, "max_pool_dev": 1e-9,
             "max_tolerated_r_dev": 1e-9, "max_tolerated_sigma_dev": 1e-9, "max_dev_lsb": 1e-12,
             "max_other_path_dev_lsb": 1e-9, "max_dl_curve_dev": 1e-9}

# Points that the protocol does not fix, or fixes only together with the earlier code. "source": where our reading
# comes from ("note": the written note on the conventions; "earlier code": S5i_poolsignoff and its records; "records":
# the layout of the stored smoke records; "ours": our choice). "protocol_alone": whether the protocol and the earlier
# code would have been enough without the note. "smoke": what the smoke run S5k_20261211_0650_smoke says about it.
READINGS = [
    {"topic": "final conditions",
     "reading": "the rows of confirm_r<last round>.json of the S5i run; a smoke run takes the first "
                "smoke.max_conditions of them",
     "source": "note", "protocol_alone": "partly: the protocol says 'every final condition of S5i'; which round, and "
                                         "which six rows in a smoke run, is from the note",
     "smoke": "reproduced (6 of 10 rows of round 1)"},
    {"topic": "guard and level set",
     "reading": "guard per node from experiments/S4_config.json cell_model.guards; 15 levels (top level 14) for "
                "error columns starting with e14, otherwise 16 levels (top level 15)",
     "source": "note, earlier code", "protocol_alone": "yes, with the S5i code",
     "smoke": "reproduced; only 16-level columns occur. On the records of results/S5i_20261211_0436 our model points "
              "give the lower bound and the pair of all 171 conditions of plan_r0.json, 15-level columns included"},
    {"topic": "stored model points",
     "reading": "per pair of the scenario with range values and a data-line entry for the read tag: the largest "
                "value with its drift factor and the values at a = 1, a(1 y), a(1 d), a(30 d); range values from the "
                "first of the S5i range_runs that holds cell and pair, then from the selection folder",
     "source": "note, earlier code", "protocol_alone": "yes, with the S5i code ('as in S5i')",
     "smoke": "reproduced to the last digit"},
    {"topic": "replica term and q",
     "reading": "the estimate alone is e_rep of terms_s5f.json; q is q_estimate of terms.json (the replica count of "
                "the setting) at the drift factor a of the point; pool points take e_sys / guard, e_DL and e_SL from "
                "the S5i row",
     "source": "note, earlier code", "protocol_alone": "yes, with the S5i code",
     "smoke": "reproduced to the last digit"},
    {"topic": "tolerated update threshold",
     "reading": "closed form sqrt(12 q^2 ((L^2 - cell^2 - e_DL^2 - e_SL^2) / e_rep0^2 - 1)), 0 if not positive; the "
                "smallest over model and pool points; its R1k deviation is 0 where the threshold is 0",
     "source": "protocol (part A); the deviation of a zero threshold from the records", "protocol_alone": "yes",
     "smoke": "reproduced; one condition has the threshold 0"},
    {"topic": "part B: order and ties",
     "reading": "model points (pairs in the order of the merged range values, five points each) before the four pool "
                "points; a later point replaces an earlier one only if strictly smaller; the span is capped where "
                "sigma / 15 meV >= 1; the deviation of a point with no room is 0",
     "source": "note; the order of the pairs within the model points and '>=' in the cap are ours",
     "protocol_alone": "no: the protocol does not say which of two equal points is reported",
     "smoke": "reproduced; the order of the four pool points decides one stored point (condition 4: the 30 d pool "
              "point, with the 1 y point equal at zero room); no tie between pairs or between model and pools and "
              "no capped span occur, so those parts of the rule are not tested"},
    {"topic": "part C: pool evaluation",
     "reading": "levels_any on the pools of the binding pair at a f; e_sys the larger branch type of enc_rms "
                "(infinite if not finite); share = smaller branch type of tails n / ((top + 1) n_instances); e_DL = "
                "stored term times Terms.e_dl(read-pool nominal curve) at a f over the same at a",
     "source": "note", "protocol_alone": "partly: e_sys and the data-line ratio follow from the protocol and S5i; "
                                         "that the share is the smaller of the two branch types is from the note",
     "smoke": "reproduced to the last digit"},
    {"topic": "part C: line voltage",
     "reading": "supply node: the larger nominal switching point of the read pool + D / (a f), against "
                "min(V_DD - margin, full scale); input remap: map_voltage of the read-pool nominal curve at x = 1 "
                "with factor a f, against V_DD - margin; V_DD from the read tag (no suffix 1.8 V, _v162 1.62 V)",
     "source": "note", "protocol_alone": "partly: the protocol says V_sp,nom without saying of which branch type",
     "smoke": "reproduced to the last digit"},
    {"topic": "part C: share rule",
     "reading": "at each drift point the share at f against the share at f = 1 of the same drift point; "
                "share_ok_at_1 is taken as the smallest of the four shares at f = 1",
     "source": "note ('at each'); the stored share_ok_at_1 is one number per condition, so the rule may instead "
               "compare with the smallest share at f = 1",
     "protocol_alone": "no: the protocol does not say whether 'its value at f = 1' is per drift point",
     "smoke": "not distinguishable (the four shares at f = 1 are equal in every condition); both readings are "
              "evaluated at every factor and a difference is reported"},
    {"topic": "part C: factors of the scenario",
     "reading": "the distinct factors over T_P = 27 C (C) or any of -40/27/85 C (G) and T_R any of the three, in "
                "increasing order",
     "source": "protocol, note", "protocol_alone": "yes", "smoke": "reproduced (3 factors for C, 7 for G)"},
    {"topic": "part C: coefficient at a range end",
     "reading": "alpha = (f - 1) / ((T_P - 27) - f (T_R - 27)); not defined where the denominator is zero (an "
                "isothermal pair at 27 C, or f = 1 with an isothermal pair): a stored null or non-finite value is "
                "accepted there",
     "source": "protocol (the form of the first option solved for alpha), note; the undefined case is ours",
     "protocol_alone": "yes, except the undefined case",
     "smoke": "reproduced; no isothermal binding pair occurs"},
    {"topic": "part C: replica-array difference",
     "reading": "the smallest room sqrt(max(L^2 - B^2, 0)) over the four pool points at the update threshold of the "
                "run, divided by 15 slope rms_l(G_l / dG); slope 0.003 per K, or Ea / (k T_R^2)",
     "source": "note", "protocol_alone": "partly: the protocol says 'the room at the binding pair'; that it is the "
                                         "smallest room of the four pool points is from the note",
     "smoke": "reproduced"},
    {"topic": "R3k per condition",
     "reading": "r3k_dev: largest |e_sys(f = 1) - stored e_sys| over the drift points; r3k_other_path_dev: largest "
                "difference of the level errors (same clipping flags) against cell_levels_2 at the factor of the "
                "first option, linear read with two temperatures only (a stored 0 or null is accepted elsewhere); "
                "dl_curve_dev: largest |Terms.e_dl / stored e_DL - 1| over the drift points",
     "source": "protocol and records", "protocol_alone": "yes",
     "smoke": "reproduced; every condition is linear with two temperatures"},
    {"topic": "decision: quartiles",
     "reading": "numpy percentiles 25/50/75, minimum and maximum over the finite values, n their number; null if "
                "there is none",
     "source": "note", "protocol_alone": "no: the protocol says 'quartiles' only", "smoke": "reproduced"},
    {"topic": "decision: slot ratios",
     "reading": "one entry per M slot 'group M u>n' whose baseline 'group U u' is a condition of the same scenario "
                "with a tolerated spread above zero",
     "source": "records", "protocol_alone": "no: the protocol does not say what happens to a baseline with no room",
     "smoke": "1 of 4 M slots has an entry: two baselines tolerate no spread and one baseline is not among the six "
              "conditions"},
    {"topic": "decision: own-pair counts",
     "reading": "within_at_own_pair, not_feasible_at_own_pair and the quartiles of the worst budget value over all "
                "conditions of the read class; alternative: over the pairs with two temperatures only",
     "source": "ours", "protocol_alone": "no",
     "smoke": "not distinguishable (every pair has two temperatures); either reading is accepted and the one that "
              "agrees is reported"},
    {"topic": "decision: tolerated range and replica-array difference",
     "reading": "over all conditions; alternative: over the linear-read conditions only",
     "source": "ours", "protocol_alone": "no: the protocol says 'counts are given for linear-read conditions' "
                                         "without naming the records this applies to",
     "smoke": "not distinguishable (every condition has a linear read); either reading is accepted and the one that "
              "agrees is reported"},
    {"topic": "decision: per programming temperature",
     "reading": "the smallest span is given per scenario and family and, within these, per programming temperature; "
                "the tolerated spread per scenario and family only",
     "source": "records", "protocol_alone": "no: 'of the tolerated spread and smallest span per scenario and family "
                                            "and per programming temperature' can also be read as both groupings "
                                            "for both quantities",
     "smoke": "reproduced as stored; decision.json holds no tolerated spread per programming temperature"},
    {"topic": "decision: labels",
     "reading": "Q1k 'MEET_BUDGET_k/K (n updates in the first year for drift alone)' with k the conditions whose "
                "model and pool values stay at or below L; Q2k counts tolerated spreads of at least 15 meV; Q3k "
                "counts linear-read conditions within at every factor of the scenario over the linear-read "
                "conditions; the labels are empty unless R1k-R3k pass",
     "source": "protocol and records", "protocol_alone": "yes, except the wording of the strings",
     "smoke": "reproduced"},
    {"topic": "decision: amendment 2",
     "reading": "the S5f selections (every U and M record with a cell and a limit), their lower bound over the "
                "pairs of the scenario at the five stored points with the S5f terms and the threshold r in the "
                "replica term, on the records of the main S5i folder; count of records above L and the largest value",
     "source": "S5i amendment 2 and protocol", "protocol_alone": "yes",
     "smoke": "not computed by the smoke run; our function gives 13 / 1.01064, 2 / 1.00050, 0 / 0.99970 on the 175 "
              "records with results/S5i_20261211_0436 (--amendment-2), the numbers of the amendment; the layout of "
              "the record of a main run is not known and is read as one count and one value per threshold"},
    {"topic": "tolerances of this check",
     "reading": "1e-9 relative, with an absolute floor of 1e-12 for values that are zero up to rounding; the stored "
                "deviations of R1k and R3k (rounding noise of 1e-16) are compared within the tolerance of their own "
                "check (1e-9; r3k_dev 1e-12 LSB), because a relative comparison of two rounding errors says nothing",
     "source": "ours", "protocol_alone": "not a point of the protocol",
     "smoke": "every other number agrees to the last digit; five stored deviations differ from ours by at most "
              "2.2e-16"},
]


# ------------------------------------------------------------------------------------------------- small helpers
class Alt:
    """Several readings of a stored value that the protocol does not fix: (label, value) in order of preference."""

    def __init__(self, *options):
        self.options = list(options)


class Undefined:
    """A value that is not defined; the stored entry may be null or not finite."""


UNDEF = Undefined()
TAG = re.compile(r"^([a-z]+?)(m40|27|85)(?:_v(\d+))?$")


def tag_info(tag: str):
    """(corner, temperature in C, V_DD in V) of a PVT tag such as sfm40_v198."""
    m = TAG.match(tag)
    if not m:
        raise ValueError(f"PVT tag not understood: {tag}")
    return m.group(1), (-40.0 if m.group(2) == "m40" else float(m.group(2))), \
        (1.8 if m.group(3) is None else int(m.group(3)) / 100.0)


def pair_temps(pair: str):
    tp, tr = pair.split(">")
    return tag_info(tp)[1], tag_info(tr)[1]


def scenario_pair_sets(combos) -> dict:
    """C: programmed at the 27 C tag of a corner/supply combination and read at any temperature of it; G: any two
    temperatures of a combination."""
    out = {"C": set(), "G": set()}
    for cv in combos:
        corner, v = cv.rsplit("_v", 1)
        sfx = "" if int(v) == 180 else f"_v{v}"
        tag = {t: f"{corner}{'m40' if t < 0 else int(t)}{sfx}" for t in TEMPS}
        for tr in TEMPS:
            out["C"].add(f"{tag[27.0]}>{tag[tr]}")
            for tp in TEMPS:
                out["G"].add(f"{tag[tp]}>{tag[tr]}")
    return out


def level_set(col: str) -> str:
    return "l15" if col.startswith("e14") else "l16"


def num(x) -> float:
    """A stored error value; a missing or non-numeric entry counts as infinite."""
    return math.inf if x is None or isinstance(x, str) else float(x)


def quart(values):
    v = [float(x) for x in values if x is not None and math.isfinite(x)]
    if not v:
        return None
    return {"n": len(v), "min": min(v), "q1": float(np.percentile(v, 25)), "median": float(np.percentile(v, 50)),
            "q3": float(np.percentile(v, 75)), "max": max(v)}


def budget(p: dict, r: float, div: float = 12.0) -> float:
    """Budget value of a stored point with update threshold r (div 12: centred; 3: one-sided)."""
    return math.sqrt(p["cell"] ** 2 + p["rep0"] ** 2 * (1.0 + r * r / (div * p["q"] ** 2)) + p["dl"] ** 2
                     + p["sl"] ** 2)


def tolerated_r(p: dict, lim: float) -> float:
    x = (lim * lim - p["cell"] ** 2 - p["dl"] ** 2 - p["sl"] ** 2) / p["rep0"] ** 2 - 1.0
    return math.sqrt(12.0 * p["q"] ** 2 * x) if x > 0 else 0.0


def levels_dev(ref: dict, lv: dict) -> float:
    """Largest difference of two level evaluations in LSB; infinite if clipping flags or undefined entries differ."""
    out = 0.0
    for t in P.TYPES:
        x, y = ref[t][0], lv[t][0]
        if not np.array_equal(ref[t][1], lv[t][1]) or not np.array_equal(np.isnan(x), np.isnan(y)):
            return math.inf
        ok = ~np.isnan(x)
        if ok.any():
            out = max(out, float(np.max(np.abs(x[ok] - y[ok]))))
    return out


def path_str(path) -> str:
    out = ""
    for k in path:
        out += f"[{k}]" if isinstance(k, int) else (f".{k}" if out else str(k))
    return out


def plain(x):
    """JSON-safe copy: non-finite numbers as strings, readings by their first option."""
    if isinstance(x, Alt):
        return plain(x.options[0][1])
    if isinstance(x, Undefined):
        return "undefined"
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    if isinstance(x, float) and not math.isfinite(x):
        return repr(x)
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return plain(x.item())
    return x


# ------------------------------------------------------------------------------------------------- records
class S5iData:
    """The records of an S5i run that the analysis uses: terms, range values, data-line terms, scenario pairs."""

    def __init__(self, run_i: Path):
        self.run = run_i
        self.smoke = run_i.name.endswith("_smoke")
        self.sel = run_i / ("sel_smoke" if self.smoke else "sel")
        self.cfg = json.loads((run_i / "config_used.json").read_text())
        td = json.loads((self.sel / "terms.json").read_text())
        td0 = json.loads((self.sel / "terms_s5f.json").read_text())
        self.tm = T.Terms(td["setting"], td["replica"], td["g_lo"], td["dg"])        # e_sl, g_rms, e_dl
        self.tm0 = T.Terms(td0["setting"], td0["replica"], td0["g_lo"], td0["dg"])   # the replica estimate alone
        self.grid = [float(a) for a in td["grid"]]
        self.a = {"1": 1.0, "1d": float(td["a"]["1d"]), "30d": float(td["a"]["30d"]), "1y": float(td["a"]["1y"])}
        self.r_run = float(td["staleness"]["update_threshold_r"])
        n_rep = int(td["setting"]["replicas"])
        self.q = {}
        for row in td["replica"]:
            x = next(x for x in row["raw"]["per_N"] if int(x["N"]) == n_rep)
            self.q[self.gi(float(row["a"]))] = float(x.get("q_estimate", x["q_rms_ainf_over_ahat_minus_1"]))
        self.edl = json.loads((self.sel / "edl.json").read_text())
        self.vals = {}
        for r in [ROOT / x for x in self.cfg["range_runs"]] + [self.sel]:
            for ks, d in json.loads((r / "range.json").read_text())["vals"].items():
                own = self.vals.setdefault(ks, {})
                for pr, cols in d.items():
                    own.setdefault(pr, cols)
        self.guard = json.loads((ROOT / "experiments" / "S4_config.json").read_text())["cell_model"]["guards"]
        self.combos = json.loads((ROOT / self.cfg["plan_run"] / "plan.json").read_text())["combos"]
        self.pairs = scenario_pair_sets(self.combos)
        self.n = int(self.cfg["smoke"]["n_instances"] if self.smoke else self.cfg["n_instances"])

    def gi(self, a: float) -> int:
        return next(i for i, x in enumerate(self.grid) if abs(x - a) <= TOL_GRID)

    def rep(self, a: float, ls: str):
        """(replica estimate alone in LSB, q) at the grid factor a."""
        return self.tm0.e_rep(a, ls), self.q[self.gi(a)]

    def staleness_dev(self) -> float:
        """Largest |e_rep' - e_rep0 sqrt(1 + r^2 / (12 q^2))| in LSB over the grid and both level sets: the replica
        term of terms.json against the estimate alone of terms_s5f.json with the update threshold of the run."""
        return max(abs(self.tm.e_rep(a, ls) - self.tm0.e_rep(a, ls)
                       * math.sqrt(1.0 + self.r_run ** 2 / (12.0 * self.q[i] ** 2)))
                   for i, a in enumerate(self.grid) for ls in ("l16", "l15"))

    def model_points(self, scn: str, ks: str, col: str) -> list:
        node, d_v = ks.split("|")[1], float(ks.split("|")[2])
        g, ls = self.guard[node], level_set(col)
        out = []
        for pr, cols in self.vals.get(ks, {}).items():
            if pr not in self.pairs[scn] or col not in cols:
                continue
            dl = self.edl.get(ks, {}).get(pr.split(">")[1])
            if dl is None:
                continue
            st = cols[col]
            for e, a in ((st[0], st[1]), (st[2], 1.0), (st[3], self.a["1y"]), (st[4], self.a["1d"]),
                         (st[5], self.a["30d"])):
                rep0, q = self.rep(a, ls)
                out.append({"src": "model", "pair": pr, "a": a, "cell": num(e) / g, "rep0": rep0, "q": q,
                            "dl": dl[ls][self.gi(a)], "sl": self.tm.e_sl(a, d_v, node, ls)})
        return out


class Records:
    """The S5k run under check, its configuration and the S5i run it analyses."""

    def __init__(self, run_k: Path, notes: list):
        self.run = run_k
        self.cond = json.loads((run_k / "conditions.json").read_text())["conditions"]
        self.dec = json.loads((run_k / "decision.json").read_text())
        self.info = json.loads((run_k / "run_info.json").read_text())
        plan = json.loads((ROOT / "experiments" / "S5k_config.json").read_text())
        used = run_k / "config_used.json"
        self.cfg = json.loads(used.read_text()) if used.exists() else plan
        if self.cfg != plan:
            notes.append("config_used.json of the run differs from experiments/S5k_config.json; the check uses the "
                         "configuration of the run")
        self.smoke = bool(self.info.get("smoke", run_k.name.endswith("_smoke")))
        by_cfg = Path(self.cfg["s5i_smoke_run" if self.smoke else "s5i_run"]).name
        name = Path(str(self.info.get("s5i_run", by_cfg))).name
        if name != by_cfg:
            notes.append(f"run_info.json names the S5i run {name}, the configuration {by_cfg}; the check uses {name}")
        self.d = S5iData(ROOT / "results" / name)
        run_i = self.d.run
        self.state = json.loads((run_i / "state.json").read_text())
        rounds = sorted(int(m.group(1)) for m in (re.fullmatch(r"confirm_r(\d+)\.json", p.name)
                                                  for p in run_i.glob("confirm_r*.json")) if m)
        if not rounds:
            raise SystemExit(f"{run_i}: no confirmation round")
        self.last = rounds[-1]
        if self.last != self.state.get("round"):
            notes.append(f"S5i state.json is at round {self.state.get('round')}, the last confirmation record is of "
                         f"round {self.last}; the check takes round {self.last}")
        self.pools = {}
        for r in rounds:
            conf = json.loads((run_i / f"confirm_r{r}.json").read_text())
            self.pools.update(conf["pools"])
        self.rows = conf["rows"]
        if self.smoke:
            self.rows = self.rows[:int(self.cfg["smoke"]["max_conditions"])]
        cfgs = Q.load_all()
        self.cfg4, self.e3b = cfgs[2], cfgs[3]
        self.pt = self.cfg["pcm_temperature"]
        self.k_b, self.k0 = float(self.pt["k_eV_per_K"]), float(self.pt["kelvin_offset"])

    def lsb_per_mev(self, tp: float, tr: float, ls: str) -> float:
        """The S4t term per meV of spread: 15 (1 meV / k) |1/T_R - 1/T_P| rms_l(G_l / dG)."""
        return 15.0 * 1e-3 / self.k_b * abs(1.0 / (tr + self.k0) - 1.0 / (tp + self.k0)) * self.d.tm.g_rms[ls]

    def option_factor(self, opt: dict, tp: float, tr: float) -> float:
        """f = G(T_R) / G(T_P) of a device option, temperatures in C."""
        if "alpha_per_K" in opt:
            al, t0 = float(opt["alpha_per_K"]), float(opt["t0_c"])
            return (1.0 + al * (tp - t0)) / (1.0 + al * (tr - t0))
        return math.exp(-float(opt["ea_eV"]) / self.k_b * (1.0 / (tr + self.k0) - 1.0 / (tp + self.k0)))

    def scenario_factors(self, opt: dict, scn: str) -> list:
        tps = (27.0,) if scn == "C" else TEMPS
        out = []
        for f in sorted(self.option_factor(opt, tp, tr) for tp in tps for tr in TEMPS):
            if not out or abs(f - out[-1]) > 1e-12 * abs(f):
                out.append(f)
        return out

    def slope(self, name: str, opt: dict, tr: float) -> float:
        """|dlnG/dT| of a device option at the read temperature."""
        v = self.pt["dlnG_dT_per_K"][name]
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            return float(v)
        return float(opt["ea_eV"]) / (self.k_b * (tr + self.k0) ** 2)


class Cond:
    """One final condition: the S5i row with its stored model and pool points."""

    def __init__(self, rec: Records, row: dict):
        d = rec.d
        self.row = row
        self.scn, self.ks, self.col, self.lim, self.pair = row["scenario"], row["ks"], row["col"], float(row["L"]), \
            row["pair"]
        parts = self.ks.split("|")
        self.fam, self.node, self.d_v = parts[0], parts[1], float(parts[2])
        self.g, self.ls = d.guard[self.node], level_set(self.col)
        self.top = 14 if self.col.startswith("e14") else 15
        self.read = None if row["read"] is None else tuple(row["read"])
        self.tag_p, self.tag_r = self.pair.split(">")
        self.tp, self.tr = tag_info(self.tag_p)[1], tag_info(self.tag_r)[1]
        self.vdd = tag_info(self.tag_r)[2]
        self.mp = d.model_points(self.scn, self.ks, self.col)
        self.pp = []
        self.a, self.rep2 = {}, {}
        for name in DRIFT:
            p = row["points"][name]
            a = float(p["a"])
            rep0, q = d.rep(a, self.ls)
            self.pp.append({"src": "pool", "pair": self.pair, "a": a, "cell": float(p["e_sys"]) / self.g,
                            "rep0": rep0, "q": q, "dl": float(p["e_DL"]), "sl": float(p["e_SL"]), "name": name})
            self.a[name] = a
            self.rep2[name] = rep0 ** 2 * (1.0 + d.r_run ** 2 / (12.0 * q ** 2))


class PoolPair:
    """The device pools of the binding pair of a condition and our evaluations on them."""

    def __init__(self, rec: Records, c: Cond):
        self.rec, self.c = rec, c
        key = Q.parse_ks(c.ks)
        fam, node, d, k, inv, w, l = key
        name = N.hw_name((k, inv, w, l))
        self.inst = {tg: N.load_pools(ROOT / rec.pools[f"{name}@{tg}"]["file"])
                     for tg in dict.fromkeys([c.tag_p, c.tag_r])}
        self.cfg_c = N.cell_cfg_of(rec.cfg4, rec.e3b, key, rec.d.n)
        self.cm_p = E4.CellModel(self.inst[c.tag_p], self.cfg_c, P.DESIGN, "6T2M")
        self.cm_r = E4.CellModel(self.inst[c.tag_r], self.cfg_c, P.DESIGN, "6T2M")
        self.cache, self.evaluations = {}, 0
        self.keep, self.kept = None, {}          # factor whose level arrays are kept, and the arrays
        self.dl_a = {name: self.dl_formula(c.a[name]) for name in DRIFT}

    def dl_formula(self, a_total: float) -> float:
        """The data-line formula of S5f on the nominal curve of the read pool."""
        return self.rec.d.tm.e_dl(self.cm_r.map_curve, self.c.d_v, self.c.node, a_total)[self.c.ls]

    def levels(self, a_total: float) -> dict:
        self.evaluations += 1
        with np.errstate(all="ignore"):
            return S5I.levels_any(self.cm_p, self.cm_r, self.rec.d.n, a_total, self.c.node, self.c.read)

    def values(self, f: float) -> dict:
        """Per drift point at the factor f: e_sys, share of usable instance-levels, data-line term, line voltage."""
        if f in self.cache:
            return self.cache[f]
        c, n = self.c, self.rec.d.n
        out = {}
        for name in DRIFT:
            a = c.a[name]
            af = a * f
            lv = self.levels(af)
            if f == self.keep:
                self.kept[name] = lv
            with np.errstate(all="ignore"):
                enc = list(S5I.enc_rms(lv, c.top).values())
                tl = S5I.tails(lv, c.top)
            # a branch type with a level that has no usable instance makes e_sys infinite; Python's max skips a NaN
            # that is not the first element, so the test is made on every value (correction after the main run)
            e_sys = math.inf if any(not math.isfinite(x) for x in enc) else max(enc)
            share = min(tl[t]["n"] / ((c.top + 1) * n) for t in P.TYPES)
            e_dl = float(c.row["points"][name]["e_DL"]) * self.dl_formula(af) / self.dl_a[name]
            if c.node == "supply":
                line = max(self.cm_r.v_sp_nom.values()) + c.d_v / af
            else:
                line = float(E4.map_voltage(self.cm_r.map_curve, np.array([1.0]), af, c.d_v, self.cm_r.g_lo,
                                            self.cm_r.g_hi)[0])
            out[name] = {"e_sys": e_sys, "share_ok": share, "e_DL": e_dl, "line_voltage_v": line}
        self.cache[f] = out
        return out

    def other_path(self, f: float) -> float:
        """Largest difference in LSB between our evaluation and cell_levels_2 of S4p at the factor f."""
        c, n = self.c, self.rec.d.n
        if self.keep != f or len(self.kept) < len(DRIFT):
            self.keep, self.kept = f, {}
            self.cache.pop(f, None)
            self.values(f)
        out = 0.0
        for name in DRIFT:
            with np.errstate(all="ignore"):
                ref = P.cell_levels_2(self.inst[c.tag_p], self.inst[c.tag_r], self.cfg_c, c.node, n, c.a[name] * f,
                                      "tracked")
            out = max(out, levels_dev(ref, self.kept[name]))
        return out


# ------------------------------------------------------------------------------------------------- parts A, B, C
def part_a(rec: Records, c: Cond):
    r_run, lim = rec.d.r_run, c.lim
    if not c.mp:
        raise ValueError("no stored model point for this condition")
    per_r = {}
    for r in rec.cfg["update_thresholds_r"]:
        per_r[str(r)] = {"model_over_L": max(budget(p, r) for p in c.mp) / lim,
                         "pool_over_L": max(budget(p, r) for p in c.pp) / lim,
                         "model_over_L_one_sided": max(budget(p, r, 3.0) for p in c.mp) / lim,
                         "pool_over_L_one_sided": max(budget(p, r, 3.0) for p in c.pp) / lim}
    rt_m = min(tolerated_r(p, lim) for p in c.mp)
    rt_p = min(tolerated_r(p, lim) for p in c.pp)
    worst = min(c.mp + c.pp, key=lambda p: tolerated_r(p, lim))
    rt = tolerated_r(worst, lim)
    pool_dev = abs(max(budget(p, r_run) for p in c.pp) / lim - float(c.row["budget_sys_over_L"]))
    for p in c.pp:
        pool_dev = max(pool_dev, abs(budget(p, r_run) / lim - float(c.row["points"][p["name"]]["budget_sys_over_L"])))
    r1k = {"model_dev": abs(max(budget(p, r_run) for p in c.mp) / lim - float(c.row["model_lower_over_L"])),
           "pool_dev": pool_dev,
           "tolerated_r_dev": abs(budget(worst, rt) / lim - 1.0) if rt > 0 else 0.0}
    return {"per_r": per_r, "r_tolerated_model": rt_m, "r_tolerated_pool": rt_p, "r_tolerated": min(rt_m, rt_p)}, r1k


def part_b(rec: Records, c: Cond):
    lit = float(rec.pt["literature_sigma_meV"])
    best = small = None
    temps = {}
    for p in c.mp + c.pp:
        if p["pair"] not in temps:
            temps[p["pair"]] = pair_temps(p["pair"])
        tp, tr = temps[p["pair"]]
        if tp == tr:
            continue
        per = rec.lsb_per_mev(tp, tr, c.ls)
        b = budget(p, rec.d.r_run)
        sigma = math.sqrt(max(c.lim ** 2 - b ** 2, 0.0)) / per
        share = min(sigma / lit, 1.0)
        t_p, t_r = tp + rec.k0, tr + rec.k0
        t_star = 1.0 / (1.0 / t_p + share * (1.0 / t_r - 1.0 / t_p))
        e = {"sigma_meV": sigma, "source": p["src"], "pair": p["pair"], "a": p["a"], "lsb_per_meV": per,
             "span_K": abs(t_star - t_p), "t_prog_c": tp, "capped_at_pair": bool(sigma / lit >= 1.0),
             "dev": abs(math.sqrt(b ** 2 + (sigma * per) ** 2) / c.lim - 1.0) if sigma > 0 else 0.0}
        if best is None or sigma < best["sigma_meV"]:
            best = e
        if small is None or e["span_K"] < small["span_K"]:
            small = e
    return {"tolerated": best, "smallest_span": small}


def tolerated_range(grid: list, flags: list, tp: float, tr: float, t0: float):
    i1 = next(i for i, f in enumerate(grid) if abs(f - 1.0) <= 1e-12)
    if not flags[i1]:
        return None
    lo = hi = i1
    while lo > 0 and flags[lo - 1]:
        lo -= 1
    while hi < len(grid) - 1 and flags[hi + 1]:
        hi += 1

    def alpha(f):
        den = (tp - t0) - f * (tr - t0)
        return UNDEF if den == 0 else (f - 1.0) / den
    return {"low": grid[lo], "high": grid[hi], "low_at_grid_end": lo == 0, "high_at_grid_end": hi == len(grid) - 1,
            "first_outside_low": grid[lo - 1] if lo > 0 else None,
            "first_outside_high": grid[hi + 1] if hi < len(grid) - 1 else None,
            "alpha_per_K_at_low": alpha(grid[lo]), "alpha_per_K_at_high": alpha(grid[hi])}


def part_c(rec: Records, c: Cond, sf: dict, pp: PoolPair, flagdiff: list):
    """The factor block of a condition. pp: the pools (everything from our own evaluation), or None (e_sys, share,
    data-line term and line voltage are taken from the stored block sf). Returns (block, summary)."""
    d, pt = rec.d, rec.pt
    grid = [float(f) for f in pt["factor_grid"]]
    drop = float(pt["share_drop_allowed"])
    v_max = c.vdd - float(pt["v_margin"])
    if c.node == "supply":
        v_max = min(v_max, float(pt["sl_full_scale_v"]))
    share1 = {}

    def at(f: float, inp: dict) -> dict:
        pts, b_ok, b_ok_ratio, sh_ok, sh_ok_min, v_ok = {}, True, True, True, True, True
        for name in DRIFT:
            af = c.a[name] * f
            x = inp[name]
            e_sys, e_dl = num(x["e_sys"]), float(x["e_DL"])
            e_sl = d.tm.e_sl(af, c.d_v, c.node, c.ls)
            b = math.sqrt((e_sys / c.g) ** 2 + c.rep2[name] + e_dl ** 2 + e_sl ** 2)
            p = {"a_total": af, "e_SL": e_sl, "budget_over_L": b / c.lim,
                 "read_voltage_v": c.d_v / af if c.node == "supply" else c.d_v}
            if pp is not None:
                p.update(e_sys=e_sys, share_ok=x["share_ok"], e_DL=e_dl, line_voltage_v=x["line_voltage_v"])
            pts[name] = p
            b_ok = b_ok and b <= c.lim
            b_ok_ratio = b_ok_ratio and b / c.lim <= 1.0
            v_ok = v_ok and bool(x["line_voltage_v"] <= v_max)
            if share1:
                sh_ok = sh_ok and x["share_ok"] >= share1[name] - drop
                sh_ok_min = sh_ok_min and x["share_ok"] >= min(share1.values()) - drop
        if (b_ok, sh_ok) != (b_ok_ratio, sh_ok_min):
            flagdiff.append({"ks": c.ks, "pair": c.pair, "factor": f, "budget_le_L": [b_ok, b_ok_ratio],
                             "share_rule": [sh_ok, sh_ok_min]})
        return {"factor": f, "points": pts, "feasible": v_ok,
                "worst_budget_over_L": max(p["budget_over_L"] for p in pts.values()),
                "within": bool(v_ok and b_ok and sh_ok)}

    def stored_points(entry, f):
        if abs(float(entry["factor"]) - f) > TOL_REL * abs(f):
            raise ValueError(f"stored factor {entry['factor']!r} where {f!r} is expected")
        return entry["points"]

    first = next((rec.option_factor(o, c.tp, c.tr) for o in pt["options"].values() if "alpha_per_K" in o), None)
    if pp is not None:
        pp.keep = first                # its level arrays are compared with cell_levels_2 below
    i1 = next(i for i, f in enumerate(grid) if abs(f - 1.0) <= 1e-12)
    in1 = pp.values(grid[i1]) if pp is not None else stored_points(sf["grid"][i1], grid[i1])
    share1.update({name: in1[name]["share_ok"] for name in DRIFT})
    table = []
    for i, f in enumerate(grid):
        table.append(at(f, pp.values(f) if pp is not None else stored_points(sf["grid"][i], f)))
    block = {"temps_c": [c.tp, c.tr], "linear_read": c.read is None, "grid": table,
             "tolerated": tolerated_range(grid, [e["within"] for e in table], c.tp, c.tr,
                                          float(next(o["t0_c"] for o in pt["options"].values() if "t0_c" in o))),
             "options": {}}
    summ = {"own": {}, "all_within": {}, "diff": {}}
    room = min(math.sqrt(max(c.lim ** 2 - budget(p, d.r_run) ** 2, 0.0)) for p in c.pp)
    block["replica_array_difference_K"] = {}
    for name, opt in pt["options"].items():
        f_own = rec.option_factor(opt, c.tp, c.tr)
        so = sf["options"][name] if pp is None else None
        own = at(f_own, pp.values(f_own) if pp is not None else stored_points(so["own_pair"], f_own))
        lst, flags = [], []
        fs = rec.scenario_factors(opt, c.scn)
        for j, f in enumerate(fs):
            if pp is not None:
                e = at(f, pp.values(f))
            elif abs(f - f_own) <= 1e-12 * abs(f):
                e = own
            elif abs(f - 1.0) <= 1e-12:
                e = table[i1]
            else:
                e = None
            if e is not None:
                lst.append({"factor": f, "within": e["within"], "feasible": e["feasible"],
                            "worst_budget_over_L": e["worst_budget_over_L"]})
                flags.append(e["within"])
            else:                  # no stored points for this factor: its flag is an input
                lst.append({"factor": f})
                flags.append(bool(so["scenario_factors"][j]["within"])
                             if len(so["scenario_factors"]) == len(fs) else None)
        block["options"][name] = {"own_pair": own, "scenario_factors": lst,
                                  "all_scenario_factors_within": None if None in flags else all(flags)}
        block["replica_array_difference_K"][name] = room / (15.0 * rec.slope(name, opt, c.tr) * d.tm.g_rms[c.ls])
        summ["own"][name] = (own["within"], own["feasible"], own["worst_budget_over_L"])
        summ["all_within"][name] = block["options"][name]["all_scenario_factors_within"]
        summ["diff"][name] = block["replica_array_difference_K"][name]
    s1 = [share1[name] for name in DRIFT]
    block["share_ok_at_1"] = Alt(("the smallest of the four drift points", min(s1)), ("at a = 1", s1[0]),
                                 ("at a(1 y)", s1[-1]), ("the largest of the four drift points", max(s1)))
    if pp is not None:
        block["r3k_dev"] = max(abs(in1[name]["e_sys"] - float(c.row["points"][name]["e_sys"])) for name in DRIFT)
        if c.read is None and c.tp != c.tr and first is not None:
            block["r3k_other_path_dev"] = pp.other_path(first)
        else:
            block["r3k_other_path_dev"] = Alt(("0 where the comparison does not apply", 0.0),
                                              ("null where the comparison does not apply", None))
        block["dl_curve_dev"] = max(abs(pp.dl_a[name] / float(c.row["points"][name]["e_DL"]) - 1.0)
                                    for name in DRIFT)
    summ.update(tolerated=block["tolerated"], linear=c.read is None, two=c.tp != c.tr)
    for k in ("r3k_dev", "r3k_other_path_dev", "dl_curve_dev"):
        v = block.get(k) if pp is not None else sf.get(k)
        if isinstance(v, Alt):
            v = sf.get(k)
        summ[k] = 0.0 if v is None else float(v)
    return block, summ


# ------------------------------------------------------------------------------------------------- decision
def amendment_2(rec: Records, d: S5iData) -> dict:
    """The lower bound of the S5f selections with the update threshold r in the replica term: per threshold the
    number of records above their limit and the largest value over L."""
    sel = json.loads((ROOT / rec.cfg["s5f_run"] / "selections.json").read_text())
    recs = []
    for x in sel["selections"]:
        enc, read, _ = x["group"].split("|")
        if enc == "W14":
            col = "e14" if read == "linear" else "e14_nl"
        else:
            col = "e15" if read == "linear" else f"e15|{read}"
        for tab in ("U", "M"):
            for r in x[tab].values():
                if isinstance(r, dict) and "ks" in r and "L_lsb" in r:
                    recs.append((float(r["L_lsb"]), d.model_points(x["scenario"], r["ks"], col)))
    out = {"records": len(recs)}
    for key in rec.cfg["amendment_2_counts"]:
        vals = [max(budget(p, float(key)) for p in mp) / lim for lim, mp in recs]
        out[key] = [sum(v > 1.0 for v in vals), max(vals)]
    return out


def count_and_largest(x):
    """[count, largest value over L] of a stored amendment-2 entry, whatever its layout; None if not understood."""
    v = list(x.values()) if isinstance(x, dict) else list(x) if isinstance(x, (list, tuple)) else []
    ints = [y for y in v if isinstance(y, int) and not isinstance(y, bool)]
    floats = [y for y in v if isinstance(y, float)]
    return [ints[0], floats[0]] if len(ints) == 1 and len(floats) == 1 else None


def decision(rec: Records, summ: list, amend) -> dict:
    cfg, pt, d = rec.cfg, rec.pt, rec.d
    kk = len(summ)
    lit = float(pt["literature_sigma_meV"])

    def top(key):
        return max([s[key] for s in summ] + [0.0])

    # gate
    r1 = {"max_model_dev": top("model_dev"), "max_pool_dev": top("pool_dev"),
          "max_tolerated_r_dev": top("tolerated_r_dev"), "max_tolerated_sigma_dev": top("sigma_dev")}
    r1_pass = all(v <= 1e-9 for v in r1.values())
    ref = cfg["amendment_2_counts"]
    if amend is None:
        r1["amendment_2"] = {**{k: list(v) for k, v in ref.items()}, "computed": False}
    else:
        r1["amendment_2"] = {**{k: Alt(("as computed", amend[k]), ("rounded to four decimals",
                                                                    [amend[k][0], round(amend[k][1], 4)]))
                                for k in ref}, "computed": True}
        r1_pass = r1_pass and all(amend[k][0] == ref[k][0] and abs(amend[k][1] - ref[k][1]) <= 5e-5 for k in ref)
    r1["pass"] = bool(r1_pass)
    r2v = {pr: rec.lsb_per_mev(*pair_temps(pr), "l16") for pr in pt["s4t_lsb_per_mev"]}
    r2 = {"values": r2v, "pass": all(abs(v - pt["s4t_lsb_per_mev"][pr]) <= 1e-3 for pr, v in r2v.items())}
    r3 = {"max_dev_lsb": top("r3k_dev"), "max_other_path_dev_lsb": top("r3k_other_path_dev"),
          "max_dl_curve_dev": top("dl_curve_dev")}
    r3["pass"] = bool(r3["max_dev_lsb"] <= 1e-12 and r3["max_other_path_dev_lsb"] <= 1e-9
                      and r3["max_dl_curve_dev"] <= 0.02)
    gate = {"R1k": r1, "R2k": r2, "R3k": r3, "pass": bool(r1["pass"] and r2["pass"] and r3["pass"])}

    # part A
    upd, q1 = {}, {}
    for r in cfg["update_thresholds_r"]:
        key = str(r)
        n_upd = math.ceil(abs(math.log(d.a["1y"])) / -math.log(1.0 - r))
        mo = [s["per_r"][key]["model_over_L"] for s in summ]
        po = [s["per_r"][key]["pool_over_L"] for s in summ]
        one = [max(s["per_r"][key]["model_over_L_one_sided"], s["per_r"][key]["pool_over_L_one_sided"]) for s in summ]
        either = sum(m > 1.0 or p > 1.0 for m, p in zip(mo, po))
        upd[key] = {"updates_first_year_drift_only": n_upd, "exceed_model": sum(m > 1.0 for m in mo),
                    "exceed_pool": sum(p > 1.0 for p in po), "exceed_either": either,
                    "worst_over_L": max(mo + po), "exceed_either_one_sided": sum(v > 1.0 for v in one)}
        q1[f"r={key}"] = f"MEET_BUDGET_{kk - either}/{kk} ({n_upd} updates in the first year for drift alone)"
    groups = [(scn, fam) for scn in ("C", "G") for fam in ("U", "M")]
    r_tol = {"all": quart([s["r_tolerated"] for s in summ])}
    ea = {}
    for scn, fam in groups:
        cs = [s for s in summ if s["scn"] == scn and s["fam"] == fam]
        r_tol[f"{scn} {fam}"] = quart([s["r_tolerated"] for s in cs])
        ea[f"{scn} {fam}"] = {
            "sigma_meV": quart([s["sigma"] for s in cs]), "smallest_span_K": quart([s["span"] for s in cs]),
            "smallest_span_K_by_programming_temperature": {
                str(int(t)): quart([s["span"] for s in cs if s["span_tp"] == t]) for t in TEMPS}}

    # part B: M over its baseline U
    sig = {(s["scn"], slot): s["sigma"] for s in summ for slot in s["slots"]}
    ratios = {}
    for s in summ:
        for slot in s["slots"]:
            grp, tab, name = slot.rsplit(" ", 2)
            if tab != "M":
                continue
            su = sig.get((s["scn"], f"{grp} U {name.split('>')[0]}"))
            if su is None or not su > 0:
                continue
            ratios[f"{s['scn']} {slot}"] = {"scenario": s["scn"], "slot": slot, "sigma_U_meV": su,
                                           "sigma_M_meV": s["sigma"], "ratio": s["sigma"] / su}

    # part C
    def own_block(cs, name):
        return {"within_at_own_pair": sum(s["own"][name][0] for s in cs),
                "not_feasible_at_own_pair": sum(not s["own"][name][1] for s in cs),
                "worst_budget_over_L_at_own_pair": quart([s["own"][name][2] for s in cs])}

    tf = {}
    for name in pt["options"]:
        tf[name] = {}
        for kind, lin in (("linear_read", True), ("nonlinear_read", False)):
            cs = [s for s in summ if s["linear"] == lin]
            two = [s for s in cs if s["two"]]
            a_all, a_two = own_block(cs, name), own_block(two, name)
            tf[name][kind] = {
                "conditions": len(cs), "pair_with_two_temperatures": len(two),
                "within_at_every_factor_of_the_scenario": sum(bool(s["all_within"][name]) for s in cs),
                "by_scenario": {scn: {"conditions": sum(s["scn"] == scn for s in cs),
                                      "within_at_every_factor": sum(bool(s["all_within"][name]) for s in cs
                                                                    if s["scn"] == scn)} for scn in ("C", "G")},
                **{k: Alt(("all conditions of the read class", a_all[k]), ("pairs with two temperatures", a_two[k]))
                   for k in a_all}}

    def range_block(cs):
        tol = [s for s in cs if s["tolerated"] is not None]
        nodes = [n_ for n_ in ("dac_remap", "supply") if any(s["node"] == n_ for s in cs)]
        return {"not_within_at_factor_1": len(cs) - len(tol),
                "low": quart([s["tolerated"]["low"] for s in tol]),
                "high": quart([s["tolerated"]["high"] for s in tol]),
                "low_at_grid_end": sum(s["tolerated"]["low_at_grid_end"] for s in tol),
                "high_at_grid_end": sum(s["tolerated"]["high_at_grid_end"] for s in tol),
                "by_node": {n_: {"low": quart([s["tolerated"]["low"] for s in tol if s["node"] == n_]),
                                 "high": quart([s["tolerated"]["high"] for s in tol if s["node"] == n_])}
                            for n_ in nodes}}

    lin = [s for s in summ if s["linear"]]
    k3 = sum(bool(s["all_within"][n_]) for n_, o in pt["options"].items() if "alpha_per_K" in o for s in lin)
    labels = {"Q1k": q1,
              "Q2k": f"S4T_BOOKKEEPING_CELLS_TOLERATING_15MEV_{sum(s['sigma'] >= lit for s in summ)}/{kk}",
              "Q3k": ("PROJECTED_COEFFICIENT_AT_BINDING_PAIR_POOLS_WITHIN_BUDGET_AT_EVERY_FACTOR_OF_THE_SCENARIO_"
                      f"{k3}/{len(lin)} (linear read)")}
    return {"gate": gate, "labels": labels if gate["pass"] else {}, "labels_if_gate_passed": labels,
            "conditions": kk, "update_threshold_of_the_run": d.r_run, "update_threshold": upd, "r_tolerated": r_tol,
            "ea_in_cell_budget": ea, "ea_slot_ratios": ratios,
            "ea_ratio_M_over_U": quart([v["ratio"] for v in ratios.values()]),
            "temperature_factor": tf,
            "tolerated_factor_range": Alt(("all conditions", range_block(summ)),
                                          ("linear-read conditions", range_block(lin))),
            "replica_array_temperature_difference_K": {
                n_: Alt(("all conditions", quart([s["diff"][n_] for s in summ])),
                        ("linear-read conditions", quart([s["diff"][n_] for s in lin]))) for n_ in pt["options"]}}


# ------------------------------------------------------------------------------------------------- comparison
class Compare:
    """Stored values against ours, with counts and largest deviations per part."""

    def __init__(self, part_of):
        self.part_of = part_of
        self.stat, self.mismatches, self.readings, self.not_ours = {}, [], {}, {}

    def part(self, path) -> dict:
        return self.stat.setdefault(self.part_of(path), self.empty())

    @staticmethod
    def empty() -> dict:
        return {"values": 0, "numbers": 0, "exact": 0, "identical": 0, "max_rel": 0.0, "max_rel_at": None,
                "max_abs": 0.0, "max_abs_at": None, "max_abs_lsb": 0.0, "max_abs_lsb_at": None,
                "max_abs_check": 0.0, "max_abs_check_at": None}

    def miss(self, path, s, m, why) -> None:
        self.mismatches.append({"at": path_str(path), "stored": plain(s), "ours": plain(m), "why": why})

    def merge(self, other: "Compare") -> None:
        for name, st in other.stat.items():
            own = self.stat.setdefault(name, self.empty())
            for k in ("values", "numbers", "exact", "identical"):
                own[k] += st[k]
            for k in ("max_rel", "max_abs", "max_abs_lsb", "max_abs_check"):
                if st[k] > own[k]:
                    own[k], own[k + "_at"] = st[k], st[k + "_at"]
        self.mismatches += other.mismatches
        self.readings.update(other.readings)
        for k, v in other.not_ours.items():
            self.not_ours[k] = self.not_ours.get(k, 0) + v

    def leaves(self, x) -> int:
        if isinstance(x, dict):
            return sum(self.leaves(v) for v in x.values())
        if isinstance(x, list):
            return sum(self.leaves(v) for v in x)
        return 1

    def value(self, path, s, m) -> None:
        if isinstance(m, Alt):
            trials = []
            for label, cand in m.options:
                t = Compare(self.part_of)
                t.value(path, s, cand)
                trials.append(t)
                if not t.mismatches:
                    break
            same = len({json.dumps(plain(v), sort_keys=True) for _, v in m.options}) == 1
            self.readings[path_str(path)] = {
                "matched": m.options[len(trials) - 1][0] if not trials[-1].mismatches else None,
                "readings": [lab for lab, _ in m.options], "distinguishable_in_this_run": not same}
            self.merge(trials[-1] if not trials[-1].mismatches else trials[0])
            return
        if isinstance(m, dict):
            if not isinstance(s, dict):
                return self.miss(path, s, "a record", "the stored entry is not a record")
            if not m and s:
                return self.miss(path, s, m, "entries are stored where ours has none")
            for k, v in m.items():
                if k not in s:
                    self.miss(path + (k,), None, v, "not in the stored record")
                else:
                    self.value(path + (k,), s[k], v)
            for k, v in s.items():
                if k not in m:
                    key = f"{self.part_of(path + (k,))}: {k}"
                    self.not_ours[key] = self.not_ours.get(key, 0) + self.leaves(v)
            return
        if isinstance(m, (list, tuple)):
            if not isinstance(s, list) or len(s) != len(m):
                return self.miss(path, s, m, "lists of different length")
            for i, (sv, mv) in enumerate(zip(s, m)):
                self.value(path + (i,), sv, mv)
            return
        st = self.part(path)
        st["values"] += 1
        if isinstance(m, Undefined):
            st["exact"] += 1
            if not (s is None or (isinstance(s, float) and not math.isfinite(s))):
                self.miss(path, s, m, "a value is stored where ours is not defined")
            return
        if m is None or isinstance(m, (bool, str)) or (isinstance(m, int) and not isinstance(m, bool)):
            st["exact"] += 1
            if type(s) is not type(m) or s != m:
                self.miss(path, s, m, "not equal")
            return
        st["numbers"] += 1
        if isinstance(s, bool) or not isinstance(s, (int, float)):
            return self.miss(path, s, m, "the stored entry is not a number")
        s, m = float(s), float(m)
        key = path[-1]
        if math.isnan(s) or math.isnan(m):
            ok = math.isnan(s) and math.isnan(m)
            st["identical"] += ok
        elif math.isinf(s) or math.isinf(m):
            ok = s == m
            st["identical"] += ok
        else:
            dev = abs(s - m)
            rel = dev / max(abs(s), abs(m)) if dev else 0.0
            st["identical"] += dev == 0.0
            if dev > st["max_abs"]:
                st["max_abs"], st["max_abs_at"] = dev, path_str(path)
            if key in CHECK_TOL:
                ok = dev <= CHECK_TOL[key] or rel <= TOL_REL
                if dev > st["max_abs_check"]:
                    st["max_abs_check"], st["max_abs_check_at"] = dev, path_str(path)
            elif key in LSB_KEYS:
                ok = dev <= TOL_LSB
                if dev > st["max_abs_lsb"]:
                    st["max_abs_lsb"], st["max_abs_lsb_at"] = dev, path_str(path)
            else:
                ok = rel <= TOL_REL or dev <= TOL_ABS
                if dev > TOL_ABS and rel > st["max_rel"]:
                    st["max_rel"], st["max_rel_at"] = rel, path_str(path)
        if not ok:
            self.miss(path, s, m, "outside the tolerance")


def part_name(path) -> str:
    if path[0] == "decision":
        return "decision"
    if len(path) < 3:
        return "header"
    if path[2] in ("update", "r1k"):
        return "A"
    if path[2] == "ea":
        return "B"
    if path[2] == "factor":
        return "C_pools" if path[-1] in POOL_KEYS else "C"
    return "header"


# ------------------------------------------------------------------------------------------------- run
def choose(rows: list, n_sample: int, every: bool) -> list:
    """The conditions whose part C is evaluated on the pools: all, or a seeded sample with every class."""
    if every or len(rows) <= n_sample:
        return list(range(len(rows)))
    order = [int(i) for i in np.random.default_rng(SAMPLE_SEED).permutation(len(rows))]

    def cls(r):
        p = r["ks"].split("|")
        return (r["scenario"], p[0], p[1], r["read"] is None, level_set(r["col"]))
    picked, seen = [], set()
    for i in order:
        if cls(rows[i]) not in seen:
            seen.add(cls(rows[i]))
            picked.append(i)
    for i in order:
        if len(picked) >= n_sample:
            break
        if i not in picked:
            picked.append(i)
    return sorted(picked)


def dev_run_quotes(rec: Records, summ: list, notes: list) -> None:
    """The numbers the protocol quotes from the dev run on the S5i smoke run ('Known before the freeze', this plan),
    against ours. Only for a smoke run of six conditions."""
    if not rec.smoke or len(summ) != 6:
        return
    first = next(n_ for n_, o in rec.pt["options"].items() if "alpha_per_K" in o)
    second = next(n_ for n_, o in rec.pt["options"].items() if "ea_eV" in o)
    got = {"first option within at the own pair": (sum(s["own"][first][0] for s in summ), 3),
           "first option within at every factor of the scenario": (sum(bool(s["all_within"][first]) for s in summ), 2),
           "Arrhenius within at the own pair": (sum(s["own"][second][0] for s in summ), 0),
           "Arrhenius not realisable": (sum(not s["own"][second][1] for s in summ), 2)}
    diff = [f"{k}: ours {v[0]}, protocol {v[1]}" for k, v in got.items() if v[0] != v[1]]
    sig = [s["sigma"] for s in summ]
    if min(sig) != 0.0 or abs(max(sig) - 1.2) >= 0.05:
        diff.append(f"tolerated spread: ours {min(sig):.2f} to {max(sig):.2f} meV, protocol 0 to 1.2 meV")
    for s in summ:
        t = s["tolerated"]
        if t is None:
            continue
        if s["node"] == "dac_remap" and (t["low"] not in (0.7, 0.8) or t["high"] != 2.0):
            diff.append(f"input remap: {s['scn']} {s['ks']} holds from {t['low']:g} to {t['high']:g}; the protocol "
                        "says the cells at the input remap held from 0.7 or 0.8 up to 2")
        if s["node"] == "supply" and (t["low"], t["high"]) != (1.0, 1.5):
            diff.append(f"supply node: {s['scn']} {s['ks']} holds from {t['low']:g} to {t['high']:g}; the protocol "
                        "says one supply-node cell held from 1 to 1.5")
    if diff:
        notes.append("numbers the protocol quotes from the dev run on the S5i smoke run ('Known before the freeze') "
                     "that our values of this run do not show: " + "; ".join(diff))
    else:
        notes.append("the numbers the protocol quotes from the dev run on the S5i smoke run are met")


def observations(rec: Records, summ: list, notes: list) -> None:
    """Points of the stored records that a reader of the protocol should know; none of them decides the result."""
    st, dec = rec.state, rec.dec
    if st.get("status") != "confirmed":
        exc = [i for i, row in enumerate(rec.rows) if row.get("exceeds")]
        notes.append(f"the S5i run {rec.d.run.name} has status {st.get('status')!r}, not 'confirmed'; "
                     f"{len(exc)} of its {len(rec.rows)} final conditions exceed in the pools (conditions {exc}). "
                     "The statement of Q1k that every condition meets the budget at the threshold of the run holds "
                     "for a confirmed run only")
    a2 = dec.get("gate", {}).get("R1k", {}).get("amendment_2", {})
    if a2.get("computed") is False and dec.get("gate", {}).get("R1k", {}).get("pass"):
        notes.append("gate.R1k.pass is true although the third part of R1k (the counts of S5i amendment 2 on the S5f "
                     "records) was not computed in this run (amendment_2.computed is false; the stored numbers are "
                     "those of the configuration). The labels of this run therefore do not rest on the full R1k")
    n_m = sum(slot.rsplit(" ", 2)[1] == "M" for s in summ for slot in s["slots"])
    n_r = len(dec.get("ea_slot_ratios", []))
    if n_r < n_m:
        notes.append(f"ea_slot_ratios holds {n_r} of the {n_m} M slots: a slot is left out where its baseline U is "
                     "not among the conditions or tolerates no spread. decision.json does not say how many were "
                     "left out, so the quartiles of the ratio read as if they covered every slot")
    cells = len({s["ks"] for s in summ})
    if cells != len(summ):
        notes.append(f"the label Q2k says CELLS; it counts the {len(summ)} conditions, which hold {cells} different "
                     "cells")
    zero = [i for i, s in enumerate(summ) if s["sigma"] == 0.0 or s["r_tolerated"] == 0.0]
    if zero:
        notes.append(f"conditions {zero} tolerate no activation-energy spread or no update threshold: a stored point "
                     "is at or above L already. Their R1k deviations (tolerated_r_dev, dev) are stored as 0, so the "
                     "second part of R1k says nothing about them")
    # the read voltage at the supply node, against the statement under 'Not modelled'
    volts = [(p["read_voltage_v"], i, e["factor"]) for i, c in enumerate(rec.cond) if c["ks"].split("|")[1] == "supply"
             for e in c["factor"]["grid"] if e["feasible"] for p in e["points"].values()]
    if volts:
        v, i, f = max(volts)
        opt = next(o for o in rec.pt["options"].values() if "alpha_per_K" in o)
        f_min = min(rec.scenario_factors(opt, "G"))
        notes.append(f"supply node: the largest PCM read voltage of a realisable grid entry is {v:.3f} V (condition "
                     f"{i}, f = {f:g}). The protocol ('Not modelled') says 'up to about 0.9 V for f < 1'; that is "
                     f"the value at the smallest factor of the first option ({f_min:.3f}: D = 0.3 V gives "
                     f"{0.3 / (rec.d.a['1y'] * f_min):.3f} V at one year), not that of the factor grid")
    dev_run_quotes(rec, summ, notes)
    then = rec.info.get("s5i_state")
    if then is not None and then != st:
        notes.append(f"state.json of the S5i run has changed since the S5k run (then round {then.get('round')}, "
                     f"status {then.get('status')!r}; now round {st.get('round')}, status {st.get('status')!r})")
    sha = rec.info.get("sha256", {})
    changed = []
    for name, h in sha.items():
        if Path(name).name == Path(NOT_READ).name:     # never opened by this check
            continue
        p = ROOT / name
        if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest() != h:
            changed.append(name)
    if changed:
        notes.append(f"files that differ from the hashes of run_info.json: {changed}")
    if any(Path(name).name == Path(NOT_READ).name for name in sha):
        notes.append(f"the hash of {NOT_READ} in run_info.json was not verified: this check does not open that file")


def compare_decision(rec: Records, summ: list, amend, stored_a2: dict, cmp: Compare, notes: list) -> None:
    """decision.json against ours. The list of slot ratios is compared by scenario and slot, and the amendment-2
    record of a main run as one count and one value per threshold."""
    mine_dec = decision(rec, summ, amend)
    dec = dict(rec.dec)
    lst = dec.get("ea_slot_ratios")
    if isinstance(lst, list) and all(isinstance(x, dict) and "scenario" in x and "slot" in x for x in lst):
        keys = [f"{x['scenario']} {x['slot']}" for x in lst]
        if keys != list(mine_dec["ea_slot_ratios"]) and sorted(keys) == sorted(mine_dec["ea_slot_ratios"]):
            notes.append("ea_slot_ratios: same entries as ours in another order")
        if len(set(keys)) != len(keys):
            cmp.miss(("decision", "ea_slot_ratios"), keys, None, "a slot is listed twice")
        dec["ea_slot_ratios"] = dict(zip(keys, lst))
        for k in dec["ea_slot_ratios"]:
            if k not in mine_dec["ea_slot_ratios"]:
                cmp.miss(("decision", "ea_slot_ratios", k), dec["ea_slot_ratios"][k], None, "not among ours")
    if amend is not None:                              # the run computed the counts of amendment 2
        a2 = dict(stored_a2)
        for k in rec.cfg["amendment_2_counts"]:
            pair = count_and_largest(a2.get(k))
            if pair is None:
                cmp.miss(("decision", "gate", "R1k", "amendment_2", k), a2.get(k), amend[k],
                         "layout of the stored entry not understood")
                pair = amend[k]
            a2[k] = pair
        dec["gate"] = dict(dec["gate"], R1k=dict(dec["gate"]["R1k"], amendment_2=a2))
    cmp.value(("decision",), dec, mine_dec)


def main() -> int:
    ap = argparse.ArgumentParser(description="S5k check R4k (independent check)")
    ap.add_argument("--run", required=True, help="results/S5k_<stamp>")
    ap.add_argument("--all", action="store_true", help="part C from the pools for every condition")
    ap.add_argument("--sample", type=int, default=SAMPLE, help="conditions with part C from the pools")
    ap.add_argument("--amendment-2", action="store_true",
                    help="compute the counts of S5i amendment 2 also when the run did not")
    ap.add_argument("--out", default=None, help="output file (default <run>/independent_check.json)")
    args = ap.parse_args()
    warnings.simplefilter("ignore", RuntimeWarning)
    t0 = time.time()
    run_k = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    notes: list = []
    rec = Records(run_k, notes)
    d = rec.d
    print(f"S5k check R4k: {run_k} (written without reading {NOT_READ})")
    print(f"  S5i run {d.run.name} (round {rec.last}, status {rec.state.get('status')}), {len(rec.rows)} final "
          f"conditions, pools of {d.n} instances, update threshold {d.r_run}")
    if scenario_pair_sets(d.combos) != S5I.scenario_pairs(d.combos):
        notes.append("our pairs of the scenarios differ from S5i_poolsignoff.scenario_pairs")
    if d.staleness_dev() > 1e-12:
        notes.append(f"the replica term of terms.json is not the estimate alone of terms_s5f.json with the update "
                     f"threshold {d.r_run} (largest difference {d.staleness_dev():.3e} LSB)")
    cmp = Compare(part_name)
    if len(rec.rows) != len(rec.cond):
        cmp.miss(("conditions",), len(rec.cond), len(rec.rows), "number of conditions")
    chosen = set(choose(rec.rows, args.sample, args.all))
    summ, ours, flagdiff, failed = [], [], [], 0
    n_eval = 0
    for i, (row, s) in enumerate(zip(rec.rows, rec.cond)):
        t1 = time.time()
        try:
            c = Cond(rec, row)
            if row.get("guard") is not None and float(row["guard"]) != float(c.g):
                notes.append(f"condition {i}: the guard of the S5i row ({row['guard']}) is not that of S4_config.json")
            mine = {k: row[k] for k in ("scenario", "ks", "col", "L", "pair", "slots", "read")}
            mine["update"], mine["r1k"] = part_a(rec, c)
            mine["ea"] = part_b(rec, c)
            pp = PoolPair(rec, c) if i in chosen else None
            mine["factor"], sm = part_c(rec, c, s["factor"], pp, flagdiff)
            n_eval += pp.evaluations if pp is not None else 0
        except Exception as exc:                       # a condition that cannot be evaluated is a mismatch
            failed += 1
            cmp.miss(("conditions", i), "(stored)", None, f"could not be evaluated: {type(exc).__name__}: {exc}")
            continue
        cmp.value(("conditions", i), s, mine)
        ea = mine["ea"]
        sm.update(scn=c.scn, fam=c.fam, node=c.node, ks=c.ks, slots=list(row["slots"]),
                  per_r=mine["update"]["per_r"], r_tolerated=mine["update"]["r_tolerated"], **mine["r1k"],
                  sigma=ea["tolerated"]["sigma_meV"], sigma_dev=ea["tolerated"]["dev"],
                  span=ea["smallest_span"]["span_K"], span_tp=ea["smallest_span"]["t_prog_c"])
        summ.append(sm)
        ours.append({"condition": i, "scenario": c.scn, "ks": c.ks, "pair": c.pair,
                     "part_C": "pools" if pp is not None else "stored pool values",
                     "r_tolerated": sm["r_tolerated"], "sigma_meV": sm["sigma"],
                     "range": None if sm["tolerated"] is None else [sm["tolerated"]["low"], sm["tolerated"]["high"]]})
        if pp is not None:
            print(f"  condition {i:3d} {c.scn} {c.ks} {c.pair}: part C from the pools, {pp.evaluations} "
                  f"evaluations, {time.time() - t1:.1f} s", flush=True)

    # decision.json
    amend = None
    stored_a2 = rec.dec.get("gate", {}).get("R1k", {}).get("amendment_2", {})
    a2_own = None
    if args.amendment_2 or stored_a2.get("computed"):
        main_run = ROOT / rec.cfg["s5i_run"]
        try:
            a2_own = amendment_2(rec, d if d.run == main_run else S5iData(main_run))
        except Exception as exc:
            if stored_a2.get("computed"):
                failed += 1
            notes.append(f"the counts of amendment 2 could not be computed on {main_run.name}: "
                         f"{type(exc).__name__}: {exc}")
        else:
            print(f"  amendment 2 on {main_run.name}: " + ", ".join(
                f"r = {k}: {v[0]} records, largest {v[1]:.5f} L" for k, v in a2_own.items() if k != "records")
                + f" ({a2_own['records']} records)")
            if stored_a2.get("computed"):
                amend = a2_own
    if failed:
        cmp.miss(("decision",), "(stored)", None, f"{failed} parts could not be evaluated (see the mismatches and "
                                                    "notes)")
    else:
        try:
            compare_decision(rec, summ, amend, stored_a2, cmp, notes)
        except Exception as exc:                       # a decision that cannot be evaluated is a mismatch
            cmp.miss(("decision",), "(stored)", None, f"could not be evaluated: {type(exc).__name__}: {exc}")
        try:
            observations(rec, summ, notes)
        except Exception as exc:
            notes.append(f"the observations on the stored records were not completed: {type(exc).__name__}: {exc}")

    if flagdiff:
        notes.append(f"{len(flagdiff)} factor evaluations where a reading changes a flag (budget <= L against "
                     f"budget / L <= 1, or the share rule per drift point against the smallest share at f = 1); the "
                     f"first: {flagdiff[0]}")
    else:
        notes.append("the two readings of the share rule (per drift point; against the smallest share at f = 1) and "
                     "of the budget condition (B <= L; B / L <= 1) give the same flags at every factor of this run")
    not_chosen = len(rec.rows) - len(chosen)
    if not_chosen:
        notes.append(f"part C of {not_chosen} conditions was not evaluated on the pools: their e_sys, share, "
                     "data-line term, line voltage and R3k deviations are inputs of this check, and the flags of "
                     "the factors of the scenario other than the own pair and 1 are taken as stored (--all "
                     "evaluates every condition)")
    ok = not cmp.mismatches
    compared = {}
    for name in ("header", "A", "B", "C", "C_pools", "decision"):
        st = cmp.stat.get(name)
        if st is None:
            continue
        compared[name] = {
            "values": st["values"], "numbers": st["numbers"], "flags_counts_strings": st["exact"],
            "numbers_identical_to_the_last_digit": st["identical"],
            "largest_absolute_difference": st["max_abs"], "absolute_at": st["max_abs_at"],
            "largest_relative_deviation": st["max_rel"], "at": st["max_rel_at"],
            "largest_pool_error_deviation_lsb": st["max_abs_lsb"], "pool_error_at": st["max_abs_lsb_at"],
            "largest_difference_of_a_check_deviation": st["max_abs_check"], "check_at": st["max_abs_check_at"]}
    total = sum(v["values"] for v in compared.values())
    met = {}                       # stored values with more than one reading, by place (condition numbers as *)
    for key, v in cmp.readings.items():
        e = met.setdefault(re.sub(r"\[\d+\]", "[*]", key), {"readings": v["readings"], "places": 0, "matched": {},
                                                             "places_where_the_readings_differ": 0})
        e["places"] += 1
        e["places_where_the_readings_differ"] += v["distinguishable_in_this_run"]
        lab = v["matched"] if v["matched"] is not None else "none"
        e["matched"][lab] = e["matched"].get(lab, 0) + 1
    for key, e in met.items():
        other = {lab: k for lab, k in e["matched"].items() if lab not in (e["readings"][0], "none")}
        if other:
            notes.append(f"{key}: the stored value agrees with another reading than our first "
                         f"('{e['readings'][0]}'): {other}")
    worst = {"numbers_relative": max([v["largest_relative_deviation"] for v in compared.values()] + [0.0]),
             "numbers_absolute": max([v["largest_absolute_difference"] for v in compared.values()] + [0.0]),
             "pool_error_lsb": max([v["largest_pool_error_deviation_lsb"] for v in compared.values()] + [0.0]),
             "check_deviations": max([v["largest_difference_of_a_check_deviation"] for v in compared.values()]
                                     + [0.0]),
             "numbers_not_identical_to_the_last_digit": sum(v["numbers"] - v["numbers_identical_to_the_last_digit"]
                                                            for v in compared.values())}
    out = {
        "check": "R4k", "experiment": "S5k", "run": run_k.name, "s5i_run": d.run.name, "pass": bool(ok),
        "written_without_reading": NOT_READ,
        "conditions": len(rec.rows), "part_C_from_pools": sorted(chosen),
        "part_C_mode": "all conditions" if not not_chosen else f"seeded sample {SAMPLE_SEED}",
        "pool_evaluations": n_eval, "values_compared": total, "largest_deviations": worst,
        "parts": {"header": "identity of the conditions", "A": "update threshold", "B": "activation-energy spread",
                  "C": "temperature factor: everything that follows from the pool values",
                  "C_pools": "temperature factor: e_sys, share, data-line term, line voltage and the R3k deviations "
                             "from our evaluation of the pools",
                  "decision": "decision.json"},
        "compared": compared,
        "tolerances": {"numbers_relative": TOL_REL, "numbers_absolute_floor": TOL_ABS, "pool_error_lsb": TOL_LSB,
                       "check_deviations": CHECK_TOL},
        "mismatches": cmp.mismatches[:500], "n_mismatches": len(cmp.mismatches),
        "stored_entries_not_recomputed": dict(sorted(cmp.not_ours.items())),
        "readings": READINGS,
        "readings_met_in_this_run": met,
        "amendment_2_ours": plain(a2_own),
        "notes": notes, "conditions_ours": plain(ours),
        "elapsed_s": round(time.time() - t0, 1),
    }
    target = Path(args.out) if args.out else run_k / "independent_check.json"
    with open(target, "w", encoding="utf-8") as f:
        json.dump(plain(out), f, indent=1, ensure_ascii=False)
        f.write("\n")

    print(f"  part C from the pools: {len(chosen)} of {len(rec.rows)} conditions ({n_eval} pool evaluations)")
    print("  part      values  numbers  identical  flags/counts/strings  largest abs. diff.  largest rel. dev.  "
          "pool error (LSB)  check dev.")
    for name, v in compared.items():
        print(f"  {name:8s} {v['values']:7d} {v['numbers']:8d} {v['numbers_identical_to_the_last_digit']:10d} "
              f"{v['flags_counts_strings']:21d}  {v['largest_absolute_difference']:18.3e}  "
              f"{v['largest_relative_deviation']:17.3e}  {v['largest_pool_error_deviation_lsb']:16.3e}  "
              f"{v['largest_difference_of_a_check_deviation']:10.3e}")
    print(f"  total {total} values compared, {len(cmp.mismatches)} mismatches; "
          f"{worst['numbers_not_identical_to_the_last_digit']} numbers not identical to the last digit")
    for m in cmp.mismatches[:40]:
        print(f"    MISMATCH {m['at']}: stored {m['stored']!r}, ours {m['ours']!r} ({m['why']})")
    if len(cmp.mismatches) > 40:
        print(f"    ... {len(cmp.mismatches) - 40} more in {target.name}")
    if cmp.not_ours:
        print(f"  stored entries not recomputed: {dict(sorted(cmp.not_ours.items()))}")
    for n_ in notes:
        print(f"  note: {n_}")
    print(f"  written: {target}")
    print(f"R4k {'PASS' if ok else 'FAIL'} ({time.time() - t0:.0f} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
