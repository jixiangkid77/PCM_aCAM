"""S5r checks R3r and R5r: independent check of the forest counts with the match-line leakage in the sensing, of every
statistic, outcome, cause and label of decision.json, of the gate entries that follow from the stored files, and of
the pairs, cells, jobs, totals and weight ratios from the source records.

Written from experiments/S5r_protocol.md, experiments/S5r_config.json, the protocols S5q, S5j, S5p and S5a, the plans
S5j, E4 and E5 (E4 key `ml`: the sum rule and the leakage of a matched bound), the S5j independent check
experiments/S5j_independent/s5j_independent_check.py (imported, unchanged: forests, units, device draws, programming,
PCM state, a_hat, the PCM temperature and the input-referred bounds of both read laws), the S5q independent check (its
style of tallies and notes), experiments/S5r_instrument.py (read for the content of an instrument and of its record,
not imported), the instrument loader E4_forest_system.Instrument.load and the storage classes of
src/pcm_acam/row_model.py (Curve1D, Pool, Chain, Surface: the stored curves and their interpolation), and the stored
records of the dev runs (last results/S5r_20261217_0341_smoke) and of the source runs. I did not read or import
experiments/S5r_row_leakage.py, S5j_system.py, S5q_accuracy.py, S5o_relaxed_accuracy.py, S5i_poolsignoff.py,
S5p_leakage.py, S5p_leak_model.py or S5n_relaxed.py, and this file calls none of solve_nodes, Surface.node,
BranchState, crosstalk_match, violation_match, vote, effective_x, program_targets or map_voltage of row_model.py
(the S5j check that I import uses some of them for the ideal-sensing bounds; that is its own business and the reason
why it is imported unchanged). The node solution of a matched bound for both read laws, the 3-LSB rule, the weights,
the sum, the threshold, the threshold arms, the matching and the vote are my own code below.

    OMP_NUM_THREADS=1 nice -n 10 python3 experiments/S5r_independent/s5r_independent_check.py --run results/S5r_<stamp>
        [--jobs N] [--units N] [--names NAME[,NAME...]] [--out FILE]

--jobs N: at most N jobs from the pools (classes first); --units N: at most N units per job; --names: exactly the
named jobs. Writes <run>/independent_check.json (or FILE) and prints a summary; exit code 0 only if R3r and R5r pass.
One process, no circuit simulation, nothing else is written. A part that cannot be evaluated counts as a mismatch.

Amendment 1 (2026-12-18, experiments/S5r_amendment_1.json), made after the main run: two comparisons of R5r were
corrected (the count of the seeded row-check jobs of a class next to a job that is always checked; the order of the
two per-pair lists of an entry per scenario and target). No recomputation was changed. These lines were written with
knowledge of S5r_row_leakage.py; everything else in this file is as frozen.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
S5J_CHECK = ROOT / "experiments" / "S5j_independent" / "s5j_independent_check.py"
INSTRUMENT_BUILDER = ROOT / "experiments" / "S5r_instrument.py"      # hashed only, never imported


def _load_s5j_check():
    """The S5j independent check as a module (its file is not changed)."""
    spec = importlib.util.spec_from_file_location("s5j_independent_check", S5J_CHECK)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


S5J = _load_s5j_check()
N, E4 = S5J.N, S5J.E4

FORBIDDEN = ("S5r_row_leakage", "S5j_system", "S5q_accuracy", "S5o_relaxed_accuracy", "S5i_poolsignoff",
             "S5p_leakage", "S5p_leak_model", "S5n_relaxed")
FORBIDDEN_CALLS = ("solve_nodes", "Surface.node", "BranchState", "crosstalk_match", "violation_match", "vote",
                   "effective_x", "program_targets", "map_voltage")

LSB = 15.0
ARMS = ("is", "xt", "xt_nu", "xt_lo", "xt_hi")
READINGS_XT = ("xt", "xt_nu")                             # the two readings of the leakage
CAUSE_ORDER = ("leakage", "ideal_sensing", "M_better")      # the cause of a point: the first a reading has
CONDITIONS = ("tt27", "ss27_m40_v162", "ff27_85_v198")      # order of the protocol
ENDS = ("a1", "a1y")
TIME_END = {"t0": 0, "1y": 1}                              # drift end of a label time (index into [a1, a1y])
TOL = 1e-9                                                  # means, intervals, ratios from stored numbers
TOL_AHAT = 1e-12
TOL_SMAX_REL = 1e-6                                         # largest sum: relative (own node solution)
TOL_NOMINAL_REL = 1e-6                                      # nominal weights: relative
TOL_ROW_REL = 1e-6                                          # S and the weights of the row-check cases
TOL_NOMINAL_V = 1e-6                                        # pool record: nominal against model switching points
NODE_ITERS = 64                                             # bisection steps of the node solution
UNITS_PER_DATASET = 2                                       # main run: 10 seeded units = 2 per dataset

# Where the post-layout weights of cells live besides the source runs (sel/delay.json, screen_check/delay.json): the
# stored records that S5p names (protocol, Inputs). Sixteen cells of the plan have a weight only in the S5a records
# (decision.json/per_cell), 21 only in the S5e records; every cell found in several files must agree.
DELAY_RECORDS = ("results/S5e_20261209_1410/delay.json", "results/S5f_20261210_1835/delay.json",
                 "results/S5n_20261213_1926/sel/delay.json")
S5A_RECORDS = "results/S5a_20261209_0021/decision.json"
DEV_RUN = "results/S5r_20261217_0341_smoke"

# Points of the protocol and the reading I took ("decides": whether a stored value depends on it), and what the dev
# run results/S5r_20261217_0341_smoke says about it ("smoke"). Where several readings were tried, the others are named.
# The protocol of 2026-12-17 (rewritten after the row check) states most of what an earlier draft left open; those
# entries say so.
READINGS = [
    {"topic": "matching under ideal sensing",
     "reading": "a lower bound is satisfied if x > bound, an upper bound if x <= bound (the split x <= t of the trees); "
                "bounds that are not analog in the encoding are held at 10 (the digital bound of S4n); a row matches if "
                "every constraint is satisfied",
     "source": "tree semantics, not stated by the protocol ('the S5j reading'); confirmed against the predictions of "
               "the S5j check (theta bounds of digits: the three other strictness choices change 21-63 predictions)",
     "decides": True, "smoke": "all counts of arm `is` agree"},
    {"topic": "node solution of a matched bound",
     "reading": "per instance k of the read instrument: I_k = Pool.i_at(k, V_DL) (instance curve at V_DS = V_sp,k); "
                "V_G' = Surface.gate_for_current(I_k, V_sp,k); divider current at node V: I_k I_nom(V_G', V) / "
                "I_nom(V_G', V_sp,k); PCM current: linear G_now (V_SL - V), nonlinear G_now D s(V_SL - V) / s(D), "
                "s(V) = V0 sinh(V / V0), V0 = V0_ref (G(theta) / 12.5 uS)^beta; G_now: the conductance now that the S5j "
                "check gives the bound; V_SL = V_sp,nom(type, read point) + D / a_hat (supply) or + D (input remap); "
                "V_DL = M_m(x) on the nominal lower divider of the read point, m = a_hat (input remap) or 1 (supply); "
                "root by bisection on [0, V_SL] ({} steps)".format(NODE_ITERS),
     "source": "protocol (What is done: xt), as rewritten; E4 plan ml.leakage", "decides": True,
     "smoke": "every count, matched, removed and removed_nu agrees; the largest sum within 8.1e-8 (relative). With "
               "the map, V_sp,nom or the divider curves of the programming pool instead, every count at ss and ff "
               "differs (tried on the first dev run). beta = 0 in every cell of this run: the dependence of V0 on G "
               "is not tested"},
    {"topic": "gate, weight and 3-LSB rule",
     "reading": "gate = Chain.gate(k, V), weight = Chain.w(k, gate), w0 = Chain.w0(); an upper bound with x_dev - x > "
                "3/15 (x_dev: the input-referred bound now) has the weight Chain.w(k, 0)",
     "source": "protocol (as rewritten) and E4 plan chains.u_cut_lsb", "decides": True,
     "smoke": "agrees; measured from the programmed level 2 points at ff differ, with w0 at gate 0 the largest sum "
               "differs by up to 4.4e-6 (first dev run)"},
    {"topic": "sum, threshold and readings",
     "reading": "S = sum of the weights of the analog constraints of the row + (2N - n_analog) w0; S_nu = S minus the "
                "sum over the analog upper bounds of (weight - w0); T = 1 + (2N - 1) w0; xt removes a match if S >= T, "
                "xt_nu if S_nu >= T, xt_lo and xt_hi if S >= 0.95 T and S >= 1.05 T",
     "source": "protocol (What is done) and the coordinator's description of S_nu", "decides": True,
     "smoke": "decided for the arms: 1 + f (T - 1) changes 34 points; '>=' against '>' not decided"},
    {"topic": "vote and counts",
     "reading": "every remaining matching row adds its leaf values; argmax over the classes (first on ties); a sample "
                "with no remaining match is wrong (label -1); changed = predictions different from the reference "
                "(theta bounds, ideal sensing); matched = matching (sample, row) pairs of `is`; removed and removed_nu "
                "= those that xt and xt_nu remove; s_max = largest S over the matched pairs",
     "source": "S5j and S5r protocols", "decides": True, "smoke": "all agree"},
    {"topic": "nominal weights (R7r and Reported)",
     "reading": "S5p definition with the programming pool and the read instrument (nominal instance 0), weight = "
                "w_lower + w_upper of my node solution, largest over j = 0-13, ends a = 1 and a(1 y) with a_hat = a; "
                "compared with the stored nominal_weight_linear and nominal_weight (relative 1e-6)",
     "source": "S5p protocol (Nominal weight) and S5r protocol R7r", "decides": True,
     "smoke": "both read laws agree within 2.1e-9; on hardware k16 and k28 my weights for both nodes and D = 0.15, "
               "0.2, 0.3 agree with leak_model.json of S5p within 3.5e-5"},
    {"topic": "R3r sample",
     "reading": "the rule of the protocol: smoke every job and unit; main 36 jobs (every (linear/nonlinear, node, "
                "encoding, family) class with the conditions in turn, then every read law (V0, beta), then "
                "default_rng([seed, 1]) order) and 2 units per dataset (default_rng([seed, 2, dataset index]))",
     "source": "protocol R3r and plan r3r; the generators are mine", "decides": False,
     "smoke": "every job and unit"},
    {"topic": "statistics",
     "reading": "the S5j check's Groups (means over the datasets of the means over the splits; percentile intervals; "
                "index sets from default_rng([base_seed, 1]) and [base_seed, 2] for the values without the tie "
                "dataset), smoke replicates in a smoke run; losses 100 (c_ref - correct) / n_test; cost = loss of the "
                "reading - loss of is per unit; pair values M - U per unit",
     "source": "S5r and S5j protocols", "decides": True, "smoke": "every mean and interval agrees"},
    {"topic": "cell entries",
     "reading": "per reading (xt, xt_nu): cost_pp, cost_at_most against cost_tol_pp, cost_above_large (lower end above "
                "cost_large_pp), removed_share (removed or removed_nu over matched, summed over the units); s_max the "
                "largest over the units",
     "source": "protocol (Evaluation; Cost of the leakage itself)", "decides": True, "smoke": "agrees"},
    {"topic": "outcomes and causes",
     "reading": "verdicts of the S5j check (ends included in equal and at_most); per reading q1 (+-0.5), q1_reported "
                "(+-0.25), q2 (0.25) and their values without the tie dataset; the point combines the readings "
                "(different / above if either, equal / at_most if both, else open), q1_ideal_sensing from diff_is; "
                "reading cause: above -> leakage; different -> M_better if the mean M - U is negative, else "
                "ideal_sensing if `is` is different with a positive mean, else leakage; point cause: the first of "
                "leakage, ideal_sensing, M_better among the readings; at every point of the grid; the pair outcome "
                "over the six label points; failing_points: label points different or above, with their cause",
     "source": "protocol (Criteria), as rewritten", "decides": True,
     "smoke": "agrees: the pair is different and above, failing at ss27_m40_v162|t0 by the leakage"},
    {"topic": "pair summaries",
     "reading": "largest_cost_diff_pp: the largest mean over the six label points and both readings; "
                "largest_dataset_cost_diff: the largest (value, dataset, point, reading) over the label points, the "
                "datasets and both readings, flag value > dataset_flag_pp; record and model ratios M / U per "
                "condition [a1, a1y]; record_weight_ratio_each the largest record ratio",
     "source": "protocol (Reported) and the coordinator's description of the stored format", "decides": True,
     "smoke": "agrees (1.0648 pp; iris at ss27_m40_v162|t0 in xt_nu, flagged)"},
    {"topic": "per source, scenario and target",
     "reading": "key '<scenario>|<last field of the group>'; counts over the pairs and over the distinct (U, M, col); "
                "dataset_flags and failing as [group, U node, M node, value]; verdict PASS if no pair is different and "
                "none above; cost_of_the_leakage per label point over the distinct cells of these pairs, per reading; "
                "summaries n / min / median (numpy) / max",
     "source": "protocol (Verdict, Cost of the leakage itself) and the stored layout", "decides": True,
     "smoke": "agrees"},
    {"topic": "labels",
     "reading": "'S5r|<source>|<scenario>|<target>': '<verdict>: Q1r different <d> of <n> pairs (equal <e>, open <o>), "
                "Q2r above <a> (at most <m>, open <o2>); <k> pairs fail by the leakage'; labels = these if the gate "
                "passes in a main run, else {}",
     "source": "the stored strings of the dev runs (format), the protocol (numbers)", "decides": True,
     "smoke": "agrees (FAIL)"},
    {"topic": "relation with the weight ratio",
     "reading": "per label point over the distinct (U, M, col) of all sources: the mean cost difference of xt and the "
                "ratios of records, linear model and model at the condition and the drift end of the time; Spearman's "
                "rho and p (scipy), null if not defined",
     "source": "protocol (Reported), as rewritten", "decides": True,
     "smoke": "one distinct pair: summaries agree, rho not defined"},
    {"topic": "gate entries",
     "reading": "R1r: every pool and instrument of the plan (hashes, n, records, builder hash = SHA-256 of "
                "experiments/S5r_instrument.py, the pools inside each instrument against the pool file array by "
                "array). R2r: the r2r records. R4r: per class, plain cases (S - S_nu < upper_part S): plain_within = "
                "|ln_ratio| <= tol among the crossed, plain_share over all plain cases (no crossing outside), median and "
                "largest |ln| over the crossed; upper cases: inside if crossed with ln_ratio >= -tol and ln_ratio_nu <= "
                "tol, or not crossed with t_pred_nu e^tol >= t_stop; upper_ln the summary of ln_ratio of the crossed "
                "upper cases; pass: plain >= min_plain_cases_per_class, plain_share >= share, |median| <= "
                "median_tol_ln, and upper_share_inside >= share if there are upper cases. Case arithmetic redone: "
                "threshold, S and S_nu from the stored weights and kinds, t_pred, t_pred_nu, ln ratios, the side of "
                "the model and of SPICE, t_stop of a unit = min(t_stop_over_slowest x the latest t_pred_nu of its "
                "cases, t_stop_cap_over_ts x t_s). R6r: own array comparison. R7r: nominal_weight_linear against "
                "leak_model.json (key without the family), dev = stored / model - 1",
     "source": "protocol (Checks) and plan row_check", "decides": True,
     "smoke": "all agree; t_stop per unit (both points of the unit in one netlist) with the cap of config_used.json"},
    {"topic": "row-check cases from the pools",
     "reading": "for every case of rows/*.json of a recomputed job, my S, S_nu and weights of the analog bounds of the "
                "row (in constraint order) at its unit, time and setting, relative 1e-6",
     "source": "protocol R3r ('the sums and weights of the row-check cases of those jobs')", "decides": False,
     "smoke": "144 cases agree (S 3.6e-7, S_nu 2.4e-9, weights 2.5e-7)"},
    {"topic": "source records (R5r)",
     "reading": "S5p: part_b.s5p.pairs of decision_s5p.json, cells, column and read law from the rows of the last "
                "round that hold '<group> U <u>' and '<group> M <u>><n>'; S5i: sel/decision.json groups -> choices "
                "-> lut8 with status chosen, distinct (scenario, group, U node, M node); r10p: of r10p.json rows with "
                "status evaluated, the M with the largest record weight, with its U at every U slot of the last round "
                "of the each run; weights from the first record among the source runs' sel/delay.json, "
                "screen_check/delay.json, then " + ", ".join(DELAY_RECORDS + (S5A_RECORDS,)) + "; smoke: per "
                "source the listed groups in the smoke scenarios, of s5i those whose (U, M, col) each holds, r10p all",
     "source": "protocol (Sources and pairs, Smoke) and plan", "decides": True,
     "smoke": "the totals of the protocol are reproduced; the plan of this run is a harness plan (one pair)"},
    {"topic": "plan files and choices (R5r)",
     "reading": "a pool file is the one in the first folder of pool_sources that holds '<name>.npz' at the time of the "
                "check (instruments: instrument_sources); the seeded choices of rebuild and row checks are not "
                "reproduced, only their sizes, that their names are planned, the classes (condition, read law, "
                "family) and the 'always' job of r10p",
     "source": "protocol and plan; the seeding rule of these choices is not given", "decides": False,
     "smoke": "a self-consistent plan built from the records passes"},
    {"topic": "names",
     "reading": "a cell is '<ks with _ for |>__<col with _ for |>', a job '<condition>__<cell>', a pool and an "
                "instrument '<hardware name>@<tag>'",
     "source": "plan.json of the dev runs", "decides": False, "smoke": "agrees"},
]


# ================================================================================================ bookkeeping
Tally = S5J.Tally
_plain = S5J._plain
_SHA = {}


def sha256_of(path: Path) -> str:
    key = str(path)
    if key not in _SHA:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for blk in iter(lambda: f.read(1 << 20), b""):
                h.update(blk)
        _SHA[key] = h.hexdigest()
    return _SHA[key]


def load(path: Path):
    return json.loads(Path(path).read_text())


def note(topic: str, text: str, depends: bool = False) -> dict:
    return {"kind": "finding", "topic": topic, "note": text, "result_depends_on_reading": depends}


def guarded(tally: Tally, what: str, fn, default=None):
    try:
        return fn()
    except Exception as exc:  # noqa: BLE001
        tally.exact("evaluation errors", what, f"{type(exc).__name__}: {exc}", None)
        return default


def summary(values: list) -> dict:
    v = [float(x) for x in values if x is not None and math.isfinite(float(x))]
    if not v:
        return {"n": 0, "min": None, "median": None, "max": None}
    return {"n": len(v), "min": min(v), "median": float(np.median(v)), "max": max(v)}


def used_file(run: Path, plan: dict, kind: str, name: str):
    """The pool or instrument file used for a hardware and grid point (protocol, Instruments): the one the run built
    into <run>/<kind>/<name>.npz if there is one, else the file of the plan. Returns (path or None, the hash the
    file must have: that of the plan where the plan has one, else that of the record next to the built file)."""
    built = run / kind / f"{name}.npz"
    entry = plan[kind].get(name) or {}
    if built.exists():
        rec = built.with_suffix(".json")
        return built, entry.get("sha256") or (load(rec).get("sha256") if rec.exists() else None)
    if entry.get("file"):
        return ROOT / entry["file"], entry.get("sha256")
    return None, None


def same_path(stored, path) -> bool:
    """A path as a result file names it (relative to the root) against the file used."""
    return stored is not None and path is not None and (ROOT / stored).resolve() == Path(path).resolve()


def cell_name(ks: str, col: str) -> str:
    return ks.replace("|", "_") + "__" + col.replace("|", "_")


def target_of(group: str) -> str:
    return group.split("|")[-1]


def top_of(col: str) -> int:
    return N.TOP["W14"] if col.startswith("e14") else N.TOP["W15"]


def hw_of_ks(ks: str) -> tuple:
    return N.hw_of(N.parse_ks(ks))


def norm_ks(ks: str) -> str:
    """Canonical text of a cell key ('4.0' -> '4')."""
    p = ks.split("|")
    return "|".join(p[:2] + [p[i] if i == 4 else f"{float(p[i]):g}" for i in range(2, len(p))])


# ================================================================================================ own row model
def s_read(v, v0):
    return v0 * np.sinh(v / v0)


def match_rows(x: np.ndarray, rows, th: np.ndarray) -> np.ndarray:
    """(samples, rows): True where no constraint of the row is violated. Lower: x > th; upper: x <= th."""
    xv = x[:, rows.cons_feat]
    viol = np.where(rows.cons_kind[None, :] == 0, xv <= th[None, :], xv > th[None, :])
    nv = np.zeros((x.shape[0], rows.row_start.size), dtype=np.int64)
    np.add.at(nv.T, rows.cons_row, viol.T)
    return nv == 0


def predict(match: np.ndarray, rows, classes) -> np.ndarray:
    score = match.astype(float) @ rows.row_value
    return np.where(score.max(axis=1) > 0, classes[score.argmax(axis=1)], -1)


class ReadPoint:
    """One job: programming on the pool of P, reading on the instrument of R; my node solution and weights."""

    def __init__(self, env, job: dict, pool_p: Path, instrument: Path):
        key = N.parse_ks(job["ks"])
        self.inst_p = N.load_pools(pool_p)
        self.inst_r = E4.Instrument.load(instrument)
        cfg_c = N.cell_cfg_of(env.cfg4, env.e3b, key, job["n"])
        self.cm_p = E4.CellModel(self.inst_p, cfg_c, N.DESIGN, "6T2M")
        self.cm_r = E4.CellModel(self.inst_r, cfg_c, N.DESIGN, "6T2M")
        self.surf = self.inst_r.surfaces[N.DESIGN]
        self.chain = {0: self.inst_r.chains["L6T"], 1: self.inst_r.chains["UINV"]}
        self.w0 = self.chain[0].w0()
        if abs(self.w0 - self.chain[1].w0()) > 1e-15:
            raise ValueError("the two chains have different nominal pull-downs")
        self.d = float(self.cm_p.d_v)
        self.node = job["node"]
        self.read = None if job["read"] is None else tuple(job["read"])
        if self.node not in ("supply", "dac_remap"):
            raise ValueError(f"node {self.node} is not part of the plan")

    def bounds(self, theta, kind, idx, now, a_hat):
        """Input-referred bounds now (S5j check) and the conductance now of every bound (uS)."""
        cap = {}

        def now_c(g):
            cap["g"] = now(g)
            return cap["g"]

        x, clipped = S5J.real_cell(self.cm_p, self.cm_r, theta, kind, idx, self.node, self.read, now_c, a_hat)
        return x, cap["g"], clipped

    def weights(self, theta, kind, idx, g_now, x_in, a_hat, x_dev=None) -> np.ndarray:
        """Weight of each matched analog bound (arrays over (sample, bound) entries)."""
        d = self.d
        d_eff = d if self.node == "dac_remap" else d / a_hat
        m = a_hat if self.node == "dac_remap" else 1.0
        cm = self.cm_r
        v_dl = cm.map_curve.v_at(m * d * (cm.g_lo + x_in * (cm.g_hi - cm.g_lo)) * 1e-6)
        w = np.full(theta.shape, np.nan)
        for kd in (0, 1):
            sel = kind == kd
            if not sel.any():
                continue
            pool, ix = cm.pool[kd], idx[sel]
            v_sp = pool.v_sp[ix]
            i_k = pool.i_at(ix, v_dl[sel])
            v_g = self.surf.gate_for_current(i_k, v_sp)
            i_ref = self.surf.current(v_g, v_sp)
            v_sl = cm.v_sp_nom[kd] + d_eff
            g = g_now[sel] * 1e-6
            if self.read is None:
                def i_pcm(v, g=g, v_sl=v_sl):
                    return g * (v_sl - v)
            else:
                v0 = self.read[0] * ((self.cm_p.g_lo + theta[sel] * (self.cm_p.g_hi - self.cm_p.g_lo))
                                     / S5J.G_REF) ** self.read[1]

                def i_pcm(v, g=g, v_sl=v_sl, v0=v0):
                    return g * d / s_read(d, v0) * s_read(v_sl - v, v0)
            lo = np.zeros(ix.size)
            hi = np.full(ix.size, v_sl)
            for _ in range(NODE_ITERS):
                mid = 0.5 * (lo + hi)
                up = i_pcm(mid) > i_k * self.surf.current(v_g, mid) / i_ref     # PCM delivers more: node rises
                lo = np.where(up, mid, lo)
                hi = np.where(up, hi, mid)
            node_v = 0.5 * (lo + hi)
            ww = self.chain[kd].w(ix, self.chain[kd].gate(ix, node_v))
            if kd == 1 and x_dev is not None:
                far = (x_dev[sel] - x_in[sel]) > 3.0 / LSB
                ww = np.where(far, self.chain[1].w(ix, np.zeros(ix.size)), ww)
            w[sel] = ww
        return w

    def point(self, u, pcm, ref_pred, factors: dict) -> dict:
        """Counts of the four arms, matched, removed, the largest sum, and S per (sample, row)."""
        x_dev, g_now, _ = self.bounds(u.theta, u.kind, u.idx, pcm.now, pcm.a_hat)
        rows = u.rows
        th = np.where(u.analog, x_dev, S5J.X_DIGITAL)
        m = match_rows(u.x, rows, th)
        n_feat = u.x.shape[1]
        ka = np.flatnonzero(u.analog)
        ss, kk = np.nonzero(m[:, rows.cons_row[ka]])
        kk = ka[kk]
        x_in = u.x[ss, rows.cons_feat[kk]]
        w = self.weights(u.theta[kk], u.kind[kk], u.idx[kk], g_now[kk], x_in, pcm.a_hat, x_dev[kk])
        s_sum = np.zeros(m.shape)
        np.add.at(s_sum, (ss, rows.cons_row[kk]), w)
        n_an = np.bincount(rows.cons_row[ka], minlength=m.shape[1])
        s_sum += (2 * n_feat - n_an)[None, :] * self.w0
        up = u.kind[kk] == 1                       # xt_nu: every analog upper bound at w0
        s_up = np.zeros(m.shape)
        np.add.at(s_up, (ss[up], rows.cons_row[kk[up]]), w[up] - self.w0)
        s_nu = s_sum - s_up
        thr = 1.0 + (2 * n_feat - 1) * self.w0
        out = {"nonfinite": int(np.sum(~np.isfinite(w)))}
        for arm in ARMS:
            if arm == "is":
                ma = m
            elif arm == "xt_nu":
                ma = m & ~(s_nu >= thr)
            else:
                ma = m & ~(s_sum >= factors[arm] * thr)
            p = predict(ma, rows, u.classes)
            out[arm] = (int(np.sum(p == u.y)), int(np.sum(p != ref_pred)))
        out["matched"] = int(m.sum())
        out["removed"] = int(np.sum(m & (s_sum >= thr)))
        out["removed_nu"] = int(np.sum(m & (s_nu >= thr)))
        out["S_nu"] = s_nu
        out["s_max"] = float(s_sum[m].max()) if m.any() else None
        out["S"], out["match"], out["w"], out["kk"], out["ss"] = s_sum, m, w, kk, ss
        out["thr"], out["a_hat"] = thr, pcm.a_hat
        return out

    def nominal(self, env, read_law: bool) -> list:
        """Nominal weight (S5p definition) at a = 1 and a(1 y); linear read or the read law of the job."""
        j = np.arange(14)
        theta = np.concatenate([j / LSB, (j + 2) / LSB])
        kind = np.r_[np.zeros(14, int), np.ones(14, int)]
        idx = np.zeros(28, int)
        x_in = np.concatenate([(j + 1) / LSB, (j + 1) / LSB])
        saved = self.read
        if not read_law:
            self.read = None
        try:
            out = []
            for a in (1.0, env.a_unif("1y")):
                _, g_now, _ = self.bounds(theta, kind, idx, lambda g, a=a: a * g, a)
                w = self.weights(theta, kind, idx, g_now, x_in, a)
                out.append(float(np.max(w[:14] + w[14:])))
        finally:
            self.read = saved
        return out


class Cache:
    """Units and PCM states shared between the jobs of this process."""

    def __init__(self, env):
        self.env = env
        self.units, self.pcm = {}, {}

    def unit(self, ds, split, seed, n, reps, top):
        k = (ds, split, seed, n, reps, top)
        if k not in self.units:
            u = S5J.Unit(self.env, ds, split, seed, n, reps, top)
            th = np.where(u.analog, u.theta, S5J.X_DIGITAL)
            u.ref_own = predict(match_rows(u.x, u.rows, th), u.rows, u.classes)
            self.units[k] = u
            if len(self.units) > 40:
                old = next(iter(self.units))
                self.units.pop(old)
                self.pcm = {kk: v for kk, v in self.pcm.items() if kk[0] != old}
        return self.units[k]

    def pcm_of(self, ukey, u, nz, tl, pair):
        k = (ukey, nz, tl, pair if "+ea" in nz else None)      # the pair enters only through the activation energy
        if k not in self.pcm:
            self.pcm[k] = S5J.Pcm(self.env, u, nz, tl, pair)
        return self.pcm[k]


# ================================================================================================ R3r part 1
def job_class(j: dict) -> tuple:
    return ("linear" if j["read"] is None else "nonlinear", j["node"], j["top"], j["ks"].split("|")[0])


def choose_jobs(jobs: list, smoke: bool, cfg: dict, n_max: int, names) -> list:
    if names:
        by = {j["name"]: j for j in jobs}
        return [by[n] for n in names if n in by]
    if smoke and not n_max:
        return list(jobs)
    r3 = cfg.get("r3r", {"jobs": 36, "seed": 20261217})
    order = [jobs[i] for i in np.random.default_rng([r3["seed"], 1]).permutation(len(jobs))]
    first, seen, cond_turn = [], set(), 0
    for cls in sorted({job_class(j) for j in jobs}, key=str):
        cand = [j for j in order if job_class(j) == cls]
        pick = None
        for k in range(len(CONDITIONS)):           # conditions in turn, so that every condition is held
            c = CONDITIONS[(cond_turn + k) % len(CONDITIONS)]
            pick = next((j for j in cand if j["condition"] == c), None)
            if pick is not None:
                break
        cond_turn += 1
        first.append(pick or cand[0])
        seen.add(first[-1]["name"])
    for law in sorted({json.dumps(j["read"]) for j in jobs}):       # every read law (V0, beta) at least once
        if not any(json.dumps(j["read"]) == law for j in first):
            extra = next((j for j in order if json.dumps(j["read"]) == law and j["name"] not in seen), None)
            if extra:
                first.append(extra)
                seen.add(extra["name"])
    for c in CONDITIONS:
        if not any(j["condition"] == c for j in first):
            extra = next((j for j in order if j["condition"] == c and j["name"] not in seen), None)
            if extra:
                first.append(extra)
                seen.add(extra["name"])
    rest = [j for j in order if j["name"] not in seen]
    if n_max:
        return (first + rest)[:n_max]
    return (first + rest)[:max(r3["jobs"], len(first))]


def choose_units(units: list, smoke: bool, cfg: dict, n_max: int, datasets: list) -> list:
    """Indices into the job's unit list."""
    if smoke:
        sel = list(range(len(units)))
    else:
        seed = cfg.get("r3r", {"seed": 20261217})["seed"]
        sel = []
        for di, ds in enumerate(datasets):
            ix = [i for i, u in enumerate(units) if u[0] == ds]
            if ix:
                pick = np.random.default_rng([seed, 2, di]).permutation(len(ix))[:UNITS_PER_DATASET]
                sel += [ix[p] for p in pick]
        sel.sort()
    return sel[:n_max] if n_max else sel


def recompute_job(tally: Tally, env, cache: Cache, job: dict, res: dict, sel: list, files: dict, cfg: dict,
                  rows_rec) -> dict:
    """My counts of one job on the units `sel` against the stored job file; nominal weights; row-check cases."""
    name = job["name"]
    rp = ReadPoint(env, job, files["pool_p"], files["instrument"])
    factors = {"is": None, "xt": 1.0, "xt_nu": 1.0,
               **{k: float(v) for k, v in job.get("threshold_arms", {}).items()}}
    for arm in ("xt_lo", "xt_hi"):
        tally.exact("threshold arms of the job", f"{name}/{arm}", factors.get(arm),
                    float(cfg["threshold_arms"][arm]))
    grid = job["grid"]
    pair = ">".join(job["pair"])
    nonfinite = 0
    t0 = time.time()
    for ui in sel:
        ds, split, seed = res["units"][ui]
        u = cache.unit(ds, split, seed, job["n"], job["replicas"], job["top"])
        wu = f"{name}/{ds}|{split}|{seed}"
        tally.exact("n_test", wu, int(u.y.size), res["n_test"][ui])
        tally.exact("c_ref", wu, int(np.sum(u.ref_own == u.y)), res["c_ref"][ui])
        tally.exact("reference prediction: own matching = S5j check", wu, True,
                    bool(np.array_equal(u.ref_own, u.pred_ref)))
        for ti, tl in enumerate(grid["times"]):
            for ni, nz in enumerate(grid["noise"]):
                w = f"{wu}/{tl}/{nz}"
                pcm = cache.pcm_of((ds, split, seed, job["n"], job["replicas"], job["top"]), u, nz, tl, pair)
                o = rp.point(u, pcm, u.ref_own, factors)
                nonfinite += o["nonfinite"]
                tally.close("a_hat", w, o["a_hat"], res["a_hat"][ui][ti][ni], TOL_AHAT)
                for arm in ARMS:
                    tally.exact(f"correct {arm}", w, o[arm][0], res["correct"][arm][ui][ti][ni])
                    tally.exact(f"changed {arm}", w, o[arm][1], res["changed"][arm][ui][ti][ni])
                tally.exact("matched", w, o["matched"], res["matched"][ui][ti][ni])
                tally.exact("removed", w, o["removed"], res["removed"][ui][ti][ni])
                tally.exact("removed_nu", w, o["removed_nu"], res["removed_nu"][ui][ti][ni])
                st = res["s_max"][ui][ti][ni]
                e = tally._entry("s_max (relative)", TOL_SMAX_REL)
                e["compared"] += 1
                if o["s_max"] is None or st is None:
                    if (o["s_max"] is None) != (st is None):
                        tally._bad("s_max (relative)", w, o["s_max"], st, "defined in one of the two only")
                else:
                    dev = abs(o["s_max"] / st - 1.0)
                    e["max_dev"] = max(e["max_dev"], dev)
                    if not dev <= TOL_SMAX_REL:
                        tally._bad("s_max (relative)", w, o["s_max"], st)
    tally.exact("non-finite weights of matched bounds", name, 0, nonfinite)
    # nominal weights of the job (linear read and the read law of the job)
    for key, law in (("nominal_weight_linear", False), ("nominal_weight", True)):
        mine = rp.nominal(env, law)
        for e_i, end in enumerate(ENDS):
            e = tally._entry("nominal weights (relative)", TOL_NOMINAL_REL)
            e["compared"] += 1
            dev = abs(mine[e_i] / res[key][e_i] - 1.0)
            e["max_dev"] = max(e["max_dev"], dev)
            if not dev <= TOL_NOMINAL_REL:
                tally._bad("nominal weights (relative)", f"{name}/{key}/{end}", mine[e_i], res[key][e_i])
    # row-check cases of this job: my S and my weights at the stored (sample, row)
    n_cases = 0
    if rows_rec is not None:
        n_cases = row_cases(tally, env, cache, rp, job, rows_rec, factors)
    return {"job": name, "class": list(job_class(job)), "condition": job["condition"], "units": len(sel),
            "row_cases": n_cases, "seconds": round(time.time() - t0, 1)}


def row_cases(tally: Tally, env, cache: Cache, rp: ReadPoint, job: dict, rec: dict, factors: dict) -> int:
    done = {}
    n = 0
    for ci, c in enumerate(rec.get("cases", [])):
        ds, split, seed = c["unit"]
        key = (ds, split, seed, c["time"], c["noise"])
        if key not in done:
            u = cache.unit(ds, split, seed, job["n"], job["replicas"], job["top"])
            pcm = cache.pcm_of((ds, split, seed, job["n"], job["replicas"], job["top"]), u, c["noise"], c["time"],
                               ">".join(job["pair"]))
            done[key] = (u, rp.point(u, pcm, u.ref_own, factors))
        u, o = done[key]
        w = f"{job['name']}/rows/case {ci} ({ds}|{split}|{seed}|{c['time']}|{c['noise']}|{c['sample']}|{c['row']})"
        s, r = int(c["sample"]), int(c["row"])
        tally.exact("row-check cases: matched under ideal sensing", w, bool(o["match"][s, r]), True)
        tally.exact("row-check cases: n_feat", w, int(u.x.shape[1]), c["n_feat"])
        sel = (o["ss"] == s) & (u.rows.cons_row[o["kk"]] == r)
        mine_w = o["w"][sel]
        kinds = u.kind[o["kk"][sel]]
        tally.exact("row-check cases: kinds of the analog bounds", w, [int(k) for k in kinds], c.get("kinds"))
        for q, mine, st in (("S", o["S"][s, r], c["S"]), ("S_nu", o["S_nu"][s, r], c.get("S_nu")),
                            ("threshold", o["thr"], c["threshold"])):
            e = tally._entry(f"row-check cases: {q} (relative)", TOL_ROW_REL)
            e["compared"] += 1
            dev = abs(mine / st - 1.0)
            e["max_dev"] = max(e["max_dev"], dev)
            if not dev <= TOL_ROW_REL:
                tally._bad(f"row-check cases: {q} (relative)", w, mine, st)
        stw = c.get("w_model", [])
        e = tally._entry("row-check cases: weights (absolute, of the threshold)", TOL_ROW_REL)
        e["compared"] += 1
        if len(stw) != mine_w.size:
            tally._bad("row-check cases: weights (absolute, of the threshold)", w, mine_w.size, len(stw),
                       "number of analog bounds differs")
        else:
            dev = float(np.max(np.abs(mine_w - np.asarray(stw)))) if stw else 0.0
            e["max_dev"] = max(e["max_dev"], dev)
            if not dev <= TOL_ROW_REL:
                tally._bad("row-check cases: weights (absolute, of the threshold)", w, list(mine_w), stw)
        n += 1
    return n


def part1(tally: Tally, notes: list, env, run: Path, plan: dict, cfg: dict, smoke: bool, results: dict, args) -> dict:
    jobs = [j for j in plan["jobs"] if j["name"] in results]
    names = [s for s in (args.names or "").split(",") if s]
    for nm in names:
        if nm not in results:
            tally.exact("R3r: named jobs", nm, "named", "not a job of the run with a result")
    chosen = choose_jobs(jobs, smoke, cfg, args.jobs, names)
    cache = Cache(env)
    datasets = list(env.cfg4["datasets"])
    out = []
    for j in chosen:
        res = results[j["name"]]
        files = {"pool_p": used_file(run, plan, "pools", j["pool_p"])[0],
                 "instrument": used_file(run, plan, "instruments", j["instrument"])[0]}
        sel = choose_units(res["units"], smoke, cfg, args.units, datasets)
        rows_path = run / "rows" / f"{j['name']}.json"
        rows_rec = load(rows_path) if rows_path.exists() else None

        def one(j=j, res=res, sel=sel, files=files, rows_rec=rows_rec):
            rec = recompute_job(tally, env, cache, j, res, sel, files, cfg, rows_rec)
            out.append(rec)
            print(f"  {j['name']}: {rec['units']} units, {rec['row_cases']} row cases ({rec['seconds']} s)",
                  flush=True)
        guarded(tally, f"job {j['name']}", one)
    classes_run = sorted({str(job_class(j)) for j in jobs})
    classes_done = sorted({str(job_class(j)) for j in chosen})
    conds_done = sorted({j["condition"] for j in chosen})
    if not smoke and not names and not args.jobs:
        tally.exact("R3r: sample covers every class", "classes", classes_run, classes_done)
        tally.exact("R3r: sample covers every condition", "conditions",
                    sorted({j["condition"] for j in jobs}), conds_done)
    return {"jobs": out, "jobs_recomputed": len(out), "jobs_in_run": len(jobs), "classes_in_run": classes_run,
            "classes_recomputed": classes_done, "conditions_recomputed": conds_done,
            "units_rule": "every unit" if smoke else f"{UNITS_PER_DATASET} seeded per dataset",
            "limited_by_options": bool(args.jobs or args.units or names)}


# ================================================================================================ statistics
class Stored:
    """Stored counts of one job as losses per unit, time and setting (percent points)."""

    def __init__(self, job: dict, res: dict):
        self.job, self.res, self.name = job, res, job["name"]
        self.units = [tuple(u) for u in res["units"]]
        self.times, self.noise = res["grid"]["times"], res["grid"]["noise"]
        nt = np.asarray(res["n_test"], float)[:, None, None]
        cr = np.asarray(res["c_ref"], float)[:, None, None]
        self.loss = {a: 100.0 * (cr - np.asarray(res["correct"][a], float)) / nt for a in ARMS}
        self.matched = np.asarray(res["matched"], float)
        self.removed = {"xt": np.asarray(res["removed"], float), "xt_nu": np.asarray(res["removed_nu"], float)}
        self.s_max = np.asarray(res["s_max"], float)

    def pt(self, pk: str):
        tl, nz = pk.split("|")
        return self.times.index(tl), self.noise.index(nz)


def verdict_equal(ci, margin):
    return S5J.verdict_equal(ci, margin)


def verdict_at_most(ci, thr):
    return S5J.verdict_at_most(ci, thr)


def combine(values: list, bad: str, good: str):
    """Over readings or label points: bad if any is bad, good if all are good, else open."""
    return bad if bad in values else (good if all(v == good for v in values) else "open")


class Stats:
    """Every value of decision.json that follows from the stored counts and a pair list."""

    def __init__(self, cfg: dict, smoke: bool, plan: dict, results: dict):
        self.cfg, self.crit = cfg, cfg["criteria"]
        self.reps = cfg["smoke"]["bootstrap_replicates"] if smoke else cfg["bootstrap"]["replicates"]
        self.base_seed, self.tie = cfg["bootstrap"]["base_seed"], cfg["tie_dataset"]
        self.jobs = {j["name"]: j for j in plan["jobs"]}
        self.st = {n: Stored(self.jobs[n], r) for n, r in results.items() if n in self.jobs}
        self.by_cell = {(j["cell"], j["condition"]): j["name"] for j in plan["jobs"]}
        self.label_times = cfg["label"]["times"]
        self.label_noise = cfg["label"]["noise"]
        self._groups = {}

    def groups(self, units):
        k = tuple(units)
        if k not in self._groups:
            self._groups[k] = S5J.Groups(list(units), self.reps, self.base_seed, self.tie)
        return self._groups[k]

    def label_points(self):
        return [(c, t) for c in CONDITIONS for t in self.label_times]

    # ------------------------------------------------------------------------------------------ cells
    def cell(self, name: str) -> dict:
        s = self.st[name]
        j, r = s.job, s.res
        g = self.groups(s.units)
        out = {"cell": j["cell"], "condition": j["condition"], "ks": j["ks"], "col": j["col"],
               "nominal_weight": r["nominal_weight"], "nominal_weight_linear": r["nominal_weight_linear"],
               "points": {}}
        for ti, tl in enumerate(s.times):
            for ni, nz in enumerate(s.noise):
                cost = {rd: g.stat(s.loss[rd][:, ti, ni] - s.loss["is"][:, ti, ni]) for rd in READINGS_XT}
                m_sum = s.matched[:, ti, ni].sum()
                out["points"][f"{tl}|{nz}"] = {
                    "loss_pp": {a: g.stat(s.loss[a][:, ti, ni])["mean"] for a in ARMS},
                    "cost_pp": cost,
                    "cost_at_most": {rd: verdict_at_most(cost[rd]["ci95"], self.crit["cost_tol_pp"])
                                     for rd in READINGS_XT},
                    "cost_above_large": {rd: bool(cost[rd]["ci95"][0] > self.crit["cost_large_pp"])
                                         for rd in READINGS_XT},
                    "removed_share": {rd: float(s.removed[rd][:, ti, ni].sum() / m_sum) if m_sum > 0 else None
                                      for rd in READINGS_XT},
                    "s_max": float(np.nanmax(s.s_max[:, ti, ni]))}
        return out

    # ------------------------------------------------------------------------------------------ pairs
    def reading_cause(self, q: dict, d_is: dict, q1_is: str):
        """Cause of one reading at a point (protocol, Cause of a failing point)."""
        if q["q2"] == "above":
            return "leakage"
        if q["q1"] == "different":
            if q["diff_pp"]["mean"] < 0:
                return "M_better"
            if q1_is == "different" and d_is["mean"] > 0:
                return "ideal_sensing"
            return "leakage"
        return None

    def pair(self, p: dict, cell_u: str, cell_m: str, weights: dict) -> dict:
        """p: identity fields; weights: {'U': {cond: [a1, a1y]}, 'M': ...} of the records."""
        out = {k: p.get(k) for k in ("scenario", "group", "U_node", "M_node", "U", "M", "col", "r_cell")}
        out["conditions"] = {}
        rec_ratios = []
        m1, m2, tol = self.crit["q1_margin_pp"], self.crit["q1_reported_margin_pp"], self.crit["q2_tol_pp"]
        for c in CONDITIONS:
            nu, nm = self.by_cell.get((cell_u, c)), self.by_cell.get((cell_m, c))
            if nu not in self.st or nm not in self.st:
                raise KeyError(f"no stored job for {cell_u if nu not in self.st else cell_m} at {c}")
            su, sm = self.st[nu], self.st[nm]
            if su.units != sm.units:
                raise ValueError(f"{nu} and {nm} have different units")
            g = self.groups(su.units)
            ce = {"points": {}}
            for pk in [f"{tl}|{nz}" for tl in su.times for nz in su.noise]:
                tu, nu_ = su.pt(pk)
                tm, nm_ = sm.pt(pk)
                lu = {a: su.loss[a][:, tu, nu_] for a in ARMS}
                lm = {a: sm.loss[a][:, tm, nm_] for a in ARMS}
                d_is = g.stat(lm["is"] - lu["is"])
                q1_is = verdict_equal(d_is["ci95"], m1)
                arms = {}
                for rd in READINGS_XT:
                    d = g.stat(lm[rd] - lu[rd])
                    c_d = g.stat((lm[rd] - lm["is"]) - (lu[rd] - lu["is"]))
                    wo_d, wo_c = d["without_tie_dataset"], c_d["without_tie_dataset"]
                    q = {"diff_pp": d, "cost_diff_pp": c_d,
                         "q1": verdict_equal(d["ci95"], m1), "q1_reported": verdict_equal(d["ci95"], m2),
                         "q2": verdict_at_most(c_d["ci95"], tol),
                         "q1_without_tie_dataset": verdict_equal(wo_d["ci95"], m1) if wo_d["mean"] is not None
                         else None,
                         "q2_without_tie_dataset": verdict_at_most(wo_c["ci95"], tol) if wo_c["mean"] is not None
                         else None}
                    q["cause"] = self.reading_cause(q, d_is, q1_is)
                    arms[rd] = q
                causes = [arms[rd]["cause"] for rd in READINGS_XT]
                point = {"diff_is_pp": d_is, "arms": arms, "q1_ideal_sensing": q1_is,
                         "cause": next((cz for cz in CAUSE_ORDER if cz in causes), None),
                         "cost_diff_pp_threshold_arms": {
                             a: g.stat((lm[a] - lm["is"]) - (lu[a] - lu["is"]))["mean"] for a in ("xt_lo", "xt_hi")}}
                for fld, bad, good in (("q1", "different", "equal"), ("q1_reported", "different", "equal"),
                                       ("q2", "above", "at_most"), ("q1_without_tie_dataset", "different", "equal"),
                                       ("q2_without_tie_dataset", "above", "at_most")):
                    point[fld] = combine([arms[rd][fld] for rd in READINGS_XT], bad, good)
                ce["points"][pk] = point
            wu, wm = weights.get("U", {}).get(c), weights.get("M", {}).get(c)
            ce["record_weight_ratio"] = [wm[e] / wu[e] for e in range(2)] if wu and wm else None
            if ce["record_weight_ratio"]:
                rec_ratios += ce["record_weight_ratio"]
            ce["model_weight_ratio_linear"] = [sm.res["nominal_weight_linear"][e] / su.res["nominal_weight_linear"][e]
                                               for e in range(2)]
            ce["model_weight_ratio"] = [sm.res["nominal_weight"][e] / su.res["nominal_weight"][e] for e in range(2)]
            out["conditions"][c] = ce
        keys = [f"{c}|{t}" for c, t in self.label_points()]
        lab = [out["conditions"][c]["points"][f"{t}|{self.label_noise}"] for c, t in self.label_points()]
        out["Q1r"] = combine([x["q1"] for x in lab], "different", "equal")
        out["Q1r_reported_margin"] = combine([x["q1_reported"] for x in lab], "different", "equal")
        out["Q1_ideal_sensing"] = combine([x["q1_ideal_sensing"] for x in lab], "different", "equal")
        out["Q2r"] = combine([x["q2"] for x in lab], "above", "at_most")
        out["Q1r_without_tie_dataset"] = combine([x["q1_without_tie_dataset"] for x in lab], "different", "equal")
        out["Q2r_without_tie_dataset"] = combine([x["q2_without_tie_dataset"] for x in lab], "above", "at_most")
        fails = {k: x["cause"] for k, x in zip(keys, lab) if x["q1"] == "different" or x["q2"] == "above"}
        out["failing_points"] = fails
        out["fails_by_leakage"] = any(v == "leakage" for v in fails.values())
        out["largest_cost_diff_pp"] = max(x["arms"][rd]["cost_diff_pp"]["mean"] for x in lab for rd in READINGS_XT)
        best = max((v, ds, k, rd) for k, x in zip(keys, lab) for rd in READINGS_XT
                   for ds, v in x["arms"][rd]["cost_diff_pp"]["per_dataset"].items())
        out["largest_dataset_cost_diff"] = {"pp": best[0], "dataset": best[1], "point": best[2], "arm": best[3],
                                            "flag": bool(best[0] > self.crit["dataset_flag_pp"])}
        out["record_weight_ratio_each"] = max(rec_ratios) if rec_ratios else None
        return out

    # ------------------------------------------------------------------------------------------ sources
    def source(self, pairs: list, recs: list, cells: dict) -> dict:
        """pairs: identity dicts with 'cells'; recs: the pair entries computed by self.pair (same order)."""
        out = {}
        groups = {}
        for p, r in zip(pairs, recs):
            groups.setdefault(f"{p['scenario']}|{target_of(p['group'])}", []).append((p, r))
        q1n, q2n = ("equal", "open", "different"), ("at_most", "open", "above")
        for key, items in groups.items():
            dist = {}
            for p, r in items:
                dist.setdefault((p["U"], p["M"], p["col"]), r)

            def counts(field, names, rows):
                return {n: sum(1 for r in rows if r[field] == n) for n in names}
            rs = [r for _, r in items]
            e = {"pairs": len(items), "distinct": len(dist),
                 "Q1r": counts("Q1r", q1n, rs), "Q2r": counts("Q2r", q2n, rs),
                 "Q1r_distinct": counts("Q1r", q1n, dist.values()), "Q2r_distinct": counts("Q2r", q2n, dist.values()),
                 "Q1r_reported_margin": counts("Q1r_reported_margin", q1n, rs),
                 "Q1_ideal_sensing": counts("Q1_ideal_sensing", q1n, rs),
                 "Q1r_without_tie_dataset": counts("Q1r_without_tie_dataset", q1n, rs),
                 "Q2r_without_tie_dataset": counts("Q2r_without_tie_dataset", q2n, rs),
                 "largest_cost_diff_pp": summary([r["largest_cost_diff_pp"] for r in rs]),
                 "dataset_flags": [[r["group"], r["U_node"], r["M_node"], r["largest_dataset_cost_diff"]] for r in rs
                                   if r["largest_dataset_cost_diff"]["flag"]],
                 "failing": [[r["group"], r["U_node"], r["M_node"], r["failing_points"]] for r in rs
                             if r["Q1r"] == "different" or r["Q2r"] == "above"],
                 "fail_by_leakage": sum(1 for r in rs if r["fails_by_leakage"])}
            e["verdict"] = "PASS" if e["Q1r"]["different"] == 0 and e["Q2r"]["above"] == 0 else "FAIL"
            cset = []
            for p, _ in items:
                for c in (p["cells"]["U"], p["cells"]["M"]):
                    if c not in cset:
                        cset.append(c)
            col = {}
            for c, t in self.label_points():
                pk = f"{t}|{self.label_noise}"
                pts = [cells[self.by_cell[(cn, c)]]["points"][pk] for cn in cset]
                ent = {"cells": len(cset)}
                for rd in READINGS_XT:
                    ent[rd] = {"cost_pp": summary([x["cost_pp"][rd]["mean"] for x in pts]),
                               "cost": {n: sum(1 for x in pts if x["cost_at_most"][rd] == n) for n in q2n},
                               "above_large": sum(1 for x in pts if x["cost_above_large"][rd]),
                               "removed_share": summary([x["removed_share"][rd] for x in pts])}
                col[f"{c}|{t}"] = ent
            e["cost_of_the_leakage"] = col
            out[key] = e
        return out

    def relation(self, all_pairs: list) -> dict:
        """all_pairs: (pair identity, pair entry) over every source; distinct (U, M, col); cost difference of xt."""
        from scipy.stats import spearmanr
        dist = {}
        for p, r in all_pairs:
            dist.setdefault((p["U"], p["M"], p["col"]), r)
        out = {}
        for c, t in self.label_points():
            pk = f"{t}|{self.label_noise}"
            e = TIME_END[t]
            cd = [r["conditions"][c]["points"][pk]["arms"]["xt"]["cost_diff_pp"]["mean"] for r in dist.values()]
            rec = {"distinct": len(dist), "cost_diff_pp": summary(cd)}
            for k, field in (("record", "record_weight_ratio"), ("model_linear", "model_weight_ratio_linear"),
                             ("model", "model_weight_ratio")):
                ratios = [(r["conditions"][c][field] or [None, None])[e] for r in dist.values()]
                ok = [(a, b) for a, b in zip(cd, ratios) if a is not None and b is not None]
                rho = pv = None
                if len(ok) >= 2:
                    with np.errstate(all="ignore"):
                        try:
                            res = spearmanr([a for a, _ in ok], [b for _, b in ok])
                            rho, pv = float(res[0]), float(res[1])
                        except Exception:  # noqa: BLE001
                            rho = pv = None
                rec[k] = {"ratio": summary(ratios),
                          "spearman_rho": rho if rho is not None and math.isfinite(rho) else None,
                          "p_value": pv if pv is not None and math.isfinite(pv) else None}
            out[f"{c}|{t}"] = rec
        return out


def pair_key(r: dict) -> str:
    return " ".join(str(r.get(k)) for k in ("scenario", "group", "U_node", "M_node"))


def by_pair(e: dict) -> dict:
    """Amendment 1: the two lists of an entry per scenario and target that hold one item per pair ([group, U node,
    M node, value]) are compared in the order of the pair identity. The protocol fixes no order of the pairs of a
    source; in R5r mine is that of the source records, which is not that of plan.json for every source."""
    out = dict(e)
    for key in ("dataset_flags", "failing"):
        if isinstance(out.get(key), list):
            out[key] = sorted(out[key], key=lambda v: json.dumps(v[:3] if isinstance(v, list) else v))
    return out


def stored_consistency(t: Tally, q: str, where: str, s: dict, S: Stats) -> None:
    """The stored combined outcomes and causes of a pair against its own stored readings (no counts involved)."""
    for c, cc in s.get("conditions", {}).items():
        for pk, pp in cc.get("points", {}).items():
            arms = pp.get("arms", {})
            if set(arms) != set(READINGS_XT):
                t.exact(q, f"{where}/{c}/{pk}/arms", sorted(READINGS_XT), sorted(arms))
                continue
            for fld, bad, good in (("q1", "different", "equal"), ("q1_reported", "different", "equal"),
                                   ("q2", "above", "at_most"), ("q1_without_tie_dataset", "different", "equal"),
                                   ("q2_without_tie_dataset", "above", "at_most")):
                t.exact(q, f"{where}/{c}/{pk}/{fld}", combine([arms[rd].get(fld) for rd in READINGS_XT], bad, good),
                        pp.get(fld))
            causes = [arms[rd].get("cause") for rd in READINGS_XT]
            t.exact(q, f"{where}/{c}/{pk}/cause", next((cz for cz in CAUSE_ORDER if cz in causes), None),
                    pp.get("cause"))
    lab = [s.get("conditions", {}).get(c, {}).get("points", {}).get(f"{tm}|{S.label_noise}", {})
           for c, tm in S.label_points()]
    for fld, pf, bad, good in (("Q1r", "q1", "different", "equal"), ("Q2r", "q2", "above", "at_most"),
                               ("Q1r_reported_margin", "q1_reported", "different", "equal"),
                               ("Q1_ideal_sensing", "q1_ideal_sensing", "different", "equal"),
                               ("Q1r_without_tie_dataset", "q1_without_tie_dataset", "different", "equal"),
                               ("Q2r_without_tie_dataset", "q2_without_tie_dataset", "above", "at_most")):
        t.exact(q, f"{where}/{fld}", combine([x.get(pf) for x in lab], bad, good), s.get(fld))


def label_string(e: dict) -> str:
    return (f"{e['verdict']}: Q1r different {e['Q1r']['different']} of {e['pairs']} pairs (equal {e['Q1r']['equal']}, "
            f"open {e['Q1r']['open']}), Q2r above {e['Q2r']['above']} (at most {e['Q2r']['at_most']}, open "
            f"{e['Q2r']['open']}); {e['fail_by_leakage']} pairs fail by the leakage")


def part2(t: Tally, notes: list, cfg: dict, smoke: bool, plan: dict, results: dict, dec: dict, pairs_by_src: dict,
          weights_of, what: str) -> dict:
    """Statistics of decision.json from the stored counts for the given pairs per source. weights_of(pair) gives the
    record weights {'U': ..., 'M': ...}."""
    S = Stats(cfg, smoke, plan, results)
    cells = {}
    for n in S.st:
        cells[n] = guarded(t, f"{what}: cell {n}", lambda n=n: S.cell(n), None)
    cells = {k: v for k, v in cells.items() if v is not None}
    q = f"{what}: cells"
    for n, sv in dec.get("cells", {}).items():
        if n not in cells:
            t.exact(q, f"cells/{n}", None, "stored, not derived")
            continue
        t.tree(q, f"cells/{n}", cells[n], sv)
    for n in cells:
        if n not in dec.get("cells", {}):
            t.exact(q, f"cells/{n}", "expected", None)
    srcs, all_pairs = {}, []
    for f, plist in pairs_by_src.items():
        ok_pairs = []
        for i, p in enumerate(plist):
            r = guarded(t, f"{what}: pair {f}/{pair_key(p)}",
                        lambda p=p: S.pair(p, p["cells"]["U"], p["cells"]["M"], weights_of(p)), None)
            if r is not None:
                ok_pairs.append((p, r))
        all_pairs += ok_pairs
        srcs[f] = {"per_scenario_target": guarded(t, f"{what}: source {f}",
                                                  lambda ok_pairs=ok_pairs: S.source([p for p, _ in ok_pairs],
                                                                                     [r for _, r in ok_pairs], cells),
                                                  {}),
                   "pairs": [r for _, r in ok_pairs]}
    for f in sorted(set(srcs) | set(dec.get("sources", {}))):
        so, ss = srcs.get(f), dec.get("sources", {}).get(f)
        if so is None or ss is None:
            t.exact(f"{what}: sources", f"sources/{f}", so is not None, ss is not None)
            continue
        ss_p = ss.get("pairs", [])
        t.exact(f"{what}: pair lists", f"sources/{f}/pairs (number)", len(so["pairs"]), len(ss_p))
        o_by, s_by = {pair_key(r): r for r in so["pairs"]}, {pair_key(r): r for r in ss_p}
        t.exact(f"{what}: pair lists", f"sources/{f}/pairs (identities)", sorted(o_by), sorted(s_by))
        for k in sorted(set(o_by) & set(s_by)):
            o, s = o_by[k], s_by[k]
            t.tree(f"{what}: pairs", f"sources/{f}/pairs/{k}", o, s)
            stored_consistency(t, f"{what}: stored pair outcomes against their own readings", f"sources/{f}/pairs/{k}",
                               s, S)
            t.exact(f"{what}: pairs (failing points)", f"sources/{f}/pairs/{k}/failing_points (keys)",
                    sorted(o["failing_points"]), sorted(s.get("failing_points", {})))
        pst_o, pst_s = so["per_scenario_target"], ss.get("per_scenario_target", {})
        t.exact(f"{what}: per scenario and target", f"sources/{f}/per_scenario_target (keys)", sorted(pst_o),
                sorted(pst_s))
        for k in set(pst_o) & set(pst_s):
            t.tree(f"{what}: per scenario and target", f"sources/{f}/per_scenario_target/{k}", by_pair(pst_o[k]),
                   by_pair(pst_s[k]))
    rel = guarded(t, f"{what}: relation", lambda: S.relation(all_pairs), {})
    t.tree(f"{what}: relation with the weight ratio", "relation_with_weight_ratio", rel or {},
           dec.get("relation_with_weight_ratio", {}))
    labels = {}
    for f, so in srcs.items():
        for k, e in so["per_scenario_target"].items():
            sc, tg = k.split("|")
            labels[f"S5r|{f}|{sc}|{tg}"] = label_string(e)
    t.tree(f"{what}: labels", "labels_if_gate_passed", labels, dec.get("labels_if_gate_passed", {}))
    t.exact(f"{what}: labels", "labels_if_gate_passed (keys)", sorted(labels),
            sorted(dec.get("labels_if_gate_passed", {})))
    n_cause = sum(1 for so in srcs.values() for r in so["pairs"] for cc in r["conditions"].values()
                  for pp in cc["points"].values() if pp["cause"] is not None)
    return {"labels": labels, "sources": {f: {k: {kk: v[kk] for kk in ("pairs", "distinct", "Q1r", "Q2r", "verdict",
                                                                       "fail_by_leakage")}
                                              for k, v in so["per_scenario_target"].items()}
                                          for f, so in srcs.items()},
            "points_with_a_cause": n_cause, "cells": len(cells)}

# ================================================================================================ gate entries
def r1r(t: Tally, plan: dict, run: Path) -> dict:
    """Pools and instruments of the plan: hashes, n, records, and the pools inside the instruments."""
    q = "R1r"
    builder = sha256_of(INSTRUMENT_BUILDER)
    fail_p, fail_i = [], []
    for name, p in plan["pools"].items():
        f, h = used_file(run, plan, "pools", name)
        ok = f is not None and f.exists()
        if ok:
            rec_f = f.with_suffix(".json")
            ok &= t.exact(q, f"pool {name}: file hash = plan or record hash", sha256_of(f), h)
            rec = load(rec_f) if rec_f.exists() else {}
            ok &= t.exact(q, f"pool {name}: record hash = plan or record hash", rec.get("sha256"), h)
            ok &= t.exact(q, f"pool {name}: n", rec.get("n"), 2000)
            ok &= t.exact(q, f"pool {name}: R1q passed", (rec.get("R1q") or {}).get("pass"), True)
            nom = rec.get("nominal", {})
            dev = max([abs(nom[ty] - nom[f"model_{ty}"]) for ty in N.TYPES
                       if ty in nom and f"model_{ty}" in nom] or [math.inf])
            ok &= t.exact(q, f"pool {name}: nominal switching points within 1e-6 V of the model", True,
                          dev <= TOL_NOMINAL_V)
            ok &= t.exact(q, f"pool {name}: hardware and tag", [list(rec.get("hw", [])), rec.get("tag")],
                          [list(p["hw"]), p["tag"]])
        else:
            t.exact(q, f"pool {name}: file exists", False, True)
        if not ok:
            fail_p.append(name)
    for name, ins in plan["instruments"].items():
        f, h = used_file(run, plan, "instruments", name)
        ok = f is not None and f.exists()
        if ok:
            ok &= t.exact(q, f"instrument {name}: file hash = plan or record hash", sha256_of(f), h)
            rec_f = f.with_suffix(".json")
            rec = load(rec_f) if rec_f.exists() else {}
            pf, ph = used_file(run, plan, "pools", name)
            ok &= t.exact(q, f"instrument {name}: record hash = plan or record hash", rec.get("sha256"), h)
            ok &= t.exact(q, f"instrument {name}: pool hash of the record = the pool used", rec.get("sha256_pool"),
                          ph)
            ok &= t.exact(q, f"instrument {name}: pool path of the record = the pool used", True,
                          same_path(rec.get("pool"), pf))
            ok &= t.exact(q, f"instrument {name}: builder hash = SHA-256 of experiments/S5r_instrument.py",
                          rec.get("sha256_builder"), builder)
            r = rec.get("R1r") or {}
            ok &= t.exact(q, f"instrument {name}: n", rec.get("n"), 2000)
            ok &= t.exact(q, f"instrument {name}: R1r passed", r.get("pass"), True)
            ok &= t.exact(q, f"instrument {name}: instances checked", r.get("instances"), [0, 1, 1000, 2000])
            for ty in N.TYPES:
                ok &= t.exact(q, f"instrument {name}: {ty} within 1e-9 V", True,
                              r.get(ty) is not None and r[ty] <= 1e-9)
            ok &= t.exact(q, f"instrument {name}: chain storage within 0.002", True,
                          r.get("chain_storage_ln_w") is not None and r["chain_storage_ln_w"] <= 0.002)
            ok &= t.exact(q, f"instrument {name}: pools_equal", r.get("pools_equal"), True)
            if pf is not None and pf.exists():
                ok &= t.exact(q, f"instrument {name}: its pools equal the pool file array by array", True,
                              same_pools(f, pf))
        else:
            t.exact(q, f"instrument {name}: file exists", False, True)
        if not ok:
            fail_i.append(name)
    return {"pools": len(plan["pools"]), "instruments": len(plan["instruments"]),
            "failed": {"pools": sorted(fail_p), "instruments": sorted(fail_i)},
            "pass": not fail_p and not fail_i}


def same_pools(instrument: Path, pool: Path) -> bool:
    a, b = np.load(instrument), np.load(pool)
    keys = [k for k in b.files if k.startswith("pool__")]
    return bool(keys) and all(k in a.files and np.array_equal(a[k], b[k]) for k in keys)


def r2r(t: Tally, plan: dict, cfg: dict, smoke: bool, results: dict) -> dict:
    q = "R2r"
    c = cfg["r2r"]
    seeds = min(c["device_seeds"], cfg["smoke"]["device_seeds"]) if smoke else c["device_seeds"]
    n = values = 0
    failed = []
    for j in plan["jobs"]:
        r = results.get(j["name"])
        if r is None:
            failed.append(j["name"])
            continue
        want = [u for u in j["units"] if u[1] == c["split"] and u[2] < seeds]
        t.exact(q, f"{j['name']}: r2r_units as planned", [list(u) for u in j.get("r2r_units", [])],
                [list(u) for u in want])
        rr = r.get("r2r") or {}
        g = r["grid"]
        t.exact(q, f"{j['name']}: r2r units", rr.get("units"), len(want))
        t.exact(q, f"{j['name']}: r2r values = units x times x settings x 2", rr.get("values"),
                len(want) * len(g["times"]) * len(g["noise"]) * 2)
        n += 1
        values += rr.get("values") or 0
        if not (rr.get("pass") and rr.get("differ") == 0):
            failed.append(j["name"])
    return {"jobs": n, "values": values, "failed": sorted(failed), "pass": not failed and n == len(plan["jobs"])}


def r4r(t: Tally, run: Path, plan: dict, cfg: dict) -> dict:
    """Per class from rows/*.json: plain cases (upper bounds below upper_part of S) against the rule; upper cases
    inside the bracket of xt and xt_nu. Every case's arithmetic is redone from its stored numbers."""
    q = "R4r"
    rc = cfg["row_check"]
    tol = rc["tol_ln"]
    per = {}
    jobs = {j["name"]: j for j in plan["jobs"]}
    for entry in plan.get("row_check", []):
        name = entry["job"]
        f = ROOT / entry["out"]
        j = jobs.get(name)
        cls = "|".join(entry["class"])
        if j is not None:
            t.exact(q, f"{name}: class of the job", list(entry["class"]),
                    [j["condition"], "linear" if j["read"] is None else "nonlinear", j["ks"].split("|")[0]])
        if not f.exists():
            t.exact(q, f"{name}: rows file exists", False, True)
            continue
        rec = load(f)
        refs = rec.get("references", {})
        acc = per.setdefault(cls, {"jobs": 0, "cases": 0, "plain_ln": [], "plain_no_cross": 0, "upper_ln": [],
                                   "upper": 0, "upper_inside": 0, "same_side": 0, "near": 0, "near_same_side": 0})
        acc["jobs"] += 1
        latest = {}
        for c in rec.get("cases", []):
            k = "|".join(str(x) for x in c["unit"])
            latest[k] = max(latest.get(k, 0.0), c["t_pred_nu"])
        for k, r in refs.items():
            if k in latest:
                want = min(rc["t_stop_over_slowest"] * latest[k], rc["t_stop_cap_over_ts"] * r["t_s"])
                t.close(q + ": case arithmetic", f"{name}/{k}/t_stop (relative)", want / r["t_stop"], 1.0, 1e-12)
        for ci, c in enumerate(rec.get("cases", [])):
            w = f"{name}/case {ci}"
            r = refs.get("|".join(str(x) for x in c["unit"]), {})
            n_feat, w0 = c["n_feat"], r.get("w0")
            thr = 1.0 + (2 * n_feat - 1) * w0
            t.close(q + ": case arithmetic", f"{w}/threshold", thr, c["threshold"], 1e-12)
            kinds = c.get("kinds", [])
            wl = [x for x, kd in zip(c["w_model"], kinds) if kd == 0]
            s_sum = sum(c["w_model"]) + (2 * n_feat - c["analog_bounds"]) * w0
            s_nu = sum(wl) + (2 * n_feat - len(wl)) * w0
            t.close(q + ": case arithmetic", f"{w}/S from the weights (relative)", s_sum / c["S"], 1.0, 1e-12)
            t.close(q + ": case arithmetic", f"{w}/S_nu from the weights (relative)", s_nu / c["S_nu"], 1.0, 1e-12)
            t.exact(q + ": case arithmetic", f"{w}/analog bounds", [len(c["w_model"]), len(kinds)],
                    [c["analog_bounds"], c["analog_bounds"]])
            t.close(q + ": case arithmetic", f"{w}/t_pred (relative)", r["t_s"] * thr / c["S"] / c["t_pred"], 1.0, 1e-12)
            t.close(q + ": case arithmetic", f"{w}/t_pred_nu (relative)", r["t_s"] * thr / c["S_nu"] / c["t_pred_nu"],
                    1.0, 1e-12)
            t.close(q + ": case arithmetic", f"{w}/t_stop", c["t_stop"], r["t_stop"], 0.0)
            t.exact(q + ": case arithmetic", f"{w}/mismatch_model", c["S"] >= c["threshold"], c["mismatch_model"])
            crossed = c.get("t_sim") is not None
            if crossed:
                t.close(q + ": case arithmetic", f"{w}/ln_ratio", math.log(c["t_sim"] / c["t_pred"]), c["ln_ratio"],
                        1e-12)
                t.close(q + ": case arithmetic", f"{w}/ln_ratio_nu", math.log(c["t_sim"] / c["t_pred_nu"]),
                        c["ln_ratio_nu"], 1e-12)
                t.exact(q + ": case arithmetic", f"{w}/mismatch_spice", c["t_sim"] <= r["t_s"], c["mismatch_spice"])
            else:
                t.exact(q + ": case arithmetic", f"{w}/mismatch_spice without crossing", False, c["mismatch_spice"])
            acc["cases"] += 1
            same = bool(c["mismatch_model"]) == bool(c["mismatch_spice"])
            acc["same_side"] += same
            near = rc["near"][0] <= c["S"] / c["threshold"] <= rc["near"][1]
            acc["near"] += near
            acc["near_same_side"] += near and same
            if c["S"] - c["S_nu"] >= rc["upper_part"] * c["S"]:
                acc["upper"] += 1
                if crossed:
                    acc["upper_ln"].append(c["ln_ratio"])
                    inside = c["ln_ratio"] >= -tol and c["ln_ratio_nu"] <= tol
                else:
                    inside = c["t_pred_nu"] * math.exp(tol) >= c["t_stop"]
                acc["upper_inside"] += inside
            elif crossed:
                acc["plain_ln"].append(c["ln_ratio"])
            else:
                acc["plain_no_cross"] += 1
    out = {}
    for cls, a in sorted(per.items()):
        lns = np.asarray(a["plain_ln"], float)
        n_plain = lns.size + a["plain_no_cross"]
        within = int(np.sum(np.abs(lns) <= tol))
        med = float(np.median(lns)) if lns.size else None
        e = {"jobs": a["jobs"], "cases": a["cases"], "plain": n_plain, "upper": a["upper"],
             "upper_inside": a["upper_inside"], "same_side": a["same_side"], "near": a["near"],
             "near_same_side": a["near_same_side"], "plain_within": within,
             "plain_share": within / n_plain if n_plain else None, "plain_median_ln": med,
             "plain_largest_abs_ln": float(np.max(np.abs(lns))) if lns.size else None,
             "upper_share_inside": a["upper_inside"] / a["upper"] if a["upper"] else None,
             "upper_ln": summary(a["upper_ln"])}
        e["pass"] = bool(n_plain >= rc["min_plain_cases_per_class"] and e["plain_share"] is not None
                         and e["plain_share"] >= rc["share"] and med is not None and abs(med) <= rc["median_tol_ln"]
                         and (a["upper"] == 0 or e["upper_share_inside"] >= rc["share"]))
        out[cls] = e
    classes = {(j["condition"], "linear" if j["read"] is None else "nonlinear", j["ks"].split("|")[0])
               for j in plan["jobs"]}
    for cls in sorted(classes):
        t.exact(q, f"class {'|'.join(cls)}: has row-check cases", True, "|".join(cls) in out)
    return {"per_class": out, "classes_of_the_jobs": len(classes), "tol_ln": tol, "share_needed": rc["share"],
            "median_tol_ln": rc["median_tol_ln"], "upper_part": rc["upper_part"],
            "pass": bool(out) and all(e["pass"] for e in out.values())}


def r6r(t: Tally, run: Path, plan: dict) -> dict:
    q = "R6r"
    planned = [("pools", n) for n in plan["rebuild"].get("pools", [])] + \
              [("instruments", n) for n in plan["rebuild"].get("instruments", [])]
    rebuilt, not_equal = 0, []
    for kind, name in planned:
        cmp_f = run / "rebuild" / kind / f"{name}.cmp.json"
        new_f = run / "rebuild" / kind / f"{name}.npz"
        old = plan[kind].get(name)
        if not cmp_f.exists() or not new_f.exists() or old is None:
            t.exact(q, f"{kind}/{name}: rebuilt and planned", False, True)
            continue
        rebuilt += 1
        c = load(cmp_f)
        used = used_file(run, plan, kind, name)[0]
        t.exact(q, f"{kind}/{name}: compared against the file used", True, same_path(c.get("against"), used))
        a, b = np.load(new_f), np.load(used)
        differ = sorted(set(a.files) ^ set(b.files)) + [k for k in sorted(set(a.files) & set(b.files))
                                                         if not np.array_equal(a[k], b[k])]
        t.exact(q, f"{kind}/{name}: arrays", c.get("arrays"), len(b.files))
        t.exact(q, f"{kind}/{name}: differing arrays (own comparison)", differ, c.get("differ"))
        t.exact(q, f"{kind}/{name}: equal (own comparison)", not differ, c.get("equal"))
        if differ:
            not_equal.append(name)
    return {"rebuilt": rebuilt, "not_equal": not_equal, "planned": len(planned),
            "pass": rebuilt == len(planned) and not not_equal}


def r7r(t: Tally, plan: dict, cfg: dict, results: dict) -> dict:
    models = []
    for f in ("each", "life"):
        p = ROOT / cfg["sources"][f] / "leak_model.json"
        models.append(load(p)["weights"] if p.exists() else {})
    devs = []
    for j in plan["jobs"]:
        r = results.get(j["name"])
        if r is None:
            continue
        key = j["ks"].split("|", 1)[1]
        mw = next((m[key] for m in models if key in m), None)
        if mw is None or j["condition"] not in mw:
            t.exact("R7r", f"{j['name']}: model weight stored by the S5p runs", None, "present")
            continue
        for e, end in enumerate(ENDS):
            devs.append((r["nominal_weight_linear"][e] / mw[j["condition"]][e] - 1.0, j["name"], end))
    tol = cfg["r7r"]["tol"]
    worst = sorted(devs, key=lambda d: -abs(d[0]))[:5]
    return {"values": len(devs), "min_dev": min(d[0] for d in devs) if devs else None,
            "max_dev": max(d[0] for d in devs) if devs else None, "tol": tol, "worst": [list(d) for d in worst],
            "pass": bool(devs) and all(abs(d[0]) <= tol for d in devs)}


# ================================================================================================ R5r: sources
class Records:
    """Post-layout leakage weights per cell: {condition: [a1, a1y]}, with the file each came from."""

    def __init__(self, cfg: dict, notes: list):
        self.src = {}
        files = []
        for f in ("each", "life", "s5i"):
            files.append(ROOT / cfg["sources"][f] / "sel" / "delay.json")
        for f in ("each", "life"):
            files.append(ROOT / cfg["sources"][f] / "screen_check" / "delay.json")
        files += [ROOT / f for f in DELAY_RECORDS]
        self.disagree = []
        for f in files:
            if not f.exists():
                continue
            for ks, v in load(f).items():
                m = v["metrics"]
                self.add(norm_ks(ks), {c: [m[f"{c}|{e}"]["leak_weight"] for e in ENDS] for c in CONDITIONS
                                       if all(f"{c}|{e}" in m for e in ENDS)}, str(f.relative_to(ROOT)))
        f = ROOT / S5A_RECORDS
        if f.exists():
            per = {}
            for r in load(f)["per_cell"]:
                per.setdefault(norm_ks(r["key"]), {}).setdefault(r["cond"], {})[r["a_name"]] = r["leak_weight"]
            for ks, v in per.items():
                self.add(ks, {c: [v[c][e] for e in ENDS] for c in CONDITIONS if c in v and all(e in v[c] for e in ENDS)},
                         str(f.relative_to(ROOT)))
        if self.disagree:
            notes.append(note("records", f"cells whose records disagree between files: {self.disagree[:10]}"))

    def add(self, ks, w, where):
        if len(w) != len(CONDITIONS):
            return
        if ks in self.src:
            if self.src[ks][0] != w:
                self.disagree.append(ks)
            return
        self.src[ks] = (w, where)

    def get(self, ks):
        v = self.src.get(norm_ks(ks))
        return v[0] if v else None


def last_rows(run: Path):
    st = load(run / "state.json")
    return load(run / f"confirm_r{st['round']}.json")["rows"], st


def pairs_with_rows(t: Tally, q: str, rows: list, plist: list) -> list:
    holder = {}
    for r in rows:
        for sl in r["slots"]:
            holder.setdefault((r["scenario"], sl), []).append(r)
    out = []
    for p in plist:
        us = holder.get((p["scenario"], f"{p['group']} U {p['U_node']}"), [])
        ms = holder.get((p["scenario"], f"{p['group']} M {p['U_node']}>{p['M_node']}"), [])
        w = f"{p['scenario']} {p['group']} {p['U_node']}>{p['M_node']}"
        if not t.exact(q, f"{w}: one row holds each slot", [len(us), len(ms)], [1, 1]):
            continue
        ur, mr = us[0], ms[0]
        t.exact(q, f"{w}: cells of the rows", [ur["ks"], mr["ks"]], [p["U"], p["M"]])
        t.exact(q, f"{w}: U and M share column and read law", [ur["col"], ur["read"]], [mr["col"], mr["read"]])
        out.append(dict(p, col=ur["col"], read=ur["read"]))
    return out


def derive_sources(t: Tally, cfg: dict, recs: Records) -> dict:
    """The pairs of every source from the records (all pairs, before any smoke subset)."""
    out = {}
    for f in ("each", "life"):
        run = ROOT / cfg["sources"][f]
        rows, _ = last_rows(run)
        plist = [{k: p.get(k) for k in ("scenario", "group", "U_node", "M_node", "U", "M", "r_cell")}
                 for p in load(run / "decision_s5p.json")["part_b"]["s5p"]["pairs"]]
        out[f] = pairs_with_rows(t, f"R5r: source {f}", rows, plist)
    run = ROOT / cfg["sources"]["s5i"]
    rows, _ = last_rows(run)
    chosen = {}
    for g in load(run / "sel" / "decision.json")["groups"]:
        for ch in g.get("choices", []):
            lt = ch.get("lut8") or {}
            if lt.get("status") != "chosen":
                continue
            k = (g["scenario"], g["group"], lt["U_node"], lt["M_node"])
            v = {"scenario": g["scenario"], "group": g["group"], "U_node": lt["U_node"], "M_node": lt["M_node"],
                 "U": lt["U"], "M": lt["M"], "r_cell": lt.get("r_cell")}
            if k in chosen:
                t.exact("R5r: source s5i", f"{k}: the same cells in every chosen array case",
                        [chosen[k]["U"], chosen[k]["M"]], [v["U"], v["M"]])
            else:
                chosen[k] = v
    out["s5i"] = pairs_with_rows(t, "R5r: source s5i", rows, list(chosen.values()))
    run = ROOT / cfg["sources"]["r10p"]
    r10 = load(run / "r10p.json")
    best = None
    for r in r10["rows"]:
        if r.get("status") != "evaluated":
            continue
        w = recs.get(r["M"])
        if w is None:
            t.exact("R5r: source r10p", f"{r['M']}: record weight", None, "present")
            continue
        mx = max(max(v) for v in w.values())
        if best is None or mx > best[0]:
            best = (mx, r)
    rows, _ = last_rows(run)
    out["r10p"] = []
    if best is not None:
        u, m = best[1]["U"], best[1]["M"]
        for r in rows:
            if r["ks"] != u:
                continue
            for sl in r["slots"]:
                grp, fam, node = sl.split(" ")
                if fam == "U":
                    out["r10p"].append({"scenario": r["scenario"], "group": grp, "U_node": node,
                                        "M_node": m.split("|")[1], "U": u, "M": m, "r_cell": None,
                                        "col": r["col"], "read": r["read"]})
    return out


def subset(cfg: dict, smoke: bool, src: dict) -> dict:
    if not smoke:
        return src
    sm = cfg["smoke"]
    out = {}
    for f in ("each", "life", "s5i"):
        groups = sm["groups"].get(f, []) if isinstance(sm["groups"], dict) else sm["groups"]
        out[f] = [p for p in src[f] if p["scenario"] in sm["scenarios"] and p["group"] in groups]
    for f, other in sm.get("only_pairs_of", {}).items():
        held = {(p["U"], p["M"], p["col"]) for p in out[other]}
        out[f] = [p for p in out[f] if (p["U"], p["M"], p["col"]) in held]
    out["r10p"] = list(src["r10p"])
    return out


def r0r_sources(t: Tally, cfg: dict) -> dict:
    out = {}
    for f, kind in cfg["source_kind"].items():
        run = ROOT / cfg["sources"][f]
        state = load(run / "state.json")
        checks = {}
        for name, rel in cfg["source_checks"][kind].items():
            p = run / rel
            if name == "gate":
                checks[name] = bool(load(p)["gate"].get("pass")) if p.exists() else False
            else:
                checks[name] = bool(load(p).get("pass")) if p.exists() else False
        out[f] = {"status": state.get("status"), "checks": checks,
                  "pass": state.get("status") == "confirmed" and all(checks.values())}
    return {"sources": out, "pass": all(v["pass"] for v in out.values())}


def expected_plan(cfg: dict, smoke: bool, src: dict, recs: Records, env) -> dict:
    """Cells, jobs, pools, instruments and totals that follow from the pairs."""
    cells, hws = {}, []
    for f, plist in src.items():
        for p in plist:
            p["cells"] = {"U": cell_name(p["U"], p["col"]), "M": cell_name(p["M"], p["col"])}
            p["record_weights"] = {"U": recs.get(p["U"]), "M": recs.get(p["M"])}
            for fam in ("U", "M"):
                cells[p["cells"][fam]] = {"ks": p[fam], "col": p["col"], "read": p["read"]}
                hw = hw_of_ks(p[fam])
                if hw not in hws:
                    hws.append(hw)
    sm = cfg["smoke"]
    if smoke:
        dsets = list(sm["datasets"])
        splits = list(sm["split_seeds"])
        seeds = list(range(sm["device_seeds"]))
    else:
        dsets = list(env.cfg4["datasets"])
        splits = list(cfg["units"]["split_seeds"])
        seeds = list(range(cfg["units"]["device_seeds"]))
    units = [[d, s, k] for d in dsets for s in splits for k in seeds]
    r2s = min(cfg["r2r"]["device_seeds"], sm["device_seeds"]) if smoke else cfg["r2r"]["device_seeds"]
    jobs = {}
    for cn, c in cells.items():
        for cond, (tp, tr) in cfg["conditions"].items():
            hwn = N.hw_name(hw_of_ks(c["ks"]))
            jobs[f"{cond}__{cn}"] = {"cell": cn, "condition": cond, "ks": c["ks"], "key": list(N.parse_ks(c["ks"])),
                                     "node": c["ks"].split("|")[1], "col": c["col"], "read": c["read"],
                                     "top": top_of(c["col"]), "n": 2000, "pair": [tp, tr],
                                     "pool_p": f"{hwn}@{tp}", "instrument": f"{hwn}@{tr}", "units": units,
                                     "r2r_units": [u for u in units if u[1] == cfg["r2r"]["split"] and u[2] < r2s],
                                     "replicas": cfg["replicas"], "grid": cfg["grid"],
                                     "threshold_arms": cfg["threshold_arms"]}
    tags = sorted({tg for pr in cfg["conditions"].values() for tg in pr})
    rtags = sorted({pr[1] for pr in cfg["conditions"].values()})
    pools = {f"{N.hw_name(h)}@{tg}": {"hw": list(h), "tag": tg} for h in hws for tg in tags}
    insts = {f"{N.hw_name(h)}@{tg}": {"hw": list(h), "tag": tg} for h in hws for tg in rtags}
    for name, p in pools.items():
        for folder in cfg["pool_sources"]:
            f = ROOT / folder / "pools" / f"{name}.npz"
            if f.exists():
                p["file"] = str(f.relative_to(ROOT))
                break
    for name, p in insts.items():
        for folder in cfg["instrument_sources"]:
            f = ROOT / folder / "instruments" / f"{name}.npz"
            if f.exists():
                p["file"] = str(f.relative_to(ROOT))
                break
    dist = {f: {(p["U"], p["M"], p["col"]) for p in pl} for f, pl in src.items()}
    totals = {"pairs": {f: len(pl) for f, pl in src.items()}, "distinct": {f: len(d) for f, d in dist.items()},
              "distinct_all": len(set().union(*dist.values())), "cells": len(cells), "jobs": len(jobs),
              "hardware": len(hws), "pools": len(pools), "instruments": len(insts)}
    return {"cells": cells, "jobs": jobs, "pools": pools, "instruments": insts, "totals": totals, "units": units}


PAIR_FIELDS = ("scenario", "group", "U_node", "M_node", "U", "M", "col", "read", "r_cell", "cells", "record_weights")


def r5r(t: Tally, notes: list, run: Path, plan: dict, cfg: dict, info: dict, smoke: bool, results: dict, dec,
        env) -> dict:
    recs = Records(cfg, notes)
    full = derive_sources(t, cfg, recs)
    ratio_each = {}
    q = "R5r: source records"
    missing_w = sorted({c for pl in full.values() for p in pl for c in (p["U"], p["M"]) if recs.get(c) is None})
    t.exact(q, "every cell of every pair has a record weight", missing_w, [])
    for f, pl in full.items():
        r = [max(recs.get(p["M"])[c][e] / recs.get(p["U"])[c][e] for c in CONDITIONS for e in range(2))
             for p in pl if recs.get(p["M"]) and recs.get(p["U"])]
        ratio_each[f] = {"pairs": len(pl), "min": min(r) if r else None, "max": max(r) if r else None,
                         "above_1.05": sum(1 for x in r if x > 1.05),
                         "linear_read": sum(1 for p in pl if p["read"] is None),
                         "cell_pairs": len({(p["U"], p["M"]) for p in pl})}
    full_plan = expected_plan(cfg, False, {f: [dict(p) for p in pl] for f, pl in full.items()}, recs, env)
    exp = cfg.get("expected_totals") or load(ROOT / "experiments" / "S5r_config.json")["expected_totals"]
    if not cfg.get("expected_totals"):
        notes.append(note("R5r", "config_used.json has no expected_totals; the totals of experiments/S5r_config.json "
                          "are used"))
    tot = full_plan["totals"]
    for k in ("distinct_all", "cells", "jobs", "hardware", "pools", "instruments"):
        t.exact(q, f"totals of the records: {k} = protocol", tot[k], exp[k])
    for k in ("pairs", "distinct"):
        for f in exp[k]:
            t.exact(q, f"totals of the records: {k} {f} = protocol", tot[k].get(f), exp[k][f])
    # the run's pairs (the smoke subset in a smoke run) against plan.json
    src = subset(cfg, smoke, {f: [dict(p) for p in pl] for f, pl in full.items()})
    ep = expected_plan(cfg, smoke, src, recs, env)
    q = "R5r: plan.json against the source records"
    for f in sorted(set(src) | set(plan["sources"])):
        mine = [{k: p.get(k) for k in PAIR_FIELDS} for p in src.get(f, [])]
        theirs = [{k: p.get(k) for k in PAIR_FIELDS} for p in plan["sources"].get(f, [])]
        t.exact(q, f"sources/{f}: number of pairs", len(mine), len(theirs))
        key = (lambda p: json.dumps([p["scenario"], p["group"], p["U_node"], p["M_node"]]))
        ms, ts = {key(p): p for p in mine}, {key(p): p for p in theirs}
        for k in sorted(set(ms) | set(ts)):
            if k not in ms or k not in ts:
                t.exact(q, f"sources/{f}/{k}", k in ms, k in ts)
                continue
            for fld in PAIR_FIELDS:
                if fld == "record_weights":
                    t.tree(q + " (record weights)", f"sources/{f}/{k}/record_weights", ms[k][fld], ts[k][fld], 0.0)
                elif fld == "r_cell" and ms[k][fld] is not None and ts[k][fld] is not None:
                    t.close(q, f"sources/{f}/{k}/r_cell", ms[k][fld], ts[k][fld], 0.0)
                else:
                    t.exact(q, f"sources/{f}/{k}/{fld}", ms[k][fld], ts[k][fld])
    t.exact(q, "cells (names)", sorted(ep["cells"]), sorted(plan["cells"]))
    for cn in set(ep["cells"]) & set(plan["cells"]):
        t.exact(q, f"cells/{cn}", ep["cells"][cn], {k: plan["cells"][cn].get(k) for k in ("ks", "col", "read")})
    pj = {j["name"]: j for j in plan["jobs"]}
    t.exact(q, "jobs (names)", sorted(ep["jobs"]), sorted(pj))
    for jn in set(ep["jobs"]) & set(pj):
        for fld, v in ep["jobs"][jn].items():
            t.exact(q, f"jobs/{jn}/{fld}", _plain(v), _plain(pj[jn].get(fld)))
        t.exact(q, f"jobs/{jn}/out in the run folder", True,
                (ROOT / pj[jn].get("out", "")).resolve() == (run / "jobs" / f"{jn}.json").resolve())
    for kind in ("pools", "instruments"):
        t.exact(q, f"{kind} (names)", sorted(ep[kind]), sorted(plan[kind]))
        for nm in set(ep[kind]) & set(plan[kind]):
            for fld in ("hw", "tag"):
                t.exact(q, f"{kind}/{nm}/{fld}", _plain(ep[kind][nm].get(fld)), _plain(plan[kind][nm].get(fld)))
            if plan[kind][nm].get("file") is None:          # not there at init: the run must have built it
                t.exact(q, f"{kind}/{nm}: no file at init, built into the run folder", True,
                        (run / kind / f"{nm}.npz").exists() and plan[kind][nm].get("sha256") is None)
                continue
            t.exact(q, f"{kind}/{nm}/file", _plain(ep[kind][nm].get("file")), _plain(plan[kind][nm].get("file")))
            f = ROOT / plan[kind][nm]["file"]
            if f.exists():
                t.exact(q, f"{kind}/{nm}/sha256", sha256_of(f), plan[kind][nm].get("sha256"))
    t.tree(q, "totals", ep["totals"], plan["totals"], 0.0)
    t.exact(q, "run_info_init.json: jobs, cells, pairs, hardware",
            [ep["totals"]["jobs"], ep["totals"]["cells"], ep["totals"]["pairs"], ep["totals"]["hardware"]],
            [info.get("jobs"), info.get("cells"), info.get("pairs"), info.get("hardware")])
    if not smoke:
        t.tree(q, "totals of a main run = protocol", ep["totals"], exp, 0.0)
    # rebuild and row-check choices: names that the plan holds, sizes of the plan
    rb = cfg["smoke"]["rebuild"] if smoke else cfg["rebuild"]
    for kind in ("pools", "instruments"):
        lst = plan["rebuild"].get(kind, [])
        t.exact(q, f"rebuild/{kind}: number", len(lst), rb[kind])
        t.exact(q, f"rebuild/{kind}: planned names", sorted(set(lst) - set(plan[kind])), [])
    per_cls = cfg["smoke"]["row_check_per_class"] if smoke else cfg["row_check"]["jobs_per_class"]
    classes = {}
    for jn, j in ep["jobs"].items():
        classes.setdefault((j["condition"], "linear" if j["read"] is None else "nonlinear", j["ks"][0]), []).append(jn)
    rc_jobs = {e["job"]: e for e in plan.get("row_check", [])}
    for cls, members in sorted(classes.items()):
        # amendment 1: plan.json marks a job that is always checked "always (<source>)"; it is not a seeded choice
        n = sum(1 for m in members if m in rc_jobs and not str(rc_jobs[m].get("why", "")).startswith("always"))
        t.exact(q, f"row_check: jobs of class {'|'.join(cls)}", min(per_cls, len(members)), n)
    al = cfg["row_check"]["always"]
    want = [jn for p in src.get(al["source"], []) for jn in [f"{al['condition']}__{p['cells'][al['family']]}"]]
    for jn in sorted(set(want)):
        t.exact(q, f"row_check: always {jn}", True, jn in rc_jobs)
    # R0r: the sources' status and checks against plan.json and decision.json
    r0 = r0r_sources(t, cfg)
    t.tree(q, "R0r (plan)", r0["sources"], plan.get("R0r", {}))
    if dec is not None:
        t.tree("R5r: decision.json gate R0r", "gate/R0r", r0, dec["gate"].get("R0r", {}))
    lm = ROOT / cfg["sources"]["each"] / "leak_model.json"
    if lm.exists():
        t.exact(q, "conditions = those of the S5p leak model (leak_model.json)", load(lm)["conditions"],
                cfg["conditions"])
    s5j_plan = load(ROOT / "experiments" / "S5j_config.json")
    t.exact(q, "same_as_s5j keys equal the S5j plan", {k: cfg.get(k) == s5j_plan.get(k) for k in cfg["same_as_s5j"]},
            {k: True for k in cfg["same_as_s5j"]})
    t.exact(q, "run_info_init.json keys_as_s5j", info.get("keys_as_s5j"), {k: True for k in cfg["same_as_s5j"]})
    # the pairs of decision.json: identities and record ratios
    q = "R5r: decision.json against the source records"
    if dec is not None:
        for f, pl in src.items():
            sp = {pair_key(s): s for s in dec.get("sources", {}).get(f, {}).get("pairs", [])}
            t.exact(q, f"sources/{f}/pairs (identities)", sorted(pair_key(p) for p in pl), sorted(sp))
            for p in pl:
                i = pair_key(p)
                s = sp.get(i)
                if s is None:
                    continue
                t.exact(q, f"sources/{f}/pairs/{i} cells and column", [p.get(k) for k in ("U", "M", "col")],
                        [s.get(k) for k in ("U", "M", "col")])
                wu, wm = p["record_weights"]["U"], p["record_weights"]["M"]
                if wu and wm:
                    rr = [wm[c][e] / wu[c][e] for c in CONDITIONS for e in range(2)]
                    t.close(q, f"sources/{f}/pairs/{i}/record_weight_ratio_each", max(rr),
                            s.get("record_weight_ratio_each"), TOL)
                    for c in CONDITIONS:
                        t.tree(q, f"sources/{f}/pairs/{i}/conditions/{c}/record_weight_ratio",
                               [wm[c][e] / wu[c][e] for e in range(2)],
                               s.get("conditions", {}).get(c, {}).get("record_weight_ratio"))
    facts = {"totals_of_the_records": tot, "per_source": ratio_each,
             "weights_from": sorted({v[1] for v in recs.src.values()})}
    return {"pairs": src, "plan": ep, "facts": facts, "records": recs, "r0r": r0}


# ================================================================================================ main
def print_tally(t: Tally, indent: str = "    ") -> None:
    for name, e in t.q.items():
        dev = "" if e["tolerance"] == "exact" else f", largest deviation {e['max_dev']:.3g} (tolerance {e['tolerance']:g})"
        print(f"{indent}{'ok  ' if e['mismatched'] == 0 else 'DIFF'} {name}: {e['compared']} compared{dev}"
              + (f", {e['mismatched']} differ" if e["mismatched"] else ""))


def print_mismatches(t: Tally, label: str, n: int = 25) -> None:
    for mm in t.mismatches[:n]:
        print(f"  {label} mismatch {mm['quantity']} at {mm['where']}: stored {repr(mm['stored'])[:110]}, ours "
              f"{repr(mm['ours'])[:110]}" + (f" ({mm['why']})" if mm.get("why") else ""))
    if t.n_mismatched > n:
        print(f"  ... {t.n_mismatched - n} more")


def main() -> int:
    ap = argparse.ArgumentParser(description="S5r independent check (R3r and R5r)")
    ap.add_argument("--run", required=True, help="results/S5r_<stamp>[_smoke]")
    ap.add_argument("--jobs", type=int, default=0, help="at most N jobs are recomputed from the pools")
    ap.add_argument("--units", type=int, default=0, help="at most N units per job are recomputed from the pools")
    ap.add_argument("--names", default="", help="exactly these jobs are recomputed from the pools (comma separated)")
    ap.add_argument("--out", help="file for the result (default <run>/independent_check.json)")
    args = ap.parse_args()
    t_start = time.time()
    run = Path(args.run)
    if not run.is_absolute():
        run = ROOT / run if (ROOT / run).is_dir() else Path.cwd() / run
    cfg = load(run / "config_used.json")
    plan = load(run / "plan.json")
    info = load(run / "run_info_init.json")
    smoke = bool(info.get("smoke", run.name.endswith("_smoke")))
    notes = []
    frozen = load(ROOT / "experiments" / "S5r_config.json")
    if frozen != cfg:
        diff = sorted(k for k in set(frozen) | set(cfg) if frozen.get(k) != cfg.get(k))
        notes.append(note("plan", f"config_used.json differs from experiments/S5r_config.json in {diff}; the check "
                          "uses config_used.json"))
    results, missing = {}, []
    for j in plan["jobs"]:
        f = run / "jobs" / f"{j['name']}.json"
        if f.exists():
            results[j["name"]] = load(f)
        else:
            missing.append(j["name"])
    dec = load(run / "decision.json") if (run / "decision.json").exists() else None
    complete = not missing and dec is not None
    if missing:
        notes.append(note("run", f"{len(missing)} of {len(plan['jobs'])} jobs have no result: {missing[:10]}"))
    env = S5J.Env(cfg)

    # ------------------------------------------------------------------------------------------ R3r
    t3 = Tally()
    print("R3r part 1: counts from the pools and instruments", flush=True)
    # job files against the plan
    for j in plan["jobs"]:
        r = results.get(j["name"])
        if r is None:
            continue
        w = j["name"]
        for fld in ("name", "cell", "condition", "ks", "col", "read", "node", "top", "n", "grid", "units"):
            t3.exact("job files against the plan", f"{w}/{fld}", _plain(r.get(fld)), _plain(j.get(fld)))
        t3.exact("job files against the plan", f"{w}/pair", list(r.get("pair", [])), list(j["pair"]))
        q = "job files: files and hashes"
        (fp, hp), (fi, hi), (fr, hr) = (used_file(run, plan, "pools", j["pool_p"]),
                                        used_file(run, plan, "instruments", j["instrument"]),
                                        used_file(run, plan, "pools", j["instrument"]))
        rows_f = run / "rows" / f"{w}.json"
        recs = [r] + ([load(rows_f)] if rows_f.exists() else [])        # the job file and its row-check file
        n = len(recs)
        t3.exact(q, f"{w}/pool_p is the file used", [True] * n, [same_path(x.get("pool_p"), fp) for x in recs])
        t3.exact(q, f"{w}/instrument is the file used", [True] * n,
                 [same_path(x.get("instrument"), fi) for x in recs])
        t3.exact(q, f"{w}/sha_p", [hp] * n, [x.get("sha_p") for x in recs])
        t3.exact(q, f"{w}/sha_instrument", [hi] * n, [x.get("sha_instrument") for x in recs])
        t3.exact(q, f"{w}/sha_pool_r", [hr] * n, [x.get("sha_pool_r") for x in recs])
        for kind, f, h in (("pools", fp, hp), ("instruments", fi, hi)):
            t3.exact(q, f"{w}/{kind} file hash = plan or record hash", sha256_of(f) if f is not None and f.exists()
                     else None, h)
    from_pools = part1(t3, notes, env, run, plan, cfg, smoke, results, args)
    print("R3r part 2: statistics from the stored counts", flush=True)
    summary3, gate = None, {}
    if dec is not None:
        pairs3 = {f: list(pl) for f, pl in plan["sources"].items()}
        summary3 = guarded(t3, "statistics", lambda: part2(t3, notes, cfg, smoke, plan, results, dec, pairs3,
                                                           lambda p: p.get("record_weights") or {}, "R3r"), {})
        gate["R1r"] = guarded(t3, "R1r", lambda: r1r(t3, plan, run), {"pass": False})
        gate["R2r"] = guarded(t3, "R2r", lambda: r2r(t3, plan, cfg, smoke, results), {"pass": False})
        gate["R4r"] = guarded(t3, "R4r", lambda: r4r(t3, run, plan, cfg), {"pass": False})
        gate["R6r"] = guarded(t3, "R6r", lambda: r6r(t3, run, plan), {"pass": False})
        gate["R7r"] = guarded(t3, "R7r", lambda: r7r(t3, plan, cfg, results), {"pass": False})
        gate["R0r"] = guarded(t3, "R0r", lambda: r0r_sources(t3, cfg), {"pass": False})
        for k in ("R0r", "R1r", "R2r", "R4r", "R6r", "R7r"):
            t3.tree(f"gate {k}", f"gate/{k}", gate[k], dec["gate"].get(k), 1e-12)
        gate_pass = all(gate.get(k, {}).get("pass") for k in ("R0r", "R1r", "R2r", "R4r", "R6r", "R7r"))
        t3.exact("gate", "gate/pass", gate_pass, dec["gate"].get("pass"))
        labels_want = {} if (smoke or not gate_pass) else (summary3 or {}).get("labels", {})
        t3.tree("labels", "labels", labels_want, dec.get("labels", {}))
        t3.exact("labels", "labels (keys)", sorted(labels_want), sorted(dec.get("labels", {})))
        t3.tree("decision.json: plan copies", "criteria", cfg["criteria"], dec.get("criteria"))
        t3.tree("decision.json: plan copies", "label", cfg["label"], dec.get("label"))
    else:
        notes.append(note("run", "no decision.json: only the counts from the pools were compared"))
    for name in FORBIDDEN:
        t3.exact("independence", f"{name} not imported", False, name in sys.modules)

    # ------------------------------------------------------------------------------------------ R5r
    print("R5r: pairs, jobs and totals from the source records", flush=True)
    t5 = Tally()
    r5 = guarded(t5, "R5r", lambda: r5r(t5, notes, run, plan, cfg, info, smoke, results, dec, env), None)
    summary5 = None
    if r5 is not None and dec is not None:
        recs = r5["records"]
        pairs5 = {}
        for f, pl in r5["pairs"].items():
            pairs5[f] = pl
        summary5 = guarded(t5, "R5r statistics", lambda: part2(t5, [], cfg, smoke, plan, results, dec, pairs5,
                                                               lambda p: {"U": recs.get(p["U"]), "M": recs.get(p["M"])},
                                                               "R5r"), {})
        gate_pass = all(gate.get(k, {}).get("pass") for k in ("R1r", "R2r", "R4r", "R6r", "R7r")) and \
            bool(r5["r0r"].get("pass"))
        t5.exact("gate", "gate/pass", gate_pass, dec["gate"].get("pass"))
        labels_want = {} if (smoke or not gate_pass) else (summary5 or {}).get("labels", {})
        t5.tree("labels", "labels", labels_want, dec.get("labels", {}))
        t5.exact("labels", "labels (keys)", sorted(labels_want), sorted(dec.get("labels", {})))
    for name in FORBIDDEN:
        t5.exact("independence", f"{name} not imported", False, name in sys.modules)

    # ------------------------------------------------------------------------------------------ result
    n3 = sum(e["compared"] for e in t3.q.values())
    n5 = sum(e["compared"] for e in t5.q.values())
    ok3 = bool(t3.n_mismatched == 0 and complete and n3 > 0)
    ok5 = bool(t5.n_mismatched == 0 and complete and n5 > 0)
    n_findings = len(notes)
    for rd in READINGS:
        notes.append({"kind": "reading", "topic": rd["topic"], "note": f"{rd['reading']} [{rd['source']}]",
                      "result_depends_on_reading": rd["decides"], "dev_run": DEV_RUN, "on_the_dev_run": rd["smoke"]})
    out = {"check": "R3r and R5r", "experiment": "S5r", "run": str(args.run), "smoke": smoke,
           "date_jst": S5J.now_jst().isoformat(timespec="seconds"), "pass": ok3 and ok5, "complete": complete,
           "R3r": {"pass": ok3, "values_compared": n3, "values_mismatched": t3.n_mismatched, "quantities": t3.q,
                   "mismatches": t3.mismatches, "from_pools": from_pools,
                   "from_counts": summary3, "gate_recomputed": gate},
           "R5r": {"pass": ok5, "values_compared": n5, "values_mismatched": t5.n_mismatched, "quantities": t5.q,
                   "mismatches": t5.mismatches, "facts": (r5 or {}).get("facts"),
                   "from_counts": summary5},
           "tolerances": {"means_intervals_ratios": TOL, "a_hat": TOL_AHAT, "s_max_relative": TOL_SMAX_REL,
                          "nominal_weights_relative": TOL_NOMINAL_REL, "row_cases_relative": TOL_ROW_REL,
                          "counts_labels_flags": "exact"},
           "notes": notes, "modules_imported": {m: m in sys.modules for m in FORBIDDEN},
           "forbidden_calls_not_used": list(FORBIDDEN_CALLS),
           "seconds": round(time.time() - t_start, 1)}
    out_path = Path(args.out) if args.out else run / "independent_check.json"
    S5J.write_json(out_path, _plain(out), indent=1)

    print(f"S5r independent check of {args.run}{' (smoke)' if smoke else ''}")
    print(f"  R3r from the pools: {from_pools['jobs_recomputed']} of {from_pools['jobs_in_run']} jobs, units: "
          f"{from_pools['units_rule']}; classes {len(from_pools['classes_recomputed'])} of "
          f"{len(from_pools['classes_in_run'])}")
    print_tally(t3)
    print_mismatches(t3, "R3r")
    print("  R5r:")
    print_tally(t5)
    print_mismatches(t5, "R5r")
    for nt in notes[:n_findings]:
        print(f"  note ({nt['topic']}): {nt['note'][:300]}")
    if r5 is not None:
        fct = r5["facts"]
        print(f"  totals from the source records: {json.dumps(fct['totals_of_the_records'])}")
        for f, v in fct["per_source"].items():
            print(f"    {f}: {json.dumps(v)}")
    print(f"  modules imported: {out['modules_imported']}")
    if not complete:
        print("  the run is not complete (jobs or decision.json missing)")
    print(f"R3r: {'PASS' if ok3 else 'FAIL'} ({n3} values, {t3.n_mismatched} differ); R5r: {'PASS' if ok5 else 'FAIL'} "
          f"({n5} values, {t5.n_mismatched} differ) ({out['seconds']} s; written {out_path})")
    return 0 if (ok3 and ok5) else 1


if __name__ == "__main__":
    raise SystemExit(main())
