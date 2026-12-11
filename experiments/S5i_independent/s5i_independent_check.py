"""S5i check R4i: independent check of the staleness term, the binding pairs, e_sys, the pool budget values and the
decisions of every condition, from the stored pools and records.

Written from experiments/S5i_protocol.md, experiments/S5i_config.json and the amendments 1-3, the S5f protocol, terms
and code (S5f_protocol.md, S5f_terms.py, S5f_reselect.py, S5f_report_terms.py), the earlier pool evaluations (S4n,
S4p, S4q with S4q_law.py, S4r_posthoc_sinh.py), the library src/pcm_acam (row_model.py, pcm_iv.py) and the stored
records of the smoke run, without reading or importing experiments/S5i_poolsignoff.py.

    OMP_NUM_THREADS=1 python3 experiments/S5i_independent/s5i_independent_check.py --run results/S5i_<stamp>
        [--out FILE] [--anchors N]

Writes <run>/independent_check.json (or FILE) and prints a summary; exit code 0 if R4i passes. One process; no
circuit simulation. --anchors N also evaluates N stored S4q confirmation records and N stored S4r records with the
sinh read (2000 instances, one year) with the evaluation of this check; it is not part of the result.

What is recomputed (the stored value is compared with ours; e_sys and budget values within 1e-6 relative, terms
within 1e-9, flags and lists exactly):
  1. terms: <sel>/terms.json against <sel>/terms_s5f.json (equal except the replica value of the reference replica
     count, which must be sqrt(q^2 + r^2/12) with r of amendment 2); e_rep'(a) of both level sets at every grid point;
     e_rep', e_DL (from <sel>/edl.json) and e_SL at every drift point of every condition;
  2. the binding pair of every condition from the stored S4v-format values;
  3. e_sys of every condition at a = 1, a(1 d), a(30 d), a(1 y) from the pool files, with our own evaluation built on
     the row_model primitives (map_voltage, program_targets, effective_x);
  4. B_sys, the binding point, budget_sys_over_L and the decision; the exceeding list of each round, the excluded
     list of state.json, and that no excluded condition returns in a later round;
  5. the model_within_tolerance flags, the labels of decision.json, R1i (r1i.json) and R2i (pool records).
These items decide the result (R4i). Further stored quantities (model values, tails, the formula side of the
compensation in the loop, counts of the decision record) are compared and listed as "reported"; they do not enter
the result. The random draws of the loop and of the bootstrap are not repeated.

Inputs (read only): the run folder (config_used.json, state.json, r1i.json, decision.json, plan_r*.json,
confirm_r*.json, <sel>/terms.json, terms_s5f.json, edl.json, range.json, selections.json); the pool files named in
confirm_r*.json["pools"] with their records; range.json of S4v, S4w, S5e and S5f; the S4q plan (combos); the S4
guards; the E4 configuration; experiments/S5i_amendment_2.json; the terms.json of the S5f run that was copied.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
import time
from functools import lru_cache
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4n_system_pvt as N  # noqa: E402  (configuration, cell_cfg_of and the pool loader only)

from pcm_acam.io_utils import now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.row_model import effective_x, map_voltage, program_targets  # noqa: E402

TOL_SYS = 1e-6            # e_sys and budget values
TOL_TERM = 1e-9           # terms and values that follow from stored records alone
TOL_Q = 1e-12             # the replica value with the staleness, drift factors
TIE = 1e-9                # two candidates closer than this (relative) count as tied
TEMPS = (-40, 27, 85)
TYPES = ("L6T", "UINV")
POINTS = ("1", "1d", "30d", "1y")
STORED_AT = {"1": 2, "1y": 3, "1d": 4, "30d": 5}      # positions in [max, a at max, e(1), e(a1y), e(a1d), e(a30d)]
NU = 0.049                # a(t) = ((t + t0) / t0)^-0.049
LSB = 15.0
G_REF_US = 12.5           # V0 = v0_ref (G_level / 12.5 uS)^beta
FS_V = 1.8                # full scale of the supply-line DAC (S1)
R1Q_TOL_V = 1e-6

READINGS = {
    "level_set": "terms of an e14 column use the first 15 levels, all other columns 16 (S5f); e_sys uses the levels "
                 "0..14 for e14 columns and 0..15 otherwise",
    "read": "the read follows from the error column: e14 and e15 linear; e14_nl sinh with (v0_ref, beta) = (1.0, 0.0); "
            "e15|vX_bY sinh with (X, Y); V0 = v0_ref (G_level / 12.5 uS)^beta, G_level = g_lo + (l/15)(g_hi - g_lo)",
    "pairs": "C: (27 C tag) > (-40, 27, 85 C tag) of each of the 15 combos; G: all nine ordered pairs of each combo, "
             "the pairs with P = R included",
    "binding_pair": "for each pair, the largest sqrt((e_p/g)^2 + e_rep'(a_p)^2 + e_DL(a_p, R)^2 + e_SL(a_p)^2) over "
                    "the five stored points p = (max at its drift factor, a = 1, a(1y), a(1d), a(30d)); the pair with "
                    "the largest of these values. Range values are taken from the first of S4v, S4w, S5e, S5f, <sel> "
                    "that holds the pair; e_DL from <sel>/edl.json at the grid index of a_p",
    "verify": "threshold verify on the pool of P: V_target = map of the nominal lower divider of P at factor 1; "
              "G_k = I_div,k(V_target) / (D - (V_sp,k - V_sp,nom)), clipped at g_max (row_model.program_targets)",
    "read_linear": "read on the pool of R with G -> a G: input remap V_SL = V_sp,nom(R) + D and map factor a; supply "
                   "node V_SL = V_sp,nom(R) + D / a and map factor 1; x_eff from the nominal lower divider of R "
                   "(row_model.effective_x); error 15 (x_eff - theta)",
    "read_sinh": "I(V) = A s(V), s(V) = V0 sinh(V / V0): verify gives A s(D - dP) = I_div,k(V_target); the bound is "
                 "clipped where the chord conductance A s(D) / D exceeds g_max and is then programmed to g_max (S4r); "
                 "read current a A s(V_R - dR) with V_R = D at the input remap and V_R = D / a at the supply node "
                 "(dP, dR: switching point of the instance minus the nominal one at P and R)",
    "statistic": "per branch type, rms over the encoded levels of the per-level rms over the instances that are "
                 "neither clipped nor beyond 15 LSB; e_sys is the larger type",
    "budget": "B_sys(a) = sqrt((e_sys(a)/g)^2 + e_rep'(a)^2 + e_DL(a, R)^2 + e_SL(a)^2), g = 1 (input remap) or 0.91 "
              "(supply); binding point = the drift point with the largest B_sys; the condition exceeds if B_sys > L "
              "at any of the four points",
    "instances": "the instances 1..n of both pools, n = n_instances of the plan (smoke: smoke.n_instances)",
}


# ----------------------------------------------------------------------------------------------- small helpers
def load(path) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def rms(v) -> float:
    v = np.asarray(v, float)
    return float(np.sqrt(np.mean(v * v)))


def fin(x) -> float:
    if x is None or (isinstance(x, str) and x.lower() in ("inf", "infinity")):
        return math.inf
    return float(x)


def rel_dev(stored, mine) -> float:
    """Relative deviation of two numbers. A missing value (None) counts as NaN; two NaN or two equal infinities
    agree; a number against a non-number, a string or a flag does not."""
    if isinstance(stored, (str, bool)) or isinstance(mine, (str, bool)):
        return math.inf
    s = math.nan if stored is None else float(stored)
    m = math.nan if mine is None else float(mine)
    if not (math.isfinite(s) and math.isfinite(m)):
        return 0.0 if (math.isnan(s) and math.isnan(m)) or s == m else math.inf
    scale = max(abs(s), abs(m))
    return 0.0 if scale == 0.0 else abs(s - m) / scale


def parse_ks(ks: str) -> tuple:
    fam, node, d, k, inv, w, l = ks.split("|")
    return fam, node, float(d), float(k), inv, float(w), float(l)


def pool_name(key: tuple, tag: str) -> str:
    fam, node, d, k, inv, w, l = key
    return f"k{k:g}_{inv}_{w:g}x{l:g}@{tag}"


def read_of_col(col: str):
    """(encoding, read label of the group, (v0_ref, beta) or None for the linear read)."""
    if col == "e14":
        return "W14", "linear", None
    if col == "e14_nl":
        return "W14", "nonlinear", (1.0, 0.0)
    if col == "e15":
        return "W15", "linear", None
    m = re.fullmatch(r"e15\|(v([0-9.]+)_b([+-][0-9.]+))", col)
    if not m:
        raise ValueError(f"error column {col!r}")
    return "W15", m.group(1), (float(m.group(2)), float(m.group(3)))


def col_of_group(group: str) -> str:
    enc, read, _ = group.split("|")
    if enc == "W14":
        return "e14" if read == "linear" else "e14_nl"
    return "e15" if read == "linear" else f"e15|{read}"


def level_set(col: str) -> str:
    return "l15" if col.startswith("e14") else "l16"


def cond_key(c: dict) -> tuple:
    return c["scenario"], c["ks"], c["col"], c["L"]


def scenario_pairs(combos: list) -> dict:
    out = {"C": [], "G": []}
    for cv in combos:
        corner, v = cv.split("_v")
        tg = {t: f"{corner}{'m' if t < 0 else ''}{abs(t)}" + ("" if v == "180" else f"_v{v}") for t in TEMPS}
        out["C"] += [f"{tg[27]}>{tg[t]}" for t in TEMPS]
        out["G"] += [f"{tg[tp]}>{tg[tr]}" for tp in TEMPS for tr in TEMPS]
    return out


class Tally:
    """Comparisons per quantity: counts, largest deviation, mismatches. Group 'R4i' decides the result."""

    def __init__(self):
        self.q = {}
        self.mismatches = []

    def _entry(self, name: str, group: str, tol):
        return self.q.setdefault(name, {"group": group, "compared": 0, "mismatched": 0, "tolerance": tol,
                                        "max_dev": 0.0, "max_dev_at": None})

    def num(self, name: str, stored, mine, tol: float, where: str, group: str = "R4i", **extra) -> bool:
        e = self._entry(name, group, tol)
        e["compared"] += 1
        dev = rel_dev(stored, mine)
        if dev > e["max_dev"]:
            e["max_dev"], e["max_dev_at"] = dev, where
        if dev > tol:
            e["mismatched"] += 1
            self.mismatches.append({"group": group, "quantity": name, "where": where, "stored": stored, "ours": mine,
                                    "rel_dev": dev, **extra})
            return False
        return True

    def same(self, name: str, stored, mine, where: str, group: str = "R4i", **extra) -> bool:
        e = self._entry(name, group, "exact")
        e["compared"] += 1
        if stored != mine:
            e["mismatched"] += 1
            self.mismatches.append({"group": group, "quantity": name, "where": where, "stored": stored, "ours": mine,
                                    **extra})
            return False
        return True

    def n(self, group: str, field: str) -> int:
        return sum(e[field] for e in self.q.values() if e["group"] == group)


# ----------------------------------------------------------------------------------------------- terms
class Terms:
    """The compensation terms of the plan, recomputed from the stored replica records, and the comparison of
    terms.json with terms_s5f.json."""

    def __init__(self, sel: Path, src_run: Path, r: float, cfg4: dict, tally: Tally):
        t, s = load(sel / "terms.json"), load(sel / "terms_s5f.json")
        self.r = r
        self.grid = [float(a) for a in s["grid"]]
        self.g_lo, self.dg = float(s["g_lo"]), float(s["dg"])
        self.n_rep = int(s["setting"]["replicas"])
        self.sl_bits = int(s["setting"]["sl_bits"])
        self.a = {k: float(v) for k, v in s["a"].items()}
        tally.same("terms_s5f.json equals terms.json of the S5f run", s == load(src_run / "terms.json"), True,
                   str(src_run))
        tally.same("terms.json: keys", sorted(t), sorted(set(s) | {"staleness"}), "terms.json")
        for k in s:
            if k not in ("replica", "e_rep"):
                tally.same("terms.json: entries other than the replica value", t.get(k), s[k], k)
        tally.num("terms.json: staleness r", (t.get("staleness") or {}).get("update_threshold_r"), r, 0.0, "staleness")
        # drift factors of the named points, from the E4 times
        t0 = float(cfg4["pcm_model"]["t0"])
        for name in ("1d", "30d", "1y"):
            mine = ((float(cfg4["times_inference_s"][name]) + t0) / t0) ** -NU
            tally.num("drift factor of a named point", self.a[name], mine, TOL_Q, name)
        # replica records: everything as S5f, except the value of the reference count
        self.q_s5f, lev = [], {"l16": [], "l15": []}
        same_n = len(t["replica"]) == len(s["replica"]) == len(self.grid)
        tally.same("terms.json: number of replica records", len(t["replica"]), len(self.grid), "replica")
        for i, rs in enumerate(s["replica"]):
            q = next(float(x["q_rms_ainf_over_ahat_minus_1"]) for x in rs["raw"]["per_N"] if int(x["N"]) == self.n_rep)
            self.q_s5f.append(q)
            m2 = np.asarray(rs["raw"]["m2_all_us2"], float)
            lev["l16"].append(rms(np.sqrt(m2) / self.dg))
            lev["l15"].append(rms(np.sqrt(m2[:15]) / self.dg))
            if not same_n:
                continue
            rt = t["replica"][i]
            rest_t = {k: v for k, v in rt.items() if k != "raw"}
            rest_s = {k: v for k, v in rs.items() if k != "raw"}
            raw_t = {k: v for k, v in rt["raw"].items() if k != "per_N"}
            raw_s = {k: v for k, v in rs["raw"].items() if k != "per_N"}
            ok = rest_t == rest_s and raw_t == raw_s and len(rt["raw"]["per_N"]) == len(rs["raw"]["per_N"])
            for xt, xs in zip(rt["raw"]["per_N"], rs["raw"]["per_N"]):
                if int(xs["N"]) != self.n_rep:
                    ok = ok and xt == xs
                    continue
                ok = ok and {k: v for k, v in xt.items() if k not in ("q_rms_ainf_over_ahat_minus_1", "q_estimate")} \
                    == {k: v for k, v in xs.items() if k != "q_rms_ainf_over_ahat_minus_1"}
                tally.num("replica value q' = sqrt(q^2 + r^2/12)", xt["q_rms_ainf_over_ahat_minus_1"],
                          math.sqrt(q * q + r * r / 12.0), TOL_Q, f"grid point {i}")
                if "q_estimate" in xt:
                    tally.num("replica value of S5f kept beside q'", xt["q_estimate"], q, 0.0, f"grid point {i}")
            tally.same("terms.json: replica record equals S5f except the replica value", bool(ok), True,
                       f"grid point {i}")
        self.lev = lev
        g_l = (self.g_lo + np.arange(16) / 15.0 * self.dg) / self.dg
        self.g_rms = {"l16": rms(g_l), "l15": rms(g_l[:15])}
        self.rep = {ls: [15.0 * math.sqrt(q * q + r * r / 12.0) * x for q, x in zip(self.q_s5f, lev[ls])]
                    for ls in lev}
        tally.same("terms.json: length of the e_rep table", len(t["e_rep"]), len(self.grid), "e_rep")
        for i, row in enumerate(t["e_rep"][:len(self.grid)]):
            tally.num("e_rep table: drift factor", row["a"], self.grid[i], 0.0, f"grid point {i}")
            for ls in ("l16", "l15"):
                tally.num("e_rep'(a) table", row[ls], self.rep[ls][i], TOL_TERM, f"grid point {i} {ls}")

    def idx(self, a: float) -> int:
        for i, x in enumerate(self.grid):
            if abs(x - a) <= 1e-12:
                return i
        raise KeyError(f"drift factor {a!r} is not on the grid")

    def a_of(self, point: str) -> float:
        return 1.0 if point == "1" else self.a[point]

    def e_rep(self, i: int, ls: str) -> float:
        return self.rep[ls][i]

    def e_stale(self, i: int, ls: str) -> float:
        return 15.0 * self.r / math.sqrt(12.0) * self.lev[ls][i]

    def e_rep_uniform(self, i: int, ls: str) -> float:
        return 15.0 * math.sqrt(self.q_s5f[i] ** 2 + self.r ** 2 / 12.0) * self.g_rms[ls]

    def e_sl(self, a: float, d_v: float, node: str, ls: str) -> float:
        if node != "supply":
            return 0.0
        return 15.0 * (FS_V / (2 ** self.sl_bits - 1)) * a / (2.0 * d_v) * self.g_rms[ls]


# ----------------------------------------------------------------------------------------------- stored values
def load_range(sources: list, needed: set, terms: Terms, tally: Tally):
    """S4v-format values of the needed cells; the first source that holds a pair is used. Returns (values, largest
    relative difference between two sources of the same pair, where)."""
    vals, worst, where = {}, 0.0, None
    for src in sources:
        d = load(src / "range.json")
        for combo, rec in d.get("a", {}).items():
            for name in ("1d", "30d", "1y"):
                tally.num("range.json: drift factors of the stored points", rec[name], terms.a[name], TOL_Q,
                          f"{src.name} {combo} {name}")
        for ks in needed & set(d["vals"]):
            for pair, rec in d["vals"][ks].items():
                first = vals.setdefault(ks, {}).setdefault(pair, rec)
                if first is rec:
                    continue
                for col in set(first) & set(rec):
                    for x, y in zip(first[col], rec[col]):
                        dev = rel_dev(fin(x), fin(y))
                        if dev > worst:
                            worst, where = dev, f"{ks} {pair} {col} ({src.name})"
        del d
    return vals, worst, where


def binding_pair(c: dict, pairs: list, vals: dict, edl: dict, terms: Terms, guard: dict) -> dict:
    """The pair of the scenario with the largest lower bound of the budget value (five stored points)."""
    fam, node, d_v = parse_ks(c["ks"])[:3]
    ls, g = level_set(c["col"]), guard[node]
    stored_a = [None, 1.0, terms.a["1y"], terms.a["1d"], terms.a["30d"]]
    per_pair, missing = [], []
    for pair in pairs:
        rec = vals.get(c["ks"], {}).get(pair, {}).get(c["col"])
        dl = edl.get(c["ks"], {}).get(pair.split(">")[1], {}).get(ls)
        if rec is None or dl is None:
            missing.append(pair)
            continue
        best = -math.inf
        try:
            for e, a in zip([rec[0]] + list(rec[2:6]), [float(rec[1])] + stored_a[1:]):
                i = terms.idx(a)
                b = math.sqrt((fin(e) / g) ** 2 + terms.e_rep(i, ls) ** 2 + float(dl[i]) ** 2
                              + terms.e_sl(a, d_v, node, ls) ** 2)
                best = max(best, b)
        except (KeyError, TypeError):           # the drift factor of the stored maximum is not a grid point
            missing.append(pair)
            continue
        per_pair.append((best, pair))
    per_pair.sort(key=lambda x: -x[0])
    out = {"missing": missing, "pair": None, "value": math.nan, "second": None}
    if per_pair:
        out.update(pair=per_pair[0][1], value=per_pair[0][0], values=dict((p, v) for v, p in per_pair))
        if len(per_pair) > 1:
            out["second"] = [per_pair[1][1], per_pair[1][0]]
    return out


# ----------------------------------------------------------------------------------------------- pool evaluation
def s_of(v, v0):
    return v0 * np.sinh(v / v0)


def bound_errors(pp, pr, map_p, map_r, cell: tuple, node: str, a: float, read, n: int, chord_at_read: bool = False):
    """Errors (LSB) and clipping flags, shape (16, n), of one branch type: threshold verify on the pool pp of P, read
    on the pool pr of R with the references of R after the uniform drift a.

    chord_at_read is a second reading of the sinh read at the supply node, evaluated only where the first one does not
    reproduce a stored value. Development test on two supply-node cells of the smoke pools (100 instances) with the
    read (0.6, -0.5) at a(1d) and a(1y): with the first reading the stored S4q model value is 0.98-0.99 of the pool
    value (0.39-2.04 LSB); the second reading gives 0.13-0.20 LSB there."""
    d, g_lo, g_hi, g_max = cell
    idx = np.tile(np.arange(1, n + 1), 16)
    theta = np.repeat(np.arange(16) / 15.0, n)
    v_nom_p, v_nom_r = float(pp.v_sp[0]), float(pr.v_sp[0])
    v_target = map_voltage(map_p, theta, 1.0, d, g_lo, g_hi)
    d_read, m = (d, a) if node == "dac_remap" else (d / a, 1.0)
    if read is None:
        g_prog, clipped = program_targets(pp, idx, v_target, v_nom_p + d, g_max)
        g_read = a * g_prog
    else:
        v0 = read[0] * ((g_lo + theta * (g_hi - g_lo)) / G_REF_US) ** read[1]
        dp = pp.v_sp[idx] - v_nom_p
        dr = pr.v_sp[idx] - v_nom_r
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            # verify: A s(D - dP) = I_div,k(V_target); chord conductance of the state at D, in uS
            g_chord = pp.i_at(idx, v_target) / s_of(d - dp, v0) * s_of(d, v0) / d * 1e6
            clipped = (g_chord > g_max) | ~np.isfinite(g_chord)
            g_chord = np.clip(np.where(np.isfinite(g_chord), g_chord, g_max), 0.0, g_max)
            amp = g_chord * d / s_of(d, v0)
            # read: current a A s(V_pcm), handed over as the conductance current / V_pcm
            v_pcm = (d if chord_at_read else d_read) - dr
            g_read = a * amp * s_of(v_pcm, v0) / v_pcm
    x = effective_x(pr, idx, g_read, v_nom_r + d_read, map_r, m, d, g_lo, g_hi)
    return (LSB * (x - theta)).reshape(16, n), np.asarray(clipped).reshape(16, n)


def level_counts(e: np.ndarray, cl: np.ndarray) -> dict:
    ok = ~cl & (np.abs(e) <= LSB)
    return {"s2": np.where(ok, e * e, 0.0).sum(axis=1), "n_ok": ok.sum(axis=1), "n_clipped": cl.sum(axis=1),
            "n_extreme": (~cl & (np.abs(e) > LSB)).sum(axis=1), "gt05": (ok & (np.abs(e) > 0.5)).sum(axis=1),
            "gt1": (ok & (np.abs(e) > 1.0)).sum(axis=1)}


def enc_rms(st: dict, top: int) -> float:
    with np.errstate(invalid="ignore", divide="ignore"):
        return float(np.sqrt(np.mean(st["s2"][:top + 1] / st["n_ok"][:top + 1])))


def e_sys_of(enc: dict) -> float:
    v = list(enc.values())
    return math.nan if any(math.isnan(x) for x in v) else max(v)


class PoolEval:
    """Our evaluation of a cell at a pair of pools; per-level counts are kept per (cell, pool files, read, a)."""

    def __init__(self, cfg4: dict, e3b: dict, n: int):
        self.cfg4, self.e3b, self.n = cfg4, e3b, n
        self.cache = {}
        self.seconds = 0.0
        self.evaluations = 0

    @staticmethod
    @lru_cache(maxsize=6)
    def pools(path: str, design: str):
        inst = N.load_pools(Path(path))
        return {t: inst.pools[(design, t)] for t in TYPES}

    def size_ok(self, path_p: Path, path_r: Path, design: str = N.DESIGN) -> bool:
        return all(self.pools(str(p), design)["L6T"].v_sp.size - 1 >= self.n
                   and self.pools(str(p), design)["UINV"].v_sp.size - 1 >= self.n for p in (path_p, path_r))

    def counts(self, ks: str, path_p: Path, path_r: Path, read, a: float, chord_at_read: bool = False) -> dict:
        ck = (ks, str(path_p), str(path_r), read, a, chord_at_read)
        if ck in self.cache:
            return self.cache[ck]
        t0 = time.time()
        key = parse_ks(ks)
        cc = N.cell_cfg_of(self.cfg4, self.e3b, key, self.n)
        c = cc["circuit"]
        cell = (float(c["d_v"]), float(c["g_lo_us"]), float(c["g_hi_us"]), float(c["g_max_us"]))
        design = cc["designs"][0]["id"]
        pp, pr = self.pools(str(path_p), design), self.pools(str(path_r), design)
        out = {}
        for t in TYPES:
            e, cl = bound_errors(pp[t], pr[t], pp["L6T"].nominal, pr["L6T"].nominal, cell, key[1], a, read, self.n,
                                 chord_at_read)
            out[t] = level_counts(e, cl)
        self.cache[ck] = out
        self.seconds += time.time() - t0
        self.evaluations += 1
        return out


def tails_of(st: dict, top: int, with_extreme: bool) -> dict:
    n = int(st["n_ok"][:top + 1].sum()) + (int(st["n_extreme"][:top + 1].sum()) if with_extreme else 0)
    extra = int(st["n_extreme"][:top + 1].sum()) if with_extreme else 0
    return {"share_gt_0.5": (int(st["gt05"][:top + 1].sum()) + extra) / n if n else math.nan,
            "share_gt_1": (int(st["gt1"][:top + 1].sum()) + extra) / n if n else math.nan,
            "clipped": int(st["n_clipped"][:top + 1].sum()), "n": n}


# ----------------------------------------------------------------------------------------------- anchors (optional)
def anchors(ev_cfg: tuple, a1y: float, pool_sources: list, limit: int) -> dict:
    """Our evaluation against values stored by earlier steps, at one year: S4q confirmation records (linear read, both
    nodes, both encodings) and the S4r records with the sinh read (input remap). Not part of R4i."""
    cfg4, e3b = ev_cfg
    out = {"compared": 0, "max_rel_dev": 0.0, "rows": []}
    q_run, r_run = [(ROOT / p).parent for p in pool_sources[:2]]
    jobs = []
    for f in sorted((q_run / "confirm").glob("*.json"))[:limit]:
        c = load(f)
        jobs.append(("S4q confirm", c["ks"], c["pair"], None, q_run / "pools",
                     {enc: c["system"][enc]["enc"] for enc in ("W14", "W15")}))
    seen = set()
    for r in load(r_run / "posthoc_sinh" / "sinh.json")["rows"]:
        enc = r["group"].split("|")[0]
        k = (r["ks"], tuple(r["pair"]), tuple(r["read"]), enc)
        if k in seen or len(seen) >= limit:
            continue
        seen.add(k)
        jobs.append(("S4r sinh", r["ks"], r["pair"], tuple(r["read"]),
                     (r_run if r["source"] == "S4r" else q_run) / "pools", {enc: r["sinh"]["enc"]}))
    for what, ks, pair, read, pdir, stored in jobs:
        key = parse_ks(ks)
        paths = [pdir / f"{pool_name(key, tg)}.npz" for tg in pair]
        n = int(load(paths[0].with_suffix(".json"))["n"])
        st = PoolEval(cfg4, e3b, n).counts(ks, paths[0], paths[1], read, a1y)
        for enc, sv in stored.items():
            dev = max(rel_dev(sv[t], enc_rms(st[t], 14 if enc == "W14" else 15)) for t in TYPES)
            out["compared"] += 1
            out["max_rel_dev"] = max(out["max_rel_dev"], dev)
            out["rows"].append({"source": what, "ks": ks, "pair": list(pair), "read": read, "enc": enc, "n": n,
                                "rel_dev": dev})
    out["pass"] = bool(out["compared"] and out["max_rel_dev"] <= TOL_SYS)
    return out


# ----------------------------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, help="results/S5i_<stamp>")
    ap.add_argument("--out", default=None, help="output file (default <run>/independent_check.json)")
    ap.add_argument("--anchors", type=int, default=0, metavar="N",
                    help="also evaluate N stored S4q confirmation records and N stored S4r sinh records (one year)")
    args = ap.parse_args()
    t_start = time.time()
    run = Path(args.run)
    run = run if run.is_absolute() else ROOT / run
    smoke = (run / "sel_smoke").is_dir() and not (run / "sel").is_dir()
    sel = run / ("sel_smoke" if smoke else "sel")
    cfg = load(run / "config_used.json")
    r = float(load(ROOT / "experiments" / "S5i_amendment_2.json")["update_threshold_r"])
    n_inst = int(cfg["smoke"]["n_instances"] if smoke else cfg["n_instances"])
    tol_m = cfg["tolerance_model"]
    _, _, cfg4, e3b, _, _ = N.load_all()
    guard = load(ROOT / "experiments" / "S4_config.json")["cell_model"]["guards"]
    pairs = scenario_pairs(load(ROOT / cfg["plan_run"] / "plan.json")["combos"])
    tally, notes = Tally(), []

    def note(topic: str, text: str, depends=None):
        notes.append({"topic": topic, "note": text, "result_depends_on_reading": depends})

    tally.num("config_used.json: staleness r", cfg["staleness"]["update_threshold_r"], r, 0.0, "config_used.json")

    # ------------------------------------------------------------------------------------------- 1. terms
    terms = Terms(sel, ROOT / cfg["s5f_smoke_run" if smoke else "s5f_run"], r, cfg4, tally)

    # ------------------------------------------------------------------------------------------- rounds on disk
    plans, confirms = [], []
    while (run / f"plan_r{len(plans)}.json").exists():
        k = len(plans)
        plans.append(load(run / f"plan_r{k}.json"))
        confirms.append(load(run / f"confirm_r{k}.json") if (run / f"confirm_r{k}.json").exists() else None)
    state = load(run / "state.json")
    decision = load(run / "decision.json") if (run / "decision.json").exists() else None
    complete = bool(plans) and all(c is not None for c in confirms) and decision is not None \
        and state.get("status") in ("confirmed", "max_rounds") and state.get("round") == len(plans) - 1
    needed = {c["ks"] for p in plans for c in p["conditions"]}
    vals, dup_dev, dup_at = load_range([ROOT / x for x in cfg["range_runs"]] + [sel], needed, terms, tally)
    edl_all = load(sel / "edl.json")
    edl = {ks: edl_all[ks] for ks in needed if ks in edl_all}
    del edl_all
    ev = PoolEval(cfg4, e3b, n_inst)

    # ------------------------------------------------------------------------------------------- conditions and rows
    first_seen = {}          # condition -> (round, row) of its first evaluation
    mine_rows = {}           # (round, condition) -> our numbers
    wt_rows = []             # model tolerance: (where, stored flag, flag by e_model, flag by e_sys)
    pool_records = {}        # pool file -> R2i record
    knife = []
    n_points = 0
    sinh_supply = [0, 0]     # points with the sinh read at the supply node: all, reproduced
    for k, (plan, conf) in enumerate(zip(plans, confirms)):
        keys_p = [cond_key(c) for c in plan["conditions"]]
        tally.same("plan: conditions are distinct", len(set(keys_p)), len(keys_p), f"round {k}")
        for c in plan["conditions"]:
            w = f"round {k} {c['scenario']} {c['ks']} {c['col']} L={c['L']:g}"
            enc, label, read = read_of_col(c["col"])
            tally.same("plan: encoding and read of the column", [c.get("enc"), c.get("group_read")], [enc, label], w,
                       "reported")
            for slot in c["slots"]:
                group, role = slot.split(" ")[:2]
                tally.same("plan: column of every slot", c["col"], col_of_group(group), f"{w} [{slot}]")
                tally.num("plan: L of every slot", c["L"], (1.10 if role == "U" else 1.0) * float(group.split("|")[2]),
                          TOL_Q, f"{w} [{slot}]")
            # 2. binding pair
            b = binding_pair(c, pairs[c["scenario"]], vals, edl, terms, guard)
            c["_binding"] = b
            tally.same("binding pair: stored values and e_DL for every pair of the scenario", not b["missing"], True,
                       w, pairs_without=b["missing"][:5])
            tie = b["pair"] is not None and c["pair"] in b.get("values", {}) \
                and b["values"][c["pair"]] >= b["value"] * (1.0 - TIE)
            tally.same("binding pair", c["pair"], c["pair"] if tie else b["pair"], w)
            tally.num("model_lower_over_L", c["model_lower_over_L"], b["value"] / c["L"], TOL_TERM, w)
            tally.same("chosen record: lower bound of the budget value within L at every pair",
                       bool(b["value"] <= c["L"]), True, w, "reported")
        if conf is None:
            continue
        rows = {cond_key(x): x for x in conf["rows"]}
        tally.same("confirm: one row per condition of the plan", sorted(map(list, rows)),
                   sorted(map(list, keys_p)), f"round {k}")
        tally.same("confirm: no condition twice", len(conf["rows"]), len(rows), f"round {k}")
        need_pools = set()
        for c in plan["conditions"]:
            row = rows.get(cond_key(c))
            if row is None:
                continue
            ck = cond_key(c)
            w = f"round {k} {c['scenario']} {c['ks']} {c['col']} L={c['L']:g}"
            key = parse_ks(c["ks"])
            node, d_v = key[1], key[2]
            enc, label, read = read_of_col(c["col"])
            ls, top, g, L = level_set(c["col"]), (14 if enc == "W14" else 15), guard[node], float(c["L"])
            tally.same("row: pair as planned", row["pair"], c["pair"], w)
            tally.same("row: slots as planned", row["slots"], c["slots"], w, "reported")
            tally.num("row: model_lower_over_L as planned", row["model_lower_over_L"], c["model_lower_over_L"], 0.0, w,
                      "reported")
            tally.num("guard", row["guard"], g, 0.0, w)
            sr = row.get("read")
            tally.same("row: read", [float(x) for x in sr] if isinstance(sr, (list, tuple)) else sr,
                       None if read is None else list(read), w, "reported")
            tp, tr = row["pair"].split(">")
            names = [pool_name(key, tp), pool_name(key, tr)]
            need_pools.update(names)
            files = [conf["pools"].get(nm, {}).get("file") for nm in names]
            if None in files:
                tally.same("pools: file of both points of the pair", [nm for nm, f in zip(names, files) if f], names, w)
                continue
            paths = [Path(f) if Path(f).is_absolute() else ROOT / f for f in files]
            if not ev.size_ok(*paths):
                tally.same("pools: at least n instances", False, True, w)
                continue
            rng_rec = vals.get(c["ks"], {}).get(row["pair"], {}).get(c["col"])
            dl = edl.get(c["ks"], {}).get(tr, {}).get(ls)
            mine = {"points": {}}
            for pt in POINTS:
                p = row["points"][pt]
                a = terms.a_of(pt)
                i = terms.idx(a)
                wp = f"{w} @{pt}"
                n_points += 1
                tally.num("drift factor of the point", p["a"], a, TOL_Q, wp)
                # 1. terms at the point
                er, es = terms.e_rep(i, ls), terms.e_sl(a, d_v, node, ls)
                ed = float(dl[i]) if dl is not None else math.nan
                tally.num("e_rep' at the point", p["e_rep"], er, TOL_TERM, wp)
                tally.num("e_DL at the point", p["e_DL"], ed, TOL_TERM, wp)
                tally.num("e_SL at the point", p["e_SL"], es, TOL_TERM, wp)
                tally.num("staleness part of e_rep'", p.get("e_stale_in_e_rep"), terms.e_stale(i, ls), TOL_TERM, wp,
                          "reported")
                # 3. e_sys from the pools
                st = ev.counts(c["ks"], paths[0], paths[1], read, a)
                enc_m = {t: enc_rms(st[t], top) for t in TYPES}
                e_sys = e_sys_of(enc_m)
                extra = {}
                if read is not None and node == "supply" and rel_dev(p["e_sys"], e_sys) > TOL_SYS:
                    alt = ev.counts(c["ks"], paths[0], paths[1], read, a, True)
                    extra["rel_dev_second_reading_of_the_sinh_read"] = rel_dev(
                        p["e_sys"], e_sys_of({t: enc_rms(alt[t], top) for t in TYPES}))
                if read is not None and node == "supply":
                    sinh_supply[0] += 1
                    sinh_supply[1] += not extra
                tally.num("e_sys", p["e_sys"], e_sys, TOL_SYS, wp, **extra)
                for t in TYPES:
                    tally.num("rms over the encoded levels per branch type", p["enc"][t], enc_m[t], TOL_SYS,
                              f"{wp} {t}")
                # 4. pool budget value
                add2 = er * er + ed * ed + es * es
                b_sys = math.sqrt((e_sys / g) ** 2 + add2)
                tally.num("budget_sys_over_L at the point", p["budget_sys_over_L"], b_sys / L, TOL_SYS, wp)
                if abs(b_sys / L - 1.0) < 1e-6:
                    knife.append(wp)
                # model value of the pair at the point, and the tolerance flag
                e_mod = fin(rng_rec[STORED_AT[pt]]) if rng_rec is not None else math.nan
                tally.num("e_model at the point", p["e_model"], e_mod, TOL_TERM, wp)
                tally.num("budget_model_over_L at the point", p.get("budget_model_over_L"),
                          math.sqrt((e_mod / g) ** 2 + add2) / L, TOL_TERM, wp, "reported")
                tally.num("model_over_sys", p.get("model_over_sys"), e_mod / e_sys if e_sys else math.nan, TOL_SYS, wp,
                          "reported")
                diff = abs(e_sys - e_mod)
                wt_rows.append((wp, k, ck, p.get("model_within_tolerance"),
                                bool(diff <= max(tol_m["rel"] * e_mod, tol_m["abs_lsb"])),
                                bool(diff <= max(tol_m["rel"] * e_sys, tol_m["abs_lsb"]))))
                mine["points"][pt] = {"a": a, "e_sys": e_sys, "enc": enc_m, "e_rep": er, "e_DL": ed, "e_SL": es,
                                      "budget_sys_over_L": b_sys / L, "e_model": e_mod, "counts": st}
            bl = {pt: mine["points"][pt]["budget_sys_over_L"] for pt in POINTS}
            bp = max(POINTS, key=lambda pt: bl[pt])
            if row["binding_point"] in bl and bl[row["binding_point"]] >= bl[bp] * (1.0 - TIE):
                bp = row["binding_point"]
            exceeds = any(v > 1.0 for v in bl.values())
            forced = bool(row.get("forced"))
            tally.same("binding_point", row["binding_point"], bp, w)
            tally.num("budget_sys_over_L of the condition", row["budget_sys_over_L"], bl[bp], TOL_SYS, w)
            if forced:
                tally.same("forced row: smoke run, round 0, first condition, stored as exceeding",
                           [smoke, k, plan["conditions"].index(c), row["exceeds"]], [True, 0, 0, True], w)
            else:
                tally.same("exceeds", row["exceeds"], exceeds, w)
            mine.update(binding_point=bp, budget_sys_over_L=bl[bp], exceeds=exceeds, forced=forced,
                        pair=c["_binding"]["pair"], pair_value_over_L=c["_binding"]["value"] / L,
                        next_pair=c["_binding"]["second"])
            mine_rows[(k, ck)] = mine
            # a condition of an earlier round is carried over, not evaluated again
            if ck in first_seen:
                k0, row0 = first_seen[ck]
                tally.same("row: flag from_earlier_round", bool(row.get("from_earlier_round")), True, w, "reported")
                changed = sorted(x for x in set(row) | set(row0)
                                 if x not in ("from_earlier_round", "slots") and row.get(x) != row0.get(x))
                tally.same("row: carried over unchanged (entries that differ)", changed, [],
                           f"{w} (first in round {k0})", "reported")
            else:
                first_seen[ck] = (k, row)
                tally.same("row: flag from_earlier_round", bool(row.get("from_earlier_round")), False, w, "reported")
            # reported: tails at the binding point, formula side of the loop, presence of the bootstrap interval
            stb = mine["points"][bp]["counts"]
            t_a = {t: tails_of(stb[t], top, False) for t in TYPES}
            t_b = {t: tails_of(stb[t], top, True) for t in TYPES}
            tally.same("tails at the binding point", row.get("tails_at_binding"),
                       t_b if row.get("tails_at_binding") == t_b else t_a, w, "reported")
            lp = row.get("loop")
            if lp:
                pb = mine["points"][bp]
                i = terms.idx(pb["a"])
                add_s5f = math.sqrt(pb["e_rep"] ** 2 + pb["e_DL"] ** 2 + pb["e_SL"] ** 2)
                add_uni = math.sqrt(terms.e_rep_uniform(i, ls) ** 2 + pb["e_DL"] ** 2 + pb["e_SL"] ** 2)
                f_s5f, f_uni = math.hypot(pb["e_sys"], add_s5f), math.hypot(pb["e_sys"], add_uni)
                for nm, sv, mv, tol in (("loop: q of S1 at the binding point", lp.get("q"), terms.q_s5f[i], TOL_Q),
                                        ("loop: r", lp.get("r_stale"), r, 0.0),
                                        ("loop: cell error", lp.get("cell_lsb"), pb["e_sys"], TOL_SYS),
                                        ("loop: added terms, plan", lp.get("added_formula_s5f_lsb"), add_s5f, TOL_TERM),
                                        ("loop: added terms, uniform drift", lp.get("added_formula_uniform_lsb"),
                                         add_uni, TOL_TERM),
                                        ("loop: formula, plan", lp.get("formula_s5f_lsb"), f_s5f, TOL_SYS),
                                        ("loop: formula, uniform drift", lp.get("formula_uniform_lsb"), f_uni,
                                         TOL_SYS),
                                        ("loop: total over formula, plan", lp.get("loop_over_formula_s5f"),
                                         lp["total_lsb"] / f_s5f, TOL_SYS),
                                        ("loop: total over formula, uniform drift",
                                         lp.get("loop_over_formula_uniform"), lp["total_lsb"] / f_uni, TOL_SYS)):
                    tally.num(nm, sv, mv, tol, w, "reported")
                mine["loop_total_within_formula"] = bool(lp["total_lsb"] <= f_s5f)
            tally.same("bootstrap interval present where B_sys is within 5 % of L",
                       "boot95_budget_over_L" in row, bool(abs(bl[bp] - 1.0) <= cfg["bootstrap"]["within"]), w,
                       "reported")
        # pools of the round
        tally.same("plan: pools of every pair", sorted(plan["pools"]), sorted(need_pools), f"round {k}", "reported")
        tally.same("confirm: pools of the plan", sorted(conf["pools"]), sorted(plan["pools"]), f"round {k}", "reported")
        for nm, pv in conf["pools"].items():
            path = Path(pv["file"]) if Path(pv["file"]).is_absolute() else ROOT / pv["file"]
            if str(path) not in pool_records:
                rec = load(path.with_suffix(".json"))
                nom, r1 = rec["nominal"], rec["R1q"]
                dv = [abs(nom[t] - nom[f"model_{t}"]) for t in TYPES]
                have = ev.pools(str(path), N.DESIGN)
                pool_records[str(path)] = {
                    "pass": bool(r1.get("pass") is True and max(dv) <= R1Q_TOL_V and max(r1[t] for t in TYPES)
                                 <= R1Q_TOL_V),
                    "dev_v": max(dv), "sha_ok": sha256_file(path) == rec["sha256"],
                    "file_nominal_ok": all(abs(float(have[t].v_sp[0]) - nom[t]) <= 1e-12 for t in TYPES),
                    "name": pool_name(("", "", 0.0) + tuple(rec["hw"]), rec["tag"]), "n": int(rec["n"])}
            pr_ = pool_records[str(path)]
            w = f"round {k} pool {nm}"
            tally.same("R2i: pool record has R1q pass (1e-6 V)", pr_["pass"], True, w)
            tally.same("R2i: flag of the pool in the confirm record", pv.get("pass"), pr_["pass"], w)
            tally.same("pool file: sha256 of its record", pr_["sha_ok"], True, w)
            tally.same("pool file: nominal switching points of its record", pr_["file_nominal_ok"], True, w)
            tally.same("pool file: name, hardware and tag", [path.stem, pr_["name"]], [nm, nm], w, "reported")
            tally.same("pool file: n instances of the plan", pr_["n"], n_inst, w, "reported")

    # ------------------------------------------------------------------------------------------- 4. rounds and state
    done = [k for k, c in enumerate(confirms) if c is not None]
    exceeding = {}
    for k in done:
        rows_k = [(cond_key(c), mine_rows.get((k, cond_key(c)))) for c in plans[k]["conditions"]]
        rows_k = [(ck, m) for ck, m in rows_k if m is not None]
        forced = [list(ck) for ck, m in rows_k if m["forced"]]
        exceeding[k] = forced if forced else [list(ck) for ck, m in rows_k if m["exceeds"]]
        stored = [list(x) for x in confirms[k]["exceeding"]]
        tally.same("exceeding list of the round", sorted(stored), sorted(exceeding[k]), f"round {k}")
        tally.same("exceeding list of the round: order of the conditions", stored, exceeding[k], f"round {k}",
                   "reported")
    last = done[-1] if done else None
    followed = [k for k in done if k < int(state.get("round", 0))]
    union = [x for k in followed for x in exceeding[k]]
    union_all = [x for k in done for x in exceeding[k]]
    excl = [list(x) for x in state.get("excluded", [])]
    tally.same("state.json: excluded is the union of the exceeding lists of the rounds followed up", sorted(excl),
               sorted(union), "state.json")
    tally.same("state.json: excluded has no duplicate", len(excl), len({tuple(x) for x in excl}), "state.json")
    tally.same("state.json: order of excluded", excl, union, "state.json", "reported")
    for k in followed:
        later = {cond_key(c) for kk in range(k + 1, len(plans)) for c in plans[kk]["conditions"]}
        later |= {cond_key(x) for kk in range(k + 1, len(plans)) if confirms[kk] is not None
                  for x in confirms[kk]["rows"]}
        tally.same("no excluded condition among the conditions of a later round",
                   [x for x in exceeding[k] if tuple(x) in later], [], f"round {k}")
    for x in excl:
        listed = [k for k in done if x in [list(y) for y in confirms[k]["exceeding"]]]
        back = [kk for kk in range((listed[0] + 1) if listed else 0, len(plans))
                if tuple(x) in {cond_key(c) for c in plans[kk]["conditions"]}]
        tally.same("no entry of state.json 'excluded' among the conditions after its round", back, [],
                   " ".join(map(str, x)))
    if state.get("status") == "confirmed" and last is not None:
        tally.same("status confirmed: no condition of the last round exceeds",
                   [list(ck) for (k, ck), m in mine_rows.items() if k == last and (m["exceeds"] or m["forced"])], [],
                   f"round {last}")
        tally.same("status confirmed: the last round is the round of the state", state.get("round"), last,
                   "state.json")
    hist = [{"round": k, "conditions": len(confirms[k]["rows"]), "exceeding": len(exceeding[k])} for k in done]
    tally.same("state.json: history", state.get("history"), hist, "state.json", "reported")
    # the conditions of the selected round are the chosen records of <sel>/selections.json
    k_sel = state.get("selected_round")
    if isinstance(k_sel, int) and 0 <= k_sel < len(plans):
        want = {}
        for x in load(sel / "selections.json")["selections"]:
            for role in ("U", "M"):
                for slot, rec in x.get(role, {}).items():
                    if isinstance(rec, dict) and "ks" in rec:
                        want.setdefault((x["scenario"], rec["ks"], col_of_group(x["group"]), rec.get("L_lsb")),
                                        []).append(f"{x['group']} {role} {slot}")
        have = {cond_key(c): c["slots"] for c in plans[k_sel]["conditions"]}
        tally.same("conditions of the selected round are the chosen records of selections.json",
                   sorted([list(a), sorted(b)] for a, b in have.items()),
                   sorted([list(a), sorted(b)] for a, b in want.items()), f"round {k_sel}")

    # ------------------------------------------------------------------------------------------- 5. flags and labels
    bad_m = sum(1 for x in wt_rows if x[3] != x[4])
    bad_s = sum(1 for x in wt_rows if x[3] != x[5])
    use = 5 if bad_m and not bad_s else 4
    for x in wt_rows:
        tally.same("model_within_tolerance", x[3], x[use], x[0])
    differ = sum(1 for x in wt_rows if x[4] != x[5])
    note("model tolerance", "the protocol gives max(15 %, 0.02 LSB) without naming the value the 15 % refer to; "
         "this check was specified with 15 % of e_model, the earlier validations (S4n within) take the pool value. "
         f"Stored flags differ from the reading 'of e_model' at {bad_m} and from 'of e_sys' at {bad_s} of "
         f"{len(wt_rows)} points; the two readings differ at {differ} points. Compared under "
         f"'{'of e_sys' if use == 5 else 'of e_model'}'.", bool(differ))

    r1 = load(run / "r1i.json") if (run / "r1i.json").exists() else {}
    r1_ok = bool(r1.get("pass") is True and r1.get("selections_equal") is True
                 and all(len(v) == 2 and v[0] == v[1] for v in r1.get("counters", {}).values()))
    tally.same("R1i: r1i.json passes with equal selections and counters", r1_ok, True, "r1i.json")
    r2_ok = bool(pool_records) and all(v["pass"] for v in pool_records.values())
    labels_mine = {}
    if decision is not None:
        gate = decision.get("gate", {})
        tally.same("decision: gate R1i", gate.get("R1i"), r1, "decision.json")
        tally.same("decision: gate R2i", [gate.get("R2i", {}).get("pass"), gate.get("R2i", {}).get("failed")],
                   [r2_ok, []], "decision.json")
        tally.same("decision: gate status", gate.get("status"), state.get("status"), "decision.json")
        n_pool_rounds = sum(len(confirms[k]["pools"]) for k in done)
        sp = gate.get("R2i", {}).get("pools")
        tally.same("decision: number of pools of R2i", sp, sp if sp in (n_pool_rounds, len(pool_records)) else
                   n_pool_rounds, "decision.json", "reported")
        if n_pool_rounds != len(pool_records):
            note("R2i pool count", f"decision.json counts {sp} pools; the confirm records name {len(pool_records)} "
                 f"distinct pool files and {n_pool_rounds} entries summed over the rounds.", False)
        r3 = gate.get("R3i", {})
        r3_rows = [x.get("r3i_max_dev_lsb") for k in done for x in confirms[k]["rows"] if "r3i_max_dev_lsb" in x]
        if r3_rows:
            tally.num("decision: R3i largest deviation is that of the rows", r3.get("max_dev_lsb"), max(r3_rows), 0.0,
                      "decision.json", "reported")
            tally.same("decision: R3i passes within 1e-9 LSB", r3.get("pass"), bool(max(r3_rows) <= 1e-9),
                       "decision.json", "reported")
        gate_ok = bool(r1_ok and r2_ok and r3.get("pass") is True and state.get("status") == "confirmed")
        # labels: three ways of counting the conditions of several rounds
        flags = {(x[1], x[2], x[0]): x[use] for x in wt_rows}
        sets = {"rows of every round": list(mine_rows),
                "distinct conditions": [(k, ck) for ck, (k, _) in first_seen.items() if (k, ck) in mine_rows],
                "last round": [kc for kc in mine_rows if kc[0] == last]}
        cand = {}
        for name, members in sets.items():
            ms = set(members)
            q1 = [v for (k, ck, _), v in flags.items() if (k, ck) in ms]
            q3 = [mine_rows[kc]["loop_total_within_formula"] for kc in members
                  if "loop_total_within_formula" in mine_rows[kc]]
            cand[name] = {"Q1i": f"MODEL_HOLDS_AT_SELECTED_CELLS_{sum(q1)}/{len(q1)}",
                          "Q3i": f"BUDGET_FORMULA_NOT_BELOW_LOOP_{sum(q3)}/{len(q3)}"}
        lastm = [m for (k, ck), m in mine_rows.items() if k == last]
        q2 = (f"SELECTED_CELLS_MEET_BUDGET_IN_POOLS_{sum(not m['exceeds'] for m in lastm)}/{len(lastm)} after "
              f"{last} follow-up rounds ({len(excl)} exclusions)")
        stored_l = decision.get("labels") or decision.get("labels_if_gate_passed") or {}
        match = [nm for nm, v in cand.items() if all(stored_l.get(q) == v[q] for q in ("Q1i", "Q3i"))]
        used = match[0] if match else "rows of every round"
        labels_mine = {"Q1i": cand[used]["Q1i"], "Q2i": q2, "Q3i": cand[used]["Q3i"]}
        for q in ("Q1i", "Q2i", "Q3i"):
            tally.same("label", stored_l.get(q), labels_mine[q], q)
        tally.same("labels are written only if R1i-R3i pass and no record exceeds", bool(decision.get("labels")),
                   gate_ok, "decision.json")
        if decision.get("labels") and decision.get("labels_if_gate_passed"):
            tally.same("labels equal labels_if_gate_passed", decision["labels"], decision["labels_if_gate_passed"],
                       "decision.json", "reported")
        note("label counts over several rounds", "Q1i and Q3i: the protocol counts 'all evaluated conditions'. "
             + "; ".join(f"{nm}: {v['Q1i'].rsplit('_', 1)[1]} and {v['Q3i'].rsplit('_', 1)[1]}"
                         for nm, v in cand.items())
             + f". The stored labels are reproduced by: {match if match else 'none of these'}. A condition carried "
             "over from an earlier round is counted once per round in the first way of counting.",
             len({json.dumps(v, sort_keys=True) for v in cand.values()}) > 1)
        rep = decision.get("reported", {})
        mos = [m["points"][pt]["e_model"] / m["points"][pt]["e_sys"] for m in mine_rows.values() for pt in POINTS]
        if mos and "model_over_sys_range" in rep:
            for sv, mv in zip(rep["model_over_sys_range"], (min(mos), max(mos))):
                tally.num("decision: range of model / e_sys", sv, mv, TOL_SYS, "decision.json", "reported")
        if "budget_sys_over_L_last_round" in rep:
            mv = sorted(m["budget_sys_over_L"] for m in lastm)
            tally.same("decision: number of budget values of the last round", len(rep["budget_sys_over_L_last_round"]),
                       len(mv), "decision.json", "reported")
            for sv, x in zip(sorted(rep["budget_sys_over_L_last_round"]), mv):
                tally.num("decision: budget values of the last round", sv, x, TOL_SYS, "decision.json", "reported")
        tally.same("decision: excluded", rep.get("excluded"), state.get("excluded"), "decision.json", "reported")
        tally.same("decision: history", rep.get("history"), state.get("history"), "decision.json", "reported")

    # ------------------------------------------------------------------------------------------- notes
    n_nl_supply = sum(1 for ck in first_seen if read_of_col(ck[2])[2] is not None and ck[1].split("|")[1] == "supply")
    n_nl_remap = sum(1 for ck in first_seen if read_of_col(ck[2])[2] is not None and ck[1].split("|")[1] != "supply")
    note("sinh read at the supply node", "no earlier pool evaluation exists for it (S4r had the input remap only). "
         "Our reading: verify and clipping as at the input remap (chord conductance at D against g_max), read current "
         "a A s(D/a - dR) at V_SL = V_sp,nom(R) + D/a, which is the rho of the S4q law (development test on two "
         "supply-node cells of the smoke pools, read (0.6, -0.5), a(1d) and a(1y): the stored S4q model value is "
         "0.98-0.99 of the pool value under this reading). Where it does not reproduce a "
         "stored e_sys, the mismatch record also gives the deviation of a second reading (the conductance "
         f"a A s(D - dR)/(D - dR) applied at D/a - dR). Conditions of this kind in the run: {n_nl_supply}; drift "
         f"points: {sinh_supply[0]}, of which {sinh_supply[1]} reproduce the stored e_sys.",
         None if n_nl_supply == 0 else True)
    note("sinh read at the input remap", "as S4r_posthoc_sinh (verify at D - dP, clipping on the chord conductance at "
         f"D, read current a A s(D - dR)). Conditions of this kind in the run: {n_nl_remap}.", False)
    note("range values held by several runs", "the first of S4v, S4w, S5e, S5f, <sel> is used; largest relative "
         f"difference between two sources of the same pair, any column: {dup_dev:.3g}"
         + (f" at {dup_at}" if dup_at else ""), bool(dup_dev > TOL_TERM))
    seconds = [m["next_pair"][1] / (m["pair_value_over_L"] * ck[3]) for (k, ck), m in mine_rows.items()
               if m.get("next_pair") and m["pair_value_over_L"] > 0]
    note("binding pair", "the 'five stored drift factors' are read as the stored maximum at its own drift factor (a "
         "grid point) and the four named points; the pair is the one with the largest value, the stored pair is "
         f"accepted if it ties within {TIE:g}. Closest second pair: "
         + (f"{max(seconds):.6f} of the binding value" if seconds else "none"),
         bool(seconds and max(seconds) > 1.0 - 1e-6))
    note("e_DL", "taken from <sel>/edl.json as stored (read tag, level set, grid index of the drift factor); not "
         "recomputed from the device model here (S5f R6f checked the law on a sample).", None)
    note("exceeding and excluded lists", "a round lists every condition that exceeds; in the smoke run the round with "
         "the forced condition lists only that condition. state.json 'excluded' is compared with the union over the "
         "rounds before the current one (the rounds that were followed up); a run that stops at max_rounds keeps the "
         f"exceeding conditions of its last round out of 'excluded'. Union over all rounds on disk: {len(union_all)} "
         f"conditions, over the rounds followed up: {len(union)}.", len(union_all) != len(union))
    n_ext = sum(int(m["points"][m["binding_point"]]["counts"][t]["n_extreme"].sum()) for m in mine_rows.values()
                for t in TYPES)
    note("tails at the binding point", "shares of the instance-levels that are neither clipped nor beyond 15 LSB, over "
         "the encoded levels; n is their number. A stored record that counts the errors beyond 15 LSB in n and in the "
         f"shares is accepted too. Errors beyond 15 LSB at the binding points of this run: {n_ext}.", bool(n_ext))
    note("decision", "point estimates, B_sys > L strictly at any of the four points. Points with |B_sys/L - 1| < 1e-6: "
         + (", ".join(knife) if knife else "none"), bool(knife))
    note("drift points and binding point", "a = 1 and the named factors a(1d), a(30d), a(1y) of terms.json (checked "
         "against the E4 times); the binding point is the drift point with the largest B_sys, which need not be the "
         "point where the model binds.", False)
    note("not covered", "the selections themselves (that the chosen records are those of the S5f rule with the terms "
         "of this plan and the exclusions) are not recomputed; of them this check verifies only that the conditions of "
         "the selected round are the chosen records of <sel>/selections.json and that every chosen record has its "
         "lower bound within L. The loop totals and the bootstrap intervals are taken as stored.", None)
    if smoke:
        note("smoke run", "the forced condition is accepted as stored (exceeds = true whatever its budget value); "
             "pools of 100 instances; linear reads and e15 columns only, so the sinh read and the e14 columns are not "
             "exercised by this run.", None)
    if not complete:
        note("run not complete", f"state {state.get('status')!r}, round {state.get('round')}, {len(plans)} plans, "
             f"{len(done)} confirm records, decision.json {'present' if decision is not None else 'missing'}.", True)

    anc = anchors((cfg4, e3b), terms.a["1y"], cfg["pool_sources"], args.anchors) if args.anchors > 0 else None

    # ------------------------------------------------------------------------------------------- result
    core_bad, rep_bad = tally.n("R4i", "mismatched"), tally.n("reported", "mismatched")
    ok = bool(core_bad == 0 and complete and n_points > 0)
    conditions = []
    for ck, (k, _) in first_seen.items():
        m = mine_rows.get((k, ck))
        if m is None:
            continue
        conditions.append({"first_round": k, "scenario": ck[0], "ks": ck[1], "col": ck[2], "L": ck[3],
                           "pair": m["pair"], "pair_lower_over_L": m["pair_value_over_L"],
                           "binding_point": m["binding_point"], "budget_sys_over_L": m["budget_sys_over_L"],
                           "exceeds": m["exceeds"], "forced": m["forced"],
                           "points": {pt: {q: v for q, v in p.items() if q != "counts"}
                                      for pt, p in m["points"].items()}})
    out = {
        "check": "R4i", "experiment": "S5i", "run": str(args.run), "smoke": smoke,
        "date_jst": now_jst().isoformat(timespec="seconds"),
        "pass": ok, "complete": complete, "reported_quantities_agree": rep_bad == 0,
        "counts": {"rounds": len(done), "conditions_distinct": len(first_seen), "rows": len(mine_rows),
                   "drift_points": n_points, "pool_files": len(pool_records), "pool_evaluations": ev.evaluations,
                   "instances": n_inst, "compared_R4i": tally.n("R4i", "compared"), "mismatched_R4i": core_bad,
                   "compared_reported": tally.n("reported", "compared"), "mismatched_reported": rep_bad},
        "tolerances": {"e_sys_and_budget_values": TOL_SYS, "terms": TOL_TERM, "replica_value": TOL_Q},
        "quantities": tally.q, "mismatches": tally.mismatches,
        "state": {"status": state.get("status"), "round": state.get("round"), "excluded": excl,
                  "exceeding_per_round": exceeding},
        "labels": labels_mine, "notes": notes, "readings": READINGS, "anchors": anc, "conditions": conditions,
        "S5i_poolsignoff_imported": "S5i_poolsignoff" in sys.modules,
        "seconds": round(time.time() - t_start, 1), "seconds_pool_evaluation": round(ev.seconds, 1),
    }
    out_path = Path(args.out) if args.out else run / "independent_check.json"
    write_json(out_path, N.s4.clean(out), indent=1)

    print(f"S5i independent check (R4i) of {args.run}{' (smoke)' if smoke else ''}")
    print(f"  rounds {len(done)}, distinct conditions {len(first_seen)}, rows {len(mine_rows)}, drift points "
          f"{n_points}, pool files {len(pool_records)}, {n_inst} instances, {ev.evaluations} pool evaluations")
    for grp in ("R4i", "reported"):
        print(f"  {grp}: {tally.n(grp, 'compared')} values compared, {tally.n(grp, 'mismatched')} differ")
        for name, e in tally.q.items():
            if e["group"] == grp:
                dev = "" if e["tolerance"] == "exact" else f", largest deviation {e['max_dev']:.3g}"
                print(f"    {'ok  ' if e['mismatched'] == 0 else 'DIFF'} {name}: {e['compared']}{dev}"
                      + (f", {e['mismatched']} differ" if e["mismatched"] else ""))
    for mm in tally.mismatches[:40]:
        print(f"  mismatch [{mm['group']}] {mm['quantity']} at {mm['where']}: stored {repr(mm['stored'])[:160]}, ours "
              f"{repr(mm['ours'])[:160]}")
    if len(tally.mismatches) > 40:
        print(f"  ... {len(tally.mismatches) - 40} more in {out_path.name}")
    for nt in notes:
        if nt["result_depends_on_reading"]:
            print(f"  note ({nt['topic']}): {nt['note']}")
    if anc is not None:
        print(f"  anchors: {anc['compared']} stored S4q / S4r values, largest deviation {anc['max_rel_dev']:.3g}: "
              f"{'ok' if anc['pass'] else 'DIFF'}")
    print(f"  reported quantities: {'all agree' if rep_bad == 0 else f'{rep_bad} differ (not part of R4i)'}")
    if last is not None:
        n_exc = sum(1 for (k, ck), m in mine_rows.items() if k == last and m["exceeds"])
        print(f"  state of the run: {state.get('status')}, round {state.get('round')}, {len(excl)} excluded; in the "
              f"last round {n_exc} of {len(confirms[last]['rows'])} conditions exceed (our values)")
    if not complete:
        print("  the run is not complete: R4i cannot pass yet")
    print(f"R4i: {'PASS' if ok else 'FAIL'} ({out['seconds']} s; written {out_path})")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
