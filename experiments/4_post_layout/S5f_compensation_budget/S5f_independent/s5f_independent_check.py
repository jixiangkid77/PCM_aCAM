"""S5f check R6f (a): independent check of the S5f compensation terms, budget bounds, search decisions, array choices
and labels.

Written from experiments/S5f_protocol.md and experiments/S5f_config.json, the S1 protocol, plan and formulas
(experiments/S1_budget.py), the S5e protocol, plan and code and the S5e independent check, without reading
experiments/S5f_reselect.py or experiments/S5f_terms.py and without importing them.

    OMP_NUM_THREADS=1 python3 experiments/S5f_independent/s5f_independent_check.py --run results/S5f_<stamp>
        [--edl-sample 24] [--mc-points t0,grid25] [--no-mc]

Writes <run>/independent_check.json and prints a summary.

Everything is read from stored records, except three light recomputations:
  - the data-line DAC term of a sample of edl.json entries (S4j read model; short ngspice DC sweeps of the
    pull-down and divider curves, as S1 does; no transient simulation);
  - the S1 R3f terms at tt27 (same model);
  - optionally the S1 replica Monte Carlo at a few grid points (S1 replica_stats with the time of the grid point).

Inputs (read only):
  - terms.json, edl.json, budget.json, range.json, selections.json, decision.json, cells.json, delay.json,
    s5a/results.jsonl of the run;
  - S1 run (replica.json, tt_selection.json), S1 config;
  - S4q spaces, plan, energies and Monte Carlo records (S4q_noniso.Store), energies of S4t, S4u, S4v, S4w, S5e and
    the run; Monte Carlo records of S4t, S4u, S5e and the run;
  - S4v-format range values of S4v, S4w, S5e and the run;
  - layouts of S4s, S4x, S5e and the run; S5a, S5e and run delay records (S5a format); S5e and run delay.json
    (amendment 3, not evaluable cells);
  - E6 overhead.csv (datasets) and the S5e decision.json (comparison block).
"""

from __future__ import annotations

import argparse
import copy
import csv
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as LIB  # noqa: E402

REL_TOL = 1e-9            # stored numbers against recomputed numbers
TERM_TOL = 1e-12          # terms recomputed from the same stored inputs (e_rep, t(a), grid)
EDL_TOL = 1e-9            # data-line term recomputed from the read model (task statement)
BOUND_TOL = 1e-12         # R4f
VALS_TOL = 1e-12          # R4f: recomputed S4v-format values against stored ones
AREA_TOL = 1e-12
DELAY_QTY = ("settle_max_s", "t_search_s", "e_search_j")
NU = 0.049                # S4v drift factor a(t) = ((t + t0) / t0)^-0.049
N_STEPS = 50              # S4v grid: 50 equal steps between 1 and a(1y), plus a(1y), a(1d), a(30d)
FS_V = 1.8                # S1 full scale of the supply-line DAC
H_X = 1e-3                # S1 central difference of the input map
FF_UM2 = 20.0192          # sky130_fd_sc_hd__dfxtp_1 (E6)
P8 = 2 ** 8 * 8 * FF_UM2  # 8-bit table (S5f), 40999.3216 um^2
P10 = 2 ** 8 * 10 * FF_UM2  # 10-bit table (S5e), 51249.152 um^2
STORED_POINTS = ("max", "1", "1y", "1d", "30d")

INTERPRETATION = {
    "grid": "the S4v grid: 1 - k (1 - a(1y)) / 50 for k = 0..49, a(1y), a(1d), a(30d) (sorted, descending, duplicates "
            "removed), a(t) = ((t + t0) / t0)^-0.049 with t0 and the named times of the E4 config; equal to terms.json "
            "'grid' and to the 'a' records of the range files",
    "time": "t(a) = t0 (a^(-1/0.049) - 1); t = 0 at a = 1; the named times at a(1y), a(1d), a(30d)",
    "e_rep": "15 q(1024, t) sqrt(mean_l E[(G_l(t)/a_inf)^2]) / dg from the stored raw Monte Carlo of the grid point "
             "(per_N[N = 1024].q_rms_ainf_over_ahat_minus_1, m2_all_us2); levels 0..15 (e15 columns) or 0..14 (e14 "
             "columns); dg and g_lo from the E4 circuit (20 uS, 2.5 uS)",
    "e_sl": "supply node only: 15 gamma sqrt(mean_l (g_l / dg)^2), gamma = (1.8 / 1023) a / (2 D), at every a of the "
            "grid, g_l = g_lo + (l / 15) dg over the levels of the column",
    "e_dl": "15 Delta / sqrt(12) sqrt(mean_l M'(theta_l)^-2), Delta = (M(1) - M(0)) / 255; M(x) = V at the current "
            "f (g_lo + x dg) 1e-6 D on the nominal lower-divider curve of the read model (S4j model_at(R), "
            "lo_curves(w, l, k)[0], v_at); f = a at dac_remap, 1 at supply; central difference 1e-3; recomputed for a "
            "sample of edl.json entries (every grid point, both level sets); the stored edl.json values are used for "
            "the bounds",
    "column": "e(a) is the group's column (g['col']) of the S4v-format record of the pair; level set 16 for column "
              "names starting with 'e15', 15 for names starting with 'e14'",
    "budget_value": "B = max over the grid of sqrt((e(a)/g)^2 + e_rep(a)^2 + e_DL(a, R)^2 + e_SL(a)^2), g the node "
                    "guard (S4 cell_model guards), R the read tag of the pair; L = 1.10 r* (U) or r* (M)",
    "bounds": "from the stored S4v-format record [max, a_max, e(1), e(a1y), e(a1d), e(a30d)]: lower = max over the "
              "five stored points p of sqrt((e_p/g)^2 + e_add(a_p)^2) (e_add with e_DL from edl.json; without e_DL "
              "when edl.json lacks the read tag, which still gives a lower bound); upper = sqrt((max/g)^2 + max_a "
              "e_add(a)^2), only with e_DL",
    "pair_decision": "an exact value of budget.json decides the pair (B <= L passes); otherwise the bounds (lower > L "
                     "fails, upper <= L passes); otherwise the pair is undecidable. Range records are taken from S4v, "
                     "S4w, S5e and the run (first source in this order; conflicts reported)",
    "row_budget": "a row fails the budget condition if one pair of the scenario fails, passes if every pair passes, "
                  "else it is undecidable",
    "search": "the S5e rule and the S5e check (level-wise budget of 8 delay rejections, rows sorted by (model area, "
              "E', key)) with the range condition replaced by the budget condition: every row ahead of the outcome "
              "must fail a condition (energy cap, clipping, budget, delay, unbuildable, not evaluable); the chosen row "
              "must meet all; stored rejected lists are compared as in the S5e check",
    "sources": "energies: S4q (and reused), S4t, S4u, S4v, S4w, S5e, run; Monte Carlo: S4q (and reused), S4t, S4u, "
               "S5e, run; layouts: S4s, S4x, S5e, run (clean entries; the same hardware at the other node is used "
               "only if the key has no entry); delay metrics: S5a, S5e s5a, run s5a (first source); not evaluable: "
               "S5e and run delay.json entries with 'failed'",
    "chosen_budget_fields": "budget_over_L of a chosen row is compared with max over pairs of v_p / L, v_p = the exact B "
                            "of the pair if stored, else its upper bound; budget_pair is the pair of that maximum; "
                            "budget_exact whether that pair's value is exact; budget_all_exact whether every pair has "
                            "an exact value",
    "R4f": "every exact value of budget.json (every row, pair and column) whose pair has an S4v-format record from "
           "S4v, S4w or S5e: lower - 1e-12 <= B <= upper + 1e-12 (upper only where edl.json has the read tag); the "
           "run's own S4v-format records equal those of S4v, S4w, S5e where both exist (1e-12 relative, all six "
           "elements of every column). Reported separately: the same bounds from the run's own records, and the "
           "exact value against sqrt((e_p/g)^2 + e_add(a_p)^2) where a_B is a stored point of the run's own record",
    "array_cost": "cost = N A_layout + copies P at dac_remap, + 0 at supply; P = 40999.3216 um^2 (lut8) or 51249.152 "
                  "um^2 (lut10); U* = cheapest available U_n (found, clean layout, not 'not evaluable'), M* = cheapest "
                  "M_{U*,n} with a row; ties by node order (dac_remap, supply); r_eff = cost(M*)/cost(U*), r_cell = "
                  "A(M*)/A(U*); the 's5e' block equals the S5e decision.json choice of the same scenario, group, "
                  "dataset and bound; changed_vs_s5e is not defined by the protocol: it is accepted if it equals "
                  "'(U*, M*) differ from the S5e pair' for the lut10 choice (same table as S5e) or for the lut8 "
                  "choice; which reading matches is reported",
    "labels": "per scenario, bound, dataset (N = groups of the scenario): Q1f 'CO_DESIGN_EXISTS_n/N; DELAY_SAFE_s/d' "
              "(n = lut8 choices with an M*, s = those whose M* meets the recomputed delay condition against U*, d = n "
              "as in S5e; d = N, the protocol's literal '/24', is also accepted); Q2f 'CELL_ADVANTAGE_c/N' (lut8 r_cell "
              "<= 0.80); Q3f 'ARRAY_ADVANTAGE_a8/N (provisional; 10-bit table a10/N; S5e a5/N)' (r_eff <= 0.80 with "
              "lut8, lut10 and the S5e choices)",
    "tolerances": "stored numbers 1e-9 relative; terms 1e-12; e_DL 1e-9; R4f 1e-12",
}


# --------------------------------------------------------------------------------------------- helpers
def jload(p: Path):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def rel_dev(a, b) -> float:
    if a is None or b is None:
        return math.inf if (a is None) != (b is None) else 0.0
    a, b = float(a), float(b)
    if not (math.isfinite(a) and math.isfinite(b)):
        return 0.0 if (a == b or (math.isnan(a) and math.isnan(b))) else math.inf
    d = abs(a - b)
    s = max(abs(a), abs(b))
    return 0.0 if s == 0.0 else d / s


def nkey(ks: str) -> tuple:
    return LIB.parse_ks(ks)


def kstr(t: tuple) -> str:
    return LIB.ks_of(t)


def fnum(x) -> float:
    if x is None:
        return math.inf
    x = float(x)
    return x if math.isfinite(x) else math.inf


class Report:
    def __init__(self):
        self.failures = []
        self.notes = []
        self.max_dev = {}

    def fail(self, where: str, msg: str):
        self.failures.append(f"{where}: {msg}")

    def dev(self, label: str, a, b, where: str, tol: float = REL_TOL):
        d = rel_dev(a, b)
        self.max_dev[label] = max(self.max_dev.get(label, 0.0), d if math.isfinite(d) else 1e300)
        if d > tol:
            self.fail(where, f"{label}: recomputed {a} vs stored {b} (rel {d:.3g})")
        return d


# --------------------------------------------------------------------------------------------- terms
class Terms:
    """Grid, times and the compensation terms recomputed from the protocol formulas."""

    def __init__(self, cfg4: dict, s5f: dict):
        self.t0 = float(cfg4["pcm_model"]["t0"])
        tm = cfg4["times_inference_s"]
        self.t_named = {"1y": float(tm["1y"]), "1d": float(tm["1d"]), "30d": float(tm["30d"])}
        self.a_named = {k: float(((t + self.t0) / self.t0) ** (-NU)) for k, t in self.t_named.items()}
        a1y = self.a_named["1y"]
        g = [1.0 - k * (1.0 - a1y) / N_STEPS for k in range(N_STEPS)] + [a1y]
        self.grid = sorted(set(g + [self.a_named["1d"], self.a_named["30d"]]), reverse=True)
        self.ga = np.asarray(self.grid, float)
        self.g_lo = float(cfg4["circuit"]["g_lo_us"])
        self.dg = float(cfg4["circuit"]["g_hi_us"]) - self.g_lo
        self.theta = np.arange(16) / 15.0
        self.gl = self.g_lo + self.theta * self.dg
        st = s5f["rule"]["setting"]
        self.n_rep = int(st["replicas"])
        self.dl_grid, self.dl_bits = st["dl"][0], int(st["dl"][1])
        self.sl_bits = int(st["sl_bits"])
        self.e_rep = {}          # lv -> array over the grid (recomputed)
        self.e_sl_unit = {lv: 15.0 * (FS_V / (2 ** self.sl_bits - 1)) / 2.0
                          * float(np.sqrt(np.mean((self.gl[:lv] / self.dg) ** 2))) for lv in (15, 16)}

    def t_of(self, a: float) -> float:
        if a == 1.0:
            return 0.0
        for k, v in self.a_named.items():
            if a == v:
                return self.t_named[k]
        return self.t0 * (a ** (-1.0 / NU) - 1.0)

    def idx(self, a) -> int:
        if a is None:
            return -1
        j = int(np.argmin(np.abs(self.ga - float(a))))
        return j if abs(self.ga[j] - float(a)) <= 1e-12 else -1

    def e_rep_of(self, raw: dict, lv: int) -> float:
        q = next(x["q_rms_ainf_over_ahat_minus_1"] for x in raw["per_N"] if int(x["N"]) == self.n_rep)
        m2 = np.asarray(raw["m2_all_us2"], float)[:lv]
        return 15.0 * float(q) * float(np.sqrt(np.mean((np.sqrt(m2) / self.dg) ** 2)))

    def e_sl(self, a, d: float, lv: int):
        """Supply node: S1 law with gamma = (1.8 / 1023) a / (2 D)."""
        gamma = (FS_V / (2 ** self.sl_bits - 1)) * np.asarray(a, float) / (2.0 * d)
        return 15.0 * gamma * float(np.sqrt(np.mean((self.gl[:lv] / self.dg) ** 2)))

    def e_dl_curve(self, nom, node: str, d: float, a: float, g_lo: float, dg: float) -> dict:
        """S1 data-line law at one drift factor, both level sets (span-trimmed grid of the reference setting)."""
        f = a if node == "dac_remap" else 1.0

        def v(x):
            return nom.v_at(f * (g_lo + np.asarray(x, float) * dg) * 1e-6 * d)

        slope = (v(self.theta + H_X) - v(self.theta - H_X)) / (2 * H_X)
        span = float(v(1.0) - v(0.0))
        step = (FS_V if self.dl_grid == "full" else span) / (2 ** self.dl_bits - 1)
        out = {}
        for lv in (16, 15):
            s = slope[:lv]
            if not np.all(np.isfinite(s)) or np.any(s <= 0) or not math.isfinite(step):
                out[lv] = math.inf
            else:
                out[lv] = 15.0 * step / math.sqrt(12.0) * float(np.sqrt(np.mean((1.0 / s) ** 2)))
        return out


_MODELS = {}


def model_at(tag: str):
    if tag not in _MODELS:
        cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = LIB.load_all()
        _MODELS[tag] = LIB.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, tag)
    return _MODELS[tag]


def check_terms(run: Path, T: Terms, cfg_s1: dict, rep: Report, mc_points: list) -> dict:
    out = {"grid_points": len(T.grid)}
    tj = jload(run / "terms.json")
    where = "terms"
    # grid and named drift factors
    g_st = tj.get("grid", [])
    if len(g_st) != len(T.grid):
        rep.fail(where, f"grid has {len(g_st)} points, recomputed {len(T.grid)}")
    else:
        for a, b in zip(T.grid, g_st):
            rep.dev("grid_a", a, b, where, TERM_TOL)
    for k in ("1y", "1d", "30d"):
        rep.dev("a_named", T.a_named[k], tj.get("a", {}).get(k), f"{where} a({k})", TERM_TOL)
    rep.dev("g_lo", T.g_lo, tj.get("g_lo"), where, TERM_TOL)
    rep.dev("dg", T.dg, tj.get("dg"), where, TERM_TOL)
    st = tj.get("setting", {})
    if (int(st.get("replicas", -1)), list(st.get("dl", [])), int(st.get("sl_bits", -1))) != \
            (T.n_rep, [T.dl_grid, T.dl_bits], T.sl_bits):
        rep.fail(where, f"setting {st} differs from the config")
    # replica entries: a, t(a), raw
    reps = tj.get("replica", [])
    out["replica_entries"] = len(reps)
    if len(reps) != len(T.grid):
        rep.fail(where, f"{len(reps)} replica entries for {len(T.grid)} grid points")
    n_t = 0
    for i, a in enumerate(T.grid):
        if i >= len(reps):
            break
        r = reps[i]
        rep.dev("replica_a", a, r.get("a"), f"{where} replica[{i}]", TERM_TOL)
        rep.dev("t_of_a", T.t_of(a), r.get("t_s"), f"{where} replica[{i}] a={a}", TERM_TOL)
        n_t += 1
        exp_key = ("t0" if a == 1.0 else next((k for k, v in T.a_named.items() if a == v), None))
        if exp_key is not None and r.get("time_key") != exp_key:
            rep.fail(f"{where} replica[{i}]", f"time_key {r.get('time_key')} for a named point ({exp_key})")
    out["times_compared"] = n_t
    # R2f: the 1 y raw entry equals the S1 replica.json
    s1rep = jload(ROOT / cfg_s1["reuse"]["s1_run"] / "replica.json")
    i1y = T.idx(T.a_named["1y"])
    raw1y = reps[i1y]["raw"] if 0 <= i1y < len(reps) else None
    out["R2f"] = bool(raw1y == s1rep)
    if not out["R2f"]:
        rep.fail("R2f", "the 1 y raw replica entry differs from results/S1_20261129_2215/replica.json")
    # e_rep at every grid point, both level sets
    n = 0
    er = tj.get("e_rep", [])
    for lv in (16, 15):
        T.e_rep[lv] = np.array([T.e_rep_of(reps[i]["raw"], lv) for i in range(min(len(reps), len(T.grid)))])
    for i, a in enumerate(T.grid):
        if i >= len(er):
            rep.fail(where, f"e_rep missing at grid point {i}")
            continue
        rep.dev("e_rep_a", a, er[i].get("a"), f"{where} e_rep[{i}]", TERM_TOL)
        for lv in (16, 15):
            rep.dev("e_rep", T.e_rep[lv][i], er[i].get(f"l{lv}"), f"{where} e_rep[{i}] l{lv}", TERM_TOL)
            n += 1
    out["e_rep_compared"] = n
    out["e_rep_l16_range"] = [float(T.e_rep[16].min()), float(T.e_rep[16].max())]
    # the grid is in descending a, that is ascending t (corrected 2026-12-10: the first version reversed the order
    # here and so reported the opposite direction; informational field, no effect on pass)
    out["e_rep_nondecreasing_in_t"] = {f"l{lv}": bool(np.all(np.diff(T.e_rep[lv]) >= 0)) for lv in (16, 15)}
    # optional: the S1 replica Monte Carlo rerun at a few grid points (same settings and seed)
    out["mc_rerun"] = []
    if mc_points:
        import S1_budget as S1  # noqa: E402  (S1 code: replica_stats)
        cfg4 = LIB.load_all()[2]
        keys = [r.get("time_key") for r in reps]
        for name in mc_points:
            if name not in keys:
                rep.notes.append(f"mc rerun: no grid point named {name}")
                continue
            i = keys.index(name)
            c4 = copy.deepcopy(cfg4)
            c4["times_inference_s"]["_r6f"] = float(reps[i]["t_s"])
            mc = dict(cfg_s1["replica_mc"], time="_r6f")
            t1 = time.time()
            raw = S1.replica_stats(c4, mc, lambda *a_, **k_: None)
            same = (json.loads(json.dumps(raw)) == reps[i]["raw"])
            dq = max(rel_dev(x["q_rms_ainf_over_ahat_minus_1"], y["q_rms_ainf_over_ahat_minus_1"])
                     for x, y in zip(raw["per_N"], reps[i]["raw"]["per_N"]))
            dm = max(rel_dev(x, y) for x, y in zip(raw["m2_all_us2"], reps[i]["raw"]["m2_all_us2"]))
            out["mc_rerun"].append({"point": name, "a": reps[i]["a"], "t_s": reps[i]["t_s"], "identical": same,
                                    "q_max_rel_dev": dq, "m2_max_rel_dev": dm,
                                    "seconds": round(time.time() - t1, 1)})
            rep.max_dev["mc_rerun"] = max(rep.max_dev.get("mc_rerun", 0.0), dq, dm)
            if not same:
                rep.fail(f"terms mc rerun {name}", f"raw replica Monte Carlo differs (q {dq:.3g}, m2 {dm:.3g})")
            print(f"  mc rerun {name}: identical {same} ({time.time() - t1:.0f} s)", flush=True)
    return out


def check_r3f(T: Terms, cfg_s1: dict, rep: Report) -> dict:
    """R3f recomputed independently: the S1 terms of the S1 tt selections (reference setting, tt27, a(1y), 16 lv)."""
    tt = jload(ROOT / cfg_s1["reuse"]["s1_run"] / "tt_selection.json")
    m = model_at(LIB.J.TT)
    i1y = T.idx(T.a_named["1y"])
    rows = []
    for x in tt["rows"]:
        if x["setting"] != "reference":
            continue
        for role in ("U", "M"):
            y = x.get(role)
            if not y:
                continue
            nom = m.lo_curves(y["div"][0], y["div"][1], y["k"])[0]
            dl = T.e_dl_curve(nom, y["node"], y["d_v"], T.a_named["1y"], m.g_lo, m.dg)[16]
            sl = float(T.e_sl(T.a_named["1y"], y["d_v"], 16)) if y["node"] == "supply" else 0.0
            for term, mine in (("e_rep", float(T.e_rep[16][i1y])), ("e_dl", dl), ("e_sl", sl)):
                d = rep.dev(f"R3f_{term}", mine, y[term], f"R3f {x['target_lsb']} {role} {term}")
                rows.append({"target": x["target_lsb"], "role": role, "term": term, "mine": mine, "s1": y[term],
                             "rel_dev": d})
    return {"compared": len(rows), "worst_rel_dev": max([r["rel_dev"] for r in rows] or [0.0]), "rows": rows}


def load_edl(run: Path) -> dict:
    p = run / "edl.json"
    out = {}
    if not p.exists():
        return out
    d = jload(p)
    for ks in list(d):
        ent = d.pop(ks)
        out[nkey(ks)] = {tg: {16: np.asarray(v["l16"], float), 15: np.asarray(v["l15"], float)}
                         for tg, v in ent.items()}
        out[nkey(ks)]["_ks"] = ks
    return out


def check_edl_sample(T: Terms, edl: dict, n_sample: int, rep: Report) -> dict:
    """Recompute e_DL for a deterministic sample of (row, read tag) entries at every grid point and both level sets."""
    keys = sorted(edl, key=lambda k: kstr(k))
    out = {"entries_in_edl": sum(len(v) - 1 for v in edl.values()), "rows_in_edl": len(keys), "sample": []}
    if not keys or n_sample <= 0:
        return out
    # spread over the sorted keys, both nodes and families; few distinct tags (model cost)
    by_cls = {}
    for k in keys:
        by_cls.setdefault((k[0], k[1]), []).append(k)
    picks = []
    order = sorted(by_cls)
    j = 0
    while len(picks) < n_sample and any(by_cls.values()):
        c = order[j % len(order)]
        lst = by_cls[c]
        if lst:
            k = lst.pop((len(lst) * 7919 + j) % len(lst) if len(lst) > 1 else 0)
            tags = sorted(t for t in edl[k] if t != "_ks")
            tg = tags[(len(picks) * 13) % len(tags)]
            picks.append((k, tg))
        j += 1
    t1 = time.time()
    worst = 0.0
    for k, tg in picks:
        fam, node, d, kk, inv, w, l = k
        m = model_at(tg)
        nom = m.lo_curves(w, l, kk)[0]
        vals = {16: [], 15: []}
        for a in T.grid:
            e = T.e_dl_curve(nom, node, d, a, m.g_lo, m.dg)
            vals[16].append(e[16])
            vals[15].append(e[15])
        dmax = 0.0
        for lv in (16, 15):
            st = edl[k][tg][lv]
            if len(st) != len(T.grid):
                rep.fail(f"edl {kstr(k)} {tg}", f"{len(st)} values for {len(T.grid)} grid points")
                continue
            for x, y in zip(vals[lv], st):
                dmax = max(dmax, rep.dev("e_dl", x, y, f"edl {kstr(k)} {tg} l{lv}", EDL_TOL))
        worst = max(worst, dmax)
        if node == "supply" and np.ptp(edl[k][tg][16]) != 0.0:
            rep.notes.append(f"edl {kstr(k)} {tg}: supply-node e_DL varies with a (f = 1 expected constant)")
        out["sample"].append({"ks": kstr(k), "tag": tg, "max_rel_dev": dmax})
    out["compared_entries"] = len(picks)
    out["compared_values"] = 2 * len(picks) * len(T.grid)
    out["worst_rel_dev"] = worst
    out["seconds"] = round(time.time() - t1, 1)
    return out


# --------------------------------------------------------------------------------------------- stored records
class Records:
    def __init__(self, run: Path, rep: Report):
        t0 = time.time()
        self.rep = rep
        self.run = run
        self.cfg5f = jload(ROOT / "experiments" / "S5f_config.json")
        self.cfg5 = jload(ROOT / "experiments" / "S5e_config.json")
        self.s5e_run = ROOT / self.cfg5f["reuse"]["s5e_run"]
        ru = self.cfg5["reuse"]
        cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = LIB.load_all()
        self.cfg, self.jcfg, self.cfg4 = cfg, jcfg, cfg4
        s4q = ROOT / ru["s4q_run"]
        self.plan = jload(s4q / "plan.json")
        self.tags25 = LIB.J.all_tags(jcfg)
        self.guard = jload(ROOT / cfg["reuse"]["s4_config"])["cell_model"]["guards"]
        print("loading S4q spaces ...", flush=True)
        self.sp = LIB.Spaces(s4q, self.plan, LIB.J.nl_grid(jcfg))
        print(f"  {self.sp.n} rows ({time.time() - t0:.0f} s)", flush=True)
        self.store = LIB.Store(cfg, s4q, self.tags25)
        self.e2_conflicts = list(self.store.e2_conflicts)
        self.e2_source_counts = {"S4q": len(self.store.e2)}
        for name, p in (("S4t", ROOT / ru["s4t_run"]), ("S4u", ROOT / ru["s4u_run"]), ("S4v", ROOT / ru["s4v_run"]),
                        ("S4w", ROOT / ru["s4w_run"]), ("S5e", self.s5e_run), ("run", run)):
            f = p / "energy.json"
            n = 0
            if f.exists():
                for ks, d in jload(f).items():
                    k = nkey(ks)
                    for tg, v in d.items():
                        if (k, tg) in self.store.e2:
                            if abs(self.store.e2[(k, tg)] - float(v)) > 1e-9:
                                self.e2_conflicts.append(f"{ks} {tg} {name}")
                        else:
                            self.store.e2[(k, tg)] = float(v)
                            n += 1
            self.e2_source_counts[name] = n
        n_mc = {}
        for name, p in (("S4t", ROOT / ru["s4t_run"]), ("S4u", ROOT / ru["s4u_run"]), ("S5e", self.s5e_run),
                        ("run", run)):
            f = p / "mc.json"
            rows = jload(f)["rows"] if f.exists() else []
            for x in rows:
                hw = x["hw"]
                hw = LIB.hw_of(hw) if len(hw) == 7 else LIB.hw_of(("_", "_") + tuple(hw))
                self.store.mc_new.append(dict(x, hw=list(hw)))
            n_mc[name] = len(rows)
        self.store.index()
        self.mc_counts = n_mc
        self.mc_duplicates_different = [d for d in self.store.duplicates if "different" in d]
        self.sel = LIB.Selector(cfg, self.plan, self.sp, self.store, self.tags25, self.guard, False)
        self.groups = {g["name"]: g for g in LIB.group_defs(cfg, jcfg)}
        # S4v-format range values: ext (S4v, S4w, S5e; first wins) and own (this run)
        print("loading range values ...", flush=True)
        self.rng_ext = {}
        self.rng_own = {}
        self.range_conflicts = []
        self.range_counts = {}
        self.range_a = {}
        for name, p in (("S4v", ROOT / ru["s4v_run"] / "range.json"), ("S4w", ROOT / ru["s4w_run"] / "range.json"),
                        ("S5e", self.s5e_run / "range.json"), ("run", run / "range.json")):
            n = 0
            if p.exists():
                d = jload(p)
                self.range_a[name] = d.get("a", {})
                vals = d["vals"]
                del d
                target = self.rng_own if name == "run" else self.rng_ext
                for ks in list(vals):
                    pairs = vals.pop(ks)
                    k = nkey(ks)
                    slot = target.setdefault(k, {})
                    for pk, cols in pairs.items():
                        if pk in slot:
                            old = slot[pk][0]
                            for c, v in cols.items():
                                if c in old and rel_dev(old[c][0], v[0]) > 1e-9:
                                    self.range_conflicts.append(f"{ks} {pk} {c} {slot[pk][1]} vs {name}")
                                    break
                            continue
                        slot[pk] = (cols, name)
                        n += 1
                del vals
            self.range_counts[name] = n
        # layouts
        self.layout = {}
        self.layout_hw = {}
        self.layout_unclean = {}
        self.layout_conflicts = []
        for name, p in (("S4s", ROOT / ru["s4s_run"] / "cells.json"), ("S4x", ROOT / ru["s4x_run"] / "cells.json"),
                        ("S5e", self.s5e_run / "cells.json"), ("run", run / "cells.json")):
            if not p.exists():
                continue
            for c in jload(p)["cells"]:
                k = nkey(c["cell"])
                if not c.get("clean"):
                    self.layout_unclean.setdefault(k, []).append((name, c.get("name")))
                    continue
                ent = (float(c["area_um2"]), name, c.get("name"))
                if k in self.layout:
                    if abs(self.layout[k][0] - ent[0]) > 1e-9:
                        self.layout_conflicts.append(f"{c['cell']}: {self.layout[k]} vs {ent}")
                    continue
                self.layout[k] = ent
                hw = LIB.hw_of(k)
                if hw in self.layout_hw and abs(self.layout_hw[hw][0] - ent[0]) > 1e-9:
                    self.layout_conflicts.append(f"hw {hw}: {self.layout_hw[hw]} vs {ent} (other node)")
                self.layout_hw.setdefault(hw, ent)
        self.layout_by_other_node = set()
        # delay metrics (S5a format records)
        self.s5a_cfg = jload(ROOT / ru["s5a_config"])
        self.vdd = {c["name"]: float(c["vdd"]) for c in self.s5a_cfg["conditions"]}
        self.points = [f"{c['name']}|{a}" for c in self.s5a_cfg["conditions"] for a in ("a1", "a1y")]
        self.metrics = {}
        self.metric_src = {}
        self.metric_issues = []
        for name, p in (("S5a", ROOT / ru["s5a_run"] / "results.jsonl"),
                        ("S5e", self.s5e_run / "s5a" / "results.jsonl"), ("run", run / "s5a" / "results.jsonl")):
            if p.exists():
                self._load_s5a(p, name)
        # amendment 3 (S5e): not evaluable cells
        self.failed = {}
        for name, dp in (("S5e", self.s5e_run / "delay.json"), ("run", run / "delay.json")):
            if dp.exists():
                for ks, ent in jload(dp).items():
                    if ent.get("failed"):
                        self.failed[nkey(ks)] = {"cell": ent.get("cell"), "source": name,
                                                 "metrics_empty": not ent.get("metrics")}
        print(f"records loaded ({time.time() - t0:.0f} s)", flush=True)

    def _load_s5a(self, path: Path, src: str):
        recs = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
        ml, seq, keys = {}, {}, {}
        for r in recs:
            if r.get("kind") == "ml":
                ml[(r["cell"], r["cond"])] = r
            elif r.get("kind") == "cell":
                keys[r["cell"]] = r["key"]
                lst = seq.setdefault((r["cell"], r["cond"], r["a_name"]), [])
                if r.get("amendment"):
                    lst.append(r)
                else:
                    lst[:] = [r]
        for (cell, cond, an), lst in seq.items():
            base = lst[0]
            rows = [dict(x) for x in base["rows"]]
            for am in lst[1:]:
                idx = {(int(x["level"]), float(x["x_prev"])): x for x in am["rows"]}
                for j, row in enumerate(rows):
                    for b in ("settle_lo_s", "settle_up_s"):
                        v = row[b]
                        if v is None or not math.isfinite(float(v)):
                            n = idx.get((int(row["level"]), float(row["x_prev"])))
                            if n is not None:
                                rows[j][b] = n[b]
            settled = all(r_[b] is not None and math.isfinite(float(r_[b])) for r_ in rows
                          for b in ("settle_lo_s", "settle_up_s"))
            k = nkey(keys[cell])
            m = ml.get((cell, cond))
            pt = f"{cond}|{an}"
            if m is None:
                self.metric_issues.append(f"{src} {cell} {cond}: no match-line record")
                continue
            s = max(max(float(r_["settle_lo_s"]), float(r_["settle_up_s"])) for r_ in rows) if settled else math.nan
            ts = float(m["t_s_s"])
            t = s + ts
            e_dl = sum(float(r_["e_dl_j"]) for r_ in rows) / len(rows)
            c_ml = float(m["c_ml_cell_f"])
            e = float(base["p_static_mean_w"]) * t + e_dl + c_ml * self.vdd[cond] ** 2
            slot = self.metrics.setdefault(k, {})
            if pt in slot and self.metric_src[k][0] != src:
                self.metric_issues.append(f"{kstr(k)} {pt}: records in {self.metric_src[k][0]} and {src}; first used")
                continue
            self.metric_src[k] = (src, cell)
            slot[pt] = {"settle_max_s": s, "t_s_s": ts, "t_search_s": t, "e_search_j": e, "c_ml_cell_f": c_ml,
                        "settled": settled}

    def layout_of(self, k: tuple):
        if k in self.layout:
            return "clean", self.layout[k]
        if k in self.layout_unclean:
            return "unclean", None
        hw = LIB.hw_of(k)
        if hw in self.layout_hw:
            self.layout_by_other_node.add(kstr(k))
            return "clean", self.layout_hw[hw]
        return "missing", None

    def available_baseline(self, ks: str) -> bool:
        k = nkey(ks)
        return self.layout_of(k)[0] == "clean" and k not in self.failed

    def rng(self, k: tuple, pk: str):
        """S4v-format record of a pair: ext first, then the run's own; (cols, source) or None."""
        x = self.rng_ext.get(k, {}).get(pk)
        if x is None:
            x = self.rng_own.get(k, {}).get(pk)
        return x


# --------------------------------------------------------------------------------------------- budget condition
class BudgetEval:
    def __init__(self, T: Terms, R: Records, edl: dict, budget: dict, rep: Report):
        self.T, self.R, self.edl, self.rep = T, R, edl, rep
        self.budget = {}
        for ks, pairs in budget.items():
            self.budget[nkey(ks)] = pairs
        self.cache = {}
        self.stats = {"pairs_exact": 0, "pairs_lower_fail": 0, "pairs_upper_pass": 0, "pairs_undecidable": 0,
                      "pairs_missing_record": 0, "near_boundary": 0}
        self.i_pts = {"1": T.idx(1.0), "1y": T.idx(T.a_named["1y"]), "1d": T.idx(T.a_named["1d"]),
                      "30d": T.idx(T.a_named["30d"])}

    @staticmethod
    def lv_of(col: str) -> int:
        if col.startswith("e15"):
            return 16
        if col.startswith("e14"):
            return 15
        raise ValueError(col)

    def e_add2(self, k: tuple, tr: str, lv: int, with_dl: bool = True):
        """e_add^2 over the grid; None if e_DL is required and missing."""
        ck = (k, tr, lv, with_dl)
        if ck in self.cache:
            return self.cache[ck]
        fam, node, d, kk, inv, w, l = k
        v = self.T.e_rep[lv] ** 2
        if node == "supply":
            v = v + self.T.e_sl(self.T.ga, d, lv) ** 2
        if with_dl:
            dl = self.edl.get(k, {}).get(tr)
            if dl is None:
                self.cache[ck] = None
                return None
            v = v + dl[lv] ** 2
        self.cache[ck] = v
        return v

    def bounds(self, k: tuple, tr: str, col: str, rec: list, g: float):
        """(lower, upper or None, lower used e_DL) from one S4v-format record."""
        lv = self.lv_of(col)
        ea = self.e_add2(k, tr, lv, True)
        has_dl = ea is not None
        if ea is None:
            ea = self.e_add2(k, tr, lv, False)
        pts = [(self.T.idx(rec[1]), fnum(rec[0]))]
        pts += [(self.i_pts[p], fnum(rec[j])) for j, p in ((2, "1"), (3, "1y"), (4, "1d"), (5, "30d"))]
        lo = -math.inf
        for i, e in pts:
            if i < 0:
                continue
            lo = max(lo, math.sqrt((e / g) ** 2 + float(ea[i])) if math.isfinite(e) else math.inf)
        up = None
        if has_dl:
            mx = fnum(rec[0])
            up = math.sqrt((mx / g) ** 2 + float(np.max(ea))) if math.isfinite(mx) else math.inf
        return lo, up, has_dl

    def pair(self, k: tuple, tp: str, tr: str, col: str, L: float, g: float) -> dict:
        pk = f"{tp}>{tr}"
        ex = self.budget.get(k, {}).get(pk, {}).get(col)
        rr = self.R.rng(k, pk)
        out = {"pair": pk}
        if rr is not None and col in rr[0]:
            lo, up, has_dl = self.bounds(k, tr, col, rr[0][col], g)
            out.update(lower=lo, upper=up, rec_src=rr[1], lower_with_dl=has_dl)
        if ex is not None:
            out.update(status="pass" if float(ex[0]) <= L else "fail", by="exact", B=float(ex[0]), a_B=ex[1])
            if abs(float(ex[0]) / L - 1.0) < 1e-12:
                self.stats["near_boundary"] += 1
        elif "lower" in out:
            if out["lower"] > L:
                out.update(status="fail", by="lower")
            elif out["upper"] is not None and out["upper"] <= L:
                out.update(status="pass", by="upper")
            else:
                out.update(status="undecidable", by="bounds")
            for x in (out["lower"], out["upper"]):
                if x is not None and math.isfinite(x) and abs(x / L - 1.0) < 1e-12:
                    self.stats["near_boundary"] += 1
        else:
            out.update(status="undecidable", by="no record")
        self.stats[{"exact": "pairs_exact", "lower": "pairs_lower_fail", "upper": "pairs_upper_pass",
                    "bounds": "pairs_undecidable", "no record": "pairs_missing_record"}[out["by"]]] += 1
        return out

    def row(self, k: tuple, scn: str, col: str, L: float, g: float) -> dict:
        res = [self.pair(k, tp, tr, col, L, g) for tp, tr in self.R.sel.ent[scn][0]]
        sts = [r["status"] for r in res]
        st = "fail" if "fail" in sts else ("undecidable" if "undecidable" in sts else "pass")
        info = {"status": st, "pairs": len(res), "by": {}}
        for r in res:
            info["by"][r["by"]] = info["by"].get(r["by"], 0) + 1
        if st == "fail":
            fails = [r for r in res if r["status"] == "fail"]
            f = next((r for r in fails if r["by"] == "exact"), fails[0])
            info["fail_pair"] = f["pair"]
            info["fail_by"] = f["by"]
            # does the failure hold without the stored e_DL (lower bound with e_rep and e_SL only)?
            if f["by"] == "exact":
                info["fail_without_edl"] = True
            else:
                info["fail_without_edl"] = False
                for r in fails:
                    rr = self.R.rng(k, r["pair"])
                    tr = r["pair"].split(">")[1]
                    lv = self.lv_of(col)
                    ea = self.e_add2(k, tr, lv, False)
                    v = rr[0][col]
                    pts = [(self.T.idx(v[1]), fnum(v[0]))] + \
                        [(self.i_pts[p], fnum(v[j])) for j, p in ((2, "1"), (3, "1y"), (4, "1d"), (5, "30d"))]
                    lo = max((math.sqrt((e / g) ** 2 + float(ea[i])) if math.isfinite(e) else math.inf)
                             for i, e in pts if i >= 0)
                    if lo > L:
                        info["fail_without_edl"] = True
                        break
        if st == "undecidable":
            info["undecidable_pairs"] = [r["pair"] + ":" + r["by"] for r in res if r["status"] == "undecidable"][:5]
        # value per pair (exact B, else upper bound) for the reported fields of chosen rows
        best = None
        for r in res:
            v = r.get("B", r.get("upper"))
            if v is None:
                continue
            if best is None or v / L > best[0]:
                best = (v / L, r["pair"], "B" in r)
        if best and st == "pass":
            info.update(budget_over_L=best[0], budget_pair=best[1], budget_exact=best[2],
                        budget_all_exact=all("B" in r for r in res))
        info["_res"] = res
        return info


# --------------------------------------------------------------------------------------------- conditions
class Checker:
    def __init__(self, R: Records, BE: BudgetEval, rep: Report):
        self.R, self.BE, self.rep = R, BE, rep
        self.sp, self.sel = R.sp, R.sel
        self.cut = R.cfg["clipping_signoff"]["cutoff"]
        self.node = np.array([k[1] for k in self.sp.key_t])
        self.e2cache = {}
        self.bcache = {}

    def e2(self, i: int, scn: str):
        ck = (i, scn)
        if ck not in self.e2cache:
            self.e2cache[ck] = self.sel.e2_wc(i, scn)
        return self.e2cache[ck]

    def pool(self, scn: str, g: dict, fam: str, factor: float, node: str):
        feas = self.sel.feasible(scn)
        em = self.sel.emax(scn, g["col"])
        cv, _ = self.sel.cvals(scn, g["enc"])
        cmax = np.max(cv, axis=0)
        lim = factor * g["target_lsb"] * self.sel.node_guard
        ok = feas & (self.sel.fam == fam) & (em <= lim) & (cmax <= self.cut[fam]) & (self.node == node)
        idx = list(np.nonzero(ok)[0])
        e2 = {i: self.e2(i, scn) for i in idx}
        idx.sort(key=lambda i: (self.sp.area[i], math.inf if e2[i] is None else e2[i], self.sp.keys[i]))
        return idx, em, cmax, lim

    def budget_cond(self, i: int, scn: str, g: dict, factor: float):
        k = self.sp.key_t[i]
        L = factor * g["target_lsb"]
        ck = (k, scn, g["col"], L)
        if ck not in self.bcache:
            self.bcache[ck] = self.BE.row(k, scn, g["col"], L, self.R.guard[k[1]])
        return self.bcache[ck]

    def range_info(self, i: int, scn: str, g: dict, lim: float):
        """S4v range value / limit (reported field), from every source."""
        k = self.sp.key_t[i]
        best, best_pair, best_a, missing = -math.inf, None, None, 0
        for tp, tr in self.sel.ent[scn][0]:
            ent = self.R.rng(k, f"{tp}>{tr}")
            if ent is None or g["col"] not in ent[0]:
                missing += 1
                continue
            v = ent[0][g["col"]]
            x = fnum(v[0])
            if x / lim > best:
                best, best_pair, best_a = x / lim, [tp, tr], (float(v[1]) if v[1] is not None else None)
        return {"range_over_limit": best if best_pair else None, "range_pair": best_pair, "range_a": best_a,
                "range_pairs_missing": missing}

    def delay_cond(self, k: tuple, u: tuple):
        lay, ent = self.R.layout_of(k)
        if lay == "unclean":
            return "fail", {"reason": "unbuildable", "failing": ["unbuildable"]}
        if k in self.R.failed:
            return "fail", {"reason": "not_evaluable", "failing": ["not_evaluable"]}
        mk, mu = self.R.metrics.get(k, {}), self.R.metrics.get(u, {})
        worst = {q: -math.inf for q in DELAY_QTY}
        failing, missing = [], 0
        for pt in self.R.points:
            a, b = mk.get(pt), mu.get(pt)
            if a is None or b is None or not a["settled"] or not b["settled"]:
                missing += 1
                continue
            for q in DELAY_QTY:
                r = a[q] / b[q]
                worst[q] = max(worst[q], r)
                if a[q] > b[q]:
                    failing.append(f"{q}@{pt}")
        info = {"reason": "delay", "worst": {q: (v if math.isfinite(v) else None) for q, v in worst.items()},
                "failing": failing, "points_missing": missing, "layout": lay}
        if failing:
            return "fail", info
        if missing or lay == "missing":
            return "undecidable", info
        return "pass", info

    def evaluate(self, i: int, scn: str, g: dict, factor: float, cap: float, u_key):
        lim = factor * g["target_lsb"] * self.R.guard[self.sp.key_t[i][1]]
        conds, info = {}, {}
        e2 = self.e2(i, scn)
        if e2 is None:
            conds["cap"] = "undecidable"
        else:
            conds["cap"] = "pass" if e2 <= cap else "fail"
        fam = str(self.sel.fam[i])
        st, _, used = self.sel.clip(i, scn, g["enc"], fam, False)
        conds["clipping"] = {"pass": "pass", "fail": "fail"}.get(st, "undecidable")
        info["mc"] = used
        b = self.budget_cond(i, scn, g, factor)
        conds["budget"] = b["status"]
        info["budget"] = b
        if u_key is not None:
            st, dinfo = self.delay_cond(self.sp.key_t[i], u_key)
            conds["delay"] = st
            info["delay"] = dinfo
        vals = list(conds.values())
        overall = "fail" if "fail" in vals else ("undecidable" if "undecidable" in vals else "meets")
        non_delay = [v for c, v in conds.items() if c != "delay"]
        delay_rejected = (u_key is not None and conds["delay"] == "fail" and all(v == "pass" for v in non_delay))
        return {"overall": overall, "conds": conds, "info": info, "e2": e2, "lim": lim, "L": factor * g["target_lsb"],
                "delay_rejected": delay_rejected}


# --------------------------------------------------------------------------------------------- searches
def walk_search(C: Checker, scn: str, g: dict, factor: float, cap: float, u_key, idx: list) -> dict:
    """Level-wise reading (B, used for the verdict) and row-by-row reading (A), as in the S5e check."""
    budget = C.R.cfg5f["rule"]["delay_budget_per_search"]
    use_budget = u_key is not None
    levels = []
    for j in idx:
        if levels and abs(C.sp.area[j] - C.sp.area[levels[-1][0]]) <= AREA_TOL:
            levels[-1].append(j)
        else:
            levels.append([j])
    ev = {}

    def E(j):
        if j not in ev:
            ev[j] = C.evaluate(j, scn, g, factor, cap, u_key)
        return ev[j]

    def e2key(j):
        e = E(j)["e2"]
        return (math.inf if e is None else e, C.sp.keys[j])

    B = {"status": "none", "row": None, "level": None, "uncertain": [], "required": [], "optional": [],
         "examined": [], "rejections": 0}
    cum = 0
    for L_, lev in enumerate(levels):
        meets = [j for j in lev if E(j)["overall"] == "meets"]
        und = [j for j in lev if E(j)["overall"] == "undecidable"]
        rej = [j for j in lev if E(j)["delay_rejected"]]
        if meets:
            best = min(meets, key=e2key)
            B.update(status="chosen", row=best, level=L_)
            B["uncertain"] += [j for j in und if e2key(j) < e2key(best)]
            B["required"] += [j for j in rej if e2key(j) < e2key(best)]
            B["optional"] += [j for j in rej if e2key(j) > e2key(best)]
            B["examined"] += [j for j in lev if j != best and e2key(j) < e2key(best)]
            B["rejections"] = cum + len([j for j in rej if e2key(j) < e2key(best)])
            break
        B["uncertain"] += und
        B["required"] += rej
        B["examined"] += lev
        cum += len(rej)
        B["rejections"] = cum
        if use_budget and cum >= budget:
            B.update(status="none_within_budget", level=L_)
            break
    A = {"status": "none", "row": None, "uncertain": [], "required": [], "examined": []}
    n = 0
    for j in idx:
        e = E(j)
        if e["overall"] == "meets":
            A.update(status="chosen", row=j)
            break
        A["examined"].append(j)
        if e["overall"] == "undecidable":
            A["uncertain"].append(j)
        if e["delay_rejected"]:
            n += 1
            A["required"].append(j)
            if use_budget and n >= budget:
                A["status"] = "none_within_budget"
                break
    return {"A": A, "B": B, "E": E, "levels": len(levels)}


def check_search(C: Checker, scn: str, g: dict, label: str, fam: str, node: str, cap: float, u_key, stored: dict,
                 rep: Report) -> dict:
    where = f"{scn}|{g['name']}|{label}"
    factor = 1.10 if fam == "U" else 1.0
    out = {"search": label, "scenario": scn, "group": g["name"]}
    status = stored.get("status") if "ks" not in stored else "chosen"
    out["stored_status"] = status
    if status in (None, "pending"):
        out["result"] = "pending (not checked)"
        return out
    if status not in ("chosen", "none", "none_within_budget"):
        rep.fail(where, f"unknown stored status {status}")
        out["result"] = "fail"
        return out
    idx, em, cmax, lim_arr = C.pool(scn, g, fam, factor, node)
    out["pool_size"] = len(idx)
    W = walk_search(C, scn, g, factor, cap, u_key, idx)
    A, B, E = W["A"], W["B"], W["E"]
    ks_of = (lambda j: None if j is None else C.sp.keys[j])
    out["outcome_B"] = {"status": B["status"], "ks": ks_of(B["row"]), "rejections": B["rejections"]}
    out["outcome_A"] = {"status": A["status"], "ks": ks_of(A["row"]), "rejections": len(A["required"])}
    same_outcome = (A["status"], A["row"]) == (B["status"], B["row"])
    out["outcome_same_under_both_readings"] = same_outcome
    stored_row = C.sp.index.get(nkey(stored["ks"])) if status == "chosen" else None
    if status == "chosen" and stored_row is None:
        rep.fail(where, f"chosen row {stored['ks']} not in the S4q space")
    mismatch = (status, stored_row) != (B["status"], B["row"])
    if mismatch:
        extra = " (it equals the outcome under the row-by-row reading)" if (status, stored_row) == \
            (A["status"], A["row"]) else ""
        rep.fail(where, f"stored outcome {status} {stored.get('ks', '')} vs recomputed {B['status']} "
                        f"{ks_of(B['row']) or ''}{extra}")
    counts = {"meets": 0, "proved_failing": 0, "undecidable": 0}
    by_reason, undecidable_rows, violations = {}, [], []
    budget_by = {}
    for j in B["examined"]:
        e = E(j)
        if e["overall"] == "meets":
            counts["meets"] += 1
            violations.append(C.sp.keys[j])
        elif e["overall"] == "fail":
            counts["proved_failing"] += 1
            first = next(c for c, v in e["conds"].items() if v == "fail")
            if first == "delay":
                first = f"delay:{e['info']['delay']['reason']}"
            if first == "budget":
                fb = e["info"]["budget"].get("fail_by")
                if fb == "lower":
                    fb += " (holds without e_DL)" if e["info"]["budget"].get("fail_without_edl") else \
                        " (needs the stored e_DL)"
                budget_by[fb] = budget_by.get(fb, 0) + 1
            by_reason[first] = by_reason.get(first, 0) + 1
        else:
            counts["undecidable"] += 1
            undecidable_rows.append({"ks": C.sp.keys[j], "conds": e["conds"],
                                     "budget": {k_: v for k_, v in e["info"]["budget"].items() if k_ != "_res"}})
    out["rows_examined"] = len(B["examined"])
    out["counts"] = counts
    out["proved_failing_by_first_condition"] = by_reason
    out["budget_failures_by"] = budget_by
    out["undecidable_rows"] = undecidable_rows
    if violations and status != "none_within_budget":
        rep.fail(where, f"rows ahead meeting all conditions: {violations[:5]}")
    if undecidable_rows:
        rep.fail(where, f"{len(undecidable_rows)} rows ahead cannot be decided from the stored records: "
                        f"{[x['ks'] for x in undecidable_rows[:5]]}")
    # the chosen row
    if status == "chosen" and stored_row is not None:
        i = stored_row
        k = nkey(stored["ks"])
        if i not in set(idx):
            rep.fail(where, f"chosen row {stored['ks']} not in the pool")
        ev = E(i)
        b = ev["info"]["budget"]
        out["chosen"] = {"ks": stored["ks"], "conds": ev["conds"],
                         "budget": {k_: v for k_, v in b.items() if k_ != "_res"}}
        if ev["conds"]["budget"] != "pass":
            rep.fail(where, f"chosen row does not pass the budget condition: {out['chosen']['budget']}")
        if ev["overall"] != "meets":
            rep.fail(where, f"chosen row does not meet all conditions: {ev['conds']}")
        if stored.get("status") == "unbuildable":
            # a baseline found by the search but without a clean layout, or not evaluable (S5e rule)
            lay = C.R.layout_of(k)[0]
            why = "not_evaluable" if k in C.R.failed else ("unbuildable" if lay == "unclean" else None)
            out["chosen"]["unbuildable"] = why
            if why is None:
                rep.fail(where, f"stored as unbuildable but the layout is {lay} and the cell is evaluable")
            elif stored.get("reason", "unbuildable") != why and not (why == "unbuildable" and "reason" not in stored):
                rep.fail(where, f"unbuildable reason {stored.get('reason')} vs recomputed {why}")

        def cmp(label, mine, field):
            if field in stored or stored.get("status") != "unbuildable":
                rep.dev(label, mine, stored.get(field), where)
        cmp("area", float(C.sp.area[i]), "area")
        cmp("e2_wc", ev["e2"], "e2_wc")
        cmp("limit_lsb", ev["lim"], "limit_lsb")
        cmp("L_lsb", ev["L"], "L_lsb")
        cmp("e_over_limit", float(em[i] / lim_arr[i]), "e_over_limit")
        cmp("clip_model_max", float(cmax[i]), "clip_model_max")
        if "budget_over_L" in stored:
            if "budget_over_L" in b:
                rep.dev("budget_over_L", b["budget_over_L"], stored["budget_over_L"], where)
                if stored.get("budget_pair") != b["budget_pair"]:
                    # equal values at two pairs: accept if the stored pair carries the same value
                    r_st = next((r for r in b["_res"] if r["pair"] == stored.get("budget_pair")), None)
                    v_st = None if r_st is None else r_st.get("B", r_st.get("upper"))
                    if v_st is None or rel_dev(v_st / ev["L"], b["budget_over_L"]) > REL_TOL:
                        rep.fail(where, f"budget_pair {stored.get('budget_pair')} vs recomputed {b['budget_pair']}")
                for f_ in ("budget_exact", "budget_all_exact"):
                    if f_ in stored and bool(stored[f_]) != bool(b[f_]):
                        rep.fail(where, f"{f_} {stored[f_]} vs recomputed {b[f_]}")
            else:
                rep.fail(where, "budget_over_L stored but not recomputable")
        ri = C.range_info(i, scn, g, ev["lim"])
        if "range_over_limit" in stored:
            if ri["range_pairs_missing"]:
                rep.notes.append(f"{where}: range_over_limit stored, {ri['range_pairs_missing']} pairs without an "
                                 f"S4v-format record (not compared)")
            else:
                rep.dev("range_over_limit", ri["range_over_limit"], stored.get("range_over_limit"), where)
                if stored.get("range_pair") != ri["range_pair"]:
                    sp_ = stored["range_pair"]
                    ent = C.R.rng(k, f"{sp_[0]}>{sp_[1]}")
                    if ent is None or rel_dev(fnum(ent[0][g["col"]][0]) / ev["lim"], ri["range_over_limit"]) > REL_TOL:
                        rep.fail(where, f"range_pair {sp_} vs recomputed {ri['range_pair']}")
                if "range_a" in stored:
                    rep.dev("range_a", ri["range_a"], stored.get("range_a"), where)
        smc = stored.get("mc", {})
        if ("mc" in stored or stored.get("status") != "unbuildable") and set(smc) != set(ev["info"]["mc"]):
            rep.fail(where, f"Monte Carlo points {sorted(smc)} vs recomputed {sorted(ev['info']['mc'])}")
        for tg, x in smc.items():
            y = ev["info"]["mc"].get(tg)
            if y:
                rep.dev("mc_model", y["model"], x.get("model"), where + " " + tg)
                rep.dev("mc_share", y["share"], x.get("share"), where + " " + tg)
                if y["result"] != x.get("result"):
                    rep.fail(where, f"Monte Carlo {tg}: {x.get('result')} vs recomputed {y['result']}")
        if u_key is not None:
            d = ev["info"]["delay"]
            sd = stored.get("delay", {})
            out["chosen"]["delay"] = d
            if sd.get("pass") is not True:
                rep.fail(where, "stored delay.pass is not true for the chosen row")
            for q in DELAY_QTY:
                rep.dev(f"delay_ratio_{q}", d["worst"][q], sd.get("worst", {}).get(q), where)
        for j in idx:
            if j != i and abs(C.sp.area[j] - C.sp.area[i]) <= AREA_TOL and E(j)["e2"] == ev["e2"] and \
                    E(j)["overall"] == "meets":
                rep.notes.append(f"{where}: row {C.sp.keys[j]} has the same area and E' as the chosen row and "
                                 f"also meets all conditions (tie)")
    # stored rejected lists
    srej = stored.get("rejected_before", stored.get("rejected"))
    out["delay_rejected_B_required"] = [ks_of(j) for j in B["required"]]
    out["delay_rejected_B_optional"] = [ks_of(j) for j in B["optional"]]
    out["delay_rejected_A"] = [ks_of(j) for j in A["required"]]
    if isinstance(srej, list):
        s_ent = {}
        for x in srej:
            ks = x.get("ks") if isinstance(x, dict) else x
            if ks:
                s_ent[kstr(nkey(ks))] = x if isinstance(x, dict) else {"ks": ks}
        S = set(s_ent)
        req = {kstr(nkey(ks_of(j))) for j in B["required"]}
        opt = {kstr(nkey(ks_of(j))) for j in B["optional"]}
        a_set = {kstr(nkey(ks_of(j))) for j in A["required"]}
        ok_b = req <= S <= (req | opt)
        ok_a = S == a_set
        out["stored_rejected"] = sorted(S)
        out["stored_rejected_matches"] = ("both readings" if ok_a and ok_b else "level-wise reading" if ok_b else
                                          "row-by-row reading" if ok_a else "neither reading")
        if not ok_b and not (ok_a and same_outcome):
            rep.fail(where, f"stored rejected rows {sorted(S)} vs recomputed (level-wise) required {sorted(req)}, "
                            f"optional {sorted(opt)}; row-by-row {sorted(a_set)}")
        elif not ok_b:
            rep.notes.append(f"{where}: stored rejected rows follow the row-by-row reading; the outcome is the same "
                             f"under both readings")
        for ks, x in s_ent.items():
            j = C.sp.index.get(nkey(ks))
            if j is None:
                rep.fail(where, f"rejected row {ks} not in the S4q space")
                continue
            e = E(j)
            if not e["delay_rejected"]:
                rep.fail(where, f"rejected row {ks} is not rejected by delay in the recomputation: {e['conds']}")
                continue
            d = e["info"]["delay"]
            if "reason" in x and x["reason"] != d["reason"]:
                rep.fail(where, f"rejected row {ks}: reason {x['reason']} vs recomputed {d['reason']}")
            if d["reason"] == "delay":
                for q in DELAY_QTY:
                    if q in x.get("worst", {}):
                        rep.dev(f"rejected_ratio_{q}", d["worst"][q], x["worst"][q], f"{where} {ks}")
                if "failing" in x:
                    mine = sorted({f.split("@")[0] for f in d["failing"]})
                    if sorted(set(x["failing"])) != mine:
                        rep.fail(where, f"rejected row {ks}: failing {x['failing']} vs recomputed {mine}")
    out["result"] = ("fail" if mismatch or (violations and status != "none_within_budget") or undecidable_rows
                     else "undecidable rows" if B["uncertain"] else "pass")
    if B["uncertain"]:
        rep.fail(where, f"{len(B['uncertain'])} undecidable rows could change the outcome")
    return out


# --------------------------------------------------------------------------------------------- R4f
def check_r4f(T: Terms, R: Records, BE: BudgetEval, rep: Report) -> dict:
    out = {"exact_values": 0, "with_ext_record": 0, "pairs_exact": 0, "pairs_exact_with_ext_record": 0,
           "ext_upper_compared": 0, "ext_upper_missing_dl": 0,
           "own_bounds_compared": 0, "own_point_equal": 0, "vals_compared": 0, "worst_lower_excess": -math.inf,
           "worst_upper_excess": -math.inf, "worst_own_lower_excess": -math.inf, "worst_own_upper_excess": -math.inf,
           "violations": []}
    for k, pairs in BE.budget.items():
        fam, node, *_ = k
        g = R.guard[node]
        for pk, cols in pairs.items():
            tp, tr = pk.split(">")
            ext = R.rng_ext.get(k, {}).get(pk)
            own = R.rng_own.get(k, {}).get(pk)
            out["pairs_exact"] += 1
            out["pairs_exact_with_ext_record"] += int(ext is not None)
            for col, v in cols.items():
                try:
                    BE.lv_of(col)
                except ValueError:
                    rep.notes.append(f"R4f: column {col} has no level set; skipped")
                    continue
                B = fnum(v[0])
                out["exact_values"] += 1
                i_b = T.idx(v[1])
                if i_b < 0:
                    rep.fail(f"R4f {kstr(k)} {pk} {col}", f"a at B {v[1]} is not a grid point")
                if ext is not None and col in ext[0]:
                    out["with_ext_record"] += 1
                    lo, up, has_dl = BE.bounds(k, tr, col, ext[0][col], g)
                    out["worst_lower_excess"] = max(out["worst_lower_excess"], (lo - B) / B)
                    if lo - BOUND_TOL > B:
                        out["violations"].append(f"{kstr(k)} {pk} {col}: lower {lo} > B {B} ({ext[1]})")
                    if up is not None:
                        out["ext_upper_compared"] += 1
                        out["worst_upper_excess"] = max(out["worst_upper_excess"], (B - up) / B)
                        if B > up + BOUND_TOL:
                            out["violations"].append(f"{kstr(k)} {pk} {col}: B {B} > upper {up} ({ext[1]})")
                    else:
                        out["ext_upper_missing_dl"] += 1
                if own is not None and col in own[0]:
                    rec = own[0][col]
                    lo, up, has_dl = BE.bounds(k, tr, col, rec, g)
                    out["own_bounds_compared"] += 1
                    out["worst_own_lower_excess"] = max(out["worst_own_lower_excess"], (lo - B) / B)
                    if lo - BOUND_TOL > B:
                        out["violations"].append(f"{kstr(k)} {pk} {col}: lower {lo} > B {B} (run's own record)")
                    if up is not None:
                        out["worst_own_upper_excess"] = max(out["worst_own_upper_excess"], (B - up) / B)
                        if B > up + BOUND_TOL:
                            out["violations"].append(f"{kstr(k)} {pk} {col}: B {B} > upper {up} (run's own record)")
                    # where a_B is a stored point of the own record, B equals the value at that point
                    if has_dl and i_b >= 0:
                        ea = BE.e_add2(k, tr, BE.lv_of(col), True)
                        cand = [(T.idx(rec[1]), fnum(rec[0]))] + \
                            [(BE.i_pts[p], fnum(rec[j])) for j, p in ((2, "1"), (3, "1y"), (4, "1d"), (5, "30d"))]
                        for i_p, e in cand:
                            if i_p == i_b and math.isfinite(e):
                                x = math.sqrt((e / g) ** 2 + float(ea[i_p]))
                                rep.dev("R4f_B_at_stored_point", x, B, f"R4f {kstr(k)} {pk} {col}", 1e-12)
                                out["own_point_equal"] += 1
                                break
        # R4f second part: the run's own records against ext records
        for pk, (cols, _) in R.rng_own.get(k, {}).items():
            ext = R.rng_ext.get(k, {}).get(pk)
            if ext is None:
                continue
            for col, v in cols.items():
                w = ext[0].get(col)
                if w is None:
                    continue
                for x, y in zip(v, w):
                    rep.dev("R4f_vals", x, y, f"R4f vals {kstr(k)} {pk} {col}", VALS_TOL)
                    out["vals_compared"] += 1
    for v in out["violations"]:
        rep.fail("R4f", v)
    out["violations"] = out["violations"][:50]
    for q in ("worst_lower_excess", "worst_upper_excess", "worst_own_lower_excess", "worst_own_upper_excess"):
        if not math.isfinite(out[q]):
            out[q] = None
    return out


# --------------------------------------------------------------------------------------------- delay records
def check_delay(R: Records, run: Path, rep: Report) -> dict:
    out = {"compared": 0, "keys": 0, "issues": list(R.metric_issues), "not_evaluable": []}
    p = run / "delay.json"
    stored = jload(p) if p.exists() else {}
    for ks, ent in stored.items():
        k = nkey(ks)
        out["keys"] += 1
        mine = R.metrics.get(k)
        if ent.get("failed"):
            pts = sorted(pt for pt, v in (mine or {}).items() if v["settled"])
            lay = R.layout_of(k)[0]
            out["not_evaluable"].append({"key": ks, "cell": ent.get("cell"), "layout": lay,
                                         "settled_points_in_records": pts})
            if ent.get("metrics"):
                rep.fail(f"delay {ks}", "not evaluable but metrics stored")
            if lay != "clean":
                rep.fail(f"delay {ks}", f"not evaluable cell without a clean layout ({lay})")
            if len(pts) == len(R.points):
                rep.fail(f"delay {ks}", "marked failed but the records give settled metrics at every point")
            continue
        if mine is None:
            rep.fail(f"delay {ks}", "no S5a-format records for this key")
            continue
        src = R.metric_src.get(k, ("?",))[0]
        for pt, m in ent.get("metrics", {}).items():
            x = mine.get(pt)
            if x is None:
                rep.fail(f"delay {ks}", f"point {pt} missing in records")
                continue
            for q in ("settle_max_s", "t_s_s", "t_search_s", "e_search_j", "c_ml_cell_f"):
                if q in m:
                    rep.dev(f"delay_{q}", x[q], m[q], f"delay {ks} {pt} ({src})")
                    out["compared"] += 1
            if "settled" in m and bool(m["settled"]) != bool(x["settled"]):
                rep.fail(f"delay {ks} {pt}", "settled flag differs")
        missing = [pt for pt in R.points if pt not in ent.get("metrics", {})]
        if missing:
            out["issues"].append(f"{ks}: delay.json lacks {missing}")
    return out


# --------------------------------------------------------------------------------------------- array choices
def check_arrays(C: Checker, R: Records, run: Path, sels: list, rep: Report) -> dict:
    out = {"choices_compared": 0, "blocks_compared": 0, "groups": [], "counts": {}, "labels_compared": 0,
           "changed_vs_s5e_reading": {}, "changed_vs_s5e_reading_differs": []}
    ds = []
    lut = []
    with open(ROOT / R.cfg5["reuse"]["e6_run"] / "overhead.csv", newline="") as f:
        for row in csv.DictReader(f):
            if row["dataset"]:
                ds.append({"dataset": row["dataset"], "cells": float(row["cells"]), "features": int(row["features"])})
            if row.get("lut_area_um2_ff"):
                lut.append(float(row["lut_area_um2_ff"]))
    if abs(max(lut) - P10) > 1e-6:
        rep.fail("arrays", f"larger E6 table {max(lut)} != {P10}")
    if abs(P8 - 40999.3216) > 1e-9 or abs(P10 - 51249.152) > 1e-9:
        rep.fail("arrays", "table areas")
    out["P8_um2"], out["P10_um2"] = P8, P10
    out["datasets"] = ds
    s5e = jload(R.s5e_run / "decision.json")
    s5e_ch = {(g["scenario"], g["group"], c["dataset"], c["bound"]): c for g in s5e["groups"] for c in g["choices"]}
    dec_p = run / "decision.json"
    dec = jload(dec_p) if dec_p.exists() else {}
    dec_groups = {(x["scenario"], x["group"]): x for x in dec.get("groups", [])}
    bounds = (("shared", lambda d: 1), ("per_feature_column", lambda d: d["features"]))
    nodes = list(R.cfg5f["nodes"])
    tally = {}
    for s in sels:
        scn, gname = s["scenario"], s["group"]
        where = f"arrays {scn}|{gname}"
        U = {}
        for n, x in (s.get("U") or {}).items():
            if isinstance(x, dict) and "ks" in x and x.get("status") != "unbuildable" and R.available_baseline(x["ks"]):
                U[n] = (x["ks"], R.layout_of(nkey(x["ks"]))[1][0])
        mine = {}
        for d in ds:
            for b, cp in bounds:
                res = {"dataset": d["dataset"], "bound": b}
                for tab, P in (("lut8", P8), ("lut10", P10)):
                    Pn = {"dac_remap": cp(d) * P, "supply": 0.0}
                    r_ = {}
                    cu = [(d["cells"] * U[n][1] + Pn[n], nodes.index(n), n) for n in U]
                    if not cu:
                        r_["status"] = "no_U"
                        res[tab] = r_
                        continue
                    cost_u, _, un = min(cu)
                    r_.update({"U": U[un][0], "U_node": un, "cost_U": cost_u})
                    cm = []
                    for n in nodes:
                        x = (s.get("M") or {}).get(f"{un}>{n}")
                        if isinstance(x, dict) and "ks" in x:
                            lay, ent = R.layout_of(nkey(x["ks"]))
                            if lay != "clean":
                                rep.fail(where, f"M {x['ks']} chosen without a clean layout")
                                continue
                            cm.append((d["cells"] * ent[0] + Pn[n], nodes.index(n), n, x["ks"], ent[0]))
                    if not cm:
                        r_["status"] = "no_M"
                    else:
                        cost_m, _, mn, mks, ma = min(cm)
                        dst, dinfo = C.delay_cond(nkey(mks), nkey(U[un][0]))
                        r_.update({"status": "chosen", "M": mks, "M_node": mn, "cost_M": cost_m,
                                   "r_eff": cost_m / cost_u, "r_cell": ma / U[un][1], "delay_pass": dst == "pass",
                                   "delay_worst": dinfo.get("worst")})
                    res[tab] = r_
                old = s5e_ch.get((scn, gname, d["dataset"], b))
                res["s5e"] = None if old is None else {q: old.get(q) for q in ("U", "M", "r_eff", "r_cell", "status")}
                if old is not None:
                    def pair_of(x):
                        return tuple(None if x.get(f_) is None else kstr(nkey(x[f_])) for f_ in ("U", "M"))
                    res["changed_vs_s5e_lut8"] = pair_of(old) != pair_of(res["lut8"])
                    res["changed_vs_s5e_lut10"] = pair_of(old) != pair_of(res["lut10"])
                mine[(d["dataset"], b)] = res
                t = tally.setdefault((scn, b, d["dataset"]), {"N": 0, "co": 0, "safe": 0, "cell": 0, "a8": 0, "a10": 0,
                                                              "a5": 0})
                t["N"] += 1
                c8 = res["lut8"]
                if c8.get("status") == "chosen":
                    t["co"] += 1
                    t["safe"] += int(c8["delay_pass"])
                    t["cell"] += int(c8["r_cell"] <= 0.80)
                    t["a8"] += int(c8["r_eff"] <= 0.80)
                if res["lut10"].get("status") == "chosen":
                    t["a10"] += int(res["lut10"]["r_eff"] <= 0.80)
                if old is not None and old.get("r_eff") is not None:
                    t["a5"] += int(old["r_eff"] <= 0.80)
        dg = dec_groups.get((scn, gname))
        if dg is None:
            out["groups"].append({"scenario": scn, "group": gname, "stored": False})
            continue
        for c in dg.get("choices", []):
            r = mine.get((c["dataset"], c["bound"]))
            w = f"{where} {c['dataset']} {c['bound']}"
            if r is None:
                rep.fail(w, "stored choice for an unknown dataset/bound")
                continue
            out["choices_compared"] += 1
            for tab in ("lut8", "lut10"):
                sc, rc = c.get(tab), r[tab]
                if sc is None:
                    rep.fail(w, f"{tab} block missing")
                    continue
                out["blocks_compared"] += 1
                if sc.get("status") != rc.get("status"):
                    rep.fail(w, f"{tab} status {sc.get('status')} vs recomputed {rc.get('status')}")
                    continue
                for f_ in ("U", "M"):
                    if sc.get(f_) is not None and rc.get(f_) is not None and nkey(sc[f_]) != nkey(rc[f_]):
                        rep.fail(w, f"{tab} {f_} {sc[f_]} vs recomputed {rc[f_]}")
                    elif (sc.get(f_) is None) != (rc.get(f_) is None):
                        rep.fail(w, f"{tab} {f_} {sc.get(f_)} vs recomputed {rc.get(f_)}")
                for f_ in ("U_node", "M_node"):
                    if sc.get(f_) != rc.get(f_):
                        rep.fail(w, f"{tab} {f_} {sc.get(f_)} vs recomputed {rc.get(f_)}")
                for f_ in ("cost_U", "cost_M", "r_eff", "r_cell"):
                    if f_ in sc or f_ in rc:
                        rep.dev(f"array_{f_}", rc.get(f_), sc.get(f_), f"{w} {tab}")
                if rc.get("status") == "chosen":
                    sd = sc.get("delay", {})
                    if bool(sd.get("pass")) != bool(rc["delay_pass"]):
                        rep.fail(w, f"{tab} delay pass {sd.get('pass')} vs recomputed {rc['delay_pass']}")
                    for q in DELAY_QTY:
                        if q in sd.get("worst", {}):
                            rep.dev(f"array_delay_{q}", rc["delay_worst"][q], sd["worst"][q], f"{w} {tab}")
            so, ro = c.get("s5e"), r.get("s5e")
            if (so is None) != (ro is None):
                rep.fail(w, f"s5e block {so} vs S5e decision {ro}")
            elif so is not None:
                for f_ in ("U", "M"):
                    if (so.get(f_) is None) != (ro.get(f_) is None) or \
                            (so.get(f_) is not None and nkey(so[f_]) != nkey(ro[f_])):
                        rep.fail(w, f"s5e {f_} {so.get(f_)} vs S5e decision {ro.get(f_)}")
                if so.get("status") != ro.get("status"):
                    rep.fail(w, f"s5e status {so.get('status')} vs S5e decision {ro.get('status')}")
                for f_ in ("r_eff", "r_cell"):
                    if f_ in so or ro.get(f_) is not None:
                        rep.dev(f"s5e_{f_}", ro.get(f_), so.get(f_), w)
            if "changed_vs_s5e" in c:
                st_ = bool(c["changed_vs_s5e"])
                m8, m10 = st_ == r.get("changed_vs_s5e_lut8"), st_ == r.get("changed_vs_s5e_lut10")
                key_ = "both" if m8 and m10 else "lut10 only" if m10 else "lut8 only" if m8 else "neither"
                out["changed_vs_s5e_reading"][key_] = out["changed_vs_s5e_reading"].get(key_, 0) + 1
                if key_ == "neither":
                    rep.fail(w, f"changed_vs_s5e {st_} vs recomputed lut8 {r.get('changed_vs_s5e_lut8')}, "
                                f"lut10 {r.get('changed_vs_s5e_lut10')}")
                elif key_ != "both":
                    out["changed_vs_s5e_reading_differs"].append(f"{scn}|{gname}|{c['dataset']}|{c['bound']}: stored "
                                                                  f"{st_} ({key_})")
        missing = set(mine) - {(c["dataset"], c["bound"]) for c in dg.get("choices", [])}
        if missing:
            rep.fail(where, f"choices not stored for {sorted(missing)}")
        out["groups"].append({"scenario": scn, "group": gname, "stored": True,
                              "choices": [{k_: v for k_, v in x.items()} for x in mine.values()]})
    # labels
    labels = dict(dec.get("labels_if_gate_passed", {}))
    if dec.get("labels"):
        if dec["labels"] != labels:
            rep.fail("labels", "labels and labels_if_gate_passed differ")
    seen = set()
    for (scn, b, dn), t in tally.items():
        key = f"{scn}|{b}|{dn}"
        q1 = f"CO_DESIGN_EXISTS_{t['co']}/{t['N']}; DELAY_SAFE_{t['safe']}/{t['co']}"
        q1_alt = f"CO_DESIGN_EXISTS_{t['co']}/{t['N']}; DELAY_SAFE_{t['safe']}/{t['N']}"
        q2 = f"CELL_ADVANTAGE_{t['cell']}/{t['N']}"
        q3 = (f"ARRAY_ADVANTAGE_{t['a8']}/{t['N']} (provisional; 10-bit table {t['a10']}/{t['N']}; "
              f"S5e {t['a5']}/{t['N']})")
        out["counts"][key] = {"Q1f": q1, "Q2f": q2, "Q3f": q3}
        for q, v, alt in (("Q1f", q1, q1_alt), ("Q2f", q2, None), ("Q3f", q3, None)):
            sk = f"{q}|{key}"
            seen.add(sk)
            if sk in labels:
                out["labels_compared"] += 1
                if labels[sk] != v:
                    if alt is not None and labels[sk] == alt:
                        rep.notes.append(f"labels: {sk} uses the denominator N for DELAY_SAFE")
                    else:
                        rep.fail("labels", f"{sk}: stored '{labels[sk]}' vs recomputed '{v}'")
            elif labels:
                rep.fail("labels", f"{sk} not stored")
    extra = sorted(set(labels) - seen)
    if extra:
        rep.fail("labels", f"stored labels not recomputed: {extra[:10]}")
    return out


# --------------------------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--edl-sample", type=int, default=24, help="(row, read tag) entries of edl.json recomputed")
    ap.add_argument("--mc-points", default="t0,grid25",
                    help="grid points (time keys) at which the S1 replica Monte Carlo is rerun; '' for none")
    ap.add_argument("--no-mc", action="store_true", help="skip the replica Monte Carlo rerun")
    args = ap.parse_args()
    run = Path(args.run)
    if not run.is_absolute():
        run = (Path.cwd() / run) if (Path.cwd() / run).exists() else ROOT / run
    t_start = time.time()
    rep = Report()
    sel_p = run / "selections.json"
    if not sel_p.exists():
        print(f"{sel_p} does not exist yet")
        return 2
    sj = jload(sel_p)
    cfg_s1 = jload(ROOT / "experiments" / "S1_config.json")
    cfg_s1["reuse"]["s1_run"] = jload(ROOT / "experiments" / "S5f_config.json")["reuse"]["s1_run"]
    R = Records(run, rep)
    T = Terms(R.cfg4, R.cfg5f)
    print("terms ...", flush=True)
    mc_points = [] if args.no_mc else [x for x in args.mc_points.split(",") if x]
    terms = check_terms(run, T, cfg_s1, rep, mc_points)
    # the grid of the range records
    for name, d in R.range_a.items():
        for combo, v in d.items():
            for k_ in ("1y", "1d", "30d"):
                if k_ in v:
                    rep.dev("range_a_named", T.a_named[k_], v[k_], f"range.json a {name} {combo} {k_}", TERM_TOL)
            if "n_grid" in v and int(v["n_grid"]) != len(T.grid):
                rep.fail(f"range.json a {name} {combo}", f"n_grid {v['n_grid']} != {len(T.grid)}")
    print("R3f ...", flush=True)
    r3f = check_r3f(T, cfg_s1, rep)
    print("e_DL sample ...", flush=True)
    edl = load_edl(run)
    edl_chk = check_edl_sample(T, edl, args.edl_sample, rep)
    print(f"  {edl_chk.get('compared_entries', 0)} entries, worst {edl_chk.get('worst_rel_dev')}"
          f" ({edl_chk.get('seconds')} s)", flush=True)
    bj = jload(run / "budget.json") if (run / "budget.json").exists() else {}
    BE = BudgetEval(T, R, edl, bj, rep)
    C = Checker(R, BE, rep)
    print("R4f ...", flush=True)
    r4f = check_r4f(T, R, BE, rep)
    # the run's own gate entries against the recomputation
    gate = (jload(run / "decision.json").get("gate", {}) if (run / "decision.json").exists() else {})
    gate_cmp = {}
    if gate:
        g2, g3, g4 = gate.get("R2f", {}), gate.get("R3f", {}), gate.get("R4f", {})
        gate_cmp = {"R2f": [g2.get("pass"), terms.get("R2f")],
                    "R3f_compared": [g3.get("compared"), r3f["compared"]],
                    "R4f_compared": [g4.get("compared"), r4f["pairs_exact_with_ext_record"],
                                     r4f["with_ext_record"]],
                    "R4f_pass": [g4.get("pass"), not r4f["violations"]]}
        if g2.get("pass") is not True or not terms.get("R2f"):
            rep.fail("gate R2f", f"stored {g2.get('pass')} vs recomputed {terms.get('R2f')}")
        if g3.get("pass") is not True:
            rep.fail("gate R3f", f"stored {g3.get('pass')}")
        if g3.get("compared") != r3f["compared"]:
            rep.notes.append(f"gate R3f compared {g3.get('compared')} vs {r3f['compared']} here")
        if g4.get("pass") is not True or r4f["violations"]:
            rep.fail("gate R4f", f"stored {g4.get('pass')}, violations here {len(r4f['violations'])}")
        if g4.get("compared") not in (r4f["pairs_exact_with_ext_record"], r4f["with_ext_record"]):
            rep.notes.append(f"gate R4f compared {g4.get('compared')} vs {r4f['pairs_exact_with_ext_record']} pairs "
                             f"({r4f['with_ext_record']} values) here")
    searches = []
    nodes = list(R.cfg5f["nodes"])
    for s in sj.get("selections", []):
        scn, gname = s["scenario"], s["group"]
        g = R.groups[gname]
        Us = s.get("U") or {}
        for n in nodes:
            x = Us.get(n)
            if x is None:
                searches.append({"search": f"U {n}", "scenario": scn, "group": gname, "result": "pending (absent)"})
                continue
            print(f"{scn} {gname} U {n} ...", flush=True)
            searches.append(check_search(C, scn, g, f"U {n}", "U", n, math.inf, None, x, rep))
        Ms = s.get("M") or {}
        for u in nodes:
            ux = Us.get(u)
            avail = (isinstance(ux, dict) and "ks" in ux and ux.get("status") != "unbuildable"
                     and R.available_baseline(ux["ks"]))
            if isinstance(ux, dict) and "ks" in ux and not avail:
                rep.notes.append(f"{scn}|{gname}: baseline U {u} {ux['ks']} not available (no clean layout or "
                                 f"not evaluable)")
            for n in nodes:
                lab = f"{u}>{n}"
                x = Ms.get(lab)
                if not avail:
                    if isinstance(x, dict) and ("ks" in x or x.get("status") in ("none", "none_within_budget")):
                        rep.fail(f"{scn}|{gname}|M {lab}", "co-design search stored for a baseline that is not "
                                                           "available")
                    continue
                if x is None:
                    searches.append({"search": f"M {lab}", "scenario": scn, "group": gname,
                                     "result": "pending (absent)"})
                    continue
                cap = C.e2(C.sp.index[nkey(ux["ks"])], scn)
                print(f"{scn} {gname} M {lab} ...", flush=True)
                searches.append(check_search(C, scn, g, f"M {lab}", "M", n, cap, nkey(ux["ks"]), x, rep))
    delay = check_delay(R, run, rep)
    arrays = check_arrays(C, R, run, sj.get("selections", []), rep)
    # work counters of selections.json against the stored records and the plan's budgets
    bud = R.cfg5f["smoke"] if run.name.endswith("_smoke") else R.cfg5f["budgets"]
    e_new = jload(run / "energy.json") if (run / "energy.json").exists() else {}
    mc_new = jload(run / "mc.json")["rows"] if (run / "mc.json").exists() else []
    cells_new = jload(run / "cells.json")["cells"] if (run / "cells.json").exists() else []
    delay_new = jload(run / "delay.json") if (run / "delay.json").exists() else {}
    work = {"n_exact_rows": [sj.get("n_exact_rows"), len(bj), bud["max_new_exact_rows"]],
            "n_edl_rows": [sj.get("n_edl_rows"), len(edl), None],
            "n_delay_new": [sj.get("n_delay_new"), len(delay_new), bud["max_new_delay_cells"]],
            "n_layouts_new": [sj.get("n_layouts_new"), len(cells_new), None],
            "n_e2_rows_new": [sj.get("n_e2_rows_new"), len(e_new), bud["max_new_energy_rows"]],
            "mc_cellpoints_new": [None, len({(tuple(x["hw"]), x["pvt"]) for x in mc_new}),
                                  bud["max_new_mc_cellpoints"]]}
    for name, (st_, mine, cap_) in work.items():
        if st_ is not None and st_ != mine:
            rep.notes.append(f"work counter {name}: selections.json {st_}, records {mine}")
        if cap_ is not None and mine > cap_:
            rep.fail("budgets", f"{name} {mine} exceeds the plan budget {cap_}")
    checked = [x for x in searches if not str(x.get("result", "")).startswith("pending")]
    by_reason = {}
    budget_by = {}
    for x in checked:
        for k_, v in x.get("proved_failing_by_first_condition", {}).items():
            by_reason[k_] = by_reason.get(k_, 0) + v
        for k_, v in x.get("budget_failures_by", {}).items():
            budget_by[k_] = budget_by.get(k_, 0) + v
    st_counts = {}
    for x in checked:
        st_counts[x["stored_status"]] = st_counts.get(x["stored_status"], 0) + 1
    totals = {"searches": len(searches), "checked": len(checked), "pending": len(searches) - len(checked),
              "outcomes": st_counts,
              "rows_ahead": sum(x.get("rows_examined", 0) for x in checked),
              "rows_proved_failing": sum(x.get("counts", {}).get("proved_failing", 0) for x in checked),
              "rows_proved_failing_by_first_condition": by_reason,
              "budget_failures_ahead_decided_by": budget_by,
              "rows_undecidable": sum(x.get("counts", {}).get("undecidable", 0) for x in checked),
              "rows_meeting_all_ahead": sum(x.get("counts", {}).get("meets", 0) for x in checked),
              "chosen_rows_passing_budget": sum(1 for x in checked if x.get("chosen", {}).get("conds", {})
                                                .get("budget") == "pass"),
              "rows_delay_rejected": sum(len(x.get("delay_rejected_B_required", [])) for x in checked),
              "outcome_uncertain_searches": sum(1 for x in checked if x.get("result") == "undecidable rows"),
              "outcome_same_under_both_readings": sum(1 for x in checked
                                                      if x.get("outcome_same_under_both_readings")),
              "stored_rejected_lists_match": {},
              "budget_pairs_evaluated": len(C.bcache),
              "terms_compared": {"grid": len(T.grid), "times": terms.get("times_compared", 0),
                                 "e_rep": terms.get("e_rep_compared", 0), "R3f": r3f["compared"]},
              "edl_entries_compared": edl_chk.get("compared_entries", 0),
              "edl_values_compared": edl_chk.get("compared_values", 0),
              "r4f_exact_values": r4f["exact_values"], "r4f_with_ext_record": r4f["with_ext_record"],
              "array_choices_compared": arrays["choices_compared"], "array_blocks_compared": arrays["blocks_compared"],
              "labels_compared": arrays["labels_compared"]}
    for x in checked:
        m = x.get("stored_rejected_matches")
        if m:
            totals["stored_rejected_lists_match"][m] = totals["stored_rejected_lists_match"].get(m, 0) + 1
    if not checked:
        rep.notes.append(f"no search checked (selections.json status {sj.get('status')})")
    passed = (not rep.failures and totals["rows_undecidable"] == 0 and totals["outcome_uncertain_searches"] == 0
              and bool(checked))
    out = {"check": "S5f R6f (a)", "run": str(run), "pass": passed, "work_counters": work,
           "complete": totals["pending"] == 0 and sj.get("status") == "decided" and bool(checked),
           "run_status": sj.get("status"), "totals": totals, "failures": rep.failures, "notes": rep.notes,
           "max_rel_dev": rep.max_dev, "terms": terms, "R3f": r3f, "edl": edl_chk, "R4f": r4f, "gate": gate_cmp,
           "records": {"energy_rows_added": R.e2_source_counts, "energy_conflicts": R.e2_conflicts,
                       "mc_rows_added": R.mc_counts, "mc_duplicates_different": R.mc_duplicates_different,
                       "range_pairs": R.range_counts, "range_conflicts": R.range_conflicts[:50],
                       "n_range_conflicts": len(R.range_conflicts), "layout_conflicts": R.layout_conflicts,
                       "layouts_from_other_node": sorted(R.layout_by_other_node),
                       "not_evaluable": {kstr(k): v for k, v in R.failed.items()},
                       "budget_stats": BE.stats},
           "searches": searches, "delay": delay, "arrays": arrays,
           "interpretation": INTERPRETATION, "elapsed_s": round(time.time() - t_start, 1)}
    (run / "independent_check.json").write_text(json.dumps(out, indent=1, default=float, allow_nan=True) + "\n",
                                                 encoding="utf-8")
    print(f"\nS5f R6f (a) on {run.name}: {'PASS' if passed else 'FAIL'} (run status {sj.get('status')}, "
          f"complete {out['complete']})")
    print(f"  searches {totals['searches']} (checked {totals['checked']}, pending {totals['pending']}; "
          f"{totals['outcomes']}); rows ahead {totals['rows_ahead']}: proved failing {totals['rows_proved_failing']} "
          f"{by_reason} (budget by {budget_by}), undecidable {totals['rows_undecidable']}, meeting all "
          f"{totals['rows_meeting_all_ahead']}; chosen rows passing the budget {totals['chosen_rows_passing_budget']}")
    for x in searches:
        c = x.get("counts", {})
        print(f"  {x['scenario']} {x['group']} {x['search']}: {x.get('stored_status', '')} -> {x['result']}"
              + (f" (pool {x.get('pool_size')}, examined {x.get('rows_examined', '-')}, fail {c.get('proved_failing')}, "
                 f"undecidable {c.get('undecidable')}, by {x.get('proved_failing_by_first_condition')})" if c else ""))
    print(f"  terms: grid {len(T.grid)}, times {terms.get('times_compared')}, e_rep {terms.get('e_rep_compared')}, "
          f"R2f {terms.get('R2f')}, R3f {r3f['compared']} (worst {r3f['worst_rel_dev']:.2g}), mc rerun "
          f"{[(m['point'], m['identical']) for m in terms.get('mc_rerun', [])]}")
    print(f"  e_DL: {edl_chk.get('compared_entries')} entries ({edl_chk.get('compared_values')} values), worst "
          f"{edl_chk.get('worst_rel_dev')}")
    print(f"  R4f: {r4f['exact_values']} exact values, {r4f['with_ext_record']} with S4v/S4w/S5e records "
          f"({r4f['ext_upper_compared']} upper), own-record bounds {r4f['own_bounds_compared']}, B at a stored point "
          f"{r4f['own_point_equal']}, records compared {r4f['vals_compared']}; worst lower excess "
          f"{r4f['worst_lower_excess']}, worst upper excess {r4f['worst_upper_excess']}")
    print(f"  budget pair decisions: {BE.stats}")
    print(f"  delay: {delay['keys']} keys, {delay['compared']} values; arrays: {arrays['choices_compared']} choices "
          f"({arrays['blocks_compared']} blocks), {arrays['labels_compared']} labels; changed_vs_s5e readings "
          f"{arrays['changed_vs_s5e_reading']} {arrays['changed_vs_s5e_reading_differs']}")
    print(f"  gate: {gate_cmp}")
    print("  max rel dev: " + ", ".join(f"{k} {v:.2g}" for k, v in sorted(rep.max_dev.items())))
    for f_ in rep.failures[:40]:
        print("  FAIL", f_)
    for n_ in rep.notes[:20]:
        print("  note", n_)
    print(f"  elapsed {out['elapsed_s']} s")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
