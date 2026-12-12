"""S5n check R8n: independent check of the selections made under the S5i rule (S5i runs) and the S5n plan.

I started this script as a copy of the S5f independent check R6f (a)
(experiments/S5f_independent/s5f_independent_check.py) and extended it. From the stored records I check the
compensation terms with the update staleness of S5i amendment 2, the budget bounds, every search decision of the
selections (rows ahead failing, with their first failing condition and the exclusions of the run; chosen rows
passing; rejections), the array choices and the S5f labels.

I wrote it from:
  - the S5f independent check, whose formulas and readings come from the sources it names (S1 protocol, plan and
    code experiments/S1_budget.py, which I import for the optional Monte Carlo rerun; the S5e protocol, plan, code
    and independent check); of these I read the S5e protocol again for the order of the checks within an area level;
  - the S4q library experiments/S4q_noniso.py (read and imported: spaces, records, selector, group definitions);
  - experiments/S5f_protocol.md, experiments/S5f_config.json, experiments/S5i_protocol.md,
    experiments/S5i_config.json, experiments/S5i_amendment_1..4.json, experiments/S5n_protocol.md (draft),
    experiments/S5n_config.json;
  - stored result files under results/.
I did not read, grep or import: experiments/S5f_reselect.py, experiments/S5f_terms.py, experiments/S5i_poolsignoff.py,
experiments/S5n_relaxed.py.

    OMP_NUM_THREADS=1 python3 experiments/S5n_independent/s5n_selection_check.py --run results/S5i_<stamp>
        [--out <path>] [--edl-sample 24] [--mc-points t0,grid25] [--no-mc] [--sel sel|sel_smoke]

Run layout (S5i-style or S5n-style run folder <run>):
  - <run>/sel (or <run>/sel_smoke for a smoke run) is the S5f-format selection folder: terms.json (with the
    staleness), terms_s5f.json (the terms before the staleness, if present), edl.json, budget.json, range.json,
    selections.json, decision.json, cells.json, delay.json, energy.json, mc.json, s5a/results.jsonl;
  - <run>/state.json, key 'excluded': [scenario, row key, error column, L] of the rows excluded by the pool sign-off;
  - <run>/s4q/ (S5n): the S4q run with the S5m space files; candidate spaces and the S4q plan are taken from there.
    Otherwise the S4q run of the S5e plan (as the S5f check);
  - <run>/s5f_config_used.json (S5n): {'CFG': effective S5f plan, 'ECFG_reuse': reuse paths of the S5e plan}.
    Otherwise experiments/S5f_config.json and experiments/S5e_config.json (as the S5f check);
  - <run>/config_used.json: the effective S5i plan (staleness r; smoke budgets of the S5f code for an S5i smoke).
  - the targets and groups are those present in sel/selections.json.

Writes --out (default <run>/independent_check_selection.json) and prints a summary.

I read everything from stored records, except three light recomputations (as the S5f check):
  - the data-line DAC term of a sample of edl.json entries (S4j read model; short ngspice DC sweeps);
  - the S1 R3f terms at tt27 (same model; the replica term without the staleness, as S1);
  - optionally the S1 replica Monte Carlo at a few grid points (compared with q_estimate, the q before the staleness).

I take as stored, without recomputing them: the S4q spaces (model errors, clipping values, areas), the energies,
the Monte Carlo clipping records, the S4v-format range values, the exact budget values (only bounded), the layouts
and their areas, the S5a delay records, the pool sign-off that produced the exclusions (R4i/R5n check it).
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
TERM_TOL = 1e-12          # terms recomputed from the same stored inputs (q', e_rep, t(a), grid)
EDL_TOL = 1e-9            # data-line term recomputed from the read model
BOUND_TOL = 1e-12         # R4f
VALS_TOL = 1e-12          # R4f: recomputed S4v-format values against stored ones
AREA_TOL = 1e-12
L_ROUND = 9               # exclusions: L rounded to 1e-9
DELAY_QTY = ("settle_max_s", "t_search_s", "e_search_j")
NU = 0.049                # S4v drift factor a(t) = ((t + t0) / t0)^-0.049
N_STEPS = 50              # S4v grid: 50 equal steps between 1 and a(1y), plus a(1y), a(1d), a(30d)
FS_V = 1.8                # S1 full scale of the supply-line DAC
H_X = 1e-3                # S1 central difference of the input map
FF_UM2 = 20.0192          # sky130_fd_sc_hd__dfxtp_1 (E6)
P8 = 2 ** 8 * 8 * FF_UM2  # 8-bit table (S5f), 40999.3216 um^2
P10 = 2 ** 8 * 10 * FF_UM2  # 10-bit table (S5e), 51249.152 um^2
STORED_POINTS = ("max", "1", "1y", "1d", "30d")
# I count the first failing condition in the order named in the R8n task, and also in the order of the S5e protocol
# (Monte Carlo after the range condition, which S5f replaced by the budget condition; I place the exclusion right after
# the budget condition, of which it is part)
FIRST_FAIL_CATS = ("energy_cap", "clipping", "budget", "exclusion", "delay", "unbuildable", "not_evaluable")

INTERPRETATION = {
    "grid": "the S4v grid: 1 - k (1 - a(1y)) / 50 for k = 0..49, a(1y), a(1d), a(30d) (sorted, descending, duplicates "
            "removed), a(t) = ((t + t0) / t0)^-0.049 with t0 and the named times of the E4 config; equal to terms.json "
            "'grid' and to the 'a' records of the range files",
    "time": "t(a) = t0 (a^(-1/0.049) - 1); t = 0 at a = 1; the named times at a(1y), a(1d), a(30d)",
    "staleness": "S5i amendment 2: q' = sqrt(q^2 + r^2 / 12), r = update_threshold_r of "
                 "experiments/S5i_amendment_2.json (0.0025); in terms.json the N = replicas entry of every grid "
                 "point holds q' in "
                 "q_rms_ainf_over_ahat_minus_1 and q in q_estimate; I recompute q' from q_estimate and r (1e-12), "
                 "compute e_rep from my q', and compare q_estimate (not q') with the S1 replica Monte Carlo (R2f, "
                 "rerun) and with terms_s5f.json",
    "terms_s5f": "terms_s5f.json may differ from terms.json only by: the 'staleness' key, the N = replicas per_N "
                 "entries (q_rms replaced by q', q_estimate added and equal to the terms_s5f q) and the e_rep entries "
                 "(from q in terms_s5f, from q' in terms.json, both recomputed here)",
    "e_rep": "15 q'(1024, t) sqrt(mean_l E[(G_l(t)/a_inf)^2]) / dg from the stored raw Monte Carlo of the grid point "
             "(m2_all_us2); levels 0..15 (e15 columns) or 0..14 (e14 columns); dg and g_lo from the E4 circuit "
             "(20 uS, 2.5 uS). R3f (S1 tt selections) uses q, since S1 has no staleness",
    "e_sl": "supply node only: 15 gamma sqrt(mean_l (g_l / dg)^2), gamma = (1.8 / 1023) a / (2 D), at every a of the "
            "grid, g_l = g_lo + (l / 15) dg over the levels of the column",
    "e_dl": "15 Delta / sqrt(12) sqrt(mean_l M'(theta_l)^-2), Delta = (M(1) - M(0)) / 255; M(x) = V at the current "
            "f (g_lo + x dg) 1e-6 D on the nominal lower-divider curve of the read model (S4j model_at(R), "
            "lo_curves(w, l, k)[0], v_at); f = a at dac_remap, 1 at supply; central difference 1e-3; recomputed for a "
            "sample of edl.json entries (every grid point, both level sets); the stored edl.json values are used for "
            "the bounds",
    "column": "e(a) is the group's column (g['col']) of the S4v-format record of the pair; level set 16 for column "
              "names starting with 'e15', 15 for names starting with 'e14'",
    "groups": "the groups of sel/selections.json; their definitions from the S4q group_defs with the targets of these "
              "names (W14 linear e14, W14 nonlinear e14_nl, W15 linear e15, W15 <read> e15|<read>)",
    "budget_value": "B = max over the grid of sqrt((e(a)/g)^2 + e_rep(a)^2 + e_DL(a, R)^2 + e_SL(a)^2), g the node "
                    "guard (S4 cell_model guards), R the read tag of the pair; L = 1.10 r* (U) or r* (M)",
    "bounds": "from the stored S4v-format record [max, a_max, e(1), e(a1y), e(a1d), e(a30d)]: lower = max over the "
              "five stored points p of sqrt((e_p/g)^2 + e_add(a_p)^2) (e_add with e_DL from edl.json; without e_DL "
              "when edl.json lacks the read tag, which still gives a lower bound); upper = sqrt((max/g)^2 + max_a "
              "e_add(a)^2), only with e_DL",
    "pair_decision": "an exact value of budget.json decides the pair (B <= L passes); otherwise the bounds (lower > L "
                     "fails, upper <= L passes); otherwise the pair is undecidable. Range records are taken from S4v, "
                     "S4w, S5e, the further range runs named in the run's S5i plan (config_used.json 'range_runs'; "
                     "S5i: the S5f run) and the selection folder (first source in this order; conflicts reported)",
    "row_budget": "a row fails the budget condition if one pair of the scenario fails, passes if every pair passes, "
                  "else it is undecidable",
    "exclusion": "a row excluded in <run>/state.json for (scenario, error column, L rounded to 1e-9) fails the budget "
                 "condition in every search with that scenario, column and L, whatever its budget values; I keep it as "
                 "a separate condition 'exclusion' placed after 'budget', so that the reports can tell them apart; a "
                 "chosen record must not be excluded for its own search",
    "search": "the S5e rule and the S5e check (level-wise budget of 8 delay rejections, rows sorted by (model area, "
              "E', key)) with the range condition replaced by the budget condition and the exclusions of the run: "
              "every row ahead of the outcome must fail a condition (energy cap, clipping, budget, exclusion, delay, "
              "unbuildable, not evaluable); the chosen row must meet all; stored rejected lists are compared as in the "
              "S5e check",
    "first_failing": "for every row ahead of the outcome (level-wise reading), the first condition that fails in the "
                     "order energy cap, clipping (model cutoff or Monte Carlo record), budget, exclusion, delay "
                     "(delay / unbuildable / not evaluable), as named in the R8n task. Also reported: the same count "
                     "in the order of the S5e protocol (cap, model clipping, range -> budget and exclusion, Monte "
                     "Carlo, "
                     "delay), which differs only for rows that fail both the Monte Carlo clipping record and the "
                     "budget or the exclusion. An earlier condition that cannot be decided from the records is "
                     "skipped (counted in 'first_fail_after_undecidable')",
    "sources": "energies: S4q (and reused; with <run>/s4q if present), S4t, S4u, S4v, S4w, S5e, selection folder; "
               "Monte Carlo: S4q (and reused), S4t, S4u, S5e, selection folder; layouts: S4s, S4x, S5e, selection "
               "folder (clean entries; the same hardware at the other node is used only if the key has no entry); "
               "delay metrics: S5a, S5e s5a, selection folder s5a (first source); not evaluable: S5e and selection "
               "folder delay.json entries with 'failed'",
    "chosen_budget_fields": "budget_over_L of a chosen row is compared with max over pairs of v_p / L, v_p = the "
                            "exact B of the pair if stored, else its upper bound; budget_pair is the pair of that "
                            "maximum; "
                            "budget_exact whether that pair's value is exact; budget_all_exact whether every pair has "
                            "an exact value",
    "R4f": "every exact value of budget.json (every row, pair and column) whose pair has an S4v-format record from "
           "S4v, S4w, S5e or a further range run of the S5i plan: lower - 1e-12 <= B <= upper + 1e-12 (upper only "
           "where edl.json has the read tag), with the terms of the run (staleness included); the selection "
           "folder's own S4v-format records equal those of "
           "S4v, S4w, S5e where both exist (1e-12 relative, all six elements of every column). Reported separately: "
           "the same bounds from the folder's own records, and the exact value against sqrt((e_p/g)^2 + "
           "e_add(a_p)^2) where a_B is a stored point of the folder's own record",
    "array_cost": "cost = N A_layout + copies P at dac_remap, + 0 at supply; P = 40999.3216 um^2 (lut8) or 51249.152 "
                  "um^2 (lut10); U* = cheapest available U_n (found, clean layout, not 'not evaluable'), M* = cheapest "
                  "M_{U*,n} with a row; ties by node order (dac_remap, supply); r_eff = cost(M*)/cost(U*), r_cell = "
                  "A(M*)/A(U*); the 's5e' block equals the S5e decision.json choice of the same scenario, group, "
                  "dataset and bound; it may be absent or empty where S5e has no choice (targets S5e did not use); "
                  "changed_vs_s5e is accepted if it equals '(U*, M*) differ from the S5e pair' for the lut10 or the "
                  "lut8 choice; where S5e has no choice it is only reported",
    "labels": "per scenario, bound, dataset (N = groups of the scenario): Q1f 'CO_DESIGN_EXISTS_n/N; DELAY_SAFE_s/d' "
              "(n = lut8 choices with an M*, s = those whose M* meets the recomputed delay condition against U*, d = n "
              "as in S5e; d = N is also accepted); Q2f 'CELL_ADVANTAGE_c/N' (lut8 r_cell <= 0.80); Q3f "
              "'ARRAY_ADVANTAGE_a8/N (provisional; 10-bit table a10/N; S5e a5/N)' (r_eff <= 0.80 with lut8, lut10 and "
              "the S5e choices); where S5e has no choice for any group of the count, the label without '; S5e a5/N' "
              "is also accepted. Stored keys with a fifth component are read as per-target labels (k over the groups "
              "of that target)",
    "tolerances": "stored numbers 1e-9 relative; terms and q' 1e-12; e_DL 1e-9; R4f 1e-12",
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


def rpath(p) -> Path:
    p = Path(p)
    return p if p.is_absolute() else ROOT / p


def relp(p) -> str:
    """A path as I write it to the output: relative to the repository root when it lies inside it."""
    p = Path(p)
    if not p.is_absolute():
        return str(p)
    for q in (p, p.resolve()):
        try:
            return str(q.relative_to(ROOT))
        except ValueError:
            pass
    return str(p)


class Report:
    def __init__(self):
        self.failures = []
        self.notes = []
        self.max_dev = {}
        self.n_compared = {}

    def fail(self, where: str, msg: str):
        self.failures.append(f"{where}: {msg}")

    def dev(self, label: str, a, b, where: str, tol: float = REL_TOL):
        d = rel_dev(a, b)
        self.max_dev[label] = max(self.max_dev.get(label, 0.0), d if math.isfinite(d) else 1e300)
        self.n_compared[label] = self.n_compared.get(label, 0) + 1
        if d > tol:
            self.fail(where, f"{label}: recomputed {a} vs stored {b} (rel {d:.3g})")
        return d


# --------------------------------------------------------------------------------------------- run layout
class Setup:
    """Where the records of an S5i-style or S5n-style run are, and which plans apply."""

    def __init__(self, run: Path, sel_name, rep: Report):
        self.run = run
        if sel_name:
            self.sel = run / sel_name
        elif run.name.endswith("_smoke") and (run / "sel_smoke").is_dir():
            self.sel = run / "sel_smoke"
        elif (run / "sel").is_dir():
            self.sel = run / "sel"
        elif (run / "sel_smoke").is_dir():
            self.sel = run / "sel_smoke"
        else:
            raise SystemExit(f"{run}: neither sel/ nor sel_smoke/")
        self.smoke = self.sel.name.endswith("_smoke")
        self.src = {"sel": relp(self.sel)}
        # I take the plans from: S5e (reuse paths), S5f (rule, targets, budgets)
        self.cfg5 = jload(ROOT / "experiments" / "S5e_config.json")
        self.s4q_plan_run = rpath(self.cfg5["reuse"]["s4q_run"])         # the S4q run of the S5e plan
        cfg5f_default = jload(ROOT / "experiments" / "S5f_config.json")
        p = run / "s5f_config_used.json"
        if p.exists():
            d = jload(p)
            self.cfg5f = d["CFG"]
            # I take reuse entries missing in the stored plan from the frozen S5f plan
            self.cfg5f.setdefault("reuse", {})
            for k_, v in cfg5f_default["reuse"].items():
                self.cfg5f["reuse"].setdefault(k_, v)
            if d.get("ECFG_reuse"):
                self.cfg5["reuse"] = dict(self.cfg5["reuse"], **d["ECFG_reuse"])
            self.src["s5f_plan"] = relp(p)
        else:
            self.cfg5f = cfg5f_default
            self.src["s5f_plan"] = "experiments/S5f_config.json"
        self.run_cfg = jload(run / "config_used.json") if (run / "config_used.json").exists() else {}
        # for an S5i smoke I apply the smoke budgets of the S5f code as raised by the S5i plan
        self.budgets = copy.deepcopy(self.cfg5f["smoke"] if self.smoke else self.cfg5f["budgets"])
        if self.smoke and "s5f_config_used.json" not in self.src["s5f_plan"]:
            ov = self.run_cfg.get("smoke", {}).get("s5f_budgets", {})
            self.budgets.update(ov)
            if ov:
                self.src["smoke_budgets"] = "config_used.json smoke.s5f_budgets over the S5f smoke budgets"
        # I load the spaces and the S4q plan from <run>/s4q if it exists
        own = run / "s4q"
        self.space_dir = own if own.is_dir() else rpath(self.cfg5["reuse"]["s4q_run"])
        self.plan_path = self.space_dir / "plan.json"
        if not self.plan_path.exists():
            self.plan_path = self.s4q_plan_run / "plan.json"
        self.src["spaces"] = relp(self.space_dir)
        self.src["s4q_plan"] = relp(self.plan_path)
        # I read the S4q energy and Monte Carlo records from the S4q run of the S5e plan, then from the others if
        # they are different folders
        dirs = []
        for d_ in (self.s4q_plan_run, rpath(self.cfg5["reuse"]["s4q_run"]), own):
            if d_.is_dir() and d_.resolve() not in [x.resolve() for x in dirs]:
                dirs.append(d_)
        self.store_dirs = dirs
        self.src["s4q_records"] = [relp(x) for x in dirs]
        # I take r from S5i amendment 2 and compare it with the run's S5i plan
        am2 = jload(ROOT / "experiments" / "S5i_amendment_2.json")
        self.r = float(am2["update_threshold_r"])
        rc = self.run_cfg.get("staleness", {}).get("update_threshold_r")
        if rc is not None and float(rc) != self.r:
            rep.fail("staleness", f"config_used.json update_threshold_r {rc} differs from amendment 2 ({self.r})")
        # I key the exclusions by (scenario, row, column, L rounded to 1e-9)
        st = jload(run / "state.json") if (run / "state.json").exists() else {}
        self.state = {k_: v for k_, v in st.items() if k_ != "excluded"}
        self.excluded_raw = list(st.get("excluded", []))
        self.excluded = {}
        for e in self.excluded_raw:
            scn, ks, col, L = e
            k_ = (scn, nkey(ks), col, round(float(L), L_ROUND))
            if k_ in self.excluded:
                rep.notes.append(f"exclusion listed twice: {e}")
            self.excluded[k_] = e
        if not (run / "state.json").exists():
            rep.notes.append("no state.json: no exclusion applied")


# --------------------------------------------------------------------------------------------- terms
class Terms:
    """Grid, times and the compensation terms recomputed from the protocol formulas."""

    def __init__(self, cfg4: dict, s5f: dict, r_stale: float):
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
        self.r = r_stale
        self.e_rep = {}          # lv -> array over the grid, from q' (used by the budget)
        self.e_rep_s5f = {}      # lv -> array over the grid, from q (S5f terms; R3f)
        self.q_est = []
        self.q_prime = []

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

    def q_stale(self, q: float) -> float:
        """S5i amendment 2: q' = sqrt(q^2 + r^2 / 12)."""
        return math.sqrt(float(q) ** 2 + self.r ** 2 / 12.0)

    def e_rep_q(self, q: float, raw: dict, lv: int) -> float:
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


def rep_entry(raw: dict, n: int):
    return next((x for x in raw["per_N"] if int(x["N"]) == n), None)


def raw_without_staleness(raw: dict, n: int) -> dict:
    """The raw replica Monte Carlo record as S1 wrote it: q_estimate back into q_rms, q_estimate removed."""
    out = copy.deepcopy(raw)
    x = rep_entry(out, n)
    if x is not None and "q_estimate" in x:
        x["q_rms_ainf_over_ahat_minus_1"] = x.pop("q_estimate")
    return out


def check_terms(sel: Path, T: Terms, cfg_s1: dict, rep: Report, mc_points: list) -> dict:
    out = {"grid_points": len(T.grid)}
    tj = jload(sel / "terms.json")
    where = "terms"
    # I check the grid and the named drift factors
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
    # I check the staleness block of terms.json
    stl = tj.get("staleness")
    out["staleness_block"] = stl
    if not isinstance(stl, dict):
        rep.fail(where, "no 'staleness' block in terms.json")
    elif rel_dev(stl.get("update_threshold_r"), T.r) > 0:
        rep.fail(where, f"staleness r {stl.get('update_threshold_r')} differs from amendment 2 ({T.r})")
    # I check every replica entry: a, t(a), and q' = sqrt(q^2 + r^2/12) from q_estimate
    reps = tj.get("replica", [])
    out["replica_entries"] = len(reps)
    if len(reps) != len(T.grid):
        rep.fail(where, f"{len(reps)} replica entries for {len(T.grid)} grid points")
    n_t = n_q = 0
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
        x = rep_entry(r["raw"], T.n_rep)
        others = [int(y["N"]) for y in r["raw"]["per_N"] if int(y["N"]) != T.n_rep and "q_estimate" in y]
        if others:
            rep.fail(f"{where} replica[{i}]", f"q_estimate also at N = {others}")
        if x is None or "q_estimate" not in x:
            rep.fail(f"{where} replica[{i}]", f"no q_estimate at N = {T.n_rep} (staleness missing)")
            q = float(x["q_rms_ainf_over_ahat_minus_1"]) if x else math.nan
            T.q_est.append(q)
            T.q_prime.append(T.q_stale(q))
            continue
        q = float(x["q_estimate"])
        qp = T.q_stale(q)
        rep.dev("q_prime", qp, x["q_rms_ainf_over_ahat_minus_1"], f"{where} replica[{i}] N={T.n_rep}", TERM_TOL)
        T.q_est.append(q)
        T.q_prime.append(qp)
        n_q += 1
    out["times_compared"] = n_t
    out["q_prime_compared"] = n_q
    if T.q_prime:
        stale = [math.sqrt(max(qp ** 2 - q ** 2, 0.0)) for q, qp in zip(T.q_est, T.q_prime)]
        out["q_range"] = [min(T.q_est), max(T.q_est)]
        out["q_prime_range"] = [min(T.q_prime), max(T.q_prime)]
        out["staleness_part_of_q"] = [min(stale), max(stale)]
    # R2f: I compare the 1 y raw entry, with q_estimate in place of q', with the S1 replica.json
    s1rep = jload(ROOT / cfg_s1["reuse"]["s1_run"] / "replica.json")
    i1y = T.idx(T.a_named["1y"])
    raw1y = raw_without_staleness(reps[i1y]["raw"], T.n_rep) if 0 <= i1y < len(reps) else None
    out["R2f"] = bool(raw1y == s1rep)
    out["R2f_reading"] = "the 1 y raw entry with q_estimate restored as q_rms (and q_estimate removed)"
    if not out["R2f"]:
        rep.fail("R2f", f"the 1 y raw replica entry (q_estimate restored) differs from {cfg_s1['reuse']['s1_run']}/"
                        f"replica.json")
    # I compute e_rep at every grid point and both level sets: from q' (terms.json) and from q (S5f terms)
    n = 0
    er = tj.get("e_rep", [])
    m = min(len(reps), len(T.grid))
    for lv in (16, 15):
        T.e_rep[lv] = np.array([T.e_rep_q(T.q_prime[i], reps[i]["raw"], lv) for i in range(m)])
        T.e_rep_s5f[lv] = np.array([T.e_rep_q(T.q_est[i], reps[i]["raw"], lv) for i in range(m)])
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
    out["e_rep_s5f_l16_range"] = [float(T.e_rep_s5f[16].min()), float(T.e_rep_s5f[16].max())]
    # I read the grid in descending a, that is ascending t
    out["e_rep_nondecreasing_in_t"] = {f"l{lv}": bool(np.all(np.diff(T.e_rep[lv]) >= 0)) for lv in (16, 15)}
    # I check that terms_s5f.json differs from terms.json only by the staleness
    out["terms_s5f"] = check_terms_s5f(sel, tj, T, rep)
    # optionally I rerun the S1 replica Monte Carlo at a few grid points (same settings and seed) and compare it with
    # q_estimate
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
            c4["times_inference_s"]["_r8n"] = float(reps[i]["t_s"])
            mc = dict(cfg_s1["replica_mc"], time="_r8n")
            t1 = time.time()
            raw = S1.replica_stats(c4, mc, lambda *a_, **k_: None)
            st_raw = raw_without_staleness(reps[i]["raw"], T.n_rep)
            same = (json.loads(json.dumps(raw)) == st_raw)
            dq = max(rel_dev(x["q_rms_ainf_over_ahat_minus_1"], y["q_rms_ainf_over_ahat_minus_1"])
                     for x, y in zip(raw["per_N"], st_raw["per_N"]))
            dm = max(rel_dev(x, y) for x, y in zip(raw["m2_all_us2"], st_raw["m2_all_us2"]))
            out["mc_rerun"].append({"point": name, "a": reps[i]["a"], "t_s": reps[i]["t_s"], "identical": same,
                                    "q_max_rel_dev": dq, "m2_max_rel_dev": dm,
                                    "seconds": round(time.time() - t1, 1)})
            rep.max_dev["mc_rerun"] = max(rep.max_dev.get("mc_rerun", 0.0), dq, dm)
            if not same:
                rep.fail(f"terms mc rerun {name}", f"raw replica Monte Carlo differs (q {dq:.3g}, m2 {dm:.3g})")
            print(f"  mc rerun {name}: identical {same} ({time.time() - t1:.0f} s)", flush=True)
    return out


def check_terms_s5f(sel: Path, tj: dict, T: Terms, rep: Report) -> dict:
    p = sel / "terms_s5f.json"
    if not p.exists():
        return {"present": False}
    t5 = jload(p)
    out = {"present": True, "differences_allowed": 0, "differences_other": []}
    where = "terms_s5f"
    keys = set(t5) | set(tj)
    for k in sorted(keys):
        if k in ("replica", "e_rep"):
            continue
        if k == "staleness":
            if k in t5:
                out["differences_other"].append("terms_s5f.json has a staleness block")
            continue
        if t5.get(k) != tj.get(k):
            out["differences_other"].append(f"key {k}")
    r5, rt = t5.get("replica", []), tj.get("replica", [])
    if len(r5) != len(rt):
        out["differences_other"].append(f"replica: {len(r5)} vs {len(rt)} entries")
    for i, (x, y) in enumerate(zip(r5, rt)):
        for k in set(x) | set(y):
            if k != "raw" and x.get(k) != y.get(k):
                out["differences_other"].append(f"replica[{i}] {k}")
        rx, ry = x.get("raw", {}), y.get("raw", {})
        for k in set(rx) | set(ry):
            if k != "per_N" and rx.get(k) != ry.get(k):
                out["differences_other"].append(f"replica[{i}] raw {k}")
        px, py = rx.get("per_N", []), ry.get("per_N", [])
        if len(px) != len(py):
            out["differences_other"].append(f"replica[{i}] per_N length")
            continue
        for a_, b_ in zip(px, py):
            if a_ == b_:
                continue
            if int(a_["N"]) != T.n_rep or int(b_["N"]) != T.n_rep:
                out["differences_other"].append(f"replica[{i}] per_N N={a_.get('N')}")
                continue
            rest_a = {k: v for k, v in a_.items() if k != "q_rms_ainf_over_ahat_minus_1"}
            rest_b = {k: v for k, v in b_.items() if k not in ("q_rms_ainf_over_ahat_minus_1", "q_estimate")}
            if rest_a != rest_b:
                out["differences_other"].append(f"replica[{i}] per_N N={T.n_rep} other fields")
            if b_.get("q_estimate") != a_.get("q_rms_ainf_over_ahat_minus_1"):
                out["differences_other"].append(f"replica[{i}] q_estimate != terms_s5f q")
            out["differences_allowed"] += 1
    # I compare the e_rep of terms_s5f with my e_rep from q
    e5 = t5.get("e_rep", [])
    n = 0
    for i in range(min(len(e5), len(T.grid))):
        rep.dev("e_rep_s5f_a", T.grid[i], e5[i].get("a"), f"{where} e_rep[{i}]", TERM_TOL)
        for lv in (16, 15):
            rep.dev("e_rep_s5f", T.e_rep_s5f[lv][i], e5[i].get(f"l{lv}"), f"{where} e_rep[{i}] l{lv}", TERM_TOL)
            n += 1
    if len(e5) != len(T.grid):
        out["differences_other"].append(f"e_rep: {len(e5)} entries")
    out["e_rep_s5f_compared"] = n
    for d in out["differences_other"][:20]:
        rep.fail(where, f"differs from terms.json beyond the staleness: {d}")
    out["differences_other"] = out["differences_other"][:50]
    return out


def check_r3f(T: Terms, cfg_s1: dict, rep: Report) -> dict:
    """R3f recomputed independently: the S1 terms of the S1 tt selections (reference setting, tt27, a(1y), 16 lv).
    S1 has no staleness, so the replica term here is the one from q (q_estimate)."""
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
            for term, mine in (("e_rep", float(T.e_rep_s5f[16][i1y])), ("e_dl", dl), ("e_sl", sl)):
                d = rep.dev(f"R3f_{term}", mine, y[term], f"R3f {x['target_lsb']} {role} {term}")
                rows.append({"target": x["target_lsb"], "role": role, "term": term, "mine": mine, "s1": y[term],
                             "rel_dev": d})
    return {"compared": len(rows), "worst_rel_dev": max([r["rel_dev"] for r in rows] or [0.0]), "rows": rows}


def load_edl(sel: Path) -> dict:
    p = sel / "edl.json"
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
    def __init__(self, S: Setup, rep: Report):
        t0 = time.time()
        self.rep = rep
        self.S = S
        run = S.sel
        self.run = run
        self.cfg5f = S.cfg5f
        self.cfg5 = S.cfg5
        self.s5e_run = rpath(self.cfg5f["reuse"]["s5e_run"])
        ru = self.cfg5["reuse"]
        cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = LIB.load_all()
        self.cfg, self.jcfg, self.cfg4 = cfg, jcfg, cfg4
        self.plan = jload(S.plan_path)
        self.tags25 = LIB.J.all_tags(jcfg)
        self.guard = jload(ROOT / cfg["reuse"]["s4_config"])["cell_model"]["guards"]
        print(f"loading spaces from {relp(S.space_dir)} ...", flush=True)
        self.sp = LIB.Spaces(S.space_dir, self.plan, LIB.J.nl_grid(jcfg))
        print(f"  {self.sp.n} rows ({time.time() - t0:.0f} s)", flush=True)
        self.store = LIB.Store(cfg, S.store_dirs[0], self.tags25)
        self.e2_conflicts = list(self.store.e2_conflicts)
        self.e2_source_counts = {"S4q": len(self.store.e2)}
        extra_e = [(f"s4q:{p.relative_to(ROOT) if p.is_relative_to(ROOT) else p}", p) for p in S.store_dirs[1:]]
        for name, p in extra_e + [("S4t", rpath(ru["s4t_run"])), ("S4u", rpath(ru["s4u_run"])),
                                  ("S4v", rpath(ru["s4v_run"])), ("S4w", rpath(ru["s4w_run"])),
                                  ("S5e", self.s5e_run), ("run", run)]:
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
        for name, p in extra_e + [("S4t", rpath(ru["s4t_run"])), ("S4u", rpath(ru["s4u_run"])),
                                  ("S5e", self.s5e_run), ("run", run)]:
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
        # I keep S4v-format range values as ext (S4v, S4w, S5e; first wins) and own (the selection folder)
        print("loading range values ...", flush=True)
        self.rng_ext = {}
        self.rng_own = {}
        self.range_conflicts = []
        self.range_counts = {}
        self.range_a = {}
        rsrc = [("S4v", rpath(ru["s4v_run"]) / "range.json"), ("S4w", rpath(ru["s4w_run"]) / "range.json"),
                ("S5e", self.s5e_run / "range.json")]
        # I add the range runs of the run's S5i plan (S5i: also S5f) as further external sources, after those above
        known = {x[1].parent.resolve() for x in rsrc}
        for rr in S.run_cfg.get("range_runs", []):
            d_ = rpath(rr)
            f_ = d_ / "range.json" if (d_ / "range.json").exists() else d_ / "sel" / "range.json"
            if f_.exists() and f_.parent.resolve() not in known and f_.parent.resolve() != run.resolve():
                rsrc.append((Path(rr).name, f_))
                known.add(f_.parent.resolve())
        self.range_ext_sources = [(n_, relp(f_)) for n_, f_ in rsrc]
        for name, p in rsrc + [("run", run / "range.json")]:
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
        # I read the layouts
        self.layout = {}
        self.layout_hw = {}
        self.layout_unclean = {}
        self.layout_conflicts = []
        for name, p in (("S4s", rpath(ru["s4s_run"]) / "cells.json"), ("S4x", rpath(ru["s4x_run"]) / "cells.json"),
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
        # I recompute the delay metrics from the S5a-format records
        self.s5a_cfg = jload(rpath(ru["s5a_config"]))
        self.vdd = {c["name"]: float(c["vdd"]) for c in self.s5a_cfg["conditions"]}
        self.points = [f"{c['name']}|{a}" for c in self.s5a_cfg["conditions"] for a in ("a1", "a1y")]
        self.metrics = {}
        self.metric_src = {}
        self.metric_issues = []
        for name, p in (("S5a", rpath(ru["s5a_run"]) / "results.jsonl"),
                        ("S5e", self.s5e_run / "s5a" / "results.jsonl"), ("run", run / "s5a" / "results.jsonl")):
            if p.exists():
                self._load_s5a(p, name)
        # I read the not evaluable cells (S5e amendment 3)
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
        """S4v-format record of a pair: ext first, then the folder's own; (cols, source) or None."""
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
        """e_add^2 over the grid (replica term with the staleness); None if e_DL is required and missing."""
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
            # I also test whether the failure holds without the stored e_DL (lower bound with e_rep and e_SL only)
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
        # I take the value per pair (exact B, else upper bound) for the reported fields of chosen rows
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
    def __init__(self, R: Records, BE: BudgetEval, excluded: dict, rep: Report):
        self.R, self.BE, self.rep = R, BE, rep
        self.sp, self.sel = R.sp, R.sel
        self.cut = R.cfg["clipping_signoff"]["cutoff"]
        self.node = np.array([k[1] for k in self.sp.key_t])
        self.e2cache = {}
        self.bcache = {}
        self.excluded = excluded
        self.excl_seen = {}       # exclusion key -> searches in whose pool the row is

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

    def excl_key(self, i: int, scn: str, g: dict, factor: float):
        return (scn, self.sp.key_t[i], g["col"], round(factor * g["target_lsb"], L_ROUND))

    def is_excluded(self, i: int, scn: str, g: dict, factor: float) -> bool:
        return self.excl_key(i, scn, g, factor) in self.excluded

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
        """Every condition, without short-circuit (so the first failing condition can be read in any order)."""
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
        if st == "fail":
            info["clip_by"] = ("monte_carlo" if any(v.get("result") == "fail" for v in used.values())
                               else "model_cutoff")
        b = self.budget_cond(i, scn, g, factor)
        conds["budget"] = b["status"]
        info["budget"] = b
        conds["exclusion"] = "fail" if self.is_excluded(i, scn, g, factor) else "pass"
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


def first_fail(e: dict, order: str = "task"):
    """(category, an earlier condition was undecidable) of a failing row.
    order 'task': cap, clipping (model cutoff or Monte Carlo), budget, exclusion, delay;
    order 'protocol': cap, model clipping, budget, exclusion, Monte Carlo clipping, delay (S5e protocol)."""
    c = e["conds"]
    clip_by = e["info"].get("clip_by")
    if order == "task":
        seq = ["cap", "clipping", "budget", "exclusion", "delay"]
    else:
        seq = ["cap", "clip_model", "budget", "exclusion", "clip_mc", "delay"]
    undec = False
    for name in seq:
        if name == "clip_model":
            v = c.get("clipping")
            if v == "fail" and clip_by == "model_cutoff":
                return "clipping", undec
            continue
        if name == "clip_mc":
            v = c.get("clipping")
            if v == "fail" and clip_by == "monte_carlo":
                return "clipping", undec
            undec = undec or v == "undecidable"
            continue
        v = c.get(name)
        if v is None:
            continue
        if v == "fail":
            if name == "cap":
                return "energy_cap", undec
            if name == "delay":
                return e["info"]["delay"]["reason"], undec
            return name, undec
        undec = undec or v == "undecidable"
    return None, undec


def zero_cats() -> dict:
    return {c: 0 for c in FIRST_FAIL_CATS}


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
    out = {"search": label, "scenario": scn, "group": g["name"], "target_lsb": g["target_lsb"], "family": fam,
           "L_lsb": factor * g["target_lsb"]}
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
        rep.fail(where, f"chosen row {stored['ks']} not in the candidate space")
    mismatch = (status, stored_row) != (B["status"], B["row"])
    if mismatch:
        extra = " (it equals the outcome under the row-by-row reading)" if (status, stored_row) == \
            (A["status"], A["row"]) else ""
        rep.fail(where, f"stored outcome {status} {stored.get('ks', '')} vs recomputed {B['status']} "
                        f"{ks_of(B['row']) or ''}{extra}")
    # I list the exclusions met in this pool
    pool_set = set(idx)
    ex_in_pool = []
    for j in idx:
        if C.is_excluded(j, scn, g, factor):
            k_ = C.excl_key(j, scn, g, factor)
            C.excl_seen.setdefault(k_, []).append(where)
            ex_in_pool.append(j)
    out["excluded_rows_in_pool"] = [ks_of(j) for j in ex_in_pool]
    counts = {"meets": 0, "proved_failing": 0, "undecidable": 0}
    by_reason, undecidable_rows, violations = {}, [], []
    budget_by = {}
    ff_task, ff_prot = zero_cats(), zero_cats()
    ff_clip_by = {"model_cutoff": 0, "monte_carlo": 0}
    ff_after_undec = ff_after_undec_p = 0
    undec_detail = []
    excl_ahead = {"first_fail_exclusion": [], "budget_status_of_excluded_ahead": {}}
    order_moves = []
    for j in B["examined"]:
        e = E(j)
        if C.is_excluded(j, scn, g, factor):
            bs = e["conds"]["budget"]
            excl_ahead["budget_status_of_excluded_ahead"][bs] = excl_ahead["budget_status_of_excluded_ahead"].get(
                bs, 0) + 1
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
            c1, u1 = first_fail(e, "task")
            c2, u2 = first_fail(e, "protocol")
            ff_task[c1] += 1
            ff_prot[c2] += 1
            ff_after_undec += int(u1)
            ff_after_undec_p += int(u2)
            if u1 or u2:
                undec_detail.append({"ks": C.sp.keys[j], "conds": dict(e["conds"]),
                                     "clip_by": e["info"].get("clip_by"),
                                     "budget_fail_by": e["info"]["budget"].get("fail_by"),
                                     "task_order": [c1, u1], "protocol_order": [c2, u2]})
            if c1 == "clipping":
                ff_clip_by[e["info"]["clip_by"]] += 1
            if c1 == "exclusion":
                excl_ahead["first_fail_exclusion"].append(C.sp.keys[j])
            if c1 != c2:
                order_moves.append({"ks": C.sp.keys[j], "task_order": c1, "protocol_order": c2,
                                    "budget_fail_by": e["info"]["budget"].get("fail_by")})
        else:
            counts["undecidable"] += 1
            undecidable_rows.append({"ks": C.sp.keys[j], "conds": e["conds"],
                                     "budget": {k_: v for k_, v in e["info"]["budget"].items() if k_ != "_res"}})
    out["rows_examined"] = len(B["examined"])
    out["counts"] = counts
    out["proved_failing_by_first_condition"] = by_reason
    out["first_failing_condition"] = ff_task
    out["first_failing_condition_protocol_order"] = ff_prot
    out["first_failing_clipping_by"] = ff_clip_by
    out["first_fail_after_undecidable"] = ff_after_undec
    out["first_fail_after_undecidable_protocol_order"] = ff_after_undec_p
    out["first_fail_after_undecidable_rows"] = undec_detail[:30]
    out["first_failing_order_differs"] = order_moves
    out["budget_failures_by"] = budget_by
    out["excluded_ahead"] = excl_ahead
    out["undecidable_rows"] = undecidable_rows
    if violations and status != "none_within_budget":
        rep.fail(where, f"rows ahead meeting all conditions: {violations[:5]}")
    if undecidable_rows:
        rep.fail(where, f"{len(undecidable_rows)} rows ahead cannot be decided from the stored records: "
                        f"{[x['ks'] for x in undecidable_rows[:5]]}")
    # I check the chosen row
    if status == "chosen" and stored_row is not None:
        i = stored_row
        k = nkey(stored["ks"])
        if i not in pool_set:
            rep.fail(where, f"chosen row {stored['ks']} not in the pool")
        ev = E(i)
        b = ev["info"]["budget"]
        out["chosen"] = {"ks": stored["ks"], "conds": ev["conds"],
                         "budget": {k_: v for k_, v in b.items() if k_ != "_res"}}
        if ev["conds"]["exclusion"] != "pass":
            rep.fail(where, f"chosen row {stored['ks']} is excluded for its own search (scenario, column, L)")
        if ev["conds"]["budget"] != "pass":
            rep.fail(where, f"chosen row does not pass the budget condition: {out['chosen']['budget']}")
        if ev["overall"] != "meets":
            rep.fail(where, f"chosen row does not meet all conditions: {ev['conds']}")
        if stored.get("status") == "unbuildable":
            lay = C.R.layout_of(k)[0]
            why = "not_evaluable" if k in C.R.failed else ("unbuildable" if lay == "unclean" else None)
            out["chosen"]["unbuildable"] = why
            if why is None:
                rep.fail(where, f"stored as unbuildable but the layout is {lay} and the cell is evaluable")
            elif stored.get("reason", "unbuildable") != why and not (why == "unbuildable" and "reason" not in stored):
                rep.fail(where, f"unbuildable reason {stored.get('reason')} vs recomputed {why}")

        def cmp(label_, mine, field):
            if field in stored or stored.get("status") != "unbuildable":
                rep.dev(label_, mine, stored.get(field), where)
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
    # I compare the stored rejected lists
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
                rep.fail(where, f"rejected row {ks} not in the candidate space")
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
                        out["violations"].append(f"{kstr(k)} {pk} {col}: lower {lo} > B {B} (folder's own record)")
                    if up is not None:
                        out["worst_own_upper_excess"] = max(out["worst_own_upper_excess"], (B - up) / B)
                        if B > up + BOUND_TOL:
                            out["violations"].append(f"{kstr(k)} {pk} {col}: B {B} > upper {up} (folder's own "
                                                     f"record)")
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
def check_delay(R: Records, sel: Path, rep: Report) -> dict:
    out = {"compared": 0, "keys": 0, "issues": list(R.metric_issues), "not_evaluable": []}
    p = sel / "delay.json"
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
def target_of(name: str) -> float:
    return float(name.split("|")[-1])


def q3_labels(t: dict):
    full = (f"ARRAY_ADVANTAGE_{t['a8']}/{t['N']} (provisional; 10-bit table {t['a10']}/{t['N']}; "
            f"S5e {t['a5']}/{t['N']})")
    short = f"ARRAY_ADVANTAGE_{t['a8']}/{t['N']} (provisional; 10-bit table {t['a10']}/{t['N']})"
    return full, (short if t["s5e_n"] == 0 else None)


def check_arrays(C: Checker, R: Records, sel: Path, sels: list, rep: Report) -> dict:
    out = {"choices_compared": 0, "blocks_compared": 0, "groups": [], "counts": {}, "counts_per_target": {},
           "labels_compared": 0, "label_readings": {}, "changed_vs_s5e_reading": {},
           "changed_vs_s5e_reading_differs": [], "changed_vs_s5e_without_s5e_choice": {}}
    ds = []
    lut = []
    with open(rpath(R.cfg5["reuse"]["e6_run"]) / "overhead.csv", newline="") as f:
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
    dec_p = sel / "decision.json"
    dec = jload(dec_p) if dec_p.exists() else {}
    dec_groups = {(x["scenario"], x["group"]): x for x in dec.get("groups", [])}
    bounds = (("shared", lambda d: 1), ("per_feature_column", lambda d: d["features"]))
    nodes = list(R.cfg5f["nodes"])
    tally, tally_t = {}, {}
    for s in sels:
        scn, gname = s["scenario"], s["group"]
        tgt = target_of(gname)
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
                for tl, key_ in ((tally, (scn, b, d["dataset"])), (tally_t, (scn, b, d["dataset"], tgt))):
                    t = tl.setdefault(key_, {"N": 0, "co": 0, "safe": 0, "cell": 0, "a8": 0, "a10": 0, "a5": 0,
                                             "s5e_n": 0})
                    t["N"] += 1
                    c8 = res["lut8"]
                    if c8.get("status") == "chosen":
                        t["co"] += 1
                        t["safe"] += int(c8["delay_pass"])
                        t["cell"] += int(c8["r_cell"] <= 0.80)
                        t["a8"] += int(c8["r_eff"] <= 0.80)
                    if res["lut10"].get("status") == "chosen":
                        t["a10"] += int(res["lut10"]["r_eff"] <= 0.80)
                    if old is not None:
                        t["s5e_n"] += 1
                        if old.get("r_eff") is not None:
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
            if not so:
                so = None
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
                if ro is None:
                    v_ = str(c["changed_vs_s5e"])
                    out["changed_vs_s5e_without_s5e_choice"][v_] = \
                        out["changed_vs_s5e_without_s5e_choice"].get(v_, 0) + 1
                else:
                    st_ = bool(c["changed_vs_s5e"])
                    m8, m10 = st_ == r.get("changed_vs_s5e_lut8"), st_ == r.get("changed_vs_s5e_lut10")
                    key_ = "both" if m8 and m10 else "lut10 only" if m10 else "lut8 only" if m8 else "neither"
                    out["changed_vs_s5e_reading"][key_] = out["changed_vs_s5e_reading"].get(key_, 0) + 1
                    if key_ == "neither":
                        rep.fail(w, f"changed_vs_s5e {st_} vs recomputed lut8 {r.get('changed_vs_s5e_lut8')}, "
                                    f"lut10 {r.get('changed_vs_s5e_lut10')}")
                    elif key_ != "both":
                        out["changed_vs_s5e_reading_differs"].append(f"{scn}|{gname}|{c['dataset']}|{c['bound']}: "
                                                                      f"stored {st_} ({key_})")
        missing = set(mine) - {(c["dataset"], c["bound"]) for c in dg.get("choices", [])}
        if missing:
            rep.fail(where, f"choices not stored for {sorted(missing)}")
        out["groups"].append({"scenario": scn, "group": gname, "stored": True,
                              "choices": [{k_: v for k_, v in x.items()} for x in mine.values()]})
    # I recompute the labels
    labels = dict(dec.get("labels_if_gate_passed", {}))
    if dec.get("labels"):
        if dec["labels"] != labels:
            rep.fail("labels", "labels and labels_if_gate_passed differ")
    if not labels and dec.get("labels"):
        labels = dict(dec["labels"])
    expected = {}
    for (scn, b, dn), t in tally.items():
        key = f"{scn}|{b}|{dn}"
        q1 = f"CO_DESIGN_EXISTS_{t['co']}/{t['N']}; DELAY_SAFE_{t['safe']}/{t['co']}"
        q1_alt = f"CO_DESIGN_EXISTS_{t['co']}/{t['N']}; DELAY_SAFE_{t['safe']}/{t['N']}"
        q2 = f"CELL_ADVANTAGE_{t['cell']}/{t['N']}"
        q3, q3_alt = q3_labels(t)
        out["counts"][key] = {"Q1f": q1, "Q2f": q2, "Q3f": q3, "Q3f_without_s5e": q3_alt}
        expected[f"Q1f|{key}"] = (q1, q1_alt, "DELAY_SAFE over N")
        expected[f"Q2f|{key}"] = (q2, None, None)
        expected[f"Q3f|{key}"] = (q3, q3_alt, "without the S5e count")
    per_t = {}
    for (scn, b, dn, tgt), t in tally_t.items():
        key = f"{scn}|{b}|{dn}|{tgt:g}"
        q1 = f"CO_DESIGN_EXISTS_{t['co']}/{t['N']}; DELAY_SAFE_{t['safe']}/{t['co']}"
        q1_alt = f"CO_DESIGN_EXISTS_{t['co']}/{t['N']}; DELAY_SAFE_{t['safe']}/{t['N']}"
        q2 = f"CELL_ADVANTAGE_{t['cell']}/{t['N']}"
        q3, q3_alt = q3_labels(t)
        out["counts_per_target"][key] = {"Q1f": q1, "Q2f": q2, "Q3f": q3, "Q3f_without_s5e": q3_alt}
        per_t[(scn, b, dn, tgt)] = {"Q1f": (q1, q1_alt, "DELAY_SAFE over N"), "Q2f": (q2, None, None),
                                    "Q3f": (q3, q3_alt, "without the S5e count")}
    seen = set()
    for sk, v in labels.items():
        parts = sk.split("|")
        exp = None
        if len(parts) == 4:
            exp = expected.get(sk)
        elif len(parts) == 5:
            try:
                tg = float(parts[4].lstrip("tr"))
            except ValueError:
                tg = None
            if tg is not None:
                exp = per_t.get((parts[1], parts[2], parts[3], tg), {}).get(parts[0])
        if exp is None:
            rep.fail("labels", f"stored label {sk} not recomputed here")
            continue
        seen.add(sk if len(parts) == 4 else None)
        out["labels_compared"] += 1
        main, alt, alt_name = exp
        if v == main:
            out["label_readings"]["as recomputed"] = out["label_readings"].get("as recomputed", 0) + 1
        elif alt is not None and v == alt:
            out["label_readings"][alt_name] = out["label_readings"].get(alt_name, 0) + 1
        else:
            rep.fail("labels", f"{sk}: stored '{v}' vs recomputed '{main}'" + (f" (or '{alt}')" if alt else ""))
    if labels:
        for sk in expected:
            if sk not in seen:
                rep.fail("labels", f"{sk} not stored")
    return out


# --------------------------------------------------------------------------------------------- exclusions
def check_exclusions(S: Setup, C: Checker, groups: dict, sels: list, rep: Report) -> dict:
    """Which searches each exclusion applies to; whether it was met; agreement with the confirm records."""
    out = {"n": len(S.excluded), "applied_in_searches": 0, "unmatched": [], "per_entry": []}
    present = {(s["scenario"], s["group"]) for s in sels}
    for k_, raw in sorted(S.excluded.items(), key=lambda t: json.dumps(t[1])):
        scn, key, col, L = k_
        fam = key[0]
        factor = 1.10 if fam == "U" else 1.0
        match = [gn for (sc, gn) in present if sc == scn and groups[gn]["col"] == col
                 and round(factor * groups[gn]["target_lsb"], L_ROUND) == L]
        seen = C.excl_seen.get(k_, [])
        out["per_entry"].append({"entry": raw, "groups": match, "in_pools_of": seen})
        if not match:
            out["unmatched"].append(raw)
        if seen:
            out["applied_in_searches"] += 1
    if out["unmatched"]:
        rep.notes.append(f"{len(out['unmatched'])} exclusions match no group of selections.json (no effect here)")
    # I compare the exclusions with the exceeding conditions stored by the pool sign-off rounds (informational)
    conf = sorted(S.run.glob("confirm_r*.json"))
    if conf:
        rnd = int(S.state.get("round", -1))
        exc = {}
        for p in conf:
            try:
                r_ = int(p.stem.split("_r")[-1])
            except ValueError:
                continue
            for e in jload(p).get("exceeding", []):
                exc[(e[0], nkey(e[1]), e[2], round(float(e[3]), L_ROUND))] = r_
        mine = set(S.excluded)
        earlier = {k_ for k_, r_ in exc.items() if r_ < rnd} if rnd >= 0 else set(exc)
        out["confirm_records"] = {"files": [p.name for p in conf], "exceeding_total": len(exc),
                                  "exceeding_in_rounds_before_last": len(earlier),
                                  "excluded_not_exceeding": [S.excluded[k_] for k_ in sorted(mine - set(exc),
                                                                                              key=str)][:20],
                                  "exceeding_before_last_not_excluded": [list(k_) for k_ in
                                                                         sorted(earlier - mine, key=str)][:20],
                                  "equal": mine == earlier}
        if mine != earlier:
            rep.notes.append(f"exclusions ({len(mine)}) differ from the exceeding conditions of the confirm records "
                             f"before the last round ({len(earlier)})")
    return out


# --------------------------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, help="S5i-style or S5n-style run folder")
    ap.add_argument("--out", default=None, help="output path (default <run>/independent_check_selection.json)")
    ap.add_argument("--sel", default=None, help="selection folder name inside the run (default sel, or sel_smoke)")
    ap.add_argument("--edl-sample", type=int, default=24, help="(row, read tag) entries of edl.json recomputed")
    ap.add_argument("--mc-points", default="t0,grid25",
                    help="grid points (time keys) at which the S1 replica Monte Carlo is rerun; '' for none")
    ap.add_argument("--no-mc", action="store_true", help="skip the replica Monte Carlo rerun")
    args = ap.parse_args()
    run = Path(args.run)
    if not run.is_absolute():
        run = (Path.cwd() / run) if (Path.cwd() / run).exists() else ROOT / run
    out_p = Path(args.out) if args.out else run / "independent_check_selection.json"
    t_start = time.time()
    rep = Report()
    S = Setup(run, args.sel, rep)
    sel = S.sel
    sel_p = sel / "selections.json"
    if not sel_p.exists():
        print(f"{sel_p} does not exist yet")
        return 2
    sj = jload(sel_p)
    cfg_s1 = jload(ROOT / "experiments" / "S1_config.json")
    cfg_s1["reuse"]["s1_run"] = S.cfg5f["reuse"]["s1_run"]
    R = Records(S, rep)
    T = Terms(R.cfg4, R.cfg5f, S.r)
    print("terms ...", flush=True)
    mc_points = [] if args.no_mc else [x for x in args.mc_points.split(",") if x]
    terms = check_terms(sel, T, cfg_s1, rep, mc_points)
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
    edl = load_edl(sel)
    edl_chk = check_edl_sample(T, edl, args.edl_sample, rep)
    print(f"  {edl_chk.get('compared_entries', 0)} entries, worst {edl_chk.get('worst_rel_dev')}"
          f" ({edl_chk.get('seconds')} s)", flush=True)
    bj = jload(sel / "budget.json") if (sel / "budget.json").exists() else {}
    BE = BudgetEval(T, R, edl, bj, rep)
    C = Checker(R, BE, S.excluded, rep)
    print("R4f ...", flush=True)
    r4f = check_r4f(T, R, BE, rep)
    gate = (jload(sel / "decision.json").get("gate", {}) if (sel / "decision.json").exists() else {})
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
    # I take the groups of the selections (targets as present there)
    sels = sj.get("selections", [])
    targets = sorted({target_of(s["group"]) for s in sels})
    cfg_g = copy.deepcopy(R.cfg)
    cfg_g["groups"]["targets_lsb"] = targets
    groups = {g["name"]: g for g in LIB.group_defs(cfg_g, R.jcfg)}
    for s in sels:
        if s["group"] not in groups:
            rep.fail("groups", f"{s['group']} is not a group of the S4q definitions at targets {targets}")
    searches = []
    nodes = list(R.cfg5f["nodes"])
    for s in sels:
        scn, gname = s["scenario"], s["group"]
        if gname not in groups:
            continue
        g = groups[gname]
        Us = s.get("U") or {}
        for n in nodes:
            x = Us.get(n)
            if x is None:
                searches.append({"search": f"U {n}", "scenario": scn, "group": gname, "target_lsb": g["target_lsb"],
                                 "family": "U", "result": "pending (absent)"})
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
                                     "target_lsb": g["target_lsb"], "family": "M", "result": "pending (absent)"})
                    continue
                cap = C.e2(C.sp.index[nkey(ux["ks"])], scn)
                print(f"{scn} {gname} M {lab} ...", flush=True)
                searches.append(check_search(C, scn, g, f"M {lab}", "M", n, cap, nkey(ux["ks"]), x, rep))
    excl = check_exclusions(S, C, groups, sels, rep)
    delay = check_delay(R, sel, rep)
    arrays = check_arrays(C, R, sel, sels, rep)
    # I compare the work counters of selections.json with the stored records and the plan's budgets (totals over the
    # folder)
    bud = S.budgets
    e_new = jload(sel / "energy.json") if (sel / "energy.json").exists() else {}
    mc_new = jload(sel / "mc.json")["rows"] if (sel / "mc.json").exists() else []
    cells_new = jload(sel / "cells.json")["cells"] if (sel / "cells.json").exists() else []
    delay_new = jload(sel / "delay.json") if (sel / "delay.json").exists() else {}

    def capv(name):
        v = bud.get(name)
        return v if isinstance(v, (int, float)) else None
    work = {"n_exact_rows": [sj.get("n_exact_rows"), len(bj), capv("max_new_exact_rows")],
            "n_edl_rows": [sj.get("n_edl_rows"), len(edl), None],
            "n_delay_new": [sj.get("n_delay_new"), len(delay_new), capv("max_new_delay_cells")],
            "n_layouts_new": [sj.get("n_layouts_new"), len(cells_new), None],
            "n_e2_rows_new": [sj.get("n_e2_rows_new"), len(e_new), capv("max_new_energy_rows")],
            "mc_cellpoints_new": [None, len({(tuple(x["hw"]), x["pvt"]) for x in mc_new}),
                                  capv("max_new_mc_cellpoints")]}
    for name, (st_, mine, cap_) in work.items():
        if st_ is not None and st_ != mine:
            rep.notes.append(f"work counter {name}: selections.json {st_}, records {mine}")
        if cap_ is not None and mine > cap_:
            rep.fail("budgets", f"{name} {mine} exceeds the plan budget {cap_}")
    non_num = [k_ for k_, v in bud.items() if k_.startswith("max_") and not isinstance(v, (int, float))]
    if non_num:
        rep.notes.append(f"plan budgets not numeric (not compared): {non_num}")
    checked = [x for x in searches if not str(x.get("result", "")).startswith("pending")]
    by_reason, budget_by = {}, {}
    ff_tot, ff_tot_p = zero_cats(), zero_cats()
    per_stf = {}
    for x in checked:
        for k_, v in x.get("proved_failing_by_first_condition", {}).items():
            by_reason[k_] = by_reason.get(k_, 0) + v
        for k_, v in x.get("budget_failures_by", {}).items():
            budget_by[k_] = budget_by.get(k_, 0) + v
        key_ = f"{x['scenario']}|{x['target_lsb']:g}|{x['family']}"
        slot = per_stf.setdefault(key_, {"searches": 0, "rows_ahead": 0, "first_failing_condition": zero_cats(),
                                         "first_failing_condition_protocol_order": zero_cats(),
                                         "clipping_by": {"model_cutoff": 0, "monte_carlo": 0},
                                         "undecidable": 0, "meets": 0, "outcomes": {}})
        slot["searches"] += 1
        slot["rows_ahead"] += x.get("rows_examined", 0)
        slot["undecidable"] += x.get("counts", {}).get("undecidable", 0)
        slot["meets"] += x.get("counts", {}).get("meets", 0)
        slot["outcomes"][x["stored_status"]] = slot["outcomes"].get(x["stored_status"], 0) + 1
        for c_ in FIRST_FAIL_CATS:
            v1 = x.get("first_failing_condition", {}).get(c_, 0)
            v2 = x.get("first_failing_condition_protocol_order", {}).get(c_, 0)
            slot["first_failing_condition"][c_] += v1
            slot["first_failing_condition_protocol_order"][c_] += v2
            ff_tot[c_] += v1
            ff_tot_p[c_] += v2
        for c_, v in x.get("first_failing_clipping_by", {}).items():
            slot["clipping_by"][c_] += v
    st_counts = {}
    for x in checked:
        st_counts[x["stored_status"]] = st_counts.get(x["stored_status"], 0) + 1
    totals = {"searches": len(searches), "checked": len(checked), "pending": len(searches) - len(checked),
              "groups": len(sels), "targets_lsb": targets, "outcomes": st_counts,
              "rows_ahead": sum(x.get("rows_examined", 0) for x in checked),
              "rows_proved_failing": sum(x.get("counts", {}).get("proved_failing", 0) for x in checked),
              "rows_proved_failing_by_first_condition": by_reason,
              "first_failing_condition": ff_tot,
              "first_failing_condition_protocol_order": ff_tot_p,
              "first_fail_after_undecidable": sum(x.get("first_fail_after_undecidable", 0) for x in checked),
              "first_fail_after_undecidable_protocol_order": sum(
                  x.get("first_fail_after_undecidable_protocol_order", 0) for x in checked),
              "rows_where_the_two_orders_differ": sum(len(x.get("first_failing_order_differs", [])) for x in checked),
              "budget_failures_ahead_decided_by": budget_by,
              "rows_undecidable": sum(x.get("counts", {}).get("undecidable", 0) for x in checked),
              "rows_meeting_all_ahead": sum(x.get("counts", {}).get("meets", 0) for x in checked),
              "chosen_rows_passing_budget": sum(1 for x in checked if x.get("chosen", {}).get("conds", {})
                                                .get("budget") == "pass"),
              "chosen_rows_excluded": sum(1 for x in checked if x.get("chosen", {}).get("conds", {})
                                          .get("exclusion") == "fail"),
              "rows_delay_rejected": sum(len(x.get("delay_rejected_B_required", [])) for x in checked),
              "outcome_uncertain_searches": sum(1 for x in checked if x.get("result") == "undecidable rows"),
              "outcome_same_under_both_readings": sum(1 for x in checked
                                                      if x.get("outcome_same_under_both_readings")),
              "stored_rejected_lists_match": {},
              "exclusions": {"n": excl["n"], "met_in_a_pool": excl["applied_in_searches"],
                             "rows_ahead_failing_first_by_exclusion": ff_tot["exclusion"]},
              "budget_pairs_evaluated": len(C.bcache),
              "terms_compared": {"grid": len(T.grid), "times": terms.get("times_compared", 0),
                                 "q_prime": terms.get("q_prime_compared", 0),
                                 "e_rep": terms.get("e_rep_compared", 0),
                                 "e_rep_s5f": terms.get("terms_s5f", {}).get("e_rep_s5f_compared", 0),
                                 "R3f": r3f["compared"]},
              "edl_entries_compared": edl_chk.get("compared_entries", 0),
              "edl_values_compared": edl_chk.get("compared_values", 0),
              "r4f_exact_values": r4f["exact_values"], "r4f_with_ext_record": r4f["with_ext_record"],
              "array_choices_compared": arrays["choices_compared"], "array_blocks_compared": arrays["blocks_compared"],
              "labels_compared": arrays["labels_compared"],
              "values_compared_by_label": dict(sorted(rep.n_compared.items())),
              "values_compared": sum(rep.n_compared.values())}
    for x in checked:
        m = x.get("stored_rejected_matches")
        if m:
            totals["stored_rejected_lists_match"][m] = totals["stored_rejected_lists_match"].get(m, 0) + 1
    if not checked:
        rep.notes.append(f"no search checked (selections.json status {sj.get('status')})")
    passed = (not rep.failures and totals["rows_undecidable"] == 0 and totals["outcome_uncertain_searches"] == 0
              and bool(checked))
    out = {"check": "S5n R8n (selection check; extension of S5f R6f (a))", "run": relp(run), "sel": relp(sel),
           "pass": passed, "work_counters": work, "setup": {"sources": S.src, "smoke": S.smoke, "r": S.r,
                                                            "budgets": S.budgets, "state": S.state},
           "complete": totals["pending"] == 0 and sj.get("status") == "decided" and bool(checked),
           "run_status": sj.get("status"), "totals": totals,
           "first_failing_by_scenario_target_family": dict(sorted(per_stf.items())),
           "failures": rep.failures, "notes": rep.notes,
           "max_rel_dev": rep.max_dev, "terms": terms, "R3f": r3f, "edl": edl_chk, "R4f": r4f, "gate": gate_cmp,
           "exclusions": excl,
           "records": {"energy_rows_added": R.e2_source_counts, "energy_conflicts": R.e2_conflicts,
                       "mc_rows_added": R.mc_counts, "mc_duplicates_different": R.mc_duplicates_different,
                       "range_ext_sources": R.range_ext_sources,
                       "range_pairs": R.range_counts, "range_conflicts": R.range_conflicts[:50],
                       "n_range_conflicts": len(R.range_conflicts), "layout_conflicts": R.layout_conflicts,
                       "layouts_from_other_node": sorted(R.layout_by_other_node),
                       "not_evaluable": {kstr(k): v for k, v in R.failed.items()},
                       "budget_stats": BE.stats},
           "searches": searches, "delay": delay, "arrays": arrays,
           "interpretation": INTERPRETATION, "elapsed_s": round(time.time() - t_start, 1)}
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(out, indent=1, default=float, allow_nan=True) + "\n", encoding="utf-8")
    print(f"\nS5n R8n on {run.name}/{sel.name}: {'PASS' if passed else 'FAIL'} (run status {sj.get('status')}, "
          f"complete {out['complete']}) -> {relp(out_p)}")
    print(f"  searches {totals['searches']} (checked {totals['checked']}, pending {totals['pending']}; "
          f"{totals['outcomes']}); rows ahead {totals['rows_ahead']}: proved failing {totals['rows_proved_failing']}, "
          f"undecidable {totals['rows_undecidable']}, meeting all {totals['rows_meeting_all_ahead']}; chosen rows "
          f"passing the budget {totals['chosen_rows_passing_budget']}, chosen rows excluded "
          f"{totals['chosen_rows_excluded']}")
    print(f"  first failing (task order) {ff_tot}")
    print(f"  first failing (protocol order) {ff_tot_p}; rows where the orders differ "
          f"{totals['rows_where_the_two_orders_differ']}; after an undecidable condition "
          f"{totals['first_fail_after_undecidable']} (protocol order "
          f"{totals['first_fail_after_undecidable_protocol_order']}); budget failures by {budget_by}")
    for k_, v in sorted(per_stf.items()):
        print(f"  {k_}: {v['searches']} searches, {v['rows_ahead']} rows ahead, {v['first_failing_condition']} "
              f"(clipping by {v['clipping_by']})")
    for x in searches:
        c = x.get("counts", {})
        if x.get("result") != "pass":
            print(f"  {x['scenario']} {x['group']} {x['search']}: {x.get('stored_status', '')} -> {x['result']}"
                  + (f" (pool {x.get('pool_size')}, examined {x.get('rows_examined', '-')}, fail "
                     f"{c.get('proved_failing')}, undecidable {c.get('undecidable')})" if c else ""))
    print(f"  terms: grid {len(T.grid)}, times {terms.get('times_compared')}, q' {terms.get('q_prime_compared')}, "
          f"e_rep {terms.get('e_rep_compared')}, e_rep (terms_s5f) "
          f"{terms.get('terms_s5f', {}).get('e_rep_s5f_compared')}, R2f {terms.get('R2f')}, R3f {r3f['compared']} "
          f"(worst {r3f['worst_rel_dev']:.2g}), mc rerun {[(m['point'], m['identical']) for m in terms['mc_rerun']]}")
    print(f"  staleness part of q {terms.get('staleness_part_of_q')}; e_rep l16 {terms.get('e_rep_l16_range')} "
          f"(S5f {terms.get('e_rep_s5f_l16_range')})")
    print(f"  e_DL: {edl_chk.get('compared_entries')} entries ({edl_chk.get('compared_values')} values), worst "
          f"{edl_chk.get('worst_rel_dev')}")
    print(f"  R4f: {r4f['exact_values']} exact values, {r4f['with_ext_record']} with external range records "
          f"({r4f['ext_upper_compared']} upper), own-record bounds {r4f['own_bounds_compared']}, B at a stored point "
          f"{r4f['own_point_equal']}, records compared {r4f['vals_compared']}; worst lower excess "
          f"{r4f['worst_lower_excess']}, worst upper excess {r4f['worst_upper_excess']}")
    print(f"  exclusions: {excl['n']}, met in a pool {excl['applied_in_searches']}, unmatched {len(excl['unmatched'])}"
          f"; confirm records {excl.get('confirm_records', {}).get('equal')}")
    print(f"  budget pair decisions: {BE.stats}")
    print(f"  delay: {delay['keys']} keys, {delay['compared']} values; arrays: {arrays['choices_compared']} choices "
          f"({arrays['blocks_compared']} blocks), {arrays['labels_compared']} labels {arrays['label_readings']}; "
          f"changed_vs_s5e readings {arrays['changed_vs_s5e_reading']}")
    print(f"  gate: {gate_cmp}")
    print(f"  values compared {totals['values_compared']}; max rel dev: "
          + ", ".join(f"{k} {v:.2g}" for k, v in sorted(rep.max_dev.items())))
    for f_ in rep.failures[:60]:
        print("  FAIL", f_)
    for n_ in rep.notes[:30]:
        print("  note", n_)
    print(f"  elapsed {out['elapsed_s']} s")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
