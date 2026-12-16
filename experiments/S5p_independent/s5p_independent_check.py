"""S5p check R7p: independent check of the selections made under the S5i rule with the S5p leakage and footprint
conditions on the co-design searches.

I check, from the stored records of an S5p run folder:
  (a) every chosen co-design cell meets the leakage condition of the run's form on the stored post-layout records (I
      recompute the ratio from the stored leakage weights and compare it with the stored delay.leak record) and has a
      smaller footprint (S4q design-space area) than its baseline row;
  (b) every row ahead of a choice in the order of the rule, and every row of a co-design search without a choice,
      fails for a proved reason: a reason of the S5f / S5i rule as the S5n check R8n proves it from the stored records,
      the footprint (not smaller than the baseline), the nominal screen (my own nominal ratio above the screen limit
      by more than 1 %), or a stored post-layout leakage ratio above the leakage limit (post-layout rejections split
      into delay only, leakage only and both). Rows whose own nominal ratio lies within 1 % of the screen limit are
      counted as 'close'; a close row is proved by the screen only through the stored model weights of
      leak_model.json (stored ratio above the limit). I also count, per co-design search, the rows removed by the
      footprint alone and by the screen alone (rows that pass every earlier condition);
  (c) my own nominal weights against the stored model weights of leak_model.json, for every cell I compute in (b)
      and for at least 40 cells in total (padded with cells of leak_model.json chosen deterministically), within 1 %
      at every condition and both drift ends; skipped (and reported as skipped) when the run has no leak_model.json;
  (d) the baseline searches and every other condition as R8n checks them: I import the R8n check
      experiments/S5n_independent/s5n_selection_check.py unchanged and run its terms, R3f, e_DL, R4f, search,
      exclusion, delay-record and array checks; I wrap its Checker (pool, evaluate) and its first-failing-condition
      helper for the co-design searches only.

I wrote it from:
  - experiments/S5p_protocol.md and experiments/S5p_config.json (both drafts; the section "The leakage weight,
    exactly" defines the post-layout and the nominal weights and the two forms);
  - the R8n check experiments/S5n_independent/s5n_selection_check.py (imported, unchanged) and, for the way to wrap
    an earlier check, experiments/S5o_independent/s5o_independent_check.py;
  - experiments/S5a_protocol.md and experiments/S5a_config.json (conditions; the post-layout weight is the largest
    match-line current of a matched cell one LSB inside both bounds over 100 nA W/L of its lower pull-down);
  - the libraries experiments/S4q_noniso.py, experiments/S4_cell_system.py (pd_dict, inv_dict),
    experiments/S4j_pvt_extended.py (lib_of, parse_tag), experiments/S4n_system_pvt.py (load_all),
    experiments/E4_forest_system.py (a_uniform and the E4 configuration) and src/pcm_acam/spice_iv.py (run_netlist);
  - the stored records of results/S5p_each_20261216_0739_smoke, results/S5p_dev_each_20261216_0317,
    results/S5p_dev_life_20261216_0526, results/S5i_20261211_0436, results/S5n_20261213_1926, and the S5a / S5e
    records they build on.
I did not read, grep or import: experiments/S5p_leakage.py, experiments/S5p_leak_model.py, experiments/S5n_relaxed.py,
experiments/S5i_poolsignoff.py, experiments/S5f_reselect.py, experiments/S5f_terms.py.

    OMP_NUM_THREADS=1 python3 experiments/S5p_independent/s5p_independent_check.py --run results/S5p_<form>_<stamp>
        [--out <path>] [--sel sel|sel_smoke] [--selections <file>] [--leak-model <file>] [--n-compare 40]
        [--edl-sample 24] [--mc-points t0,grid25] [--no-mc]

--selections and --leak-model read those two records from other files (for planted-fault tests); everything else is
read from the run folder. Writes --out (default <run>/independent_check_s5p.json) and prints a summary; exit code 0 if
every part passes, 1 otherwise.

My own nominal weight (protocol, "The leakage weight, exactly"). For a cell (node, D, k, inverter, divider W and L),
a condition with programming point P and read point R, and a drift factor a (1 or a(1 y) of the uniform drift of E4):
  - V_sw(point): the gate voltage at which the nominal pull-down (S4 pd_dict(k)) carries 100 nA W/L at V_DS = VDD of
    the point: a 1 mV gate sweep of the device, then a sweep of +-2 mV in 10 uV steps around the estimate (root of
    log I - log I_sw by linear interpolation between the two bracketing points);
  - V_Y*(point): the input of the unloaded inverter (S4 inv_dict) at which its output equals V_sw(point): the same
    two-stage sweep of the inverter;
  - M_c(x) at a point: the gate voltage of the nominal divider (E4 divider device, W, L) with V_DS = V_sw(point) at
    which its current is c G(x) D, G(x) = g_lo + (g_hi - g_lo) x (E4 window): the same two-stage sweep of the device;
  - G_u(j) = I_div,P(M_1,P(theta_{j+2}), V_DS = V_Y*,P) / D: an operating point of the divider at P;
  - at R, one netlist per batch of operating points with the full branches solved by ngspice at DC: lower branch =
    PCM resistor 1 / (a G(theta_j)) from its supply to node X, divider from X to ground with its gate on the data
    line, pull-down with its gate at X and its drain at 0.75 VDD; upper branch = PCM resistor 1 / (a G_u(j)) from
    its supply to node Y, divider from Y to ground (gate on the data line), inverter (input Y, output Z, at VDD),
    pull-down with its gate at Z and its drain at 0.75 VDD. Supply node: supplies V_sw,R + D / a and V_Y*,R + D / a,
    data line M_1,R(theta_{j+1}); input remap: supplies V_sw,R + D and V_Y*,R + D, data line M_a,R(theta_{j+1});
  - weight_j = (I_pd,lower + I_pd,upper) / I_pd(V_sw,R), all at V_DS = 0.75 VDD of R (the reference pull-down in
    the same netlist); weight = max over j = 0..13.
No node voltage of a branch comes from an interpolated I-V surface: ngspice solves every branch.
"""

from __future__ import annotations

import argparse
import copy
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
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

R8N_PATH = ROOT / "experiments" / "S5n_independent" / "s5n_selection_check.py"


def _load_r8n():
    """The S5n selection check R8n as a module (its file is not changed)."""
    spec = importlib.util.spec_from_file_location("s5n_selection_check", R8N_PATH)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


R8 = _load_r8n()
LIB = R8.LIB

from pcm_acam.spice_iv import run_netlist  # noqa: E402
import S4_cell_system as S4  # noqa: E402
import S4j_pvt_extended as J  # noqa: E402
import S4n_system_pvt as N  # noqa: E402
import E4_forest_system as E4  # noqa: E402

PLAN = ROOT / "experiments" / "S5p_config.json"
# The conditions of the protocol: name -> (programming point P, read point R)
CONDITIONS = {"tt27": ("tt27", "tt27"), "ss27_m40_v162": ("ss27_v162", "ssm40_v162"),
              "ff27_85_v198": ("ff27_v198", "ff85_v198")}
ENDS = ("a1", "a1y")
N_LEVELS = 16                # theta_j = j / 15
J_RANGE = range(14)          # j = 0..13 (lower at j, upper at j + 2, input j + 1)
I_SW_PER_WL = 100e-9         # 100 nA W/L
VDS_FRAC = 0.75              # pull-down drain at 0.75 VDD for the weight
CLOSE = 0.01                 # rows within 1 % of the screen limit are 'close'
MODEL_TOL = 0.01             # (c): own nominal weights against leak_model.json
REC_TOL = 1e-9               # stored numbers against numbers recomputed from stored numbers
CHUNK = 300                  # instances per netlist
FORBIDDEN = ("S5p_leakage", "S5p_leak_model", "S5n_relaxed", "S5i_poolsignoff", "S5f_reselect", "S5f_terms")

INTERPRETATION = {
    "post_layout_weight": "field leak_weight of the delay records at '<condition>|<end>'; sources in this order "
                          "(first wins, conflicts above 1e-9 reported as failures): S5a decision.json per_cell, the "
                          "S5e delay.json, the run's selection-folder delay.json (the sources of the R8n delay metrics, "
                          "in R8n's order). Cross-check: leak_max_a / (100 nA W/L of the pull-down) of the S5a-format "
                          "results.jsonl records (base records, not the amendment reruns)",
    "forms": "each = max over the three conditions and the two ends of w_M / w_U; life = max over the conditions of "
             "max_end w_M / max_end w_U; the form of the run from <run>/s5p.json, else from the folder name "
             "(S5p_each_ / S5p_dev_each_ -> each, S5p_life_ / S5p_dev_life_ -> life)",
    "footprint": "co-design searches only: a row is a candidate only if its S4q design-space area is smaller than "
                 "that of the search's baseline row (strict); I drop the other rows from the pool and count them as "
                 "failing by footprint",
    "screen": "co-design searches only: own nominal ratio r in the form of the run, limit P = leak.prefilter of the "
              "plan; r > 1.01 P: the row fails the screen (proved); r < 0.99 P: it passes (the screen does not "
              "explain it); 0.99 P <= r <= 1.01 P: 'close', counted; for the reading of the walk a close row is "
              "decided by the stored model ratio from leak_model.json (> P fails, exact), and only that proves it; "
              "without leak_model.json it is decided from the records (a row with a delay record of the run or a "
              "stored rejection or choice passed the screen) and reported as 'close, not proved', which does not "
              "fail the check; with leak_model.json a close row whose stored ratio is <= P or whose cell is missing "
              "there, and that nothing else proves, fails the check. I compute the screen only for rows that no "
              "earlier condition (cap, clipping, budget, exclusion, footprint) fails",
    "footprint_alone": "rows dropped by the footprint that pass cap, clipping, budget and exclusion (base R8n "
                       "evaluation); screen alone: rows ahead that pass those and the footprint and fail the screen",
    "leak_condition": "co-design searches only, part of the delay comparison: a cell whose stored post-layout ratio "
                      "in the form of the run is above the limit fails; 'leak_weight' is added to its failing list "
                      "and the failure counts towards the delay budget as a delay rejection; missing weights make "
                      "the delay condition undecidable",
    "order": "R8n's level-wise reading of the rule (rows sorted by (area, E', key), delay budget per search); the "
             "first failing condition in the order cap, clipping, budget, exclusion, footprint, screen, delay (task "
             "order), and with the Monte Carlo clipping after the exclusion (protocol order); a delay failure whose "
             "failing list holds only 'leak_weight' is counted as 'leak_weight'",
    "nominal": "own netlists as described in the module docstring; conditions tt27 (tt27, tt27), ss27_m40_v162 "
               "(ss27_v162, ssm40_v162), ff27_85_v198 (ff27_v198, ff85_v198); models and temperatures from "
               "S4j lib_of / parse_tag; VDD 1.8 V unless the tag names it",
    "model_compare": "(c) relative deviation |own / stored - 1| <= 1 % for each of the six values of a cell",
    "chosen": "(a) stored delay.leak: 'ratio' {each, life} (smoke format) or 'worst' (dev format, the ratio in the "
              "form of the run); 'form' equal to the run's form; 'limit' equal to the plan; 'pass' true; recomputed "
              "ratios equal within 1e-9; the ratio in the run's form <= limit; area < baseline area; own nominal "
              "ratio not above the screen limit by more than 1 %",
}


def jload(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


relp = R8.relp
nkey = R8.nkey
kstr = R8.kstr


def ckey(cell) -> str:
    node, d, k, inv, w, l = cell
    return f"{node}|{float(d):g}|{float(k):g}|{inv}|{float(w):g}|{float(l):g}"


def cell_of(key_t) -> tuple:
    """(node, D, k, inverter, W, L) of a row key (family dropped)."""
    _, node, d, k, inv, w, l = key_t
    return (node, float(d), float(k), inv, float(w), float(l))


def ratio_of(wm: dict, wu: dict, form: str):
    """wm, wu: {condition: [w(a1), w(a1y)]}. None if a value is missing."""
    try:
        if form == "each":
            return max(wm[c][e] / wu[c][e] for c in CONDITIONS for e in range(2))
        return max(max(wm[c]) / max(wu[c]) for c in CONDITIONS)
    except (KeyError, TypeError, IndexError, ZeroDivisionError):
        return None


# --------------------------------------------------------------------------------------------- own nominal model
class Nominal:
    """My own nominal leakage weights (ngspice, one process at a time)."""

    def __init__(self, jcfg: dict, cfg4: dict, e3b: dict):
        self.jcfg, self.cfg4, self.e3b = jcfg, cfg4, e3b
        c = cfg4["circuit"]
        self.g_lo, self.g_hi = float(c["g_lo_us"]), float(c["g_hi_us"])
        self.vdd_nom = float(c["vdd"])
        self.div_dev = c["divider_device"]
        self.a1y = float(E4.a_uniform(float(cfg4["times_inference_s"]["1y"]), cfg4["pcm_model"]["t0"]))
        self.a_of = {"a1": 1.0, "a1y": self.a1y}
        self.vsw, self.vy, self.m, self.idiv = {}, {}, {}, {}
        self.weights = {}
        self.detail = {}
        self.n_netlists = 0
        self.seconds = 0.0
        self.fine_widened = 0
        self.stage_s = {}

    def G(self, x: float) -> float:
        return self.g_lo + (self.g_hi - self.g_lo) * x

    @staticmethod
    def theta(j: int) -> float:
        return j / (N_LEVELS - 1)

    def point(self, tag: str):
        corner, temp, vdd = J.parse_tag(tag)
        return J.lib_of(self.jcfg, corner), float(temp), (self.vdd_nom if vdd is None else float(vdd))

    def vdd(self, tag: str) -> float:
        return self.point(tag)[2]

    def head(self, tag: str, title: str) -> list:
        lib, temp, _ = self.point(tag)
        return [f"* {title} at {tag}", f'.include "{lib}"', f".temp {temp:g}"]

    def run(self, lines: list) -> dict:
        t = time.time()
        vec = run_netlist("\n".join(lines) + "\n")
        self.n_netlists += 1
        dt = time.time() - t
        self.seconds += dt
        title = lines[0][2:].split(" at ")[0]
        title = "branches" if title.startswith("branches") else title
        self.stage_s[title] = self.stage_s.get(title, 0.0) + dt
        return vec

    @staticmethod
    def dev(name: str, w: float, l: float) -> str:
        return f"sky130_fd_pr__{name} w={float(w):.6g} l={float(l):.6g}"

    def pd_dev(self, k: float) -> str:
        p = S4.pd_dict(k)
        return self.dev(p["device"], p["w_um"], p["l_um"])

    @staticmethod
    def i_sw(k: float) -> float:
        p = S4.pd_dict(k)
        return I_SW_PER_WL * p["w_um"] / p["l_um"]

    def inv_lines(self, nm: str, n: str, inp: str, out: str) -> list:
        d = S4.inv_dict(self.e3b, nm)
        return [f"xip{n} {out} {inp} vdd vdd {self.dev(d['p_dev'], d['wp'], d['lp'])}",
                f"xin{n} {out} {inp} 0 0 {self.dev(d['n_dev'], d['wn'], d['ln'])}"]

    @staticmethod
    def bracket(x: np.ndarray, f: np.ndarray):
        idx = np.nonzero(np.sign(f[:-1]) * np.sign(f[1:]) <= 0)[0]
        if idx.size == 0:
            return None
        m = int(idx[0])
        if f[m] == f[m + 1]:
            return float(x[m])
        return float(x[m] + (x[m + 1] - x[m]) * f[m] / (f[m] - f[m + 1]))

    def coarse(self, tag: str, title: str, groups: list, frag, sweep_node_lines: list, vmax: float, meas):
        """Common sweep 'vg' from 0 to vmax in 1 mV steps over instances (chunks); meas(vec, i) -> list of f arrays
        (one per target of instance i); returns {i: [root or None per target]}."""
        out = {}
        for c0 in range(0, len(groups), CHUNK):
            part = list(range(c0, min(len(groups), c0 + CHUNK)))
            lines = self.head(tag, title) + list(sweep_node_lines) + ["vg g 0 0"]
            for i in part:
                lines += frag(i)
            lines += [f".dc vg 0 {vmax:.6g} 0.001", ".end"]
            vec = self.run(lines)
            x = vec["v(g)"]
            for i in part:
                out[i] = [self.bracket(x, f) for f in meas(vec, i)]
        return out

    def fine(self, tag: str, title: str, ests: list, frag, meas, common: list):
        """Instance i has its control node u<i> = v(s) + ests[i]; s swept over +-2 mV in 10 uV steps (widened to
        +-20 mV and +-200 mV where no root is bracketed); meas(vec, i) -> f(s), root by linear interpolation."""
        out = [None] * len(ests)
        todo = list(range(len(ests)))
        for h, st in ((2e-4, 1e-5), (2e-3, 1e-4), (2e-2, 1e-3), (2e-1, 1e-2)):
            if not todo:
                break
            nxt = []
            for c0 in range(0, len(todo), CHUNK):
                part = todo[c0:c0 + CHUNK]
                lines = self.head(tag, title) + list(common) + ["vs s 0 0"]
                for i in part:
                    lines.append(f"bu{i} u{i} 0 v=v(s)+{ests[i]:.12g}")
                    lines += frag(i, f"u{i}")
                lines += [f".dc vs {-h:.9g} {h:.9g} {st:.9g}", ".end"]
                vec = self.run(lines)
                s = vec["v(s)"]
                for i in part:
                    r = self.bracket(s, meas(vec, i))
                    if r is None:
                        nxt.append(i)
                    else:
                        out[i] = ests[i] + r
            if nxt and h < 0.1:
                self.fine_widened += len(nxt)
            todo = nxt
        if todo:
            raise RuntimeError(f"{title} at {tag}: no root for {len(todo)} instances")
        return out

    # ---------------------------------------------------------------- V_sw
    def need_vsw(self, tag: str, ks) -> None:
        ks = sorted({float(k) for k in ks if (tag, float(k)) not in self.vsw})
        if not ks:
            return
        vdd = self.vdd(tag)

        def frag_c(i):
            return [f"vd{i} d{i} 0 {vdd:.9g}", f"xp{i} d{i} g 0 0 {self.pd_dev(ks[i])}"]

        def meas_c(vec, i):
            return [np.log(np.maximum(-vec[f"i(vd{i})"], 1e-30)) - math.log(self.i_sw(ks[i]))]
        co = self.coarse(tag, "pull-down sweep", ks, frag_c, [], vdd, meas_c)
        ests = []
        for i, k in enumerate(ks):
            if co[i][0] is None:
                raise RuntimeError(f"V_sw at {tag}, k = {k}: not reached")
            ests.append(co[i][0])

        def frag_f(i, u):
            return [f"vd{i} d{i} 0 {vdd:.9g}", f"xp{i} d{i} {u} 0 0 {self.pd_dev(ks[i])}"]

        def meas_f(vec, i):
            return np.log(np.maximum(-vec[f"i(vd{i})"], 1e-30)) - math.log(self.i_sw(ks[i]))
        for k, r in zip(ks, self.fine(tag, "pull-down fine", ests, frag_f, meas_f, [])):
            self.vsw[(tag, k)] = r

    # ---------------------------------------------------------------- V_Y*
    def need_vy(self, tag: str, pairs) -> None:
        pairs = sorted({(inv, float(k)) for inv, k in pairs if (tag, inv, float(k)) not in self.vy})
        if not pairs:
            return
        self.need_vsw(tag, [k for _, k in pairs])
        vdd = self.vdd(tag)
        invs = sorted({inv for inv, _ in pairs})

        def frag_c(i):
            return self.inv_lines(invs[i], str(i), "g", f"z{i}")

        def meas_c(vec, i):
            return [vec[f"v(z{i})"] - self.vsw[(tag, k)] for inv, k in pairs if inv == invs[i]]
        co = self.coarse(tag, "inverter transfer", invs, frag_c, [f"vdd vdd 0 {vdd:.9g}"], vdd, meas_c)
        ests = []
        for inv, k in pairs:
            i = invs.index(inv)
            r = co[i][[p for p in pairs if p[0] == inv].index((inv, k))]
            if r is None:
                raise RuntimeError(f"V_Y* at {tag}, {inv}, k = {k}: not reached")
            ests.append(r)

        def frag_f(i, u):
            return self.inv_lines(pairs[i][0], str(i), u, f"z{i}")

        def meas_f(vec, i):
            return vec[f"v(z{i})"] - self.vsw[(tag, pairs[i][1])]
        roots = self.fine(tag, "inverter fine", ests, frag_f, meas_f, [f"vdd vdd 0 {vdd:.9g}"])
        for p, r in zip(pairs, roots):
            self.vy[(tag,) + p] = r

    # ---------------------------------------------------------------- M_c(x): gate voltage of the divider
    def need_m(self, tag: str, reqs) -> None:
        """reqs: (W, L, vds, I) with I in A."""
        reqs = sorted({r for r in reqs if (tag,) + r not in self.m})
        if not reqs:
            return
        vdd = self.vdd(tag)
        grp = sorted({(w, l, v) for w, l, v, _ in reqs})
        tg = {g_: [r[3] for r in reqs if r[:3] == g_] for g_ in grp}

        def frag_c(i):
            w, l, v = grp[i]
            return [f"vd{i} d{i} 0 {v:.12g}", f"xd{i} d{i} g 0 0 {self.dev(self.div_dev, w, l)}"]

        def meas_c(vec, i):
            lc = np.log(np.maximum(-vec[f"i(vd{i})"], 1e-30))
            return [lc - math.log(I) for I in tg[grp[i]]]
        co = self.coarse(tag, "divider sweep", grp, frag_c, [], 1.4 * vdd, meas_c)
        ests = []
        for r in reqs:
            i = grp.index(r[:3])
            e = co[i][tg[grp[i]].index(r[3])]
            if e is None:
                raise RuntimeError(f"input map at {tag}: current {r[3]} not reached by divider {r[:3]}")
            ests.append(e)

        def frag_f(i, u):
            w, l, v, _ = reqs[i]
            return [f"vd{i} d{i} 0 {v:.12g}", f"xd{i} d{i} {u} 0 0 {self.dev(self.div_dev, w, l)}"]

        def meas_f(vec, i):
            return np.log(np.maximum(-vec[f"i(vd{i})"], 1e-30)) - math.log(reqs[i][3])
        for r, v in zip(reqs, self.fine(tag, "divider fine", ests, frag_f, meas_f, [])):
            self.m[(tag,) + r] = v

    # ---------------------------------------------------------------- I_div at an operating point
    def need_idiv(self, tag: str, reqs) -> None:
        """reqs: (W, L, vg, vds)."""
        reqs = sorted({r for r in reqs if (tag,) + r not in self.idiv})
        for c0 in range(0, len(reqs), CHUNK):
            part = reqs[c0:c0 + CHUNK]
            lines = self.head(tag, "divider operating points") + ["vdum dum 0 0"]
            for i, (w, l, vg, vds) in enumerate(part):
                lines += [f"vd{i} d{i} 0 {vds:.12g}", f"vg{i} g{i} 0 {vg:.12g}",
                          f"xd{i} d{i} g{i} 0 0 {self.dev(self.div_dev, w, l)}"]
            lines += [".dc vdum 0 0 1", ".end"]
            vec = self.run(lines)
            for i, r in enumerate(part):
                self.idiv[(tag,) + r] = float(-vec[f"i(vd{i})"][0])

    # ---------------------------------------------------------------- the weights
    def compute(self, cells) -> None:
        cells = sorted({c for c in cells if c not in self.weights})
        if not cells:
            return
        t0 = time.time()
        tags = sorted({t for pr in CONDITIONS.values() for t in pr})
        for tag in tags:
            self.need_vy(tag, [(c[3], c[2]) for c in cells])
        # input maps at P (levels j + 2) and at R (levels j + 1, c = 1 or a)
        mreq = {t: set() for t in tags}
        for cn, (P, R) in CONDITIONS.items():
            for (node, d, k, inv, w, l) in cells:
                for j in J_RANGE:
                    mreq[P].add((w, l, self.vsw[(P, k)], self.G(self.theta(j + 2)) * d * 1e-6))
                    for e in ENDS:
                        a = self.a_of[e]
                        c = a if node == "dac_remap" else 1.0
                        mreq[R].add((w, l, self.vsw[(R, k)], c * self.G(self.theta(j + 1)) * d * 1e-6))
        for t in tags:
            self.need_m(t, mreq[t])
        # upper conductances verified at P
        ireq = {t: set() for t in tags}
        for cn, (P, R) in CONDITIONS.items():
            for (node, d, k, inv, w, l) in cells:
                for j in J_RANGE:
                    mv = self.m[(P, w, l, self.vsw[(P, k)], self.G(self.theta(j + 2)) * d * 1e-6)]
                    ireq[P].add((w, l, mv, self.vy[(P, inv, k)]))
        for t in tags:
            self.need_idiv(t, ireq[t])
        # branches at R
        res = {}
        for cn, (P, R) in CONDITIONS.items():
            vdd = self.vdd(R)
            insts = []
            for cell in cells:
                node, d, k, inv, w, l = cell
                for e in ENDS:
                    a = self.a_of[e]
                    for j in J_RANGE:
                        mP = self.m[(P, w, l, self.vsw[(P, k)], self.G(self.theta(j + 2)) * d * 1e-6)]
                        gu = self.idiv[(P, w, l, mP, self.vy[(P, inv, k)])] / d * 1e6       # uS
                        glo = self.G(self.theta(j))
                        if node == "dac_remap":
                            dd, c = d, a
                        else:
                            dd, c = d / a, 1.0
                        vdl = self.m[(R, w, l, self.vsw[(R, k)], c * self.G(self.theta(j + 1)) * d * 1e-6)]
                        insts.append((cell, e, j, self.vsw[(R, k)] + dd, self.vy[(R, inv, k)] + dd,
                                      1.0 / (a * glo * 1e-6), 1.0 / (a * gu * 1e-6), vdl, gu))
            ks = sorted({c[2] for c in cells})
            iref = {}
            for c0 in range(0, len(insts), CHUNK):
                part = insts[c0:c0 + CHUNK]
                lines = self.head(R, f"branches {cn}") + [f"vdd vdd 0 {vdd:.9g}", "vdum dum 0 0",
                                                          f"vpd pdd 0 {VDS_FRAC * vdd:.9g}"]
                for ik, k in enumerate(ks):
                    lines += [f"vgr{ik} gr{ik} 0 {self.vsw[(R, k)]:.12g}", f"vdr{ik} dr{ik} 0 {VDS_FRAC * vdd:.9g}",
                              f"xr{ik} dr{ik} gr{ik} 0 0 {self.pd_dev(k)}"]
                for n, (cell, e, j, vlo, vup, rlo, rup, vdl, gu) in enumerate(part):
                    _, d, k, inv, w, l = cell
                    lines += [f"vl{n} sl{n} 0 {vlo:.12g}", f"rl{n} sl{n} x{n} {rlo:.12g}",
                              f"vu{n} su{n} 0 {vup:.12g}", f"ru{n} su{n} y{n} {rup:.12g}",
                              f"vdl{n} dl{n} 0 {vdl:.12g}",
                              f"xdl{n} x{n} dl{n} 0 0 {self.dev(self.div_dev, w, l)}",
                              f"xdu{n} y{n} dl{n} 0 0 {self.dev(self.div_dev, w, l)}"]
                    lines += self.inv_lines(inv, str(n), f"y{n}", f"z{n}")
                    lines += [f"vpl{n} pl{n} 0 {VDS_FRAC * vdd:.9g}", f"xpl{n} pl{n} x{n} 0 0 {self.pd_dev(k)}",
                              f"vpu{n} pu{n} 0 {VDS_FRAC * vdd:.9g}", f"xpu{n} pu{n} z{n} 0 0 {self.pd_dev(k)}"]
                lines += [".dc vdum 0 0 1", ".end"]
                vec = self.run(lines)
                for ik, k in enumerate(ks):
                    v = float(-vec[f"i(vdr{ik})"][0])
                    if k in iref and abs(iref[k] / v - 1) > 1e-9:
                        raise RuntimeError("reference pull-down current differs between netlists")
                    iref[k] = v
                for n, (cell, e, j, *_rest) in enumerate(part):
                    il = float(-vec[f"i(vpl{n})"][0])
                    iu = float(-vec[f"i(vpu{n})"][0])
                    res.setdefault((cell, cn, e), []).append((il + iu) / iref[cell[2]])
        for cell in cells:
            w = {cn: [max(res[(cell, cn, e)]) for e in ENDS] for cn in CONDITIONS}
            self.weights[cell] = w
        print(f"  nominal weights of {len(cells)} cells ({time.time() - t0:.0f} s, {self.n_netlists} netlists so far)",
              flush=True)


# --------------------------------------------------------------------------------------------- stored leak weights
class LeakRecords:
    """Post-layout leakage weights from the stored delay records."""

    def __init__(self, R, sel: Path, rep):
        self.w = {}          # key tuple -> {"cond|end": w}
        self.src = {}
        self.conflicts = []
        self.counts = {}
        ru = R.cfg5["reuse"]
        srcs = [("S5a", "per_cell", R8.rpath(ru["s5a_run"]) / "decision.json"),
                ("S5e", "delay", R.s5e_run / "delay.json"),
                ("run", "delay", sel / "delay.json")]
        for name, kind, p in srcs:
            n = 0
            if not p.exists():
                self.counts[name] = None
                continue
            if kind == "per_cell":
                items = []
                for c in jload(p).get("per_cell", []):
                    if c.get("leak_weight") is not None:
                        items.append((c["key"], f"{c['cond']}|{c['a_name']}", c["leak_weight"]))
            else:
                items = []
                for ks, ent in jload(p).items():
                    if ent.get("failed"):
                        continue
                    for pt, m in ent.get("metrics", {}).items():
                        if m.get("leak_weight") is not None:
                            items.append((ks, pt, m["leak_weight"]))
            for ks, pt, v in items:
                k = nkey(ks)
                slot = self.w.setdefault(k, {})
                if pt in slot:
                    if R8.rel_dev(slot[pt], float(v)) > REC_TOL:
                        self.conflicts.append(f"{kstr(k)} {pt}: {self.src[k]} {slot[pt]} vs {name} {v}")
                    continue
                slot[pt] = float(v)
                self.src.setdefault(k, name)
                n += 1
            self.counts[name] = n
        for c in self.conflicts:
            rep.fail("leak records", c)
        # cross-check against the S5a-format raw records (largest DC leakage over 100 nA W/L)
        self.raw_compared = 0
        self.raw_max_dev = 0.0
        self.raw_missing = 0
        self.raw_differ = []
        for name, p in (("S5a", R8.rpath(ru["s5a_run"]) / "results.jsonl"),
                        ("S5e", R.s5e_run / "s5a" / "results.jsonl"), ("run", sel / "s5a" / "results.jsonl")):
            if not p.exists():
                continue
            base = {}
            for line in p.read_text(encoding="utf-8").splitlines():
                if not line.strip():
                    continue
                r = json.loads(line)
                if r.get("kind") == "cell" and not r.get("amendment") and r.get("leak_max_a") is not None:
                    base[(r["key"], r["cond"], r["a_name"])] = r
            for (ks, cond, an), r in base.items():
                k = nkey(ks)
                pdd = S4.pd_dict(k[3])
                v = float(r["leak_max_a"]) / (I_SW_PER_WL * pdd["w_um"] / pdd["l_um"])
                if max(r.get("leak", [r["leak_max_a"]])) != r["leak_max_a"]:
                    rep.fail("leak records", f"{ks} {cond} {an}: leak_max_a is not the largest of the leak list")
                st = self.w.get(k, {}).get(f"{cond}|{an}")
                if st is None:
                    self.raw_missing += 1
                    continue
                d = R8.rel_dev(v, st)
                self.raw_compared += 1
                self.raw_max_dev = max(self.raw_max_dev, d)
                if d > 1e-6:
                    self.raw_differ.append(f"{ks} {cond}|{an} ({name}): stored {st}, raw over the design W/L {v}")
        # informational: some stored weights differ from leak_max_a over 100 nA x the design W/L of pd_dict by up to
        # about 1 % (consistent with the drawn, grid-snapped pull-down W/L in the denominator); I use the stored field
        if self.raw_differ:
            rep.notes.append(f"{len(self.raw_differ)} stored leak weights differ from leak_max_a / (100 nA W/L of "
                             f"pd_dict) by more than 1e-6 (largest {self.raw_max_dev:.3g}); the stored field is used")

    def per_cond(self, k: tuple):
        """{condition: [w(a1), w(a1y)]} or None."""
        s = self.w.get(k)
        if s is None:
            return None
        try:
            return {c: [s[f"{c}|{e}"] for e in ENDS] for c in CONDITIONS}
        except KeyError:
            return None


# --------------------------------------------------------------------------------------------- wrapped checker
class Checker7(R8.Checker):
    """R8n's checker with the S5p conditions on the co-design searches (footprint, screen, post-layout leakage)."""

    def __init__(self, R, BE, excluded, rep, form: str, limit: float, prefilter: float, nom: Nominal,
                 leak: LeakRecords, model: dict, evidence: set):
        super().__init__(R, BE, excluded, rep)
        self.form, self.limit, self.prefilter = form, limit, prefilter
        self.nom, self.leak, self.model, self.evidence = nom, leak, model, evidence
        self.u_area = None
        self.collect = False
        self.needed = set()
        self.evcache = {}
        self.footprint_dropped = {}
        self.screened = {}       # (row key, baseline key) -> screen record

    def pool(self, scn, g, fam, factor, node):
        idx, em, cmax, lim = super().pool(scn, g, fam, factor, node)
        if fam == "M" and self.u_area is not None:
            keep = [i for i in idx if self.sp.area[i] < self.u_area]
            kset = set(keep)
            self.footprint_dropped[(scn, g["name"], node, self.u_area)] = [i for i in idx if i not in kset]
            idx = keep
        return idx, em, cmax, lim

    def own_ratio(self, k: tuple, u: tuple):
        cm, cu = cell_of(k), cell_of(u)
        if cm not in self.nom.weights or cu not in self.nom.weights:
            return None
        return ratio_of(self.nom.weights[cm], self.nom.weights[cu], self.form)

    def model_ratio(self, k: tuple, u: tuple):
        if self.model is None:
            return None
        wm, wu = self.model.get(ckey(cell_of(k))), self.model.get(ckey(cell_of(u)))
        if wm is None or wu is None:
            return None
        return ratio_of(wm, wu, self.form)

    def screen(self, k: tuple, u: tuple):
        """(status, record); status pass / fail / pending."""
        r = self.own_ratio(k, u)
        if r is None:
            self.needed.add(cell_of(k))
            self.needed.add(cell_of(u))
            return "pending", {"own": None}
        rec = {"own": r, "model": self.model_ratio(k, u), "close": False, "proved": False}
        if r > self.prefilter * (1 + CLOSE):
            st = "fail"
            rec["proved"] = True
        elif r < self.prefilter * (1 - CLOSE):
            st = "pass"
        else:
            rec["close"] = True
            if rec["model"] is not None:
                st = "pass" if rec["model"] <= self.prefilter else "fail"
                rec["decided_by"] = "stored model"
                # a close row is proved only by the stored model weights (exact comparison)
                rec["proved"] = rec["model"] > self.prefilter
            else:
                st = "pass" if kstr(k) in self.evidence else "fail"
                rec["decided_by"] = "records of the run"
        self.screened[(kstr(k), kstr(u))] = dict(rec, status=st)
        return st, rec

    def leak_ratio(self, k: tuple, u: tuple):
        wm, wu = self.leak.per_cond(k), self.leak.per_cond(u)
        if wm is None or wu is None:
            return None
        return {"each": ratio_of(wm, wu, "each"), "life": ratio_of(wm, wu, "life")}

    def evaluate(self, i, scn, g, factor, cap, u_key):
        ck = (i, scn, g["name"], factor, cap, u_key, self.collect)
        if ck in self.evcache:
            return self.evcache[ck]
        e = super().evaluate(i, scn, g, factor, cap, u_key)
        if u_key is None:
            self.evcache[ck] = e
            return e
        k = self.sp.key_t[i]
        c0 = e["conds"]
        conds = {n: c0[n] for n in ("cap", "clipping", "budget", "exclusion")}
        ui = self.sp.index[u_key]
        conds["footprint"] = "pass" if self.sp.area[i] < self.sp.area[ui] else "fail"
        other_fail = any(v == "fail" for v in conds.values())
        if other_fail:
            conds["screen"] = "skipped"
        else:
            st, rec = self.screen(k, u_key)
            e["info"]["screen"] = rec
            conds["screen"] = "pass" if st == "pending" else st
            if st == "pending":
                e["info"]["screen_pending"] = True
        d = copy.deepcopy(e["info"]["delay"])
        dst = c0["delay"]
        if d.get("reason") == "delay":
            lr = self.leak_ratio(k, u_key)
            d["leak"] = lr
            if lr is None or lr[self.form] is None:
                if dst == "pass":
                    dst = "undecidable"
                d["leak_missing"] = True
            elif lr[self.form] > self.limit:
                d["failing"] = list(d["failing"]) + ["leak_weight"]
                dst = "fail"
        conds["delay"] = dst
        e["info"]["delay"] = d
        e["conds"] = conds
        vals = [v for v in conds.values() if v != "skipped"]
        e["overall"] = "fail" if "fail" in vals else ("undecidable" if "undecidable" in vals else "meets")
        non_delay = [v for c, v in conds.items() if c != "delay"]
        e["delay_rejected"] = conds["delay"] == "fail" and all(v == "pass" for v in non_delay)
        self.evcache[ck] = e
        return e


def first_fail7(e: dict, order: str = "task"):
    """R8n's first failing condition with footprint, screen and the leakage part of the delay condition."""
    c = e["conds"]
    clip_by = e["info"].get("clip_by")
    if order == "task":
        seq = ["cap", "clipping", "budget", "exclusion", "footprint", "screen", "delay"]
    else:
        seq = ["cap", "clip_model", "budget", "exclusion", "clip_mc", "footprint", "screen", "delay"]
    undec = False
    for name in seq:
        if name in ("clip_model", "clip_mc"):
            v = c.get("clipping")
            want = "model_cutoff" if name == "clip_model" else "monte_carlo"
            if v == "fail" and clip_by == want:
                return "clipping", undec
            if name == "clip_mc":
                undec = undec or v == "undecidable"
            continue
        v = c.get(name)
        if v is None:
            continue
        if v == "fail":
            if name == "cap":
                return "energy_cap", undec
            if name == "delay":
                d = e["info"]["delay"]
                return delay_cat(d), undec
            return name, undec
        undec = undec or v == "undecidable"
    return None, undec


def delay_cat(d: dict) -> str:
    """A failing delay condition: delay only, leakage only, both (or unbuildable / not evaluable)."""
    if d.get("reason") != "delay":
        return d["reason"]
    f = list(d.get("failing", []))
    has_leak = "leak_weight" in f
    has_delay = any(x != "leak_weight" for x in f)
    return "delay_and_leak" if (has_leak and has_delay) else ("leak_weight" if has_leak else "delay")


CATS7 = ("energy_cap", "clipping", "budget", "exclusion", "footprint", "screen", "delay", "leak_weight",
         "delay_and_leak", "unbuildable", "not_evaluable")


def zero_cats7() -> dict:
    return {c: 0 for c in CATS7}


# I replace these two helpers of the imported R8n module (its file stays unchanged); check_search calls them by name
R8.first_fail = first_fail7
R8.zero_cats = zero_cats7
R8.FIRST_FAIL_CATS = CATS7


# --------------------------------------------------------------------------------------------- (b): proofs per row
def proof_of(C: Checker7, e: dict) -> list:
    """The proved reasons of a failing row (may be empty)."""
    c = e["conds"]
    out = []
    for n in ("cap", "clipping", "budget", "exclusion", "footprint"):
        if c.get(n) == "fail":
            out.append({"cap": "energy_cap"}.get(n, n))
    if c.get("screen") == "fail" and e["info"].get("screen", {}).get("proved"):
        out.append("screen")
    if c.get("delay") == "fail":
        out.append(delay_cat(e["info"]["delay"]))
    return out


EARLIER = ("cap", "clipping", "budget", "exclusion")


def search_proofs(C: Checker7, scn, g, node, cap, u_key, stored) -> dict:
    """Rows ahead of the outcome (level-wise reading), their proofs, and the rows removed by the footprint alone and
    by the screen alone (rows that pass cap, clipping, budget and exclusion)."""
    idx, *_ = C.pool(scn, g, "M", 1.0, node)
    dropped = list(C.footprint_dropped.get((scn, g["name"], node, C.u_area), []))
    W = R8.walk_search(C, scn, g, 1.0, cap, u_key, idx)
    B, E = W["B"], W["E"]
    rows = list(B["examined"])
    out = {"status": B["status"], "rows": len(rows), "proved": 0, "by_reason": {}, "first_failing": {},
           "close": 0, "close_proved_by_model": 0, "close_proved_otherwise": 0, "close_rows": [],
           "unproved": [], "screen_proved": 0, "leak_proved": 0,
           "screen_alone": 0, "footprint_dropped": len(dropped),
           "footprint_alone": 0, "footprint_dropped_failing_earlier": 0, "footprint_dropped_earlier_undecidable": 0}
    for j in rows:
        e = E(j)
        pr = proof_of(C, e)
        sc = e["info"].get("screen") or {}
        c = e["conds"]
        ff = first_fail7(e)[0]
        out["first_failing"][str(ff)] = out["first_failing"].get(str(ff), 0) + 1
        if all(c.get(n) == "pass" for n in EARLIER + ("footprint",)) and c.get("screen") == "fail":
            out["screen_alone"] += 1
        if sc.get("close"):
            out["close"] += 1
            by_model = bool(sc.get("proved"))
            out["close_proved_by_model"] += int(by_model)
            other = [x for x in pr if x != "screen"]
            out["close_proved_otherwise"] += int(bool(other))
            out["close_rows"].append({"ks": C.sp.keys[j], "own": sc.get("own"), "model": sc.get("model"),
                                      "screen": c.get("screen"), "proved_by_model": by_model,
                                      "other_proofs": other})
        if pr:
            out["proved"] += 1
            out["by_reason"][pr[0]] = out["by_reason"].get(pr[0], 0) + 1
            out["screen_proved"] += int("screen" in pr)
            out["leak_proved"] += int(any(x in ("leak_weight", "delay_and_leak") for x in pr))
        else:
            out["unproved"].append({"ks": C.sp.keys[j], "conds": c, "screen": sc})
    for i in dropped:
        e = C.evaluate(i, scn, g, 1.0, cap, None)
        st = [e["conds"][n] for n in EARLIER]
        if "fail" in st:
            out["footprint_dropped_failing_earlier"] += 1
        elif "undecidable" in st:
            out["footprint_dropped_earlier_undecidable"] += 1
        else:
            out["footprint_alone"] += 1
    return out


# --------------------------------------------------------------------------------------------- main
def form_of(run: Path, notes: list) -> tuple:
    p = run / "s5p.json"
    if p.exists():
        d = jload(p)
        return d.get("form"), "s5p.json"
    n = run.name
    for f in ("each", "life"):
        if n.startswith(f"S5p_{f}_") or n.startswith(f"S5p_dev_{f}_"):
            notes.append(f"no s5p.json: form '{f}' from the folder name")
            return f, "folder name"
    raise SystemExit(f"{run}: the form is neither in s5p.json nor in the folder name")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--sel", default=None)
    ap.add_argument("--selections", default=None, help="read selections.json from this file instead")
    ap.add_argument("--leak-model", default=None, help="read leak_model.json from this file instead")
    ap.add_argument("--n-compare", type=int, default=40, help="cells compared with leak_model.json at least")
    ap.add_argument("--edl-sample", type=int, default=24)
    ap.add_argument("--mc-points", default="t0,grid25")
    ap.add_argument("--no-mc", action="store_true")
    args = ap.parse_args()
    for m in sys.modules:
        if any(f in m for f in FORBIDDEN):
            raise SystemExit(f"module {m} is loaded; this check must not use it")
    run = Path(args.run)
    if not run.is_absolute():
        run = (Path.cwd() / run) if (Path.cwd() / run).exists() else ROOT / run
    out_p = Path(args.out) if args.out else run / "independent_check_s5p.json"
    t_start = time.time()
    rep = R8.Report()
    notes = rep.notes
    plan = jload(PLAN)
    limit, prefilter = float(plan["leak"]["limit"]), float(plan["leak"]["prefilter"])
    form, form_src = form_of(run, notes)
    s5p_meta = jload(run / "s5p.json") if (run / "s5p.json").exists() else {}
    if s5p_meta.get("records_from"):
        notes.append(f"records copied from {s5p_meta['records_from']} (s5p.json records_from); everything is read "
                     f"from this run folder, and no delay record is assumed to be made in this run")
    if form not in ("each", "life"):
        rep.fail("form", f"unknown form {form}")
    pu = run / "s5p_config_used.json"
    if pu.exists():
        cu = jload(pu)
        for f_ in ("limit", "prefilter"):
            if float(cu.get("leak", {}).get(f_, math.nan)) != float(plan["leak"][f_]):
                rep.fail("plan", f"s5p_config_used.json leak.{f_} {cu.get('leak', {}).get(f_)} vs the plan "
                                 f"{plan['leak'][f_]}")
        diff = sorted(k_ for k_ in set(cu) | set(plan) if cu.get(k_) != plan.get(k_))
        if diff:
            notes.append(f"s5p_config_used.json differs from experiments/S5p_config.json in {diff}")
    S = R8.Setup(run, args.sel, rep)
    sel = S.sel
    sel_p = Path(args.selections) if args.selections else sel / "selections.json"
    sj = jload(sel_p)
    lm_p = Path(args.leak_model) if args.leak_model else run / "leak_model.json"
    lm = jload(lm_p) if lm_p.exists() else None
    model = None
    if lm is not None:
        model = lm["weights"]
        if {k_: tuple(v) for k_, v in lm.get("conditions", {}).items()} != CONDITIONS:
            rep.fail("leak_model.json", f"conditions {lm.get('conditions')} differ from the protocol {CONDITIONS}")
        if list(lm.get("ends", [])) != list(ENDS):
            rep.fail("leak_model.json", f"ends {lm.get('ends')}")
    # the conditions of the protocol against the S5a plan
    s5a_conds = {c["name"]: c for c in jload(ROOT / "experiments" / "S5a_config.json")["conditions"]}
    for cn, (P, Rr) in CONDITIONS.items():
        c = s5a_conds.get(cn)
        cp, tp, vp = J.parse_tag(P)
        cr, tr, vr = J.parse_tag(Rr)
        if c is None or (c["corner"], c["t_p"], c["t_r"]) != (cp, tp, tr) or cr != cp or \
                abs(float(c["vdd"]) - (vr or 1.8)) > 1e-12 or abs(float(c["vdd"]) - (vp or 1.8)) > 1e-12:
            rep.fail("conditions", f"{cn}: protocol ({P}, {Rr}) vs S5a plan {c}")
    cfg_s1 = jload(ROOT / "experiments" / "S1_config.json")
    cfg_s1["reuse"]["s1_run"] = S.cfg5f["reuse"]["s1_run"]
    R = R8.Records(S, rep)
    T = R8.Terms(R.cfg4, R.cfg5f, S.r)
    print("terms ...", flush=True)
    mc_points = [] if args.no_mc else [x for x in args.mc_points.split(",") if x]
    terms = R8.check_terms(sel, T, cfg_s1, rep, mc_points)
    for name, d in R.range_a.items():
        for combo, v in d.items():
            for k_ in ("1y", "1d", "30d"):
                if k_ in v:
                    rep.dev("range_a_named", T.a_named[k_], v[k_], f"range.json a {name} {combo} {k_}", R8.TERM_TOL)
    r3f = R8.check_r3f(T, cfg_s1, rep)
    edl = R8.load_edl(sel)
    edl_chk = R8.check_edl_sample(T, edl, args.edl_sample, rep)
    bj = jload(sel / "budget.json") if (sel / "budget.json").exists() else {}
    BE = R8.BudgetEval(T, R, edl, bj, rep)
    print("R4f ...", flush=True)
    r4f = R8.check_r4f(T, R, BE, rep)
    leak = LeakRecords(R, sel, rep)
    _, jcfg, cfg4, e3b, _, _ = N.load_all()
    nom = Nominal(jcfg, cfg4, e3b)
    # evidence that a row passed the screen: a delay record of the run or a stored rejection / choice
    evidence = set()
    dj = jload(sel / "delay.json") if (sel / "delay.json").exists() else {}
    evidence |= {kstr(nkey(ks)) for ks in dj}
    sels = sj.get("selections", [])
    for s in sels:
        for x in (s.get("M") or {}).values():
            if isinstance(x, dict):
                if "ks" in x:
                    evidence.add(kstr(nkey(x["ks"])))
                for r_ in x.get("rejected_before", x.get("rejected", [])) or []:
                    if isinstance(r_, dict) and r_.get("ks"):
                        evidence.add(kstr(nkey(r_["ks"])))
    C = Checker7(R, BE, S.excluded, rep, form, limit, prefilter, nom, leak, model, evidence)
    targets = sorted({R8.target_of(s["group"]) for s in sels})
    cfg_g = copy.deepcopy(R.cfg)
    cfg_g["groups"]["targets_lsb"] = targets
    groups = {g["name"]: g for g in LIB.group_defs(cfg_g, R.jcfg)}
    nodes = list(R.cfg5f["nodes"])
    # the co-design searches of the selections
    msearch = []
    for s in sels:
        scn, gname = s["scenario"], s["group"]
        if gname not in groups:
            rep.fail("groups", f"{gname} not a group of the S4q definitions")
            continue
        g = groups[gname]
        Us = s.get("U") or {}
        Ms = s.get("M") or {}
        for u in nodes:
            ux = Us.get(u)
            avail = (isinstance(ux, dict) and "ks" in ux and ux.get("status") != "unbuildable"
                     and R.available_baseline(ux["ks"]))
            if not avail:
                continue
            for n in nodes:
                x = Ms.get(f"{u}>{n}")
                if x is None:
                    continue
                ukey = nkey(ux["ks"])
                msearch.append((scn, g, u, n, ux, x, ukey))
    # I collect the cells whose screen is needed: walks with an unknown screen read as pass, until nothing new
    print("nominal weights ...", flush=True)
    sink = R8.Report()
    for it in range(20):
        C.collect = True
        C.evcache.clear()
        C.rep = sink
        before = set(C.needed)
        for (scn, g, u, n, ux, x, ukey) in msearch:
            C.needed.add(cell_of(ukey))
            C.u_area = C.sp.area[C.sp.index[ukey]]
            cap = C.e2(C.sp.index[ukey], scn)
            idx, *_ = C.pool(scn, g, "M", 1.0, n)
            W = R8.walk_search(C, scn, g, 1.0, cap, ukey, idx)
            if "ks" in x and nkey(x["ks"]) in C.sp.index:
                W["E"](C.sp.index[nkey(x["ks"])])
            C.u_area = None
        new = C.needed - set(nom.weights)
        if not new:
            break
        nom.compute(new)
        if C.needed == before and not new:
            break
    C.collect = False
    C.evcache.clear()
    C.rep = rep
    C.excl_seen = {}
    C.footprint_dropped = {}
    C.screened = {}
    # (d): the R8n search checks (U searches unchanged; M searches with the S5p conditions)
    searches = []
    for s in sels:
        scn, gname = s["scenario"], s["group"]
        if gname not in groups:
            continue
        g = groups[gname]
        Us = s.get("U") or {}
        for n in nodes:
            x = Us.get(n)
            if x is None:
                searches.append({"search": f"U {n}", "scenario": scn, "group": gname, "family": "U",
                                 "result": "pending (absent)"})
                continue
            print(f"{scn} {gname} U {n} ...", flush=True)
            searches.append(R8.check_search(C, scn, g, f"U {n}", "U", n, math.inf, None, x, rep))
        Ms = s.get("M") or {}
        for u in nodes:
            ux = Us.get(u)
            avail = (isinstance(ux, dict) and "ks" in ux and ux.get("status") != "unbuildable"
                     and R.available_baseline(ux["ks"]))
            for n in nodes:
                lab = f"{u}>{n}"
                x = Ms.get(lab)
                if not avail:
                    if isinstance(x, dict) and ("ks" in x or x.get("status") in ("none", "none_within_budget")):
                        rep.fail(f"{scn}|{gname}|M {lab}", "co-design search stored for a baseline that is not "
                                                           "available")
                    continue
                if x is None:
                    searches.append({"search": f"M {lab}", "scenario": scn, "group": gname, "family": "M",
                                     "result": "pending (absent)"})
                    continue
                ukey = nkey(ux["ks"])
                C.u_area = C.sp.area[C.sp.index[ukey]]
                cap = C.e2(C.sp.index[ukey], scn)
                print(f"{scn} {gname} M {lab} ...", flush=True)
                r = R8.check_search(C, scn, g, f"M {lab}", "M", n, cap, ukey, x, rep)
                r["baseline"] = ux["ks"]
                r["baseline_area"] = float(C.u_area)
                r["footprint_dropped"] = len(C.footprint_dropped.get((scn, gname, n, C.u_area), []))
                r["r7p"] = search_proofs(C, scn, g, n, cap, ukey, x) if r.get("stored_status") in (
                    "chosen", "none", "none_within_budget") else None
                C.u_area = None
                searches.append(r)
    excl = R8.check_exclusions(S, C, groups, sels, rep)
    delay = R8.check_delay(R, sel, rep)
    arrays = R8.check_arrays(C, R, sel, sels, rep)
    r8n_failures = list(rep.failures)
    # (a): the chosen co-design cells
    part_a = {"chosen": 0, "ratio_compared": 0, "max_rel_dev": 0.0, "worst_ratio_in_form": None, "failures": [],
              "rows": []}
    for (scn, g, u, n, ux, x, ukey) in msearch:
        if "ks" not in x:
            continue
        where = f"{scn}|{g['name']}|M {u}>{n}"
        k = nkey(x["ks"])
        part_a["chosen"] += 1
        fails = []
        lr = C.leak_ratio(k, ukey)
        sl = (x.get("delay") or {}).get("leak")
        i, ui = C.sp.index.get(k), C.sp.index[ukey]
        row = {"where": where, "ks": x["ks"], "baseline": ux["ks"], "recomputed": lr, "stored": sl}
        if i is None:
            fails.append("chosen row not in the space")
        else:
            row["area"], row["baseline_area"] = float(C.sp.area[i]), float(C.sp.area[ui])
            if not C.sp.area[i] < C.sp.area[ui]:
                fails.append(f"footprint {C.sp.area[i]} not smaller than the baseline {C.sp.area[ui]}")
            own = C.own_ratio(k, ukey)
            row["own_nominal_ratio"] = own
            row["model_ratio"] = C.model_ratio(k, ukey)
            if own is None:
                fails.append("own nominal ratio not computed")
            elif own > prefilter * (1 + CLOSE):
                fails.append(f"own nominal ratio {own:.4f} above the screen limit {prefilter} by more than 1 %")
            elif own > prefilter:
                notes.append(f"{where}: chosen row with own nominal ratio {own:.4f} within 1 % above the screen limit")
            if row["model_ratio"] is not None and row["model_ratio"] > prefilter:
                fails.append(f"stored model ratio {row['model_ratio']:.4f} above the screen limit")
        if lr is None:
            fails.append("post-layout leakage weights missing")
        else:
            rf = lr[form]
            part_a["worst_ratio_in_form"] = rf if part_a["worst_ratio_in_form"] is None else max(
                part_a["worst_ratio_in_form"], rf)
            if not rf <= limit:
                fails.append(f"post-layout ratio ({form}) {rf} above the limit {limit}")
            if not isinstance(sl, dict):
                fails.append("no stored delay.leak record")
            else:
                if sl.get("form") != form:
                    fails.append(f"stored form {sl.get('form')} vs the run's {form}")
                if sl.get("limit") is None or float(sl["limit"]) != limit:
                    fails.append(f"stored limit {sl.get('limit')} vs the plan {limit}")
                if sl.get("pass") is not True:
                    fails.append("stored pass is not true")
                pairs = []
                if isinstance(sl.get("ratio"), dict):
                    pairs = [(f_, lr[f_], sl["ratio"].get(f_)) for f_ in ("each", "life")]
                elif "worst" in sl:
                    pairs = [(form, lr[form], sl["worst"])]
                    row["stored_format"] = "dev (worst)"
                else:
                    fails.append("stored delay.leak has neither ratio nor worst")
                for f_, mine, st in pairs:
                    d = R8.rel_dev(mine, st)
                    part_a["ratio_compared"] += 1
                    part_a["max_rel_dev"] = max(part_a["max_rel_dev"], d if math.isfinite(d) else 1e300)
                    if d > REC_TOL:
                        fails.append(f"ratio {f_}: recomputed {mine} vs stored {st}")
        row["pass"] = not fails
        part_a["rows"].append(row)
        for f_ in fails:
            part_a["failures"].append(f"{where}: {f_}")
    # (b)
    mres = [x for x in searches if x.get("family") == "M" and x.get("r7p")]
    part_b = {"searches": len(mres), "searches_with_choice": sum(1 for x in mres if x["stored_status"] == "chosen"),
              "rows_ahead": sum(x["r7p"]["rows"] for x in mres),
              "rows_proved": sum(x["r7p"]["proved"] for x in mres),
              "rows_dropped_by_footprint": sum(int(x.get("footprint_dropped") or 0) for x in mres
                                               if x["stored_status"] != "chosen"),
              "rows_dropped_by_footprint_all_searches": sum(int(x.get("footprint_dropped") or 0) for x in mres),
              "proved_by_first_reason": {}, "screen_proved": sum(x["r7p"]["screen_proved"] for x in mres),
              "leak_proved": sum(x["r7p"]["leak_proved"] for x in mres),
              "close": sum(x["r7p"]["close"] for x in mres),
              "close_proved_by_model": sum(x["r7p"]["close_proved_by_model"] for x in mres),
              "close_proved_otherwise": sum(x["r7p"]["close_proved_otherwise"] for x in mres),
              "footprint_alone": sum(x["r7p"]["footprint_alone"] for x in mres),
              "footprint_dropped_failing_earlier": sum(x["r7p"]["footprint_dropped_failing_earlier"] for x in mres),
              "footprint_dropped_earlier_undecidable": sum(x["r7p"]["footprint_dropped_earlier_undecidable"]
                                                           for x in mres),
              "screen_alone": sum(x["r7p"]["screen_alone"] for x in mres),
              "first_failing": {},
              "per_search": [{"search": f"{x['scenario']}|{x['group']}|{x['search']}", "status": x["stored_status"],
                              "rows_ahead": x["r7p"]["rows"], "proved_by_first_reason": x["r7p"]["by_reason"],
                              "footprint_dropped": x["r7p"]["footprint_dropped"],
                              "footprint_alone": x["r7p"]["footprint_alone"],
                              "screen_alone": x["r7p"]["screen_alone"], "close": x["r7p"]["close"]}
                             for x in mres],
              "close_rows": [dict(c, search=f"{x['scenario']}|{x['group']}|{x['search']}") for x in mres
                             for c in x["r7p"]["close_rows"]],
              "unproved": [dict(c, search=f"{x['scenario']}|{x['group']}|{x['search']}") for x in mres
                           for c in x["r7p"]["unproved"]],
              "screen_computed_pairs": len(C.screened),
              "screen_failing_pairs": sum(1 for v in C.screened.values() if v["status"] == "fail"),
              "screen_close_pairs": sum(1 for v in C.screened.values() if v["close"])}
    for x in mres:
        for k_, v in x["r7p"]["by_reason"].items():
            part_b["proved_by_first_reason"][k_] = part_b["proved_by_first_reason"].get(k_, 0) + v
        for k_, v in x["r7p"]["first_failing"].items():
            part_b["first_failing"][k_] = part_b["first_failing"].get(k_, 0) + v
    part_b["close_unproved"] = [c for c in part_b["unproved"] if (c.get("screen") or {}).get("close")]
    part_b["unproved_not_close"] = [c for c in part_b["unproved"] if not (c.get("screen") or {}).get("close")]
    m_fail = [f_ for f_ in r8n_failures if "|M " in f_.split(":")[0]]
    u_fail = [f_ for f_ in r8n_failures if f_ not in m_fail]
    part_b["search_check_failures"] = m_fail
    # (c)
    part_c = {"skipped": model is None, "cells_computed": len(nom.weights), "cells_compared": 0, "values_compared": 0,
              "max_rel_dev": 0.0, "worst_cell": None, "over_tolerance": [], "not_in_model": [], "padded": 0}
    if model is not None:
        need = args.n_compare - sum(1 for c in nom.weights if ckey(c) in model)
        if need > 0:
            have = {ckey(c) for c in nom.weights}
            cand = sorted(k_ for k_ in model if k_ not in have)
            step = max(1, len(cand) // need) if cand else 1
            pad = []
            for k_ in cand[::step][:need]:
                p_ = k_.split("|")
                pad.append((p_[0], float(p_[1]), float(p_[2]), p_[3], float(p_[4]), float(p_[5])))
            print(f"padding (c) with {len(pad)} cells of leak_model.json ...", flush=True)
            nom.compute(pad)
            part_c["padded"] = len(pad)
        for c in sorted(nom.weights):
            st = model.get(ckey(c))
            if st is None:
                part_c["not_in_model"].append(ckey(c))
                continue
            part_c["cells_compared"] += 1
            worst = 0.0
            for cn in CONDITIONS:
                for e in range(2):
                    d = abs(nom.weights[c][cn][e] / float(st[cn][e]) - 1.0)
                    part_c["values_compared"] += 1
                    worst = max(worst, d)
                    if d > MODEL_TOL:
                        part_c["over_tolerance"].append({"cell": ckey(c), "cond": cn, "end": ENDS[e],
                                                         "own": nom.weights[c][cn][e], "stored": st[cn][e]})
            if worst > part_c["max_rel_dev"]:
                part_c["max_rel_dev"], part_c["worst_cell"] = worst, ckey(c)
        part_c["cells_computed"] = len(nom.weights)
        devs = []
        for c in nom.weights:
            st = model.get(ckey(c))
            if st is not None:
                devs += [nom.weights[c][cn][e] / float(st[cn][e]) - 1.0 for cn in CONDITIONS for e in range(2)]
        if devs:
            part_c["signed_dev_range"] = [min(devs), max(devs)]
            part_c["signed_dev_median"] = float(np.median(devs))
    # pass flags
    checked = [x for x in searches if not str(x.get("result", "")).startswith("pending")]
    pending = len(searches) - len(checked)
    pass_a = not part_a["failures"]
    # a close row not proved by the stored model weights fails the check if the run has leak_model.json; without it
    # (dev folders) it is reported as 'close, not proved'
    pass_b = (not part_b["unproved_not_close"] and not m_fail
              and not (model is not None and part_b["close_unproved"])
              and all(x.get("result") == "pass" for x in checked if x.get("family") == "M"))
    pass_b_strict = pass_b and not part_b["close_unproved"]
    pass_c = None if model is None else (not part_c["over_tolerance"] and part_c["cells_compared"] >= args.n_compare)
    pass_d = (not u_fail and all(x.get("result") == "pass" for x in checked if x.get("family") == "U")
              and bool(checked))
    for f_ in part_a["failures"]:
        rep.fail("R7p (a)", f_)
    for c in part_b["unproved_not_close"]:
        rep.fail("R7p (b)", f"{c['search']}: row {c['ks']} ahead not proved failing")
    for c in part_b["close_unproved"]:
        if model is not None:
            rep.fail("R7p (b)", f"{c['search']}: close row {c['ks']} not proved by the stored model weights "
                                f"(own {c['screen'].get('own')}, stored {c['screen'].get('model')})")
        else:
            notes.append(f"{c['search']}: close row {c['ks']}, not proved (no leak_model.json)")
    for c in part_c["over_tolerance"][:50]:
        rep.fail("R7p (c)", f"{c['cell']} {c['cond']} {c['end']}: own {c['own']} vs stored {c['stored']}")
    if model is not None and part_c["cells_compared"] < args.n_compare:
        rep.fail("R7p (c)", f"only {part_c['cells_compared']} cells compared")
    passed = bool(pass_a and pass_b and (pass_c is not False) and pass_d)
    totals = {"searches": len(searches), "checked": len(checked), "pending": pending,
              "searches_U": sum(1 for x in checked if x.get("family") == "U"),
              "searches_M": sum(1 for x in checked if x.get("family") == "M"),
              "outcomes": {}, "rows_ahead_U": sum(x.get("rows_examined", 0) for x in checked if x["family"] == "U"),
              "rows_ahead_M": sum(x.get("rows_examined", 0) for x in checked if x["family"] == "M"),
              "values_compared_r8n": sum(rep.n_compared.values())}
    for x in checked:
        totals["outcomes"][f"{x['family']} {x['stored_status']}"] = totals["outcomes"].get(
            f"{x['family']} {x['stored_status']}", 0) + 1
    out = {"check": "S5p R7p (independent check; on top of the S5n selection check R8n)", "run": relp(run),
           "sel": relp(sel), "selections_file": relp(sel_p), "leak_model_file": relp(lm_p) if lm is not None else None,
           "form": form, "form_from": form_src, "s5p_json": s5p_meta, "limit": limit, "prefilter": prefilter,
           "pass": passed,
           "parts": {"a_chosen_leak_and_footprint": pass_a, "b_rows_ahead_proved": pass_b,
                     "b_no_close_row_unproved": pass_b_strict,
                     "c_own_nominal_vs_leak_model": ("skipped (no leak_model.json)" if pass_c is None else pass_c),
                     "d_baseline_searches_and_other_conditions": pass_d},
           "run_status": sj.get("status"), "totals": totals,
           "a": part_a, "b": part_b, "c": part_c,
           "nominal": {"cells": len(nom.weights), "netlists": nom.n_netlists, "ngspice_s": round(nom.seconds, 1),
                       "fine_windows_widened": nom.fine_widened, "a1y": nom.a1y,
                       "weights": {ckey(c): w for c, w in sorted(nom.weights.items())},
                       "screened_pairs": {f"{a_}>{b_}": v for (a_, b_), v in sorted(C.screened.items())}},
           "leak_records": {"cells": len(leak.w), "counts": leak.counts, "conflicts": leak.conflicts,
                            "raw_compared": leak.raw_compared, "raw_max_rel_dev": leak.raw_max_dev,
                            "raw_without_stored": leak.raw_missing, "raw_differ_n": len(leak.raw_differ),
                            "raw_differ_first": leak.raw_differ[:20]},
           "failures": rep.failures, "r8n_failures_M": m_fail, "r8n_failures_other": u_fail, "notes": notes,
           "max_rel_dev_r8n": rep.max_dev,
           "r8n": {"terms": {k_: v for k_, v in terms.items() if k_ != "mc_rerun"}, "R3f": r3f, "edl": edl_chk,
                   "R4f": {k_: v for k_, v in r4f.items() if k_ != "violations"}, "exclusions": excl,
                   "delay": delay, "arrays": {k_: v for k_, v in arrays.items() if k_ != "groups"}},
           "searches": searches, "interpretation": INTERPRETATION,
           "sources_not_read": [f"experiments/{f}.py" for f in FORBIDDEN],
           "elapsed_s": round(time.time() - t_start, 1)}
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(out, indent=1, default=float, allow_nan=True) + "\n", encoding="utf-8")
    print(f"\nS5p R7p on {run.name}/{sel.name} (form {form}): {'PASS' if passed else 'FAIL'} -> {relp(out_p)}")
    print(f"  (a) chosen co-design cells {part_a['chosen']}: {'pass' if pass_a else 'FAIL'}; ratios compared "
          f"{part_a['ratio_compared']}, max rel dev {part_a['max_rel_dev']:.2g}, worst ratio ({form}) "
          f"{part_a['worst_ratio_in_form']}")
    print(f"  (b) co-design searches {part_b['searches']} ({part_b['searches_with_choice']} with a choice): "
          f"{'pass' if pass_b else 'FAIL'}; rows ahead {part_b['rows_ahead']}, proved {part_b['rows_proved']} "
          f"{part_b['proved_by_first_reason']}; screen-proved {part_b['screen_proved']}, leak-proved "
          f"{part_b['leak_proved']}; first failing {part_b['first_failing']}; close {part_b['close']} (proved by "
          f"the stored model {part_b['close_proved_by_model']}, otherwise {part_b['close_proved_otherwise']}, "
          f"unproved {len(part_b['close_unproved'])}); unproved not close {len(part_b['unproved_not_close'])}")
    print(f"      removed by the footprint alone {part_b['footprint_alone']} (of {part_b['rows_dropped_by_footprint_all_searches']}"
          f" dropped; failing an earlier condition {part_b['footprint_dropped_failing_earlier']}, earlier undecidable "
          f"{part_b['footprint_dropped_earlier_undecidable']}); by the screen alone {part_b['screen_alone']}")
    for x in part_b["per_search"]:
        print(f"      {x['search']}: {x['status']}, rows ahead {x['rows_ahead']}, footprint alone "
              f"{x['footprint_alone']}/{x['footprint_dropped']}, screen alone {x['screen_alone']}, close {x['close']}")
    if pass_c is None:
        print("  (c) skipped: no leak_model.json")
    else:
        print(f"  (c) {'pass' if pass_c else 'FAIL'}: {part_c['cells_compared']} cells ({part_c['values_compared']} "
              f"values, {part_c['padded']} padded), max rel dev {part_c['max_rel_dev']:.3g} ({part_c['worst_cell']}),"
              f" signed range {part_c.get('signed_dev_range')}")
    print(f"  (d) {'pass' if pass_d else 'FAIL'}: baseline searches {totals['searches_U']}, rows ahead "
          f"{totals['rows_ahead_U']}; R8n failures outside the co-design searches {len(u_fail)}")
    print(f"  nominal: {len(nom.weights)} cells, {nom.n_netlists} netlists, {nom.seconds:.0f} s in ngspice")
    for f_ in rep.failures[:40]:
        print("  FAIL", f_)
    for n_ in notes[:20]:
        print("  note", n_)
    print(f"  elapsed {out['elapsed_s']} s")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
