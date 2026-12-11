"""S5j check R3j: independent check of the forest counts from the device pools, and of every statistic and label of
decision.json from the stored counts.

Written from experiments/S5j_protocol.md and experiments/S5j_config.json, the stored records of the smoke run
(jobs.json, jobs/*.json, decision.json, run_info_init.json, config_used.json) and the earlier code (E4, E5, S4n, S4p,
S4r_posthoc_sinh, the S5i protocol and src/pcm_acam), without reading or importing experiments/S5j_system.py. The
points the protocol leaves open were taken from a written description of the experiment; each of them is listed in
READINGS and in the output.

    OMP_NUM_THREADS=1 nice -n 10 python3 experiments/S5j_independent/s5j_independent_check.py --run results/S5j_<stamp>
        [--jobs N] [--units N] [--all-units] [--all-times] [--out FILE]
    python3 experiments/S5j_independent/s5j_independent_check.py --test-nonlinear [--run results/S5j_<stamp>]

Writes <run>/independent_check.json (or FILE) and prints a summary; exit code 0 if R3j passes. One process, no
circuit simulation, nothing else is written. A part that cannot be evaluated counts as a mismatch.

What is compared (stored value against ours):
  1. From the pools and forests, for a sample of jobs and units: n_test, c_ref, the counts `correct` and `changed`
     at every time, PCM setting and kappa (exactly), a_hat (1e-12), the counts of the parts and the level means of
     Part B, and for the two ref jobs the ideal-cell counts, the Gaussian counts and the tie shares. The pool files
     are checked against the hashes of jobs.json. With --all-units the stored error sums are compared as well.
       smoke run: every job; main run: every Part B job at the reference time (--all-times: every time), the two
       ref jobs and a seeded sample of 30 Part A jobs that holds one job of every class (read law, node, encoding)
       that no Part B job covers.
       units: split seed 0, device seeds 0 and 1, every dataset (--units N: the first N of them; --all-units: all).
       --jobs N: at most N cell jobs (classes first, then Part B, then further Part A jobs in seeded order).
  2. From the stored counts only: the R2j comparison, the per-condition table, the slots, the maps with tolerable
     errors, equivalent times and parts, the pooled maps, the error-scale check, the ideal-cell table, the Gaussian
     table, the tie shares, the labels and the point-estimate counts. Means within 1e-9, intervals within 1e-9 (the
     resampling is repeated with the same generator), strings exactly.
  3. The R1j records of the jobs: present, passed, and below the thresholds of the protocol; their summary in
     decision.json.

--test-nonlinear is not part of R3j. It compares our level-grid evaluation of the nonlinear read with
S5i_poolsignoff.levels_any on stored pools of 2000 instances (S5i_poolsignoff is imported in this mode only), runs
our nonlinear forest path with V0 = 1e4 V against our linear path, and times one unit per dataset.
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import math
import os
import re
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

_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S4n_system_pvt as N  # noqa: E402  (configurations, forests, cell_cfg_of and the pool loader)

sys.argv = _ARGV

from pcm_acam.io_utils import now_jst, write_json  # noqa: E402
from pcm_acam.pcm_model import (apply_drift_and_read_noise, apply_programming_noise,  # noqa: E402
                                drift_coefficients)
from pcm_acam.row_model import map_voltage, violation_match  # noqa: E402

E4, E5 = N.E4, N.E5
LSB = 15.0
TYPES = ("L6T", "UINV")            # branch type of a lower bound (kind 0) and of an upper bound (kind 1)
X_DIGITAL = 10.0                   # bound of a constraint that is not analog in the encoding
G_REF = 12.5                       # uS; reference conductance of the read law V0 = V0_ref (G / G_REF)^beta
TOL_MEAN = 1e-9
TOL_CI = 1e-9
TOL_AHAT = 1e-12
TOL_LEVEL = 1e-9                   # LSB, level means
TOL_SUM = 1e-9                     # relative, sums of squares
SAMPLE_SEED = [20261211, 3]        # seeded sample of Part A jobs
PART_A_SAMPLE = 30

# Points that the protocol does not fix. "source" says where our reading comes from; "decides" whether a number of
# this check depends on it; "smoke" what the smoke run S5j_20261211_0515_smoke says about it (each reading was replaced
# by another one and the check repeated).
READINGS = [
    {"topic": "random streams",
     "reading": "E4.forest_state for the draws and the pool index of each bound; E5.replica_draws for the 1024 "
                "replicas; default_rng(base + [stream]) with base = [E4 base_seed, dataset index, split, seed]: "
                "activation-energy factors standard_normal(K) (stream 81) and standard_normal(n_rep) (base + [82, "
                "n_rep]), shuffle keys random(K) (83), Gaussian error standard_normal(K) (84)",
     "source": "description of the experiment; the protocol names only the streams of the plan", "decides": True,
     "smoke": "decided: every count and a_hat agree exactly"},
    {"topic": "scaled PCM statistics",
     "reading": "s multiplies prog_noise_scale and read_noise_scale of the E5 parameters and the draws z_nu and "
                "z_rep_nu; E4.pcm_states(..., 'all', ...) with these",
     "source": "description of the experiment", "decides": True,
     "smoke": "decided: without the scaling of the replica drift spread 304 a_hat values and the counts "
               "differ"},
    {"topic": "activation-energy spread",
     "reading": "bound conductance times exp(sigma z), sigma = X meV / k |1/T_R - 1/T_P| with the temperatures of "
                "the PVT tags of the pair; a_hat = mean(G_rep,now exp(sigma z_rep)) / mean(G_rep,prog)",
     "source": "protocol (PCM settings) and description of the experiment", "decides": True,
     "smoke": "decided: without the factor on the replicas a_hat and the counts differ"},
    {"topic": "ideal cell under uniform drift", "reading": "x_id = theta exactly (not the formula value)",
     "source": "description of the experiment; protocol: 'the reference by construction'", "decides": True,
     "smoke": "not decided by the counts (iris and wine have no tie that matters); the stored sums of "
               "squares of the ideal cell under unif are exactly 0, which the formula value would not give"},
    {"topic": "nonlinear read with PCM draws",
     "reading": "verify as S5i (chord conductance at D, clipped at g_max); the PCM setting acts on this conductance "
                "g; read current g D / s(D) s(V_p), V_p = D_eff - (v_sp,R - v_sp,nom,R), D_eff = D (input remap) or "
                "D / a_hat (supply); bound voltage from the read pool, x from E5.x_of_v with m = a_hat (input "
                "remap) or 1 (supply)",
     "source": "protocol ('the PCM draws act on the conductance at D') and description of the experiment",
     "decides": True,
     "smoke": "not tested: the smoke run has linear reads only (see --test-nonlinear)"},
    {"topic": "parts of the cell error",
     "reading": "level mean from the level grid of the pair under uniform drift at the drift factor of the time "
                "(instances 1..n; clipped and |e| > 15 LSB left out); shuffle within (kind, level) of the analog "
                "bounds by the stable order of the keys; Gaussian with the rms per kind over analog, unclipped "
                "bounds with |e| <= 15 LSB; bounds x_id + kappa d",
     "source": "protocol (Parts of the cell error) and description of the experiment", "decides": True,
     "smoke": "decided: another order of the shuffle changes the counts of the parts; the level means agree "
               "within 4e-18 LSB"},
    {"topic": "clipped bounds",
     "reading": "a bound clipped at threshold verify keeps its place in the forest, in the shuffle and in the sums "
                "of the total error; it is left out of the cell-error sums, of the level means and of the rms of "
                "the Gaussian part; n_clipped counts the analog clipped bounds, the clipped share is n_clipped / "
                "n_analog",
     "source": "description of the experiment and the names of the stored fields", "decides": True,
     "smoke": "not tested: no bound of the smoke run is clipped"},
    {"topic": "intervals",
     "reading": "percentiles 2.5 and 97.5 (numpy default) of the means over resampled splits; indices "
                "integers(0, n_splits, (reps, n_splits)) per dataset in the order of first appearance from "
                "default_rng([base_seed, 1]); a second set from default_rng([base_seed, 2]) for the values without "
                "the tie dataset",
     "source": "description of the experiment; the protocol gives the resampling unit and the number only",
     "decides": True,
     "smoke": "first index set decided (with another seed or dataset order the shares of resampled curves beyond "
               "the grid differ in 39 to 84 places); the second set is not decided (no tie dataset among iris and "
               "wine, and with two splits the percentiles do not move)"},
    {"topic": "verdicts",
     "reading": "at_most: upper end <= threshold; above: lower end > threshold; equal: interval within +-margin; "
                "different: interval entirely above +margin or below -margin; else open",
     "source": "protocol (Criteria) and description of the experiment", "decides": True,
     "smoke": "strict or non-strict ends not decided (no interval ends on a threshold)"},
    {"topic": "tolerable error",
     "reading": "first grid interval with y[i] >= tol > y[i-1], linear in kappa, times the forest rms of the cell "
                "error under unif at that time (larger branch type; pooled: mean over the cells); interval from the "
                "crossings of the resampled curves at the order statistics floor(0.025 (R-1)) and ceil(0.975 (R-1))",
     "source": "protocol and description of the experiment", "decides": True,
     "smoke": "scale and crossing decided; the order statistics against numpy percentiles and the side of "
               "the inequality are not decided"},
    {"topic": "rms from the stored error sums",
     "reading": "sqrt(sum of squares / (n - n beyond 15 LSB)); forest rms of a cell: the larger branch type",
     "source": "description of the stored fields; our choice of the denominator", "decides": True,
     "smoke": "decided: with n in the denominator 8 values of the per-condition table differ; with the mean "
               "of the two branch types the maps differ"},
    {"topic": "equivalent time",
     "reading": "several readings are tried (see the note 'equivalent time'); the protocol gives 'interpolation in "
                "log time' only and the smoke run stores no value that is not null",
     "source": "protocol", "decides": True,
     "smoke": "not tested: every stored value is null"},
    {"topic": "tie shares",
     "reading": "pairs: share of (test input, bound) pairs with x equal to theta; inputs: share of test inputs with "
                "at least one such pair; over the analog bounds of the encoding or over all bounds",
     "source": "protocol ('share of exact ties'); both readings are tried", "decides": True,
     "smoke": "not decided: both readings give the stored shares"},
    {"topic": "pooled maps",
     "reading": "groups: all Part B cells, per limit L, per family and target (third field of the slot group), per "
                "temperature pair; per unit the mean over the cells of the group, then the statistics; error "
                "scales: mean over the cells",
     "source": "protocol and the keys of the smoke decision", "decides": True,
     "smoke": "decided for the groups of the smoke run (all, L, M target, temperature pair); no U group "
               "there"},
]


# ================================================================================================ bookkeeping
class Tally:
    """Counts of compared values per quantity, largest deviations and the list of mismatches."""

    def __init__(self):
        self.q = {}
        self.mismatches = []
        self.n_mismatched = 0
        self.zero_differs = []        # error sums that are exactly zero in one of the two only (below the tolerance)

    def _entry(self, name: str, tol) -> dict:
        return self.q.setdefault(name, {"compared": 0, "mismatched": 0, "max_dev": 0.0, "tolerance": tol})

    def _bad(self, name: str, where: str, ours, stored, why: str = "") -> None:
        self.q[name]["mismatched"] += 1
        self.n_mismatched += 1
        if len(self.mismatches) < 300:
            rec = {"quantity": name, "where": where, "stored": _plain(stored), "ours": _plain(ours)}
            if why:
                rec["why"] = why
            self.mismatches.append(rec)

    def exact(self, name: str, where: str, ours, stored) -> bool:
        e = self._entry(name, "exact")
        e["compared"] += 1
        ok = _plain(ours) == _plain(stored)
        if not ok:
            self._bad(name, where, ours, stored)
        return ok

    def counts(self, name: str, where: str, ours, stored) -> bool:
        """Integer arrays, element by element."""
        e = self._entry(name, "exact")
        a, b = np.asarray(ours), np.asarray(stored)
        if a.shape != b.shape:
            e["compared"] += 1
            self._bad(name, where, list(a.shape), list(b.shape), "shapes differ")
            return False
        e["compared"] += int(a.size)
        diff = np.argwhere(a != b)
        for pos in diff[:5]:
            self._bad(name, f"{where}{[int(v) for v in pos]}", a[tuple(pos)], b[tuple(pos)])
        if len(diff) > 5:
            e["mismatched"] += len(diff) - 5
            self.n_mismatched += len(diff) - 5
        return len(diff) == 0

    def close(self, name: str, where: str, ours, stored, tol: float) -> bool:
        """Numbers within tol; null stands for a value that is not finite or not defined."""
        e = self._entry(name, tol)
        e["compared"] += 1
        o_none = ours is None or (isinstance(ours, float) and not math.isfinite(ours))
        s_none = stored is None or (isinstance(stored, float) and not math.isfinite(stored))
        if o_none or s_none:
            if o_none != s_none:
                self._bad(name, where, ours, stored, "defined in one of the two only")
            return o_none == s_none
        if isinstance(stored, (str, bool)) or isinstance(ours, (str, bool)):
            self._bad(name, where, ours, stored, "not a number")
            return False
        dev = abs(float(ours) - float(stored))
        e["max_dev"] = max(e["max_dev"], dev)
        if not dev <= tol:
            self._bad(name, where, ours, stored)
            return False
        return True

    def tree(self, name: str, where: str, ours, stored, tol: float = TOL_MEAN) -> None:
        """A stored structure against ours: every stored leaf must be derived. Intervals are counted apart."""
        if isinstance(stored, dict):
            if not isinstance(ours, dict):
                self._entry(name, tol)["compared"] += 1
                self._bad(name, where, type(ours).__name__, "dict", "structure differs")
                return
            for k, v in stored.items():
                if k not in ours:
                    self._entry(name, tol)["compared"] += 1
                    self._bad(name, f"{where}/{k}", None, v, "not derived by this check")
                    continue
                self.tree(name, f"{where}/{k}", ours[k], v, tol)
            return
        if isinstance(stored, list):
            if not isinstance(ours, (list, tuple)) or len(ours) != len(stored):
                self._entry(name, tol)["compared"] += 1
                self._bad(name, where, ours, stored, "lists differ in length")
                return
            for i, v in enumerate(stored):
                self.tree(name, f"{where}[{i}]", ours[i], v, tol)
            return
        if isinstance(stored, (str, bool)) or isinstance(ours, (str, bool)):
            self.exact(name + " (flags and strings)", where, ours, stored)
        elif "/ci95" in where:
            self.close(name + " (intervals)", where, ours, stored, TOL_CI)
        else:
            self.close(name, where, ours, stored, tol)


def _plain(x):
    """Python types for comparison and JSON."""
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, np.ndarray):
        return _plain(x.tolist())
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x) if math.isfinite(float(x)) else None
    return x


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


# ================================================================================================ part 1: pools
def temp_of(tag: str) -> float:
    """Temperature (C) of a PVT tag: corner, temperature ('m40' = -40), optional supply ('sfm40_v198')."""
    m = re.fullmatch(r"[a-z]{2}(m?)(\d+)(?:_v\d+)?", tag)
    if m is None:
        raise ValueError(f"PVT tag not understood: {tag}")
    return (-1.0 if m.group(1) else 1.0) * float(m.group(2))


def parse_noise(label: str):
    """'unif' -> (None, None); '0.25' -> (0.25, None); '1+ea15' -> (1.0, 15.0)."""
    if label == "unif":
        return None, None
    s, _, ea = label.partition("+ea")
    return float(s), (float(ea) if ea else None)


def s_read(v, v0):
    """Nonlinear PCM read: s(V) = V0 sinh(V / V0)."""
    return v0 * np.sinh(v / v0)


class Env:
    """Configurations and the PCM model of E4/E5."""

    def __init__(self, cfg: dict):
        self.cfg = cfg
        cfgs = N.j.load_cfgs()
        self.cfg4, self.e3b = cfgs[1], cfgs[2]
        self.cfg5 = json.loads((ROOT / "experiments" / "E5_config.json").read_text())
        self.p, self.rep = E5.pcm_setup(self.cfg4)
        self.times = self.cfg4["times_inference_s"]
        self.names = list(self.cfg4["datasets"])
        self.g_lo, self.g_hi = self.cfg4["circuit"]["g_lo_us"], self.cfg4["circuit"]["g_hi_us"]
        self.streams = cfg["rng_streams"]
        self.pt = cfg["pcm_temperature"]

    def t_of(self, label: str):
        return list(self.times).index(label), float(self.times[label])

    def a_unif(self, label: str) -> float:
        return E4.a_uniform(float(self.times[label]), self.p.t0)

    def sigma(self, ea_mev: float, pair: str) -> float:
        tp, tr = (temp_of(t) for t in pair.split(">"))
        off = self.pt["kelvin_offset"]
        return ea_mev * 1e-3 / self.pt["k_eV_per_K"] * abs(1.0 / (tr + off) - 1.0 / (tp + off))


class Unit:
    """One forest with one device draw: (dataset, split seed, device seed)."""

    def __init__(self, env: Env, ds: str, split: int, seed: int, n_pool: int, n_rep: int, top: int):
        b = N.bundle(ds, split, env.cfg4["bits"])
        self.rows, self.x, self.y, self.classes = b["rows"], b["x"], b["y"], b["classes"]
        self.theta, self.kind = b["theta"], b["kind"]
        self.level = np.round(self.theta * LSB).astype(int)
        self.analog = self.level <= top
        k = self.theta.size
        ds_idx = env.names.index(ds)
        draws, self.idx = E4.forest_state(env.cfg4, ds_idx, split, seed, k, n_pool)
        self.draws = dict(draws)
        self.draws.update(E5.replica_draws(env.cfg4, env.cfg5, ds_idx, split, seed, n_rep))
        base = [env.cfg4["base_seed"], ds_idx, split, seed]
        st = env.streams
        self.z_ea = np.random.default_rng(base + [st["ea_bounds"]]).standard_normal(k)
        self.z_rep_ea = np.random.default_rng(base + [st["ea_replicas"], n_rep]).standard_normal(n_rep)
        self.u_shuffle = np.random.default_rng(base + [st["shuffle"]]).random(k)
        self.z_gauss = np.random.default_rng(base + [st["gaussian"]]).standard_normal(k)
        self.g_nom = env.g_lo + self.theta * (env.g_hi - env.g_lo)
        self.pred_ref = self.predict(self.theta)
        self.c_ref = int(np.sum(self.pred_ref == self.y))
        self._scaled = {}
        self._perm = None

    def predict(self, bounds: np.ndarray) -> np.ndarray:
        th = np.where(self.analog, bounds, X_DIGITAL)
        score = violation_match(self.x, self.rows, th).astype(float) @ self.rows.row_value
        return np.where(score.max(axis=1) > 0, self.classes[score.argmax(axis=1)], -1)

    def counts(self, bounds: np.ndarray):
        """(correct predictions, predictions changed against the exact 4-bit reference)."""
        pred = self.predict(bounds)
        return int(np.sum(pred == self.y)), int(np.sum(pred != self.pred_ref))

    def scaled(self, env: Env, s: float):
        """PCM parameters and draws with the random parts scaled by s."""
        if s not in self._scaled:
            p_s = dataclasses.replace(env.p, prog_noise_scale=env.p.prog_noise_scale * s,
                                      read_noise_scale=env.p.read_noise_scale * s)
            d_s = dict(self.draws)
            d_s["z_nu"] = self.draws["z_nu"] * s
            d_s["z_rep_nu"] = self.draws["z_rep_nu"] * s
            self._scaled[s] = (p_s, d_s)
        return self._scaled[s]

    def shuffle_perm(self) -> np.ndarray:
        """Permutation of the bounds within (kind, level) among the analog bounds, by the shuffle keys."""
        if self._perm is None:
            perm = np.arange(self.theta.size)
            for kd in (0, 1):
                for lev in range(16):
                    ix = np.flatnonzero(self.analog & (self.kind == kd) & (self.level == lev))
                    if ix.size:
                        perm[ix] = ix[np.argsort(self.u_shuffle[ix], kind="stable")]
            self._perm = perm
        return self._perm

    def ties(self, analog_only: bool):
        """Shares of exact ties between the test inputs and the bounds of the forest."""
        tie = self.x[:, self.rows.cons_feat] == self.theta[None, :]
        if analog_only:
            tie = tie[:, self.analog]
        return float(np.mean(tie)), float(np.mean(tie.any(axis=1)))


class Pcm:
    """One PCM setting at one time for the draws of one unit: conductance now of a programmed device, the
    compensation factor a_hat and the bounds of the ideal cell."""

    def __init__(self, env: Env, u: Unit, label: str, t_label: str, pair: str = None):
        self.env, self.u = env, u
        self.t_idx, self.t_inf = env.t_of(t_label)
        self.s, ea = parse_noise(label)
        self.factor = None
        if self.s is None:
            g_id, self.a_hat = E4.pcm_states(u.g_nom, u.draws, "unif", self.t_idx, self.t_inf, env.p, env.rep)
            self.x_id = u.theta
            return
        self.p_s, self.d_s = u.scaled(env, self.s)
        g_id, self.a_hat = E4.pcm_states(u.g_nom, self.d_s, "all", self.t_idx, self.t_inf, self.p_s, env.rep)
        if ea is not None:
            if self.t_inf == 0:
                raise ValueError("activation-energy setting at t0 is not part of the plan")
            sig = env.sigma(ea, pair)
            self.factor = np.exp(sig * u.z_ea)
            g_id = g_id * self.factor
            self.a_hat = self.replica_estimate(np.exp(sig * u.z_rep_ea))
        self.x_id = (g_id / self.a_hat - env.g_lo) / (env.g_hi - env.g_lo)

    def replica_estimate(self, factor: np.ndarray) -> float:
        """Mean replica conductance now (with the temperature factor of each replica) over the mean right after
        programming; replicas at the middle of the window."""
        d, p = self.d_s, self.p_s
        g_t = np.full(d["z_rep_prog"].shape[0], self.env.rep.replica_target())
        g_prog = apply_programming_noise(g_t, d["z_rep_prog"], p)
        nu = drift_coefficients(g_t, d["z_rep_nu"], p)
        g_now = apply_drift_and_read_noise(g_prog, nu, self.t_inf, d["z_rep_read"][self.t_idx], p)
        return float(np.mean(g_now * factor) / np.mean(g_prog))

    def now(self, g: np.ndarray) -> np.ndarray:
        """Conductance now of the devices of the bounds, programmed to g."""
        if self.s is None:
            return E4.pcm_states(g, self.u.draws, "unif", self.t_idx, self.t_inf, self.env.p, self.env.rep)[0]
        g_now = E4.pcm_states(g, self.d_s, "all", self.t_idx, self.t_inf, self.p_s, self.env.rep)[0]
        return g_now if self.factor is None else g_now * self.factor


def real_cell(cm_p, cm_r, theta, kind, idx, node: str, read, now, a_hat: float):
    """Bounds of the real cell: threshold verify on the pool of P, the PCM setting `now` on the programmed
    conductance, read on the pool of R with the references of R. Returns (x_dev, clipped)."""
    if read is None:
        g_prog, clipped = cm_p.targets(theta, kind, idx)
        return cm_r.theta_eff(now(g_prog), kind, idx, node, a_hat), clipped
    d = cm_p.d_v
    v0 = read[0] * ((cm_p.g_lo + theta * (cm_p.g_hi - cm_p.g_lo)) / G_REF) ** read[1]
    v_t = map_voltage(cm_p.map_curve, theta, 1.0, d, cm_p.g_lo, cm_p.g_hi)
    g_prog = np.empty(theta.shape)
    clipped = np.zeros(theta.shape, dtype=bool)
    for kd in (0, 1):
        sel = kind == kd
        if not sel.any():
            continue
        pool = cm_p.pool[kd]
        v_pcm = d - (pool.v_sp[idx[sel]] - cm_p.v_sp_nom[kd])      # PCM voltage at the switching point, verify
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            g_lin = pool.i_at(idx[sel], v_t[sel]) / v_pcm * 1e6
            amp = g_lin * v_pcm / s_read(v_pcm, v0[sel])
            g_ch = amp * s_read(d, v0[sel]) / d                    # chord conductance at D
        clipped[sel] = (g_ch > cm_p.g_max) | ~np.isfinite(g_ch)
        g_prog[sel] = np.clip(np.where(np.isfinite(g_ch), g_ch, cm_p.g_max), 0.0, cm_p.g_max)
    g_now = now(g_prog)
    d_eff = d if node == "dac_remap" else d / a_hat
    m = a_hat if node == "dac_remap" else 1.0
    x = np.empty(theta.shape)
    for kd in (0, 1):
        sel = kind == kd
        if not sel.any():
            continue
        pool = cm_r.pool[kd]
        v_pcm = d_eff - (pool.v_sp[idx[sel]] - cm_r.v_sp_nom[kd])
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            cur = g_now[sel] * d / s_read(d, v0[sel]) * 1e-6 * s_read(v_pcm, v0[sel])
        x[sel] = E5.x_of_v(cm_r, pool.v_at(idx[sel], cur), m)
    return x, clipped


def level_grid(cm_p, cm_r, n: int, a: float, node: str, read):
    """Every pool instance (1..n) at every level under uniform drift a with a_hat = a: per branch type the errors
    (16, n) in LSB and the clipping flags."""
    idx = np.arange(1, n + 1)
    out = {}
    for kd, t in enumerate(TYPES):
        e = np.empty((16, n))
        cl = np.empty((16, n), dtype=bool)
        kind = np.full(n, kd)
        for lev in range(16):
            theta = np.full(n, lev / 15.0)
            x, c = real_cell(cm_p, cm_r, theta, kind, idx, node, read, lambda g: a * g, a)
            e[lev] = LSB * (x - theta)
            cl[lev] = c
        out[t] = (e, cl)
    return out


def level_means(lv) -> np.ndarray:
    """(2, 16) mean error per branch type and level in LSB; clipped instances and |e| > 15 LSB left out."""
    out = np.full((2, 16), np.nan)
    for kd, t in enumerate(TYPES):
        e, cl = lv[t]
        ok = ~cl & (np.abs(e) <= LSB)
        for lev in range(16):
            if ok[lev].any():
                out[kd, lev] = float(np.mean(e[lev][ok[lev]]))
    return out


def err_sums(e_lsb: np.ndarray):
    """[n, n beyond 15 LSB, sum of squares of the others]."""
    big = np.abs(e_lsb) > LSB
    return [int(e_lsb.size), int(big.sum()), float(np.sum(e_lsb[~big] ** 2))]


def load_cell(env: Env, job: dict):
    """Cell models on the pool of P and on the pool of R."""
    key = N.parse_ks(job["ks"])
    inst_p = N.load_pools(ROOT / job["pool_p"])
    inst_r = inst_p if job["pool_r"] == job["pool_p"] else N.load_pools(ROOT / job["pool_r"])
    cfg_c = N.cell_cfg_of(env.cfg4, env.e3b, key, job["n"])
    return (E4.CellModel(inst_p, cfg_c, N.DESIGN, "6T2M"), E4.CellModel(inst_r, cfg_c, N.DESIGN, "6T2M"))


def pick_units(units: list, n_max, all_units: bool) -> list:
    """Indices of the units that are recomputed: split seed 0, device seeds 0 and 1, every dataset."""
    if all_units:
        return list(range(len(units)))
    sel = [i for i, (ds, split, seed) in enumerate(units) if split == 0 and seed in (0, 1)]
    sel.sort(key=lambda i: (units[i][2], i))          # device seed 0 of every dataset first
    return sorted(sel[:n_max] if n_max else sel)


def add_sums(store: dict, key, e_lsb: np.ndarray) -> None:
    acc = store.setdefault(key, [0, 0, 0.0])
    for i_, v in enumerate(err_sums(e_lsb)):
        acc[i_] += v


def compute_cell_job(env: Env, job: dict, units: list, time_labels: list) -> dict:
    """Our counts of one cell job (Part A or B) from the pools, for the given units and times. The lists follow the
    stored layout (unit, time, noise, kappa), with None at the times that are left out."""
    grid, top = job["grid"], job["top"]
    node, read = job["node"], (None if job["read"] is None else tuple(job["read"]))
    cm_p, cm_r = load_cell(env, job)
    comp = grid.get("components")
    lm = {}
    if comp:
        for tl in comp["times"]:
            if tl in time_labels:
                lm[tl] = level_means(level_grid(cm_p, cm_r, job["n"], env.a_unif(tl), node, read))
    out = {"n_test": [], "c_ref": [], "correct": [], "changed": [], "a_hat": [], "evaluations": 0,
           "n_analog": {t: 0 for t in TYPES}, "n_clipped": {t: 0 for t in TYPES}, "err_total": {}, "err_cell": {}}
    if comp:
        out["components"] = {"correct": [], "changed": [], "level_mean_lsb": {tl: v.tolist() for tl, v in lm.items()}}
    for ds, split, seed in units:
        u = Unit(env, ds, split, seed, job["n"], job["replicas"], top)
        out["n_test"].append(int(u.y.size))
        out["c_ref"].append(u.c_ref)
        perm = u.shuffle_perm() if comp else None
        cor_u, chg_u, ah_u = [], [], []
        comp_c = [[None] * len(comp["noise"]) for _ in comp["times"]] if comp else None
        comp_g = [[None] * len(comp["noise"]) for _ in comp["times"]] if comp else None
        counted = False
        for ti, tl in enumerate(grid["times"]):
            if tl not in time_labels:
                cor_u.append(None)
                chg_u.append(None)
                ah_u.append(None)
                continue
            cor_t, chg_t, ah_t = [], [], []
            for ni, nz in enumerate(grid["noise"]):
                pcm = Pcm(env, u, nz, tl, job["pair"])
                x_dev, clipped = real_cell(cm_p, cm_r, u.theta, u.kind, u.idx, node, read, pcm.now, pcm.a_hat)
                x_id = pcm.x_id
                d = x_dev - x_id
                if not counted:
                    for kd, t in enumerate(TYPES):
                        out["n_analog"][t] += int(np.sum(u.analog & (u.kind == kd)))
                        out["n_clipped"][t] += int(np.sum(u.analog & (u.kind == kd) & clipped))
                    counted = True
                ah_t.append(pcm.a_hat)
                cor, chg = [], []
                for ki, kap in enumerate(grid["kappa"]):
                    bounds = x_id if kap == 0 else (x_dev if kap == 1 else x_id + kap * d)
                    c, ch = u.counts(bounds)
                    out["evaluations"] += 1
                    cor.append(c)
                    chg.append(ch)
                    for kd in (0, 1):
                        add_sums(out["err_total"], (ti, ni, ki, kd),
                                 LSB * (bounds - u.theta)[u.analog & (u.kind == kd)])
                cor_t.append(cor)
                chg_t.append(chg)
                for kd in (0, 1):
                    add_sums(out["err_cell"], (ti, ni, kd), LSB * d[u.analog & (u.kind == kd) & ~clipped])
                if comp and tl in comp["times"] and nz in comp["noise"]:
                    e_lsb = LSB * d
                    sig = np.zeros(2)
                    for kd in (0, 1):
                        ok = u.analog & (u.kind == kd) & ~clipped & (np.abs(e_lsb) <= LSB)
                        sig[kd] = math.sqrt(float(np.mean(d[ok] ** 2))) if ok.any() else 0.0
                    mean_d = lm[tl][u.kind, u.level] / LSB
                    parts = {"level_mean": mean_d, "rest": d - mean_d, "shuffled": d[perm],
                             "gaussian": sig[u.kind] * u.z_gauss}
                    pc, pg = [], []
                    for pn in comp["parts"]:
                        res_ = [u.counts(x_id + kap * parts[pn]) for kap in comp["kappa"]]
                        out["evaluations"] += len(res_)
                        pc.append([r[0] for r in res_])
                        pg.append([r[1] for r in res_])
                    comp_c[comp["times"].index(tl)][comp["noise"].index(nz)] = pc
                    comp_g[comp["times"].index(tl)][comp["noise"].index(nz)] = pg
            cor_u.append(cor_t)
            chg_u.append(chg_t)
            ah_u.append(ah_t)
        out["correct"].append(cor_u)
        out["changed"].append(chg_u)
        out["a_hat"].append(ah_u)
        if comp:
            out["components"]["correct"].append(comp_c)
            out["components"]["changed"].append(comp_g)
    return out


def compute_ref_job(env: Env, job: dict, units: list) -> dict:
    """Our counts of a ref job: the ideal cell over time and PCM setting, the Gaussian error on it and the tie
    shares of the forests (both readings)."""
    grid, top = job["grid"], job["top"]
    gau = grid.get("gaussian")
    out = {"n_test": [], "c_ref": [], "correct": [], "changed": [], "a_hat": [], "evaluations": 0, "err_total": {},
           "gaussian": {"correct": [], "changed": []}, "ties": {"analog bounds": {}, "all bounds": {}}}
    for ds, split, seed in units:
        u = Unit(env, ds, split, seed, job["n"], job["replicas"], top)
        out["n_test"].append(int(u.y.size))
        out["c_ref"].append(u.c_ref)
        fk = f"{ds}|{split}"
        if fk not in out["ties"]["all bounds"]:
            for rd in out["ties"]:
                pr, inp = u.ties(rd == "analog bounds")
                out["ties"][rd][fk] = {"pairs": pr, "inputs": inp}
        cor_u, chg_u, ah_u = [], [], []
        g_cor = [None] * len(gau["times"]) if gau else []
        g_chg = [None] * len(gau["times"]) if gau else []
        for ti, tl in enumerate(grid["times"]):
            cor_t, chg_t, ah_t, gc_t, gg_t = [], [], [], [], []
            for ni, nz in enumerate(grid["noise"]):
                pcm = Pcm(env, u, nz, tl)
                ah_t.append(pcm.a_hat)
                c, ch = u.counts(pcm.x_id)
                out["evaluations"] += 1
                cor_t.append([c])
                chg_t.append([ch])
                for kd in (0, 1):
                    add_sums(out["err_total"], (ti, ni, 0, kd), LSB * (pcm.x_id - u.theta)[u.analog & (u.kind == kd)])
                if gau and tl in gau["times"]:
                    res_ = [u.counts(pcm.x_id + (r / LSB) * u.z_gauss) for r in gau["rms_lsb"]]
                    out["evaluations"] += len(res_)
                    gc_t.append([r[0] for r in res_])
                    gg_t.append([r[1] for r in res_])
            cor_u.append(cor_t)
            chg_u.append(chg_t)
            ah_u.append(ah_t)
            if gau and tl in gau["times"]:
                g_cor[gau["times"].index(tl)] = gc_t
                g_chg[gau["times"].index(tl)] = gg_t
        out["correct"].append(cor_u)
        out["changed"].append(chg_u)
        out["a_hat"].append(ah_u)
        out["gaussian"]["correct"].append(g_cor)
        out["gaussian"]["changed"].append(g_chg)
    return out


def compare_sums(tally: Tally, where: str, ours: list, stored: list) -> None:
    """[n, n beyond 15 LSB, sum of squares]: counts exactly, the sum relative (floor 1e-12 LSB^2)."""
    tally.counts("error sums: counts", where, ours[:2], stored[:2])
    e = tally._entry("error sums: squares", TOL_SUM)
    e["compared"] += 1
    dev = abs(ours[2] - stored[2]) / max(abs(stored[2]), 1e-12)
    e["max_dev"] = max(e["max_dev"], dev)
    if not dev <= TOL_SUM:
        tally._bad("error sums: squares", where, ours[2], stored[2])
    if (ours[2] == 0.0) != (stored[2] == 0.0):
        tally.zero_differs.append(where)


def compare_job(tally: Tally, job: dict, ours: dict, res: dict, sel: list, tie_reading: dict) -> None:
    """Our counts of the units `sel` (indices into the stored unit list) against the stored job result."""
    name, grid = job["name"], job["grid"]
    tally.exact("job grid and units", f"{name}/grid", grid, res["grid"])
    tally.exact("job grid and units", f"{name}/units", job["units"], res["units"])
    for which in ("p", "r"):
        if f"pool_{which}" in job:
            tally.exact("pool file hashes", f"{name}/pool_{which}", sha256_of(ROOT / job[f"pool_{which}"]),
                        job[f"sha_{which}"])
    comp, gau = grid.get("components"), grid.get("gaussian")
    if comp:
        for tl, v in ours["components"]["level_mean_lsb"].items():
            st = res["components"]["level_mean_lsb"][tl]
            for kd in (0, 1):
                for lev in range(16):
                    tally.close("level means (LSB)", f"{name}/{tl}/{TYPES[kd]}/{lev}", v[kd][lev], st[kd][lev],
                                TOL_LEVEL)
    for k, ui in enumerate(sel):
        ds, split, seed = res["units"][ui]
        wu = f"{name}/{ds}|{split}|{seed}"
        tally.exact("n_test", wu, ours["n_test"][k], res["n_test"][ui])
        tally.exact("c_ref", wu, ours["c_ref"][k], res["c_ref"][ui])
        for ti, tl in enumerate(grid["times"]):
            if ours["correct"][k][ti] is None:
                continue
            for ni, nz in enumerate(grid["noise"]):
                w = f"{wu}/{tl}/{nz}"
                tally.close("a_hat", w, ours["a_hat"][k][ti][ni], res["a_hat"][ui][ti][ni], TOL_AHAT)
                tally.counts("correct", w, ours["correct"][k][ti][ni], res["correct"][ui][ti][ni])
                tally.counts("changed", w, ours["changed"][k][ti][ni], res["changed"][ui][ti][ni])
        if comp:
            for ci, tl in enumerate(comp["times"]):
                for cn, nz in enumerate(comp["noise"]):
                    if ours["components"]["correct"][k][ci][cn] is None:
                        continue
                    for pi, pn in enumerate(comp["parts"]):
                        w = f"{wu}/{tl}/{nz}/{pn}"
                        tally.counts("parts: correct", w, ours["components"]["correct"][k][ci][cn][pi],
                                     res["components"]["correct"][ui][ci][cn][pi])
                        tally.counts("parts: changed", w, ours["components"]["changed"][k][ci][cn][pi],
                                     res["components"]["changed"][ui][ci][cn][pi])
        if gau:
            for gi, tl in enumerate(gau["times"]):
                for ni, nz in enumerate(grid["noise"]):
                    w = f"{wu}/{tl}/{nz}"
                    tally.counts("Gaussian error: correct", w, ours["gaussian"]["correct"][k][gi][ni],
                                 res["gaussian"]["correct"][ui][gi][ni])
                    tally.counts("Gaussian error: changed", w, ours["gaussian"]["changed"][k][gi][ni],
                                 res["gaussian"]["changed"][ui][gi][ni])
    if "ties" in ours:
        for rd, shares in ours["ties"].items():
            for fk, v in shares.items():
                st = res.get("ties", {}).get(fk)
                if st is not None:
                    ok = abs(v["pairs"] - st["pairs"]) <= TOL_MEAN and abs(v["inputs"] - st["inputs"]) <= TOL_MEAN
                    tie_reading.setdefault(rd, []).append((f"{name}/{fk}", ok, v, st))
    if len(sel) == len(res["units"]):                  # every unit recomputed: the stored sums can be compared
        if "n_analog" in ours:
            for t in TYPES:
                tally.exact("n_analog, n_clipped", f"{name}/n_analog/{t}", ours["n_analog"][t], res["n_analog"][t])
                tally.exact("n_analog, n_clipped", f"{name}/n_clipped/{t}", ours["n_clipped"][t], res["n_clipped"][t])
        for (ti, ni, ki, kd), acc in ours["err_total"].items():
            compare_sums(tally, f"{name}/err_total[{ti}][{ni}][{ki}]/{TYPES[kd]}", acc,
                         res["err_total"][ti][ni][ki][TYPES[kd]])
        for (ti, ni, kd), acc in ours.get("err_cell", {}).items():
            compare_sums(tally, f"{name}/err_cell[{ti}][{ni}]/{TYPES[kd]}", acc, res["err_cell"][ti][ni][TYPES[kd]])


def job_class(j: dict) -> tuple:
    """(read law, node, encoding top level) of a cell job."""
    return (None if j["read"] is None else tuple(j["read"]), j["node"], j["top"])


def choose_jobs(jobs: list, smoke: bool, n_max) -> list:
    """Cell jobs that are recomputed from the pools, in the order of their priority: one job of every class (read
    law, node, encoding; nonlinear reads first), then the other Part B jobs, then Part A jobs in seeded order."""
    cells = [j for j in jobs if j["part"] in ("A", "B")]
    if smoke and not n_max:
        return cells
    part_b = [j for j in cells if j["part"] == "B"]
    part_a = [j for j in cells if j["part"] == "A"]
    order = [part_a[i] for i in np.random.default_rng(SAMPLE_SEED).permutation(len(part_a))]
    classes = {}
    for j in part_b + order:                      # a Part B job stands for its class where there is one
        classes.setdefault(job_class(j), j)
    first = sorted(classes.values(), key=lambda j: (j["read"] is None, j["name"]))
    names = {j["name"] for j in first}
    rest_b = [j for j in part_b if j["name"] not in names]
    rest_a = [j for j in order if j["name"] not in names]
    if n_max:
        return (first + rest_b + rest_a)[:n_max]
    n_a = sum(1 for j in first if j["part"] == "A")
    return first + rest_b + rest_a[:max(PART_A_SAMPLE - n_a, 0)]


# ================================================================================================ part 2: statistics
class Groups:
    """Datasets and splits of a unit list, and the resampling indices of the intervals."""

    def __init__(self, units: list, reps: int, base_seed: int, tie_datasets: list):
        self.units = [tuple(u) for u in units]
        self.datasets, self.splits, self.members = [], {}, {}
        for i, (ds, split, seed) in enumerate(self.units):
            if ds not in self.splits:
                self.datasets.append(ds)
                self.splits[ds] = []
            if split not in self.splits[ds]:
                self.splits[ds].append(split)
            self.members.setdefault((ds, split), []).append(i)
        self.no_tie = [ds for ds in self.datasets if ds not in tie_datasets]
        rng = np.random.default_rng([base_seed, 1])
        self.idx = {ds: rng.integers(0, len(self.splits[ds]), (reps, len(self.splits[ds]))) for ds in self.datasets}
        rng = np.random.default_rng([base_seed, 2])
        self.idx_nt = {ds: rng.integers(0, len(self.splits[ds]), (reps, len(self.splits[ds])))
                       for ds in self.no_tie}

    def split_means(self, v: np.ndarray) -> dict:
        """Per dataset the mean over the device seeds of each split: (n_splits, ...)."""
        return {ds: np.stack([np.mean(v[self.members[(ds, sp)]], axis=0) for sp in self.splits[ds]])
                for ds in self.datasets}

    def mean(self, sm: dict, datasets: list):
        return np.mean(np.stack([sm[ds].mean(axis=0) for ds in datasets]), axis=0)

    def boot(self, sm: dict, idx: dict, datasets: list) -> np.ndarray:
        """Means of the resamples: (reps, ...)."""
        return np.mean(np.stack([sm[ds][idx[ds]].mean(axis=1) for ds in datasets]), axis=0)

    def stat(self, v: np.ndarray) -> dict:
        """Mean, 95 % interval, per dataset and without the tie dataset, of one value per unit."""
        sm = self.split_means(np.asarray(v, float))
        per = {ds: float(sm[ds].mean()) for ds in self.datasets}
        out = {"mean": float(np.mean([per[ds] for ds in self.datasets])),
               "ci95": pct95(self.boot(sm, self.idx, self.datasets)), "per_dataset": per}
        if self.no_tie:
            out["without_tie_dataset"] = {"mean": float(np.mean([per[ds] for ds in self.no_tie])),
                                          "ci95": pct95(self.boot(sm, self.idx_nt, self.no_tie))}
        else:
            out["without_tie_dataset"] = {"mean": None, "ci95": [None, None]}
        return out

    def curve(self, v: np.ndarray):
        """Mean curve (n,) and resampled mean curves (reps, n) of values (units, n)."""
        sm = self.split_means(np.asarray(v, float))
        return self.mean(sm, self.datasets), self.boot(sm, self.idx, self.datasets)


def pct95(b: np.ndarray) -> list:
    return [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]


def verdict_at_most(ci: list, thr: float) -> str:
    return "at_most" if ci[1] <= thr else ("above" if ci[0] > thr else "open")


def verdict_equal(ci: list, margin: float) -> str:
    if ci[0] >= -margin and ci[1] <= margin:
        return "equal"
    return "different" if (ci[0] > margin or ci[1] < -margin) else "open"


def crossings(x: np.ndarray, y: np.ndarray, tol: float) -> np.ndarray:
    """First grid interval in which each curve y (rows) reaches tol from below (y[i] >= tol > y[i-1]); linear in
    x; inf where a curve never does."""
    y = np.atleast_2d(y)
    hit = (y[:, 1:] >= tol) & (y[:, :-1] < tol)
    i = np.argmax(hit, axis=1)
    r = np.arange(y.shape[0])
    y0, y1 = y[r, i], y[r, i + 1]
    with np.errstate(invalid="ignore", divide="ignore"):
        xc = x[i] + (tol - y0) / (y1 - y0) * (x[i + 1] - x[i])
    return np.where(hit.any(axis=1), xc, np.inf)


def tolerable(x, y_mean, y_boot, tols, scale: float) -> dict:
    """Tolerable error per tolerance: crossing of the mean curve and the interval of the resampled curves."""
    x = np.asarray(x, float)
    out = {}
    for tol in tols:
        v = float(crossings(x, y_mean, tol)[0])
        c = np.sort(crossings(x, y_boot, tol))
        r = c.size
        lo, hi = c[int(math.floor(0.025 * (r - 1)))], c[int(math.ceil(0.975 * (r - 1)))]
        out[f"{tol:g}"] = {"value": v * scale if math.isfinite(v) else None, "beyond_grid": not math.isfinite(v),
                           "grid_max": float(x[-1]) * scale,
                           "ci95": [float(lo) * scale if math.isfinite(lo) else None,
                                    float(hi) * scale if math.isfinite(hi) else None],
                           "share_of_resamples_beyond_grid": float(np.mean(~np.isfinite(c)))}
    return out


def rms_of(rec: list):
    """rms from [n, n beyond 15 LSB, sum of squares of the others]."""
    n_ok = rec[0] - rec[1]
    return math.sqrt(rec[2] / n_ok) if n_ok > 0 else None


def rms_types(d: dict) -> dict:
    return {t: rms_of(d[t]) for t in TYPES}


def larger(d: dict):
    v = [x for x in d.values() if x is not None]
    return max(v) if v else None


class Stored:
    """Stored counts of one job as losses and changed predictions per unit (percent points)."""

    def __init__(self, job: dict, res: dict):
        self.job, self.res = job, res
        self.name = job["name"]
        self.units = [tuple(u) for u in res["units"]]
        g = res["grid"]
        self.times, self.noise = g["times"], g["noise"]
        self.kappa = g.get("kappa", [0])
        self.n_test = np.asarray(res["n_test"], float)
        self.c_ref = np.asarray(res["c_ref"], float)
        self.correct = np.asarray(res["correct"], float)          # unit, time, noise, kappa
        self.changed = np.asarray(res["changed"], float)
        nt = self.n_test[:, None, None, None]
        self.loss = 100.0 * (self.c_ref[:, None, None, None] - self.correct) / nt
        self.chg = 100.0 * self.changed / nt
        comp = g.get("components")
        if comp and "components" in res:
            nt5 = self.n_test[:, None, None, None, None]                 # unit, time, noise, part, kappa
            self.c_loss = 100.0 * (self.c_ref[:, None, None, None, None]
                                   - np.asarray(res["components"]["correct"], float)) / nt5
            self.c_chg = 100.0 * np.asarray(res["components"]["changed"], float) / nt5
        gau = g.get("gaussian")
        if gau and "gaussian" in res:                                    # unit, time, noise, rms
            self.g_loss = 100.0 * (self.c_ref[:, None, None, None]
                                   - np.asarray(res["gaussian"]["correct"], float)) / nt
            self.g_chg = 100.0 * np.asarray(res["gaussian"]["changed"], float) / nt

    def k(self, kappa: float) -> int:
        return [float(v) for v in self.kappa].index(float(kappa))

    def cell_rms(self, ti: int, ni: int) -> dict:
        return rms_types(self.res["err_cell"][ti][ni])

    def total_rms(self, ti: int, ni: int, ki: int) -> dict:
        return rms_types(self.res["err_total"][ti][ni][ki])


def temps_of(pair: str) -> list:
    return [temp_of(t) for t in pair.split(">")]


def equivalent_time_factors(times_s: list, y_ideal: list, targets: list, t_here: float, t0_pcm: float,
                            axis: str, rule: str) -> list:
    """Time at which the ideal cell loses as much as each target, over t_here; None where it is not defined.
    axis 'ln t': the stored times after t0; 'ln(t+t0)': all stored times, shifted by the PCM t0 (result either
    shifted back, 'ln(t+t0) back', or as ratio of the shifted times). rule: numpy interpolation or first crossing."""
    y_all = np.asarray(y_ideal, float)
    if np.any(np.diff(y_all) < 0):
        return [None] * len(targets)
    t = np.asarray(times_s, float)
    if axis == "ln t":
        keep = t > 0
        x, y = np.log(t[keep]), y_all[keep]
    else:
        x, y = np.log(t + t0_pcm), y_all
    out = []
    for tg in targets:
        xe = None
        if rule == "interp":
            if y[0] <= tg <= y[-1] and np.all(np.diff(y) > 0):
                xe = float(np.interp(tg, y, x))
        else:
            for i in range(1, len(x)):
                if y[i] >= tg > y[i - 1]:
                    xe = float(x[i - 1] + (tg - y[i - 1]) / (y[i] - y[i - 1]) * (x[i] - x[i - 1]))
                    break
        if xe is None:
            out.append(None)
        elif axis == "ln t":
            out.append(math.exp(xe) / t_here)
        elif axis == "ln(t+t0) back":
            out.append((math.exp(xe) - t0_pcm) / t_here)
        else:
            out.append(math.exp(xe) / (t_here + t0_pcm))
    return out


ET_VARIANTS = [(a, r) for a in ("ln t", "ln(t+t0)", "ln(t+t0) back") for r in ("interp", "first crossing")]


class Decision:
    """Every number of decision.json that follows from the stored counts, with our own arithmetic."""

    def __init__(self, env_cfg: dict, cfg4: dict, smoke: bool, jobs: list, results: dict, notes: list):
        self.cfg, self.cfg4, self.notes = env_cfg, cfg4, notes
        self.crit = env_cfg["criteria"]
        self.t_ref = env_cfg["time_label_ref"]
        reps = env_cfg["smoke"]["bootstrap_replicates"] if smoke else env_cfg["bootstrap"]["replicates"]
        self.st = {j["name"]: Stored(j, results[j["name"]]) for j in jobs if j["name"] in results}
        self.cells = [s for s in self.st.values() if s.job["part"] in ("A", "B")]
        self.part_b = [s for s in self.cells if s.job["part"] == "B"]
        self.refs = {s.job["top"]: s for s in self.st.values() if s.job["part"] == "ref"}
        self._groups = {}
        self._ideal_over_time = {}
        self.reps, self.base_seed, self.tie = reps, env_cfg["bootstrap"]["base_seed"], env_cfg["tie_dataset"]

    def groups(self, units: list) -> Groups:
        key = tuple(units)
        if key not in self._groups:
            self._groups[key] = Groups(units, self.reps, self.base_seed, self.tie)
        return self._groups[key]

    # ---------------------------------------------------------------------------------------- R2j
    def r2j(self) -> dict:
        compared, mism, unif_ref = 0, [], True
        for s in self.st.values():
            k0 = s.k(0)
            if "unif" in s.noise:
                ni = s.noise.index("unif")
                if np.any(s.correct[:, :, ni, k0] != s.c_ref[:, None]) or np.any(s.changed[:, :, ni, k0] != 0):
                    unif_ref = False
        for s in self.cells:
            ref = self.refs.get(s.job["top"])
            if ref is None:
                continue
            k0 = s.k(0)
            pos = {u: i for i, u in enumerate(ref.units)}
            if any(u not in pos for u in s.units):
                mism.append(f"{s.name}: units not in the ref job")
                continue
            rows = [pos[u] for u in s.units]
            for ti, tl in enumerate(s.times):
                for ni, nz in enumerate(s.noise):
                    if "+ea" in nz or tl not in ref.times or nz not in ref.noise:
                        continue
                    rt, rn = ref.times.index(tl), ref.noise.index(nz)
                    compared += 1
                    if np.any(s.correct[:, ti, ni, k0] != ref.correct[rows, rt, rn, 0]) or \
                            np.any(s.changed[:, ti, ni, k0] != ref.changed[rows, rt, rn, 0]):
                        mism.append(f"{s.name}|{tl}|{nz}")
        return {"compared": compared, "mismatches": mism, "unif_is_reference": unif_ref,
                "pass": bool(not mism and unif_ref)}

    # ---------------------------------------------------------------------------------------- conditions
    def condition(self, s: Stored) -> dict:
        j = s.job
        g = self.groups(s.units)
        ti = s.times.index(self.t_ref)
        k0, k1 = s.k(0), s.k(1)
        out = {"name": s.name, "part": j["part"], "scenario": j["scenario"], "ks": j["ks"], "col": j["col"],
               "L": j["L"], "pair": j["pair"], "slots": j["slots"], "family": j["ks"].split("|")[0],
               "temps_c": temps_of(j["pair"])}
        for nz in self.cfg["part_a"]["noise"]:
            ni = s.noise.index(nz)
            sm_l = g.split_means(s.loss[:, ti, ni, :])
            sm_c = g.split_means(s.chg[:, ti, ni, :])
            ml, mc = g.mean(sm_l, g.datasets), g.mean(sm_c, g.datasets)
            out[nz] = {"loss_pp": float(ml[k1]), "loss_ideal_cell_pp": float(ml[k0]),
                       "added_loss_pp": g.stat(s.loss[:, ti, ni, k1] - s.loss[:, ti, ni, k0]),
                       "changed_pp": float(mc[k1]), "changed_ideal_cell_pp": float(mc[k0]),
                       "added_changed_pp": g.stat(s.chg[:, ti, ni, k1] - s.chg[:, ti, ni, k0]),
                       "cell_rms_lsb": s.cell_rms(ti, ni), "total_rms_lsb": s.total_rms(ti, ni, k1),
                       "ideal_cell_rms_lsb": s.total_rms(ti, ni, k0)}
        out["e_forest_lsb"] = larger(s.cell_rms(ti, s.noise.index("unif")))
        out["clipped_share"] = {t: (s.res["n_clipped"][t] / s.res["n_analog"][t] if s.res["n_analog"][t] else None)
                                for t in TYPES}
        a = out["1"]["added_loss_pp"]
        out["q2"] = verdict_at_most(a["ci95"], self.crit["added_loss_pp"])
        out["q2_point"] = bool(a["mean"] <= self.crit["added_loss_pp"])
        return out

    # ---------------------------------------------------------------------------------------- slots
    def slots(self) -> dict:
        """(scenario, slot of M) -> record; U of the same scenario, group and node u."""
        u_of = {}
        for s in self.cells:
            for sl in s.job["slots"]:
                grp, fam, pos = sl.split(" ")
                if fam == "U":
                    u_of[(s.job["scenario"], grp, pos)] = s
        out = {}
        for s in self.cells:
            for sl in s.job["slots"]:
                grp, fam, pos = sl.split(" ")
                if fam != "M":
                    continue
                su = u_of.get((s.job["scenario"], grp, pos.split(">")[0]))
                if su is None:
                    continue
                if su.units != s.units:
                    self.notes.append(note("slots", f"{s.job['scenario']} {sl}: U and M have different units; "
                                                    "not compared", True))
                    continue
                g = self.groups(s.units)
                rec = {"scenario": s.job["scenario"], "slot": sl, "U": su.job["ks"], "M": s.job["ks"],
                       "pair_U": su.job["pair"], "pair_M": s.job["pair"]}
                tu, tm = su.times.index(self.t_ref), s.times.index(self.t_ref)
                for nz in self.cfg["part_a"]["noise"]:
                    nu, nm = su.noise.index(nz), s.noise.index(nz)
                    lu, lm_ = su.loss[:, tu, nu, su.k(1)], s.loss[:, tm, nm, s.k(1)]
                    cu, cm_ = su.chg[:, tu, nu, su.k(1)], s.chg[:, tm, nm, s.k(1)]
                    d = g.stat(lm_ - lu)
                    rec[nz] = {"loss_U_pp": g.stat(lu)["mean"], "loss_M_pp": g.stat(lm_)["mean"],
                               "diff_loss_pp": d, "diff_changed_pp": g.stat(cm_ - cu),
                               "verdicts": {f"{m:g}": verdict_equal(d["ci95"], m)
                                            for m in self.crit["equal_margins_pp"]}}
                out[(s.job["scenario"], sl)] = rec
        return out

    # ---------------------------------------------------------------------------------------- maps
    def point(self, g: Groups, loss: np.ndarray, chg: np.ndarray, kappa: list, e_forest: float) -> dict:
        """Added loss and added changed predictions against kappa: loss, chg (units, kappa)."""
        k0 = [float(v) for v in kappa].index(0.0)
        add_l = loss - loss[:, [k0]]
        add_c = chg - chg[:, [k0]]
        ml, bl = g.curve(add_l)
        out = {"loss_ideal_cell_pp": g.stat(loss[:, k0])["mean"], "changed_ideal_cell_pp": g.stat(chg[:, k0])["mean"],
               "added_loss_pp": [g.stat(add_l[:, i]) for i in range(len(kappa))],
               "added_changed_pp": [g.stat(add_c[:, i]) for i in range(len(kappa))],
               "tolerable_lsb": tolerable(kappa, ml, bl, self.crit["tolerances_pp"], e_forest)}
        return out

    def parts(self, g: Groups, comp: dict, whole_l, whole_c, part_l, part_c, base_l, base_c) -> dict:
        """whole_*: (units, time, noise, kappa of the parts); part_*: (units, time, noise, part, kappa);
        base_*: the ideal cell (units, time, noise)."""
        pts = {}
        for ci, tl in enumerate(comp["times"]):
            for cn, nz in enumerate(comp["noise"]):
                rec = {"whole": {"added_loss_pp": [g.stat(whole_l[:, ci, cn, i] - base_l[:, ci, cn])
                                                   for i in range(len(comp["kappa"]))],
                                 "added_changed_pp": [g.stat(whole_c[:, ci, cn, i] - base_c[:, ci, cn])
                                                      for i in range(len(comp["kappa"]))]}}
                for pi, pn in enumerate(comp["parts"]):
                    rec[pn] = {"added_loss_pp": [g.stat(part_l[:, ci, cn, pi, i] - base_l[:, ci, cn])
                                                 for i in range(len(comp["kappa"]))],
                               "added_changed_pp": [g.stat(part_c[:, ci, cn, pi, i] - base_c[:, ci, cn])
                                                    for i in range(len(comp["kappa"]))]}
                pts[f"{tl}|{nz}"] = rec
        return {"kappa": comp["kappa"], "points": pts}

    def part_arrays(self, s: Stored):
        """Losses of the whole cell error and of the ideal cell on the grid of the parts."""
        comp = s.res["grid"]["components"]
        ti = [s.times.index(t) for t in comp["times"]]
        ni = [s.noise.index(n) for n in comp["noise"]]
        ki = [s.k(k) for k in comp["kappa"]]
        whole_l = s.loss[:, ti][:, :, ni][:, :, :, ki]
        whole_c = s.chg[:, ti][:, :, ni][:, :, :, ki]
        base_l = s.loss[:, ti][:, :, ni][:, :, :, s.k(0)]
        base_c = s.chg[:, ti][:, :, ni][:, :, :, s.k(0)]
        return comp, whole_l, whole_c, base_l, base_c

    def map_of(self, s: Stored) -> dict:
        j = s.job
        g = self.groups(s.units)
        out = {"name": s.name, "scenario": j["scenario"], "ks": j["ks"], "L": j["L"], "slots": j["slots"],
               "pair": j["pair"], "kappa": [float(k) for k in s.kappa], "points": {}}
        iu = s.noise.index("unif")
        for ti, tl in enumerate(s.times):
            e_f = larger(s.cell_rms(ti, iu))
            for ni, nz in enumerate(s.noise):
                pt = self.point(g, s.loss[:, ti, ni, :], s.chg[:, ti, ni, :], s.kappa, e_f)
                pt["e_forest_lsb"] = e_f
                pt["cell_rms_here_lsb"] = larger(s.cell_rms(ti, ni))
                pt["total_rms_lsb"] = [larger(s.total_rms(ti, ni, ki)) for ki in range(len(s.kappa))]
                pt["equivalent_time_factor"] = {v: self.equivalent(s, tl, nz, pt, v) for v in ET_VARIANTS}
                out["points"][f"{tl}|{nz}"] = pt
        if "components" in s.res["grid"] and hasattr(s, "c_loss"):
            comp, whole_l, whole_c, base_l, base_c = self.part_arrays(s)
            out["parts"] = self.parts(g, comp, whole_l, whole_c, s.c_loss, s.c_chg, base_l, base_c)
            lm = s.res["components"]["level_mean_lsb"]
            top = j["top"]
            out["level_mean_rms_lsb"] = {tl: max(math.sqrt(float(np.mean(np.asarray(v[kd][:top + 1], float) ** 2)))
                                                 for kd in (0, 1)) for tl, v in lm.items()}
        ti, ni = s.times.index(self.t_ref), s.noise.index("1")
        a = g.stat(s.loss[:, ti, ni, s.k(self.crit["margin_kappa"])] - s.loss[:, ti, ni, s.k(0)])
        out["q3"] = verdict_at_most(a["ci95"], self.crit["margin_loss_pp"])
        out["q3_point"] = bool(a["mean"] <= self.crit["margin_loss_pp"])
        return out

    def equivalent(self, s: Stored, tl: str, nz: str, pt: dict, variant) -> list:
        """Equivalent time at one day (protocol: defined at one day only)."""
        n = len(s.kappa)
        ref = self.refs.get(s.job["top"])
        if tl != "1d" or ref is None or nz not in ref.noise:
            return [None] * n
        times = self.cfg4["times_inference_s"]
        if (ref.name, nz) not in self._ideal_over_time:
            g = self.groups(ref.units)
            sm = g.split_means(ref.loss[:, :, ref.noise.index(nz), 0])
            self._ideal_over_time[(ref.name, nz)] = [float(v) for v in g.mean(sm, g.datasets)]
        y = self._ideal_over_time[(ref.name, nz)]
        targets = [pt["loss_ideal_cell_pp"] + a["mean"] for a in pt["added_loss_pp"]]
        return equivalent_time_factors([float(times[t]) for t in ref.times], y, targets, float(times[tl]),
                                       float(self.cfg4["pcm_model"]["t0"]), variant[0], variant[1])

    # ---------------------------------------------------------------------------------------- pooled maps
    def pool_groups(self) -> dict:
        """Canonical key -> Part B cells: all, per limit, per family and target, per temperature pair."""
        out = {("all",): list(self.part_b)}
        for s in self.part_b:
            j = s.job
            fam = j["ks"].split("|")[0]
            targets = {round(float(sl.split(" ")[0].split("|")[2]), 9) for sl in j["slots"]}
            if len(targets) != 1:
                self.notes.append(note("pooled maps", f"{s.name}: slots with targets {sorted(targets)}; the "
                                                      "smallest is used", True))
            out.setdefault(("L", round(float(j["L"]), 9)), []).append(s)
            out.setdefault(("target", fam, min(targets)), []).append(s)
            tp, tr = temps_of(j["pair"])
            out.setdefault(("pair", tp, tr), []).append(s)
        return out

    @staticmethod
    def pool_key(stored_key: str):
        """Canonical key of a key of decision.json['pooled']."""
        if stored_key == "all":
            return ("all",)
        m = re.fullmatch(r"L=([0-9.eE+-]+)", stored_key)
        if m:
            return ("L", round(float(m.group(1)), 9))
        m = re.fullmatch(r"([UM]) ([0-9.eE+-]+) LSB target", stored_key)
        if m:
            return ("target", m.group(1), round(float(m.group(2)), 9))
        m = re.fullmatch(r"pair (-?[0-9.]+)>(-?[0-9.]+)", stored_key)
        if m:
            return ("pair", float(m.group(1)), float(m.group(2)))
        return None

    def pooled(self, cells: list) -> dict:
        s0 = cells[0]
        if any(s.units != s0.units or s.times != s0.times or s.noise != s0.noise or s.kappa != s0.kappa
               for s in cells):
            self.notes.append(note("pooled maps", "cells of a pooled group differ in units or grid; not derived",
                                   True))
            return {}
        g = self.groups(s0.units)
        out = {"cells": len(cells), "kappa": [float(k) for k in s0.kappa], "points": {}}
        iu = s0.noise.index("unif")
        loss = np.mean(np.stack([s.loss for s in cells]), axis=0)
        chg = np.mean(np.stack([s.chg for s in cells]), axis=0)
        for ti, tl in enumerate(s0.times):
            e_f = float(np.mean([larger(s.cell_rms(ti, iu)) for s in cells]))
            for ni, nz in enumerate(s0.noise):
                pt = self.point(g, loss[:, ti, ni, :], chg[:, ti, ni, :], s0.kappa, e_f)
                pt["e_forest_lsb"] = e_f
                pt["cell_rms_here_lsb"] = float(np.mean([larger(s.cell_rms(ti, ni)) for s in cells]))
                pt["total_rms_lsb"] = [float(np.mean([larger(s.total_rms(ti, ni, ki)) for s in cells]))
                                       for ki in range(len(s0.kappa))]
                out["points"][f"{tl}|{nz}"] = pt
        if all(hasattr(s, "c_loss") for s in cells):
            arr = [self.part_arrays(s) for s in cells]
            comp = arr[0][0]
            mean_of = (lambda i: np.mean(np.stack([a[i] for a in arr]), axis=0))
            out["parts"] = self.parts(g, comp, mean_of(1), mean_of(2),
                                      np.mean(np.stack([s.c_loss for s in cells]), axis=0),
                                      np.mean(np.stack([s.c_chg for s in cells]), axis=0), mean_of(3), mean_of(4))
        return out

    # ---------------------------------------------------------------------------------------- error-scale check
    def error_scale(self, conds: dict, pooled_all: dict) -> dict:
        """Real cells binned by their forest error against the pooled map read at the same error."""
        w = self.crit["error_bin_lsb"]
        bins = {}
        for s in self.cells:
            bins.setdefault(int(math.floor(conds[s.name]["e_forest_lsb"] / w)), []).append(s)
        pt = pooled_all.get("points", {}).get(f"{self.t_ref}|1")
        out = {}
        for b, cells in sorted(bins.items()):
            s0 = cells[0]
            if any(s.units != s0.units for s in cells):
                self.notes.append(note("error-scale check", f"bin {b}: conditions with different units; not derived",
                                       True))
                continue
            g = self.groups(s0.units)
            add_l, add_c = [], []
            for s in cells:
                ti, ni = s.times.index(self.t_ref), s.noise.index("1")
                add_l.append(s.loss[:, ti, ni, s.k(1)] - s.loss[:, ti, ni, s.k(0)])
                add_c.append(s.chg[:, ti, ni, s.k(1)] - s.chg[:, ti, ni, s.k(0)])
            e_mean = float(np.mean([conds[s.name]["e_forest_lsb"] for s in cells]))
            rec = {"bin_lsb": [b * w, (b + 1) * w], "conditions": len(cells), "mean_e_forest_lsb": e_mean,
                   "added_loss_pp": g.stat(np.mean(np.stack(add_l), axis=0)),
                   "added_changed_pp": g.stat(np.mean(np.stack(add_c), axis=0))}
            if pt is not None:
                x = np.asarray(pooled_all["kappa"], float) * pt["e_forest_lsb"]
                inside = x[0] <= e_mean <= x[-1]
                rec["map_added_loss_pp"] = float(np.interp(e_mean, x, [a["mean"] for a in pt["added_loss_pp"]])) \
                    if inside else None
                rec["map_added_changed_pp"] = float(np.interp(e_mean, x, [a["mean"] for a in pt["added_changed_pp"]])) \
                    if inside else None
            out[b] = rec
        return out

    # ---------------------------------------------------------------------------------------- ideal cell, Gaussian
    def ideal_cell(self, ref: Stored) -> dict:
        g = self.groups(ref.units)
        out = {}
        for ti, tl in enumerate(ref.times):
            for ni, nz in enumerate(ref.noise):
                out[f"{tl}|{nz}"] = {"loss_pp": g.stat(ref.loss[:, ti, ni, 0]),
                                     "changed_pp": g.stat(ref.chg[:, ti, ni, 0]),
                                     "total_rms_lsb": ref.total_rms(ti, ni, 0)}
        return out

    def gaussian(self, ref: Stored) -> dict:
        g = self.groups(ref.units)
        gau = ref.res["grid"]["gaussian"]
        rms = [0.0] + [float(r) for r in gau["rms_lsb"]]
        pts = {}
        for gi, tl in enumerate(gau["times"]):
            ti = ref.times.index(tl)
            for ni, nz in enumerate(ref.noise):
                add_l = np.concatenate([np.zeros((len(ref.units), 1)),
                                        ref.g_loss[:, gi, ni, :] - ref.loss[:, ti, ni, [0]]], axis=1)
                add_c = np.concatenate([np.zeros((len(ref.units), 1)),
                                        ref.g_chg[:, gi, ni, :] - ref.chg[:, ti, ni, [0]]], axis=1)
                ml, bl = g.curve(add_l)
                pts[f"{tl}|{nz}"] = {"added_loss_pp": [g.stat(add_l[:, i]) for i in range(len(rms))],
                                     "added_changed_pp": [g.stat(add_c[:, i]) for i in range(len(rms))],
                                     "tolerable_lsb": tolerable(rms, ml, bl, self.crit["tolerances_pp"], 1.0)}
        return {"rms_lsb": rms, "points": pts}


def note(topic: str, text: str, depends: bool) -> dict:
    """A finding of this run; the standing readings are listed apart."""
    return {"kind": "finding", "topic": topic, "note": text, "result_depends_on_reading": depends}


def guarded(tally: Tally, what: str, fn, default=None):
    """A part of the comparison that cannot be evaluated counts as a mismatch, with the error text."""
    try:
        return fn()
    except Exception as exc:  # noqa: BLE001
        tally.exact("evaluation errors", what, f"{type(exc).__name__}: {exc}", None)
        return default


def labels_of(D: Decision, conds: dict, slots: dict, maps: dict):
    """Label strings and point-estimate counts from the verdicts."""
    q2 = [c["q2"] for c in conds.values()]
    q3 = [m["q3"] for m in maps.values()]
    q1 = {}
    for m in D.crit["equal_margins_pp"]:
        v = [r["1"]["verdicts"][f"{m:g}"] for r in slots.values()]
        q1[f"within_{m:g}pp"] = (f"U_AND_M_ACCURACY: equal {v.count('equal')}, open {v.count('open')}, different "
                                 f"{v.count('different')} of {len(v)}")
    labels = {"Q1j": q1,
              "Q2j": f"CELL_ADDS_AT_MOST_{D.crit['added_loss_pp']:g}PP: at_most {q2.count('at_most')}, open "
                     f"{q2.count('open')}, above {q2.count('above')} of {len(q2)}",
              "Q3j": f"TWICE_THE_ERROR_ADDS_AT_MOST_{D.crit['margin_loss_pp']:g}PP: at_most {q3.count('at_most')}, "
                     f"open {q3.count('open')}, above {q3.count('above')} of {len(q3)}"}
    points = {"Q2j_point_estimates": f"{sum(1 for c in conds.values() if c['q2_point'])}/{len(conds)}",
              "Q3j_point_estimates": f"{sum(1 for m in maps.values() if m['q3_point'])}/{len(maps)}"}
    return labels, points


def compare_decision(dec: dict, D: Decision, tally: Tally, notes: list) -> dict:
    """Part 2: decision.json against our statistics of the stored counts."""
    box = {"conds": {}, "slots": {}, "maps": {}, "pooled": {}, "r2j_pass": None, "used": set(),
           "et_defined": 0, "et_use": None}

    def by_name(q: str, key: str, ours: dict, stored_rows: list, name_of) -> None:
        seen = set()
        for r in stored_rows:
            k = name_of(r)
            seen.add(k)
            if k not in ours:
                tally.exact(q, f"{key}/{k}", None, "stored, not derived by this check")
                continue
            tally.tree(q, f"{key}/{k}", ours[k], r)
        for k in ours:
            if k not in seen:
                tally.exact(q, f"{key}/{k}", "expected by this check", None)

    def sec_r2j():
        mine = D.r2j()
        st = dec["gate"]["R2j"]
        q = "R2j comparison"
        tally.exact(q, "gate/R2j/compared", mine["compared"], st["compared"])
        tally.exact(q, "gate/R2j/mismatches (number)", len(mine["mismatches"]), len(st["mismatches"]))
        tally.exact(q, "gate/R2j/unif_is_reference", mine["unif_is_reference"], st["unif_is_reference"])
        tally.exact(q, "gate/R2j/pass", mine["pass"], st["pass"])
        box["r2j_pass"] = mine["pass"]
        if mine["mismatches"]:
            notes.append(note("R2j", f"ideal-cell counts that differ from the ref job: {mine['mismatches'][:20]}",
                              False))

    def sec_conditions():
        box["conds"] = {s.name: D.condition(s) for s in D.cells}
        by_name("per-condition table", "conditions", box["conds"], dec["conditions"], lambda r: r["name"])

    def sec_slots():
        box["slots"] = D.slots()
        ours = {f"{k[0]} {k[1]}": v for k, v in box["slots"].items()}
        by_name("slot table", "slots", ours, dec["slots"], lambda r: f"{r['scenario']} {r['slot']}")

    def sec_maps():
        maps = box["maps"] = {s.name: D.map_of(s) for s in D.part_b}
        # equivalent times: which of our readings reproduces every stored value
        et_ok = {v: True for v in ET_VARIANTS}
        for m in dec["maps"]:
            for pk, sp in m["points"].items():
                mp = maps.get(m["name"], {}).get("points", {}).get(pk)
                se = sp.get("equivalent_time_factor")
                if mp is None or se is None:
                    continue
                box["et_defined"] += sum(1 for v in se if v is not None)
                for v in ET_VARIANTS:
                    mv = mp["equivalent_time_factor"][v]
                    if len(mv) != len(se) or any((a is None) != (b is None) or
                                                 (a is not None and abs(a - b) > TOL_MEAN * max(1.0, abs(b)))
                                                 for a, b in zip(mv, se)):
                        et_ok[v] = False
        fit = [v for v in ET_VARIANTS if et_ok[v]]
        use = box["et_use"] = fit[0] if fit else ET_VARIANTS[0]
        seen = set()
        for m in dec["maps"]:
            seen.add(m["name"])
            if m["name"] not in maps:
                tally.exact("maps", f"maps/{m['name']}", None, "stored, not derived by this check")
                continue
            om, sm = dict(maps[m["name"]]), dict(m)
            et = {pk: mp["equivalent_time_factor"][use] for pk, mp in om["points"].items()}
            om["points"] = {pk: {k: v for k, v in mp.items() if k != "equivalent_time_factor"}
                            for pk, mp in om["points"].items()}
            sm["points"] = {pk: {k: v for k, v in sp.items() if k != "equivalent_time_factor"}
                            for pk, sp in m["points"].items()}
            s_parts, o_parts = sm.pop("parts", None), om.pop("parts", None)
            tally.tree("maps", f"maps/{m['name']}", om, sm)
            if s_parts is not None:
                tally.tree("parts", f"maps/{m['name']}/parts", o_parts if o_parts is not None else {}, s_parts)
            for pk, sp in m["points"].items():
                if "equivalent_time_factor" in sp and pk in et:
                    tally.tree("equivalent times", f"maps/{m['name']}/points/{pk}/equivalent_time_factor", et[pk],
                               sp["equivalent_time_factor"])
        for nm in maps:
            if nm not in seen:
                tally.exact("maps", f"maps/{nm}", "expected by this check", None)
        if box["et_defined"] == 0:
            notes.append(note("equivalent time", "decision.json holds no equivalent time that is not null; our "
                              f"{len(ET_VARIANTS)} readings give null at the same places: "
                              f"{len(fit) == len(ET_VARIANTS)}. The interpolation itself is not tested by this run.",
                              False))
        else:
            notes.append(note("equivalent time", f"{box['et_defined']} stored values are not null. Readings tried "
                              f"(time axis, rule): {ET_VARIANTS}; reproducing every stored value: "
                              f"{fit if fit else 'none'}; compared with {use}.", True))

    def sec_pooled():
        pg = D.pool_groups()
        mine = box["pooled"] = {k: D.pooled(v) for k, v in pg.items()}
        mixed = []
        for sk, sv in dec["pooled"].items():
            ck = D.pool_key(sk)
            if ck is not None and ck not in mine and ck[0] == "target":      # second reading: the limit L
                alt = [s for s in D.part_b if s.job["ks"].split("|")[0] == ck[1]
                       and abs(float(s.job["L"]) - ck[2]) < 1e-9]
                if alt:
                    mine[ck], pg[ck] = D.pooled(alt), alt
                    notes.append(note("pooled maps", f"pooled/{sk}: no cells with this family and target; taken as "
                                      "family and limit L", True))
            if ck is None or ck not in mine:
                tally.exact("pooled maps", f"pooled/{sk}", None, "stored group, not derived by this check")
                continue
            box["used"].add(ck)
            om = mine[ck]
            tally.tree("pooled maps", f"pooled/{sk}", om, {k: v for k, v in sv.items() if k != "parts"})
            if sv.get("parts") is not None:
                tally.tree("parts", f"pooled/{sk}/parts", om.get("parts", {}), sv["parts"])
            pairs = {tuple(temps_of(s.job["pair"])) for s in pg[ck]}
            if len(pairs) > 1 and any("+ea" in pk for pk in sv.get("points", {})):
                mixed.append(sk)
        if mixed:
            notes.append(note("pooled maps", f"{len(mixed)} pooled groups hold cells of more than one temperature pair "
                              f"and store points with an activation-energy spread ({mixed[:8]}); the protocol pools "
                              "these per temperature pair only. The stored numbers were compared as they are.", False))
        for ck in mine:
            if ck not in box["used"]:
                tally.exact("pooled maps", f"pooled/{ck}", "group expected from the protocol", None)

    def sec_error_scale():
        es = D.error_scale(box["conds"], box["pooled"].get(("all",), {}))
        w = D.crit["error_bin_lsb"]
        by_name("error-scale check", "error_scale_check/bin", es, dec["error_scale_check"],
                lambda r: int(round(r["bin_lsb"][0] / w)))

    def sec_tables():
        for enc, sv in dec["ideal_cell"].items():
            ref = D.refs.get(N.TOP[enc])
            tally.tree("ideal-cell table", f"ideal_cell/{enc}", D.ideal_cell(ref) if ref else {}, sv)
        for enc, sv in dec["gaussian_error"].items():
            ref = D.refs.get(N.TOP[enc])
            tally.tree("Gaussian table", f"gaussian_error/{enc}", D.gaussian(ref) if ref else {}, sv)
        for enc, sv in dec["ties"].items():
            ref = D.refs.get(N.TOP[enc])
            tally.tree("tie shares (copy of the ref jobs)", f"ties/{enc}", ref.res.get("ties", {}) if ref else {}, sv)

    def sec_labels():
        labels, points = labels_of(D, box["conds"], box["slots"], box["maps"])
        tally.tree("labels", "labels_if_gate_passed", labels, dec["labels_if_gate_passed"])
        tally.tree("labels", "point_estimate_counts", points, dec["point_estimate_counts"])
        return labels, points

    known = {"gate", "labels", "labels_if_gate_passed", "point_estimate_counts", "conditions", "slots", "maps",
             "pooled", "error_scale_check", "ideal_cell", "gaussian_error", "ties", "end_jst"}
    other = sorted(k for k in dec if k not in known)
    if other:
        notes.append(note("decision.json", f"sections that this check does not know and did not compare: {other}",
                          False))
    for what, fn in (("R2j", sec_r2j), ("per-condition table", sec_conditions), ("slot table", sec_slots),
                     ("maps", sec_maps), ("pooled maps", sec_pooled), ("error-scale check", sec_error_scale),
                     ("ideal-cell, Gaussian and tie tables", sec_tables)):
        guarded(tally, what, fn)
    labels, points = guarded(tally, "labels", sec_labels, (None, None))
    return {"labels": labels, "point_estimate_counts": points, "r2j_pass": box["r2j_pass"],
            "conditions": len(box["conds"]), "slots": len(box["slots"]), "maps": len(box["maps"]),
            "pooled_groups": len(box["used"]), "equivalent_time_values": box["et_defined"],
            "equivalent_time_reading": list(box["et_use"]) if box["et_defined"] else None}


# ================================================================================================ part 3: R1j
R1J_LIMITS = {"max_dev_loss_pp": 1e-9, "max_dev_unif_rms_lsb": 1e-9, "max_dev_levels_lsb": 1e-9,
              "max_dev_lsb": 1e-9}


def check_r1j(dec: dict, jobs: list, results: dict, tally: Tally, notes: list, cfg: dict = None,
              smoke: bool = False) -> dict:
    """The R1j records of the jobs: present, passed, below the thresholds of the protocol; the summary of the gate."""
    q = "R1j records"
    c = (cfg or {}).get("r1j", {"split": 0, "device_seeds": 5})
    cfg_r1j = {"split": c["split"], "seeds": (cfg or {}).get("smoke", {}).get("r1j_device_seeds", c["device_seeds"])
               if smoke else c["device_seeds"]}
    n = n_lin = n_nl = n_lim = 0
    mx = {"max_dev_loss_pp": 0.0, "max_dev_unif_rms_lsb": 0.0, "max_dev_levels_lsb": 0.0}
    lim_dev, ideal_dev, rep_dev = 0.0, 0.0, 0.0
    failing, lim_failing = [], []
    for j in jobs:
        res = results.get(j["name"])
        if res is None:
            continue
        ch = res.get("checks", {})
        for k, thr in (("ideal_formula_unif_max_dev", 1e-12), ("replica_estimate_zero_max_dev", 1e-12)):
            v = ch.get(k)
            tally.exact(q, f"{j['name']}/checks/{k} <= {thr:g}", bool(v is not None and v <= thr), True)
        ideal_dev = max(ideal_dev, ch.get("ideal_formula_unif_max_dev") or 0.0)
        rep_dev = max(rep_dev, ch.get("replica_estimate_zero_max_dev") or 0.0)
        if j["part"] == "ref":
            continue
        r = res.get("r1j")
        tally.exact(q, f"{j['name']}/r1j present", r is not None, True)
        if r is None:
            failing.append(j["name"])
            continue
        n += 1
        linear = j["read"] is None
        n_lin += linear
        n_nl += not linear
        tally.exact(q, f"{j['name']}/r1j/pass", r.get("pass"), True)
        tally.exact(q, f"{j['name']}/r1j/kind fits the read", (r.get("kind") == "forest_2") == linear, True)
        ru = j.get("r1j_units")                    # protocol: split 0 and the first device seeds
        if linear or ru is not None:
            want = [u for u in j["units"] if u[1] == cfg_r1j["split"] and u[2] < cfg_r1j["seeds"]]
            tally.exact(q, f"{j['name']}/r1j_units as planned", sorted(map(tuple, ru or [])),
                        sorted(map(tuple, want)))
        if linear or "units" in r:
            tally.exact(q, f"{j['name']}/r1j/units", r.get("units"), len(ru or []))
        ok = bool(r.get("pass"))
        devs = {k: v for k, v in r.items() if k.startswith("max_dev")}
        tally.exact(q, f"{j['name']}/r1j/deviations stored", len(devs) > 0, True)
        if linear:
            for k in ("max_dev_loss_pp", "max_dev_unif_rms_lsb"):
                tally.exact(q, f"{j['name']}/r1j/{k} stored", k in devs, True)
        for k, v in devs.items():
            thr = R1J_LIMITS.get(k, 1e-9)
            good = bool(v is not None and v <= thr)
            tally.exact(q, f"{j['name']}/r1j/{k} <= {thr:g}", good, True)
            ok = ok and good
            kk = k if k in mx else "max_dev_levels_lsb"
            if v is not None and (linear or kk == "max_dev_levels_lsb"):
                mx[kk] = max(mx[kk], v)
        for k, v in r.items():
            if isinstance(v, bool) and k != "pass":
                tally.exact(q, f"{j['name']}/r1j/{k}", v, True)
                ok = ok and v
        if not ok:
            failing.append(j["name"])
        need_limit = (not linear) or j["part"] == "B"
        rl = res.get("r1j_limit")
        if need_limit:
            tally.exact(q, f"{j['name']}/r1j_limit present", rl is not None, True)
        if rl is not None:
            n_lim += 1
            good = bool(rl.get("pass") and rl.get("counts_equal") and rl.get("max_dev_rms_lsb") is not None
                        and rl["max_dev_rms_lsb"] <= 1e-6)
            tally.exact(q, f"{j['name']}/r1j_limit: passed, counts equal, rms within 1e-6 LSB", good, True)
            lim_dev = max(lim_dev, rl.get("max_dev_rms_lsb") or 0.0)
            if not good:
                lim_failing.append(j["name"])
        elif need_limit:
            lim_failing.append(j["name"])
    mine = {"n": n, "n_linear": n_lin, "n_nonlinear": n_nl, **mx, "failing": sorted(failing),
            "limit": {"n": n_lim, "max_dev_rms_lsb": lim_dev, "failing": sorted(lim_failing)},
            "ideal_formula_unif_max_dev": ideal_dev, "replica_estimate_zero_max_dev": rep_dev}
    mine["pass"] = bool(n > 0 and not failing and not lim_failing and ideal_dev <= 1e-12 and rep_dev <= 1e-12)
    st = dict(dec["gate"]["R1j"])
    st["failing"] = sorted(st.get("failing", []))
    if isinstance(st.get("limit"), dict):
        st["limit"] = dict(st["limit"], failing=sorted(st["limit"].get("failing", [])))
    tally.tree("R1j summary of the gate", "gate/R1j", mine, st, 1e-15)
    if n_nl == 0:
        notes.append(note("R1j", "no nonlinear-read condition in this run: the field names of a nonlinear R1j record "
                          "are not known to this check; any stored field 'max_dev*' is held against 1e-9 and any "
                          "stored flag must be true", False))
    return mine


# ================================================================================================ nonlinear test
def test_nonlinear(args) -> int:
    """Not part of R3j: our nonlinear read against S5i_poolsignoff.levels_any on stored pools, our nonlinear forest
    path with V0 = 1e4 V against our linear path, and the time of one unit per dataset."""
    sys.argv = sys.argv[:1]
    import S5i_poolsignoff as S5I            # for this comparison only
    cfg = json.loads((ROOT / "experiments" / "S5j_config.json").read_text())
    env = Env(cfg)
    pools = ROOT / "results" / "S4q_20261202_2158" / "pools"
    cases = [("U|supply|0.3|28|INV_Sn4|2.2224|0.7937", "sf27_v198>sfm40_v198"),
             ("U|dac_remap|0.3|24|INV_Sn4|2.0576|0.7348", "sf27_v162>sf85_v162")]
    reads = [None, (1.0, 0.5), (0.6, -0.5), (2.0, 0.0), (1.0, 0.0)]
    n = 2000
    worst = 0.0
    print("1. level grid under uniform drift: ours against S5i_poolsignoff.levels_any (2000 instances, 16 levels, "
          "both branch types)")
    cms = {}
    for ks, pair in cases:
        key = N.parse_ks(ks)
        hw = N.hw_name((key[3], key[4], key[5], key[6]))
        tp, tr = pair.split(">")
        job = {"ks": ks, "n": n, "pool_p": str((pools / f"{hw}@{tp}.npz").relative_to(ROOT)),
               "pool_r": str((pools / f"{hw}@{tr}.npz").relative_to(ROOT))}
        cm_p, cm_r = load_cell(env, job)
        cms[(ks, pair)] = (cm_p, cm_r)
        for node in ("dac_remap", "supply"):
            for read in reads:
                for tl in ("1d", "1y"):
                    a = env.a_unif(tl)
                    ours = level_grid(cm_p, cm_r, n, a, node, read)
                    ref = S5I.levels_any(cm_p, cm_r, n, a, node, read)
                    dev, flags, n_cl = 0.0, True, 0
                    for t in TYPES:
                        dev = max(dev, float(np.nanmax(np.abs(ours[t][0] - ref[t][0]))))
                        flags = flags and np.array_equal(ours[t][1], ref[t][1])
                        n_cl += int(ref[t][1].sum())
                    worst = max(worst, dev)
                    print(f"   {ks} {pair} node {node} read {read} {tl}: max |dev| {dev:.3g} LSB, clipping flags "
                          f"equal {flags} ({n_cl} clipped)")
    print(f"   largest deviation: {worst:.3g} LSB")

    print("2. forest path: nonlinear read with V0 = 1e4 V against the linear read (same draws)")
    worst_x, all_equal = 0.0, True
    for (ks, pair), (cm_p, cm_r) in cms.items():
        for node in ("dac_remap", "supply"):
            for ds in ("iris", "wine", "breast_cancer"):
                u = Unit(env, ds, 0, 0, n, cfg["replicas"], 15)
                for nz in ("unif", "1", "1+ea15"):
                    pcm = Pcm(env, u, nz, "1y", pair)
                    xl, cl_l = real_cell(cm_p, cm_r, u.theta, u.kind, u.idx, node, None, pcm.now, pcm.a_hat)
                    xn, cl_n = real_cell(cm_p, cm_r, u.theta, u.kind, u.idx, node, (1e4, 0.0), pcm.now, pcm.a_hat)
                    dev = float(np.max(np.abs(LSB * (xl - xn))))
                    same = u.counts(xl) == u.counts(xn) and np.array_equal(cl_l, cl_n)
                    worst_x, all_equal = max(worst_x, dev), all_equal and same
    print(f"   2 cells x 2 nodes x 3 forests x (unif, 1, 1+ea15) at one year: counts and clipping flags equal "
          f"{all_equal}, largest bound difference {worst_x:.3g} LSB")

    print("3. time of one unit per dataset (one year; unif, 0.25, 0.5, 1, 1+ea5, 1+ea15; six kappa; nonlinear read)")
    (cm_p, cm_r), pair = cms[cases[0]], cases[0][1]
    total = 0.0
    for ds in env.names:
        t0 = time.time()
        u = Unit(env, ds, 0, 0, n, cfg["replicas"], 15)
        n_ev = 0
        for nz in cfg["part_b"]["noise"]:
            pcm = Pcm(env, u, nz, "1y", pair)
            x, _ = real_cell(cm_p, cm_r, u.theta, u.kind, u.idx, "supply", (1.0, 0.5), pcm.now, pcm.a_hat)
            for kap in cfg["part_b"]["kappa"]:
                u.counts(pcm.x_id + kap * (x - pcm.x_id))
                n_ev += 1
        dt = time.time() - t0
        total += dt
        print(f"   {ds}: {dt:.1f} s for {n_ev} evaluations ({u.theta.size} bounds, {u.y.size} test inputs)")
    print(f"   five datasets: {total:.1f} s for 36 evaluations each")
    print(f"S5i_poolsignoff imported: {'S5i_poolsignoff' in sys.modules}; S5j_system imported: "
          f"{'S5j_system' in sys.modules}")
    return 0


# ================================================================================================ main
def main() -> int:
    ap = argparse.ArgumentParser(description="S5j independent check (R3j)")
    ap.add_argument("--run", help="results/S5j_<stamp>")
    ap.add_argument("--jobs", type=int, default=0, help="at most N cell jobs are recomputed from the pools")
    ap.add_argument("--units", type=int, default=0, help="at most N units per job are recomputed from the pools")
    ap.add_argument("--all-units", action="store_true", help="every unit (the stored error sums are then compared)")
    ap.add_argument("--all-times", action="store_true", help="main run: every time of the Part B jobs")
    ap.add_argument("--out", help="file for the result (default <run>/independent_check.json)")
    ap.add_argument("--test-nonlinear", action="store_true", help="test of the nonlinear read; not part of R3j")
    args = ap.parse_args()
    if args.test_nonlinear:
        return test_nonlinear(args)
    if not args.run:
        ap.error("--run is required")
    t_start = time.time()
    run = Path(args.run)
    if not run.is_absolute():
        run = ROOT / run if (ROOT / run).is_dir() else Path.cwd() / run
    cfg = json.loads((run / "config_used.json").read_text())
    info = json.loads((run / "run_info_init.json").read_text())
    smoke = bool(info.get("smoke", run.name.endswith("_smoke")))
    jobs = json.loads((run / "jobs.json").read_text())["jobs"]
    tally, notes = Tally(), []

    plan = json.loads((ROOT / "experiments" / "S5j_config.json").read_text())
    if plan != cfg:
        notes.append(note("plan", "config_used.json of the run differs from experiments/S5j_config.json; the check "
                          "uses config_used.json", False))
    results, missing = {}, []
    for j in jobs:
        f = run / "jobs" / f"{j['name']}.json"
        if f.exists():
            results[j["name"]] = json.loads(f.read_text())
        else:
            missing.append(j["name"])
    dec_path = run / "decision.json"
    dec = json.loads(dec_path.read_text()) if dec_path.exists() else None
    complete = not missing and dec is not None
    if missing:
        notes.append(note("run", f"{len(missing)} of {len(jobs)} jobs have no stored result: {missing[:10]}", False))

    # ------------------------------------------------------------------------------------------ part 1
    env = Env(cfg)
    chosen = choose_jobs([j for j in jobs if j["name"] in results], smoke, args.jobs)
    refs = [j for j in jobs if j["part"] == "ref" and j["name"] in results]
    t1 = time.time()
    part1 = []
    tie_reading = {}
    def one_job(j: dict) -> None:
        t_j = time.time()
        res = results[j["name"]]
        sel = pick_units(res["units"], args.units, args.all_units)
        units = [tuple(res["units"][i]) for i in sel]
        rec = {"job": j["name"], "part": j["part"]}
        if j["part"] == "ref":
            ours = compute_ref_job(env, j, units)
        else:
            times = list(j["grid"]["times"])
            if j["part"] == "B" and not smoke and not args.all_times:
                times = [cfg["time_label_ref"]]
            rec.update({"node": j["node"], "read": j["read"], "top": j["top"], "times": times})
            ours = compute_cell_job(env, j, units, times)
        compare_job(tally, j, ours, res, sel, tie_reading)
        rec.update({"units": len(sel), "evaluations": ours["evaluations"], "seconds": round(time.time() - t_j, 1)})
        part1.append(rec)
        print(f"  {j['name']}: part {j['part']}, {len(sel)} units, {ours['evaluations']} evaluations "
              f"({rec['seconds']} s)", flush=True)

    for j in refs + chosen:
        guarded(tally, f"job {j['name']}", lambda j=j: one_job(j))
    if tally.zero_differs:
        notes.append(note("error sums", f"{len(tally.zero_differs)} stored sums of squares are exactly zero where "
                          f"ours are not, or the reverse (both below the tolerance): {tally.zero_differs[:5]}", False))
    # tie shares: the reading that reproduces every stored share of the recomputed forests
    if tie_reading:
        fits = [rd for rd, rows in tie_reading.items() if all(r[1] for r in rows)]
        use = fits[0] if fits else "analog bounds"
        for where, _, v, st in tie_reading[use]:
            tally.close("tie shares", f"{where}/pairs", v["pairs"], st["pairs"], TOL_MEAN)
            tally.close("tie shares", f"{where}/inputs", v["inputs"], st["inputs"], TOL_MEAN)
        notes.append(note("tie shares", f"readings that reproduce every stored share of the recomputed forests: "
                          f"{fits if fits else 'none'}; compared with '{use}'", len(fits) != len(tie_reading)))
    seconds_pools = time.time() - t1
    def class_name(j: dict) -> str:
        return f"read {'linear' if j['read'] is None else list(j['read'])}, {j['node']}, top level {j['top']}"

    classes = sorted({class_name(p) for p in part1 if p["part"] != "ref"})
    recomputed = sum(1 for p in part1 if p["part"] != "ref")
    all_classes = sorted({class_name(j) for j in jobs if j["part"] != "ref"})

    # ------------------------------------------------------------------------------------------ parts 2 and 3
    summary, r1j = None, None
    if dec is not None:
        D = Decision(cfg, env.cfg4, smoke, jobs, results, notes)
        summary = compare_decision(dec, D, tally, notes)
        r1j = guarded(tally, "R1j records", lambda: check_r1j(dec, jobs, results, tally, notes, cfg, smoke),
                      {"pass": None})
        gate_pass = bool(r1j["pass"] and summary["r2j_pass"])
        tally.exact("gate", "gate/pass", gate_pass, dec["gate"]["pass"])
        if gate_pass:
            tally.tree("labels", "labels", summary["labels"] or {}, dec["labels"])
        else:
            notes.append(note("labels", "the gate does not pass by our numbers: 'labels' of decision.json was not "
                              f"compared (stored: {json.dumps(dec.get('labels'))[:200]})", False))
    else:
        notes.append(note("run", "no decision.json: only the counts from the pools were compared", False))
    n_findings = len(notes)
    for rd in READINGS:
        notes.append({"kind": "reading", "topic": rd["topic"], "note": f"{rd['reading']} [{rd['source']}]",
                      "result_depends_on_reading": rd["decides"], "smoke_run_20261211_0515": rd["smoke"]})

    # ------------------------------------------------------------------------------------------ result
    n_cmp = sum(e["compared"] for e in tally.q.values())
    ok = bool(tally.n_mismatched == 0 and complete and n_cmp > 0)
    out = {"check": "R3j", "experiment": "S5j", "run": str(args.run), "smoke": smoke,
           "date_jst": now_jst().isoformat(timespec="seconds"), "pass": ok, "complete": complete,
           "values_compared": n_cmp, "values_mismatched": tally.n_mismatched,
           "quantities": tally.q, "mismatches": tally.mismatches,
           "tolerances": {"means": TOL_MEAN, "intervals": TOL_CI, "a_hat": TOL_AHAT, "level_means_lsb": TOL_LEVEL,
                          "error_sums_relative": TOL_SUM, "counts_labels_flags": "exact"},
           "from_pools": {"jobs": part1, "cell_jobs_recomputed": recomputed,
                          "cell_jobs_in_run": sum(1 for j in jobs if j["part"] != "ref"),
                          "classes_recomputed": classes, "classes_in_run": all_classes,
                          "units_rule": "all" if args.all_units else "split seed 0, device seeds 0 and 1"
                                        + (f", first {args.units}" if args.units else ""),
                          "error_sums_compared": bool(args.all_units),
                          "limited_by_options": bool(args.jobs or args.units)},
           "from_counts": summary, "r1j": r1j, "notes": notes,
           "S5j_system_imported": "S5j_system" in sys.modules,
           "seconds": round(time.time() - t_start, 1), "seconds_from_pools": round(seconds_pools, 1)}
    out_path = Path(args.out) if args.out else run / "independent_check.json"
    write_json(out_path, _plain(out), indent=1)

    print(f"S5j independent check (R3j) of {args.run}{' (smoke)' if smoke else ''}")
    print(f"  from the pools: {len(refs)} ref jobs and {recomputed} of {out['from_pools']['cell_jobs_in_run']} cell "
          f"jobs, units: {out['from_pools']['units_rule']}; classes (read law, node, encoding) {len(classes)} of "
          f"{len(all_classes)} ({seconds_pools:.0f} s)")
    for name, e in tally.q.items():
        dev = "" if e["tolerance"] == "exact" else (f", largest deviation {e['max_dev']:.3g} (tolerance "
                                                    f"{e['tolerance']:g})")
        print(f"    {'ok  ' if e['mismatched'] == 0 else 'DIFF'} {name}: {e['compared']} compared{dev}"
              + (f", {e['mismatched']} differ" if e["mismatched"] else ""))
    for mm in tally.mismatches[:40]:
        print(f"  mismatch {mm['quantity']} at {mm['where']}: stored {repr(mm['stored'])[:120]}, ours "
              f"{repr(mm['ours'])[:120]}" + (f" ({mm['why']})" if mm.get("why") else ""))
    if tally.n_mismatched > 40:
        print(f"  ... {tally.n_mismatched - 40} more (the first 300 in {out_path.name})")
    for nt in notes[:n_findings]:
        print(f"  note ({nt['topic']}): {nt['note']}")
    print(f"  {len(READINGS)} readings of points the protocol leaves open are listed in {out_path.name} (notes)")
    if summary is not None:
        print(f"  labels (ours): {json.dumps(summary['labels'])}")
    if not complete:
        print("  the run is not complete (jobs or decision.json missing): R3j cannot pass yet")
    print(f"  {n_cmp} values compared, {tally.n_mismatched} differ")
    print(f"R3j: {'PASS' if ok else 'FAIL'} ({out['seconds']} s; written {out_path})")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
