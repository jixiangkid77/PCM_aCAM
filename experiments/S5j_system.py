"""S5j: forests on the final cells of S5i (protocol: experiments/S5j_protocol.md).

    python experiments/S5j_system.py init [--smoke]                        # prints results/S5j_<stamp>
    python experiments/S5j_system.py run --run results/S5j_<stamp> --budget-min 100    # repeat until done
    python experiments/S5j_system.py decide --run results/S5j_<stamp>
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import re
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5i_poolsignoff as I  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.pcm_model import apply_drift_and_read_noise, apply_programming_noise, drift_coefficients  # noqa: E402
from pcm_acam.row_model import violation_match  # noqa: E402

Q, N, P, E4, E5, SH = I.Q, I.N, I.P, I.E4, I.E5, I.SH
CFG = json.loads((ROOT / "experiments" / "S5j_config.json").read_text())
LSB, TYPES, TOP, X_DIGITAL = N.LSB, N.TYPES, N.TOP, N.X_DIGITAL
PARTS = ("level_mean", "rest", "shuffled", "gaussian")
FILES = ["experiments/S5j_config.json", "experiments/S5j_system.py", "experiments/S5i_poolsignoff.py",
         "experiments/S5i_config.json", "experiments/S4p_nonisothermal.py", "experiments/S4n_system_pvt.py",
         "experiments/S4r_posthoc_sinh.py", "experiments/E4_forest_system.py", "experiments/E5_reliability_cost.py",
         "experiments/E4_config.json", "experiments/E5_config.json", "src/pcm_acam/row_model.py",
         "src/pcm_acam/pcm_model.py", "src/pcm_acam/acam.py", "src/pcm_acam/trees.py"]


# ----------------------------------------------------------------------------------------------- helpers
def is_smoke(run: Path) -> bool:
    return run.name.endswith("_smoke")


def load_ctx() -> dict:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg = N.load_all()
    cfg5 = json.loads((ROOT / "experiments" / "E5_config.json").read_text())
    return {"cfg4": cfg4, "e3b": e3b, "cfg5": cfg5}


def unit_list(cfg4: dict, smoke: bool) -> List[tuple]:
    s = CFG["smoke"] if smoke else CFG["units"]
    names = s["datasets"] if smoke else list(cfg4["datasets"])
    return [(ds, sp, sd) for ds in names for sp in s["split_seeds"] for sd in range(s["device_seeds"])]


def predict(b: dict, th: np.ndarray) -> np.ndarray:
    """Labels of the CAM with the bounds th (bound violations only; -1 if no row matches), as S4n."""
    score = violation_match(b["x"], b["rows"], th).astype(float) @ b["rows"].row_value
    return np.where(score.max(axis=1) > 0, b["classes"][score.argmax(axis=1)], -1)


def v0_of(cm, theta: np.ndarray, read) -> np.ndarray:
    return read[0] * ((cm.g_lo + theta * (cm.g_hi - cm.g_lo)) / SH.G_REF) ** read[1]


def program(cm_p, theta: np.ndarray, kind: np.ndarray, idx: np.ndarray, read):
    """Threshold verify on the programming pool: the conductance at D of every bound (uS) and its clipping flag.
    read None: linear PCM (E4); (v0_ref, beta): s(V) = V0 sinh(V / V0), as in S4r and S5i."""
    if read is None:
        return cm_p.targets(theta, kind, idx)
    d = cm_p.d_v
    v0 = v0_of(cm_p, theta, read)
    v_t = E4.map_voltage(cm_p.map_curve, theta, 1.0, d, cm_p.g_lo, cm_p.g_hi)
    g = np.empty(theta.shape)
    cl = np.zeros(theta.shape, dtype=bool)
    for kd in (0, 1):
        sel = kind == kd
        if not sel.any():
            continue
        dp = cm_p.pool[kd].v_sp[idx[sel]] - cm_p.v_sp_nom[kd]
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            g_lin = cm_p.pool[kd].i_at(idx[sel], v_t[sel]) / (d - dp) * 1e6
            amp = g_lin * (d - dp) / SH.s_of(d - dp, v0[sel])
            g_ch = amp * SH.s_of(d, v0[sel]) / d
        cl[sel] = (g_ch > cm_p.g_max) | ~np.isfinite(g_ch)
        g[sel] = np.clip(np.where(np.isfinite(g_ch), g_ch, cm_p.g_max), 0.0, cm_p.g_max)
    return g, cl


def read_x(cm_r, g_now: np.ndarray, theta: np.ndarray, kind: np.ndarray, idx: np.ndarray, node: str, a_hat: float,
           read) -> np.ndarray:
    """Input-referred bound of every constraint on the read pool, with the references of the read point and the
    drift factor a_hat of the compensation. g_now: conductance at D now (uS)."""
    if read is None:
        return cm_r.theta_eff(g_now, kind, idx, node, a_hat)
    d = cm_r.d_v
    m = a_hat if node == "dac_remap" else 1.0
    d_eff = d if node == "dac_remap" else d / a_hat
    v0 = v0_of(cm_r, theta, read)
    x = np.empty(theta.shape)
    for kd in (0, 1):
        sel = kind == kd
        if not sel.any():
            continue
        vp = d_eff - (cm_r.pool[kd].v_sp[idx[sel]] - cm_r.v_sp_nom[kd])
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            cur = g_now[sel] * d / SH.s_of(d, v0[sel]) * 1e-6 * SH.s_of(vp, v0[sel])
        x[sel] = E5.x_of_v(cm_r, cm_r.pool[kd].v_at(idx[sel], cur), m)
    return x


def parse_noise(noise: str) -> Tuple[str, float, float]:
    """(kind, scale of the random parts, activation-energy spread in meV) of a PCM setting."""
    if noise == "unif":
        return "unif", 0.0, 0.0
    if "+ea" in noise:
        a, b = noise.split("+ea")
        return "all", float(a), float(b)
    return "all", float(noise), 0.0


def temp_of(tag: str) -> float:
    m = re.match(r"^(tt|ff|ss|sf|fs)(m?)(\d+)", tag)
    return (-1.0 if m.group(2) else 1.0) * float(m.group(3))


def zeta_sigma(ea_mev: float, temps: Tuple[float, float]) -> float:
    """Spread of ln G between programming and read temperature for an activation-energy spread (S4t)."""
    pt = CFG["pcm_temperature"]
    return ea_mev * 1e-3 / pt["k_eV_per_K"] * abs(1.0 / (temps[1] + pt["kelvin_offset"])
                                                 - 1.0 / (temps[0] + pt["kelvin_offset"]))


def replica_estimate(rep, draws: dict, t_idx: int, t_inf: float, p, zeta: np.ndarray) -> float:
    """The E4 replica estimate with the factor exp(zeta) on the replica conductances now."""
    g_t = np.full(draws["z_rep_prog"].shape[0], rep.replica_target())
    g_prog = apply_programming_noise(g_t, draws["z_rep_prog"], p)
    if t_inf == 0:
        g_now = g_prog
    else:
        nu = drift_coefficients(g_t, draws["z_rep_nu"], p)
        g_now = apply_drift_and_read_noise(g_prog, nu, t_inf, draws["z_rep_read"][t_idx], p)
    return float(np.mean(g_now * np.exp(zeta)) / np.mean(g_prog))


def scaled(draws: dict, p, sc: float):
    ps = dataclasses.replace(p, prog_noise_scale=p.prog_noise_scale * sc, read_noise_scale=p.read_noise_scale * sc)
    ds = dict(draws)
    ds["z_nu"], ds["z_rep_nu"] = sc * draws["z_nu"], sc * draws["z_rep_nu"]
    return ds, ps


def pcm_state(g_t: np.ndarray, draws: dict, noise: str, t_idx: int, t_inf: float, p, rep,
              temps: Optional[Tuple[float, float]] = None):
    """Conductances now and the replica estimate a_hat. noise 'unif': uniform drift, a_hat = a. 's': the AIHWKit
    statistics with the random parts (programming noise, drift-exponent spread, read noise) scaled by s; the mean
    drift exponent keeps its dependence on the state. 's+eaX': in addition an activation-energy spread of X meV
    between the temperatures of the pair, on the bounds and on the replicas."""
    kind, sc, ea = parse_noise(noise)
    if kind == "unif":
        return E4.pcm_states(g_t, draws, "unif", t_idx, t_inf, p, rep)
    ds, ps = scaled(draws, p, sc)
    g, a_hat = E4.pcm_states(g_t, ds, "all", t_idx, t_inf, ps, rep)
    if ea > 0:
        sz = zeta_sigma(ea, temps)
        g = g * np.exp(sz * draws["z_ea"])
        a_hat = replica_estimate(rep, ds, t_idx, t_inf, ps, sz * draws["z_rep_ea"])
    return g, a_hat


def unit_draws(ctx: dict, ds: str, split: int, seed: int, k: int, n: int, replicas: Optional[int]):
    """E4 draws and pool indices of one forest; replicas None keeps the 64 replicas of E4, a number takes the E5
    replica streams of that size. New streams: activation energy (bounds, replicas), shuffle keys, Gaussian error."""
    cfg4 = ctx["cfg4"]
    ds_idx = list(cfg4["datasets"]).index(ds)
    draws, idx = E4.forest_state(cfg4, ds_idx, split, seed, k, n)
    if replicas is not None:
        draws = dict(draws, **E5.replica_draws(cfg4, ctx["cfg5"], ds_idx, split, seed, int(replicas)))
    else:
        draws = dict(draws)
    st = CFG["rng_streams"]
    base = [cfg4["base_seed"], ds_idx, split, seed]
    n_rep = draws["z_rep_prog"].shape[0]
    draws["z_ea"] = np.random.default_rng(base + [st["ea_bounds"]]).standard_normal(k)
    draws["z_rep_ea"] = np.random.default_rng(base + [st["ea_replicas"], n_rep]).standard_normal(n_rep)
    draws["u_shuffle"] = np.random.default_rng(base + [st["shuffle"]]).random(k)
    draws["z_gauss"] = np.random.default_rng(base + [st["gaussian"]]).standard_normal(k)
    return draws, idx


class Acc:
    """Sums of squared errors per branch type: [n, n beyond 15 LSB, sum of squares of the others]."""

    def __init__(self):
        self.v = {t: [0, 0, 0.0] for t in TYPES}

    def add(self, e: np.ndarray, kind: np.ndarray, mask: np.ndarray) -> None:
        for kd, t in enumerate(TYPES):
            ek = e[(kind == kd) & mask]
            big = np.abs(ek) > LSB
            self.v[t][0] += int(ek.size)
            self.v[t][1] += int(big.sum())
            self.v[t][2] += float(np.sum(ek[~big] ** 2))


def rms_of(v: list) -> float:
    n = v[0] - v[1]
    return math.sqrt(v[2] / n) if n > 0 else math.nan


def level_means(cms: tuple, n: int, a: float, node: str, read) -> np.ndarray:
    """Mean error over the pool instances per branch type and level under uniform drift (in units of the input
    range), clipped instances and errors above 15 LSB left out: the part of the cell error that every bound of a
    level shares at this pair."""
    lv = I.levels_any(cms[0], cms[1], n, a, node, read)
    out = np.zeros((2, 16))
    for kd, t in enumerate(TYPES):
        e, cl = lv[t]
        ok = ~cl & (np.abs(e) <= LSB)
        cnt = ok.sum(axis=1)
        out[kd] = np.where(cnt > 0, np.where(ok, e, 0.0).sum(axis=1) / np.maximum(cnt, 1), 0.0) / LSB
    return out


def shuffle_map(kind: np.ndarray, lev: np.ndarray, analog: np.ndarray, u: np.ndarray) -> np.ndarray:
    """Permutation of the analog bounds within every (branch type, level), from the keys u."""
    perm = np.arange(kind.size)
    for kd in (0, 1):
        for lv in range(16):
            ix = np.flatnonzero(analog & (kind == kd) & (lev == lv))
            if ix.size > 1:
                perm[ix] = ix[np.argsort(u[ix], kind="stable")]
    return perm


def evaluate(ctx: dict, cms: Optional[tuple], units: List[tuple], top: int, node: Optional[str], read, n: int,
             times: List[str], noises: List[str], kappas: List[float], replicas: Optional[int],
             comp: Optional[dict] = None, temps: Optional[Tuple[float, float]] = None,
             gauss: Optional[dict] = None) -> dict:
    """Counts of correct and of changed predictions for every unit, time, PCM setting and error scale.
    cms None: the ideal cell only (kappa must be [0]).
    comp: times, PCM settings and scales at which the cell error is replaced by one of PARTS.
    gauss: times and rms values (LSB) of an independent Gaussian error on the ideal cell."""
    cfg4 = ctx["cfg4"]
    p, rep = E5.pcm_setup(cfg4)
    tl = list(cfg4["times_inference_s"])
    g_lo, dg = cfg4["circuit"]["g_lo_us"], cfg4["circuit"]["g_hi_us"] - cfg4["circuit"]["g_lo_us"]
    shape = (len(units), len(times), len(noises), len(kappas))
    correct = np.zeros(shape, dtype=np.int64)
    changed = np.zeros(shape, dtype=np.int64)
    a_hat_all = np.zeros(shape[:3])
    n_test, c_ref = [], []
    tot = [[[Acc() for _ in kappas] for _ in noises] for _ in times]
    cell = [[Acc() for _ in noises] for _ in times]
    n_clip = {t: 0 for t in TYPES}
    n_analog = {t: 0 for t in TYPES}
    refs: Dict[tuple, np.ndarray] = {}
    checks = {"ideal_formula_unif_max_dev": 0.0, "replica_estimate_zero_max_dev": 0.0}
    if comp:
        cshape = (len(units), len(comp["times"]), len(comp["noise"]), len(PARTS), len(comp["kappa"]))
        c_correct = np.zeros(cshape, dtype=np.int64)
        c_changed = np.zeros(cshape, dtype=np.int64)
        means = {tlab: level_means(cms, n, E4.a_uniform(float(cfg4["times_inference_s"][tlab]), p.t0), node, read)
                 for tlab in comp["times"]}
    if gauss:
        gshape = (len(units), len(gauss["times"]), len(noises), len(gauss["rms_lsb"]))
        g_correct = np.zeros(gshape, dtype=np.int64)
        g_changed = np.zeros(gshape, dtype=np.int64)
    for iu, (ds, split, seed) in enumerate(units):
        b = N.bundle(ds, split, cfg4["bits"])
        theta, kind = b["theta"], b["kind"]
        lev = np.round(theta * 15).astype(int)
        analog = lev <= top
        if (ds, split) not in refs:
            refs[(ds, split)] = predict(b, np.where(analog, theta, X_DIGITAL))
        pred_ref = refs[(ds, split)]
        n_test.append(int(b["y"].size))
        c_ref.append(int(np.sum(pred_ref == b["y"])))
        draws, idx = unit_draws(ctx, ds, split, seed, theta.size, n, replicas)
        g_nom = g_lo + theta * dg
        if cms is not None:
            g_t, clipped = program(cms[0], theta, kind, idx, read)
            for kd, t in enumerate(TYPES):
                n_analog[t] += int(np.sum((kind == kd) & analog))
                n_clip[t] += int(np.sum((kind == kd) & analog & clipped))
        if comp:
            perm = shuffle_map(kind, lev, analog, draws["u_shuffle"])
        for it, tlab in enumerate(times):
            t_idx, t_inf = tl.index(tlab), float(cfg4["times_inference_s"][tlab])
            for js, noise in enumerate(noises):
                g_id, a_hat = pcm_state(g_nom, draws, noise, t_idx, t_inf, p, rep, temps)
                if noise == "unif":
                    # the ideal cell is exact under uniform drift; the formula is kept as a check
                    checks["ideal_formula_unif_max_dev"] = max(checks["ideal_formula_unif_max_dev"],
                                                               float(np.max(np.abs((g_id / a_hat - g_lo) / dg - theta))))
                    x_id = theta.copy()
                else:
                    x_id = (g_id / a_hat - g_lo) / dg
                    if parse_noise(noise)[2] == 0:
                        ds_, ps_ = scaled(draws, p, parse_noise(noise)[1])
                        z0 = np.zeros(draws["z_rep_prog"].shape[0])
                        checks["replica_estimate_zero_max_dev"] = max(
                            checks["replica_estimate_zero_max_dev"],
                            abs(replica_estimate(rep, ds_, t_idx, t_inf, ps_, z0) - a_hat) if t_inf > 0 else 0.0)
                a_hat_all[iu, it, js] = a_hat
                if cms is not None:
                    g_now, a_hat2 = pcm_state(g_t, draws, noise, t_idx, t_inf, p, rep, temps)
                    assert a_hat2 == a_hat
                    x_dev = read_x(cms[1], g_now, theta, kind, idx, node, a_hat, read)
                    cell[it][js].add(LSB * (x_dev - x_id), kind, analog & ~clipped)
                for jk, kappa in enumerate(kappas):
                    # kappa = 1 is the cell itself, not the formula evaluated at 1
                    th = x_id if kappa == 0 else (x_dev if kappa == 1 else x_id + kappa * (x_dev - x_id))
                    pred = predict(b, np.where(analog, th, X_DIGITAL))
                    correct[iu, it, js, jk] = int(np.sum(pred == b["y"]))
                    changed[iu, it, js, jk] = int(np.sum(pred != pred_ref))
                    tot[it][js][jk].add(LSB * (th - theta), kind, analog)
                if comp and tlab in comp["times"] and noise in comp["noise"]:
                    ic, jc = comp["times"].index(tlab), comp["noise"].index(noise)
                    d = x_dev - x_id
                    mean = means[tlab][kind, lev]
                    ok = analog & ~clipped & (np.abs(LSB * d) <= LSB)
                    sig = np.array([math.sqrt(float(np.mean(d[ok & (kind == kd)] ** 2))) if (ok & (kind == kd)).any()
                                    else 0.0 for kd in (0, 1)])
                    parts = (mean, d - mean, d[perm], sig[kind] * draws["z_gauss"])
                    for part, d_part in enumerate(parts):
                        for jk, kappa in enumerate(comp["kappa"]):
                            pred = predict(b, np.where(analog, x_id + kappa * d_part, X_DIGITAL))
                            c_correct[iu, ic, jc, part, jk] = int(np.sum(pred == b["y"]))
                            c_changed[iu, ic, jc, part, jk] = int(np.sum(pred != pred_ref))
                if gauss and tlab in gauss["times"]:
                    ig = gauss["times"].index(tlab)
                    for je, e_ in enumerate(gauss["rms_lsb"]):
                        pred = predict(b, np.where(analog, x_id + e_ / LSB * draws["z_gauss"], X_DIGITAL))
                        g_correct[iu, ig, js, je] = int(np.sum(pred == b["y"]))
                        g_changed[iu, ig, js, je] = int(np.sum(pred != pred_ref))
    out = {"units": [list(u) for u in units], "n_test": n_test, "c_ref": c_ref, "correct": correct.tolist(),
           "changed": changed.tolist(), "a_hat": a_hat_all.tolist(),
           "err_total": [[[a.v for a in row] for row in plane] for plane in tot],
           "err_cell": [[a.v for a in row] for row in cell], "n_analog": n_analog, "n_clipped": n_clip,
           "checks": checks}
    if comp:
        out["components"] = {"correct": c_correct.tolist(), "changed": c_changed.tolist(),
                             "level_mean_lsb": {tlab: (LSB * m_).tolist() for tlab, m_ in means.items()}}
    if gauss:
        out["gaussian"] = {"correct": g_correct.tolist(), "changed": g_changed.tolist()}
    return out


def tie_shares(ctx: dict, units: List[tuple], top: int) -> dict:
    """Per forest: share of (test input, analog bound) pairs with the input exactly on the bound, and share of the
    test inputs with at least one such pair."""
    out = {}
    for ds, split in dict.fromkeys((u[0], u[1]) for u in units):
        b = N.bundle(ds, split, ctx["cfg4"]["bits"])
        analog = np.round(b["theta"] * 15).astype(int) <= top
        # amendment 2: the share of pairs is taken over the (input, analog bound) pairs; before, the digital bounds of
        # the 14-level encoding were in the denominator although their ties were not counted
        tie = (b["x"][:, b["rows"].cons_feat] == b["theta"][None, :])[:, analog]
        out[f"{ds}|{split}"] = {"pairs": float(tie.mean()) if tie.size else 0.0,
                                "inputs": float(tie.any(axis=1).mean()) if tie.size else 0.0}
    return out


# ----------------------------------------------------------------------------------------------- R1j
def r1j_linear(ctx: dict, cms: tuple, job: dict, units: List[tuple]) -> dict:
    """The evaluation of this plan against forest_2 of S4p (E4 replicas, one year, uniform drift and PCM statistics)."""
    ref = P.forest_2({"key": job["key"], "n": job["n"], "top": job["top"], "node": job["node"], "units": units},
                     cms[2], cms[3], ctx["cfg4"], ctx["e3b"])
    mine = evaluate(ctx, cms, units, job["top"], job["node"], None, job["n"], [CFG["time_label_ref"]],
                    ["unif", "1"], [1.0], None)
    out = {"units": len(units), "kind": "forest_2"}
    per = {"unif": {}, "all": {}}
    for iu, (ds, split, seed) in enumerate(units):
        for js, nm in enumerate(("unif", "all")):
            per[nm].setdefault(ds, []).append(100.0 * (mine["c_ref"][iu] - mine["correct"][iu][0][js][0])
                                              / mine["n_test"][iu])
    dev = 0.0
    for nm in per:
        a_ = ref["accuracy"][f"{job['node']}|{nm}"]
        dev = max(dev, abs(float(np.mean([np.mean(v) for v in per[nm].values()])) - a_["mean_loss_pp"]))
        for ds, v in per[nm].items():
            dev = max(dev, abs(float(np.mean(v)) - a_["per_dataset_pp"][ds]))
    out["max_dev_loss_pp"] = dev
    dev_r = 0.0
    for t in TYPES:
        mu = mine["err_cell"][0][0][t]
        ru = ref["unif"][t]
        dev_r = max(dev_r, abs(rms_of(mu) - ru["rms_lsb"]), abs((mu[0] - mu[1]) - ru["n"]), abs(mu[1] - ru["n_extreme"]))
    out["max_dev_unif_rms_lsb"] = dev_r
    out["pass"] = bool(dev <= 1e-9 and dev_r <= 1e-9)
    return out


def r1j_sinh(cms: tuple, job: dict, a: float) -> dict:
    """The nonlinear-read evaluation of this plan against the S5i pool evaluation on the level grid."""
    read, node, n = tuple(job["read"]), job["node"], job["n"]
    ref = I.levels_any(cms[0], cms[1], n, a, node, read)
    idx = np.arange(1, n + 1)
    dev, flags = 0.0, True
    for kd, t in enumerate(TYPES):
        kind = np.full(n, kd)
        for lev in range(16):
            theta = np.full(n, lev / 15.0)
            g, cl = program(cms[0], theta, kind, idx, read)
            e = LSB * (read_x(cms[1], a * g, theta, kind, idx, node, a, read) - theta)
            x, y = ref[t][0][lev], e
            flags = flags and bool(np.array_equal(ref[t][1][lev], cl)) and bool(np.array_equal(np.isnan(x), np.isnan(y)))
            ok = ~np.isnan(x) & ~np.isnan(y)
            if ok.any():
                dev = max(dev, float(np.max(np.abs(x[ok] - y[ok]))))
    return {"kind": "levels_any", "max_dev_lsb": dev, "flags_equal": flags, "pass": bool(flags and dev <= 1e-9)}


def r1j_limit(ctx: dict, cms: tuple, job: dict, units: List[tuple], temps: tuple) -> dict:
    """The nonlinear-read path with V0 = 1e4 V against the linear path, with PCM statistics and with an
    activation-energy spread (no earlier code covers the nonlinear read under these settings)."""
    args = (job["top"], job["node"])
    noises = CFG["r1j"]["limit_noise"]
    lin = evaluate(ctx, cms, units, *args, None, job["n"], [CFG["time_label_ref"]], noises, [1.0], job["replicas"],
                   None, temps)
    big = evaluate(ctx, cms, units, *args, (1e4, 0.0), job["n"], [CFG["time_label_ref"]], noises, [1.0],
                   job["replicas"], None, temps)
    dev = 0.0
    for js in range(len(noises)):
        for t in TYPES:
            dev = max(dev, abs(rms_of(lin["err_cell"][0][js][t]) - rms_of(big["err_cell"][0][js][t])))
    same = bool(lin["correct"] == big["correct"] and lin["changed"] == big["changed"])
    return {"counts_equal": same, "max_dev_rms_lsb": dev, "pass": bool(same and dev <= 1e-6)}


# ----------------------------------------------------------------------------------------------- jobs
def job_fn(job: dict) -> dict:
    out_p = Path(job["out"])
    if out_p.exists():
        return {"name": job["name"], "elapsed_s": 0.0, "skipped": True}
    t0 = time.time()
    ctx = load_ctx()
    units = [tuple(u) for u in job["units"]]
    res = {k: job[k] for k in ("name", "part", "top", "grid") if k in job}
    if job["part"] == "ref":
        res.update(evaluate(ctx, None, units, job["top"], None, None, job["n"], job["grid"]["times"],
                            job["grid"]["noise"], [0.0], job["replicas"], None, None, job["grid"].get("gaussian")))
        res["ties"] = tie_shares(ctx, units, job["top"])
    else:
        for k in ("scenario", "ks", "col", "L", "pair", "slots", "node", "read", "n", "pool_p", "pool_r"):
            res[k] = job[k]
        inst = {}
        for role in ("p", "r"):
            path = ROOT / job[f"pool_{role}"]
            if sha256_file(path) != job[f"sha_{role}"]:
                raise RuntimeError(f"{path} changed")
            inst[role] = N.load_pools(path)
        key = tuple(job["key"])
        cfg_c = N.cell_cfg_of(ctx["cfg4"], ctx["e3b"], key, job["n"])
        cms = (E4.CellModel(inst["p"], cfg_c, P.DESIGN, "6T2M"), E4.CellModel(inst["r"], cfg_c, P.DESIGN, "6T2M"),
               inst["p"], inst["r"])
        read = None if job["read"] is None else tuple(job["read"])
        temps = tuple(temp_of(tg) for tg in job["pair"].split(">"))
        r1_units = [tuple(u) for u in job["r1j_units"]]
        if read is None:
            res["r1j"] = r1j_linear(ctx, cms, job, r1_units)
        else:
            a = E4.a_uniform(float(ctx["cfg4"]["times_inference_s"][CFG["time_label_ref"]]), ctx["cfg4"]["pcm_model"]["t0"])
            res["r1j"] = r1j_sinh(cms, job, a)
        if read is not None or job["part"] == "B":
            res["r1j_limit"] = r1j_limit(ctx, cms, job, r1_units, temps)
        res.update(evaluate(ctx, cms, units, job["top"], job["node"], read, job["n"], job["grid"]["times"],
                            job["grid"]["noise"], [float(k) for k in job["grid"]["kappa"]], job["replicas"],
                            job["grid"].get("components"), temps))
    res["elapsed_s"] = round(time.time() - t0, 1)
    tmp = out_p.with_suffix(".tmp")
    write_json(tmp, res, indent=None)
    os.replace(tmp, out_p)
    return {"name": job["name"], "elapsed_s": res["elapsed_s"], "skipped": False}


def final_conditions(s5i: Path, smoke: bool) -> Tuple[List[dict], dict, dict]:
    st = json.loads((s5i / "state.json").read_text())
    if not smoke and st["status"] != "confirmed":
        raise SystemExit(f"the S5i run is not confirmed (status {st['status']})")
    last = json.loads((s5i / f"confirm_r{st['round']}.json").read_text())
    pools = {}
    for r in range(st["round"] + 1):
        f = s5i / f"confirm_r{r}.json"
        if f.exists():
            pools.update(json.loads(f.read_text())["pools"])
    return last["rows"], pools, st


def in_part_b(row: dict) -> bool:
    pb = CFG["part_b"]
    ex = pb["extra"]
    for s in row["slots"]:
        group, fam = s.split(" ")[0], s.split(" ")[1]
        if group in pb["groups"]:
            return True
        if group == ex["group"] and fam == ex["family"] and row["ks"].split("|")[1] == ex["cell_node"]:
            return True
    return False


def cname(row: dict) -> str:
    return f"{row['scenario']}__{row['ks'].replace('|', '_')}__{row['col'].replace('|', '_')}__{row['L']:g}"


def phase_init(args) -> int:
    run = make_run_dir(ROOT / "results", "S5j", args.smoke)
    s5i = ROOT / (CFG["s5i_smoke_run"] if args.smoke else CFG["s5i_run"])
    ctx = load_ctx()
    rows, pools, st = final_conditions(s5i, args.smoke)
    c5i = json.loads((s5i / "config_used.json").read_text())
    n = int(c5i["smoke"]["n_instances"] if args.smoke else c5i["n_instances"])
    units = unit_list(ctx["cfg4"], args.smoke)
    sm = CFG["smoke"]
    r1 = CFG["r1j"]
    r1_units = [u for u in units if u[1] == r1["split"] and u[2] < (sm["r1j_device_seeds"] if args.smoke
                                                                  else r1["device_seeds"])]
    (run / "jobs").mkdir()
    jobs, moved, dropped = [], [], []
    na = nb = 0
    for row in rows:
        part = "B" if in_part_b(row) else "A"
        if args.smoke:
            if part == "B" and nb >= sm["max_part_b"]:
                part = "A"
                moved.append(cname(row))
            if part == "A" and na >= sm["max_part_a"]:
                dropped.append(cname(row))
                continue
        na, nb = na + (part == "A"), nb + (part == "B")
        key = Q.parse_ks(row["ks"])
        fam, node, d, k, inv, w, l = key
        tp, tr = row["pair"].split(">")
        files = {}
        for role, tg in (("p", tp), ("r", tr)):
            rec = pools[f"{N.hw_name((k, inv, w, l))}@{tg}"]
            if not rec["pass"]:
                raise SystemExit(f"pool {rec['file']} did not pass R2i")
            files[role] = rec["file"]
        grid = CFG["part_b" if part == "B" else "part_a"]
        name = cname(row)
        jobs.append({"name": name, "part": part, "scenario": row["scenario"], "ks": row["ks"], "key": list(key),
                     "col": row["col"], "L": row["L"], "pair": row["pair"], "slots": row["slots"], "node": node,
                     "read": row["read"], "top": TOP["W14"] if row["col"].startswith("e14") else TOP["W15"], "n": n,
                     "pool_p": files["p"], "pool_r": files["r"], "sha_p": sha256_file(ROOT / files["p"]),
                     "sha_r": sha256_file(ROOT / files["r"]), "units": [list(u) for u in units],
                     "r1j_units": [list(u) for u in r1_units], "replicas": CFG["replicas"],
                     "grid": {k_: grid[k_] for k_ in ("times", "noise", "kappa", "components") if k_ in grid},
                     "out": str(run / "jobs" / f"{name}.json")})
    for enc, top in TOP.items():
        jobs.append({"name": f"ref_{enc}", "part": "ref", "top": top, "n": n, "units": [list(u) for u in units],
                     "replicas": CFG["replicas"], "grid": dict(CFG["reference"]),
                     "out": str(run / "jobs" / f"ref_{enc}.json")})
    jobs.sort(key=lambda j: (j["part"] != "ref", j["part"] != "B", j["name"]))
    write_json(run / "jobs.json", {"jobs": jobs}, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {
        "experiment": "S5j", "smoke": args.smoke, "s5i_run": s5i.name, "s5i_state": st, "n_instances": n,
        "units": len(units), "jobs": {p_: sum(j["part"] == p_ for j in jobs) for p_ in ("A", "B", "ref")},
        "smoke_moved_to_part_a": moved, "smoke_left_out": dropped,
        "start_jst": now_jst().isoformat(timespec="seconds"),
        "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT))
    return 0


def phase_run(args) -> int:
    """A job that fails raises and ends the segment; the finished jobs stay and the next segment resumes."""
    run = ROOT / args.run
    log = make_logger(run / "run.log")
    jobs = json.loads((run / "jobs.json").read_text())["jobs"]
    todo = [j for j in jobs if not Path(j["out"]).exists()]
    budget = args.budget_min * 60.0
    t0 = time.time()
    log(f"run: start ({len(todo)} of {len(jobs)} jobs to do, budget {args.budget_min} min)")
    info = {"start_jst": now_jst().isoformat(timespec="seconds"), "todo": len(todo)}
    done = 0
    it = iter(todo)
    with ProcessPoolExecutor(max_workers=CFG["workers"]) as ex:
        pending = set()
        while True:
            while len(pending) < CFG["workers"] and time.time() - t0 < budget:
                j = next(it, None)
                if j is None:
                    break
                pending.add(ex.submit(job_fn, j))
            if not pending:
                break
            fin, pending = wait(pending, return_when=FIRST_COMPLETED)
            for f in fin:
                r = f.result()
                done += 1
                log(f"  {r['name']}: {r['elapsed_s']} s ({done} of {len(todo)})")
    left = sum(not Path(j["out"]).exists() for j in jobs)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "done": done, "left": left,
                 "elapsed_s": round(time.time() - t0, 1)})
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json", info, indent=1)
    log(f"run: {'complete' if left == 0 else f'{left} jobs left'} ({info['elapsed_s']} s)")
    return 0


# ----------------------------------------------------------------------------------------------- decide
class Stat:
    """Means over the datasets of the means over the splits of a dataset; intervals from resampling the splits (the
    forests with their test sets) within each dataset, every split with all its device seeds."""

    def __init__(self, units: List[list], reps: int, seed: list, exclude: tuple = ()):
        self.names = [nm for nm in dict.fromkeys(u[0] for u in units) if nm not in exclude]
        self.groups = []
        for nm in self.names:
            splits = list(dict.fromkeys(u[1] for u in units if u[0] == nm))
            self.groups.append([np.array([i for i, u in enumerate(units) if u[0] == nm and u[1] == sp])
                                for sp in splits])
        rng = np.random.default_rng(seed)
        self.draws = [rng.integers(0, len(g), (reps, len(g))) for g in self.groups]

    def split_means(self, v: np.ndarray) -> List[np.ndarray]:
        return [np.array([v[ix].mean() for ix in g]) for g in self.groups]

    def mean(self, v: np.ndarray) -> float:
        return float(np.mean([sm.mean() for sm in self.split_means(v)]))

    def per_dataset(self, v: np.ndarray) -> Dict[str, float]:
        return {nm: float(sm.mean()) for nm, sm in zip(self.names, self.split_means(v))}

    def reps_of(self, v: np.ndarray) -> np.ndarray:
        return np.mean([sm[d].mean(axis=1) for sm, d in zip(self.split_means(v), self.draws)], axis=0)

    def interval(self, v: np.ndarray) -> List[float]:
        b = self.reps_of(v)
        return [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]

    def both(self, v: np.ndarray) -> dict:
        return {"mean": self.mean(v), "ci95": self.interval(v)}


def loss_arrays(n_test, c_ref, correct, changed) -> Tuple[np.ndarray, np.ndarray]:
    """Accuracy loss and changed predictions in percent points; the unit is the first axis."""
    c = np.asarray(correct, float)
    shp = (-1,) + (1,) * (c.ndim - 1)
    n = np.asarray(n_test, float).reshape(shp)
    return 100.0 * (np.asarray(c_ref, float).reshape(shp) - c) / n, 100.0 * np.asarray(changed, float) / n


TIE_EPS = 1e-9          # amendment 2: pp; the losses are ratios of counts, an exact tie shows up as +-1e-17


def crossing(x: List[float], y: List[float], level: float) -> Optional[float]:
    """First x at which y reaches the level, by linear interpolation between the grid values; None if never.
    A grid value within TIE_EPS of the level reaches it at that grid point (amendment 2)."""
    for i in range(1, len(x)):
        if y[i] >= level - TIE_EPS and y[i - 1] < level - TIE_EPS:
            if abs(y[i] - level) <= TIE_EPS:
                return float(x[i])
            return float(x[i - 1] + (level - y[i - 1]) / (y[i] - y[i - 1]) * (x[i] - x[i - 1]))
    return None


def tolerable(stat: Stat, added: np.ndarray, x: List[float], tol: float, scale: float = 1.0) -> dict:
    """Where the mean added value first reaches tol along x (times scale), with the interval of the resampled
    curves. A value beyond the grid is given as None with beyond_grid true."""
    k0 = crossing(x, [stat.mean(added[:, j]) for j in range(len(x))], tol)
    reps = np.stack([stat.reps_of(added[:, j]) for j in range(len(x))], axis=1)
    ks = np.array([math.inf if (c_ := crossing(x, list(r), tol)) is None else c_ for r in reps])
    ks.sort()                                       # order statistics; no interpolation between infinite values
    lo, hi = float(ks[int(math.floor(0.025 * (ks.size - 1)))]), float(ks[int(math.ceil(0.975 * (ks.size - 1)))])
    fin = (lambda v: None if not math.isfinite(v) else v * scale)
    return {"value": None if k0 is None else k0 * scale, "beyond_grid": k0 is None, "grid_max": x[-1] * scale,
            "ci95": [fin(lo), fin(hi)], "share_of_resamples_beyond_grid": float(np.mean(~np.isfinite(ks)))}


def at_most(ci: List[float], thr: float) -> str:
    return "at_most" if ci[1] <= thr else ("above" if ci[0] > thr else "open")


def equal_within(ci: List[float], m: float) -> str:
    return "equal" if (-m <= ci[0] and ci[1] <= m) else ("different" if (ci[0] > m or ci[1] < -m) else "open")


def tally(vals: List[str], order: tuple) -> str:
    return ", ".join(f"{k} {sum(v == k for v in vals)}" for k in order) + f" of {len(vals)}"


def phase_decide(args) -> int:
    run = ROOT / args.run
    smoke = is_smoke(run)
    jobs = json.loads((run / "jobs.json").read_text())["jobs"]
    missing = [j["name"] for j in jobs if not Path(j["out"]).exists()]
    if missing:
        raise SystemExit(f"{len(missing)} jobs not done")
    res = {j["name"]: json.loads(Path(j["out"]).read_text()) for j in jobs}
    cr = CFG["criteria"]
    reps = CFG["smoke"]["bootstrap_replicates"] if smoke else CFG["bootstrap"]["replicates"]
    cells = [j for j in jobs if j["part"] != "ref"]
    units = res[cells[0]["name"]]["units"]
    stat = Stat(units, reps, [CFG["bootstrap"]["base_seed"], 1])
    stat_nt = Stat(units, reps, [CFG["bootstrap"]["base_seed"], 2], tuple(CFG["tie_dataset"]))
    tref = CFG["time_label_ref"]
    cfg4 = load_ctx()["cfg4"]
    tsec = {k: float(v) for k, v in cfg4["times_inference_s"].items()}
    t0p = float(cfg4["pcm_model"]["t0"])

    def at(name: str, tlab: str, noise: str, kappa: float):
        g = res[name]["grid"]
        return (slice(None), g["times"].index(tlab), g["noise"].index(noise),
                [float(k) for k in g["kappa"]].index(float(kappa)))

    def two(v: np.ndarray) -> dict:
        return {**stat.both(v), "per_dataset": stat.per_dataset(v), "without_tie_dataset": stat_nt.both(v)}

    arrays = {j["name"]: loss_arrays(res[j["name"]]["n_test"], res[j["name"]]["c_ref"], res[j["name"]]["correct"],
                                     res[j["name"]]["changed"]) for j in jobs}

    # R1j
    r1_rows = [{"name": j["name"], **res[j["name"]]["r1j"]} for j in cells]
    lim_rows = [{"name": j["name"], **res[j["name"]]["r1j_limit"]} for j in cells if "r1j_limit" in res[j["name"]]]
    chk = {k: max(res[j["name"]]["checks"][k] for j in jobs) for k in ("ideal_formula_unif_max_dev",
                                                                         "replica_estimate_zero_max_dev")}
    r1 = {"n": len(r1_rows), "n_linear": sum(r["kind"] == "forest_2" for r in r1_rows),
          "n_nonlinear": sum(r["kind"] == "levels_any" for r in r1_rows),
          "max_dev_loss_pp": max([r["max_dev_loss_pp"] for r in r1_rows if r["kind"] == "forest_2"], default=0.0),
          "max_dev_unif_rms_lsb": max([r["max_dev_unif_rms_lsb"] for r in r1_rows if r["kind"] == "forest_2"],
                                      default=0.0),
          "max_dev_levels_lsb": max([r["max_dev_lsb"] for r in r1_rows if r["kind"] == "levels_any"], default=0.0),
          "failing": [r["name"] for r in r1_rows if not r["pass"]],
          "limit": {"n": len(lim_rows), "max_dev_rms_lsb": max([r["max_dev_rms_lsb"] for r in lim_rows], default=0.0),
                    "failing": [r["name"] for r in lim_rows if not r["pass"]]},
          **chk}
    r1["pass"] = bool(not r1["failing"] and not r1["limit"]["failing"] and chk["ideal_formula_unif_max_dev"] <= 1e-12
                      and chk["replica_estimate_zero_max_dev"] <= 1e-12)

    # R2j: the ideal cell is the same in every job of an encoding (settings without an activation-energy spread)
    r2 = {"compared": 0, "mismatches": [], "unif_is_reference": True}
    for enc, top in TOP.items():
        ref = res[f"ref_{enc}"]
        gr = ref["grid"]
        for j in cells:
            if j["top"] != top:
                continue
            g = res[j["name"]]["grid"]
            for it, tlab in enumerate(g["times"]):
                for js, noise in enumerate(g["noise"]):
                    if noise not in gr["noise"]:
                        continue
                    ir, jr = gr["times"].index(tlab), gr["noise"].index(noise)
                    r2["compared"] += 1
                    if not (np.array_equal(np.asarray(res[j["name"]]["correct"])[:, it, js, 0],
                                           np.asarray(ref["correct"])[:, ir, jr, 0])
                            and np.array_equal(np.asarray(res[j["name"]]["changed"])[:, it, js, 0],
                                               np.asarray(ref["changed"])[:, ir, jr, 0])):
                        r2["mismatches"].append([j["name"], tlab, noise])
        ju = gr["noise"].index("unif")
        r2["unif_is_reference"] = bool(r2["unif_is_reference"] and np.all(np.asarray(ref["changed"])[:, :, ju, 0] == 0))
    r2["pass"] = bool(not r2["mismatches"] and r2["unif_is_reference"])

    # per condition: the cell as designed against the ideal cell, at the reference time
    cond = []
    for j in cells:
        loss, chg = arrays[j["name"]]
        row = {"name": j["name"], "part": j["part"], "scenario": j["scenario"], "ks": j["ks"], "col": j["col"],
               "L": j["L"], "pair": j["pair"], "slots": j["slots"], "family": j["ks"].split("|")[0],
               "temps_c": [temp_of(tg) for tg in j["pair"].split(">")]}
        for noise in CFG["part_a"]["noise"]:
            i1, i0 = at(j["name"], tref, noise, 1), at(j["name"], tref, noise, 0)
            ec = res[j["name"]]["err_cell"][i1[1]][i1[2]]
            et = res[j["name"]]["err_total"][i1[1]][i1[2]]
            row[noise] = {"loss_pp": stat.mean(loss[i1]), "loss_ideal_cell_pp": stat.mean(loss[i0]),
                          "added_loss_pp": two(loss[i1] - loss[i0]),
                          "changed_pp": stat.mean(chg[i1]), "changed_ideal_cell_pp": stat.mean(chg[i0]),
                          "added_changed_pp": two(chg[i1] - chg[i0]),
                          "cell_rms_lsb": {t: rms_of(ec[t]) for t in TYPES},
                          "total_rms_lsb": {t: rms_of(et[i1[3]][t]) for t in TYPES},
                          "ideal_cell_rms_lsb": {t: rms_of(et[i0[3]][t]) for t in TYPES}}
        row["e_forest_lsb"] = max(row["unif"]["cell_rms_lsb"].values())
        row["clipped_share"] = {t: (res[j["name"]]["n_clipped"][t] / res[j["name"]]["n_analog"][t]
                                    if res[j["name"]]["n_analog"][t] else 0.0) for t in TYPES}
        row["q2"] = at_most(row["1"]["added_loss_pp"]["ci95"], cr["added_loss_pp"])
        row["q2_point"] = bool(row["1"]["added_loss_pp"]["mean"] <= cr["added_loss_pp"])
        cond.append(row)

    # Q1j: baseline against co-design cell of every slot
    by_slot = {(c["scenario"], s): c for c in cond for s in c["slots"]}
    q1_rows = []
    for (scn, s), cm_ in sorted(by_slot.items()):
        group, fam, nodes = s.split(" ")
        if fam != "M":
            continue
        cu = by_slot.get((scn, f"{group} U {nodes.split('>')[0]}"))
        if cu is None:
            continue
        row = {"scenario": scn, "slot": s, "U": cu["ks"], "M": cm_["ks"], "pair_U": cu["pair"], "pair_M": cm_["pair"]}
        for noise in CFG["part_a"]["noise"]:
            im, iu_ = at(cm_["name"], tref, noise, 1), at(cu["name"], tref, noise, 1)
            row[noise] = {"loss_U_pp": stat.mean(arrays[cu["name"]][0][iu_]), "loss_M_pp": stat.mean(arrays[cm_["name"]][0][im]),
                          "diff_loss_pp": two(arrays[cm_["name"]][0][im] - arrays[cu["name"]][0][iu_]),
                          "diff_changed_pp": two(arrays[cm_["name"]][1][im] - arrays[cu["name"]][1][iu_])}
            row[noise]["verdicts"] = {f"{m:g}": equal_within(row[noise]["diff_loss_pp"]["ci95"], m)
                                      for m in cr["equal_margins_pp"]}
        q1_rows.append(row)

    # the ideal cell over time, and an independent Gaussian error on it (per encoding)
    ref_tab, ref_curve, gauss_tab, ties = {}, {}, {}, {}
    for enc in TOP:
        r = res[f"ref_{enc}"]
        loss, chg = arrays[f"ref_{enc}"]
        gr = r["grid"]
        ties[enc] = r["ties"]
        ref_tab[enc] = {f"{tlab}|{noise}": {"loss_pp": two(loss[:, it, js, 0]), "changed_pp": two(chg[:, it, js, 0]),
                                            "total_rms_lsb": {t: rms_of(r["err_total"][it][js][0][t]) for t in TYPES}}
                        for it, tlab in enumerate(gr["times"]) for js, noise in enumerate(gr["noise"])}
        for js, noise in enumerate(gr["noise"]):
            ref_curve[(enc, noise)] = ([math.log(tsec[t] + t0p) for t in gr["times"]],
                                       [stat.mean(loss[:, it, js, 0]) for it in range(len(gr["times"]))])
        gg = gr.get("gaussian")
        if gg:
            gl, gc = loss_arrays(r["n_test"], r["c_ref"], r["gaussian"]["correct"], r["gaussian"]["changed"])
            xs = [0.0] + [float(e_) for e_ in gg["rms_lsb"]]
            gauss_tab[enc] = {"rms_lsb": xs, "points": {}}
            for ig, tlab in enumerate(gg["times"]):
                it = gr["times"].index(tlab)
                for js, noise in enumerate(gr["noise"]):
                    al = np.concatenate([np.zeros((gl.shape[0], 1)), gl[:, ig, js, :] - loss[:, it, js, :1]], axis=1)
                    ac = np.concatenate([np.zeros((gc.shape[0], 1)), gc[:, ig, js, :] - chg[:, it, js, :1]], axis=1)
                    gauss_tab[enc]["points"][f"{tlab}|{noise}"] = {
                        "added_loss_pp": [two(al[:, k_]) for k_ in range(len(xs))],
                        "added_changed_pp": [two(ac[:, k_]) for k_ in range(len(xs))],
                        "tolerable_lsb": {f"{tol:g}": tolerable(stat, al, xs, tol) for tol in cr["tolerances_pp"]}}

    def equivalent_time(enc: str, noise: str, level: float) -> Optional[float]:
        """Time at which the ideal cell loses as much (seconds), on the stored times; None if its loss is not
        non-decreasing over them or the level is outside (always so at the last stored time)."""
        if (enc, noise) not in ref_curve:
            return None
        xs, ys = ref_curve[(enc, noise)]
        if any(ys[i + 1] < ys[i] for i in range(len(ys) - 1)):
            return None
        c_ = crossing(xs, ys, level)
        return None if c_ is None else math.exp(c_) - t0p

    def map_points(names: List[str], top: int, with_time: bool) -> dict:
        """Added loss and changed predictions against kappa for the mean over the named jobs (per unit)."""
        g = res[names[0]]["grid"]
        kap = [float(k) for k in g["kappa"]]
        la = np.mean([arrays[nm][0] for nm in names], axis=0)
        ca = np.mean([arrays[nm][1] for nm in names], axis=0)
        enc = "W14" if top == TOP["W14"] else "W15"
        pts = {}
        for it, tlab in enumerate(g["times"]):
            ef = float(np.mean([max(rms_of(res[nm]["err_cell"][it][g["noise"].index("unif")][t]) for t in TYPES)
                                for nm in names]))
            for js, noise in enumerate(g["noise"]):
                al = la[:, it, js, :] - la[:, it, js, :1]
                ac = ca[:, it, js, :] - ca[:, it, js, :1]
                mean = [stat.mean(al[:, jk]) for jk in range(len(kap))]
                pt = {"e_forest_lsb": ef,
                      "cell_rms_here_lsb": float(np.mean([max(rms_of(res[nm]["err_cell"][it][js][t]) for t in TYPES)
                                                          for nm in names])),
                      "loss_ideal_cell_pp": stat.mean(la[:, it, js, 0]),
                      "changed_ideal_cell_pp": stat.mean(ca[:, it, js, 0]),
                      "added_loss_pp": [two(al[:, jk]) for jk in range(len(kap))],
                      "added_changed_pp": [two(ac[:, jk]) for jk in range(len(kap))],
                      "total_rms_lsb": [float(np.mean([max(rms_of(res[nm]["err_total"][it][js][jk][t]) for t in TYPES)
                                                       for nm in names])) for jk in range(len(kap))],
                      "tolerable_lsb": {f"{tol:g}": tolerable(stat, al, kap, tol, ef) for tol in cr["tolerances_pp"]}}
                if with_time:
                    # amendment 2: defined at one day only (the protocol), and at every kappa (kappa 0 is the ideal
                    # cell, factor 1 where the ideal-cell loss rises into one day)
                    eq = [equivalent_time(enc, noise, pt["loss_ideal_cell_pp"] + mean[jk]) if tlab == "1d" else None
                          for jk in range(len(kap))]
                    pt["equivalent_time_factor"] = [None if e_ is None else e_ / tsec[tlab] for e_ in eq]
                pts[f"{tlab}|{noise}"] = pt
        return {"kappa": kap, "points": pts}

    def part_points(names: List[str]) -> Optional[dict]:
        g = res[names[0]]["grid"]
        cp = g.get("components")
        if not cp:
            return None
        kap = [float(k) for k in g["kappa"]]
        la = np.mean([arrays[nm][0] for nm in names], axis=0)
        ca = np.mean([arrays[nm][1] for nm in names], axis=0)
        pl, pc = zip(*[loss_arrays(res[nm]["n_test"], res[nm]["c_ref"], res[nm]["components"]["correct"],
                                   res[nm]["components"]["changed"]) for nm in names])
        pl, pc = np.mean(pl, axis=0), np.mean(pc, axis=0)
        out = {"kappa": cp["kappa"], "points": {}}
        for ic, tlab in enumerate(cp["times"]):
            it = g["times"].index(tlab)
            for jc, noise in enumerate(cp["noise"]):
                js = g["noise"].index(noise)
                row = {"whole": {"added_loss_pp": [two(la[:, it, js, kap.index(float(k_))] - la[:, it, js, 0])
                                                   for k_ in cp["kappa"]],
                                 "added_changed_pp": [two(ca[:, it, js, kap.index(float(k_))] - ca[:, it, js, 0])
                                                      for k_ in cp["kappa"]]}}
                for part, nm_ in enumerate(PARTS):
                    row[nm_] = {"added_loss_pp": [two(pl[:, ic, jc, part, jk] - la[:, it, js, 0])
                                                  for jk in range(len(cp["kappa"]))],
                                "added_changed_pp": [two(pc[:, ic, jc, part, jk] - ca[:, it, js, 0])
                                                     for jk in range(len(cp["kappa"]))]}
                out["points"][f"{tlab}|{noise}"] = row
        return out

    # Part B: the maps
    bj = [j for j in cells if j["part"] == "B"]
    maps = []
    for j in bj:
        entry = {"name": j["name"], "scenario": j["scenario"], "ks": j["ks"], "L": j["L"], "slots": j["slots"],
                 "pair": j["pair"], **map_points([j["name"]], j["top"], True)}
        cp = res[j["name"]]["grid"].get("components")
        if cp:
            entry["parts"] = part_points([j["name"]])
            entry["level_mean_rms_lsb"] = {
                tlab: float(np.sqrt(np.mean(np.asarray(res[j["name"]]["components"]["level_mean_lsb"][tlab])
                                            [:, :j["top"] + 1] ** 2, axis=1)).max()) for tlab in cp["times"]}
        jm = entry["kappa"].index(float(cr["margin_kappa"]))
        a2 = entry["points"][f"{tref}|1"]["added_loss_pp"][jm]
        entry["q3"] = at_most(a2["ci95"], cr["margin_loss_pp"])
        entry["q3_point"] = bool(a2["mean"] <= cr["margin_loss_pp"])
        maps.append(entry)
    pooled = {}
    groups = [("all", bj)] + [(f"L={L_:g}", [j for j in bj if j["L"] == L_]) for L_ in sorted({j["L"] for j in bj})]
    groups += [(f"{fam_} {'0.2' if lo_ else '0.3'} LSB target", [j for j in bj if j["ks"].startswith(fam_)
                                                                 and (j["L"] <= 0.25) == lo_])
               for fam_ in ("U", "M") for lo_ in (True, False)]
    groups += [(f"pair {tc}", [j for j in bj if ">".join(f"{temp_of(tg):g}" for tg in j["pair"].split(">")) == tc])
               for tc in sorted({">".join(f"{temp_of(tg):g}" for tg in j["pair"].split(">")) for j in bj})]
    for lab, sel in groups:
        if sel:
            pooled[lab] = {"cells": len(sel), **map_points([j["name"] for j in sel], TOP["W15"], False),
                           "parts": part_points([j["name"] for j in sel])}
            if not lab.startswith("pair "):
                # amendment 1: settings with an activation-energy spread are pooled per temperature pair only
                pooled[lab]["points"] = {k_: v_ for k_, v_ in pooled[lab]["points"].items()
                                         if parse_noise(k_.split("|")[1])[2] == 0}

    # the error scale against real cells: conditions binned by their own error, at kappa = 1
    kcheck = []
    if "all" in pooled:
        pa = pooled["all"]["points"][f"{tref}|1"]
        xs = [k_ * pa["e_forest_lsb"] for k_ in pooled["all"]["kappa"]]
        w = cr["error_bin_lsb"]
        for b0 in sorted({math.floor(c["e_forest_lsb"] / w) for c in cond}):
            sel = [c for c in cond if math.floor(c["e_forest_lsb"] / w) == b0]
            al = np.mean([arrays[c["name"]][0][at(c["name"], tref, "1", 1)] - arrays[c["name"]][0][at(c["name"], tref, "1", 0)]
                          for c in sel], axis=0)
            ac = np.mean([arrays[c["name"]][1][at(c["name"], tref, "1", 1)] - arrays[c["name"]][1][at(c["name"], tref, "1", 0)]
                          for c in sel], axis=0)
            e_ = float(np.mean([c["e_forest_lsb"] for c in sel]))
            inside = xs[0] <= e_ <= xs[-1]
            kcheck.append({"bin_lsb": [b0 * w, (b0 + 1) * w], "conditions": len(sel), "mean_e_forest_lsb": e_,
                           "added_loss_pp": two(al), "added_changed_pp": two(ac),
                           "map_added_loss_pp": float(np.interp(e_, xs, [a_["mean"] for a_ in pa["added_loss_pp"]]))
                           if inside else None,
                           "map_added_changed_pp": float(np.interp(e_, xs, [a_["mean"] for a_ in pa["added_changed_pp"]]))
                           if inside else None})

    gate = bool(r1["pass"] and r2["pass"])
    q1v = {f"{m:g}": [r["1"]["verdicts"][f"{m:g}"] for r in q1_rows] for m in cr["equal_margins_pp"]}
    labels = {"Q1j": {f"within_{m}pp": "U_AND_M_ACCURACY: " + tally(v, ("equal", "open", "different"))
                      for m, v in q1v.items()},
              "Q2j": f"CELL_ADDS_AT_MOST_{cr['added_loss_pp']:g}PP: " + tally([c["q2"] for c in cond],
                                                                             ("at_most", "open", "above")),
              "Q3j": f"TWICE_THE_ERROR_ADDS_AT_MOST_{cr['margin_loss_pp']:g}PP: "
                     + tally([m["q3"] for m in maps], ("at_most", "open", "above"))}
    points = {"Q2j_point_estimates": f"{sum(c['q2_point'] for c in cond)}/{len(cond)}",
              "Q3j_point_estimates": f"{sum(m['q3_point'] for m in maps)}/{len(maps)}"}
    out = {"gate": {"R1j": r1, "R2j": r2, "pass": gate}, "labels": labels if gate else {},
           "labels_if_gate_passed": labels, "point_estimate_counts": points, "conditions": cond, "slots": q1_rows,
           "maps": maps, "pooled": pooled, "error_scale_check": kcheck, "ideal_cell": ref_tab,
           "gaussian_error": gauss_tab, "ties": ties, "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision.json", out, indent=1)
    print(json.dumps({"gate": {"R1j": r1["pass"], "R2j": r2["pass"]}, "labels": labels, **points}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("init")
    p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("run")
    p.add_argument("--run", required=True)
    p.add_argument("--budget-min", type=float, default=100.0)
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
