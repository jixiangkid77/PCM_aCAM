"""S5f: the S1 compensation terms at every drift factor of the S4v grid.

Formulas and reference setting of S1 (experiments/S1_budget.py, experiments/S1_config.json):
  - replica estimate: 15 q(N, t) rms_l(sqrt(E[(G_l(t)/a_inf)^2])) / dg from the S1 replica Monte Carlo (same settings
    and seeds) at the time t(a) of each drift factor a of the grid, t(a) = t0 (a^(-1/0.049) - 1) (the S4v drift factor
    a(t) = ((t + t0)/t0)^-0.049; the named times 0, 1 d, 30 d and 1 y for the named grid points);
  - data-line DAC: 15 Delta / sqrt(12) rms_l(1 / M'(theta_l)), span-trimmed grid, from the input map on the nominal
    lower-divider curve of the read model at the drift factor a (factor a at the input remap, 1 at the supply node);
  - supply-line DAC (supply node): 15 gamma rms_l(g_l / dg), gamma = (1.8 / (2^b - 1)) a / (2 D), at every a;
  - the rms over the levels of the error column (16 levels for e15 columns, the first 15 for e14 columns).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Dict, List

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S1_budget as B  # noqa: E402

THETA = B.THETA
FS_V = B.FS_V
H_X = B.H_X
EXP = 0.049          # E4.a_uniform: a(t) = ((t + t0) / t0) ** -0.049


def rms(v) -> float:
    v = np.asarray(v, float)
    return float(np.sqrt(np.mean(v * v)))


def lk(col: str) -> str:
    """Level set of an error column: 'l15' (first 15 levels) for e14 columns, 'l16' otherwise."""
    return "l15" if col.startswith("e14") else "l16"


def time_of(a: float, t0: float, named: Dict[str, float], a_named: Dict[str, float]) -> float:
    for name, an in a_named.items():
        if abs(a - an) <= 1e-12:
            return float(named[name])
    return float(t0 * (a ** (-1.0 / EXP) - 1.0))


def replica_table(cfg4: dict, mc: dict, grid: List[float], a_named: Dict[str, float], log) -> List[dict]:
    """S1 replica Monte Carlo at the time of every drift factor of the grid (a = 1: t = 0)."""
    t0 = float(cfg4["pcm_model"]["t0"])
    named = {k: float(v) for k, v in cfg4["times_inference_s"].items()}
    out = []
    for i, a in enumerate(grid):
        t = 0.0 if abs(a - 1.0) <= 1e-12 else time_of(a, t0, named, a_named)
        key = next((k for k, v in named.items() if v == t), f"grid{i:02d}")
        c4 = dict(cfg4, times_inference_s=dict(cfg4["times_inference_s"], **{key: t}))
        r = B.replica_stats(c4, dict(mc, time=key), log)
        out.append({"a": a, "t_s": t, "time_key": key, "raw": r})
    return out


class Terms:
    """The three terms for one setting on one drift grid."""

    def __init__(self, setting: dict, rep_rows: List[dict], g_lo: float, dg: float):
        self.replicas = int(setting["replicas"])
        self.dl_grid, self.dl_bits = setting["dl"]
        self.sl_bits = int(setting["sl_bits"])
        self.g_lo, self.dg = float(g_lo), float(dg)
        self.rep: List[tuple] = []
        for r in rep_rows:
            raw = r["raw"]
            q = next(x["q_rms_ainf_over_ahat_minus_1"] for x in raw["per_N"] if int(x["N"]) == self.replicas)
            m2 = np.asarray(raw["m2_all_us2"], float)
            self.rep.append((float(r["a"]), {"l16": 15.0 * q * rms(np.sqrt(m2) / self.dg),
                                             "l15": 15.0 * q * rms(np.sqrt(m2[:15]) / self.dg)}))
        g_l = (self.g_lo + THETA * self.dg) / self.dg
        self.g_rms = {"l16": rms(g_l), "l15": rms(g_l[:15])}

    def e_rep(self, a: float, ls: str) -> float:
        for a_, v in self.rep:
            if abs(a - a_) <= 1e-12:
                return v[ls]
        raise KeyError(f"drift factor {a!r} is not on the grid")

    def e_sl(self, a: float, d_v: float, node: str, ls: str) -> float:
        if node != "supply":
            return 0.0
        gamma = (FS_V / (2 ** self.sl_bits - 1)) * a / (2.0 * d_v)
        return 15.0 * gamma * self.g_rms[ls]

    def e_dl(self, nom, d_v: float, node: str, a: float) -> Dict[str, float]:
        mf = a if node == "dac_remap" else 1.0

        def v(x):
            return nom.v_at(mf * (self.g_lo + np.asarray(x, float) * self.dg) * 1e-6 * d_v)
        slope = (v(THETA + H_X) - v(THETA - H_X)) / (2 * H_X)
        span = float(v(1.0) - v(0.0))
        if not np.all(np.isfinite(slope)) or np.any(slope <= 0) or not math.isfinite(span):
            return {"l16": math.inf, "l15": math.inf}
        step = (FS_V if self.dl_grid == "full" else span) / (2 ** self.dl_bits - 1)
        k = 15.0 * step / math.sqrt(12.0)
        return {"l16": k * rms(1.0 / slope), "l15": k * rms(1.0 / slope[:15])}

    def e_add(self, a: float, d_v: float, node: str, ls: str, edl: float) -> float:
        return math.sqrt(self.e_rep(a, ls) ** 2 + edl ** 2 + self.e_sl(a, d_v, node, ls) ** 2)
