#!/usr/bin/env python3
"""S5a check R4a: independent re-simulation of a fixed sample of jobs.

Written from experiments/S5a_protocol.md and experiments/S5a_config.json (plan) only; it builds its
own netlists around the stored extracted subcircuits (<run>/pex/<cell>/<cell>_sub.spice) and
compares with the stored results (<run>/results.jsonl).

Sample (fixed): the two cells (U and M) of pair p00, every condition present in the run, both drift
ends (a = 1 and a(1y) = (t_life / t0)^(-nu)), and their match-line jobs.

Compared quantities and tolerances (plan, check R4a):
  - settling times (lower and upper branch, every level and x_prev, and the largest per branch):
    |own - stored| <= max(3 % of stored, 0.5 ns);
  - static power (mean and max over the 16 x 16 DC grid) and leakage (largest over j): 1 %;
  - t_s, C_ML per cell and C_ML per row: 1 %.

Usage: python3 experiments/S5a_independent/s5a_independent_check.py --run results/<S5a run>
Writes <run>/independent_check.json and prints a summary.

ngspice is run one process at a time; before every run the script waits until no other ngspice
process is running (pgrep -x ngspice).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam import spice_iv  # noqa: E402
from pcm_acam.branch_post import IVCurve  # noqa: E402

PAIR = "p00"
I_FLOOR = 1e-9          # floor of the divider I-V curves (protocol: 1 nA)
DIV_STEP = 1e-4         # data-line step of the divider-curve sweeps (V)
TOL_SETTLE_REL = 0.03
TOL_SETTLE_ABS = 0.5e-9
TOL_REL = 0.01

INTERPRETATION = [
    "Characterization scalars V_sw, V_Y*, V_sw,up are taken from the stored characterization.json at "
    "P = (corner, t_p, VDD) and R = (corner, t_r, VDD); the divider curves are obtained here from the "
    "extracted cell: DC sweep of DL from 0 to VDD in 0.1 mV steps with X held at V_sw and Y held at V_Y* "
    "by voltage sources (ML and VPWR at VDD, SL ports at 0, no PCM); drain current = current delivered by "
    "the holding source; log-current interpolation (pcm_acam.branch_post.IVCurve), floor 1 nA.",
    "Cell key fields family|node|D|k|inverter|w|l: node 'dac_remap' = input remap (supplies V_sw(R) + D, "
    "V_Y*(R) + D, map at a G(x) D), node 'supply' = supply node (supplies + D / a, map at G(x) D).",
    "Programming at P: lower G(theta_j); upper I_div,Y,P(M_P(theta_j)) / D; at R both multiplied by a.",
    "PCM: resistor 1 / (a G) from the SL port of the cell to the divider node (X lower, Y upper), "
    "0.5 fF from the divider node to ground. VGND and VNB at 0, VPWR and VPB at VDD (one source).",
    "Settling (per job, 16 levels x x_prev in {0, 1}): both bounds at level j, the data line steps "
    "M(x_prev) -> M(theta_j) at t_edge = 1 ns over 0.1 ns; the initial state is the DC operating point "
    "at M(x_prev). Band of a decision node (X lower, Z upper) = [min, max] of its DC values with the data "
    "line at M(theta_j - 0.01 LSB) and M(theta_j + 0.01 LSB), LSB = 1/15 in x. Settling time = time of "
    "the last exit from the band after t_edge, measured from t_edge, linearly interpolated between "
    "samples; 0 if the node never leaves the band after the edge; unsettled if the last sample is "
    "outside. All 32 cases of a job are independent copies in one netlist (shared time step).",
    "Transient: .tran 10 ps, stop 1.2 us, maximum step 0.1 ns; if any case is unsettled the job is run "
    "again with stop 6 us; if still unsettled, once more with stop 60 us and maximum step stop / 12000 "
    "(amendment 1). Options reltol=1e-6 vntol=1e-9 abstol=1e-15.",
    "Stored values per case: the original record unless its value is not finite and an amendment record "
    "for the same (cell, condition, drift end) exists; then the amendment's value.",
    "Static power: both bounds at level j, data line at M(theta_i), i, j = 0..15, ML held at VDD; "
    "P = V_SL,lo I_SL,lo + V_SL,hi I_SL,hi + VDD I_VPWR with per-copy sources (the VPWR source also "
    "feeds VPB); mean and max over the 256 points.",
    "Leakage: lower bound at level j, upper at j + 2, data line at M(theta_{j+1}), j = 0..13; DC current "
    "delivered by a source holding ML at VDD; the largest over j is compared.",
    "Match line: 16 copies of the extracted cell on one ML node with 50 fF to ground; all DL at 0, SL "
    "ports at 0, every Y held at VDD by a source (upper pull-downs off), every X held at 0 except the "
    "cell under test (copy 0) whose X is held at V_sw(R) in the sense transient. Precharge: ML driven by "
    "a source ramping 0 -> VDD in 10 ns with all X at 0 (transient step and maximum step 10 ps, stop "
    "10 ns); Q = integral of the delivered current; C_row = Q / VDD, C_cell = (C_row - 50 fF) / 16. "
    "Sense: ML starts at VDD (.ic, operating point with ML held), time for ML to fall to VDD / 2, "
    "linearly interpolated; coarse pass over 20 us in 4000 steps (step = maximum step), then a fine "
    "pass over 1.5 x the coarse result in 4000 steps.",
    "Tolerance 'within 3 % (or 0.5 ns)' is read as |own - stored| <= max(0.03 |stored|, 0.5 ns).",
]


# ----------------------------------------------------------------------------- ngspice access

def ngspice_busy() -> bool:
    return subprocess.run(["pgrep", "-x", "ngspice"], capture_output=True).returncode == 0


def wait_free(poll_s: float, log) -> float:
    t0 = time.time()
    announced = False
    while True:
        if not ngspice_busy():
            time.sleep(2.0)
            if not ngspice_busy():
                return time.time() - t0
        if not announced:
            log("  waiting for another ngspice process to finish ...")
            announced = True
        time.sleep(poll_s)


class Sim:
    def __init__(self, poll_s: float, log):
        self.poll_s = poll_s
        self.log = log
        self.n_runs = 0
        self.t_sim = 0.0
        self.t_wait = 0.0

    def run(self, netlist: str, tag: str) -> Dict[str, np.ndarray]:
        self.t_wait += wait_free(self.poll_s, self.log)
        t0 = time.time()
        vec = spice_iv.run_netlist(netlist, timeout=4 * 3600)
        dt = time.time() - t0
        self.t_sim += dt
        self.n_runs += 1
        self.log(f"  ngspice {tag}: {dt:.1f} s")
        return vec


# ----------------------------------------------------------------------------- netlist pieces

OPTIONS = ".options reltol=1e-6 vntol=1e-9 abstol=1e-15"


def header(title: str, corner: str, temp: float, sub: Path) -> List[str]:
    lib = ROOT / "third_party" / "sky130_fd_pr_subset_skew" / f"sky130_subset_{corner}.lib.spice"
    if not lib.exists():
        raise FileNotFoundError(lib)
    return [f"* {title}", f'.include "{lib}"', f'.include "{sub.resolve()}"', f".temp {float(temp):.6g}"]


def inst(name: str, cell: str, dl: str, ml: str, pw: str, x: str, y: str, z: str, sl: str, sh: str) -> str:
    # ports: DL ML VGND VPWR VPB VNB X Y Z SLLO SLHI
    return f"x{name} {dl} {ml} 0 {pw} {pw} 0 {x} {y} {z} {sl} {sh} cell_{cell}"


def pcm(n: int, sl: str, sh: str, x: str, y: str, g_lo: float, g_up: float, c_el: float) -> List[str]:
    return [f"rlo{n} {sl} {x} {1.0 / g_lo:.12g}", f"cel_lo{n} {x} 0 {c_el:.6g}",
            f"rup{n} {sh} {y} {1.0 / g_up:.12g}", f"cel_up{n} {y} 0 {c_el:.6g}"]


# ----------------------------------------------------------------------------- characterization

def divider_curves(sim: Sim, cell: str, sub: Path, corner: str, temp: float, vdd: float,
                   vsw: float, vy: float) -> Tuple[IVCurve, IVCurve]:
    lines = header(f"divider curves {cell} {corner} {temp} {vdd}", corner, temp, sub)
    lines += [f"vvdd vdd 0 {vdd:.9g}", f"vml ml 0 {vdd:.9g}", f"vhx nx 0 {vsw:.12g}",
              f"vhy ny 0 {vy:.12g}", "vdl ndl 0 0", "vsl nsl 0 0", "vsh nsh 0 0",
              inst("c", cell, "ndl", "ml", "vdd", "nx", "ny", "nz", "nsl", "nsh"),
              OPTIONS, f".dc vdl 0 {vdd:.9g} {DIV_STEP:.6g}", ".end"]
    vec = sim.run("\n".join(lines) + "\n", f"divider curves {cell} {corner} {temp:g}C")
    vdl = vec["v(ndl)"]
    i_lo = -vec["i(vhx)"]
    i_up = -vec["i(vhy)"]
    return IVCurve.from_arrays(vdl, i_lo, I_FLOOR), IVCurve.from_arrays(vdl, i_up, I_FLOOR)


# ----------------------------------------------------------------------------- per-job setting

class JobSetting:
    """Programmed conductances, supplies and input map of one (cell, condition, a)."""

    def __init__(self, cfg: dict, key: str, a: float, ch_p: dict, ch_r: dict,
                 cur_p: Tuple[IVCurve, IVCurve], cur_r: Tuple[IVCurve, IVCurve]):
        f = key.split("|")
        self.node = f[1]
        self.D = float(f[2])
        if self.node not in ("dac_remap", "supply"):
            raise ValueError(f"unknown node {self.node}")
        self.a = a
        self.L = int(cfg["levels"])
        self.theta = np.arange(self.L) / (self.L - 1)
        self.g_lo_s = cfg["pcm"]["g_lo_us"] * 1e-6
        self.g_hi_s = cfg["pcm"]["g_hi_us"] * 1e-6
        lo_p, up_p = cur_p
        lo_r, _ = cur_r
        self.lo_r = lo_r
        # programming at P (nominal threshold verify)
        self.g_lo_prog = self.G(self.theta)
        m_p = lo_p.v_at(self.G(self.theta) * self.D)
        self.g_up_prog = up_p.i_at(m_p) / self.D
        if not (np.all(np.isfinite(m_p)) and np.all(np.isfinite(self.g_up_prog))):
            raise RuntimeError("programming map outside the swept range")
        # read at R
        self.vsw_r, self.vy_r = ch_r["vsw"], ch_r["vy"]
        if self.node == "dac_remap":
            self.v_sl_lo = self.vsw_r + self.D
            self.v_sl_hi = self.vy_r + self.D
        else:
            self.v_sl_lo = self.vsw_r + self.D / a
            self.v_sl_hi = self.vy_r + self.D / a

    def G(self, x):
        return self.g_lo_s + np.asarray(x, dtype=float) * (self.g_hi_s - self.g_lo_s)

    def M(self, x) -> np.ndarray:
        cur = self.G(x) * self.D * (self.a if self.node == "dac_remap" else 1.0)
        v = self.lo_r.v_at(cur)
        if not np.all(np.isfinite(v)):
            raise RuntimeError("input map outside the swept range")
        return v


def dc_job(sim: Sim, cfg: dict, cell: str, sub: Path, cond: dict, vdd: float, s: JobSetting, tag: str) -> dict:
    """One .op netlist: band points (16 x 3), static-power grid (16 x 16), leakage (14)."""
    L = s.L
    tol_x = cfg["settle"]["tolerance_lsb"] / (L - 1)
    c_el = cfg["pcm"]["c_electrode_f"]
    lines = header(f"dc {tag}", cond["corner"], cond["t_r"], sub)
    lines += [f"vvdd vdd 0 {vdd:.9g}", f"vsl sl 0 {s.v_sl_lo:.12g}", f"vsh sh 0 {s.v_sl_hi:.12g}",
              f"vml ml 0 {vdd:.9g}"]
    a = s.a
    n = 0
    band_idx = {}
    for j in range(L):
        for k, dx in enumerate((-tol_x, 0.0, tol_x)):
            vdl = float(s.M(s.theta[j] + dx))
            lines += [f"vdl{n} dl{n} 0 {vdl:.12g}",
                      inst(str(n), cell, f"dl{n}", "ml", "vdd", f"nx{n}", f"ny{n}", f"nz{n}", "sl", "sh")]
            lines += pcm(n, "sl", "sh", f"nx{n}", f"ny{n}", a * s.g_lo_prog[j], a * s.g_up_prog[j], c_el)
            band_idx[(j, k)] = n
            n += 1
    stat_idx = {}
    m_levels = s.M(s.theta)
    for j in range(L):
        for i in range(L):
            lines += [f"vdl{n} dl{n} 0 {m_levels[i]:.12g}", f"vp{n} pw{n} 0 {vdd:.9g}",
                      f"vsl{n} sl{n} 0 {s.v_sl_lo:.12g}", f"vsh{n} sh{n} 0 {s.v_sl_hi:.12g}",
                      inst(str(n), cell, f"dl{n}", "ml", f"pw{n}", f"nx{n}", f"ny{n}", f"nz{n}", f"sl{n}", f"sh{n}")]
            lines += pcm(n, f"sl{n}", f"sh{n}", f"nx{n}", f"ny{n}", a * s.g_lo_prog[j], a * s.g_up_prog[j], c_el)
            stat_idx[(j, i)] = n
            n += 1
    leak_idx = {}
    for j in range(L - 2):
        lines += [f"vdl{n} dl{n} 0 {m_levels[j + 1]:.12g}", f"vml{n} ml{n} 0 {vdd:.9g}",
                  inst(str(n), cell, f"dl{n}", f"ml{n}", "vdd", f"nx{n}", f"ny{n}", f"nz{n}", "sl", "sh")]
        lines += pcm(n, "sl", "sh", f"nx{n}", f"ny{n}", a * s.g_lo_prog[j], a * s.g_up_prog[j + 2], c_el)
        leak_idx[j] = n
        n += 1
    lines += [OPTIONS, ".op", ".end"]
    vec = sim.run("\n".join(lines) + "\n", f"DC {tag} ({n} copies)")
    v = lambda name: float(vec[name][0])  # noqa: E731

    band = {}
    r2_lo = []
    r2_up = []
    for j in range(L):
        bx = [v(f"v(nx{band_idx[(j, k)]})") for k in range(3)]
        bz = [v(f"v(nz{band_idx[(j, k)]})") for k in range(3)]
        band[j] = {"x": (min(bx[0], bx[2]), max(bx[0], bx[2]), bx[1]),
                   "z": (min(bz[0], bz[2]), max(bz[0], bz[2]), bz[1])}
        # deviation of the lower node at theta from V_sw(R), in LSB of the node (slope from the band)
        slope_x = abs(bx[2] - bx[0]) / (2 * cfg["settle"]["tolerance_lsb"])
        r2_lo.append((bx[1] - s.vsw_r) / slope_x if slope_x > 0 else float("nan"))
        slope_z = abs(bz[2] - bz[0]) / (2 * cfg["settle"]["tolerance_lsb"])
        r2_up.append(bz[1])
    p = np.zeros((L, L))
    for (j, i), m in stat_idx.items():
        p[j, i] = (s.v_sl_lo * -v(f"i(vsl{m})") + s.v_sl_hi * -v(f"i(vsh{m})") + vdd * -v(f"i(vp{m})"))
    leak = [-v(f"i(vml{leak_idx[j]})") for j in range(L - 2)]
    return {"band": band, "r2_lo_lsb": r2_lo, "z_at_theta_v": r2_up,
            "p_static_mean_w": float(p.mean()), "p_static_max_w": float(p.max()),
            "leak": leak, "leak_max_a": float(max(leak))}


def settle_time(t: np.ndarray, v: np.ndarray, lo: float, hi: float, t_edge: float) -> float:
    out = ((v < lo) | (v > hi)) & (t >= t_edge)
    idx = np.where(out)[0]
    if idx.size == 0:
        return 0.0
    k = int(idx[-1])
    if k >= len(t) - 1:
        return float("nan")
    b = hi if v[k] > hi else lo
    dv = v[k + 1] - v[k]
    tc = t[k] if dv == 0 else t[k] + (b - v[k]) * (t[k + 1] - t[k]) / dv
    return max(float(tc) - t_edge, 0.0)


def tran_job(sim: Sim, cfg: dict, cell: str, sub: Path, cond: dict, vdd: float, s: JobSetting,
             band: dict, t_stop: float, t_max: float, tag: str) -> Dict[Tuple[int, float], dict]:
    st = cfg["settle"]
    c_el = cfg["pcm"]["c_electrode_f"]
    t_edge, t_rise = st["t_edge_s"], st["t_rise_s"]
    lines = header(f"settle {tag}", cond["corner"], cond["t_r"], sub)
    lines += [f"vvdd vdd 0 {vdd:.9g}", f"vsl sl 0 {s.v_sl_lo:.12g}", f"vsh sh 0 {s.v_sl_hi:.12g}",
              f"vml ml 0 {vdd:.9g}"]
    cases = []
    saves = []
    n = 0
    for j in range(s.L):
        for xp in st["x_prev"]:
            v0 = float(s.M(xp))
            v1 = float(s.M(s.theta[j]))
            lines += [f"vdl{n} dl{n} 0 pwl(0 {v0:.12g} {t_edge:.6g} {v0:.12g} {t_edge + t_rise:.6g} {v1:.12g})",
                      inst(str(n), cell, f"dl{n}", "ml", "vdd", f"nx{n}", f"ny{n}", f"nz{n}", "sl", "sh")]
            lines += pcm(n, "sl", "sh", f"nx{n}", f"ny{n}", s.a * s.g_lo_prog[j], s.a * s.g_up_prog[j], c_el)
            saves += [f"v(nx{n})", f"v(nz{n})"]
            cases.append((n, j, float(xp)))
            n += 1
    lines += [OPTIONS, ".save " + " ".join(saves),
              f".tran {st['t_step_s']:.6g} {t_stop:.6g} 0 {t_max:.6g}", ".end"]
    vec = sim.run("\n".join(lines) + "\n", f"settle {tag} stop {t_stop:.3g} s")
    t = vec["time"]
    out = {}
    for n, j, xp in cases:
        bx, bz = band[j]["x"], band[j]["z"]
        out[(j, xp)] = {"settle_lo_s": settle_time(t, vec[f"v(nx{n})"], bx[0], bx[1], t_edge),
                        "settle_up_s": settle_time(t, vec[f"v(nz{n})"], bz[0], bz[1], t_edge)}
    return out


def ml_job(sim: Sim, cfg: dict, cell: str, sub: Path, cond: dict, vdd: float, vsw_r: float, tag: str) -> dict:
    ml = cfg["ml"]
    nc = int(ml["n_cells"])
    c_sa = ml["c_sa_f"]

    def body(x0: float, ml_src: Optional[str]) -> List[str]:
        lines = header(f"ml {tag}", cond["corner"], cond["t_r"], sub)
        lines += [f"vvdd vdd 0 {vdd:.9g}", "vdl dl 0 0", "vsl sl 0 0", "vsh sh 0 0", f"csa ml 0 {c_sa:.6g}"]
        if ml_src:
            lines.append(ml_src)
        for n in range(nc):
            lines += [f"vhx{n} nx{n} 0 {x0 if n == 0 else 0.0:.12g}", f"vhy{n} ny{n} 0 {vdd:.9g}",
                      inst(str(n), cell, "dl", "ml", "vdd", f"nx{n}", f"ny{n}", f"nz{n}", "sl", "sh")]
        return lines

    # precharge charge
    t_r = 10e-9
    lines = body(0.0, f"vml ml 0 pwl(0 0 {t_r:.6g} {vdd:.9g})")
    lines += [OPTIONS, ".save v(ml) i(vml)", f".tran 1e-11 {t_r:.6g} 0 1e-11", ".end"]
    vec = sim.run("\n".join(lines) + "\n", f"ML precharge {tag}")
    t = vec["time"]
    q = float(np.trapezoid(-vec["i(vml)"], t))
    c_row = q / vdd
    c_cell = (c_row - c_sa) / nc

    def sense(window: float) -> float:
        step = window / 4000
        lines = body(vsw_r, None)
        lines += [OPTIONS, f".ic v(ml)={vdd:.9g}", ".save v(ml)", f".tran {step:.6g} {window:.6g} 0 {step:.6g}", ".end"]
        vec = sim.run("\n".join(lines) + "\n", f"ML sense {tag} window {window:.3g} s")
        t = vec["time"]
        v = vec["v(ml)"]
        vref = ml["v_ref_frac"] * vdd
        idx = np.where(v <= vref)[0]
        if idx.size == 0:
            return float("nan")
        k = int(idx[0])
        if k == 0:
            return 0.0
        return float(t[k - 1] + (vref - v[k - 1]) * (t[k] - t[k - 1]) / (v[k] - v[k - 1]))

    t_c = sense(ml["t_max_s"])
    t_s = sense(1.5 * t_c) if np.isfinite(t_c) else float("nan")
    return {"c_ml_row_f": c_row, "c_ml_cell_f": c_cell, "t_s_coarse_s": t_c, "t_s_s": t_s}


# ----------------------------------------------------------------------------- comparison

def finite(x) -> bool:
    return x is not None and isinstance(x, (int, float)) and math.isfinite(x)


def cmp_entry(job: str, quantity: str, stored, own, kind: str) -> dict:
    e = {"job": job, "quantity": quantity, "stored": stored, "own": own}
    if not (finite(stored) and finite(own)):
        e.update({"dev_abs": None, "dev_rel": None, "pass": False,
                  "note": "non-finite value (stored or own)"})
        return e
    d = own - stored
    rel = d / abs(stored) if stored != 0 else (0.0 if d == 0 else float("inf"))
    if kind == "settle":
        tol = max(TOL_SETTLE_REL * abs(stored), TOL_SETTLE_ABS)
        ok = abs(d) <= tol
        e["tol_abs"] = tol
    else:
        ok = abs(rel) <= TOL_REL
        e["tol_rel"] = TOL_REL
    e.update({"dev_abs": d, "dev_rel": rel if math.isfinite(rel) else None, "pass": bool(ok)})
    return e


def stored_rows(orig: dict, amend: Optional[dict]) -> Dict[Tuple[int, float], dict]:
    """Per case the value a reader would use: original unless not finite and an amendment exists."""
    out = {}
    am = {}
    if amend is not None:
        for r in amend["rows"]:
            am[(int(r["level"]), float(r["x_prev"]))] = r
    for r in orig["rows"]:
        c = (int(r["level"]), float(r["x_prev"]))
        row = {}
        for q in ("settle_lo_s", "settle_up_s"):
            val = r.get(q)
            src = "original"
            if not finite(val) and c in am:
                val = am[c].get(q)
                src = "amendment"
            row[q] = val
            row[q + "_source"] = src
        out[c] = row
    return out


# ----------------------------------------------------------------------------- main

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True, help="S5a run folder")
    ap.add_argument("--poll-s", type=float, default=10.0, help="poll interval while another ngspice runs")
    args = ap.parse_args()
    run = Path(args.run)
    if not run.is_absolute():
        run = (Path.cwd() / run).resolve()
    t_start = time.time()
    logf = open(run / "independent_check.log", "a")

    def log(msg: str):
        line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    cfg = json.loads((run / "config_used.json").read_text())
    pairs = json.loads((run / "pairs.json").read_text())
    extraction = json.loads((run / "extraction.json").read_text())
    charac = json.loads((run / "characterization.json").read_text())
    records = [json.loads(ln) for ln in (run / "results.jsonl").read_text().splitlines() if ln.strip()]

    pair = next(p for p in pairs if p["pair"] == PAIR)
    keys = [("U", pair["U"]), ("M", pair["M"])]
    cell_of = {c["key"]: c["cell"] for c in extraction["cells"]}
    conds_cfg = {c["name"]: c for c in cfg["conditions"]}
    conds_present = []
    for r in records:
        if r.get("cond") in conds_cfg and r["cond"] not in conds_present:
            conds_present.append(r["cond"])
    conds_present = [c["name"] for c in cfg["conditions"] if c["name"] in conds_present]
    dr = cfg["drift"]
    a_1y = (dr["t_life_s"] / dr["t0_s"]) ** (-dr["nu"])
    ends = [("a1", 1.0), ("a1y", a_1y)]
    log(f"R4a independent check, run {run.name}: pair {PAIR} (U {cell_of[pair['U']]}, M {cell_of[pair['M']]}), "
        f"conditions {conds_present}, a(1y) = {a_1y:.10f}")

    def char(key, corner, temp, vdd):
        for c in charac:
            if c["key"] == key and c["corner"] == corner and float(c["temp"]) == float(temp) \
                    and abs(float(c["vdd"]) - vdd) < 1e-9:
                return c
        raise KeyError(f"no characterization for {key} {corner} {temp} {vdd}")

    def find_rec(kind, cell, cond, a_name=None, amendment=False):
        hits = [r for r in records if r.get("kind") == kind and r.get("cell") == cell and r.get("cond") == cond
                and (a_name is None or r.get("a_name") == a_name) and bool(r.get("amendment")) == amendment]
        return hits[-1] if hits else None

    sim = Sim(args.poll_s, log)
    comparisons: List[dict] = []
    diagnostics: List[dict] = []
    amend_cfg_path = ROOT / "experiments" / "S5a_amendment_1.json"
    amend_cfg = json.loads(amend_cfg_path.read_text()) if amend_cfg_path.exists() else None

    for role, key in keys:
        cell = cell_of[key]
        sub = run / "pex" / cell / f"{cell}_sub.spice"
        for cname in conds_present:
            cond = conds_cfg[cname]
            vdd = float(cond["vdd"])
            ch_p = char(key, cond["corner"], cond["t_p"], vdd)
            ch_r = char(key, cond["corner"], cond["t_r"], vdd)
            cur_p = divider_curves(sim, cell, sub, cond["corner"], cond["t_p"], vdd, ch_p["vsw"], ch_p["vy"])
            if cond["t_r"] == cond["t_p"]:
                cur_r = cur_p
            else:
                cur_r = divider_curves(sim, cell, sub, cond["corner"], cond["t_r"], vdd, ch_r["vsw"], ch_r["vy"])

            # match-line job
            mrec = find_rec("ml", cell, cname)
            jobname = f"{cell} {cname} ml"
            if mrec is None:
                log(f"{jobname}: no stored record, skipped")
            else:
                own = ml_job(sim, cfg, cell, sub, cond, vdd, ch_r["vsw"], f"{cell} {cname}")
                for q in ("t_s_s", "c_ml_cell_f", "c_ml_row_f"):
                    comparisons.append(cmp_entry(jobname, q, mrec.get(q), own[q], "rel"))
                diagnostics.append({"job": jobname, "own_t_s_coarse_s": own["t_s_coarse_s"],
                                    "stored_t_s_coarse_s": mrec.get("t_s_coarse_s")})
                log(f"{jobname}: t_s {own['t_s_s']:.6g} (stored {mrec.get('t_s_s')}), "
                    f"C_cell {own['c_ml_cell_f']:.6g} (stored {mrec.get('c_ml_cell_f')})")

            for a_name, a in ends:
                rec = find_rec("cell", cell, cname, a_name)
                jobname = f"{cell} {cname} {a_name}"
                if rec is None:
                    log(f"{jobname}: no stored record, skipped")
                    continue
                amend = find_rec("cell", cell, cname, a_name, amendment=True)
                s = JobSetting(cfg, key, a, ch_p, ch_r, cur_p, cur_r)
                dc = dc_job(sim, cfg, cell, sub, cond, vdd, s, jobname)
                for q in ("p_static_mean_w", "p_static_max_w", "leak_max_a"):
                    comparisons.append(cmp_entry(jobname, q, rec.get(q), dc[q], "rel"))
                leak_dev = None
                if isinstance(rec.get("leak"), list) and len(rec["leak"]) == len(dc["leak"]):
                    leak_dev = float(max(abs(o - st_) / abs(st_) for o, st_ in zip(dc["leak"], rec["leak"])))

                st = cfg["settle"]
                runs = [(st["t_stop_s"], st["t_max_step_s"]), (st["t_stop_long_s"], st["t_max_step_s"])]
                if amend_cfg is not None:
                    runs.append((amend_cfg["t_stop_s"], amend_cfg["t_stop_s"] / 12000))
                settle = None
                used_stop = None
                for stage, (t_stop, t_max) in enumerate(runs):
                    res = tran_job(sim, cfg, cell, sub, cond, vdd, s, dc["band"], t_stop, t_max, jobname)
                    if stage < 2:  # first run, and the 6 us rerun replaces the whole job
                        settle = res
                    else:  # amendment 1: the 60 us run supplies only the cases still unsettled
                        for c, r in res.items():
                            for q in ("settle_lo_s", "settle_up_s"):
                                if not math.isfinite(settle[c][q]):
                                    settle[c][q] = r[q]
                    used_stop = t_stop
                    n_uns = sum(not math.isfinite(r[q]) for r in settle.values() for q in r)
                    if n_uns == 0:
                        break
                    log(f"{jobname}: {n_uns} unsettled cases at {t_stop:.3g} s")
                srows = stored_rows(rec, amend)
                for c in sorted(settle):
                    for q in ("settle_lo_s", "settle_up_s"):
                        e = cmp_entry(jobname, f"{q}[level={c[0]},x_prev={c[1]:g}]", srows[c][q], settle[c][q], "settle")
                        e["stored_source"] = srows[c][q + "_source"]
                        comparisons.append(e)
                for q, branch in (("settle_lo_s", "lo"), ("settle_up_s", "up")):
                    sv = [srows[c][q] for c in srows]
                    ov = [settle[c][q] for c in settle]
                    smax = max(sv) if all(finite(x) for x in sv) else float("nan")
                    omax = max(ov) if all(math.isfinite(x) for x in ov) else float("nan")
                    comparisons.append(cmp_entry(jobname, f"settle_max_{branch}_s", smax, omax, "settle"))
                diagnostics.append({
                    "job": jobname, "a": a, "node": s.node, "D": s.D,
                    "vsw_r": s.vsw_r, "vy_r": s.vy_r, "v_sl_lo": s.v_sl_lo, "v_sl_hi": s.v_sl_hi,
                    "stored_vsw_r": rec.get("vsw_r"), "stored_v_sl_lo": rec.get("v_sl_lo"),
                    "stored_v_sl_hi": rec.get("v_sl_hi"),
                    "own_r2_lo_lsb_max": float(np.nanmax(np.abs(dc["r2_lo_lsb"]))),
                    "stored_r2_lsb_max": rec.get("r2_lsb_max"),
                    "own_leak_all_j_max_rel_dev": leak_dev,
                    "own_t_stop_s": used_stop, "stored_t_stop_s": rec.get("t_stop"),
                    "amendment_record_used": amend is not None,
                })
                okj = all(e["pass"] for e in comparisons if e["job"] == jobname)
                log(f"{jobname}: P_mean {dc['p_static_mean_w']:.6g} (stored {rec.get('p_static_mean_w'):.6g}), "
                    f"leak {dc['leak_max_a']:.6g} (stored {rec.get('leak_max_a'):.6g}), "
                    f"settle max lo/up {max(r['settle_lo_s'] for r in settle.values()):.6g} / "
                    f"{max(r['settle_up_s'] for r in settle.values()):.6g} s; job {'PASS' if okj else 'FAIL'}")

    # summary per quantity
    def qclass(q: str) -> str:
        return q.split("[")[0]

    summary = {}
    for e in comparisons:
        # fraction of the tolerance used by this comparison
        if e["dev_abs"] is None:
            e["frac_of_tol"] = float("inf")
        elif "tol_abs" in e:
            e["frac_of_tol"] = abs(e["dev_abs"]) / e["tol_abs"]
        else:
            e["frac_of_tol"] = abs(e["dev_rel"]) / e["tol_rel"] if e["dev_rel"] is not None else float("inf")
        k = qclass(e["quantity"])
        s_ = summary.setdefault(k, {"n": 0, "n_fail": 0, "max_abs_dev": 0.0, "max_rel_dev": 0.0,
                                    "max_frac_of_tol": 0.0, "worst": None})
        s_["n"] += 1
        if not e["pass"]:
            s_["n_fail"] += 1
        if e["frac_of_tol"] >= s_["max_frac_of_tol"]:
            s_["max_frac_of_tol"] = e["frac_of_tol"]
            s_["worst"] = f"{e['job']} {e['quantity']}"
        if e["dev_abs"] is not None:
            s_["max_abs_dev"] = max(s_["max_abs_dev"], abs(e["dev_abs"]))
            if e["dev_rel"] is not None and e["stored"] != 0:
                s_["max_rel_dev"] = max(s_["max_rel_dev"], abs(e["dev_rel"]))
    for s_ in summary.values():
        s_["pass"] = s_["n_fail"] == 0
    passed = bool(comparisons) and all(e["pass"] for e in comparisons)

    out = {
        "check": "R4a",
        "experiment": "S5a",
        "run": str(run.relative_to(ROOT)) if str(run).startswith(str(ROOT)) else str(run),
        "pass": passed,
        "sample": {"pair": PAIR, "cells": {role: {"key": key, "cell": cell_of[key]} for role, key in keys},
                   "conditions": conds_present, "drift_ends": {n: a for n, a in ends}},
        "tolerances": {"settle": "|own - stored| <= max(3 % of stored, 0.5 ns)",
                       "p_static_mean_w / p_static_max_w / leak_max_a": "1 %",
                       "t_s_s / c_ml_cell_f / c_ml_row_f": "1 %"},
        "interpretation": INTERPRETATION,
        "summary": summary,
        "n_compared": len(comparisons),
        "n_failed": sum(not e["pass"] for e in comparisons),
        "comparisons": comparisons,
        "diagnostics": diagnostics,
        "ngspice": {"version": spice_iv.ngspice_version(), "runs": sim.n_runs, "sim_s": round(sim.t_sim, 1),
                    "wait_s": round(sim.t_wait, 1)},
        "elapsed_s": round(time.time() - t_start, 1),
        "date": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    (run / "independent_check.json").write_text(json.dumps(out, indent=1, allow_nan=True))

    print()
    print(f"R4a independent check of {run.name}: {'PASS' if passed else 'FAIL'} "
          f"({out['n_compared']} compared, {out['n_failed']} failed)")
    print(f"{'quantity':<18} {'n':>4} {'fail':>5} {'max |dev|':>12} {'max |rel|':>10} {'of tol':>8}  worst")
    for k, s_ in summary.items():
        print(f"{k:<18} {s_['n']:>4} {s_['n_fail']:>5} {s_['max_abs_dev']:>12.4g} {s_['max_rel_dev']:>10.3%} "
              f"{s_['max_frac_of_tol']:>8.3f}  {s_['worst']}")
    print(f"written {run / 'independent_check.json'}")
    logf.close()
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
