#!/usr/bin/env python3
"""S5d check R3d: independent re-simulation of the DC bound errors of a fixed sample.

Written from experiments/S5d_protocol.md and experiments/S5d_config.json (and the S5a plan for the
cell-level conventions) without reading the experiment code (S5d_mc.py, S5a_postlayout_ppa.py,
S5_pex.py).  Project code used: src/pcm_acam/spice_iv.run_netlist (ngspice batch run and binary
raw-file reader).  Netlists, the input map, the bound search and the comparison are written here.

Sample (R3d): instances 0-4, levels 0, 7 and 15, both branches, each cell at its own binding pair
(U: ff 27 -> 85 C at 1.62 V; M: sf 27 -> 85 C at 1.98 V).

Method, per cell at its own pair (P -> R):
  1. Nominal divider curve at R: nominal extracted cell, X held at V_sw,nom(R) and Y at V_Y*,nom(R)
     (char_r), data line swept 0..VDD; the drain current of the divider is the current delivered by
     the source holding X.  Its inverse at a G(x) D, G(x) = 2.5 uS + 20 uS x, is the nominal input
     map M(x) of R; it is used here only to place the sweep window (+-2 LSB around M(theta_j)).
  2. Read at R: per level one data-line node, swept linearly over its window (common sweep
     variable s in [0, 1] through a VCVS, NPTS points).  On each node: the mismatched extracted
     cell of every sampled instance (draws passed as m_<role>_<key>), PCM resistors 1 / (a G) from
     the SLLO supply node (V_sw,nom(R) + D) to X and from the SLHI supply node (V_Y*,nom(R) + D) to
     Y, G = the stored prog g_lo / g_up of the instance and level; and one nominal extracted cell
     with X held at V_sw,nom(R) and Y at V_Y*,nom(R), whose holding-source current is the nominal
     divider current at that same data-line voltage, so the inverse map is evaluated at the swept
     points themselves: x(V_DL) = (I_div(V_DL) / (a D) - 2.5 uS) / 20 uS.
  3. Lower bound: the data-line point where X equals the instance's V_sw,lo(R) (stored sw_r);
     upper bound: where Z equals the instance's V_sw,up(R).  Linear interpolation in s between the
     two bracketing points (data line linear, log of I_div linear).  Error = (x_b - j/15) * 15 LSB.
  4. Instance 0 is not part of the stored Monte Carlo bounds in the dev format; if a run stores it,
     it is compared, otherwise its values are reported.  In addition the stored nominal read at P
     (nominal_at_p, instance 0, a = 1, supplies V_sw,nom(P) + D and V_Y*,nom(P) + D, map of P,
     thresholds sw_p of instance 0) is re-simulated in the same way at the sampled levels and
     compared.

Draws: rng = numpy.random.default_rng(seed); d = rng.standard_normal((instances, 6, 4)), axis 1 in
role order (div_x, div_y, pd_lo, pd_up, inv_n, inv_p), axis 2 in key order (vth0, toxe, voff,
nfactor); instance 0 nominal (zeros), instance i >= 1 is d[i - 1].

One ngspice process at a time (OMP_NUM_THREADS=1, OMP_WAIT_POLICY=passive).

Usage: python experiments/S5d_independent/s5d_independent_check.py --run results/S5d_<stamp>
       [--seed 2026,12,8,5 (testing only)] [--keep DIR] [--force]
Writes <run>/independent_check.json.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.spice_iv import run_netlist, ngspice_version  # noqa: E402

CONFIG = ROOT / "experiments" / "S5d_config.json"
MODELS = ROOT / "third_party" / "sky130_fd_pr_subset_skew"
JST = dt.timezone(dt.timedelta(hours=9))

ROLES = ("div_x", "div_y", "pd_lo", "pd_up", "inv_n", "inv_p")
KEYS = ("vth0", "toxe", "voff", "nfactor")
G_LO, G_HI = 2.5e-6, 22.5e-6          # S
LEVELS = 16
LSB = 1.0 / (LEVELS - 1)
SAMPLE_INST = (0, 1, 2, 3, 4)
SAMPLE_LEVELS = (0, 7, 15)
TOL_LSB = 0.002
NPTS = 4001                            # sweep points per level window
WIN_LSB = 2.0
CURVE_STEP = 0.5e-3                    # V, nominal divider curve (window placement only)
SPICE_OPTIONS = ".options reltol=1e-6 vntol=1e-9 abstol=1e-15"
# own binding pair of each cell (config "pairs"): U at ff 27 -> 85 C, 1.62 V; M at sf 27 -> 85 C, 1.98 V
OWN_PAIR = {"U": ("ff27_v162", "ff85_v162"), "M": ("sf27_v198", "sf85_v198")}


def stamp() -> str:
    return dt.datetime.now(JST).strftime("%Y-%m-%d %H:%M")


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def parse_tag(tag: str) -> tuple[str, float, float]:
    m = re.fullmatch(r"([a-z]{2})(m?)(\d+)_v(\d+)", tag)
    if not m:
        raise ValueError(f"cannot parse condition tag {tag!r}")
    corner, neg, t, v = m.groups()
    temp = -float(t) if neg else float(t)
    return corner, temp, int(v) / 100.0


def draws(seed, n: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    d = rng.standard_normal((n, len(ROLES), len(KEYS)))
    return np.concatenate([np.zeros((1, len(ROLES), len(KEYS))), d], axis=0)   # index = instance


def mm_params(dr: np.ndarray) -> str:
    return " ".join(f"m_{r}_{k}={float(dr[a, b]):.12g}"
                    for a, r in enumerate(ROLES) for b, k in enumerate(KEYS))


def header(title: str, corner: str, temp: float, vdd: float, sub_mm: Path, sub_plain: Path,
           v_sl_lo: float, v_sl_hi: float) -> list[str]:
    lib = (MODELS / f"sky130_subset_{corner}.lib.spice").resolve()
    if not lib.exists():
        raise FileNotFoundError(lib)
    return [f"* {title}",
            f'.include "{lib}"',
            f'.include "{Path(sub_mm).resolve()}"',
            f'.include "{Path(sub_plain).resolve()}"',
            f".temp {temp:.6g}",
            SPICE_OPTIONS,
            f"vvdd vdd 0 {vdd:.12g}",
            f"vml ml 0 {vdd:.12g}",                 # match line held precharged
            f"vsllo sllo 0 {v_sl_lo:.12g}",
            f"vslhi slhi 0 {v_sl_hi:.12g}"]


def cell_line(name: str, dl: str, x: str, y: str, z: str, sub: str, params: str = "") -> str:
    # ports: DL ML VGND VPWR VPB VNB X Y Z SLLO SLHI
    return f"{name} {dl} ml 0 vdd vdd 0 {x} {y} {z} sllo slhi {sub}" + (f" {params}" if params else "")


def nominal_curve(cell: dict, corner, temp, vdd, vsw, vy, v_sl_lo, v_sl_hi, keep, tag):
    """Nominal divider drain current versus data line, X held at vsw, Y at vy."""
    lines = header(f"nominal divider curve {cell['name']} {tag}", corner, temp, vdd,
                   cell["_mm"], cell["_plain"], v_sl_lo, v_sl_hi)
    lines += ["vdl dl 0 0",
              cell_line("xn", "dl", "xn", "yn", "zn", cell["subname_plain"]),
              f"vhx xn 0 {vsw:.12g}",
              f"vhy yn 0 {vy:.12g}",
              f".dc vdl 0 {vdd:.12g} {CURVE_STEP:.6g}", ".end"]
    vec = run_netlist("\n".join(lines) + "\n", keep_dir=None if keep is None else keep / f"curve_{cell['name']}_{tag}")
    return vec["v(dl)"], -vec["i(vhx)"]


def v_of_current(vdl: np.ndarray, cur: np.ndarray, target: float) -> float:
    """Data-line voltage at which the (increasing) divider current equals target; log interpolation."""
    ok = cur > 1e-12
    v, ln = vdl[ok], np.log(cur[ok])
    # last strictly increasing tail
    bad = np.where(np.diff(ln) <= 0)[0]
    s = 0 if bad.size == 0 else int(bad[-1]) + 1
    v, ln = v[s:], ln[s:]
    if not (ln[0] <= np.log(target) <= ln[-1]):
        return float("nan")
    return float(np.interp(np.log(target), ln, v))


def windows(vdl, cur, a, d, levels):
    """Per level the data-line window +-WIN_LSB around the nominal M(theta_j)."""
    out = {}
    for j in levels:
        th = j * LSB
        c = v_of_current(vdl, cur, a * (G_LO + th * (G_HI - G_LO)) * d)
        hi = v_of_current(vdl, cur, a * (G_LO + (th + WIN_LSB * LSB) * (G_HI - G_LO)) * d)
        g_low = G_LO + (th - WIN_LSB * LSB) * (G_HI - G_LO)
        lo = v_of_current(vdl, cur, a * g_low * d) if g_low > 0.2 * G_LO else float("nan")
        if not np.isfinite(lo):
            lo = c - (hi - c)
        if not np.isfinite(hi):
            hi = c + (c - lo)
        out[j] = {"m_theta": c, "lo": lo, "hi": hi}
    return out


def crossing(s: np.ndarray, y: np.ndarray, target: float):
    """Interpolated sweep position(s) where y crosses target; returns (s*, k, frac, n_crossings)."""
    f = y - target
    idx = np.where(np.sign(f[:-1]) * np.sign(f[1:]) < 0)[0]
    exact = np.where(f == 0)[0]
    if idx.size == 0 and exact.size == 0:
        return float("nan"), -1, float("nan"), 0
    if idx.size == 0:
        k = int(exact[0])
        return float(s[k]), k, 0.0, int(exact.size)
    k = int(idx[0])
    fr = f[k] / (f[k] - f[k + 1])
    return float(s[k] + fr * (s[k + 1] - s[k])), k, float(fr), int(idx.size + exact.size)


def read_bounds(cell, corner, temp, vdd, a, d, vsw_nom, vy_nom, insts, dr, g_lo, g_up,
                thr_lo, thr_up, levels, win, keep, tag):
    """Read with conductances a G; returns {(inst, level): {...}}."""
    v_sl_lo, v_sl_hi = vsw_nom + d, vy_nom + d
    lines = header(f"read {cell['name']} {tag}", corner, temp, vdd, cell["_mm"], cell["_plain"],
                   v_sl_lo, v_sl_hi)
    lines.append("vs s 0 0")
    for j in levels:
        lo, hi = win[j]["lo"], win[j]["hi"]
        lines += [f"vo{j} dl{j} m{j} {lo:.12g}",
                  f"e{j} m{j} 0 s 0 {hi - lo:.12g}",
                  cell_line(f"xm{j}", f"dl{j}", f"hx{j}", f"hy{j}", f"hz{j}", cell["subname_plain"]),
                  f"vhx{j} hx{j} 0 {vsw_nom:.12g}",
                  f"vhy{j} hy{j} 0 {vy_nom:.12g}"]
        for i in insts:
            lines += [cell_line(f"xc{j}_{i}", f"dl{j}", f"x{j}_{i}", f"y{j}_{i}", f"z{j}_{i}",
                                cell["subname"], "" if not np.any(dr[i]) else mm_params(dr[i])),
                      f"rlo{j}_{i} sllo x{j}_{i} {1.0 / (a * g_lo[i][j]):.12g}",
                      f"rhi{j}_{i} slhi y{j}_{i} {1.0 / (a * g_up[i][j]):.12g}"]
    lines += [f".dc vs 0 1 {1.0 / (NPTS - 1):.12g}", ".end"]
    vec = run_netlist("\n".join(lines) + "\n", keep_dir=None if keep is None else keep / f"read_{cell['name']}_{tag}")
    s = vec["v(s)"]
    if s.size != NPTS:
        raise RuntimeError(f"sweep has {s.size} points, expected {NPTS}")
    out = {}
    for j in levels:
        vdl = vec[f"v(dl{j})"]
        idiv = -vec[f"i(vhx{j})"]
        if np.any(idiv <= 0):
            raise RuntimeError(f"non-positive nominal divider current on dl{j}")
        lni = np.log(idiv)
        for i in insts:
            rec = {}
            for br, node, thr in (("lo", f"v(x{j}_{i})", thr_lo[i]), ("up", f"v(z{j}_{i})", thr_up[i])):
                y = vec[node]
                ss, k, fr, nc = crossing(s, y, thr)
                if k < 0:
                    rec[br] = {"err_lsb": None, "n_crossings": 0, "note": "bound outside the window"}
                    continue
                v_b = vdl[k] + fr * (vdl[k + 1] - vdl[k]) if fr > 0 else vdl[k]
                i_b = float(np.exp(lni[k] + fr * (lni[k + 1] - lni[k]))) if fr > 0 else float(idiv[k])
                x_b = (i_b / (a * d) - G_LO) / (G_HI - G_LO)
                rec[br] = {"err_lsb": (x_b - j * LSB) / LSB, "v_dl_bound": float(v_b), "x_bound": x_b,
                           "s": ss, "n_crossings": nc, "threshold_v": float(thr)}
            out[(i, j)] = rec
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True, help="S5d run folder")
    ap.add_argument("--seed", default=None,
                    help="comma-separated seed override, for testing on dev runs only (default: config seed)")
    ap.add_argument("--keep", default=None, help="keep the netlists and ngspice logs in this folder")
    ap.add_argument("--force", action="store_true", help="overwrite an existing independent_check.json")
    args = ap.parse_args()

    t0 = time.time()
    run = Path(args.run).resolve()
    out_path = run / "independent_check.json"
    if out_path.exists() and not args.force:
        print(f"{out_path} exists (use --force to overwrite)", file=sys.stderr)
        return 2
    keep = Path(args.keep).resolve() if args.keep else None
    cfg = json.loads(CONFIG.read_text())
    seed_cfg = list(cfg["seed"])
    seed = [int(v) for v in args.seed.split(",")] if args.seed else seed_cfg
    seed_override = args.seed is not None and seed != seed_cfg

    cells = {c["name"]: c for c in json.loads((run / "cells.json").read_text())}
    for c in cells.values():
        loc_mm = run / "pex" / c["name"] / f"{c['name']}_mm.spice"
        loc_pl = run / "pex" / c["name"] / f"{c['name']}_sub.spice"
        c["_mm"] = loc_mm if loc_mm.exists() else Path(c["sub_mm"])
        c["_plain"] = loc_pl if loc_pl.exists() else Path(c["sub_plain"])
    cases = [json.loads(ln) for ln in (run / "cases.jsonl").read_text().splitlines() if ln.strip()]

    comparisons, info, notes = [], [], []
    for cname, cell in cells.items():
        role = cell["key"].split("|")[0]
        own = OWN_PAIR[role]
        recs = [r for r in cases if r["cell"] == cname and tuple(r["pair"]) == own]
        if len(recs) != 1:
            raise RuntimeError(f"{cname}: expected one case at its own pair {own}, found {len(recs)}")
        rec = recs[0]
        n = int(rec["n"])
        if n != int(cfg["instances"]):
            notes.append(f"{cname}: case has {n} instances, config {cfg['instances']}")
        dr = draws(seed, n)
        a, d = float(rec["a"]), float(cell["d"])
        tag_p, tag_r = rec["pair"]
        corner_r, temp_r, vdd_r = parse_tag(tag_r)
        corner_p, temp_p, vdd_p = parse_tag(tag_p)
        g_lo = rec["prog"]["g_lo"]
        g_up = rec["prog"]["g_up"]
        insts = [i for i in SAMPLE_INST if i <= n]
        cinfo = {"cell": cname, "key": cell["key"], "pair": rec["pair"], "a": a, "d": d, "n": n,
                 "subckt_mm": str(cell["_mm"]), "subckt_mm_sha256": sha256(cell["_mm"]),
                 "subckt_plain": str(cell["_plain"]), "subckt_plain_sha256": sha256(cell["_plain"])}

        # ---- read at R
        cr = rec["char_r"]
        tc = time.time()
        vdl, cur = nominal_curve(cell, corner_r, temp_r, vdd_r, cr["vsw"], cr["vy"],
                                 cr["vsw"] + d, cr["vy"] + d, keep, "R")
        win = windows(vdl, cur, a, d, SAMPLE_LEVELS)
        res = read_bounds(cell, corner_r, temp_r, vdd_r, a, d, cr["vsw"], cr["vy"], insts, dr, g_lo, g_up,
                          rec["sw_r"]["vsw_lo"], rec["sw_r"]["vsw_up"], SAMPLE_LEVELS, win, keep, "R")
        cinfo["R"] = {"corner": corner_r, "temp": temp_r, "vdd": vdd_r,
                      "v_sl_lo": cr["vsw"] + d, "v_sl_hi": cr["vy"] + d,
                      "windows": {str(j): w for j, w in win.items()}, "elapsed_s": round(time.time() - tc, 1)}
        stored = rec["bounds"]
        own_values = []
        for (i, j), r in sorted(res.items()):
            for br in ("lo", "up"):
                mine = r[br]["err_lsb"]
                st_list = stored.get(br, {}).get(str(i))
                st = None if st_list is None else st_list[j]
                entry = {"cell": cname, "pair": rec["pair"], "what": "read_R", "branch": br, "instance": i,
                         "level": j, "stored_lsb": st, "independent_lsb": mine,
                         "n_crossings": r[br]["n_crossings"]}
                if st_list is None:
                    entry["note"] = "instance not stored in bounds; independent value reported"
                    own_values.append(entry)
                    continue
                if st is None or mine is None:
                    entry["deviation_lsb"] = None
                    entry["pass"] = (st is None and mine is None)
                else:
                    entry["deviation_lsb"] = mine - st
                    entry["pass"] = abs(mine - st) <= TOL_LSB
                comparisons.append(entry)
        cinfo["not_stored"] = own_values

        # ---- nominal read at P (instance 0, a = 1): stored nominal_at_p
        nap = rec.get("nominal_at_p")
        if nap:
            cp = rec["char_p"]
            tc = time.time()
            vdl_p, cur_p = nominal_curve(cell, corner_p, temp_p, vdd_p, cp["vsw"], cp["vy"],
                                         cp["vsw"] + d, cp["vy"] + d, keep, "P")
            win_p = windows(vdl_p, cur_p, 1.0, d, range(LEVELS))
            res_p = read_bounds(cell, corner_p, temp_p, vdd_p, 1.0, d, cp["vsw"], cp["vy"], [0], dr, g_lo, g_up,
                                rec["sw_p"]["vsw_lo"], rec["sw_p"]["vsw_up"], SAMPLE_LEVELS, win_p, keep, "P")
            v_dl_theta = rec["prog"].get("v_dl_theta")
            cinfo["P"] = {"corner": corner_p, "temp": temp_p, "vdd": vdd_p,
                          "v_sl_lo": cp["vsw"] + d, "v_sl_hi": cp["vy"] + d,
                          "stored_prog_v_sl_lo": rec["prog"].get("v_sl_lo"),
                          "stored_prog_v_sl_hi": rec["prog"].get("v_sl_hi"),
                          "m_theta_independent": [win_p[j]["m_theta"] for j in range(LEVELS)],
                          "m_theta_stored_prog_v_dl_theta": v_dl_theta,
                          "m_theta_max_abs_diff_v": (None if not v_dl_theta else float(np.max(np.abs(
                              np.array([win_p[j]["m_theta"] for j in range(LEVELS)]) - np.array(v_dl_theta))))),
                          "elapsed_s": round(time.time() - tc, 1)}
            for j in SAMPLE_LEVELS:
                for br in ("lo", "up"):
                    mine = res_p[(0, j)][br]["err_lsb"]
                    st = nap[br]["0"][j] if "0" in nap.get(br, {}) else None
                    entry = {"cell": cname, "pair": rec["pair"], "what": "nominal_at_p", "branch": br,
                             "instance": 0, "level": j, "stored_lsb": st, "independent_lsb": mine,
                             "n_crossings": res_p[(0, j)][br]["n_crossings"]}
                    if st is None or mine is None:
                        entry["deviation_lsb"] = None
                        entry["pass"] = False
                    else:
                        entry["deviation_lsb"] = mine - st
                        entry["pass"] = abs(mine - st) <= TOL_LSB
                    comparisons.append(entry)
        info.append(cinfo)
        print(f"[{stamp()}] {cname} {tag_p}>{tag_r} done", flush=True)

    devs = [abs(c["deviation_lsb"]) for c in comparisons if c["deviation_lsb"] is not None]
    largest = max(comparisons, key=lambda c: -1 if c["deviation_lsb"] is None else abs(c["deviation_lsb"]))
    per_group = {}
    for c in comparisons:
        k = f"{c['cell']}|{c['what']}|{c['branch']}"
        g = per_group.setdefault(k, {"n": 0, "max_abs_dev_lsb": 0.0, "pass": True})
        g["n"] += 1
        g["pass"] &= bool(c["pass"])
        if c["deviation_lsb"] is not None:
            g["max_abs_dev_lsb"] = max(g["max_abs_dev_lsb"], abs(c["deviation_lsb"]))
    n_read = sum(1 for c in comparisons if c["what"] == "read_R")
    passed = bool(comparisons) and n_read > 0 and all(c["pass"] for c in comparisons)
    out = {
        "check": "R3d",
        "pass": passed,
        "test_only_seed_override": seed_override,
        "tolerance_lsb": TOL_LSB,
        "largest_abs_deviation_lsb": max(devs) if devs else None,
        "largest_deviation_at": {k: largest[k] for k in ("cell", "what", "branch", "instance", "level",
                                                          "stored_lsb", "independent_lsb", "deviation_lsb")},
        "n_compared": len(comparisons),
        "n_compared_read_R": n_read,
        "n_failed": sum(1 for c in comparisons if not c["pass"]),
        "per_cell_branch": per_group,
        "comparisons": comparisons,
        "cells": info,
        "notes": notes,
        "settings": {"seed": seed, "config_seed": seed_cfg, "instances_sampled": list(SAMPLE_INST),
                     "levels_sampled": list(SAMPLE_LEVELS), "sweep_points": NPTS, "window_lsb": WIN_LSB,
                     "curve_step_v": CURVE_STEP, "spice_options": SPICE_OPTIONS,
                     "g_lo_s": G_LO, "g_hi_s": G_HI, "own_pairs": OWN_PAIR},
        "run": str(run),
        "inputs_sha256": {"cases.jsonl": sha256(run / "cases.jsonl"), "cells.json": sha256(run / "cells.json"),
                          "S5d_config.json": sha256(CONFIG), "script": sha256(Path(__file__))},
        "ngspice": ngspice_version(),
        "finished": stamp(),
        "elapsed_s": round(time.time() - t0, 1),
    }
    out_path.write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(f"R3d {'PASS' if passed else 'FAIL'}: {len(comparisons)} values, largest deviation "
          f"{out['largest_abs_deviation_lsb']:.3g} LSB -> {out_path}")
    for k, g in per_group.items():
        print(f"  {k}: n={g['n']} max |dev| = {g['max_abs_dev_lsb']:.3g} LSB {'ok' if g['pass'] else 'FAIL'}")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
