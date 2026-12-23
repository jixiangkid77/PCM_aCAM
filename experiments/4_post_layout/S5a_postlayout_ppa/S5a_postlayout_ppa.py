"""S5a: post-layout transient search delay, energy per search, match-line load and leakage weight of the final cells.

Every final cell of the representative groups is extracted from its drawn layout (S5_pex.py: coupling and substrate
capacitances, source and drain areas) and simulated with ngspice at three conditions (programmed at 27 C at the
condition's corner and supply; read at tt 27 C 1.8 V, ss -40 C 1.62 V and ff 85 C 1.98 V) and at the two ends of the
drift range (a = 1 and a(1y)), with the cell's compensation node and references tracking the nominal devices at the
read point (as S4q). PCM: linear conductance with 0.5 fF of electrode capacitance at its divider node (E6).

    python experiments/S5a_postlayout_ppa.py init [--smoke]
    python experiments/S5a_postlayout_ppa.py run --run results/S5a_<stamp> [--workers 2]
    python experiments/S5a_postlayout_ppa.py decide --run results/S5a_<stamp>

Plan: experiments/S5a_config.json; written description: experiments/S5a_protocol.md.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S5_pex as PEX  # noqa: E402
from pcm_acam.branch_post import IVCurve, switching_voltage  # noqa: E402
from pcm_acam.inverter import input_at_output, transfer  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import SPICEINIT, iv_sweep, ngspice_version, run_netlist  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S5a_config.json"
PROTOCOL = ROOT / "experiments" / "S5a_protocol.md"
CODE = Path(__file__).resolve()


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text())


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, PROTOCOL, CODE, ROOT / "experiments" / "S5_pex.py", ROOT / cfg["tech"]]
    files += [ROOT / cfg["models"]["dir"] / cfg["models"]["pattern"].format(corner=c) for c in ("tt", "ss", "ff")]
    for r in cfg["inputs"].values():
        for f in ("cells.json", "groups.json"):
            if (ROOT / r / f).exists():
                files.append(ROOT / r / f)
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def a_1y(cfg: dict) -> float:
    d = cfg["drift"]
    return float((d["t_life_s"] / d["t0_s"]) ** (-d["nu"]))


# ----------------------------------------------------------------------------------------------- cells and pairs
def cell_index(cfg: dict) -> Dict[str, dict]:
    out = {}
    for src in ("s4s_run", "s4x_run"):
        run = ROOT / cfg["inputs"][src]
        for c in json.loads((run / "cells.json").read_text())["cells"]:
            if c.get("clean"):
                out.setdefault(c["cell"], dict(c, mag=str((run / "cells" / c["name"] / f"{c['name']}.mag")
                                                        .relative_to(ROOT))))
    return out


def pairs(cfg: dict) -> List[dict]:
    """Distinct (U, M) pairs of the groups in cfg['pairs'], with the groups that use them."""
    out: Dict[tuple, dict] = {}
    for src, sets in cfg["pairs"].items():
        for g in json.loads((ROOT / cfg["inputs"][src] / "groups.json").read_text())["groups"]:
            if g["set"] not in sets:
                continue
            tg = g["group"].split("|")[-1]
            if tg not in cfg["targets"]:
                continue
            k = (g["U"], g["M"])
            e = out.setdefault(k, {"U": g["U"], "M": g["M"], "groups": []})
            e["groups"].append(f"{g['set']}:{g['group']}")
    return [dict(v, pair=f"p{i:02d}") for i, v in enumerate(sorted(out.values(), key=lambda e: (e["U"], e["M"])))]


def key_fields(ks: str) -> dict:
    fam, node, d, k, inv, w, l = ks.split("|")
    return {"family": fam, "node": node, "d": float(d), "k": float(k), "inv": inv}


# ----------------------------------------------------------------------------------------------- nominal curves
def lib_of(cfg: dict, corner: str) -> Path:
    return ROOT / cfg["models"]["dir"] / cfg["models"]["pattern"].format(corner=corner)


def _crossing(x: np.ndarray, y: np.ndarray, level: float) -> float:
    dy = y - level
    k = np.where((dy[:-1] * dy[1:] <= 0) & ((dy[:-1] != 0) | (dy[1:] != 0)))[0]
    if k.size == 0:
        raise ValueError("level not crossed in the sweep")
    i = int(k[0])
    return float(x[i] + (level - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))


def characterize(cfg: dict, cell: dict, corner: str, temp: float, vdd: float) -> dict:
    """Nominal switching points and divider curves of the extracted cell at (corner, temp, vdd), from the cell
    itself (fingers as drawn): V_sw = X at which the match-line current (Y at VDD) exceeds its value at X = 0 by
    100 nA W/L of the lower pull-down; V_sw,up likewise with Z swept (X, Y at 0); V_Y* = Y at which Z = V_sw,up
    (X at 0); divider curves: data line swept with X held at V_sw and Y at V_Y* (drain currents)."""
    sub = Path(cell["sub_path"])
    sz = cell["sizes"]
    top = max(1.8, vdd)
    lines = header(cfg, corner, temp, sub, f"S5a characterize {cell['name']}")
    lines += ["vu u 0 0", f"vp vp 0 {vdd:.9g}", "vdl dl 0 0", "vsl sl 0 0",
              f"vmla mla 0 {vdd:.9g}", "exa xa 0 u 0 1", f"vya ya 0 {vdd:.9g}",
              f"xia dl mla 0 vp vp 0 xa ya za sl sl {cell['sub']}",
              f"vmlb mlb 0 {vdd:.9g}", "ezb zb 0 u 0 1", "vxb xb 0 0", "vyb yb 0 0",
              f"xib dl mlb 0 vp vp 0 xb yb zb sl sl {cell['sub']}",
              f"vmlc mlc 0 {vdd:.9g}", "eyc yc 0 u 0 1", "vxc xc 0 0",
              f"xic dl mlc 0 vp vp 0 xc yc zc sl sl {cell['sub']}",
              cfg["settle"]["spice_options"], f".dc vu 0 {vdd:.9g} 0.0005", ".end"]
    v = run_spice("\n".join(lines) + "\n")
    u = v["v(v-sweep)"]
    ia, ib = -v["i(vmla)"], -v["i(vmlb)"]
    vsw = _crossing(u, ia - ia[0], 100e-9 * sz["pd_lo"]["w"] / sz["pd_lo"]["l"])
    vsw_up = _crossing(u, ib - ib[0], 100e-9 * sz["pd_up"]["w"] / sz["pd_up"]["l"])
    vy = _crossing(u, v["v(zc)"], vsw_up)
    lines = header(cfg, corner, temp, sub, f"S5a divider curves {cell['name']}")
    lines += ["vu dl 0 0", f"vp vp 0 {vdd:.9g}", f"vml ml 0 {vdd:.9g}", "vsl sl 0 0", f"vx x 0 {vsw:.12g}",
              f"vy y 0 {vy:.12g}", f"xc dl ml 0 vp vp 0 x y z sl sl {cell['sub']}",
              cfg["settle"]["spice_options"], f".dc vu 0 {top:.9g} 0.0005", ".end"]
    w = run_spice("\n".join(lines) + "\n")
    return {"vsw": vsw, "vy": vy, "vsw_up": vsw_up,
            "div_x": {"vg": w["v(v-sweep)"].tolist(), "i": (-w["i(vx)"]).tolist()},
            "div_y": {"vg": w["v(v-sweep)"].tolist(), "i": (-w["i(vy)"]).tolist()}}


def characterize_merged(cfg: dict, sizes: dict, corner: str, temp: float, vdd: float) -> dict:
    """Device-level characterization with each role as one merged device (the convention of the S4 models);
    reported against the cell-level values."""
    lib = lib_of(cfg, corner)
    pd = sizes["pd_lo"]
    i_sw = 100e-9 * pd["w"] / pd["l"]
    vg, cur = iv_sweep(lib, "nfet_01v8_lvt", pd["w"], pd["l"], [vdd], [None], 0.0, max(1.8, vdd), 0.0005, temp=temp)
    vsw = switching_voltage(vg, cur[0], i_sw)
    pu = sizes["pd_up"]
    vg2, cur2 = iv_sweep(lib, "nfet_01v8_lvt", pu["w"], pu["l"], [vdd], [None], 0.0, max(1.8, vdd), 0.0005,
                         temp=temp)
    vsw_up = switching_voltage(vg2, cur2[0], 100e-9 * pu["w"] / pu["l"])
    inv = {"n_dev": "nfet_01v8", "wn": sizes["inv_n"]["w"], "ln": sizes["inv_n"]["l"],
           "p_dev": "pfet_01v8", "wp": sizes["inv_p"]["w"], "lp": sizes["inv_p"]["l"]}
    y, z = transfer(lib, inv, [None], [None], vdd, {"vg_start": 0.0, "vg_stop": vdd, "vg_step": 0.0005}, temp=temp)
    vy = input_at_output(y, z[0], vsw_up)
    out = {"vsw": vsw, "vy": vy, "vsw_up": vsw_up}
    for role, vds in (("div_x", vsw), ("div_y", vy)):
        s = sizes[role]
        vg3, cur3 = iv_sweep(lib, "nfet_01v8", s["w"], s["l"], [vds], [None], 0.0, max(1.8, vdd), 0.0005, temp=temp)
        out[role] = {"vg": vg3.tolist(), "i": cur3[0].tolist()}
    return out


def curve(ch: dict, role: str) -> IVCurve:
    # currents of interest are G D >= 0.375 uA; the floor keeps the curve monotone where hot leakage is not
    return IVCurve.from_arrays(np.array(ch[role]["vg"]), np.array(ch[role]["i"]), i_floor=1e-9)


class Setting:
    """Programming at P (nominal verify), read at R with drift factor a at the cell's node."""

    def __init__(self, cfg: dict, node: str, d: float, ch_p: dict, ch_r: dict, a: float):
        self.g_lo_us, self.g_hi_us = cfg["pcm"]["g_lo_us"], cfg["pcm"]["g_hi_us"]
        self.levels = cfg["levels"]
        self.node, self.d, self.a = node, d, a
        self.cx_p, self.cy_p = curve(ch_p, "div_x"), curve(ch_p, "div_y")
        self.cx_r = curve(ch_r, "div_x")
        self.v_sl_lo = ch_r["vsw"] + (d if node == "dac_remap" else d / a)
        self.v_sl_hi = ch_r["vy"] + (d if node == "dac_remap" else d / a)
        self.map_f = a if node == "dac_remap" else 1.0
        self.vsw_r, self.vy_r = ch_r["vsw"], ch_r["vy"]

    def g(self, x):
        return (self.g_lo_us + np.asarray(x, dtype=float) * (self.g_hi_us - self.g_lo_us)) * 1e-6

    def v_dl(self, x) -> np.ndarray:
        return self.cx_r.v_at(self.map_f * self.g(x) * self.d)

    def g_prog(self, j: int):
        """(lower, upper) programmed conductances (S) of level j, nominal verify at P."""
        th = j / (self.levels - 1)
        g_lo = float(self.g(th))
        v0 = float(self.cx_p.v_at(np.array([self.g(th) * self.d]))[0])
        g_up = float(self.cy_p.i_at(np.array([v0]))[0]) / self.d
        return g_lo, g_up


# ----------------------------------------------------------------------------------------------- netlists
def header(cfg: dict, corner: str, temp: float, sub_path: Path, title: str) -> List[str]:
    return [f"* {title}", f'.include "{lib_of(cfg, corner).resolve()}"', f'.include "{sub_path.resolve()}"',
            f".temp {temp:.6g}"]


def copy_lines(i: int, sub: str, vdd: float, v_sl_lo: float, v_sl_hi: float, g_lo: float, g_hi: float, dl: str,
               c_pcm: float, ml: str = None, x_force: float = None, y_force: float = None) -> List[str]:
    """One cell copy with its own sources: vdl{i} (given as dl), vsllo{i}, vslhi{i}, vpw{i}, vml{i}."""
    ml_node = ml or f"ml{i}"
    lines = [f"vsllo{i} slo{i} 0 {v_sl_lo:.12g}", f"vslhi{i} shi{i} 0 {v_sl_hi:.12g}",
             f"vpw{i} vp{i} 0 {vdd:.9g}"]
    if ml is None:
        lines.append(f"vml{i} ml{i} 0 {vdd:.9g}")
    if g_lo > 0:
        lines += [f"rlo{i} slo{i} x{i} {1.0 / g_lo:.12g}", f"chlo{i} x{i} 0 {c_pcm:.6g}"]
    if g_hi > 0:
        lines += [f"rhi{i} shi{i} y{i} {1.0 / g_hi:.12g}", f"chhi{i} y{i} 0 {c_pcm:.6g}"]
    if x_force is not None:
        lines.append(f"vxf{i} x{i} 0 {x_force:.12g}")
    if y_force is not None:
        lines.append(f"vyf{i} y{i} 0 {y_force:.12g}")
    lines.append(f"xc{i} {dl} {ml_node} 0 vp{i} vp{i} 0 x{i} y{i} z{i} slo{i} shi{i} {sub}")
    return lines


def run_spice(net: str, keep: Path = None, timeout: int = 7200) -> Dict[str, np.ndarray]:
    return run_netlist(net, keep_dir=keep, timeout=timeout)


def run_meas(lines: List[str], timeout: int = 3600) -> str:
    with tempfile.TemporaryDirectory(prefix="pcm_acam_s5a_") as td:
        (Path(td) / ".spiceinit").write_text(SPICEINIT)
        (Path(td) / "net.sp").write_text("\n".join(lines) + "\n")
        res = subprocess.run(["ngspice", "-b", "net.sp"], cwd=td, capture_output=True, text=True, timeout=timeout)
    return res.stdout + res.stderr


def settle_time(t: np.ndarray, v: np.ndarray, lo: float, hi: float, t_edge: float) -> float:
    """As E6: time after the edge of the last exit from [lo, hi]; 0 if never outside after it; NaN if outside at
    the end."""
    after = t >= t_edge
    out = (v < lo) | (v > hi)
    if out[-1]:
        return float("nan")
    idx = np.where(out & after)[0]
    if idx.size == 0:
        return 0.0
    k = int(idx[-1])
    bound = lo if v[k] < lo else hi
    t_x = t[k] + (bound - v[k]) * (t[k + 1] - t[k]) / (v[k + 1] - v[k])
    return float(t_x - t_edge)


# ----------------------------------------------------------------------------------------------- one job
def job(arg: dict) -> dict:
    """One (cell, condition, drift): DC band and static power, leakage, transient settling."""
    cfg, cell, cond, a = arg["cfg"], arg["cell"], arg["cond"], arg["a"]
    t0 = time.time()
    sub = Path(arg["sub_path"])
    corner, tr, vdd = cond["corner"], cond["t_r"], cond["vdd"]
    st = Setting(cfg, cell["node"], cell["d"], arg["ch_p"], arg["ch_r"], a)
    L = cfg["levels"]
    lsb = 1.0 / (L - 1)
    tol = cfg["settle"]["tolerance_lsb"] * lsb
    c_pcm = cfg["pcm"]["c_electrode_f"]
    title = f"S5a {cell['name']} {cond['name']} a={a:.4f}"
    # --- DC: band (theta - tol, theta, theta + tol) per level, static power grid, leakage
    lines = header(cfg, corner, tr, sub, title + " dc")
    meta = []
    i = 0
    for j in range(L):
        g_lo, g_hi = st.g_prog(j)
        th = j * lsb
        for side, x in ((-1, th - tol), (0, th), (1, th + tol)):
            v = float(st.v_dl(np.array([x]))[0])
            lines.append(f"vdl{i} dl{i} 0 {v:.12g}")
            lines += copy_lines(i, cell["sub"], vdd, st.v_sl_lo, st.v_sl_hi, a * g_lo, a * g_hi, f"dl{i}", c_pcm)
            meta.append(("band", j, side, i))
            i += 1
    xs = np.arange(L) * lsb
    vx = st.v_dl(xs)
    for j in range(L):
        g_lo, g_hi = st.g_prog(j)
        for k in range(L):
            lines.append(f"vdl{i} dl{i} 0 {float(vx[k]):.12g}")
            lines += copy_lines(i, cell["sub"], vdd, st.v_sl_lo, st.v_sl_hi, a * g_lo, a * g_hi, f"dl{i}", c_pcm)
            meta.append(("power", j, k, i))
            i += 1
    for j in range(L - 2):
        g_lo, _ = st.g_prog(j)
        _, g_hi = st.g_prog(j + 2)
        v = float(st.v_dl(np.array([(j + 1) * lsb]))[0])
        lines.append(f"vdl{i} dl{i} 0 {v:.12g}")
        lines += copy_lines(i, cell["sub"], vdd, st.v_sl_lo, st.v_sl_hi, a * g_lo, a * g_hi, f"dl{i}", c_pcm)
        meta.append(("leak", j, 0, i))
        i += 1
    lines += [cfg["settle"]["spice_options"], ".op", ".end"]
    dc = run_spice("\n".join(lines) + "\n")
    band, power, leak = {}, [], []
    for kind, j, s, ii in meta:
        if kind == "band":
            band.setdefault(j, {})[s] = (float(dc[f"v(x{ii})"][0]), float(dc[f"v(z{ii})"][0]))
        elif kind == "power":
            p = (st.v_sl_lo * -float(dc[f"i(vsllo{ii})"][0]) + st.v_sl_hi * -float(dc[f"i(vslhi{ii})"][0])
                 + vdd * -float(dc[f"i(vpw{ii})"][0]))
            power.append(p)
        else:
            leak.append(-float(dc[f"i(vml{ii})"][0]))
    # lower-branch check (R2a): X at theta equals V_sw(R) within 0.001 LSB
    r2 = []
    for j in range(L):
        xm, x0, xp_ = band[j][-1][0], band[j][0][0], band[j][1][0]
        slope = abs(xp_ - xm) / (2 * cfg["settle"]["tolerance_lsb"])
        r2.append(abs(x0 - st.vsw_r) / slope if slope > 0 else float("inf"))
    r2_up = []
    for j in range(L):
        zm, z0, zp = band[j][-1][1], band[j][0][1], band[j][1][1]
        slope = abs(zp - zm) / (2 * cfg["settle"]["tolerance_lsb"])
        r2_up.append(abs(z0 - arg["ch_r"]["vsw_up"]) / slope if slope > 0 else float("inf"))
    # --- transient settling
    stc = cfg["settle"]
    t_e, t_r_, t_stop = stc["t_edge_s"], stc["t_rise_s"], arg["t_stop"]
    lines = header(cfg, corner, tr, sub, title + " tran")
    cases, saves = [], []
    i = 0
    for j in range(L):
        g_lo, g_hi = st.g_prog(j)
        th = j * lsb
        v1 = float(st.v_dl(np.array([th]))[0])
        for xp in stc["x_prev"]:
            v0 = float(st.v_dl(np.array([xp]))[0])
            lines.append(f"vdl{i} dl{i} 0 PWL(0 {v0:.12g} {t_e:.6g} {v0:.12g} {t_e + t_r_:.6g} {v1:.12g} "
                         f"{t_stop:.6g} {v1:.12g})")
            lines += copy_lines(i, cell["sub"], vdd, st.v_sl_lo, st.v_sl_hi, a * g_lo, a * g_hi, f"dl{i}", c_pcm)
            saves += [f"v(x{i})", f"v(z{i})", f"i(vdl{i})", f"i(vsllo{i})", f"i(vslhi{i})", f"i(vpw{i})"]
            cases.append((j, xp, i))
            i += 1
    lines += [".save " + " ".join(saves), stc["spice_options"],
              f".tran {stc['t_step_s']:.6g} {t_stop:.6g} 0 {arg.get('t_max_step', stc['t_max_step_s']):.6g}", ".end"]
    tv = run_spice("\n".join(lines) + "\n")
    t = tv["time"]
    rows = []
    for j, xp, ii in cases:
        rec = {"level": j, "x_prev": xp}
        for br, node, idx in (("lo", "x", 0), ("up", "z", 1)):
            vals = [band[j][s][idx] for s in (-1, 1)]
            lo_, hi_ = min(vals), max(vals)
            v = tv[f"v({node}{ii})"]
            rec[f"settle_{br}_s"] = settle_time(t, v, lo_, hi_, t_e)
            slope = abs(vals[1] - vals[0]) / (2 * stc["tolerance_lsb"])
            rec[f"final_dev_{br}_lsb"] = abs(float(v[-1]) - band[j][0][idx]) / slope if slope > 0 else float("inf")
        # DL energy: the driver supplies V_DD * charge while the data line rises (E6), nothing while it falls
        i_dl = -tv[f"i(vdl{ii})"]
        q = float(np.sum(0.5 * (i_dl[1:] + i_dl[:-1]) * np.diff(t)))
        rec["dl_charge_c"] = q
        rec["e_dl_j"] = vdd * max(q, 0.0)
        rows.append(rec)
    return {"cell": cell["name"], "key": cell["key"], "cond": cond["name"], "a": a, "a_name": arg["a_name"],
            "vsw_r": st.vsw_r, "vy_r": st.vy_r, "v_sl_lo": st.v_sl_lo, "v_sl_hi": st.v_sl_hi,
            "r2_lsb_max": float(max(r2)), "r2_up_lsb_max": float(max(r2_up)),
            "same_point": bool(cond["t_p"] == cond["t_r"] and a == 1.0), "p_static_mean_w": float(np.mean(power)),
            "p_static_max_w": float(np.max(power)), "leak_max_a": float(max(leak)), "leak": leak,
            "rows": rows, "t_stop": t_stop, "elapsed_s": round(time.time() - t0, 1)}


def ml_job(arg: dict) -> dict:
    """Match line of N cells of one design at one condition: precharge charge (lumped C_SA plus the N cells) and
    the sense time with the cell under test at V_sw(R) and every other pull-down off."""
    cfg, cell, cond = arg["cfg"], arg["cell"], arg["cond"]
    sub = Path(arg["sub_path"])
    n, m = cfg["ml"]["n_cells"], cfg["ml"]
    vdd, corner, tr = cond["vdd"], cond["corner"], cond["t_r"]
    vsw = arg["ch_r"]["vsw"]
    out = {"cell": cell["name"], "cond": cond["name"]}
    # precharge charge: ML ramped 0 -> VDD, every X at 0 and Y at VDD (both pull-downs off), DL at 0
    tr_s = 1e-8
    lines = header(cfg, corner, tr, sub, "S5a ML charge")
    lines += [f"vm ml 0 PWL(0 0 {tr_s:.6g} {vdd:.9g})", f"csa ml 0 {m['c_sa_f']:.6g}", "vdl dl 0 0"]
    for i in range(n):
        lines += copy_lines(i, cell["sub"], vdd, 0.0, 0.0, 0.0, 0.0, "dl", 0.0, ml="ml", x_force=0.0, y_force=vdd)
    lines += [f".tran {tr_s / 2000:.6g} {tr_s:.6g} 0 {tr_s / 2000:.6g}", ".end"]
    v = run_spice("\n".join(lines) + "\n")
    tt_, i_ = v["time"], -v["i(vm)"]
    q = float(np.sum(0.5 * (i_[1:] + i_[:-1]) * np.diff(tt_)))
    out["c_ml_row_f"] = q / vdd
    out["c_ml_cell_f"] = (q / vdd - m["c_sa_f"]) / n
    # sense time
    lines = header(cfg, corner, tr, sub, "S5a ML sense")
    lines += [f"csa ml 0 {m['c_sa_f']:.6g}", "vdl dl 0 0"]
    for i in range(n):
        lines += copy_lines(i, cell["sub"], vdd, 0.0, 0.0, 0.0, 0.0, "dl", 0.0, ml="ml",
                            x_force=(vsw if i == 0 else 0.0), y_force=vdd)
    lines += [f".ic v(ml)={vdd:.9g}", f".meas tran tc when v(ml)={m['v_ref_frac'] * vdd:.9g} fall=1"]

    def sense(t_stop):
        txt = run_meas(lines + [f".tran {t_stop / 4000:.6g} {t_stop:.6g} 0 {t_stop / 4000:.6g}",
                                ".options numdgt=10", ".end"])
        mt = re.search(r"^tc\s*=\s*([0-9.eE+-]+)", txt, re.M)
        return float(mt.group(1)) if mt else float("nan")
    # coarse pass over the full window, then a fine pass over 1.5 times the coarse sense time (step t_s / 2667)
    t_c = sense(m["t_max_s"])
    out["t_s_coarse_s"] = t_c
    out["t_s_s"] = sense(1.5 * t_c) if np.isfinite(t_c) else float("nan")
    return out


# ----------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    run = make_run_dir(ROOT / "results", "S5a", args.smoke)
    write_json(run / "run_info_init.json", {"experiment": "S5a", "smoke": args.smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": hashes(cfg), "environment": environment_info(),
                                            "ngspice": ngspice_version(), "magic": PEX.magic_version()})
    write_json(run / "config_used.json", cfg)
    print(run.relative_to(ROOT))
    return 0


def phase_run(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    smoke = run.name.endswith("_smoke")
    log = make_logger(run / "run.log")
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg), "workers": args.workers})
    idx = cell_index(cfg)
    prs = pairs(cfg)
    if smoke:
        prs = [p for p in prs if p["pair"] in cfg["smoke"]["pairs"]]
    conds = [c for c in cfg["conditions"] if not smoke or c["name"] in cfg["smoke"]["conditions"]]
    drifts = [("a1", 1.0), ("a1y", a_1y(cfg))]
    write_json(run / "pairs.json", prs, indent=1)
    keys = sorted({p[r] for p in prs for r in ("U", "M")})
    log(f"{len(prs)} pairs, {len(keys)} cells, {len(conds)} conditions")
    # extraction
    pex_dir = run / "pex"
    cells, r1 = {}, []
    tech = ROOT / cfg["tech"]
    for ks in keys:
        c = idx[ks]
        name = c["name"]
        p = PEX.extract(ROOT / c["mag"], tech, pex_dir / name)
        sub_name = f"cell_{name}"
        (pex_dir / name / f"{name}_sub.spice").write_text(PEX.subckt(p, sub_name))
        sz = PEX.device_sizes(p)
        drawn = c["drawn"]["devices"]
        want = {"div_x": drawn["D:X"], "div_y": drawn["D:Y"], "pd_lo": drawn["P:X"], "pd_up": drawn["P:Z"],
                "inv_n": drawn["N:Y"], "inv_p": drawn["PM:Y"]}
        dev = max(max(abs(sz[r]["w"] * 1000 - want[r]["w_drawn"]), abs(sz[r]["l"] * 1000 - want[r]["l_drawn"][0]),
                      1e9 * (sz[r]["fingers"] != want[r]["fingers"])) for r in want)
        r1.append({"cell": name, "key": ks, "max_dev_nm": dev, "sizes": sz,
                   "caps_f": {n: PEX.net_cap(p, n) for n in ("X", "Y", "Z", "ML", "DL")}})
        f = key_fields(ks)
        cells[ks] = {"name": name, "key": ks, "node": f["node"], "d": f["d"], "sub": sub_name, "sizes": sz,
                     "sub_path": str(pex_dir / name / f"{name}_sub.spice")}
        log(f"extracted {name} {ks}: size deviation {dev:.3g} nm")
    # R5a: wire resistance of the cells with the largest and the smallest layout area (reported)
    by_area = sorted(keys, key=lambda ks: idx[ks]["area_um2"])
    r5 = []
    for ks in dict.fromkeys([by_area[-1], by_area[0]]):
        c = idx[ks]
        rr = PEX.extract_r(ROOT / c["mag"], tech, pex_dir / c["name"] / "r")
        cmax = max(x["caps_f"].values() for x in r1 if x["key"] == ks)
        r5.append(dict(rr, cell=c["name"], key=ks, area_um2=c["area_um2"], c_max_f=max(cmax),
                       tau_bound_s=rr["r_max_ohm"] * max(cmax)))
        log(f"R5a {c['name']}: {rr['n_r']} wire resistances, largest {rr['r_max_ohm']:.1f} ohm")
    write_json(run / "extraction.json", {"cells": r1, "magic": PEX.magic_version(), "r5a": r5}, indent=1)
    # characterization (nominal) at P and R of every condition
    chars = {}
    for ks, c in cells.items():
        for cond in conds:
            for pt, temp in (("P", cond["t_p"]), ("R", cond["t_r"])):
                k_ = (ks, cond["corner"], temp, cond["vdd"])
                if k_ not in chars:
                    chars[k_] = characterize(cfg, c, cond["corner"], temp, cond["vdd"])
                    mg = characterize_merged(cfg, c["sizes"], cond["corner"], temp, cond["vdd"])
                    chars[k_]["merged"] = {q: mg[q] for q in ("vsw", "vy", "vsw_up")}
    log(f"characterized {len(chars)} (cell, corner, temperature, VDD) points")
    write_json(run / "characterization.json",
               [{"key": k[0], "corner": k[1], "temp": k[2], "vdd": k[3], "vsw": v["vsw"], "vy": v["vy"],
                 "vsw_up": v["vsw_up"], "merged": v["merged"]} for k, v in chars.items()], indent=1)
    # jobs
    out_path = run / "results.jsonl"
    done = set()
    if out_path.exists():
        for line in out_path.read_text().splitlines():
            r = json.loads(line)
            done.add((r["kind"], r["cell"], r["cond"], r.get("a_name")))
    jobs, ml_jobs = [], []
    for ks, c in cells.items():
        for cond in conds:
            ch_p = chars[(ks, cond["corner"], cond["t_p"], cond["vdd"])]
            ch_r = chars[(ks, cond["corner"], cond["t_r"], cond["vdd"])]
            if ("ml", c["name"], cond["name"], None) not in done:
                ml_jobs.append({"cfg": cfg, "cell": c, "cond": cond, "ch_r": ch_r, "sub_path": c["sub_path"]})
            for an, a in drifts:
                if ("cell", c["name"], cond["name"], an) not in done:
                    jobs.append({"cfg": cfg, "cell": c, "cond": cond, "a": a, "a_name": an, "ch_p": ch_p,
                                 "ch_r": ch_r, "sub_path": c["sub_path"], "t_stop": cfg["settle"]["t_stop_s"]})
    log(f"{len(jobs)} cell jobs and {len(ml_jobs)} match-line jobs to run")
    if args.budget_min:
        # planned segment: match-line jobs first, then cell jobs, within budget x workers (estimated job times);
        # the next segment resumes from results.jsonl
        seg = cfg["segment"]
        cap = args.budget_min * 60 * args.workers
        n_ml = min(len(ml_jobs), int(cap // seg["ml_job_s_estimate"]))
        cap -= n_ml * seg["ml_job_s_estimate"]
        jobs = jobs[:max(0, int(cap // seg["job_s_estimate"]))] if n_ml == len(ml_jobs) else []
        ml_jobs = ml_jobs[:n_ml]
        log(f"segment of {args.budget_min} min: {len(ml_jobs)} match-line jobs, {len(jobs)} cell jobs")
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for r in ex.map(ml_job, ml_jobs):
            with open(out_path, "a") as f:
                f.write(json.dumps(dict(r, kind="ml")) + "\n")
            log(f"ML {r['cell']} {r['cond']} done")
        n_done = 0
        for r in ex.map(job, jobs):
            if any(not math.isfinite(x[f"settle_{b}_s"]) for x in r["rows"] for b in ("lo", "up")):
                log(f"{r['cell']} {r['cond']} {r['a_name']}: unsettled at {r['t_stop']:.3g} s; rerun with "
                    f"{cfg['settle']['t_stop_long_s']:.3g} s")
                jb = next(j for j in jobs if j["cell"]["name"] == r["cell"] and j["cond"]["name"] == r["cond"]
                          and j["a_name"] == r["a_name"])
                r = job(dict(jb, t_stop=cfg["settle"]["t_stop_long_s"]))
            with open(out_path, "a") as f:
                f.write(json.dumps(dict(r, kind="cell")) + "\n")
            n_done += 1
            log(f"{r['cell']} {r['cond']} {r['a_name']} done, {n_done}/{len(jobs)} ({r['elapsed_s']} s)")
    log(f"run: done ({time.time() - t0:.0f} s)")
    return 0


def phase_extend(args) -> int:
    """Amendment 1: jobs whose last record is unsettled are run again with the amendment's stop time and a maximum
    step of stop / 12000; the new record is appended (the last record of a job wins in decide)."""
    cfg = load_cfg()
    am = json.loads((ROOT / "experiments" / "S5a_amendment_1.json").read_text())
    run = ROOT / args.run
    log = make_logger(run / "run.log")
    write_json(run / f"run_info_extend_{now_jst().strftime('%H%M%S')}.json",
               {"start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg),
                "amendment_sha256": sha256_file(ROOT / "experiments" / "S5a_amendment_1.json")})
    res = [json.loads(x) for x in (run / "results.jsonl").read_text().splitlines()]
    last = {}
    for r in res:
        if r["kind"] == "cell":
            last[(r["key"], r["cond"], r["a_name"])] = r
    todo = [k for k, r in last.items() if any(not math.isfinite(x[f"settle_{b}_s"]) for x in r["rows"]
                                              for b in ("lo", "up"))]
    log(f"amendment 1: {len(todo)} unsettled jobs, stop {am['t_stop_s']:.3g} s")
    ext = {c["key"]: c for c in json.loads((run / "extraction.json").read_text())["cells"]}
    chars = {(c["key"], c["corner"], c["temp"], c["vdd"]): c for c in
             json.loads((run / "characterization.json").read_text())}
    for ks, cond_name, an in todo:
        cond = next(c for c in cfg["conditions"] if c["name"] == cond_name)
        e = ext[ks]
        f = key_fields(ks)
        sub_path = str(run / "pex" / e["cell"] / f"{e['cell']}_sub.spice")
        cell = {"name": e["cell"], "key": ks, "node": f["node"], "d": f["d"], "sub": f"cell_{e['cell']}",
                "sizes": e["sizes"], "sub_path": sub_path}
        ch_p = characterize(cfg, cell, cond["corner"], cond["t_p"], cond["vdd"])
        ch_r = characterize(cfg, cell, cond["corner"], cond["t_r"], cond["vdd"])
        for pt, ch in (("t_p", ch_p), ("t_r", ch_r)):
            stored = chars[(ks, cond["corner"], cond[pt], cond["vdd"])]
            assert abs(stored["vsw"] - ch["vsw"]) < 1e-9 and abs(stored["vy"] - ch["vy"]) < 1e-9, "characterization"
        a = 1.0 if an == "a1" else a_1y(cfg)
        r = job({"cfg": cfg, "cell": cell, "cond": cond, "a": a, "a_name": an, "ch_p": ch_p, "ch_r": ch_r,
                 "sub_path": sub_path, "t_stop": am["t_stop_s"], "t_max_step": am["t_stop_s"] / 12000})
        with open(run / "results.jsonl", "a") as fo:
            fo.write(json.dumps(dict(r, kind="cell", amendment=1)) + "\n")
        log(f"amendment 1: {r['cell']} {r['cond']} {r['a_name']} done ({r['elapsed_s']} s)")
    log("amendment 1: done")
    return 0


def phase_decide(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    write_json(run / "run_info_decide.json", {"start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg)})
    prs = json.loads((run / "pairs.json").read_text())
    ext = {c["key"]: c for c in json.loads((run / "extraction.json").read_text())["cells"]}
    res = [json.loads(x) for x in (run / "results.jsonl").read_text().splitlines()]
    cellr = {}
    for r in res:
        if r["kind"] == "cell":
            k = (r["key"], r["cond"], r["a_name"])
            if r.get("amendment") == 1 and k in cellr:
                # amendment 1: the extended record supplies only the cases unsettled in the earlier record
                old = cellr[k]
                rows = []
                for xo, xn in zip(old["rows"], r["rows"]):
                    x = dict(xo)
                    for b in ("lo", "up"):
                        if not math.isfinite(xo[f"settle_{b}_s"]):
                            x[f"settle_{b}_s"] = xn[f"settle_{b}_s"]
                            x[f"final_dev_{b}_lsb"] = xn[f"final_dev_{b}_lsb"]
                    rows.append(x)
                r = dict(old, rows=rows, t_stop_amended=r["t_stop"], amendment=1)
            cellr[k] = r      # otherwise the last record wins (reruns)
    mlr = {(r["cell"], r["cond"]): r for r in res if r["kind"] == "ml"}
    name_of = {k: v["cell"] for k, v in ext.items()}
    # checks
    r1 = {"pass": all(c["max_dev_nm"] <= cfg["checks"]["r1_tol_nm"] for c in ext.values()),
          "max_dev_nm": max(c["max_dev_nm"] for c in ext.values())}
    r2v = max(r["r2_lsb_max"] for r in cellr.values())
    r2u = [r["r2_up_lsb_max"] for r in cellr.values() if r["same_point"]]
    r2uv = max(r2u) if r2u else 0.0
    r2 = {"pass": r2v <= cfg["checks"]["r2_tol_lsb"] and r2uv <= cfg["checks"]["r2_tol_lsb"], "max_lsb": r2v,
          "upper_same_point_max_lsb": r2uv, "upper_same_point_jobs": len(r2u),
          "upper_other_max_lsb": max(r["r2_up_lsb_max"] for r in cellr.values())}
    unsettled = [f"{r['cell']} {r['cond']} {r['a_name']}" for r in cellr.values()
                 if any(not math.isfinite(x[f"settle_{b}_s"]) for x in r["rows"] for b in ("lo", "up"))]
    fdev = max(x["final_dev_lo_lsb"] for r in cellr.values() for x in r["rows"])
    r3 = {"pass": not unsettled and fdev <= cfg["checks"]["r3_tol_lsb"], "unsettled": unsettled,
          "final_dev_lo_max_lsb": fdev,
          "final_dev_up_max_lsb": max(x["final_dev_up_lsb"] for r in cellr.values() for x in r["rows"])}
    gate = r1["pass"] and r2["pass"] and r3["pass"]
    ext_all = json.loads((run / "extraction.json").read_text())
    settle_pos = [x[f"settle_{b}_s"] for r in cellr.values() for x in r["rows"] for b in ("lo", "up")
                  if x[f"settle_{b}_s"] > 0]
    r5a = {"cells": ext_all.get("r5a", []), "settle_min_positive_s": min(settle_pos),
           "tau_bound_over_settle_min": max(c["tau_bound_s"] for c in ext_all.get("r5a", [])) / min(settle_pos)
           if ext_all.get("r5a") else None,
           "pcm_r_min_ohm": 1.0 / (cfg["pcm"]["g_hi_us"] * 1e-6)}
    conds = [c["name"] for c in cfg["conditions"] if any(k[1] == c["name"] for k in cellr)]
    drifts = ["a1", "a1y"]
    per_cell = {}
    for (ks, cond, an), r in cellr.items():
        ml = mlr[(r["cell"], cond)]
        smax = max(max(x["settle_lo_s"], x["settle_up_s"]) for x in r["rows"])
        t_search = smax + ml["t_s_s"]
        e_static = r["p_static_mean_w"] * t_search
        e_dl = float(np.mean([x["e_dl_j"] for x in r["rows"]]))
        vdd = next(c["vdd"] for c in cfg["conditions"] if c["name"] == cond)
        e_ml = ml["c_ml_cell_f"] * vdd ** 2
        pd = ext[ks]["sizes"]["pd_lo"]
        w_leak = r["leak_max_a"] / (100e-9 * pd["w"] / pd["l"])
        per_cell[(ks, cond, an)] = {"settle_max_s": smax, "settle_lo_max_s": max(x["settle_lo_s"] for x in r["rows"]),
                                    "settle_up_max_s": max(x["settle_up_s"] for x in r["rows"]),
                                    "t_s_s": ml["t_s_s"], "t_search_s": t_search, "e_static_j": e_static,
                                    "e_dl_j": e_dl, "e_ml_j": e_ml, "e_search_j": e_static + e_dl + e_ml,
                                    "c_ml_cell_f": ml["c_ml_cell_f"], "leak_max_a": r["leak_max_a"],
                                    "leak_weight": w_leak}
    rows, n_settle, n_search, n_energy, n_cml, n_leak = [], 0, 0, 0, 0, 0
    for p in prs:
        worst = {}
        for q in ("settle_max_s", "t_search_s", "e_search_j", "c_ml_cell_f", "t_s_s", "leak_weight"):
            ratios = [per_cell[(p["M"], c, an)][q] / per_cell[(p["U"], c, an)][q] for c in conds for an in drifts]
            worst[q] = {"max": max(ratios), "min": min(ratios)}
        rows.append({"pair": p["pair"], "U": p["U"], "M": p["M"], "groups": p["groups"], "ratio_M_over_U": worst,
                     "U_cell": name_of[p["U"]], "M_cell": name_of[p["M"]]})
        n_settle += worst["settle_max_s"]["max"] <= 1.0
        n_search += worst["t_search_s"]["max"] <= 1.0
        n_energy += worst["e_search_j"]["max"] <= 1.0
        n_cml += worst["c_ml_cell_f"]["max"] <= 1.0
        n_leak += worst["leak_weight"]["max"] <= cfg["leak_margin"]
    N = len(prs)
    labels = {"Q1a": f"SETTLE_M_LE_U_{n_settle}/{N}", "Q2a": f"SEARCH_TIME_M_LE_U_{n_search}/{N}",
              "Q3a": f"ENERGY_M_LE_U_{n_energy}/{N}", "Q4a": f"ML_LOAD_M_LE_U_{n_cml}/{N}",
              "Q5a": f"LEAK_WEIGHT_M_WITHIN_{round(100 * (cfg['leak_margin'] - 1))}PCT_OF_U_{n_leak}/{N}"}
    dec = {"gate": {"R1a": r1, "R2a": r2, "R3a": r3}, "R5a_reported": r5a, "labels": labels if gate else {},
           "labels_if_gate_passed": labels, "pairs": rows,
           "per_cell": [dict(key=k[0], cell=name_of[k[0]], cond=k[1], a_name=k[2], **v) for k, v in per_cell.items()]}
    write_json(run / "decision.json", dec, indent=1)
    print(json.dumps({"gate": {k: v["pass"] for k, v in dec["gate"].items()}, "labels": labels}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    for name in ("run", "decide", "extend"):
        b = sub.add_parser(name)
        b.add_argument("--run", required=True)
        b.add_argument("--workers", type=int, default=2)
        b.add_argument("--budget-min", type=float, default=0.0)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide, "extend": phase_extend}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
