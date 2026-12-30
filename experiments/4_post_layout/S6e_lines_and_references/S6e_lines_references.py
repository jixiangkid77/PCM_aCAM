"""S6e: supply and ground lines of a row, and the tracking of the references (protocol: experiments/S6e_protocol.md).

    python experiments/S6e_lines_references.py init --selection results/<run> [--selection ...] [--smoke]
    python experiments/S6e_lines_references.py run --run results/S6e_<stamp> --budget-min 70       # repeat until complete
    python experiments/S6e_lines_references.py decide --run results/S6e_<stamp>
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing
import os
import sys
import time
from concurrent.futures import BrokenExecutor, FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S6_final_cells as FC  # noqa: E402
import S5d_mc as D5  # noqa: E402
import S4n_system_pvt as N  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.pcm_iv import replica_vt  # noqa: E402
from pcm_acam.spice_iv import run_netlist  # noqa: E402

A, ACFG = FC.A, FC.ACFG
CFG = json.loads((ROOT / "experiments" / "S6e_config.json").read_text())
FILES = ["experiments/S6e_config.json", "experiments/S6e_lines_references.py", "experiments/S6_final_cells.py",
         "experiments/S5d_mc.py", "experiments/S5a_postlayout_ppa.py", "experiments/S5_pex.py"]
L, LSB = 16, 1.0 / 15.0
LINES = ("sl_lo", "sl_hi", "gnd", "vdd")


# ----------------------------------------------------------------------------------------------- the nominal cell
class Refs:
    """Input map and branch supplies made from the nominal cell at a point (D5.Map); at the supply node the PCM voltage
    is D / a for the linear read and that of the replica loop for a nonlinear one."""

    def __init__(self, ch: dict, node: str, d: float, a: float, read):
        self.m = D5.Map(ch, node, d, a)
        if node == "supply" and read is not None:
            v = replica_vt(d, a, read[0])
            self.m.v_sl_lo, self.m.v_sl_hi = ch["vsw"] + v, ch["vy"] + v

    def v_dl(self, x) -> np.ndarray:
        return self.m.v_dl(x)


def pcm(name: str, a: str, b: str, g_us: float, d: float, read, g_prog: float) -> str:
    """PCM with conductance g at the voltage d: a resistor, or amp V0 sinh(V / V0) with V0 = V0,ref (g_prog / 12.5)^beta
    for the programmed conductance of the level (drift does not change V0; below the window that of its lowest level, as in
    S5j, S6b and S6c)."""
    if read is None:
        return f"r{name} {a} {b} {1e6 / g_us:.9g}"
    v0 = read[0] * (max(g_prog, 2.5) / 12.5) ** read[1]
    return f"b{name} {a} {b} I = {g_us * 1e-6 * d / math.sinh(d / v0):.9g} * sinh(v({a},{b}) / {v0:.9g})"


def levels_us(m) -> np.ndarray:
    return (m.g_lo + np.arange(L) * LSB * m.dg) * 1e6


def programmed(cell: dict, pt_p: dict, ch_p: dict, read) -> Tuple[np.ndarray, np.ndarray]:
    """Conductance at D (uS) of the nominal lower and upper bounds verified at P: the lower ones are the levels; the
    upper divider sees V_Y* instead of V_sw on the same data line."""
    m = D5.Map(ch_p, cell["node"], cell["d"], 1.0)
    g = levels_us(m)
    cy = FC.A.curve(ch_p, "div_y")
    return g, np.asarray(cy.i_at(m.v_dl(np.arange(L) * LSB)), float) / cell["d"] * 1e6


def sensitivities(cell: dict, pt: dict, ch: dict, ch_t: dict, a: float, read, g_lo, g_hi) -> dict:
    """Shift of both bounds at every level (LSB) for a drop of 1 mV on each line, and for references made at a
    temperature 1 K higher than that of the cell."""
    ref, ref_t = Refs(ch, cell["node"], cell["d"], a, read), Refs(ch_t, cell["node"], cell["d"], a, read)
    dv, th = CFG["steps"]["line_v"], np.arange(L) * LSB
    c_j = ref.v_dl(th)
    s_j = np.abs(ref.v_dl(th + CFG["sweep_lsb"] * LSB) - c_j)
    s_j = np.where(np.isfinite(s_j), s_j, np.nanmax(s_j[np.isfinite(s_j)]))
    cases = {"base": (0, 0, 0, 0, ref), "sl_lo": (-dv, 0, 0, 0, ref), "sl_hi": (0, -dv, 0, 0, ref), "gnd": (0, 0, dv, 0, ref),
             "vdd": (0, 0, 0, -dv, ref), "tracking": (0, 0, 0, 0, ref_t)}
    lines = D5.header(pt, Path(cell["sub_plain"]), f"S6e {cell['name']} {pt['tag']}") + ["vu u 0 0", f"vml ml 0 {pt['vdd']:.9g}"]
    n, meta = 0, []
    for k, (dl_, dh_, dg_, dp_, rf) in cases.items():
        lines += [f"vsl{k} sl{k} 0 {rf.m.v_sl_lo + dl_:.12g}", f"vsh{k} sh{k} 0 {rf.m.v_sl_hi + dh_:.12g}",
                  f"vg{k} g{k} 0 {dg_:.12g}", f"vp{k} p{k} 0 {pt['vdd'] + dp_:.12g}"]
        for j in range(L):
            lines += [f"bdl{n} dl{n} 0 v={{{c_j[j]:.12g} + {s_j[j]:.12g} * v(u)}}", pcm(f"lo{n}", f"sl{k}", f"x{n}", a * g_lo[j], cell["d"], read, g_lo[j]),
                      pcm(f"hi{n}", f"sh{k}", f"y{n}", a * g_hi[j], cell["d"], read, g_lo[j]),
                      f"xc{n} dl{n} ml g{k} p{k} p{k} g{k} x{n} y{n} z{n} sl{k} sh{k} {cell['subname_plain']}"]
            meta.append((k, j))
            n += 1
    lines += [ACFG["settle"]["spice_options"], f".dc vu -1 1 {2.0 / (CFG['sweep_points'] - 1):.9g}", ".end"]
    v = run_netlist("\n".join(lines) + "\n", timeout=1800)
    u, e = D5.scale_vec(v), {}
    for c, (k, j) in enumerate(meta):
        up = dv if k == "gnd" else 0.0                       # the pull-down's source rises with the ground of the cell
        for br, node, lev in (("lo", "x", ch["vsw"]), ("up", "z", ch["vsw_up"])):
            uc = D5.crossing(u, v[f"v({node}{c})"], lev + up)
            v_b = c_j[j] + s_j[j] * uc
            # the input at which the references put this data-line voltage: those of the case
            e[br, k, j] = float((cases[k][4].m.x_of(v_b) - th[j]) / LSB) if math.isfinite(uc) else None
    out = {"bound_lsb": {br: [e[br, "base", j] for j in range(L)] for br in ("lo", "up")}, "shift_lsb": {}}
    for k in cases:
        if k != "base":
            out["shift_lsb"][k] = {br: [None if e[br, k, j] is None or e[br, "base", j] is None else e[br, k, j] - e[br, "base", j]
                                        for j in range(L)] for br in ("lo", "up")}
    return out


def currents(cell: dict, pt: dict, ch: dict, a: float, read, g_lo, g_hi) -> dict:
    """Static currents (A) of the nominal cell into its lines on a grid of inputs, for every stored level of a branch
    and for an unconstrained one, the other branch unconstrained; match line at ground (no discharge current)."""
    ref = Refs(ch, cell["node"], cell["d"], a, read)
    x = np.linspace(0.0, 1.0, CFG["input_grid"])
    v = ref.v_dl(x)
    op = CFG["open_us"]
    combos = [(lv, None) for lv in range(L)] + [(None, lv) for lv in range(L)] + [(None, None)]
    lines = D5.header(pt, Path(cell["sub_plain"]), f"S6e {cell['name']} {pt['tag']} currents")
    lines += ["vml ml 0 0"]
    n, save = 0, []
    for lo, hi in combos:
        # programmed conductance of the level (sets V0) and present conductance
        pl, ph = op["lower"] if lo is None else g_lo[lo], op["upper"] if hi is None else g_lo[hi]
        gl, gh = pl if lo is None else a * pl, a * (ph if hi is None else g_hi[hi])
        for vi in v:
            lines += [f"vd{n} dl{n} 0 {vi:.12g}", f"va{n} sl{n} 0 {ref.m.v_sl_lo:.12g}", f"vb{n} sh{n} 0 {ref.m.v_sl_hi:.12g}",
                      f"vg{n} g{n} 0 0", f"vp{n} p{n} 0 {pt['vdd']:.9g}", pcm(f"lo{n}", f"sl{n}", f"x{n}", gl, cell["d"], read, pl),
                      pcm(f"hi{n}", f"sh{n}", f"y{n}", gh, cell["d"], read, ph),
                      f"xc{n} dl{n} ml g{n} p{n} p{n} g{n} x{n} y{n} z{n} sl{n} sh{n} {cell['subname_plain']}"]
            save += [f"i({s}{n})" for s in ("va", "vb", "vg", "vp")]
            n += 1
    lines += [ACFG["settle"]["spice_options"], ".save " + " ".join(save), "vdum dum 0 0", ".dc vdum 0 0 1", ".end"]
    r = run_netlist("\n".join(lines) + "\n", timeout=1800)
    i = np.array([[float(np.atleast_1d(r[f"i({s}{k})"])[0]) for s in ("va", "vb", "vg", "vp")] for k in range(n)])
    i = i.reshape(len(combos), x.size, 4)
    i[..., [0, 1, 3]] *= -1.0                                # out of the supplies; into the ground line
    return {"x": x.tolist(), "i_a": i.tolist()}


# ----------------------------------------------------------------------------------------------- rows
def ladder(i: np.ndarray, r: float, k: int) -> np.ndarray:
    """Voltage drop at every cell of a line with r ohm per cell, currents i (.. x cells), held at both ends of every
    span of k cells (at the row ends as well)."""
    n = i.shape[-1]
    out = np.zeros(i.shape)
    for s in range(0, n, k):
        m = min(k, n - s)
        # nodes 1..m at the cell centres, supports half a cell outside the first and the last
        p = np.arange(m) + 0.5
        green = np.minimum.outer(p, p) * (m - np.maximum.outer(p, p)) / m
        out[..., s:s + m] = i[..., s:s + m] @ green * r
    return out


def row_draws() -> List[dict]:
    """Rows of the forests with inputs of their test sets: levels of the constrained bounds (-1: none) and inputs."""
    rs, cfg4 = CFG["row_sample"], json.loads((ROOT / "experiments" / "E4_config.json").read_text())
    out = []
    for ds in rs["datasets"]:
        for sp in rs["splits"]:
            b = N.bundle(ds, sp, cfg4["bits"])
            rows, lev = b["rows"], np.round(b["theta"] * 15).astype(int)
            rng = np.random.default_rng([rs["seed"], list(cfg4["datasets"]).index(ds), sp])
            n_rows, f = rows.row_ncons.size, b["x"].shape[1]
            lv = np.full((n_rows, 2, f), -1)
            row = np.repeat(np.arange(n_rows), rows.row_ncons)
            lv[row, rows.cons_kind, rows.cons_feat] = lev
            pick = rng.permutation(n_rows)[:2 * rs["rows"]]
            half = pick.size // 2
            x = b["x"][rng.permutation(b["x"].shape[0])[:rs["inputs"]]]
            out.append({"dataset": ds, "split": sp, "row": lv[pick[:half]], "mirror": lv[pick[half:2 * half]], "x": x})
    return out


def cell_currents(cur: dict, lv: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Currents rows x inputs x cells x lines of rows with the levels lv (rows x branches x cells, -1: unconstrained):
    the unconstrained cell plus the change of every constrained branch."""
    tab, xg = np.asarray(cur["i_a"]), np.asarray(cur["x"])
    j = np.clip(np.searchsorted(xg, x) - 1, 0, xg.size - 2)
    t = ((x - xg[j]) / (xg[1] - xg[0]))[..., None]
    at = lambda c: tab[c, j] * (1 - t) + tab[c, j + 1] * t
    o = at(2 * L)
    i = np.broadcast_to(o, (lv.shape[0],) + o.shape).copy()
    for kd in (0, 1):
        for row, f in zip(*np.nonzero(lv[:, kd] >= 0)):
            i[row, :, f] += at(lv[row, kd, f] + kd * L)[:, f] - o[:, f]
    return i


def pitch_um(w_um: float) -> float:
    """Line length per cell: the cell width and its share of the tap columns."""
    tap = CFG["tap_rule_um"]
    return w_um + tap["column"] / math.floor((tap["pitch"] - tap["column"]) / w_um)


def r_cell(w_um: float, temp: float, metal: str = "typical") -> Dict[str, float]:
    """Resistance (ohm) of every line per cell at the temperature and the corner of the metal."""
    return {k: v[metal]["ohm_per_sq"] * (1.0 + v["tc_per_k"] * (temp - CFG["tref_c"])) * pitch_um(w_um) / v[metal]["width_um"]
            for k, v in CFG["lines"].items()}


def row_errors(res: Dict[str, dict], w_um: float, temp: float, top: int, draws: List[dict], metal: str) -> Dict[str, dict]:
    """Per drift time: rms and largest shift of the constrained bounds of the sampled rows for every strap distance, the
    part that depends on the input (the spread over the inputs at a fixed row and cell), and the rms change of a shift
    over the year. Bounds above the top level of the encoding are digital and left out."""
    r, out = r_cell(w_um, temp, metal), {}
    s = {q: {ln: {br: np.array([np.nan if v is None else v for v in res[q]["sens"]["shift_lsb"][ln][br]]) / CFG["steps"]["line_v"]
                  for br in ("lo", "up")} for ln in LINES} for q in res}
    for d in draws:
        n = d["x"].shape[1]
        i_own = {q: cell_currents(res[q]["currents"], d["row"], d["x"]) for q in res}
        i_mir = {q: cell_currents(res[q]["currents"], d["mirror"], d["x"]) for q in res}
        for q in res:
            e = out.setdefault(q, {}).setdefault(d["dataset"], {"cells": n, "row_current_ua": [], "spans": {}})
            e["row_current_ua"].append(float(i_own[q][..., 2].sum(axis=-1).mean() * 1e6))
        for k in CFG["straps_cells"]:
            if k > CFG["straps_cells"][0] and k // 2 >= n:
                continue
            sh = {}
            for q in res:
                a, b = i_own[q], i_mir[q]
                drop = {"sl_lo": ladder(a[..., 0], r["sl"], k), "sl_hi": ladder(a[..., 1], r["sl"], k),
                        "gnd": ladder(a[..., 2] + b[..., 2], r["gnd"], k), "vdd": ladder(a[..., 3] + b[..., 3], r["vdd"], k)}
                parts = []
                for kd, br in enumerate(("lo", "up")):
                    rr, ff = np.nonzero((d["row"][:, kd] >= 0) & (d["row"][:, kd] <= top))
                    lv = d["row"][rr, kd, ff]
                    parts.append(sum(s[q][ln][br][lv][:, None] * drop[ln][rr, :, ff] for ln in LINES))
                sh[q] = np.concatenate(parts)                  # bounds x inputs
                g = out[q][d["dataset"]]["spans"].setdefault(str(k), {"n": 0, "sq": 0.0, "sq_input": 0.0, "sq_year": 0.0,
                                                                       "largest": 0.0, "gnd_mv": 0.0})
                g["gnd_mv"] = max(g["gnd_mv"], float(drop["gnd"].max() * 1e3))
            ok = np.all([np.isfinite(v).all(axis=1) for v in sh.values()], axis=0)
            for q, v in sh.items():
                g, v = out[q][d["dataset"]]["spans"][str(k)], v[ok]
                g["n"] += int(v.size)
                g["sq"] += float(np.sum(v ** 2))
                g["sq_input"] += float(np.sum((v - v.mean(axis=1, keepdims=True)) ** 2))
                g["sq_year"] += float(np.sum((v - sh["t0"][ok]) ** 2))
                g["largest"] = max(g["largest"], float(np.abs(v).max(initial=0.0)))
    for per in out.values():
        for e in per.values():
            e["row_current_ua"] = float(np.mean(e["row_current_ua"]))
            for g in e["spans"].values():
                for c in ("sq", "sq_input", "sq_year"):
                    g[{"sq": "rms_lsb", "sq_input": "rms_input_lsb", "sq_year": "rms_year_lsb"}[c]] = math.sqrt(g.pop(c) / max(g["n"], 1))
    return out


# ----------------------------------------------------------------------------------------------- one case
def case_fn(a: dict) -> dict:
    run = Path(a["run"])
    plan = json.loads((run / "plan.json").read_text())
    case = plan["cases"][a["case"]]
    out = run / "cases" / f"{case['name']}.json"
    if out.exists():
        return {"name": case["name"], "elapsed_s": 0.0}
    t0 = time.time()
    cell = FC.with_paths(plan["cells"][case["ks"]], run / "pex")
    read = None if case["read"] is None else tuple(case["read"])
    pp, pr = (D5.parse_tag(t) for t in case["pair"])
    ch_p, ch_r = (A.characterize(ACFG, cell, p["corner"], p["temp"], p["vdd"]) for p in (pp, pr))
    ch_t = A.characterize(ACFG, cell, pr["corner"], pr["temp"] + CFG["steps"]["tracking_k"], pr["vdd"])
    g_lo, g_hi = programmed(cell, pp, ch_p, read)
    draws, res = row_draws(), {}
    for t in CFG["drift"]:
        af = 1.0 if t == "t0" else case["a_1y"]
        res[t] = {"a": af, "sens": sensitivities(cell, pr, ch_r, ch_t, af, read, g_lo, g_hi),
                  "currents": currents(cell, pr, ch_r, af, read, g_lo, g_hi)}
    rows = {m: row_errors(res, cell["w_um"], pr["temp"], case["top"], draws, m) for m in CFG["metals"]}
    for t in res:
        res[t]["rows"] = {m: rows[m][t] for m in rows}
    write_json(out.with_suffix(".tmp"), {"case": case, "g_lo_us": g_lo.tolist(), "g_hi_us": g_hi.tolist(), "drift": res,
                                         "elapsed_s": round(time.time() - t0, 1)}, indent=None)
    os.replace(out.with_suffix(".tmp"), out)
    return {"name": case["name"], "elapsed_s": round(time.time() - t0, 1)}


# ----------------------------------------------------------------------------------------------- checks of the model
def check_fn(a: dict) -> dict:
    """R1e: shifts at a larger drop against the linear law. R2e: the drops of a section of two mirrored rows solved as
    one circuit (cells, resistive lines, stored levels and inputs of a test sample) against those of row_errors."""
    run = Path(a["run"])
    plan = json.loads((run / "plan.json").read_text())
    case = plan["cases"][a["case"]]
    d = json.loads((run / "cases" / f"{case['name']}.json").read_text())
    cell, read = FC.with_paths(plan["cells"][case["ks"]], run / "pex"), None if case["read"] is None else tuple(case["read"])
    pr = D5.parse_tag(case["pair"][1])
    ch = A.characterize(ACFG, cell, pr["corner"], pr["temp"], pr["vdd"])
    ch_t = A.characterize(ACFG, cell, pr["corner"], pr["temp"] + CFG["steps"]["tracking_k"], pr["vdd"])
    g_lo, g_hi = np.array(d["g_lo_us"]), np.array(d["g_hi_us"])
    big, step = CFG["checks"]["large_drop_v"], CFG["steps"]["line_v"]
    dev, over, lost, sweep = 0.0, 0.0, 0, CFG["sweep_lsb"]
    CFG["steps"]["line_v"], CFG["sweep_lsb"] = big, CFG["checks"]["large_drop_sweep_lsb"]
    for q in d["drift"].values():
        s1 = sensitivities(cell, pr, ch, ch_t, q["a"], read, g_lo, g_hi)["shift_lsb"]
        for ln in LINES:
            for br in ("lo", "up"):
                x = np.array([np.nan if v is None else v for v in q["sens"]["shift_lsb"][ln][br]]) * big / step
                y = np.array([np.nan if v is None else v for v in s1[ln][br]])
                lost += int(np.sum(np.isnan(y) & ~np.isnan(x)))
                dev = max(dev, float(np.nanmax(np.abs(x - y))))
                over = max(over, float(np.nanmax(np.abs(x - y) / np.maximum(CFG["checks"]["linear_rel"] * np.abs(y), CFG["checks"]["linear_abs_lsb"]))))
    CFG["steps"]["line_v"], CFG["sweep_lsb"] = step, sweep
    r2 = section(cell, pr, ch, read, g_lo, g_hi, d["drift"]["t0"]["currents"])
    return {"name": case["name"], "R1e_largest_dev_lsb": dev, "R1e_outside_sweep": lost,
            "R1e_pass": bool(over <= 1.0 and not lost), "R2e": r2}


def section(cell: dict, pt: dict, ch: dict, read, g_lo, g_hi, cur: dict) -> dict:
    k, op = CFG["checks"]["section_cells"], CFG["open_us"]
    dr = next(x for x in row_draws() if x["dataset"] == CFG["checks"]["dataset"])
    rows, x = [dr["row"][0][:, :k], dr["mirror"][0][:, :k]], dr["x"][0][:k]
    ref = Refs(ch, cell["node"], cell["d"], 1.0, read)
    v = ref.v_dl(x)
    r = r_cell(cell["w_um"], pt["temp"])
    lines = D5.header(pt, Path(cell["sub_plain"]), f"S6e section {cell['name']} {pt['tag']}")
    sup = {"a0": ref.m.v_sl_lo, "b0": ref.m.v_sl_hi, "a1": ref.m.v_sl_lo, "b1": ref.m.v_sl_hi, "g": 0.0, "p": pt["vdd"]}
    lines += ["vml ml 0 0"] + [f"v{s} {s}_s 0 {q:.12g}" for s, q in sup.items()]
    for s in sup:
        rr = r["gnd"] if s == "g" else r["vdd"] if s == "p" else r["sl"]
        nodes = [f"{s}_s"] + [f"{s}_{i}" for i in range(k)] + [f"{s}_s"]
        lines += [f"r{s}{i} {n1} {n2} {rr * (0.5 if i in (0, k) else 1.0):.9g}" for i, (n1, n2) in enumerate(zip(nodes, nodes[1:]))]
    for i in range(k):
        lines.append(f"vd{i} dl{i} 0 {v[i]:.12g}")
        for m in (0, 1):
            lo, hi = rows[m][0, i], rows[m][1, i]
            n = f"{m}_{i}"
            gl, gh = op["lower"] if lo < 0 else g_lo[lo], op["upper"] if hi < 0 else g_hi[hi]
            lines += [pcm(f"lo{n}", f"a{m}_{i}", f"x{n}", gl, cell["d"], read, gl),
                      pcm(f"hi{n}", f"b{m}_{i}", f"y{n}", gh, cell["d"], read, gh if hi < 0 else g_lo[hi]),
                      f"xc{n} dl{i} ml g_{i} p_{i} p_{i} g_{i} x{n} y{n} z{n} a{m}_{i} b{m}_{i} {cell['subname_plain']}"]
    lines += [ACFG["settle"]["spice_options"], ".save " + " ".join(f"v({s}_{i})" for s in sup for i in range(k)),
              "vdum dum 0 0", ".dc vdum 0 0 1", ".end"]
    q = run_netlist("\n".join(lines) + "\n", timeout=1800)
    sim = {s: np.array([float(np.atleast_1d(q[f"v({s}_{i})"])[0]) for i in range(k)]) for s in sup}
    i_row = cell_currents(cur, np.stack(rows), x[None])[:, 0]  # rows x cells x lines
    mod = {"a0": ladder(i_row[0, :, 0], r["sl"], k), "b0": ladder(i_row[0, :, 1], r["sl"], k),
           "g": ladder(i_row[:, :, 2].sum(axis=0), r["gnd"], k), "p": ladder(i_row[:, :, 3].sum(axis=0), r["vdd"], k)}
    out = {}
    for s, m in mod.items():
        drop = sim[s] - sup[s] if s == "g" else sup[s] - sim[s]
        out[s] = {"largest_drop_mv": float(drop.max() * 1e3), "largest_dev_mv": float(np.abs(drop - m).max() * 1e3)}
    out["pass"] = all(o["largest_dev_mv"] <= max(CFG["checks"]["drop_rel"] * o["largest_drop_mv"], CFG["checks"]["drop_abs_mv"])
                      for o in list(out.values()))
    return out


# ----------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    FC.PAIRS["rule"] = args.pairs
    smoke, lay = bool(args.smoke), FC.layout_index(CFG["layouts"] + args.layouts)
    run = make_run_dir(ROOT / "results", "S6e", smoke)
    (run / "cases").mkdir()
    cells: Dict[str, dict] = {}
    cases: Dict[tuple, dict] = {}
    sources = {}
    for rel in args.selection:
        sel = ROOT / rel
        pairs = FC.final_pairs(sel)
        rows = {(r["scenario"], r["ks"], r["col"], FC.limit_target(r)): r
                for r in sorted(FC.conditions(sel, pairs), key=lambda r: r["budget_sys_over_L"])}
        sources[rel] = []
        # a pair of cells with the read law and encoding of its use with the largest budget
        row = lambda p, f: rows[p["scenario"], p[f], p["col"], FC.target(p)]
        budget = lambda p: max(row(p, f)["budget_sys_over_L"] for f in ("U", "M"))
        for cells_of in dict.fromkeys((p["U"], p["M"]) for p in pairs):
            uses = [p for p in pairs if (p["U"], p["M"]) == cells_of]
            p = max(uses, key=budget)
            q = dict(p, uses=len(uses), cases={"U": {}, "M": {}})
            for f in ("U", "M"):
                r = row(p, f)
                top = 14 if p["col"].startswith("e14") else 15
                if r["ks"] not in cells:
                    cells[r["ks"]] = {"name": f"e{len(cells):03d}"}
                for cond, pair in dict({"signoff": list(FC.split_pair(r["pair"]))}, **CFG["conditions"]).items():
                    key = (r["ks"], tuple(pair), tuple(r["read"]) if r["read"] else None, top)
                    if key not in cases:
                        cases[key] = {"name": f"{cells[r['ks']]['name']}_{pair[0]}_{pair[1]}_{FC.read_tag(r['read'])}_L{top}",
                                      "ks": r["ks"], "pair": list(pair), "read": r["read"], "top": top, "a_1y": r["points"]["1y"]["a"]}
                    q["cases"][f][cond] = cases[key]["name"]
            sources[rel].append(q)
    todo = list(cases.values())
    if smoke:
        use = [sources[args.selection[0]][i] for i in CFG["smoke"]["pairs"]]
        names = {q["cases"][f][c] for q in use for f in ("U", "M") for c in CFG["smoke"]["conditions"]}
        todo = [c for c in todo if c["name"] in names]
    for ks in dict.fromkeys(c["ks"] for c in todo):
        cells[ks] = FC.extract(ks, lay[ks], cells[ks]["name"], run / "pex")
    write_json(run / "plan.json", {"cells": {c["ks"]: cells[c["ks"]] for c in todo}, "cases": todo, "sources": sources,
                                   "inputs": FC.input_hashes(args.selection)}, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6e", "pairs": args.pairs, "smoke": smoke, "cases": len(todo),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT))
    return 0


def pool_map(fn, jobs: List[dict], workers: int, t_end: float, log) -> List[dict]:
    """Jobs in order; none starts after t_end. A job that fails is logged and stays open; the others go on."""
    it, out, names = iter(jobs), [], {}
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as ex:
        pending = set()
        while True:
            while len(pending) < workers and time.time() < t_end:
                j = next(it, None)
                if j is None:
                    break
                f = ex.submit(fn, j)
                pending.add(f)
                names[f] = {k: v for k, v in j.items() if k in ("case", "name", "tag", "hw")}
            if not pending:
                return out
            fin, pending = wait(pending, return_when=FIRST_COMPLETED)
            for f in fin:
                if isinstance(f.exception(), RuntimeError) and not isinstance(f.exception(), BrokenExecutor):
                    log(f"  FAILED {names[f]}: {str(f.exception()).strip().splitlines()[-1][:160]}")
                    continue
                r = f.result()
                out.append(r)
                log(f"  {r['name']}" + (f": {r['elapsed_s']} s" if "elapsed_s" in r else ": checked"))


def phase_take_over(args) -> int:
    """Finished cases of earlier runs for the same cell, layout, read law, conditions and drift factor under the same plan
    of the step. Only the name of the case differs; it becomes that of this run."""
    run, done, taken = ROOT / args.run, {}, {}
    plan, cfg = json.loads((run / "plan.json").read_text()), json.loads((run / "config_used.json").read_text())
    content = lambda c, cells: json.dumps({k: v for k, v in c.items() if k != "name"} | {"layout": cells[c["ks"]]["sha256"]}, sort_keys=True)
    for rel in args.source:
        old = json.loads((ROOT / rel / "plan.json").read_text())
        if json.loads((ROOT / rel / "config_used.json").read_text()) != cfg:
            raise SystemExit(f"{rel}: another plan of the step")
        for c in old["cases"]:
            f = ROOT / rel / "cases" / f"{c['name']}.json"
            if f.exists():
                done.setdefault(content(c, old["cells"]), (rel, f))
    for c in plan["cases"]:
        out, hit = run / "cases" / f"{c['name']}.json", done.get(content(c, plan["cells"]))
        if hit and not out.exists():
            write_json(out, json.loads(hit[1].read_text()) | {"case": c}, indent=None)
            taken[c["name"]] = {"from": hit[0], "case": hit[1].stem, "sha256": sha256_file(hit[1])}
    write_json(run / "cases_taken_over.json", taken, indent=1)
    print(len(taken), "of", len(plan["cases"]), "cases taken over")
    return 0


def phase_run(args) -> int:
    run, t0 = ROOT / args.run, time.time()
    log, plan = make_logger(run / "run.log"), json.loads((run / "plan.json").read_text())
    todo = [i for i, c in enumerate(plan["cases"]) if not (run / "cases" / f"{c['name']}.json").exists()]
    log(f"run: start, {len(todo)} cases to do (budget {args.budget_min} min)")
    pool_map(case_fn, [{"run": str(run), "case": i} for i in todo], args.workers, t0 + 60 * args.budget_min, log)
    left = sum(not (run / "cases" / f"{c['name']}.json").exists() for c in plan["cases"])
    if not left and not (run / "checks.json").exists():
        n = len(plan["cases"])
        pick = sorted({int(i) for i in np.linspace(0, n - 1, min(n, CFG["checks"]["cases"]))})
        write_json(run / "checks.json", pool_map(check_fn, [{"run": str(run), "case": i} for i in pick], args.workers, math.inf, log), indent=1)
    log(f"run: {'complete' if not left else f'left {left}'} ({time.time() - t0:.0f} s)")
    return 0


def summary_of(d: dict) -> dict:
    """Per case: worst values over the drift times and data sets for every strap distance, the largest distance within the
    criterion, and the rms shift over the levels per kelvin of tracking error."""
    crit, out = CFG["criteria"]["line_rms_lsb"], {"metal": {m: {"spans": {}, "sets": {}} for m in CFG["metals"]}}
    for r in d["drift"].values():
        for m, o in out["metal"].items():
            for ds, e in r["rows"][m].items():
                for k, q in e["spans"].items():
                    s = o["spans"].setdefault(k, {"rms_lsb": 0.0, "rms_input_lsb": 0.0, "rms_year_lsb": 0.0, "largest": 0.0, "gnd_mv": 0.0})
                    for c in s:
                        s[c] = max(s[c], q[c])
                    s2 = o["sets"].setdefault(ds, {})
                    s2[k] = max(s2.get(k, 0.0), q["rms_lsb"])
    for o in out["metal"].values():
        held = [int(k) for k, q in o["spans"].items() if q["rms_lsb"] <= crit]
        o["largest_span"] = max([k for k in held if all(j in held for j in map(int, o["spans"]) if j <= k)], default=0)
    top = d["case"]["top"] + 1
    tr = [np.array([np.nan if v is None else v for v in d["drift"][t]["sens"]["shift_lsb"]["tracking"][br]])[:top]
          for t in d["drift"] for br in ("lo", "up")]
    out["tracking_rms_lsb_per_k"] = max(float(np.sqrt(np.nanmean(x ** 2))) for x in tr)
    out["tracking_largest_lsb_per_k"] = max(float(np.nanmax(np.abs(x))) for x in tr)
    out["tracking_k_at_criterion"] = crit / out["tracking_rms_lsb_per_k"]
    return out


def phase_decide(args) -> int:
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    cases = {c["name"]: dict(summary_of(json.loads((run / "cases" / f"{c['name']}.json").read_text())), ks=c["ks"], pair=c["pair"],
                             pitch_um=pitch_um(plan["cells"][c["ks"]]["w_um"])) for c in plan["cases"]}
    checks, out = json.loads((run / "checks.json").read_text()), {"cases": cases, "selections": {}}
    dist = lambda v: {"n": len(v), "min": float(np.min(v)), "median": float(np.median(v)), "max": float(np.max(v))} if v else None
    for rel, pairs in plan["sources"].items():
        e = out["selections"][rel] = {"pairs": sum(p["uses"] for p in pairs), "distinct_pairs": len(pairs), "conditions": {}}
        spans = {m: {"U": [], "M": []} for m in CFG["metals"]}
        for cond in ["signoff"] + list(CFG["conditions"]):
            ps = [p["cases"] for p in pairs if all(p["cases"][f][cond] in cases for f in ("U", "M"))]
            c = lambda q, f: cases[q[f][cond]]
            if not ps:
                continue
            keys = list(map(str, CFG["straps_cells"]))
            for m, v in spans.items():
                for f in v:
                    v[f] += [c(q, f)["metal"][m]["largest_span"] for q in ps]
            e["conditions"][cond] = {"metal": {m: {
                "rms_U_over_M": {k: dist([c(q, "U")["metal"][m]["spans"][k]["rms_lsb"] / c(q, "M")["metal"][m]["spans"][k]["rms_lsb"] for q in ps]) for k in keys},
                "rms_lsb": {f: {k: dist([c(q, f)["metal"][m]["spans"][k]["rms_lsb"] for q in ps]) for k in keys} for f in ("U", "M")},
                "largest_span": {f: dist([c(q, f)["metal"][m]["largest_span"] for q in ps]) for f in ("U", "M")},
                "largest_span_um": {f: dist([c(q, f)["metal"][m]["largest_span"] * c(q, f)["pitch_um"] for q in ps]) for f in ("U", "M")}}
                for m in CFG["metals"]},
                "tolerated_k": {f: dist([c(q, f)["tracking_k_at_criterion"] for q in ps]) for f in ("U", "M")},
                "tracking_U_over_M": dist([c(q, "U")["tracking_rms_lsb_per_k"] / c(q, "M")["tracking_rms_lsb_per_k"] for q in ps])}
        label = lambda v: f"LINES_HELD_{min(v)}" if v and min(v) else "LINES_NOT_HELD_4"
        e["Q1e"] = {f: label(sum((v[f] for v in spans.values()), [])) for f in ("U", "M")}
        e["Q1e_per_metal"] = {m: {f: label(v[f]) for f in v} for m, v in spans.items()}
        e["Q2e"] = {f: min([x["tolerated_k"][f]["min"] for x in e["conditions"].values()], default=None) for f in ("U", "M")}
    out["checks"] = {"R1e_largest_dev_lsb": max(c["R1e_largest_dev_lsb"] for c in checks), "R1e_pass": all(c["R1e_pass"] for c in checks),
                     "R1e_outside_sweep": sum(c["R1e_outside_sweep"] for c in checks),
                     "R2e_pass": all(c["R2e"]["pass"] for c in checks), "cases": len(checks)}
    out["checks"]["pass"] = bool(out["checks"]["R1e_pass"] and out["checks"]["R2e_pass"])
    write_json(run / "decision_s6e.json", out, indent=1)
    print(json.dumps({"checks": out["checks"], "selections": out["selections"]}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    q = sub.add_parser("init")
    q.add_argument("--selection", action="append", required=True)
    q.add_argument("--pairs", choices=("all", "typical"), default="all", help="every chosen pair, or one per scenario, target and node")
    q.add_argument("--layouts", action="append", default=[], help="further folders with the layouts of the cells")
    q.add_argument("--smoke", action="store_true")
    q = sub.add_parser("run")
    q.add_argument("--run", required=True)
    q.add_argument("--budget-min", type=float, default=70.0)
    q.add_argument("--workers", type=int, default=2)
    sub.add_parser("decide").add_argument("--run", required=True)
    q = sub.add_parser("take-over", help="use finished results of earlier runs that are the same")
    q.add_argument("--run", required=True)
    q.add_argument("--source", action="append", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide, "take-over": phase_take_over}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
