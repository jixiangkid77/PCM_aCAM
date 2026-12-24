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
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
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


def pcm(name: str, a: str, b: str, g_us: float, d: float, read) -> str:
    """PCM with conductance g at the voltage d: a resistor, or amp V0 sinh(V / V0) with V0 = V0,ref (g / 12.5)^beta (g
    taken inside the window for V0)."""
    if read is None:
        return f"r{name} {a} {b} {1e6 / g_us:.9g}"
    v0 = read[0] * (min(max(g_us, 2.5), 25.0) / 12.5) ** read[1]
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
            lines += [f"bdl{n} dl{n} 0 v={{{c_j[j]:.12g} + {s_j[j]:.12g} * v(u)}}", pcm(f"lo{n}", f"sl{k}", f"x{n}", a * g_lo[j], cell["d"], read),
                      pcm(f"hi{n}", f"sh{k}", f"y{n}", a * g_hi[j], cell["d"], read),
                      f"xc{n} dl{n} ml g{k} p{k} p{k} 0 x{n} y{n} z{n} sl{k} sh{k} {cell['subname_plain']}"]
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
        gl, gh = op["lower"] if lo is None else a * g_lo[lo], a * op["upper"] if hi is None else a * g_hi[hi]
        for vi in v:
            lines += [f"vd{n} dl{n} 0 {vi:.12g}", f"va{n} sl{n} 0 {ref.m.v_sl_lo:.12g}", f"vb{n} sh{n} 0 {ref.m.v_sl_hi:.12g}",
                      f"vg{n} g{n} 0 0", f"vp{n} p{n} 0 {pt['vdd']:.9g}", pcm(f"lo{n}", f"sl{n}", f"x{n}", gl, cell["d"], read),
                      pcm(f"hi{n}", f"sh{n}", f"y{n}", gh, cell["d"], read),
                      f"xc{n} dl{n} ml g{n} p{n} p{n} 0 x{n} y{n} z{n} sl{n} sh{n} {cell['subname_plain']}"]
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


def row_errors(sens: dict, cur: dict, w_um: float, draws: List[dict]) -> dict:
    """Rms and largest shift of the constrained bounds of the sampled rows for every strap distance, and the part that
    depends on the input (the spread over the inputs at a fixed row and cell)."""
    r = {k: v["ohm_per_sq"] * w_um / v["width_um"] for k, v in CFG["lines"].items()}
    s = {ln: {br: np.array([np.nan if q is None else q for q in sens["shift_lsb"][ln][br]]) / (CFG["steps"]["line_v"])
              for br in ("lo", "up")} for ln in LINES}

    out: Dict[str, dict] = {}
    for d in draws:
        n = d["x"].shape[1]
        i_own, i_mir = cell_currents(cur, d["row"], d["x"]), cell_currents(cur, d["mirror"], d["x"])
        e = out.setdefault(d["dataset"], {"cells": n, "row_current_ua": [], "spans": {}})
        e["row_current_ua"].append(float(i_own[..., 2].sum(axis=-1).mean() * 1e6))
        for k in CFG["straps_cells"]:
            if k > CFG["straps_cells"][0] and k // 2 >= n:
                continue
            drop = {"sl_lo": ladder(i_own[..., 0], r["sl"], k), "sl_hi": ladder(i_own[..., 1], r["sl"], k),
                    "gnd": ladder(i_own[..., 2] + i_mir[..., 2], r["gnd"], k), "vdd": ladder(i_own[..., 3] + i_mir[..., 3], r["vdd"], k)}
            es, var = [], []
            for kd, br in enumerate(("lo", "up")):
                rr, ff = np.nonzero(d["row"][:, kd] >= 0)
                lv = d["row"][rr, kd, ff]
                sh = sum(s[ln][br][lv][:, None] * drop[ln][rr, :, ff] for ln in LINES)
                ok = np.isfinite(sh).all(axis=1)
                es.append(sh[ok].ravel())
                var.append((sh[ok] - sh[ok].mean(axis=1, keepdims=True)).ravel())
            es, var = np.concatenate(es), np.concatenate(var)
            q = e["spans"].setdefault(str(k), {"n": 0, "sq": 0.0, "sq_input": 0.0, "largest": 0.0, "gnd_mv": 0.0})
            q["n"] += int(es.size)
            q["sq"] += float(np.sum(es ** 2))
            q["sq_input"] += float(np.sum(var ** 2))
            q["largest"] = max(q["largest"], float(np.abs(es).max()))
            q["gnd_mv"] = max(q["gnd_mv"], float(drop["gnd"].max() * 1e3))
    for e in out.values():
        e["row_current_ua"] = float(np.mean(e["row_current_ua"]))
        for q in e["spans"].values():
            q["rms_lsb"], q["rms_input_lsb"] = math.sqrt(q.pop("sq") / q["n"]), math.sqrt(q.pop("sq_input") / q["n"])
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
        s = sensitivities(cell, pr, ch_r, ch_t, af, read, g_lo, g_hi)
        cur = currents(cell, pr, ch_r, af, read, g_lo, g_hi)
        res[t] = {"a": af, "sens": s, "currents": cur, "rows": row_errors(s, cur, cell["w_um"], draws)}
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
    s0 = d["drift"]["t0"]["sens"]["shift_lsb"]
    CFG["steps"]["line_v"] = big
    s1 = sensitivities(cell, pr, ch, ch_t, 1.0, read, g_lo, g_hi)["shift_lsb"]
    CFG["steps"]["line_v"] = step
    dev, over = 0.0, 0.0
    for ln in LINES:
        for br in ("lo", "up"):
            x = np.array([np.nan if v is None else v for v in s0[ln][br]]) * big / step
            y = np.array([np.nan if v is None else v for v in s1[ln][br]])
            dev = max(dev, float(np.nanmax(np.abs(x - y))))
            over = max(over, float(np.nanmax(np.abs(x - y) / np.maximum(CFG["checks"]["linear_rel"] * np.abs(y), CFG["checks"]["linear_abs_lsb"]))))
    r2 = section(cell, pr, ch, read, g_lo, g_hi, d["drift"]["t0"]["currents"])
    return {"name": case["name"], "R1e_largest_dev_lsb": dev, "R1e_pass": bool(over <= 1.0), "R2e": r2}


def section(cell: dict, pt: dict, ch: dict, read, g_lo, g_hi, cur: dict) -> dict:
    k, op = CFG["checks"]["section_cells"], CFG["open_us"]
    dr = next(x for x in row_draws() if x["dataset"] == CFG["checks"]["dataset"])
    rows, x = [dr["row"][0][:, :k], dr["mirror"][0][:, :k]], dr["x"][0][:k]
    ref = Refs(ch, cell["node"], cell["d"], 1.0, read)
    v = ref.v_dl(x)
    r = {n: q["ohm_per_sq"] * cell["w_um"] / q["width_um"] for n, q in CFG["lines"].items()}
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
            lines += [pcm(f"lo{n}", f"a{m}_{i}", f"x{n}", op["lower"] if lo < 0 else g_lo[lo], cell["d"], read),
                      pcm(f"hi{n}", f"b{m}_{i}", f"y{n}", op["upper"] if hi < 0 else g_hi[hi], cell["d"], read),
                      f"xc{n} dl{i} ml g_{i} p_{i} p_{i} 0 x{n} y{n} z{n} a{m}_{i} b{m}_{i} {cell['subname_plain']}"]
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
    smoke, lay = bool(args.smoke), FC.layout_index(CFG["layouts"] + args.layouts)
    run = make_run_dir(ROOT / "results", "S6e", smoke)
    (run / "cases").mkdir()
    cells: Dict[str, dict] = {}
    cases: Dict[tuple, dict] = {}
    sources = {}
    for rel in args.selection:
        sel = ROOT / rel
        pairs = FC.final_pairs(sel)
        rows = {(r["scenario"], r["ks"], r["col"]): r for r in sorted(FC.conditions(sel, pairs), key=lambda r: r["budget_sys_over_L"])}
        sources[rel] = []
        for p in pairs:
            q = dict(p)
            for f in ("U", "M"):
                r = rows[p["scenario"], p[f], p["col"]]
                key = (r["ks"], r["pair"], tuple(r["read"]) if r["read"] else None)
                if key not in cases:
                    if r["ks"] not in cells:
                        cells[r["ks"]] = {"name": f"e{len(cells):03d}"}
                    tp, tr = FC.split_pair(r["pair"])
                    cases[key] = {"name": f"{cells[r['ks']]['name']}_{tp}_{tr}_{FC.read_tag(r['read'])}", "ks": r["ks"],
                                  "pair": [tp, tr], "read": r["read"], "a_1y": r["points"]["1y"]["a"]}
                q[f"case_{f}"] = cases[key]["name"]
            sources[rel].append(q)
    todo = list(cases.values())
    if smoke:
        first = sources[args.selection[0]][0]
        todo = [c for c in todo if c["name"] in (first["case_U"], first["case_M"])]
    for ks in dict.fromkeys(c["ks"] for c in todo):
        cells[ks] = FC.extract(ks, lay[ks], cells[ks]["name"], run / "pex")
    write_json(run / "plan.json", {"cells": {c["ks"]: cells[c["ks"]] for c in todo}, "cases": todo, "sources": sources,
                                   "inputs": {f"{rel}/decision_s5p.json": sha256_file(ROOT / rel / "decision_s5p.json")
                                              for rel in args.selection}}, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6e", "smoke": smoke, "cases": len(todo),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT))
    return 0


def pool_map(fn, jobs: List[dict], workers: int, t_end: float, log) -> List[dict]:
    """Jobs in order; none starts after t_end."""
    it, out = iter(jobs), []
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as ex:
        pending = set()
        while True:
            while len(pending) < workers and time.time() < t_end:
                j = next(it, None)
                if j is None:
                    break
                pending.add(ex.submit(fn, j))
            if not pending:
                return out
            fin, pending = wait(pending, return_when=FIRST_COMPLETED)
            for f in fin:
                r = f.result()
                out.append(r)
                log(f"  {r['name']}" + (f": {r['elapsed_s']} s" if "elapsed_s" in r else ": checked"))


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
    """Per case: worst rms over the drift times for every strap distance and data set, the largest distance within the
    criterion, and the rms shift over the levels per kelvin of tracking error."""
    crit, out = CFG["criteria"]["line_rms_lsb"], {"spans": {}, "sets": {}}
    for t, r in d["drift"].items():
        for ds, e in r["rows"].items():
            for k, q in e["spans"].items():
                s = out["spans"].setdefault(k, {"rms_lsb": 0.0, "rms_input_lsb": 0.0, "largest": 0.0, "gnd_mv": 0.0})
                for c in s:
                    s[c] = max(s[c], q[c])
                s2 = out["sets"].setdefault(ds, {})
                s2[k] = max(s2.get(k, 0.0), q["rms_lsb"])
    held = [int(k) for k, q in out["spans"].items() if q["rms_lsb"] <= crit]
    out["largest_span"] = max([k for k in held if all(j in held for j in map(int, out["spans"]) if j <= k)], default=0)
    tr = [np.array([np.nan if v is None else v for v in d["drift"][t]["sens"]["shift_lsb"]["tracking"][br]]) for t in d["drift"] for br in ("lo", "up")]
    out["tracking_rms_lsb_per_k"] = max(float(np.sqrt(np.nanmean(x ** 2))) for x in tr)
    out["tracking_largest_lsb_per_k"] = max(float(np.nanmax(np.abs(x))) for x in tr)
    out["tracking_k_at_criterion"] = crit / out["tracking_rms_lsb_per_k"]
    return out


def phase_decide(args) -> int:
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    cases = {c["name"]: dict(summary_of(json.loads((run / "cases" / f"{c['name']}.json").read_text())), ks=c["ks"],
                             w_um=plan["cells"][c["ks"]]["w_um"]) for c in plan["cases"]}
    checks, out = json.loads((run / "checks.json").read_text()), {"cases": cases, "selections": {}}
    for rel, pairs in plan["sources"].items():
        ps = [p for p in pairs if p["case_U"] in cases and p["case_M"] in cases]
        k_all = {f: min([cases[p[f"case_{f}"]]["largest_span"] for p in ps], default=0) for f in ("U", "M")}
        ratio = {k: [cases[p["case_U"]]["spans"][k]["rms_lsb"] / cases[p["case_M"]]["spans"][k]["rms_lsb"] for p in ps]
                 for k in map(str, CFG["straps_cells"])}
        um = [cases[p["case_U"]]["largest_span"] * cases[p["case_U"]]["w_um"] / max(cases[p["case_M"]]["largest_span"] * cases[p["case_M"]]["w_um"], 1e-9)
              for p in ps]
        tr = [cases[p["case_U"]]["tracking_rms_lsb_per_k"] / cases[p["case_M"]]["tracking_rms_lsb_per_k"] for p in ps]
        q = lambda v: {"min": float(np.min(v)), "median": float(np.median(v)), "max": float(np.max(v))} if v else None
        out["selections"][rel] = {"pairs": len(ps), "Q1e": {f: f"LINES_HELD_{k}" for f, k in k_all.items()},
                                  "rms_U_over_M": {k: q(v) for k, v in ratio.items()}, "span_um_U_over_M": q(um),
                                  "Q2e": {f: {"tolerated_k": q([cases[p[f"case_{f}"]]["tracking_k_at_criterion"] for p in ps])} for f in ("U", "M")},
                                  "tracking_U_over_M": q(tr)}
    out["checks"] = {"R1e_largest_dev_lsb": max(c["R1e_largest_dev_lsb"] for c in checks), "R1e_pass": all(c["R1e_pass"] for c in checks), "R2e_pass": all(c["R2e"]["pass"] for c in checks),
                     "cases": len(checks)}
    out["checks"]["pass"] = bool(out["checks"]["R1e_pass"] and out["checks"]["R2e_pass"])
    write_json(run / "decision_s6e.json", out, indent=1)
    print(json.dumps({"checks": out["checks"], "selections": out["selections"]}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    q = sub.add_parser("init")
    q.add_argument("--selection", action="append", required=True)
    q.add_argument("--layouts", action="append", default=[], help="further folders with the layouts of the cells")
    q.add_argument("--smoke", action="store_true")
    q = sub.add_parser("run")
    q.add_argument("--run", required=True)
    q.add_argument("--budget-min", type=float, default=70.0)
    q.add_argument("--workers", type=int, default=2)
    sub.add_parser("decide").add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
