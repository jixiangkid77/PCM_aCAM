"""S6b: Monte Carlo of the extracted final cells on the mismatch instances of their device-pool sign-off
(protocol: experiments/S6b_protocol.md).

S5i and S5p signed the final cells off on device pools: single merged devices with the mismatch of 2000 instances,
combined into bounds. Here the extracted layout of every final cell is simulated as a whole, with the mismatch draws
of the first 100 of these instances on its six devices, at the sign-off condition of the cell. The two evaluations
share the instances, so they are compared instance by instance.

    python experiments/S6b_postlayout_mc.py init [--smoke]                                 # prints results/S6b_<stamp>
    python experiments/S6b_postlayout_mc.py run --run results/S6b_<stamp> --budget-min 70  # repeat until complete
    python experiments/S6b_postlayout_mc.py decide --run results/S6b_<stamp>
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing
import os
import sys
import time
import zlib
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path
from typing import Dict, List

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S5_pex as PEX  # noqa: E402
import S5a_postlayout_ppa as A  # noqa: E402
import S5d_mc as D5  # noqa: E402
import S5i_poolsignoff as I  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import run_netlist  # noqa: E402

N, E4, Q, SH, P = I.N, I.E4, I.Q, I.SH, I.P
CFG = json.loads((ROOT / "experiments" / "S6b_config.json").read_text())
S5P = ROOT / CFG["s5p_run"]
BATCH = json.loads((ROOT / "experiments" / "S6b_amendment_1.json").read_text())["batch"]     # instances per netlist
ACFG, L, LSB = D5.ACFG, D5.L, D5.LSB
RANGE_LSB = N.LSB                       # 15: a bound error beyond the input range is left out, as in the pools
ROLE_KEYS = {"div_x": "div_lo", "div_y": "div_hi", "pd_lo": "pd_lo", "pd_up": "pd_hi", "inv_n": "un", "inv_p": "up"}
BRANCH = {"lo": "L6T", "up": "UINV"}
FILES = ["experiments/S6b_config.json", "experiments/S6b_amendment_1.json", "experiments/S6b_postlayout_mc.py", "experiments/S5d_mc.py",
         "experiments/S5d_config.json", "experiments/S5_pex.py", "experiments/S5a_postlayout_ppa.py",
         "experiments/S5a_config.json", "experiments/S5i_poolsignoff.py", "experiments/S4r_posthoc_sinh.py",
         "experiments/S4n_system_pvt.py", "experiments/E4_forest_system.py"]


# ----------------------------------------------------------------------------------------------- mismatch, PCM
def draws(cfg4: dict, n: int) -> np.ndarray:
    """Standard-normal draws of the pool instances, per role of the cell and mismatch parameter; row 0 is nominal."""
    z = E4.pool_draws(cfg4, n)
    d = np.stack([z[ROLE_KEYS[r]] for r in PEX.ROLES], axis=1)
    return np.concatenate([np.zeros((1,) + d.shape[1:]), d])


def switching(cell: dict, pt: dict, dr: np.ndarray) -> dict:
    """Switching points of all instances (S5d), a few instances per netlist."""
    out: Dict[str, list] = {}
    for b in range(0, len(dr), BATCH):
        for k, v in D5.switching(cell, pt, dr[b:b + BATCH]).items():
            out.setdefault(k, []).extend(v)
    return out


def verify(cell: dict, pt: dict, dr: np.ndarray, sw: dict, ch: dict) -> dict:
    """Threshold verify of all instances (S5d), a few instances per netlist."""
    out: Dict[str, list] = {"g_lo": [], "g_up": []}
    for b in range(0, len(dr), BATCH):
        r = D5.verify(cell, pt, dr[b:b + BATCH], {k: v[b:b + BATCH] for k, v in sw.items()}, ch)
        for k in out:
            out[k].extend(r[k])
    return out


def v0_levels(read) -> np.ndarray:
    """V0 of every programmed level (V); infinite for a linear PCM."""
    if read is None:
        return np.full(L, np.inf)
    g_lo, g_hi = ACFG["pcm"]["g_lo_us"], ACFG["pcm"]["g_hi_us"]
    return read[0] * ((g_lo + np.arange(L) / (L - 1) * (g_hi - g_lo)) / SH.G_REF) ** read[1]


def pcm_line(name: str, a: str, b: str, amp: float, v0: float) -> str:
    """PCM device between two nodes with the current amp s(V), s(V) = V (linear) or V0 sinh(V / V0); amp in S."""
    if math.isinf(v0):
        return f"r{name} {a} {b} {1.0 / amp:.12g}"
    return f"b{name} {a} {b} I = {amp * v0:.12g} * sinh(v({a},{b}) / {v0:.12g})"


def s_of(v, v0):
    return v if math.isinf(v0) else v0 * np.sinh(v / v0)


def program(ver: dict, sw: dict, ch: dict, d: float, read, g_max_us: float) -> dict:
    """Threshold verify at P: from the divider current of every instance and level (S5d) the amplitude of the PCM
    current, and the clipping flag of the pools: chord conductance at D above the top of the window."""
    v0 = v0_levels(read)
    g_max = g_max_us * 1e-6
    out = {}
    for br, sp, nom in (("lo", "vsw_lo", "vsw"), ("up", "vy", "vy")):
        drop = np.array([ch[nom] + d - v for v in sw[sp]])                       # PCM voltage at the verified bound
        cur = np.asarray(ver[f"g_{br}"]) * drop[:, None]
        amp = np.array([[cur[i, j] / s_of(drop[i], v0[j]) for j in range(L)] for i in range(len(drop))])
        chord = np.array([[amp[i, j] * s_of(d, v0[j]) / d for j in range(L)] for i in range(len(drop))])
        out[br] = {"amp": amp.tolist(), "clipped": (chord > g_max).tolist()}
    return out


# ----------------------------------------------------------------------------------------------- read
def read_bounds(cell: dict, pt: dict, a: float, dr: np.ndarray, sw: dict, prog: dict, ch: dict, v0: np.ndarray,
                inst: List[int]) -> Dict[str, dict]:
    """Bound of each branch per instance and level at the read point, in LSB from theta: the read of S5d with the PCM
    device of the read law."""
    st = D5.Map(ch, cell["node"], cell["d"], a)
    th = np.arange(L) * LSB
    c_j = st.v_dl(th)
    s_j = np.maximum(np.abs(st.v_dl(th + D5.WIN_LSB * LSB) - c_j), np.abs(c_j - st.v_dl(th - D5.WIN_LSB * LSB)))
    s_j = np.where(np.isfinite(s_j), s_j, np.nanmax(s_j[np.isfinite(s_j)]))
    lines = D5.header(pt, Path(cell["sub_mm"]), f"S6b {cell['name']} {pt['tag']} read a={a:.4f}")
    lines += ["vu u 0 0", f"vp vp 0 {pt['vdd']:.9g}", f"vml ml 0 {pt['vdd']:.9g}", f"vsllo slo 0 {st.v_sl_lo:.12g}",
              f"vslhi shi 0 {st.v_sl_hi:.12g}"]
    meta = [(i, j) for i in inst for j in range(L)]
    for c, (i, j) in enumerate(meta):
        lines += [f"bdl{c} dl{c} 0 v={{{c_j[j]:.12g} + {s_j[j]:.12g} * v(u)}}",
                  pcm_line(f"lo{c}", "slo", f"x{c}", a * prog["lo"]["amp"][i][j], v0[j]),
                  pcm_line(f"hi{c}", "shi", f"y{c}", a * prog["up"]["amp"][i][j], v0[j]),
                  f"xc{c} dl{c} ml 0 vp vp 0 x{c} y{c} z{c} slo shi {cell['subname']} {D5.params(dr[i])}"]
    lines += [ACFG["settle"]["spice_options"], f".dc vu -1 1 {2.0 / (D5.N_DL - 1):.9g}", ".end"]
    v = run_netlist("\n".join(lines) + "\n", timeout=7200)
    u = D5.scale_vec(v)
    out = {"lo": {}, "up": {}}
    for c, (i, j) in enumerate(meta):
        for br, node, lev in (("lo", "x", sw["vsw_lo"][i]), ("up", "z", sw["vsw_up"][i])):
            uc = D5.crossing(u, v[f"v({node}{c})"], lev)
            e = (st.x_of(c_j[j] + s_j[j] * uc) - th[j]) / LSB if math.isfinite(uc) else None
            out[br].setdefault(str(i), [None] * L)[j] = e
    return out


def decisions(cell: dict, pt: dict, a: float, dr: np.ndarray, prog: dict, ch: dict, bounds: dict, ml: dict,
              v0: np.ndarray, i: int) -> dict:
    """Match-line decisions of instance i at its static bounds +- delta, each branch alone (S5d, with the PCM device of
    the read law)."""
    vdd = pt["vdd"]
    st = D5.Map(ch, cell["node"], cell["d"], a)
    lines = D5.header(pt, Path(cell["sub_mm"]), f"S6b {cell['name']} {pt['tag']} transient inst {i}")
    lines += [f"vp vp 0 {vdd:.9g}", f"vsllo slo 0 {st.v_sl_lo:.12g}", f"vslhi shi 0 {st.v_sl_hi:.12g}", "vdlr dlr 0 0",
              f"vxr xr 0 {ch['vsw']:.12g}", f"vyr yr 0 {vdd:.9g}", f"clr mlr 0 {ml['c_lump_f']:.6g}",
              f"xr dlr mlr 0 vp vp 0 xr yr zr slo shi {cell['subname']} {D5.params(np.zeros_like(dr[0]))}"]
    ics, meta, ce = [f"v(mlr)={vdd:.9g}"], [], ACFG["pcm"]["c_electrode_f"]
    for br in ("lo", "up"):
        for j in range(L):
            e = bounds[br][str(i)][j]
            if e is None or prog[br]["clipped"][i][j]:
                continue
            for delta in CFG["transient"]["delta_lsb"]:
                for side in ("out", "in"):
                    sgn = (-1 if side == "out" else 1) * (1 if br == "lo" else -1)
                    v_dl = float(st.v_dl(np.array([(j + e + sgn * delta) * LSB]))[0])
                    c = len(meta)
                    lines += [f"vdl{c} dl{c} 0 {v_dl:.12g}", f"cl{c} ml{c} 0 {ml['c_lump_f']:.6g}",
                              pcm_line(f"lo{c}", "slo", f"x{c}", a * prog["lo"]["amp"][i][j], v0[j]),
                              pcm_line(f"hi{c}", "shi", f"y{c}", a * prog["up"]["amp"][i][j], v0[j]),
                              f"chl{c} x{c} 0 {ce:.6g}", f"chh{c} y{c} 0 {ce:.6g}",
                              f"vyf{c} y{c} 0 {vdd:.9g}" if br == "lo" else f"vxf{c} x{c} 0 0",
                              f"xc{c} dl{c} ml{c} 0 vp vp 0 x{c} y{c} z{c} slo shi {cell['subname']} {D5.params(dr[i])}"]
                    ics.append(f"v(ml{c})={vdd:.9g}")
                    meta.append((br, j, delta, side))
    t_stop = 3.0 * ml["t_s16_s"]
    lines += [".ic " + " ".join(ics), ".save v(mlr) " + " ".join(f"v(ml{k})" for k in range(len(meta))),
              ACFG["settle"]["spice_options"], f".tran {t_stop / 6000:.6g} {t_stop:.6g} 0 {t_stop / 6000:.6g}", ".end"]
    v = run_netlist("\n".join(lines) + "\n", timeout=7200)
    v_ref = ACFG["ml"]["v_ref_frac"] * vdd
    t_s = D5.crossing(v["time"], v["v(mlr)"], v_ref)
    rows = []
    for c, (br, j, delta, side) in enumerate(meta):
        vm = float(np.interp(t_s, v["time"], v[f"v(ml{c})"]))
        rows.append([br, j, delta, side, vm, bool((vm < v_ref) == (side == "out"))])
    return {"inst": i, "t_s_s": t_s, "rows": rows}


# ----------------------------------------------------------------------------------------------- one case
def pool_errors(case: dict, n: int) -> dict:
    """The pool evaluation of the case (S5i, unchanged): errors and clipping of the first n instances, and the rms
    of the two branches over all instances of the pool, which must be the stored one."""
    cfg, jcfg, cfg4, e3b, *_ = Q.load_all()
    key = Q.parse_ks(case["ks"])
    tp, tr = case["pair"]
    inst = {tg: N.load_pools(ROOT / case["pools"][tg]["file"]) for tg in dict.fromkeys((tp, tr))}
    full = cfg4["pools"]["n_instances"]
    cfg_c = N.cell_cfg_of(cfg4, e3b, key, full)
    cm = {tg: E4.CellModel(inst[tg], cfg_c, P.DESIGN, "6T2M") for tg in inst}
    read = None if case["read"] is None else tuple(case["read"])
    lv = I.levels_any(cm[tp], cm[tr], full, case["a"], key[1], read)
    enc = I.enc_rms(lv, case["top"])
    return {"enc": enc, "g_max_us": float(cm[tp].g_max),
            **{br: {"e": lv[t][0][:, :n].T.tolist(), "clipped": lv[t][1][:, :n].T.tolist()} for br, t in BRANCH.items()}}


def case_fn(a: dict) -> dict:
    run = Path(a["run"])
    plan = json.loads((run / "plan.json").read_text())
    case = plan["cases"][a["case"]]
    out = run / "cases" / f"{case['name']}.json"
    if out.exists():
        return {"name": case["name"], "elapsed_s": 0.0}
    t0 = time.time()
    c0 = plan["cells"][case["ks"]]
    work = run / "pex" / c0["name"]
    cell = dict(c0, sub_mm=str(work / f"{c0['name']}_mm.spice"), sub_plain=str(work / f"{c0['name']}_sub.spice"))
    n = plan["instances"]
    pool = pool_errors(case, n)
    dr = draws(Q.load_all()[2], n)
    pp, pr = (D5.parse_tag(t) for t in case["pair"])
    ch_p, ch_r = (A.characterize(ACFG, D5.plain(cell), p["corner"], p["temp"], p["vdd"]) for p in (pp, pr))
    sw_p, sw_r = switching(cell, pp, dr), switching(cell, pr, dr)
    read = None if case["read"] is None else tuple(case["read"])
    v0 = v0_levels(read)
    prog = program(verify(cell, pp, dr, sw_p, ch_p), sw_p, ch_p, cell["d"], read, pool["g_max_us"])
    stage = {"program": round(time.time() - t0, 1)}
    bounds = {"lo": {}, "up": {}}
    for b in range(0, n + 1, BATCH):
        r = read_bounds(cell, pr, case["a"], dr, sw_r, prog, ch_r, v0, list(range(b, min(b + BATCH, n + 1))))
        for br in bounds:
            bounds[br].update(r[br])
    nominal_p = read_bounds(cell, pp, 1.0, dr, sw_p, prog, ch_p, v0, [0])
    stage["read"] = round(time.time() - t0, 1)
    ml = D5.ml_lump(cell, pr, ch_r)
    dec = [decisions(cell, pr, case["a"], dr, prog, ch_r, bounds, ml, v0, i)
           for i in range(1, plan["transient_instances"] + 1)]
    write_json(out.with_suffix(".tmp"), {
        "case": case, "char_p": {k: ch_p[k] for k in ("vsw", "vy", "vsw_up")},
        "char_r": {k: ch_r[k] for k in ("vsw", "vy", "vsw_up")}, "sw_p": sw_p, "sw_r": sw_r, "prog": prog,
        "bounds": bounds, "nominal_at_p": nominal_p, "ml": ml, "decisions": dec, "pool": pool, "stage_s": stage, "instances_per_netlist": BATCH,
        "elapsed_s": round(time.time() - t0, 1)}, indent=None)
    os.replace(out.with_suffix(".tmp"), out)
    return {"name": case["name"], "elapsed_s": round(time.time() - t0, 1)}


# ----------------------------------------------------------------------------------------------- plan
def layout_of(ks: str) -> dict:
    for rel in CFG["layouts"]:
        base = ROOT / rel
        if not (base / "cells.json").exists():
            continue
        for c in json.loads((base / "cells.json").read_text())["cells"]:
            if c["cell"] == ks and c.get("clean"):
                mag = base / "cells" / c["name"] / f"{c['name']}.mag"
                return {"layout": str(mag.relative_to(ROOT)), "sha256": sha256_file(mag)}
    raise SystemExit(f"no clean layout of {ks}")


def input_files() -> List[Path]:
    return [S5P / "confirm_r0.json", S5P / "decision_s5p.json", ROOT / CFG["s5r_run"] / "plan.json"]


def phase_init(args) -> int:
    smoke = bool(args.smoke)
    pairs = json.loads((ROOT / CFG["s5r_run"] / "plan.json").read_text())["sources"][CFG["source"]]
    want = {(p["scenario"], p[f], p["col"]) for p in pairs for f in ("U", "M")}
    rows = [r for r in json.loads((S5P / "confirm_r0.json").read_text())["rows"]
            if (r["scenario"], r["ks"], r["col"]) in want]
    if {(r["scenario"], r["ks"], r["col"]) for r in rows} != want or any(r["binding_point"] != CFG["point"] for r in rows):
        raise SystemExit("a final cell without its sign-off condition, or one that binds at another time")
    best: Dict[tuple, dict] = {}
    for r in sorted(rows, key=lambda r: (r["ks"], r["pair"], -r["budget_sys_over_L"], r["scenario"], r["col"])):
        best.setdefault((r["ks"], r["pair"]), r)
    used = {}
    for p in pairs:
        for f in ("U", "M"):
            used[p[f]] = used.get(p[f], 0) + 1
    if smoke:
        first = {}
        for k in best:
            if k[0] in CFG["smoke"]["cells"]:
                first.setdefault(k[0], k)
        best = {k: best[k] for k in first.values()}
    run = make_run_dir(ROOT / "results", "S6b", smoke)
    (run / "cases").mkdir()
    cells, cases = {}, []
    files = json.loads((S5P / "confirm_r0.json").read_text())["pools"]
    for (ks, pair), r in best.items():
        if ks not in cells:
            name = f"g{len(cells):03d}"
            lay = layout_of(ks)
            p = PEX.extract(ROOT / lay["layout"], ROOT / ACFG["tech"], run / "pex" / name)
            (run / "pex" / name / f"{name}_mm.spice").write_text(PEX.subckt_mm(p, f"cellmm_{name}"))
            (run / "pex" / name / f"{name}_sub.spice").write_text(PEX.subckt(p, f"cell_{name}"))
            f = A.key_fields(ks)
            cells[ks] = {"name": name, "key": ks, "node": f["node"], "d": f["d"], "sizes": PEX.device_sizes(p),
                         "subname": f"cellmm_{name}", "subname_plain": f"cell_{name}", "final_pairs": used[ks], **lay}
        pt = r["points"][CFG["point"]]
        tp, tr = pair.split(">")
        hw = N.hw_name(Q.parse_ks(ks)[3:])
        pools = {tg: {"file": files[f"{hw}@{tg}"]["file"], "sha256": sha256_file(ROOT / files[f"{hw}@{tg}"]["file"])}
                 for tg in dict.fromkeys((tp, tr))}
        cases.append({"name": f"{cells[ks]['name']}_{tp}_{tr}", "ks": ks, "pair": [tp, tr], "scenario": r["scenario"],
                      "pools": pools, "col": r["col"], "read": r["read"], "top": 14 if r["col"].startswith("e14") else 15, "a": pt["a"],
                      "L": r["L"], "guard": r["guard"], "stored_enc": pt["enc"], "e_model": pt["e_model"],
                      "e_rep": pt["e_rep"], "e_DL": pt["e_DL"], "e_SL": pt["e_SL"],
                      "budget_pool_over_L": r["budget_sys_over_L"]})
    totals = {"cells": len(cells), "cases": len(cases)}
    if not smoke and totals != CFG["expected_totals"]:
        raise SystemExit(f"the totals differ from the plan: {totals}")
    write_json(run / "plan.json", {
        "cells": cells, "cases": cases, "totals": totals,
        "instances": CFG["smoke"]["instances"] if smoke else CFG["instances"],
        "transient_instances": CFG["smoke"]["transient_instances"] if smoke else CFG["transient"]["instances"],
        "inputs": {str(f.relative_to(ROOT)): sha256_file(f) for f in input_files()}}, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6b", "smoke": smoke, "totals": totals,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT))
    return 0


def phase_run(args) -> int:
    """One task per case. No task starts after the budget; running tasks finish; the next segment resumes."""
    run = ROOT / args.run
    log = make_logger(run / "run.log")
    plan = json.loads((run / "plan.json").read_text())
    t0, budget = time.time(), args.budget_min * 60.0
    todo = [i for i, c in enumerate(plan["cases"]) if not (run / "cases" / f"{c['name']}.json").exists()]
    log(f"run: start, {len(todo)} cases to do (budget {args.budget_min} min, {BATCH} instances per netlist)")
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"start_jst": now_jst().isoformat(timespec="seconds"), "instances_per_netlist": BATCH, "cases_to_do": len(todo),
                "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    it = iter(todo)
    with ProcessPoolExecutor(max_workers=args.workers or CFG["workers"],
                             mp_context=multiprocessing.get_context("fork")) as ex:
        pending = set()
        while True:
            while len(pending) < (args.workers or CFG["workers"]) and time.time() - t0 < budget:
                i = next(it, None)
                if i is None:
                    break
                pending.add(ex.submit(case_fn, {"run": str(run), "case": i}))
            if not pending:
                break
            fin, pending = wait(pending, return_when=FIRST_COMPLETED)
            for f in fin:
                r = f.result()
                log(f"  {r['name']}: {r['elapsed_s']} s")
    left = sum(not (run / "cases" / f"{c['name']}.json").exists() for c in plan["cases"])
    log(f"run: {'complete' if not left else f'left {left}'} ({time.time() - t0:.0f} s)")
    return 0


# ----------------------------------------------------------------------------------------------- decide
def level_rms(sq: np.ndarray, ok: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Rms over the levels of the rms over the instances, for weights w (replicates x instances) of the instances."""
    m = (w @ np.where(ok, sq, 0.0)) / np.maximum(w @ ok.astype(float), 1e-300)
    return np.sqrt(np.mean(m, axis=1))


def phase_decide(args) -> int:
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    cr, smoke = CFG["criteria"], run.name.endswith("_smoke")
    rows, r1, r2, r3 = [], [], [], []
    agree = {f"{d:g}": [0, 0] for d in CFG["transient"]["delta_lsb"]}
    for case in plan["cases"]:
        r = json.loads((run / "cases" / f"{case['name']}.json").read_text())
        top, n = case["top"], plan["instances"]
        r1.append({"case": case["name"], "switching_v": max(
            abs(r[f"sw_{p}"][k][0] - r[f"char_{p}"][v]) for p in ("p", "r") for k, v in
            (("vsw_lo", "vsw"), ("vy", "vy"), ("vsw_up", "vsw_up"))),
            "nominal_at_p_lsb": max(abs(e) if e is not None else math.inf for br in ("lo", "up")
                                    for e in r["nominal_at_p"][br]["0"])})
        r3.append({"case": case["name"], "max_dev_lsb": max(abs(r["pool"]["enc"][t] - case["stored_enc"][t])
                                                            for t in BRANCH.values())})
        w = np.concatenate([np.ones((1, n)), np.random.default_rng(
            [CFG["bootstrap"]["seed"], zlib.crc32(case["name"].encode())]).multinomial(
                n, np.full(n, 1.0 / n), size=CFG["bootstrap"]["replicates"]).astype(float)])
        br_out, ext_all, pool_all = {}, [], []
        for br, t in BRANCH.items():
            e = np.array([[np.nan if x is None else x for x in r["bounds"][br][str(i)]] for i in range(1, n + 1)], float)
            q = np.array(r["pool"][br]["e"], float)
            cl_e, cl_q = np.array(r["prog"][br]["clipped"])[1:], np.array(r["pool"][br]["clipped"])
            e, q, cl_e, cl_q = (x[:, :top + 1] for x in (e, q, cl_e, cl_q))
            kept = ~cl_e & ~cl_q & (np.abs(np.nan_to_num(q, nan=np.inf)) <= RANGE_LSB)
            r2.append({"case": case["name"], "branch": br, "found_share": float(np.mean(np.isfinite(e[kept])))})
            ok = kept & np.isfinite(e)
            ext, pool = level_rms(e ** 2, ok, w), level_rms(q ** 2, ok, w)
            ext_all.append(ext)
            pool_all.append(pool)
            d = (e - q)[ok]
            br_out[br] = {"e_extracted_lsb": float(ext[0]), "e_pool_same_instances_lsb": float(pool[0]),
                          "e_pool_2000_lsb": r["pool"]["enc"][t], "ratio": float(ext[0] / pool[0]),
                          "difference_rms_lsb": float(np.sqrt(np.mean(d ** 2))), "difference_mean_lsb": float(np.mean(d)),
                          "difference_largest_lsb": float(np.max(np.abs(d))),
                          "correlation": float(np.corrcoef(e[ok], q[ok])[0, 1]),
                          "clipped_extracted": int(cl_e.sum()), "clipped_pool": int(cl_q.sum()),
                          "clipping_differs": int(np.sum(cl_e != cl_q))}
        # the error of the cell is that of its worse branch, as in the sign-off
        ratio = np.max(ext_all, axis=0) / np.max(pool_all, axis=0)
        e_sys = max(case["stored_enc"].values())
        add2 = case["e_rep"] ** 2 + case["e_DL"] ** 2 + case["e_SL"] ** 2
        # sign-off error of each branch on the 2000 instances, scaled by the ratio of the branch
        scaled = np.max([r["pool"]["enc"][t] * x / y for t, x, y in zip(BRANCH.values(), ext_all, pool_all)], axis=0)
        budget = np.sqrt((scaled / case["guard"]) ** 2 + add2) / case["L"]
        ci = [float(np.percentile(ratio[1:], q_)) for q_ in (2.5, 97.5)]
        bci = [float(np.percentile(budget[1:], q_)) for q_ in (2.5, 97.5)]
        for dd in r["decisions"]:
            for x in dd["rows"]:
                agree[f"{x[2]:g}"][0] += bool(x[5])
                agree[f"{x[2]:g}"][1] += 1
        rows.append({**{k: case[k] for k in ("name", "ks", "pair", "scenario", "col", "read", "L", "guard")},
                     "final_pairs": plan["cells"][case["ks"]]["final_pairs"], "branches": br_out,
                     "ratio": float(ratio[0]), "ratio_ci95": ci, "within": bool(abs(ratio[0] - 1.0) <= cr["ratio_tol"]),
                     "e_pool_lsb": e_sys, "e_model_lsb": case["e_model"], "budget_pool_over_L": case["budget_pool_over_L"],
                     "budget_extracted_over_L": float(budget[0]), "budget_extracted_ci95": bci,
                     "budget": "held" if budget[0] <= 1.0 else "exceeded"})
    done = {"R1b": {"rows": r1, "pass": all(x["switching_v"] <= cr["nominal_tol_v"] and
                                            x["nominal_at_p_lsb"] <= cr["nominal_tol_lsb"] for x in r1)},
            "R2b": {"rows": r2, "pass": all(x["found_share"] >= cr["share_found"] for x in r2)},
            "R3b": {"rows": r3, "pass": all(x["max_dev_lsb"] <= cr["pool_tol_lsb"] for x in r3)},
            "R5b": {"changed": [f for f, h in plan["inputs"].items() if sha256_file(ROOT / f) != h]
                    + [k for k, c in plan["cells"].items() if sha256_file(ROOT / c["layout"]) != c["sha256"]]
                    + [v["file"] for c in plan["cases"] for v in c["pools"].values() if sha256_file(ROOT / v["file"]) != v["sha256"]]}}
    done["R5b"]["pass"] = not done["R5b"]["changed"]
    done["pass"] = all(v["pass"] for v in done.values())
    cells: Dict[str, List[dict]] = {}
    for x in rows:
        cells.setdefault(x["ks"], []).append(x)
    held = sum(all(x["budget"] == "held" for x in v) for v in cells.values())
    labels = {"Q1b": f"EXTRACTED_AGREES_{sum(x['within'] for x in rows)}/{len(rows)}",
              "Q2b": f"BUDGET_HELD_{held}/{len(cells)}_CELLS",
              **{f"Q3b|{d}": f"DECISION_AGREES_{v[0]}/{v[1]}" for d, v in agree.items()}}
    write_json(run / "decision.json", {
        "gate": done, "labels": labels if done["pass"] and not smoke else {}, "labels_if_gate_passed": labels, "cases": rows,
        "summary": {f: {"min": min(x[f] for x in rows), "median": float(np.median([x[f] for x in rows])),
                        "max": max(x[f] for x in rows)} for f in ("ratio", "budget_pool_over_L", "budget_extracted_over_L")},
        "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(json.dumps({"gate": {k: v["pass"] if isinstance(v, dict) else v for k, v in done.items()}, "labels": labels,
                      "cases": [[x["name"], round(x["ratio"], 4), round(x["budget_extracted_over_L"], 4)] for x in rows]}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    sub.add_parser("init").add_argument("--smoke", action="store_true")
    p = sub.add_parser("run")
    p.add_argument("--run", required=True)
    p.add_argument("--budget-min", type=float, default=70.0)
    p.add_argument("--workers", type=int, default=0)
    sub.add_parser("decide").add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
