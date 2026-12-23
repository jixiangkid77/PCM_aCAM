"""S6a: match-line leakage in the sensing with a segmented match line (protocol: experiments/S6a_protocol.md).

S5r reads a row with one match line: the row is a mismatch if the leakage of its matched bounds adds up to the sensing
threshold. Here the N cells of a row are divided into segments with a match line, a sense amplifier and a reference
each, and the row matches if every segment matches. The programming, the PCM state, the bounds and the weights of the
pull-downs are those of S5r (functions imported, unchanged), on the same draws; only the sum rule is applied per
segment. The undivided row is evaluated along with them and must give the counts and the readings that S5r stored.

    python experiments/S6a_segmented_rows.py init [--smoke]                                  # prints results/S6a_<stamp>
    python experiments/S6a_segmented_rows.py run --run results/S6a_<stamp> --budget-min 70   # repeat until complete
    python experiments/S6a_segmented_rows.py decide --run results/S6a_<stamp>
"""
from __future__ import annotations

import argparse
import json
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
import S5r_row_leakage as R  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

J, N, E4, E5, Q = R.J, R.N, R.E4, R.E5, R.Q
CFG = json.loads((ROOT / "experiments" / "S6a_config.json").read_text())
S5R = ROOT / CFG["s5r_run"]
SIZES = list(CFG["segments"])                       # row (undivided), m16, m8, m4, m8i
READINGS = ("", "_nu")                              # upper bounds with their static weights; upper bounds off
ARMS = ["is"] + [s + r for s in SIZES for r in READINGS] + list(CFG["threshold_arms"])
FILES = ["experiments/S6a_config.json", "experiments/S6a_segmented_rows.py"] + list(R.FILES)
CONDITIONS = R.CONDITIONS


# ----------------------------------------------------------------------------------------------- segments
def segment_of(n_feat: int, size: str) -> Tuple[np.ndarray, np.ndarray]:
    """Segment of every feature (cell) of a row, and the number of cells of every segment."""
    s = CFG["segments"][size]
    if s["cells"] is None:
        seg = np.zeros(n_feat, dtype=int)
    else:
        n_seg = -(-n_feat // s["cells"])
        f = np.arange(n_feat)
        seg = f // s["cells"] if s["order"] == "consecutive" else f % n_seg
    return seg, np.bincount(seg)


def segment_sums(pair: np.ndarray, feat: np.ndarray, w: np.ndarray, n_pairs: int, seg: np.ndarray,
                 cells: np.ndarray, w0: float) -> np.ndarray:
    """Leakage sum of every segment (columns) of every violation-matched pair (rows): the weights of the bounds of the
    segment, and w0 for each of its other pull-downs."""
    g = cells.size
    key = pair * g + seg[feat]
    n_b = np.bincount(key, minlength=n_pairs * g).reshape(n_pairs, g)
    return np.bincount(key, weights=w, minlength=n_pairs * g).reshape(n_pairs, g) + (2 * cells[None, :] - n_b) * w0


def thresholds(cells: np.ndarray, w0: float) -> np.ndarray:
    return 1.0 + (2 * cells - 1) * w0


# ----------------------------------------------------------------------------------------------- one job
def state_of(ctx: dict, cm_p, cm_r, unit: tuple, job: dict, read, temps, tlab: str, noise: str) -> dict:
    """The forest of a unit at a time and PCM setting: its matches under ideal sensing and the weights of the bounds of
    the matching rows (S5r)."""
    cfg4 = ctx["cfg4"]
    p, rep = E5.pcm_setup(cfg4)
    ds, split, seed = unit
    b = N.bundle(ds, split, cfg4["bits"])
    theta, kind, rows, x = b["theta"], b["kind"], b["rows"], b["x"]
    analog = np.round(theta * 15).astype(int) <= job["top"]
    draws, idx = J.unit_draws(ctx, ds, split, seed, theta.size, job["n"], job["replicas"])
    g_t, _ = J.program(cm_p, theta, kind, idx, read)
    tl = list(cfg4["times_inference_s"])
    g_now, a_hat = J.pcm_state(g_t, draws, noise, tl.index(tlab), float(cfg4["times_inference_s"][tlab]), p, rep, temps)
    th = np.where(analog, J.read_x(cm_r, g_now, theta, kind, idx, job["node"], a_hat, read), R.X_DIGITAL)
    m_v = R.violation_match(x, rows, th)
    lo, up, w0 = R.leak_states(cm_r, g_now, theta, idx, job["node"], a_hat, read, analog)
    _, s, (n_idx, r_idx), (pair, kk, ww) = R.crosstalk_match(x, rows, th, m_v, lo, up, x.shape[1], w0)
    ww_nu = np.where((rows.cons_kind[kk] == 1) & analog[kk], w0, ww)
    return {"b": b, "rows": rows, "x": x, "analog": analog, "idx": idx, "g_now": g_now, "a_hat": a_hat, "th": th,
            "m_v": m_v, "lo": lo, "w0": w0, "s": s, "n_idx": n_idx, "r_idx": r_idx, "pair": pair, "kk": kk,
            "w": {"": ww, "_nu": ww_nu}, "feat": rows.cons_feat[kk]}


def evaluate(ctx: dict, cm_p, cm_r, job: dict, units: List[tuple], times: List[str], noises: List[str]) -> dict:
    """Counts of correct and changed predictions of every arm for every unit, time and PCM setting, and the
    violation-matched pairs with those removed by the leakage."""
    read = None if job["read"] is None else tuple(job["read"])
    temps = tuple(J.temp_of(t) for t in job["pair"])
    shape = (len(units), len(times), len(noises))
    correct = {a: np.zeros(shape, np.int64) for a in ARMS}
    changed = {a: np.zeros(shape, np.int64) for a in ARMS}
    removed = {a: np.zeros(shape, np.int64) for a in ARMS[1:]}
    matched = np.zeros(shape, np.int64)
    n_test, c_ref, refs = [], [], {}
    for iu, unit in enumerate(units):
        for it, tlab in enumerate(times):
            for js, noise in enumerate(noises):
                st = state_of(ctx, cm_p, cm_r, unit, job, read, temps, tlab, noise)
                b, y = st["b"], st["b"]["y"]
                if unit[:2] not in refs:
                    refs[unit[:2]] = J.predict(b, np.where(st["analog"], b["theta"], R.X_DIGITAL))
                ref = refs[unit[:2]]
                if it == 0 and js == 0:
                    n_test.append(int(y.size))
                    c_ref.append(int(np.sum(ref == y)))
                fails = {}
                for size in SIZES:
                    seg, cells = segment_of(st["x"].shape[1], size)
                    thr = thresholds(cells, st["w0"])
                    for r in READINGS:
                        sums = segment_sums(st["pair"], st["feat"], st["w"][r], st["r_idx"].size, seg, cells, st["w0"])
                        fails[size + r] = (sums >= thr).any(axis=1)
                        for arm, (sz, fac) in CFG["threshold_arms"].items():
                            if sz == size and r == "":
                                fails[arm] = (sums >= fac * thr).any(axis=1)
                matched[iu, it, js] = int(st["m_v"].sum())
                for arm in ARMS:
                    m = st["m_v"]
                    if arm != "is":
                        m = m.copy()
                        m[st["n_idx"][fails[arm]], st["r_idx"][fails[arm]]] = False
                        removed[arm][iu, it, js] = int(fails[arm].sum())
                    pred = R.predict_match(b, m)
                    correct[arm][iu, it, js] = int(np.sum(pred == y))
                    changed[arm][iu, it, js] = int(np.sum(pred != ref))
    return {"units": [list(u) for u in units], "n_test": n_test, "c_ref": c_ref,
            "correct": {a: v.tolist() for a, v in correct.items()}, "changed": {a: v.tolist() for a, v in changed.items()},
            "removed": {a: v.tolist() for a, v in removed.items()}, "matched": matched.tolist()}


_PLANS: Dict[str, dict] = {}


def plan_of(run: Path) -> dict:
    if str(run) not in _PLANS:
        plan = json.loads((run / "plan.json").read_text())
        plan["job_of"] = {j["name"]: j for j in plan["jobs"]}
        _PLANS[str(run)] = plan
    return _PLANS[str(run)]


def job_fn(a: dict) -> dict:
    run = Path(a["run"])
    job = plan_of(run)["job_of"][a["job"]]
    out = ROOT / job["out"]
    if out.exists():
        return {"name": job["name"], "elapsed_s": 0.0}
    t0 = time.time()
    ctx, cm_p, cm_r, files, _, _ = R.load_cell(S5R, job, R.plan_of(S5R))
    units = [tuple(u) for u in job["units"]]
    res = {k: job[k] for k in ("name", "cell", "condition", "ks", "col", "read", "node", "pair", "top", "n")}
    res.update(files)
    res["grid"] = CFG["grid"]
    res.update(evaluate(ctx, cm_p, cm_r, job, units, CFG["grid"]["times"], CFG["grid"]["noise"]))
    # R1s: the arms `is` and the undivided row in both readings give the counts that S5r stored
    old = json.loads((S5R / "jobs" / f"{job['name']}.json").read_text())
    iu = [old["units"].index(list(u)) for u in units]
    it = [old["grid"]["times"].index(t) for t in CFG["grid"]["times"]]
    js = [old["grid"]["noise"].index(n) for n in CFG["grid"]["noise"]]
    values = differ = 0
    for f in ("correct", "changed"):
        for mine, theirs in (("is", "is"), ("row", "xt"), ("row_nu", "xt_nu")):
            v = np.asarray(old[f][theirs])[np.ix_(iu, it, js)]
            values += v.size
            differ += int(np.sum(v != np.asarray(res[f][mine])))
    for mine, theirs in (("row", "removed"), ("row_nu", "removed_nu")):
        v = np.asarray(old[theirs])[np.ix_(iu, it, js)]
        values += v.size
        differ += int(np.sum(v != np.asarray(res["removed"][mine])))
    same_files = all(old[k] == res[k] for k in ("sha_p", "sha_instrument"))
    res["r1s"] = {"values": values, "differ": differ, "same_files": same_files, "pass": bool(differ == 0 and same_files)}
    res["elapsed_s"] = round(time.time() - t0, 1)
    write_json(out.with_suffix(".tmp"), res, indent=None)
    os.replace(out.with_suffix(".tmp"), out)
    return {"name": job["name"], "elapsed_s": res["elapsed_s"], "pass": res["r1s"]["pass"]}


# ----------------------------------------------------------------------------------------------- transients (R4s)
def segment_cases(ctx: dict, cm_p, cm_r, job: dict, unit: tuple, tlab: str, noise: str, size: str) -> List[dict]:
    """Full segments of violation-matched rows for the circuit: cases_spread with the segment sum in s_range, spread
    evenly over ln S; cases_near with the sum near the threshold of the segment; cases_upper in which the analog upper
    bounds hold at least upper_part of the sum. Same choice and same case format as row_cases of S5r."""
    rc = CFG["row_check"]
    read = None if job["read"] is None else tuple(job["read"])
    st = state_of(ctx, cm_p, cm_r, unit, job, read, tuple(J.temp_of(t) for t in job["pair"]), tlab, noise)
    seg, cells = segment_of(st["x"].shape[1], size)
    m = CFG["segments"][size]["cells"]
    s = {r: segment_sums(st["pair"], st["feat"], st["w"][r], st["r_idx"].size, seg, cells, st["w0"]) for r in READINGS}
    thr = float(thresholds(np.array([m]), st["w0"])[0])
    q_all, g_all = np.nonzero(np.broadcast_to(cells == m, s[""].shape))
    sv, sn = s[""][q_all, g_all], s["_nu"][q_all, g_all]

    def spread(mask: np.ndarray, k: int, taken: set) -> List[int]:
        sel = np.array([i for i in np.where(mask)[0] if int(i) not in taken], dtype=int)
        if sel.size == 0 or k == 0:
            return []
        order = sel[np.argsort(np.log(sv[sel]), kind="stable")]
        return [int(i) for i in order[np.unique(np.round(np.linspace(0, order.size - 1, min(k, order.size))).astype(int))]]

    rng = (sv >= rc["s_range"][0]) & (sv <= rc["s_range"][1])
    pick = spread(rng, rc["cases_spread"], set())
    pick += spread((sv >= rc["near"][0] * thr) & (sv <= rc["near"][1] * thr), rc["cases_near"], set(pick))
    pick += spread(rng & (sv - sn >= rc["upper_part"] * sv), rc["cases_upper"], set(pick))
    gdiv, d_eff, mf = cm_r.node_setting(job["node"], st["a_hat"])
    kind, cases = st["b"]["kind"], []
    for i in pick:
        q, g = int(q_all[i]), int(g_all[i])
        here = (st["pair"] == q) & (seg[st["feat"]] == g)
        bounds, digital = [], 0
        for kk, ww in zip(st["kk"][here], st["w"][""][here]):
            if not st["analog"][kk]:
                digital += 1
                continue
            xv = float(st["x"][st["n_idx"][q], st["rows"].cons_feat[kk]])
            v_dl = R.map_voltage(cm_r.map_curve, np.array([xv]), mf, cm_r.d_v, cm_r.g_lo, cm_r.g_hi)[0]
            bd = {"kind": int(kind[kk]), "x": xv, "theta_eff": float(st["th"][kk]), "idx": int(st["idx"][kk]),
                  "v_dl": float(v_dl), "w_model": float(ww)}
            if read is None:
                bd["g_us"] = float(st["g_now"][kk] / gdiv)
            else:
                bd["amp"], bd["v0"] = float(st["lo"].amp[kk]), float(st["lo"].v0[kk])
            bounds.append(bd)
        cases.append({"unit": list(unit), "time": tlab, "noise": noise, "size": size, "sample": int(st["n_idx"][q]),
                      "row": int(st["r_idx"][q]), "segment": g, "S": float(sv[i]), "S_nu": float(sn[i]),
                      "threshold": thr, "n_feat": int(m), "w0": st["w0"], "digital": digital, "bounds": bounds,
                      "v_sl": [cm_r.v_sp_nom[0] + d_eff, cm_r.v_sp_nom[1] + d_eff]})
    return cases


def row_fn(a: dict) -> dict:
    """The crossing time of the match line of the cases in SPICE against the sum rule of a segment (circuit and
    prediction of R4r of S5r, with the cells of a segment in the place of the cells of a row)."""
    run, task, rc = Path(a["run"]), a["task"], CFG["row_check"]
    out = ROOT / task["out"]
    if out.exists():
        return {"name": task["job"], "elapsed_s": 0.0}
    t0 = time.time()
    job = plan_of(run)["job_of"][task["job"]]
    ctx, cm_p, cm_r, files, _, _ = R.load_cell(S5R, job, R.plan_of(S5R))
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = Q.load_all()
    cfg_c = N.cell_cfg_of(ctx["cfg4"], ctx["e3b"], tuple(job["key"]), job["n"])
    corner, temp, _ = Q.J.parse_tag(job["pair"][1])
    vdd = float(Q.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *b, **k: None, job["pair"][1]).vdd)
    lib = Q.J.lib_of(jcfg, corner)
    pdc = cfg_c["circuit"]["pulldown"]
    spec = R.MLSpec(v_pre=vdd, v_ref=0.5 * vdd, c_sa=cfg4["ml"]["c_sa_f"], c_wire=cfg4["ml"]["c_wire_per_cell_f"],
                    pd_w=pdc["w_um"], pd_l=pdc["l_um"])
    z = E4.pool_draws(cfg4, job["n"])
    vsw = float(cm_r.v_sp_nom[0])
    pd = R._fet(pdc["device"], spec.pd_w, spec.pd_l)
    res, refs = [], {}
    for size in rc["sizes"]:
        cases = [c for unit in rc["units"] for tl, nz in rc["points"]
                 for c in segment_cases(ctx, cm_p, cm_r, job, tuple(unit), tl, nz, size)]
        if not cases:
            continue
        m = cases[0]["n_feat"]
        head = R.header(lib, "S6a reference segment", temp) + [
            f"vgc gc 0 {vsw:.12g}", f"cml0 ml0 0 {spec.c_lumped(m):.9g}", f"xpc ml0 gc 0 0 {pd}"]
        head += [f"xpo0_{j} ml0 0 0 0 {pd}" for j in range(2 * m - 1)]
        head += [f".ic v(ml0)={spec.v_pre:.9g}", f".meas tran tc0 when v(ml0)={spec.v_ref:.9g} fall=1",
                 R.tran_card(spec, rc["t_stop_reference_s"])]
        t_s0 = float(R.run_meas(head, ["tc0"])[0])
        t_stop = t_s0 * min(rc["t_stop_cap_over_ts"], rc["t_stop_over_slowest"]
                            * max(c["threshold"] / max(c["S_nu"], 1e-9) for c in cases))
        lines, k = R.row_netlist(cfg_c, lib, temp, vdd, cases, z, spec, t_stop, vsw)
        vals = R.run_meas(lines, [f"tc{i}" for i in range(k + 1)])
        t_s = float(vals[0])
        refs[size] = {"t_s": t_s, "t_s_alone": t_s0, "cells": m, "t_stop": t_stop}
        for i, c in enumerate(cases, start=1):
            t_sim = float(vals[i])
            ok = bool(np.isfinite(t_sim) and t_sim > 0)
            e = {x: c[x] for x in ("unit", "time", "noise", "size", "sample", "row", "segment", "S", "S_nu", "threshold",
                                   "digital")}
            e.update({"analog_bounds": len(c["bounds"]), "t_pred": t_s * c["threshold"] / c["S"],
                      "t_pred_nu": t_s * c["threshold"] / max(c["S_nu"], 1e-9), "t_sim": t_sim if ok else None,
                      "t_stop": t_stop, "mismatch_model": bool(c["S"] >= c["threshold"]),
                      "mismatch_spice": bool(ok and t_sim <= t_s)})
            res.append(e)
    write_json(out.with_suffix(".tmp"), dict(job=task["job"], task_class=task["class"], cases=res, references=refs,
                                             elapsed_s=round(time.time() - t0, 1), **files), indent=None)
    os.replace(out.with_suffix(".tmp"), out)
    return {"name": task["job"], "elapsed_s": round(time.time() - t0, 1)}


# ----------------------------------------------------------------------------------------------- init, run
def input_files() -> List[Path]:
    return [S5R / "plan.json", S5R / "decision.json", S5R / "independent_check.json",
            ROOT / CFG["s5p_run"] / "decision_s5p.json"]


def phase_init(args) -> int:
    smoke, sm = bool(args.smoke), CFG["smoke"]
    dec = json.loads((S5R / "decision.json").read_text())
    chk = json.loads((S5R / "independent_check.json").read_text())
    r0 = {"s5r_gate": bool(dec["gate"]["pass"]), "s5r_independent_check": bool(chk["pass"]),
          "keys_as_s5r": all(CFG[k] == R.CFG[k] for k in ("bootstrap", "tie_dataset"))
          and all(CFG["criteria"][k] == R.CFG["criteria"][k] for k in
                  ("q1_margin_pp", "q2_tol_pp", "cost_tol_pp", "cost_large_pp"))}
    if not all(r0.values()):
        raise SystemExit(f"R0s fails: {r0}")
    old = R.plan_of(S5R)
    pairs = old["sources"][CFG["source"]]
    if smoke:
        pairs = [p for p in pairs if p["scenario"] in sm["scenarios"] and p["group"] in sm["groups"]]
    slots = json.loads((ROOT / CFG["s5p_run"] / "decision_s5p.json").read_text())["slots"]["rows"]
    area = {(s["scenario"], s["group"], s["U_node"], s["M_node"]): s for s in slots if s["status"] == "chosen"}
    keep = []
    for p in pairs:
        s = area[(p["scenario"], p["group"], p["U_node"], p["M_node"])]
        if (s["U"], s["M"]) != (p["U"], p["M"]):
            raise SystemExit(f"cells of S5r and S5p differ: {p}")
        keep.append({k: p[k] for k in ("scenario", "group", "U_node", "M_node", "U", "M", "col", "r_cell", "cells")}
                    | {"area_U": s["area_U"], "area_M": s["area_M"]})
    cells = {c for p in keep for c in p["cells"].values()}
    run = make_run_dir(ROOT / "results", "S6a", smoke)
    for d in ("jobs", "rows"):
        (run / d).mkdir()
    jobs = []
    for j in old["jobs"]:
        if j["cell"] not in cells:
            continue
        units = j["units"]
        if smoke:
            units = [u for u in units if u[0] in sm["datasets"] and u[1] in sm["split_seeds"] and u[2] < sm["device_seeds"]]
        jobs.append({k: j[k] for k in ("name", "cell", "condition", "ks", "key", "node", "col", "read", "top", "n", "pair",
                                       "pool_p", "instrument", "replicas")}
                    | {"units": units, "out": str((run / "jobs" / f"{j['name']}.json").relative_to(ROOT))})
    rng = np.random.default_rng(CFG["row_check"]["seed"])
    classes: Dict[tuple, list] = {}
    for j in jobs:
        classes.setdefault((j["condition"], j["key"][0]), []).append(j)
    rows = []
    for cl, js in sorted(classes.items()):
        for i in sorted(rng.choice(len(js), size=CFG["row_check"]["jobs_per_class"], replace=False).tolist()):
            rows.append({"job": js[i]["name"], "class": list(cl),
                         "out": str((run / "rows" / f"{js[i]['name']}.json").relative_to(ROOT))})
    if smoke:
        rows = rows[:sm["row_check_jobs"]]
    totals = {"pairs": len(keep), "distinct": len({(p["U"], p["M"], p["col"]) for p in keep}), "cells": len(cells),
              "jobs": len(jobs)}
    if not smoke and totals != CFG["expected_totals"]:
        raise SystemExit(f"the totals differ from the plan: {totals}")
    write_json(run / "plan.json", {"pairs": keep, "jobs": jobs, "row_check": rows, "totals": totals, "R0s": r0,
                                   "inputs": {str(f.relative_to(ROOT)): sha256_file(f) for f in input_files()}}, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6a", "smoke": smoke, "totals": totals,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in dict.fromkeys(FILES)}}, indent=1)
    print(run.relative_to(ROOT))
    return 0


def todo_of(run: Path, plan: dict) -> List[tuple]:
    return [("rows", row_fn, [{"run": str(run), "task": t} for t in plan["row_check"] if not (ROOT / t["out"]).exists()]),
            ("jobs", job_fn, [{"run": str(run), "job": j["name"]} for j in plan["jobs"] if not (ROOT / j["out"]).exists()])]


def phase_run(args) -> int:
    """Transients, then jobs. No task starts after the budget; running tasks finish; the next segment resumes."""
    run = ROOT / args.run
    log, plan = make_logger(run / "run.log"), plan_of(run)
    R.plan_of(S5R)                                   # read once, before the workers are forked
    t0, budget = time.time(), args.budget_min * 60.0
    log(f"run: start (budget {args.budget_min} min)")
    for stage, fn, todo in todo_of(run, plan):
        it = iter(todo)
        with ProcessPoolExecutor(max_workers=CFG["workers"], mp_context=multiprocessing.get_context("fork")) as ex:
            pending = set()
            while True:
                while len(pending) < CFG["workers"] and time.time() - t0 < budget:
                    t = next(it, None)
                    if t is None:
                        break
                    pending.add(ex.submit(fn, t))
                if not pending:
                    break
                fin, pending = wait(pending, return_when=FIRST_COMPLETED)
                for f in fin:
                    r = f.result()
                    log(f"  {stage} {r['name']}: {r['elapsed_s']} s" + (f", R1s {r['pass']}" if "pass" in r else ""))
    left = {s: len(t) for s, _, t in todo_of(run, plan)}
    log(f"run: {'complete' if not any(left.values()) else f'left {left}'} ({time.time() - t0:.0f} s)")
    return 0


# ----------------------------------------------------------------------------------------------- decide
def r4s(plan: dict, smoke: bool) -> dict:
    rc, out = CFG["row_check"], {}
    least = 1 if smoke else rc["min_plain_cases_per_size"]
    cases = [c for t in plan["row_check"] for c in json.loads((ROOT / t["out"]).read_text())["cases"]]
    for size in rc["sizes"]:
        cs = [c for c in cases if c["size"] == size]
        plain = [c for c in cs if c["S"] - c["S_nu"] < rc["upper_part"] * c["S"]]
        upper = [c for c in cs if c["S"] - c["S_nu"] >= rc["upper_part"] * c["S"]]
        ln = np.array([np.log(c["t_sim"] / c["t_pred"]) for c in plain if c["t_sim"]])
        inside = sum(bool(np.log(c["t_sim"] / c["t_pred"]) >= -rc["tol_ln"] and np.log(c["t_sim"] / c["t_pred_nu"]) <= rc["tol_ln"])
                     if c["t_sim"] else bool(c["t_pred_nu"] * np.exp(rc["tol_ln"]) >= c["t_stop"]) for c in upper)
        e = {"cases": len(cs), "plain": len(plain), "plain_within": int(np.sum(np.abs(ln) <= rc["tol_ln"])),
             "plain_median_ln": float(np.median(ln)) if ln.size else None,
             "plain_largest_abs_ln": float(np.max(np.abs(ln))) if ln.size else None, "upper": len(upper),
             "upper_inside": int(inside), "same_side": sum(c["mismatch_model"] == c["mismatch_spice"] for c in cs)}
        e["pass"] = bool(e["plain"] >= least and e["plain_within"] >= rc["share"] * e["plain"]
                         and abs(e["plain_median_ln"]) <= rc["median_tol_ln"]
                         and (not upper or e["upper_inside"] >= rc["share"] * e["upper"]))
        out[size] = e
    return {"per_size": out, "pass": all(e["pass"] for e in out.values())}


def summary(v) -> dict:
    a = np.sort(np.asarray(list(v), float))
    return {"n": int(a.size), "min": float(a[0]), "median": float(np.median(a)), "max": float(a[-1])}


def phase_decide(args) -> int:
    run = ROOT / args.run
    smoke, plan, cr = run.name.endswith("_smoke"), plan_of(run), CFG["criteria"]
    if any(t for _, _, t in todo_of(run, plan)):
        raise SystemExit("not complete")
    res = {j["name"]: json.loads((ROOT / j["out"]).read_text()) for j in plan["jobs"]}
    units = next(iter(res.values()))["units"]
    reps = CFG["smoke"]["bootstrap_replicates"] if smoke else CFG["bootstrap"]["replicates"]
    stat = J.Stat(units, reps, [CFG["bootstrap"]["base_seed"], 1])
    loss = {nm: {a: J.loss_arrays(r["n_test"], r["c_ref"], r["correct"][a], r["changed"][a])[0][..., 0] for a in ARMS}
            for nm, r in res.items()}
    times = CFG["grid"]["times"]
    points = [(c, t) for c in CONDITIONS for t in times]
    # cost of the leakage of every cell at the six points
    cells = {}
    for nm, r in res.items():
        for i, t in enumerate(times):
            m = float(np.asarray(r["matched"])[:, i, 0].sum())
            e = cells.setdefault(r["cell"], {"ks": r["ks"], "col": r["col"], "points": {}})["points"][f"{r['condition']}|{t}"] = {
                "loss_is_pp": stat.mean(loss[nm]["is"][:, i])}
            for a in ARMS[1:]:
                d = loss[nm][a][:, i] - loss[nm]["is"][:, i]
                b = stat.both(d)
                e[a] = {"cost_pp": b["mean"], "ci95": b["ci95"], "at_most": J.at_most(b["ci95"], cr["cost_tol_pp"]),
                        "above_large": bool(b["ci95"][0] > cr["cost_large_pp"]), "per_dataset": stat.per_dataset(d),
                        "removed_share": float(np.asarray(r["removed"][a])[:, i, 0].sum() / max(m, 1.0))}
    # the pairs, read as in S5r, for every division of the row
    pairs = []
    for p in plan["pairs"]:
        row = {k: p[k] for k in ("scenario", "group", "U_node", "M_node", "U", "M", "col", "r_cell", "area_U", "area_M")}
        row["sizes"] = {}
        for size in SIZES:
            pts = {}
            for c, t in points:
                i, u, m = times.index(t), f"{c}__{p['cells']['U']}", f"{c}__{p['cells']['M']}"
                d_is = loss[m]["is"][:, i] - loss[u]["is"][:, i]
                is_ = stat.both(d_is)
                e = {}
                for r in READINGS:
                    d = loss[m][size + r][:, i] - loss[u][size + r][:, i]
                    full, cost = stat.both(d), stat.both(d - d_is)
                    q1, q2 = J.equal_within(full["ci95"], cr["q1_margin_pp"]), J.at_most(cost["ci95"], cr["q2_tol_pp"])
                    cause = None
                    if q2 == "above":
                        cause = "leakage"
                    elif q1 == "different":
                        cause = "M_better" if full["mean"] < 0 else (
                            "ideal_sensing" if J.equal_within(is_["ci95"], cr["q1_margin_pp"]) == "different"
                            and is_["mean"] > 0 else "leakage")
                    e["nu" if r else "static"] = {"diff_pp": full, "cost_diff_pp": cost, "q1": q1, "q2": q2, "cause": cause}
                pts[f"{c}|{t}"] = e
            v = [x for e in pts.values() for x in e.values()]
            row["sizes"][size] = {
                "points": pts, "Q1": R.combine([x["q1"] for x in v], "equal", "different"),
                "Q2": R.combine([x["q2"] for x in v], "at_most", "above"),
                "fails_by_leakage": any(x["cause"] == "leakage" for x in v),
                "largest_cost_diff_pp": max(x["cost_diff_pp"]["mean"] for x in v)}
        # area of a sense amplifier per segment, the same in both designs, at which cells plus amplifiers reach r_max
        row["amplifier_area_um2"] = {s: CFG["segments"][s]["cells"] * (cr["r_max"] * p["area_U"] - p["area_M"])
                                     / (1.0 - cr["r_max"]) for s in CFG["read_sizes"]}
        row["ratio_with_amplifiers"] = {
            s: {f"{a:g}": (CFG["segments"][s]["cells"] * p["area_M"] + a) / (CFG["segments"][s]["cells"] * p["area_U"] + a)
                for a in CFG["amplifier_areas_um2"]} for s in CFG["read_sizes"]}
        pairs.append(row)
    keys = sorted({f"{r['scenario']}|{r['group'].split('|')[2]}" for r in pairs})
    read, labels = {}, {}
    for size in SIZES:
        read[size] = {}
        for k in keys + ["all"]:
            rs = [r for r in pairs if k in ("all", f"{r['scenario']}|{r['group'].split('|')[2]}")]
            s = [r["sizes"][size] for r in rs]
            read[size][k] = {
                "pairs": len(s), "fail_by_leakage": sum(x["fails_by_leakage"] for x in s),
                "Q1": {o: sum(x["Q1"] == o for x in s) for o in ("equal", "open", "different")},
                "Q2": {o: sum(x["Q2"] == o for x in s) for o in ("at_most", "open", "above")},
                "largest_cost_diff_pp": summary(x["largest_cost_diff_pp"] for x in s)}
            if size in CFG["read_sizes"] and k != "all":
                n = read[size][k]["fail_by_leakage"]
                labels[f"Q1s|{size}|{k}"] = "NO_PAIR_FAILS" if n == 0 else f"PAIRS_FAIL_{n}"
        read[size]["cost"] = {}
        for c, t in points:
            for r in READINGS:
                cs = [e["points"][f"{c}|{t}"][size + r] for e in cells.values()]
                read[size]["cost"][f"{c}|{t}|{'nu' if r else 'static'}"] = {
                    "cost_pp": summary(x["cost_pp"] for x in cs), "above_large": sum(x["above_large"] for x in cs),
                    "at_most": sum(x["at_most"] == "at_most" for x in cs)}
    ok = [s for s in CFG["read_sizes"] if read[s]["all"]["fail_by_leakage"] == 0]
    labels["Q1s|largest_segment_without_a_failing_pair"] = ok[0] if ok else "NONE"
    labels["Q2s|cells_above_1pp"] = {s: max(v["above_large"] for v in read[s]["cost"].values()) for s in ["row"] + CFG["read_sizes"]}
    # gate
    r1 = {"jobs": len(res), "values": sum(r["r1s"]["values"] for r in res.values()),
          "failed": sorted(n for n, r in res.items() if not r["r1s"]["pass"])}
    r1["pass"] = not r1["failed"]
    old = {(p["scenario"], p["group"], p["U_node"], p["M_node"]): p for p in
           json.loads((S5R / "decision.json").read_text())["sources"][CFG["source"]]["pairs"]}
    dev, bad = 0.0, []
    for r in pairs:
        o, mine = old[(r["scenario"], r["group"], r["U_node"], r["M_node"])], r["sizes"]["row"]
        if (o["Q1r"], o["Q2r"], o["fails_by_leakage"]) != (mine["Q1"], mine["Q2"], mine["fails_by_leakage"]):
            bad.append([r["scenario"], r["group"]])
        for c, t in points:
            for a, b in (("xt", "static"), ("xt_nu", "nu")):
                x = o["conditions"][c]["points"][f"{t}|1"]["arms"][a]
                for f in ("diff_pp", "cost_diff_pp"):
                    y = mine["points"][f"{c}|{t}"][b][f]
                    dev = max(dev, abs(x[f]["mean"] - y["mean"]), *(abs(p - q) for p, q in zip(x[f]["ci95"], y["ci95"])))
    r2 = {"pairs": len(pairs), "readings_that_differ": bad, "largest_deviation_pp": dev,
          "pass": bool(not bad and dev <= 1e-9), "note": "the undivided row against the decision of S5r"}
    if smoke:
        r2.update({"pass": True, "note": "not read on a smoke run: other units"})
    r5 = {"changed": [f for f, h in plan["inputs"].items() if sha256_file(ROOT / f) != h]}
    r5["pass"] = not r5["changed"]
    gate = {"R0s": {"pass": all(plan["R0s"].values())}, "R1s": r1, "R2s": r2, "R4s": r4s(plan, smoke), "R5s": r5}
    gate["pass"] = bool(all(v["pass"] for v in gate.values()))
    write_json(run / "decision.json", {
        "gate": gate, "labels": labels if gate["pass"] and not smoke else {}, "labels_if_gate_passed": labels, "read": read,
        "amplifiers_per_row": {s: {d: -(-n // CFG["segments"][s]["cells"]) for d, n in
                                   (("iris", 4), ("wine", 13), ("breast_cancer", 30), ("digits", 64), ("synthetic", 20))}
                               for s in CFG["read_sizes"]},
        "pairs_at_most_r_max": {s: {f"{a:g}": sum(r["ratio_with_amplifiers"][s][f"{a:g}"] <= cr["r_max"] for r in pairs)
                                    for a in CFG["amplifier_areas_um2"]} for s in CFG["read_sizes"]},
        "amplifier_area_um2": {s: summary(r["amplifier_area_um2"][s] for r in pairs) for s in CFG["read_sizes"]},
        "pairs": pairs, "cells": cells, "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(json.dumps({"gate": {k: v["pass"] if isinstance(v, dict) else v for k, v in gate.items()}, "labels": labels}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    sub.add_parser("init").add_argument("--smoke", action="store_true")
    p = sub.add_parser("run")
    p.add_argument("--run", required=True)
    p.add_argument("--budget-min", type=float, default=70.0)
    sub.add_parser("decide").add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
