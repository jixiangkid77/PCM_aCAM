"""S6c: unconstrained bounds held by the PCM of the cell (protocol: experiments/S6c_protocol.md).

A row uses only the bounds on its path. So far the other bounds were taken as bypassed: never violated, pull-down off.
The 6T2M cell has no bypass, so an unused bound has to be stored: a lower bound as the lowest conductance, an upper
bound as a high one, G_open, that keeps the divider node up for every input. Here every unconstrained upper bound has
its own transistor instance and its own PCM draws, G_open is varied, and the forests are evaluated with ideal sensing
and with the match-line leakage in segments of 16 cells. The constrained bounds are those of S5r and S6a (functions
imported, unchanged), on the same draws; with the bypass the counts must be those that S6a stored.

    python experiments/S6c_stored_wildcards.py init [--smoke]                                  # prints results/S6c_<stamp>
    python experiments/S6c_stored_wildcards.py run --run results/S6c_<stamp> --budget-min 70   # repeat until complete
    python experiments/S6c_stored_wildcards.py decide --run results/S6c_<stamp>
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
from typing import Dict, List, Optional, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S6a_segmented_rows as S  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.pcm_model import apply_drift_and_read_noise, apply_programming_noise, drift_coefficients  # noqa: E402

R, J, N, E4, E5 = S.R, S.J, S.N, S.E4, S.E5
CFG = json.loads((ROOT / "experiments" / "S6c_config.json").read_text())
S5R, S6A = ROOT / CFG["s5r_run"], ROOT / CFG["s6a_run"]
G_WINDOW = 25.0                                            # uS, top of the PCM window
LSB = 1.0 / 15.0
CLAMPS, DRIFTS, G_OPEN = list(CFG["input_clamp_lsb"]), list(CFG["drift"]), [float(g) for g in CFG["g_open_us"]]
SENSING = ("ideal", CFG["segment"])
OPEN_ARMS = [f"{d}|{g:g}" for d in DRIFTS for g in G_OPEN]
ARMS = [f"{s}|{c}|{o}" for s in SENSING for c in CLAMPS for o in ["bypass"] + OPEN_ARMS]
FILES = ["experiments/S6c_config.json", "experiments/S6c_stored_wildcards.py"] + list(S.FILES)
CONDITIONS = R.CONDITIONS


# ----------------------------------------------------------------------------------------------- unconstrained bounds
def open_upper(rows, n_feat: int) -> Tuple[np.ndarray, np.ndarray]:
    """Row and feature of every upper bound that no constraint of the forest uses."""
    free = np.ones((rows.row_ncons.size, n_feat), dtype=bool)
    row = np.repeat(np.arange(rows.row_ncons.size), rows.row_ncons)
    up = rows.cons_kind == 1
    free[row[up], rows.cons_feat[up]] = False
    return np.nonzero(free)


def open_draws(cfg4: dict, unit: tuple, k: int, n: int) -> dict:
    """Transistor instance and PCM draws of the k unconstrained upper bounds of a forest (a stream of its own)."""
    ds, split, seed = unit
    rng = np.random.default_rng([cfg4["base_seed"], list(cfg4["datasets"]).index(ds), split, seed, CFG["rng_stream"]])
    return {"idx": rng.integers(1, n + 1, k), "prog": rng.standard_normal(k), "nu": rng.standard_normal(k),
            "read": rng.standard_normal((len(cfg4["times_inference_s"]), k))}


def open_state(z: dict, p, t_idx: int, t_inf: float, drift: str) -> np.ndarray:
    """Conductance at D now over its nominal value right after programming: the relative statistics of the 25 uS
    state; drift 'set' has a drift exponent of zero."""
    g = np.full(z["prog"].size, G_WINDOW)
    g_prog = apply_programming_noise(g, z["prog"], p)
    if t_inf == 0:
        return g_prog / G_WINDOW
    nu = drift_coefficients(g, z["nu"], p) if drift == "window" else np.zeros(g.size)
    return apply_drift_and_read_noise(g_prog, nu, t_inf, z["read"][t_idx], p) / G_WINDOW


# ----------------------------------------------------------------------------------------------- one unit
def evaluate_unit(ctx: dict, cm_p, cm_r, job: dict, unit: tuple, out: Dict[str, list], refs: dict) -> Tuple[int, int]:
    """Correct and changed predictions and matched rows of every arm at every time for one forest and device seed."""
    cfg4 = ctx["cfg4"]
    p, rep = E5.pcm_setup(cfg4)
    read = None if job["read"] is None else tuple(job["read"])
    temps = tuple(J.temp_of(t) for t in job["pair"])
    ds, split, seed = unit
    b = N.bundle(ds, split, cfg4["bits"])
    theta, kind, rows, x_in, y = b["theta"], b["kind"], b["rows"], b["x"], b["y"]
    n_feat, n_rows = x_in.shape[1], rows.row_ncons.size
    analog = np.round(theta * 15).astype(int) <= job["top"]
    if (ds, split) not in refs:
        refs[(ds, split)] = J.predict(b, np.where(analog, theta, R.X_DIGITAL))
    ref = refs[(ds, split)]
    draws, idx = J.unit_draws(ctx, ds, split, seed, theta.size, job["n"], job["replicas"])
    g_t, _ = J.program(cm_p, theta, kind, idx, read)
    w_row, w_feat = open_upper(rows, n_feat)
    k = w_row.size
    z = open_draws(cfg4, unit, k, job["n"])
    w_id = np.full((n_rows, n_feat), -1)
    w_id[w_row, w_feat] = np.arange(k)
    seg, cells = S.segment_of(n_feat, CFG["segment"])
    tl = list(cfg4["times_inference_s"])
    ones, every = np.ones(k, dtype=int), np.ones(k, dtype=bool)
    for tlab in CFG["grid"]["times"]:
        ti, t_inf = tl.index(tlab), float(cfg4["times_inference_s"][tlab])
        g_now, a_hat = J.pcm_state(g_t, draws, CFG["grid"]["noise"], ti, t_inf, p, rep, temps)
        th = np.where(analog, J.read_x(cm_r, g_now, theta, kind, idx, job["node"], a_hat, read), R.X_DIGITAL)
        lo, up, w0 = R.leak_states(cm_r, g_now, theta, idx, job["node"], a_hat, read, analog)
        thr = S.thresholds(cells, w0)
        state = {d: open_state(z, p, ti, t_inf, d) for d in DRIFTS}
        bound, leak = {}, {}                          # input-referred bound and leakage state of the stored bounds
        for d in DRIFTS:
            for g in G_OPEN:
                g_w, th_w = g * state[d], np.full(k, (g - cm_r.g_lo) / (cm_r.g_hi - cm_r.g_lo))
                t = np.full((n_rows, n_feat), np.inf)
                t[w_row, w_feat] = J.read_x(cm_r, g_w, th_w, ones, z["idx"], job["node"], a_hat, read)
                bound[f"{d}|{g:g}"] = t
                leak[f"{d}|{g:g}"] = R.leak_states(cm_r, g_w, th_w, z["idx"], job["node"], a_hat, read, every)[1]
        for clamp in CLAMPS:
            c = CFG["input_clamp_lsb"][clamp]
            x = x_in if c is None else np.minimum(x_in, c * LSB)
            m_v = R.violation_match(x, rows, th)
            _, _, (ni, ri), (pair, kk, ww) = R.crosstalk_match(x, rows, th, m_v, lo, up, n_feat, w0)
            base = S.segment_sums(pair, rows.cons_feat[kk], ww, ri.size, seg, cells, w0)

            def record(sensing: str, open_: str, m: np.ndarray) -> None:
                pred = R.predict_match(b, m)
                out.setdefault(f"{sensing}|{clamp}|{open_}", []).append(
                    [tlab, int(np.sum(pred == y)), int(np.sum(pred != ref)), int(m.sum())])

            record("ideal", "bypass", m_v)
            fail = (base >= thr).any(axis=1)
            m = m_v.copy()
            m[ni[fail], ri[fail]] = False
            record(CFG["segment"], "bypass", m)
            for arm in OPEN_ARMS:
                margin = bound[arm][ri] - x[ni]                          # matched pairs x features; inf where constrained
                hold = (margin >= 0).all(axis=1)
                m = m_v.copy()
                m[ni[~hold], ri[~hold]] = False
                record("ideal", arm, m)
                q, f = np.nonzero((margin < leak[arm].st.u_cut) & hold[:, None])
                sums = base
                if q.size:
                    w = leak[arm].leak(w_id[ri[q], f], x[ni[q], f], margin[q, f])
                    sums = base + np.bincount(q * cells.size + seg[f], weights=w - w0,
                                              minlength=ri.size * cells.size).reshape(ri.size, cells.size)
                bad = (sums >= thr).any(axis=1)
                m = m.copy()
                m[ni[bad], ri[bad]] = False
                record(CFG["segment"], arm, m)
    return int(y.size), int(np.sum(ref == y))


def lower_open(cm_r, job: dict, a_hat: float) -> Dict[str, dict]:
    """Unconstrained lower bounds: over the instances of the read pool, the largest leakage weight at the smallest
    input (0) with a stored conductance g and the share of the instances whose bound lies above that input. The
    curvature of the PCM read is that of the lowest level of the window (theta = 0), not extrapolated below it."""
    read = None if job["read"] is None else tuple(job["read"])
    idx = np.arange(1, job["n"] + 1)
    out = {}
    for g in CFG["lower_open_us"]:
        gg, th = np.full(idx.size, a_hat * g), np.zeros(idx.size)
        lo, _, w0 = R.leak_states(cm_r, gg, th, idx, job["node"], a_hat, read, np.ones(idx.size, bool))
        xe = J.read_x(cm_r, gg, th, np.zeros(idx.size, int), idx, job["node"], a_hat, read)
        w = lo.leak(np.arange(idx.size), np.zeros(idx.size), -xe)
        out[f"{g:g}"] = {"largest_weight": float(w.max()), "w0": w0, "violated": float(np.mean(xe >= 0))}
    return out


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
    units, times = [tuple(u) for u in job["units"]], CFG["grid"]["times"]
    res = {k: job[k] for k in ("name", "cell", "condition", "ks", "col", "read", "node", "pair", "top", "n")}
    res.update(files)
    acc: Dict[str, list] = {}
    refs: dict = {}
    n_test, c_ref = zip(*[evaluate_unit(ctx, cm_p, cm_r, job, u, acc, refs) for u in units])
    res.update({"units": [list(u) for u in units], "times": times, "n_test": list(n_test), "c_ref": list(c_ref)})
    for i, f in ((1, "correct"), (2, "changed"), (3, "matched")):
        res[f] = {arm: np.array([v[i] for v in acc[arm]]).reshape(len(units), len(times)).tolist() for arm in ARMS}
    res["lower_open"] = {t: lower_open(cm_r, job, 1.0 if t == "t0" else E4.a_uniform(
        float(ctx["cfg4"]["times_inference_s"][t]), E5.pcm_setup(ctx["cfg4"])[0].t0)) for t in times}
    # R1c: with the bypass and the full input range, the counts that S6a stored
    old = json.loads((S6A / "jobs" / f"{job['name']}.json").read_text())
    iu = [old["units"].index(list(u)) for u in units]
    it, js = [old["grid"]["times"].index(t) for t in times], [old["grid"]["noise"].index(CFG["grid"]["noise"])]
    values = differ = 0
    for f in ("correct", "changed"):
        for mine, theirs in (("ideal|full|bypass", "is"), (f"{CFG['segment']}|full|bypass", CFG["segment"])):
            v = np.asarray(old[f][theirs])[np.ix_(iu, it, js)][..., 0]
            values += v.size
            differ += int(np.sum(v != np.asarray(res[f][mine])))
    same = all(old[k] == res[k] for k in ("sha_p", "sha_instrument"))
    res["r1c"] = {"values": values, "differ": differ, "same_files": same, "pass": bool(differ == 0 and same)}
    # R2c: a higher conductance never loses a row that a lower one keeps (ideal sensing)
    worst = 0
    for c in CLAMPS:
        for d in DRIFTS:
            m = [np.asarray(res["matched"][f"ideal|{c}|{d}|{g:g}"]) for g in G_OPEN] + [np.asarray(res["matched"][f"ideal|{c}|bypass"])]
            worst = min([worst] + [int((b - a).min()) for a, b in zip(m[:-1], m[1:])])
    res["r2c"] = {"smallest_step": worst, "pass": bool(worst >= 0)}
    res["elapsed_s"] = round(time.time() - t0, 1)
    write_json(out.with_suffix(".tmp"), res, indent=None)
    os.replace(out.with_suffix(".tmp"), out)
    return {"name": job["name"], "elapsed_s": res["elapsed_s"], "pass": res["r1c"]["pass"] and res["r2c"]["pass"]}


# ----------------------------------------------------------------------------------------------- init, run
def input_files() -> List[Path]:
    return [S5R / "plan.json", S5R / "independent_check.json", S6A / "plan.json", S6A / "decision.json",
            S6A / "independent_check.json"]


def phase_init(args) -> int:
    smoke, sm = bool(args.smoke), CFG["smoke"]
    r0 = {"s5r_independent_check": bool(json.loads((S5R / "independent_check.json").read_text())["pass"]),
          "s6a_gate": bool(json.loads((S6A / "decision.json").read_text())["gate"]["pass"]),
          "s6a_independent_check": bool(json.loads((S6A / "independent_check.json").read_text())["pass"]),
          "bootstrap_as_s6a": CFG["bootstrap"] == S.CFG["bootstrap"]}
    if not all(r0.values()):
        raise SystemExit(f"R0c fails: {r0}")
    old = R.plan_of(S5R)
    pairs = []
    for want in CFG["pairs"][:sm["pairs"] if smoke else None]:
        ps = [q for q in old["sources"][CFG["source"]] if (q["U"], q["M"]) == (want["U"], want["M"])]
        pairs.append({k: ps[0][k] for k in ("scenario", "group", "U_node", "M_node", "U", "M", "col", "r_cell", "cells")}
                     | {"groups": [f"{q['scenario']}|{q['group']}" for q in ps]})
    cells = {c for q in pairs for c in q["cells"].values()}
    run = make_run_dir(ROOT / "results", "S6c", smoke)
    (run / "jobs").mkdir()
    jobs = []
    for j in old["jobs"]:
        if j["cell"] not in cells or (smoke and j["condition"] not in sm["conditions"]):
            continue
        units = [u for u in j["units"] if u[2] < (sm if smoke else CFG)["device_seeds"]]
        if smoke:
            units = [u for u in units if u[0] in sm["datasets"] and u[1] in sm["split_seeds"]]
        jobs.append({k: j[k] for k in ("name", "cell", "condition", "ks", "key", "node", "col", "read", "top", "n", "pair",
                                       "pool_p", "instrument", "replicas")}
                    | {"units": units, "out": str((run / "jobs" / f"{j['name']}.json").relative_to(ROOT))})
    totals = {"pairs": len(pairs), "cells": len(cells), "jobs": len(jobs)}
    if not smoke and totals != CFG["expected_totals"]:
        raise SystemExit(f"the totals differ from the plan: {totals}")
    write_json(run / "plan.json", {"pairs": pairs, "jobs": jobs, "totals": totals, "R0c": r0,
                                   "inputs": {str(f.relative_to(ROOT)): sha256_file(f) for f in input_files()}}, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6c", "smoke": smoke, "totals": totals,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in dict.fromkeys(FILES)}}, indent=1)
    print(run.relative_to(ROOT))
    return 0


def todo_of(run: Path, plan: dict) -> List[dict]:
    return [{"run": str(run), "job": j["name"]} for j in plan["jobs"] if not (ROOT / j["out"]).exists()]


def phase_run(args) -> int:
    """No job starts after the budget; running jobs finish; the next segment resumes."""
    run = ROOT / args.run
    log, plan = make_logger(run / "run.log"), plan_of(run)
    R.plan_of(S5R)                                   # read once, before the workers are forked
    t0, budget, todo = time.time(), args.budget_min * 60.0, todo_of(run, plan)
    log(f"run: start, {len(todo)} jobs to do (budget {args.budget_min} min)")
    it, pending = iter(todo), set()
    with ProcessPoolExecutor(max_workers=CFG["workers"], mp_context=multiprocessing.get_context("fork")) as ex:
        while True:
            while len(pending) < CFG["workers"] and time.time() - t0 < budget:
                t = next(it, None)
                if t is None:
                    break
                pending.add(ex.submit(job_fn, t))
            if not pending:
                break
            fin, pending = wait(pending, return_when=FIRST_COMPLETED)
            for f in fin:
                r = f.result()
                log(f"  {r['name']}: {r['elapsed_s']} s, R1c and R2c {r.get('pass')}")
    left = len(todo_of(run, plan))
    log(f"run: {'complete' if not left else f'left {left}'} ({time.time() - t0:.0f} s)")
    return 0


# ----------------------------------------------------------------------------------------------- decide
def phase_decide(args) -> int:
    run = ROOT / args.run
    smoke, plan, cr = run.name.endswith("_smoke"), plan_of(run), CFG["criteria"]
    if todo_of(run, plan):
        raise SystemExit("not complete")
    res = {j["name"]: json.loads((ROOT / j["out"]).read_text()) for j in plan["jobs"]}
    units, times = next(iter(res.values()))["units"], CFG["grid"]["times"]
    reps = CFG["smoke"]["bootstrap_replicates"] if smoke else CFG["bootstrap"]["replicates"]
    names = list(dict.fromkeys(u[0] for u in units))
    seed = [CFG["bootstrap"]["base_seed"], 1]
    stat = {"mean": J.Stat(units, reps, seed)} | {
        d: J.Stat(units, reps, seed, tuple(n for n in names if n != d)) for d in names}
    acc = {nm: {a: 100.0 * np.asarray(r["correct"][a], float) / np.asarray(r["n_test"], float)[:, None] for a in ARMS}
           for nm, r in res.items()}
    cells, conds = {}, [c for c in CONDITIONS if any(j["condition"] == c for j in plan["jobs"])]
    for nm, r in res.items():
        e = cells.setdefault(r["cell"], {"ks": r["ks"], "col": r["col"], "points": {}})
        for i, t in enumerate(times):
            pt = e["points"][f"{r['condition']}|{t}"] = {}
            for s in SENSING:
                for c in CLAMPS:
                    ref = f"{s}|{c}|bypass"
                    pt[ref] = {"clamp_gain_pp": stat["mean"].mean(acc[nm][ref][:, i] - acc[nm][f"{s}|full|bypass"][:, i])}
                    for o in OPEN_ARMS:
                        d = acc[nm][ref][:, i] - acc[nm][f"{s}|{c}|{o}"][:, i]
                        x = {k: st.both(d) for k, st in stat.items()}
                        for v in x.values():
                            v["reading"] = J.at_most(v["ci95"], cr["added_loss_pp"])
                        m0, m1 = (np.asarray(r["matched"][a])[:, i] for a in (ref, f"{s}|{c}|{o}"))
                        dig = np.array([u[0] for u in units])
                        pt[f"{s}|{c}|{o}"] = {"added_loss_pp": x, "rows_lost_share": {
                            n: float((m0 - m1)[dig == n].sum() / max(m0[dig == n].sum(), 1)) for n in names}}
    labels, read = {}, {}
    for s in SENSING:
        for d in DRIFTS:
            for c in CLAMPS:
                per = {}
                for g in G_OPEN:
                    v = [(ck, pk, k, x) for ck, e in cells.items() for pk, pt in e["points"].items()
                         for k, x in pt[f"{s}|{c}|{d}|{g:g}"]["added_loss_pp"].items() if k != "mean"]
                    w = max(v, key=lambda q: q[3]["mean"])
                    per[f"{g:g}"] = {"all_at_most": all(q[3]["reading"] == "at_most" for q in v),
                                     "not_at_most": sum(q[3]["reading"] != "at_most" for q in v), "of": len(v),
                                     "largest": {"pp": w[3]["mean"], "cell": w[0], "point": w[1], "dataset": w[2]},
                                     "largest_five_dataset_mean_pp": max(pt[f"{s}|{c}|{d}|{g:g}"]["added_loss_pp"]["mean"]["mean"]
                                                                        for e in cells.values() for pt in e["points"].values())}
                ok = [g for i, g in enumerate(G_OPEN) if all(per[f"{h:g}"]["all_at_most"] for h in G_OPEN[i:])]
                read[f"{s}|{c}|{d}"] = per
                labels[f"Q1c|{s}|{c}|{d}"] = f"ENOUGH_FROM_{ok[0]:g}" if ok else "NOT_ENOUGH"
    # the two designs of a pair at the conductance of Q1c, and at the top of the window
    pairs = []
    for q in plan["pairs"]:
        row = {k: q[k] for k in ("scenario", "group", "U", "M", "col", "groups")} | {"arms": {}}
        for s in SENSING:
            for c in CLAMPS:
                for o in OPEN_ARMS:
                    pts = {}
                    for cond in conds:
                        u, m = (f"{cond}__{q['cells'][k]}" for k in ("U", "M"))
                        for i, t in enumerate(times):
                            dd = (acc[m][f"{s}|{c}|bypass"][:, i] - acc[m][f"{s}|{c}|{o}"][:, i]) - (
                                acc[u][f"{s}|{c}|bypass"][:, i] - acc[u][f"{s}|{c}|{o}"][:, i])
                            v = stat["mean"].both(dd)
                            pts[f"{cond}|{t}"] = v | {"reading": J.equal_within(v["ci95"], cr["pair_margin_pp"])}
                    row["arms"][f"{s}|{c}|{o}"] = pts
        pairs.append(row)
    for d in DRIFTS:
        for c in CLAMPS:
            lb = labels[f"Q1c|ideal|{c}|{d}"]
            if lb != "NOT_ENOUGH":
                v = [x["reading"] for r in pairs for x in r["arms"][f"ideal|{c}|{d}|{lb.split('_')[-1]}"].values()]
                labels[f"Q2c|{c}|{d}"] = f"PAIRS_EQUAL_{sum(x == 'equal' for x in v)}/{len(v)}"
    r1 = {"values": sum(r["r1c"]["values"] for r in res.values()), "failed": sorted(n for n, r in res.items() if not r["r1c"]["pass"])}
    r2 = {"failed": sorted(n for n, r in res.items() if not r["r2c"]["pass"])}
    r5 = {"changed": [f for f, h in plan["inputs"].items() if sha256_file(ROOT / f) != h]}
    gate = {"R0c": {"pass": all(plan["R0c"].values())}, "R1c": r1 | {"pass": not r1["failed"]},
            "R2c": r2 | {"pass": not r2["failed"]}, "R5c": r5 | {"pass": not r5["changed"]}}
    gate["pass"] = bool(all(v["pass"] for v in gate.values()))
    low = {}
    for r in res.values():
        for t, e in r["lower_open"].items():
            for g, v in e.items():
                o = low.setdefault(g, {"largest_weight_over_w0": 0.0, "largest_weight": 0.0, "largest_violated_share": 0.0})
                o["largest_weight"] = max(o["largest_weight"], v["largest_weight"])
                o["largest_weight_over_w0"] = max(o["largest_weight_over_w0"], v["largest_weight"] / v["w0"])
                o["largest_violated_share"] = max(o["largest_violated_share"], v["violated"])
    write_json(run / "decision.json", {"gate": gate, "labels": labels if gate["pass"] and not smoke else {},
                                       "labels_if_gate_passed": labels, "read": read, "lower_open": low, "pairs": pairs,
                                       "cells": cells, "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(json.dumps({"gate": {k: v["pass"] if isinstance(v, dict) else v for k, v in gate.items()}, "labels": labels,
                      "lower_open": low}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    sub.add_parser("init").add_argument("--smoke", action="store_true")
    q = sub.add_parser("run")
    q.add_argument("--run", required=True)
    q.add_argument("--budget-min", type=float, default=70.0)
    sub.add_parser("decide").add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
