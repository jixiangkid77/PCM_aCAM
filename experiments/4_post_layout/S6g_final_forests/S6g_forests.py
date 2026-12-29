"""S6g: forests on the final cells of S6d (protocol: experiments/S6g_protocol.md).

The programming, PCM state, input-referred bounds, leakage weights, segments and stored unconstrained bounds are those of
S5j, S5r, S6a and S6c, with the replica supply rule of S6d (S6_replica_rule.py). All arms use the same draws.

    python experiments/S6g_forests.py init --selection results/S6d_<baseline>_<form>_<stamp> [--selection ...] [--smoke]
    python experiments/S6g_forests.py run --run results/S6g_<stamp> --budget-min 70          # repeat until complete
    python experiments/S6g_forests.py decide --run results/S6g_<stamp>
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S6_final_cells as FC  # noqa: E402
import S6_replica_rule as RULE  # noqa: E402
import S6c_stored_wildcards as W  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

J, R, S = W.J, W.R, W.S
N, E4, E5, Q = J.N, J.E4, J.E5, J.Q
RULE.install(J, R, S)
CFG = json.loads((ROOT / "experiments" / "S6g_config.json").read_text())
FILES = ["experiments/S6g_config.json", "experiments/S6g_forests.py", "experiments/S6_replica_rule.py",
         "experiments/S6_final_cells.py", "experiments/S6c_stored_wildcards.py", "experiments/S6a_segmented_rows.py",
         "experiments/S5r_row_leakage.py", "experiments/S5r_instrument.py", "experiments/S5j_system.py"]
S5R, S6A = ROOT / CFG["s5r_run"], ROOT / CFG["s6a_run"]
R.CFG["pool_sources"], R.CFG["instrument_sources"] = list(CFG["pool_sources"]), list(CFG["instrument_sources"])
CONDITIONS = R.CONDITIONS
G_OPEN = [float(g) for g in CFG["g_open_us"]]
OPEN = ["bypass"] + [f"{g:g}" for g in G_OPEN]
SENSING = ["ideal"] + list(CFG["segments"])


def arms_of(cond: str) -> List[str]:
    return [f"{s}|{o}" for s in (["ideal"] if cond == "signoff" else SENSING) for o in OPEN]


# ----------------------------------------------------------------------------------------------- unconstrained bounds
def open_lower(rows, n_feat: int) -> tuple:
    """(row, feature) of the lower bounds that no split of the row sets."""
    free = np.ones((rows.row_ncons.size, n_feat), dtype=bool)
    row = np.repeat(np.arange(rows.row_ncons.size), rows.row_ncons)
    lo = rows.cons_kind == 0
    free[row[lo], rows.cons_feat[lo]] = False
    return np.nonzero(free)


def lower_draws(cfg4: dict, unit: tuple, k: int, n: int) -> dict:
    """Transistor instance and programming draw of the k unconstrained lower bounds (a stream of its own)."""
    ds, split, seed = unit
    rng = np.random.default_rng([cfg4["base_seed"], list(cfg4["datasets"]).index(ds), split, seed, CFG["rng_stream_lower"]])
    return {"idx": rng.integers(1, n + 1, k), "prog": rng.standard_normal(k)}


def off_sums(w: np.ndarray, row: np.ndarray, seg: np.ndarray, shape: tuple, w0: float) -> np.ndarray:
    """Per row and segment: what the bounds with the weights w add to w0 each."""
    return np.bincount(row * shape[1] + seg, weights=w - w0, minlength=shape[0] * shape[1]).reshape(shape)


# ----------------------------------------------------------------------------------------------- one unit
def evaluate_unit(ctx: dict, cm_p, cm_r, job: dict, unit: tuple, out: Dict[str, list], refs: dict) -> tuple:
    """Correct and changed predictions and matched rows of every arm at every time for one forest and device seed."""
    cfg4 = ctx["cfg4"]
    p, rep = E5.pcm_setup(cfg4)
    read = None if job["read"] is None else tuple(job["read"])
    temps = tuple(J.temp_of(t) for t in job["pair"])
    ds, split, seed = unit
    b = N.bundle(ds, split, cfg4["bits"])
    theta, kind, rows, x, y = b["theta"], b["kind"], b["rows"], b["x"], b["y"]
    n_feat, n_rows = x.shape[1], rows.row_ncons.size
    analog = np.round(theta * 15).astype(int) <= job["top"]
    if (ds, split) not in refs:
        refs[(ds, split)] = J.predict(b, np.where(analog, theta, R.X_DIGITAL))
    ref = refs[(ds, split)]
    draws, idx = J.unit_draws(ctx, ds, split, seed, theta.size, job["n"], job["replicas"])
    g_t, _ = J.program(cm_p, theta, kind, idx, read)
    w_row, w_feat = W.open_upper(rows, n_feat)
    k = w_row.size
    z = W.open_draws(cfg4, unit, k, job["n"])
    w_id = np.full((n_rows, n_feat), -1)
    w_id[w_row, w_feat] = np.arange(k)
    l_row, l_feat = open_lower(rows, n_feat)
    zl = lower_draws(cfg4, unit, l_row.size, job["n"])
    g_low = np.maximum(W.apply_programming_noise(np.full(l_row.size, float(CFG["g_lower_us"])), zl["prog"], p), 1e-3)
    sense = job["condition"] != "signoff"                    # the sign-off pair has no leakage instrument
    tl = list(cfg4["times_inference_s"])
    ones, every = np.ones(k, dtype=int), np.ones(k, dtype=bool)
    for tlab in CFG["grid"]["times"]:
        ti, t_inf = tl.index(tlab), float(cfg4["times_inference_s"][tlab])
        g_now, a_hat = J.pcm_state(g_t, draws, CFG["grid"]["noise"], ti, t_inf, p, rep, temps)
        th = np.where(analog, J.read_x(cm_r, g_now, theta, kind, idx, job["node"], a_hat, read), R.X_DIGITAL)
        m_v = R.violation_match(x, rows, th)

        def record(arm: str, m: np.ndarray) -> None:
            pred = R.predict_match(b, m)
            out.setdefault(arm, []).append([tlab, int(np.sum(pred == y)), int(np.sum(pred != ref)), int(m.sum())])

        if sense:
            lo, up, w0 = R.leak_states(cm_r, g_now, theta, idx, job["node"], a_hat, read, analog)
            _, _, (ni, ri), (pair, kk, ww) = R.crosstalk_match(x, rows, th, m_v, lo, up, n_feat, w0)
            seg = {s: S.segment_of(n_feat, s) for s in CFG["segments"]}
            base = {s: S.segment_sums(pair, rows.cons_feat[kk], ww, ri.size, *seg[s], w0) for s in seg}
            thr = {s: S.thresholds(seg[s][1], w0) for s in seg}
        else:
            ni, ri = np.nonzero(m_v)
        # unconstrained lower bounds: programming noise, uniform drift; their weight at the smallest input
        a_u = 1.0 if t_inf == 0 else E4.a_uniform(t_inf, p.t0)
        g_l, th_l, zero = a_u * g_low, np.zeros(l_row.size), np.zeros(l_row.size, int)
        x_l = J.read_x(cm_r, g_l, th_l, zero, zl["idx"], job["node"], a_hat, read)
        t_l = np.full((n_rows, n_feat), -np.inf)
        t_l[l_row, l_feat] = np.where(np.isfinite(x_l), x_l, -np.inf)
        if sense:
            ll = R.leak_states(cm_r, g_l, th_l, zl["idx"], job["node"], a_hat, read, np.ones(l_row.size, bool))[0]
            w_l = ll.leak(np.arange(l_row.size), np.zeros(l_row.size), np.maximum(-t_l[l_row, l_feat], 0.0))
        for o in OPEN:
            hold, m = np.ones(ri.size, bool), m_v
            if o != "bypass":
                g = float(o)
                g_w = g * W.open_state(z, p, ti, t_inf, "window")
                th_w = np.full(k, (g - cm_r.g_lo) / (cm_r.g_hi - cm_r.g_lo))
                t = np.full((n_rows, n_feat), np.inf)
                t[w_row, w_feat] = J.read_x(cm_r, g_w, th_w, ones, z["idx"], job["node"], a_hat, read)
                margin = t[ri] - x[ni]                       # matched pairs x features; inf where constrained
                hold = (margin >= 0).all(axis=1) & (x[ni] >= t_l[ri]).all(axis=1)
                m = m_v.copy()
                m[ni[~hold], ri[~hold]] = False
            record(f"ideal|{o}", m)
            if not sense:
                continue
            add = None
            if o != "bypass":
                # every stored bound with the off current of its own pull-down; those within the cut of the input with
                # their weight there (the rule of S5r for constrained bounds)
                leak = R.leak_states(cm_r, g_w, th_w, z["idx"], job["node"], a_hat, read, every)[1]
                w_off = leak.st.chain.w(z["idx"], np.zeros(k))
                q, f = np.nonzero((margin < leak.st.u_cut) & hold[:, None])
                add = (q, f, leak.leak(w_id[ri[q], f], x[ni[q], f], margin[q, f]) - w_off[w_id[ri[q], f]])
            for s, (sg, cells) in seg.items():
                sums = base[s]
                if add is not None:
                    q, f, w = add
                    off = off_sums(w_off, w_row, sg[w_feat], (n_rows, cells.size), w0) + off_sums(
                        w_l, l_row, sg[l_feat], (n_rows, cells.size), w0)
                    sums = sums + off[ri] + np.bincount(q * cells.size + sg[f], weights=w,
                                                        minlength=ri.size * cells.size).reshape(ri.size, cells.size)
                bad = (sums >= thr[s]).any(axis=1)
                m2 = m.copy()
                m2[ni[bad], ri[bad]] = False
                record(f"{s}|{o}", m2)
    return int(y.size), int(np.sum(ref == y))


# ----------------------------------------------------------------------------------------------- jobs
def load_cell(run: Path, job: dict, plan: dict) -> tuple:
    """R.load_cell with the pools of the selections; for the sign-off pair both models from pools."""
    R.CFG["pool_sources"] = list(CFG["pool_sources"]) + [s for s in plan["selections"] if s not in CFG["pool_sources"]]
    if job["condition"] != "signoff":
        return R.load_cell(run, job, plan)
    ctx = J.load_ctx()
    hw = R.hw_of(job["ks"])
    cfg_c = N.cell_cfg_of(ctx["cfg4"], ctx["e3b"], tuple(job["key"]), job["n"])
    cms, files = [], {}
    for side, tag in zip(("p", "r"), job["pair"]):
        f = R.find("pools", hw, tag, run)
        ok, sha = R.pool_ok(f)
        if not ok:
            raise RuntimeError(f"{f}: the pool fails its record")
        cms.append(E4.CellModel(N.load_pools(f), cfg_c, R.DESIGN, "6T2M"))
        files |= {f"pool_{side}": str(f.relative_to(ROOT)), f"sha_{side}": sha}
    return ctx, cms[0], cms[1], files, None, None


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
    out = run / "jobs" / f"{job['name']}.json"
    if out.exists():
        return {"name": job["name"], "elapsed_s": 0.0}
    t0 = time.time()
    ctx, cm_p, cm_r, files, _, _ = load_cell(run, job, plan_of(run))
    units, times = [tuple(u) for u in job["units"]], CFG["grid"]["times"]
    res = {k: job[k] for k in ("name", "cell", "condition", "ks", "col", "read", "node", "pair", "top", "n")}
    res.update(files)
    acc: Dict[str, list] = {}
    refs: dict = {}
    n_test, c_ref = zip(*[evaluate_unit(ctx, cm_p, cm_r, job, u, acc, refs) for u in units])
    res.update({"units": [list(u) for u in units], "times": times, "n_test": list(n_test), "c_ref": list(c_ref)})
    for i, f in ((1, "correct"), (2, "changed"), (3, "matched")):
        res[f] = {arm: np.array([v[i] for v in acc[arm]]).reshape(len(units), len(times)).tolist() for arm in arms_of(job["condition"])}
    # R1g: where S6a holds the same cell and the rule did not change, the counts are those stored
    old_f = S6A / "jobs" / f"{job['name']}.json"
    res["r1g"] = {"values": 0, "differ": 0}
    if old_f.exists() and (job["node"] == "dac_remap" or job["read"] is None):
        old = json.loads(old_f.read_text())
        iu = [old["units"].index(list(u)) for u in units]
        it, js = [old["grid"]["times"].index(t) for t in times], old["grid"]["noise"].index(CFG["grid"]["noise"])
        for f in ("correct", "changed"):
            for s in SENSING:
                v = np.asarray(old[f]["is" if s == "ideal" else s])[np.ix_(iu, it, [js])][..., 0]
                res["r1g"]["values"] += int(v.size)
                res["r1g"]["differ"] += int(np.sum(v != np.asarray(res[f][f"{s}|bypass"])))
        res["r1g"]["same_files"] = all(old[k] == res[k] for k in ("sha_p", "sha_instrument"))
        res["r1g"]["pass"] = bool(res["r1g"]["differ"] == 0 and res["r1g"]["same_files"])
    # R2g: ideal sensing without stored bounds against the evaluation of S5j on five device seeds of a split
    r2u = [u for u in units if u[1] == 0 and u[2] < 5]
    read = None if job["read"] is None else tuple(job["read"])
    ref = J.evaluate(ctx, (cm_p, cm_r, None, None), r2u, job["top"], job["node"], read, job["n"], times,
                     [CFG["grid"]["noise"]], [1.0], job["replicas"], None, tuple(J.temp_of(t) for t in job["pair"]))
    ix = [units.index(u) for u in r2u]
    differ = sum(int(np.sum(np.asarray(res[f]["ideal|bypass"])[ix] != np.asarray(ref[f])[..., 0, 0])) for f in ("correct", "changed"))
    res["r2g"] = {"values": 2 * len(r2u) * len(times), "differ": differ, "pass": bool(r2u and differ == 0)}
    res["elapsed_s"] = round(time.time() - t0, 1)
    write_json(out.with_suffix(".tmp"), res, indent=None)
    os.replace(out.with_suffix(".tmp"), out)
    return {"name": job["name"], "elapsed_s": res["elapsed_s"], "pass": res["r1g"].get("pass", True) and res["r2g"]["pass"]}


def row_fn(a: dict) -> dict:
    """R3g: full rows of a cell that S5r did not hold, in SPICE, against the sum rule (R4r of S5r)."""
    run = Path(a["run"])
    plan, name = plan_of(run), a["job"]
    out = run / "rows" / f"{name}.json"
    if out.exists():
        return {"name": name, "elapsed_s": 0.0}
    t0, job = time.time(), plan["job_of"][name]
    ctx, _, _, files, pp, ip = load_cell(run, job, plan)
    res = R.row_check(ctx, tuple(job["key"]), job["n"], pp, ip, tuple(job["pair"]), job["top"],
                      None if job["read"] is None else tuple(job["read"]), job["replicas"], R.CFG["row_check"])
    res.update({"job": name, "elapsed_s": round(time.time() - t0, 1)}, **files)
    write_json(out.with_suffix(".tmp"), res, indent=None)
    os.replace(out.with_suffix(".tmp"), out)
    return {"name": name, "elapsed_s": res["elapsed_s"]}


def build_fn(a: dict) -> dict:
    R.CFG["pool_sources"] = list(CFG["pool_sources"]) + [s for s in plan_of(Path(a["run"]))["selections"] if s not in CFG["pool_sources"]]
    return R.build_fn(a)


# ----------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    FC.PAIRS["rule"] = args.pairs
    smoke, sm = bool(args.smoke), CFG["smoke"]
    ctx = J.load_ctx()
    R.CFG["pool_sources"] = list(CFG["pool_sources"]) + list(args.selection)
    sources, cells = {}, {}
    for rel in args.selection:
        sel = ROOT / rel
        pairs = FC.final_pairs(sel)
        if smoke:
            pairs = pairs[:: max(1, len(pairs) // sm["pairs"])][:sm["pairs"]]
        cond = sorted(FC.conditions(sel, pairs), key=lambda r: r["budget_sys_over_L"])
        rows = {(r["scenario"], r["ks"], r["col"]): r for r in cond}
        for p in pairs:
            p["cells"] = {}
            for f in ("U", "M"):
                r = rows[p["scenario"], p[f], p["col"]]
                cn = R.cell_name(p[f], p["col"])
                c = cells.setdefault(cn, {"ks": p[f], "col": p["col"], "read": r["read"], "signoff": None, "b": -1.0})
                if c["read"] != r["read"]:
                    raise SystemExit(f"two read laws under one cell name: {cn}")
                if r["budget_sys_over_L"] > c["b"]:
                    c["b"], c["signoff"] = r["budget_sys_over_L"], list(FC.split_pair(r["pair"]))
                p["cells"][f] = cn
        sources[rel] = pairs
    u = R.CFG["units"]
    units = [[ds, sp, sd] for ds in (sm["datasets"] if smoke else ctx["cfg4"]["datasets"])
             for sp in (sm["split_seeds"] if smoke else u["split_seeds"]) for sd in range(sm["device_seeds"] if smoke else u["device_seeds"])]
    run = make_run_dir(ROOT / "results", "S6g", smoke)
    for d in ("jobs", "pools", "instruments", "rows"):
        (run / d).mkdir()
    jobs, pools, insts = [], {}, {}
    known = {j["ks"] for j in R.plan_of(S5R)["jobs"]}
    for cn, c in sorted(cells.items()):
        key, hw = Q.parse_ks(c["ks"]), R.hw_of(c["ks"])
        hn = N.hw_name(hw)
        for cond, (tp, tr) in dict(CONDITIONS, signoff=c["signoff"]).items():
            for tag in (tp, tr):
                f = R.find("pools", hw, tag)
                pools[f"{hn}@{tag}"] = {"hw": list(hw), "tag": tag, "file": str(f.relative_to(ROOT)) if f else None,
                                        "sha256": R.pool_ok(f)[1] if f else None}
            if cond != "signoff":
                f = R.find("instruments", hw, tr)
                insts[f"{hn}@{tr}"] = {"hw": list(hw), "tag": tr, "file": str(f.relative_to(ROOT)) if f else None,
                                       "sha256": sha256_file(f) if f else None}
            jobs.append({"name": f"{cond}__{cn}", "cell": cn, "condition": cond, "ks": c["ks"], "key": list(key), "node": key[1],
                         "col": c["col"], "read": c["read"], "top": J.TOP["W14"] if c["col"].startswith("e14") else J.TOP["W15"],
                         "n": R.I.N_INSTANCES, "pair": [tp, tr], "pool_p": f"{hn}@{tp}", "instrument": f"{hn}@{tr}",
                         "units": units, "replicas": R.CFG["replicas"]})
    rc, rows = CFG["row_check"], []
    rng = np.random.default_rng(rc["seed"])
    for fam in ("U", "M"):
        new = [j["name"] for j in jobs if j["condition"] in rc["conditions"] and j["key"][0] == fam and (smoke or j["ks"] not in known)]
        n = min(len(new), sm["row_checks"] if smoke else rc["new_cells_per_family"])
        rows += [new[i] for i in sorted(rng.choice(len(new), size=n, replace=False).tolist())] if new else []
    totals = {"pairs": {k: len(v) for k, v in sources.items()}, "cells": len(cells), "jobs": len(jobs), "pools": len(pools),
              "instruments": len(insts), "pools_to_build": sum(v["file"] is None for v in pools.values()),
              "instruments_to_build": sum(v["file"] is None for v in insts.values()), "row_checks": len(rows)}
    write_json(run / "plan.json", {"selections": list(args.selection), "sources": sources, "cells": cells, "jobs": jobs, "pools": pools,
                                   "instruments": insts, "rows": rows, "totals": totals,
                                   "inputs": FC.input_hashes(args.selection) | {f"{CFG['s6a_run']}/plan.json": sha256_file(S6A / "plan.json")}},
               indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6g", "pairs": args.pairs, "smoke": smoke, "totals": totals,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT), json.dumps(totals))
    return 0


def stage_todo(run: Path, plan: dict, stage: str) -> List[dict]:
    if stage in ("pools", "instruments"):
        R.CFG["pool_sources"] = list(CFG["pool_sources"]) + list(plan["selections"])
        return [{"run": str(run), "kind": stage, "entry": e, "where": "run"} for _, e in sorted(plan[stage].items())
                if R.find(stage, tuple(e["hw"]), e["tag"], run) is None]
    names = plan["rows"] if stage == "rows" else [j["name"] for j in plan["jobs"]]
    return [{"run": str(run), "job": n} for n in names if not (run / stage / f"{n}.json").exists()]


def phase_take_over(args) -> int:
    """Pools, instruments, jobs and row checks of earlier runs under the same plan of the step. A pool or instrument is taken
    for the same transistors and condition; a job or row check for the same entry of the plan with the same pools and
    instrument (SHA-256). The paths in a job become those that this run finds."""
    run = ROOT / args.run
    plan, cfg = plan_of(run), json.loads((run / "config_used.json").read_text())
    taken: Dict[str, dict] = {k: {} for k in ("pools", "instruments", "jobs", "rows")}
    R.CFG["pool_sources"] = list(CFG["pool_sources"]) + [s for s in plan["selections"] if s not in CFG["pool_sources"]]
    rel = lambda f: str(f.relative_to(ROOT))
    for src in args.source:
        old, src_dir = plan_of(ROOT / src), ROOT / src
        if json.loads((src_dir / "config_used.json").read_text()) != cfg:
            raise SystemExit(f"{src}: another plan of the step")
        for kind in ("pools", "instruments"):
            for k, e in plan[kind].items():
                fs = [src_dir / kind / f"{k}{x}" for x in (".npz", ".json")]
                if R.find(kind, tuple(e["hw"]), e["tag"], run) is None and all(f.exists() for f in fs):
                    for f in fs:
                        os.link(f, run / kind / f.name)
                    taken[kind][k] = {"from": src, "sha256": sha256_file(fs[0])}
        for j in plan["jobs"]:
            for kind in ("jobs", "rows"):
                f, out = src_dir / kind / f"{j['name']}.json", run / kind / f"{j['name']}.json"
                if out.exists() or not f.exists() or old["job_of"].get(j["name"]) != j or (kind == "rows" and j["name"] not in plan["rows"]):
                    continue
                r, hw = json.loads(f.read_text()), R.hw_of(j["ks"])
                new = {"pool_p": R.find("pools", hw, j["pair"][0], run)}
                if j["condition"] == "signoff":
                    new["pool_r"] = R.find("pools", hw, j["pair"][1], run)
                else:
                    new["instrument"] = R.find("instruments", hw, j["pair"][1], run)
                if any(v is None or sha256_file(v) != r["sha_" + k.replace("pool_", "")] for k, v in new.items()):
                    continue
                write_json(out, r | {k: rel(v) for k, v in new.items()}, indent=None)
                taken[kind][j["name"]] = {"from": src, "sha256": sha256_file(f)}
    write_json(run / "taken_over.json", taken, indent=1)
    print({k: f"{len(v)} taken over" for k, v in taken.items()})
    return 0


def phase_run(args) -> int:
    from S6e_lines_references import pool_map
    run, t0 = ROOT / args.run, time.time()
    log, plan = make_logger(run / "run.log"), plan_of(run)
    t_end = t0 + 60 * args.budget_min
    log(f"run: start (budget {args.budget_min} min)")
    for stage, fn in (("pools", build_fn), ("instruments", build_fn), ("jobs", job_fn), ("rows", row_fn)):
        todo = stage_todo(run, plan, stage)
        if not todo:
            continue
        log(f"run: {stage}: {len(todo)} to do")
        done = pool_map(fn, todo, CFG["workers"], t_end, log)
        if any(not r.get("pass", True) for r in done):
            raise SystemExit(f"{stage}: a check failed")
        if stage_todo(run, plan, stage):
            break
    left = {s: len(stage_todo(run, plan, s)) for s in ("pools", "instruments", "jobs", "rows")}
    log(f"run: {'complete' if not any(left.values()) else f'left {left}'} ({time.time() - t0:.0f} s)")
    return 0


def phase_decide(args) -> int:
    run = ROOT / args.run
    smoke, plan, cr = run.name.endswith("_smoke"), plan_of(run), CFG["criteria"]
    if any(stage_todo(run, plan, s) for s in ("pools", "instruments", "jobs", "rows")):
        raise SystemExit("not complete")
    res = {j["name"]: json.loads((run / "jobs" / f"{j['name']}.json").read_text()) for j in plan["jobs"]}
    units, times = next(iter(res.values()))["units"], CFG["grid"]["times"]
    reps = CFG["smoke"]["bootstrap_replicates"] if smoke else CFG["bootstrap"]["replicates"]
    stat = J.Stat(units, reps, [CFG["bootstrap"]["base_seed"], 1])
    acc = {nm: {a: 100.0 * np.asarray(v, float) / np.asarray(r["n_test"], float)[:, None] for a, v in r["correct"].items()}
           for nm, r in res.items()}
    ref = {nm: 100.0 * np.asarray(r["c_ref"], float) / np.asarray(r["n_test"], float) for nm, r in res.items()}
    points = [(c, i, t) for c in list(CONDITIONS) + ["signoff"] for i, t in enumerate(times)]
    cells = {}
    for cn, c in plan["cells"].items():
        e = cells[cn] = {"ks": c["ks"], "col": c["col"], "signoff": c["signoff"], "points": {}}
        for cond, i, t in points:
            nm = f"{cond}__{cn}"
            pt = e["points"][f"{cond}|{t}"] = {}
            for a in arms_of(cond):
                d = ref[nm] - acc[nm][a][:, i]
                pt[a] = {"loss_pp": stat.both(d) | {"per_dataset": stat.per_dataset(d)}}
                if a != "ideal|bypass":
                    x = acc[nm]["ideal|bypass"][:, i] - acc[nm][a][:, i]
                    pt[a]["added_loss_pp"] = stat.both(x) | {"per_dataset": stat.per_dataset(x)}
    selections, labels = {}, {}
    for rel, pairs in plan["sources"].items():
        d_of = json.loads((ROOT / rel / "s6d.json").read_text()) if (ROOT / rel / "s6d.json").exists() else {"baseline": "s5p", "form": "-"}
        tag, uniq = f"{d_of['baseline']}|{d_of['form']}", {}
        for p in pairs:
            q = uniq.setdefault((p["cells"]["U"], p["cells"]["M"]), {"U": p["U"], "M": p["M"], "col": p["col"], "groups": [], "arms": {}})
            q["groups"].append(f"{p['scenario']}|{p['group']}")
        for (cu, cm), q in uniq.items():
            for cond, i, t in points:
                for a in arms_of(cond):
                    d = acc[f"{cond}__{cm}"][a][:, i] - acc[f"{cond}__{cu}"][a][:, i]
                    v = stat.both(d) | {"per_dataset": stat.per_dataset(d)}
                    v["reading"] = J.equal_within(v["ci95"], cr["q1_margin_pp"])
                    q["arms"].setdefault(a, {})[f"{cond}|{t}"] = v
        rows = list(uniq.values())
        for a in arms_of("tt27"):
            for cs, what in ((list(CONDITIONS), "conditions"), (["signoff"], "signoff")):
                v = [[x for k, x in q["arms"][a].items() if k.split("|")[0] in cs] for q in rows if a in q["arms"]]
                v = [x for x in v if x]
                if v:
                    labels[f"Q1g|{tag}|{a}|{what}"] = (f"EQUAL_{sum(all(y['reading'] == 'equal' for y in x) for x in v)}/{len(v)}"
                                                      f"; M_WORSE_{sum(any(y['ci95'][1] < -cr['q1_margin_pp'] for y in x) for x in v)}"
                                                      f"; M_BETTER_{sum(any(y['ci95'][0] > cr['q1_margin_pp'] for y in x) for x in v)}")
        own = {f: sorted({q["cells"][f] for q in pairs}) for f in ("U", "M")}
        for f, cn in own.items():
            for a in arms_of("tt27"):
                if a == "ideal|bypass":
                    continue
                v = [max((cells[c]["points"][f"{cond}|{t}"][a]["added_loss_pp"] for cond, _, t in points if cond != "signoff"),
                         key=lambda z: z["ci95"][1]) for c in cn]
                labels[f"Q2g|{tag}|{a}|{f}"] = (f"AT_MOST_{sum(J.at_most(z['ci95'], cr['q2_tol_pp']) == 'at_most' for z in v)}/{len(v)}"
                                               f"; largest {max(z['mean'] for z in v):.2f} pp")
        selections[rel] = {"baseline": d_of["baseline"], "form": d_of["form"], "pairs": len(pairs), "distinct": rows, "cells": own}
    r1 = [r["r1g"] for r in res.values() if r["r1g"]["values"]]
    rows = [json.loads((run / "rows" / f"{n}.json").read_text()) for n in plan["rows"]]
    cs = [c for r in rows for c in r["cases"]]
    gate = {"R1g": {"jobs": len(r1), "values": sum(v["values"] for v in r1), "pass": all(v["pass"] for v in r1)},
            "R2g": {"values": sum(r["r2g"]["values"] for r in res.values()), "pass": all(r["r2g"]["pass"] for r in res.values())},
            "R3g": {"cells": len(rows), "rows": len(cs), "same_decision": sum(c["mismatch_model"] == c["mismatch_spice"] for c in cs)},
            "R5g": {"changed": [f for f, h in plan["inputs"].items() if sha256_file(ROOT / f) != h]}}
    gate["R3g"]["pass"] = True                               # reported: S5r gives the accuracy of the rule
    gate["R5g"]["pass"] = not gate["R5g"]["changed"]
    gate["pass"] = bool(all(v["pass"] for v in gate.values()))
    write_json(run / "decision_s6g.json", {"gate": gate, "labels": labels if gate["pass"] and not smoke else {},
                                           "labels_if_gate_passed": labels, "selections": selections, "cells": cells,
                                           "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(json.dumps({"gate": gate, "labels": labels}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    q = sub.add_parser("init")
    q.add_argument("--selection", action="append", required=True)
    q.add_argument("--pairs", choices=("all", "typical"), default="all", help="every chosen pair, or one per scenario, target and node")
    q.add_argument("--smoke", action="store_true")
    q = sub.add_parser("run")
    q.add_argument("--run", required=True)
    q.add_argument("--budget-min", type=float, default=70.0)
    sub.add_parser("decide").add_argument("--run", required=True)
    q = sub.add_parser("take-over", help="use finished results of earlier runs that are the same")
    q.add_argument("--run", required=True)
    q.add_argument("--source", action="append", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide, "take-over": phase_take_over}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
