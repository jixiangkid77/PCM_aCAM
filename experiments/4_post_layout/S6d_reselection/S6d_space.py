"""S6d, spaces: the candidate rows of S5m with the replica supply rule at the supply node, and baselines whose
pull-down is sized apart from the dividers (protocol: experiments/S6d_protocol.md).

At the supply node S4q and everything after it read a nonlinear PCM with the linear supply rule, V_PCM = D / a. Here
the PCM voltage is the one that restores the current of a replica at 12.5 uS, V* with a s(V*) = s(D) (E3a). Only the
nonlinear columns of the supply rows change; every other value is that of S5m. The added baseline rows have uniformly
upsized dividers (W = 0.42 sqrt(k), L = 0.15 sqrt(k), the k of the baseline) and a pull-down of a smaller k of its own.

    python experiments/S6d_space.py init [--smoke]                                   # prints results/S6d_space_<stamp>
    python experiments/S6d_space.py run --run results/S6d_space_<stamp> --budget-min 100     # repeat until complete
    python experiments/S6d_space.py check --run results/S6d_space_<stamp>            # R1d, R2d, R7d
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import multiprocessing
import os
import pickle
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
import S4q_noniso as S  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.pcm_iv import replica_vt, v0_of_g  # noqa: E402

L2 = S.Q                                                   # the two-point laws
CFG = json.loads((ROOT / "experiments" / "S6d_config.json").read_text())
M_RUN = ROOT / CFG["s5m_run"]
TEMPS = S.TEMPS
FILES = ["experiments/S6d_config.json", "experiments/S6d_space.py", "experiments/S4q_noniso.py", "experiments/S4q_law.py",
         "src/pcm_acam/pcm_iv.py", "src/pcm_acam/law_predict.py"]


# ----------------------------------------------------------------------------------------------- the replica rule
def branch_levels_replica(mp, mr, side: str, geo, inv: str, k: float, d_v: float, node: str, a: float,
                          nl: Optional[list] = None, g_ref_us: float = 12.5) -> Dict[object, np.ndarray]:
    """S4q_law.branch_levels with the replica supply rule for the nonlinear reads: V_t = V*(D, a, V0,ref), the voltage
    that restores the current of a replica of 12.5 uS. The linear columns are those of the law as it was."""
    out = _LAW(mp, mr, side, geo, inv, k, d_v, node, a, None, g_ref_us)
    if node != "supply" or not nl:
        return out
    w, l = geo
    g, dg, same = mp.g_lo + L2.THETA * mp.dg, mp.dg, mp is mr
    if side == "L6T":
        cp, cr = mp.lo_curves(w, l, k), mr.lo_curves(w, l, k)
        dvp, dvr, form = L2.dvec_lower(mp.pd(k)), L2.dvec_lower(mr.pd(k)), "ln"
    else:
        cp, cr = mp.up_curves(w, l, inv, k), mr.up_curves(w, l, inv, k)
        dvp, dvr, form = L2.dvec_upper(mp.ys(inv, k)), L2.dvec_upper(mr.ys(inv, k)), "r1"
    ms, mean = L2.supply_linear_ms(cp, cr, dvp, dvr, g, dg, d_v, a, form, same)
    res = np.zeros_like(g)
    if side == "UINV":
        res = L2.residual_two_point(mp.lo_curves(w, l, k)[0], cp[0], mr.lo_curves(w, l, k)[0], cr[0], g, mp.g_lo, dg, d_v,
                                    a, node, same) / L2.LSB
    lin_ms, lin_mean = L2.supply_nonlinear_ms(cp, cr, dvp, dvr, g, dg, d_v, a, d_v / a, np.full(g.size, np.inf), same)
    for v0r, beta in nl:
        nms, nmean = L2.supply_nonlinear_ms(cp, cr, dvp, dvr, g, dg, d_v, a, replica_vt(d_v, a, v0r),
                                            v0_of_g(g, v0r, beta, g_ref_us), same)
        base, mean_t = ms + (nms - lin_ms), mean + (nmean - lin_mean)
        out[(float(v0r), float(beta))] = L2.LSB * np.sqrt(np.maximum(base + res * res + 2.0 * res * mean_t, 0.0))
    return out


_LAW = L2.branch_levels


def install_rule() -> None:
    L2.branch_levels = branch_levels_replica


class NoNonlinear:
    """Stands for the isothermal nonlinear terms in S4q.iso_values; the nonlinear columns are set afterwards."""

    def lower(self, *a):
        return ZERO

    upper = lower


class _Zero(dict):
    def __missing__(self, key):
        return 0.0


ZERO = _Zero()


# ----------------------------------------------------------------------------------------------- rows
def decoupled_rows(jcfg, p0cfg, hcfg) -> List[tuple]:
    """Baseline rows with a pull-down of its own: dividers of the baseline at k, pull-down at a smaller k."""
    base = S.row_space(jcfg, p0cfg, hcfg, None)
    ks_div = sorted({r[3] for r in base if r[0] == "U"})
    invs = list(dict.fromkeys(r[4] for r in base if r[0] == "U"))
    out = []
    for d in hcfg["space"]["d_v"]:
        for kd in ks_div:
            w, l = S.p0.pd_size(kd)
            for kp in CFG["decoupled"]["pulldown_k"]:
                if kp < kd:
                    out += [("U", node, float(d), float(kp), inv, float(w), float(l)) for inv in invs for node in S.NODES2]
    return out


def read_space(path: Path) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def limit_of(node: str, d_v: str, read: str) -> float:
    lim = CFG["screen"]["linear_lsb"]
    return lim["dac_remap"] if node == "dac_remap" else lim[read][d_v]


def screened_rows(jcfg, p0cfg, hcfg, combos: List[str]) -> Dict[str, List[str]]:
    """Rows worth an evaluation, from the stored values of S5m at all corners and supplies: supply rows that no corner
    clips, and decoupled rows, both within the limits of `screen` in linear error and footprint. Rows that share their
    pull-down and inverter stand together."""
    lim_a, cut = CFG["screen"]["area_um2"], S.load_all()[0]["prune"]["cutoff"]
    keys, area, err, ok = None, None, None, None             # err: at 27 C, and read at -40 or 85 C
    for n in combos:
        d = read_space(M_RUN / "space" / f"{n}.json.gz")
        if keys is None:
            keys = d["keys"]
            area, err, ok = np.full(len(keys), np.nan), np.zeros((2, len(keys))), np.ones(len(keys), bool)
        if d["keys"] != keys:
            raise SystemExit("the rows of S5m differ between corners")
        for i, ks in enumerate(keys):
            r = d["iso"]["27"][i]
            if r is None or min(r["c14"], r["c15"]) > cut[ks[0]]:
                ok[i] = False
                continue
            area[i] = r["area_um2"]
            for q, v in ((0, r), (1, d["pairs"]["27>-40"][i]), (1, d["pairs"]["27>85"][i])):
                if v is not None:
                    err[q, i] = max(err[q, i], min(v["e15"], v["e14"]))
            if d["prune"][i] is not None and ks.split("|")[1] == "supply":
                ok[i] = False
    idx = {k: i for i, k in enumerate(keys)}
    within = lambda node, d_v, i: all(err[q, i] <= limit_of(node, d_v, w_) for q, w_ in ((0, "27"), (1, "other")))
    old = [ks for i, ks in enumerate(keys) if ks.split("|")[1] == "supply" and ok[i] and within("supply", ks.split("|")[2], i)
           and area[i] <= lim_a["supply"]]
    k_of = {tuple(round(float(v), 9) for v in S.p0.pd_size(k)): k
            for k in sorted({r[3] for r in S.row_space(jcfg, p0cfg, hcfg, None) if r[0] == "U"})}
    new = []
    for r in decoupled_rows(jcfg, p0cfg, hcfg):
        fam, node, d_v, kp, inv, w, l = r
        k = k_of[(round(w, 9), round(l, 9))]
        i = idx[S.ks_of((fam, node, d_v, k, inv, w, l))]
        a = area[i] - 2.0 * (S.p0.footprint(*S.p0.pd_size(k)) - S.p0.footprint(*S.p0.pd_size(kp)))
        if within(node, f"{d_v:g}", i) and not a > lim_a[node]:
            new.append(S.ks_of(r))

    def order(ks: str):
        f, n, d_v, k, inv, w, l = S.parse_ks(ks)
        return f, k, inv, n, d_v, w, l
    return {"old": sorted(old, key=order), "new": sorted(new, key=order)}


def nl_cols(grid) -> List[str]:
    return [f"e15|{S.h.nl_label(*g)}" for g in grid] + ["e14_nl"]


def err_cols(grid) -> List[str]:
    return ["e15", "e14"] + nl_cols(grid)


def combo_job(job: dict) -> None:
    """One corner and supply: the nonlinear columns of the supply rows of S5m and all columns of the added rows."""
    run, name = Path(job["run"]), job["combo"]
    out = run / "space" / f"{name}.json.gz"
    if out.exists():
        return
    install_rule()
    log = make_logger(run / "space" / f"{name}.log", echo=False)
    t_end = time.time() + job["budget_s"]
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    grid = S.J.nl_grid(jcfg)
    ncol, ecol = nl_cols(grid), err_cols(grid)
    corner, v = name.split("_v")
    tags = {t: S.tag_of(corner, t, int(v) / 100.0) for t in TEMPS}
    old = read_space(M_RUN / "space" / f"{name}.json.gz")
    cut, lim = cfg["prune"]["cutoff"], CFG["prune_lsb"]
    # rows that another corner and supply has already excluded from every group of C and G
    dead = set()
    for p in sorted((run / "space").glob("*.dead.json")):
        dead |= set(json.loads(p.read_text()))
    ck = run / "space" / f"{name}.state.pkl"
    if ck.exists():
        st = pickle.loads(ck.read_bytes())
        log(f"{name}: resumed at {st['pos']} ({st['elapsed']:.0f} s done before)")
    else:
        rows = json.loads((run / "rows.json").read_text())
        sup, add = rows["old"], rows["new"]
        st = {"todo": [("old", k) for k in sup] + [("new", k) for k in add], "pos": 0, "elapsed": 0.0, "rows": {},
              "r1": 0.0, "r1_n": 0, "r2": 0.0, "r2_n": 0, "dead": [], "low": {}, "last": None,
              "models": {t: S.J.model_at(jcfg, cfg4, e3b, p0cfg, S._nolog, tags[t]) for t in TEMPS}}
        done = ROOT / job["carry"] / "space" / f"{name}.state.pkl" if job["carry"] else None
        if done is not None and done.exists():
            c = pickle.loads(done.read_bytes())              # rows evaluated in an earlier start with the same code
            st.update({k: c[k] for k in ("rows", "r1", "r1_n", "r2", "r2_n", "elapsed")}, dead=[k for k in c["dead"] if k in set(sup + add)])
            have = set(c["rows"]) | set(c["dead"])
            st["todo"] = [t_ for t_ in st["todo"] if t_[1] not in have]
            st["carried"] = {"rows": sorted(c["rows"]), "dead": len(st["dead"])}
            log(f"{name}: {len(have)} rows from {job['carry']}")
    t0, saved = time.time() - st["elapsed"], time.time()
    models, idx = st["models"], {k: i for i, k in enumerate(old["keys"])}
    a = models[27].a["1y"]
    rel = lambda x, y: abs(x - y) / max(abs(y), 1e-300)

    def save() -> None:
        st["elapsed"] = time.time() - t0
        tmp = ck.with_suffix(".tmp")
        tmp.write_bytes(pickle.dumps(st, protocol=pickle.HIGHEST_PROTOCOL))
        os.replace(tmp, ck)

    k_of = {tuple(round(float(v), 9) for v in S.p0.pd_size(r[3])): r[3]
            for r in S.row_space(jcfg, p0cfg, hcfg, None) if r[0] == "U"}

    def screen_ratios(ks: str, v_: dict, where: str, added: bool) -> None:
        """What the screen assumes, for rows close to a limit: the smallest nonlinear over the linear column at the supply
        node, and a decoupled row over its baseline."""
        base = min(v_["e15"], v_["e14"])
        f, n, d_v, kp, inv, w, l = S.parse_ks(ks)
        read = "27" if where == "27" else "other"
        lim_ = limit_of(n, f"{d_v:g}", read)
        if not CFG["screen"]["ratios_from"] * lim_ <= base <= lim_:
            return

        def low(name: str, x: float) -> None:
            e = st["low"].setdefault(name, [math.inf, None])
            if x < e[0]:
                st["low"][name] = [x, f"{ks} {where} {base:.3f}"]
        if n == "supply":
            low(f"nonlinear|{read}|{d_v:g}", min(v_[c] for c in ecol) / base)
        if added:
            i_ = idx[S.ks_of((f, n, d_v, k_of[(round(w, 9), round(l, 9))], inv, w, l))]
            p_ = old["iso"]["27"][i_] if where == "27" else old["pairs"][where][i_]
            if p_ is not None:
                low("decoupled", base / min(p_["e15"], p_["e14"]))

    def alive(recs: List[dict]) -> bool:
        """One error column within the loosest limit in all records (27 C and the reads after programming at 27 C)."""
        return any(all(math.isfinite(r[c]) and r[c] <= lim for r in recs) for c in ecol)

    if "carried" in st and not st["low"]:
        added_ = set(json.loads((run / "rows.json").read_text())["new"])
        for ks in st["carried"]["rows"]:
            for where, v_ in [("27", st["rows"][ks]["iso"]["27"])] + [(p, st["rows"][ks]["pairs"][p]) for p in ("27>-40", "27>85")]:
                screen_ratios(ks, v_, where, ks in added_)
    while st["pos"] < len(st["todo"]):
        if time.time() > t_end:
            save()
            log(f"{name}: segment ends at {st['pos']} of {len(st['todo'])}")
            return
        if time.time() - saved > 300:
            save()
            saved = time.time()
        kind, ks = st["todo"][st["pos"]]
        key = S.parse_ks(ks)
        st["pos"] += 1
        if ks in dead:
            continue
        # curves of dividers that no later row uses: the rows are in the order of pull-down and inverter
        if st["last"] != (kind, key[0], key[3], key[4]):
            for m in models.values():
                m._up.clear()
                if st["last"] is None or st["last"][:3] != (kind, key[0], key[3]):
                    m._lo.clear()
            st["last"] = (kind, key[0], key[3], key[4])
        iso, pairs = {}, {}
        if kind == "old":
            i = idx[ks]
            iso = {t: dict(old["iso"][str(t)][i]) for t in TEMPS if old["iso"][str(t)][i] is not None}
        else:
            r = S.iso_values(models[27], NoNonlinear(), key, grid)
            if r is not None:
                iso[27] = r[0]
        if 27 not in iso or min(iso[27]["c14"], iso[27]["c15"]) > cut[key[0]] or (kind == "old" and len(iso) < 3):
            st["dead"].append(ks)
            continue
        same = S.pair_values(models[27], models[27], key, a, grid)[0]

        def put(t: int, v_: dict) -> None:
            for c in ("e15", "e14", "e15_L6T", "e15_UINV", "e14_L6T", "e14_UINV"):
                x = rel(v_[c], iso[t][c])
                if kind == "old":
                    st["r1"], st["r1_n"] = max(st["r1"], x), st["r1_n"] + 1
                else:
                    st["r2"], st["r2_n"] = max(st["r2"], x), st["r2_n"] + 1
            iso[t].update({c: v_[c] for c in (ncol if key[1] == "supply" else [])})

        put(27, same)
        screen_ratios(ks, same, "27", kind == "new")
        if not alive([iso[27]]):
            st["dead"].append(ks)
            continue
        ok = True
        for t in (-40, 85):
            if kind == "new":
                r = S.iso_values(models[t], NoNonlinear(), key, grid)
                if r is None:
                    ok = False
                    break
                iso[t] = r[0]
            put(t, S.pair_values(models[t], models[t], key, a, grid)[0])
        if not ok:
            st["dead"].append(ks)
            continue
        for tp, tr in sorted(((p, q) for p in TEMPS for q in TEMPS if p != q), key=lambda pq: pq[0] != 27):
            pr = f"{tp}>{tr}"
            pairs[pr] = S.pair_values(models[tp], models[tr], key, a, grid)[0]
            if tp == 27:
                screen_ratios(ks, pairs[pr], pr, kind == "new")
            if kind == "old":
                for c in ("e15", "e14", "e15_L6T", "e15_UINV", "e14_L6T", "e14_UINV"):
                    st["r1"], st["r1_n"] = max(st["r1"], rel(pairs[pr][c], old["pairs"][pr][i][c])), st["r1_n"] + 1
            if len(pairs) == 2 and not alive([iso[27]] + list(pairs.values())):
                st["dead"].append(ks)
                break
        else:
            st["rows"][ks] = {"iso": {str(t): iso[t] for t in TEMPS}, "pairs": pairs}
    summary = {"combo": name, "corner": corner, "vdd": int(v) / 100.0, "tags": {str(t): tags[t] for t in TEMPS},
               "rows": len(st["rows"]) + len(st["dead"]), "carried": len(st.get("carried", {}).get("rows", [])), "kept": len(st["rows"]), "dead_here": len(st["dead"]),
               "R1d_max_rel": st["r1"], "R1d_values": st["r1_n"], "R2d_max_rel": st["r2"], "R2d_values": st["r2_n"],
               "R7d": st["low"], "elapsed_s": round(time.time() - t0, 1)}
    tmp = out.with_suffix(".tmp")
    with gzip.open(tmp, "wt", encoding="utf-8") as f:
        json.dump(S.s4.clean({"summary": summary, "rows": st["rows"]}), f)
    write_json(run / "space" / f"{name}.dead.json", sorted(st["dead"]), indent=None)
    os.replace(tmp, out)
    if ck.exists():
        ck.unlink()
    log(f"{name}: written, {summary['kept']} of {summary['rows']} rows ({summary['elapsed_s']} s)")


# ----------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    smoke = bool(args.smoke)
    run = make_run_dir(ROOT / "results", "S6d_space", smoke)
    (run / "space").mkdir()
    plan = json.loads((M_RUN / "plan.json").read_text())
    order = CFG["smoke"]["combos"] if smoke else CFG["combo_order"]
    if not smoke and sorted(order) != sorted(plan["combos"]):
        raise SystemExit("the order does not hold the combos of S5m")
    write_json(run / "plan.json", {"combos": order, "carry": args.carry, "inputs": {f"{CFG['s5m_run']}/space/{n}.json.gz": sha256_file(
        M_RUN / "space" / f"{n}.json.gz") for n in order}}, indent=1)
    _, jcfg, _, _, p0cfg, _, hcfg = S.load_all()
    if smoke:
        added = {S.ks_of(r) for r in decoupled_rows(jcfg, p0cfg, hcfg)}
        rows = {"old": [k for k in CFG["smoke"]["rows"] if k not in added], "new": [k for k in CFG["smoke"]["rows"] if k in added]}
    else:
        rows = screened_rows(jcfg, p0cfg, hcfg, plan["combos"])
    write_json(run / "rows.json", rows, indent=None)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6d_space", "smoke": smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT))
    return 0


def phase_run(args) -> int:
    run, t0 = ROOT / args.run, time.time()
    log, plan = make_logger(run / "run.log"), json.loads((run / "plan.json").read_text())
    todo = [n for n in plan["combos"] if not (run / "space" / f"{n}.json.gz").exists()]
    log(f"run: start, {len(todo)} combos to do (budget {args.budget_min} min)")
    ctx = multiprocessing.get_context("fork")
    active: Dict[str, object] = {}
    t_end = t0 + 60 * args.budget_min
    while True:
        for n, p in list(active.items()):
            if not p.is_alive():
                p.join()
                if p.exitcode:
                    raise SystemExit(f"{n} failed")
                done = (run / "space" / f"{n}.json.gz").exists()
                log(f"  {n}: {'written' if done else 'segment ended'} ({time.time() - t0:.0f} s)")
                del active[n]
        while todo and len(active) < args.workers and time.time() < t_end - 120:
            n = todo.pop(0)
            p = ctx.Process(target=combo_job, args=({"run": str(run), "combo": n, "smoke": run.name.endswith("_smoke"), "carry": plan.get("carry"),
                                                     "budget_s": t_end - time.time()},))
            p.start()
            active[n] = p
        if not active:
            break
        time.sleep(1)
    left = [n for n in plan["combos"] if not (run / "space" / f"{n}.json.gz").exists()]
    log(f"run: {'complete' if not left else f'left {len(left)}'} ({time.time() - t0:.0f} s)")
    return 0


def phase_check(args) -> int:
    run = ROOT / args.run
    plan, tol, rows = json.loads((run / "plan.json").read_text()), float(CFG["check_tol"]), {}
    for n in plan["combos"]:
        s = read_space(run / "space" / f"{n}.json.gz")["summary"]
        rows[n] = {k: s[k] for k in ("rows", "kept", "dead_here", "R1d_max_rel", "R1d_values", "R2d_max_rel", "R2d_values",
                                     "R7d", "elapsed_s")}
    low = {}
    for r in rows.values():
        for k, v in r["R7d"].items():
            low[k] = min([low.get(k, [math.inf, None]), v], key=lambda e: e[0])
    child = min(low.get("decoupled", [1.0])[0], 1.0)
    left_out = {k: limit_of("supply", k.split("|")[2], k.split("|")[1]) * v[0] * child for k, v in low.items() if k != "decoupled"}
    left_out["dac_remap"] = limit_of("dac_remap", "", "") * child
    out = {"combos": rows,
           "R1d": {"max_rel": max(r["R1d_max_rel"] for r in rows.values()), "values": sum(r["R1d_values"] for r in rows.values())},
           "R2d": {"max_rel": max(r["R2d_max_rel"] for r in rows.values()), "values": sum(r["R2d_values"] for r in rows.values())},
           "R7d": {"lowest_ratio": low, "smallest_error_left_out_lsb": left_out,
                   "pass": bool(min(left_out.values()) >= CFG["prune_lsb"])},
           "inputs_changed": [f for f, h in plan["inputs"].items() if sha256_file(ROOT / f) != h]}
    out["pass"] = bool(out["R1d"]["max_rel"] <= tol and out["R2d"]["max_rel"] <= tol and out["R1d"]["values"] > 0
                       and out["R2d"]["values"] > 0 and not out["inputs_changed"])
    write_json(run / "check.json", out, indent=1)
    print(json.dumps({k: out[k] for k in ("R1d", "R2d", "R7d", "inputs_changed", "pass")}))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    q = sub.add_parser("init")
    q.add_argument("--smoke", action="store_true")
    q.add_argument("--carry", help="an earlier start of the spaces: rows that it has evaluated are not evaluated again")
    q = sub.add_parser("run")
    q.add_argument("--run", required=True)
    q.add_argument("--budget-min", type=float, default=100.0)
    q.add_argument("--workers", type=int, default=2)
    sub.add_parser("check").add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "check": phase_check}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
