"""S6i: the final cells of S6d on new mismatch instances (protocol: experiments/S6i_protocol.md).

The selections of S5i to S6d reject a cell whose error in its device pool exceeds the budget and search again. The pool
that ends the search is then no longer an independent sample of the chosen cell. Here every final cell gets a pool of
2000 new instances at the temperature pair of its largest budget, and the same evaluation.

    python experiments/S6i_new_instances.py init --selection results/S6d_<baseline>_<form>_<stamp> [--selection ...] [--smoke]
    python experiments/S6i_new_instances.py run --run results/S6i_<stamp> --budget-min 70  # repeat until complete
    python experiments/S6i_new_instances.py decide --run results/S6i_<stamp>
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S6_final_cells as FC  # noqa: E402
import S6_replica_rule as RULE  # noqa: E402
import S5j_system as J  # noqa: E402
import S5r_row_leakage as R  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

RULE.install(J, R)
I, N, E4, Q = J.I, J.N, J.E4, J.Q
CFG = json.loads((ROOT / "experiments" / "S6i_config.json").read_text())
FILES = ["experiments/S6i_config.json", "experiments/S6i_new_instances.py", "experiments/S6_replica_rule.py",
         "experiments/S6_final_cells.py", "experiments/S5i_poolsignoff.py", "experiments/S4q_noniso.py", "experiments/S4n_system_pvt.py"]
_load_all = Q.load_all


def load_all_new():
    """The plans of S4q with the seed of this step for the pool draws."""
    out = list(_load_all())
    out[2] = dict(out[2], pools=dict(out[2]["pools"], base_seed=CFG["seed"]))
    return tuple(out)


def build_fn(a: dict) -> dict:
    Q.load_all = load_all_new
    try:
        r = Q.pool_job({"run": a["run"], "tag": a["tag"], "n": 2000, "hw": a["hw"]})
    finally:
        Q.load_all = _load_all
    return {"name": f"{N.hw_name(tuple(a['hw']))}@{a['tag']}", "elapsed_s": r["elapsed_s"], "pass": r["R1q"]["pass"]}


def errors(case: dict, pools: dict) -> dict:
    """Per branch: errors and clipping (levels x instances) of the sign-off evaluation on the given pools."""
    cfg, jcfg, cfg4, e3b, *_ = _load_all()
    key, full = Q.parse_ks(case["ks"]), cfg4["pools"]["n_instances"]
    cfg_c = N.cell_cfg_of(cfg4, e3b, key, full)
    cm = {tg: E4.CellModel(N.load_pools(ROOT / f), cfg_c, I.P.DESIGN, "6T2M") for tg, f in pools.items()}
    read = None if case["read"] is None else tuple(case["read"])
    return I.levels_any(cm[case["pair"][0]], cm[case["pair"][1]], full, case["a"], key[1], read)


def enc_of(lv: dict, top: int, w: np.ndarray) -> np.ndarray:
    """Rms over the levels of the rms over the instances, for weights w (replicates x instances), of the worse branch."""
    out = []
    for e, cl in lv.values():
        ok = (~cl & (np.abs(np.nan_to_num(e, nan=np.inf)) <= N.LSB))[:top + 1].T
        sq = np.where(ok, np.nan_to_num(e[:top + 1].T, nan=0.0) ** 2, 0.0)
        out.append(np.sqrt(np.mean((w @ sq) / np.maximum(w @ ok.astype(float), 1e-300), axis=1)))
    return np.max(out, axis=0)


def phase_init(args) -> int:
    FC.PAIRS["rule"] = args.pairs
    best, sources, files = {}, {}, {}
    for rel in args.selection:
        sel = ROOT / rel
        pairs = FC.final_pairs(sel)
        for f in sorted(sel.glob("confirm_r*.json")):
            files.update(json.loads(f.read_text()).get("pools", {}))
        cond = FC.conditions(sel, pairs)
        if any(r["binding_point"] != CFG["point"] for r in cond):
            raise SystemExit("a final cell that binds at another time than one year")
        for r in cond:
            k = (r["ks"], r["col"], r["L"])
            if k not in best or r["budget_sys_over_L"] > best[k]["budget_sys_over_L"]:
                best[k] = r
        sources[rel] = {"cells": sorted({p[f] for p in pairs for f in ("U", "M")}),
                        "used": sorted({(p[f], p["col"]) for p in pairs for f in ("U", "M")})}
    cases, pools = [], {}
    for (ks, col, limit), r in sorted(best.items(), key=lambda kv: str(kv[0])):
        pt, pair = r["points"][CFG["point"]], list(FC.split_pair(r["pair"]))
        hw = Q.parse_ks(ks)[3:]
        cases.append({"ks": ks, "col": col, "read": r["read"], "pair": pair, "scenario": r["scenario"], "a": pt["a"], "L": limit,
                      "guard": r["guard"], "top": 14 if col.startswith("e14") else 15, "enc_signoff": pt["enc"], "e_model": pt["e_model"],
                      "e_rep": pt["e_rep"], "e_DL": pt["e_DL"], "e_SL": pt["e_SL"], "budget_signoff": r["budget_sys_over_L"],
                      "pools_signoff": {t: files[f"{N.hw_name(hw)}@{t}"]["file"] for t in dict.fromkeys(pair)}})
        if args.smoke and len(cases) >= CFG["smoke"]["cases"]:
            break
    for c in cases:
        for t in c["pair"]:
            pools[f"{N.hw_name(Q.parse_ks(c['ks'])[3:])}@{t}"] = {"hw": list(Q.parse_ks(c["ks"])[3:]), "tag": t}
    run = make_run_dir(ROOT / "results", "S6i", bool(args.smoke))
    (run / "pools").mkdir()
    write_json(run / "plan.json", {"cases": cases, "pools": pools, "sources": sources, "totals": {"cases": len(cases), "pools": len(pools)},
                                   "inputs": FC.input_hashes(args.selection)
                                   | {f: sha256_file(ROOT / f) for f in sorted({v for c in cases for v in c["pools_signoff"].values()})}},
               indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6i", "pairs": args.pairs, "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT), {"cases": len(cases), "pools": len(pools)})
    return 0


def phase_take_over(args) -> int:
    """Pools of new instances that an earlier run built with the same seed for the same transistors and condition."""
    run, taken = ROOT / args.run, {}
    plan = json.loads((run / "plan.json").read_text())
    for rel in args.source:
        old = json.loads((ROOT / rel / "plan.json").read_text())["pools"]
        if json.loads((ROOT / rel / "config_used.json").read_text())["seed"] != CFG["seed"]:
            raise SystemExit(f"{rel}: another seed")
        for k, e in plan["pools"].items():
            src = [ROOT / rel / "pools" / f"{k}{x}" for x in (".npz", ".json")]
            if old.get(k) == e and all(f.exists() for f in src) and not (run / "pools" / f"{k}.json").exists():
                for f in src:
                    os.link(f, run / "pools" / f.name)
                taken[k] = {"from": rel, "sha256": sha256_file(src[0])}
    write_json(run / "pools_taken_over.json", taken, indent=1)
    print(len(taken), "of", len(plan["pools"]), "pools taken over")
    return 0


def phase_run(args) -> int:
    from S6e_lines_references import pool_map
    run, t0 = ROOT / args.run, time.time()
    log, plan = make_logger(run / "run.log"), json.loads((run / "plan.json").read_text())
    todo = [{"run": str(run), **e} for k, e in sorted(plan["pools"].items()) if not (run / "pools" / f"{k}.json").exists()]
    log(f"run: start, {len(todo)} pools to do (budget {args.budget_min} min)")
    done = pool_map(build_fn, todo, CFG["workers"], t0 + 60 * args.budget_min, log)
    if not all(r["pass"] for r in done):
        raise SystemExit("a pool fails R1q")
    left = sum(not (run / "pools" / f"{k}.json").exists() for k in plan["pools"])
    log(f"run: {'complete' if not left else f'left {left}'} ({time.time() - t0:.0f} s)")
    return 0


def phase_decide(args) -> int:
    run = ROOT / args.run
    plan, rows, r1 = json.loads((run / "plan.json").read_text()), [], 0.0
    n = _load_all()[2]["pools"]["n_instances"]
    draw = lambda k: np.concatenate([np.ones((1, n)), np.random.default_rng([CFG["bootstrap"]["seed"], k]).multinomial(
        n, np.full(n, 1.0 / n), size=CFG["bootstrap"]["replicates"]).astype(float)])
    w, w2 = draw(0), draw(1)                                     # resamples of the new and of the old instances
    for c in plan["cases"]:
        old, new = errors(c, c["pools_signoff"]), errors(c, {t: str((run / "pools" / f"{N.hw_name(Q.parse_ks(c['ks'])[3:])}@{t}.npz").relative_to(ROOT))
                                                             for t in dict.fromkeys(c["pair"])})
        r1 = max(r1, max(abs(I.enc_rms(old, c["top"])[t] - c["enc_signoff"][t]) for t in old))      # R1i: the stored sign-off
        e_old, e_new = enc_of(old, c["top"], w2), enc_of(new, c["top"], w)
        add2 = c["e_rep"] ** 2 + c["e_DL"] ** 2 + c["e_SL"] ** 2
        b = np.sqrt((e_new / c["guard"]) ** 2 + add2) / c["L"]
        rows.append({k: c[k] for k in ("ks", "col", "scenario", "pair", "L", "budget_signoff", "e_model")}
                    | {"e_signoff": float(e_old[0]), "e_new": float(e_new[0]), "ratio": float(e_new[0] / e_old[0]),
                       "ratio_ci95": [float(np.percentile(e_new[1:] / e_old[1:], q)) for q in (2.5, 97.5)],
                       "budget_new": float(b[0]), "budget_new_ci95": [float(np.percentile(b[1:], q)) for q in (2.5, 97.5)]})
    out = {}
    for rel, s in plan["sources"].items():
        v = [r for r in rows if [r["ks"], r["col"]] in [list(u) for u in s["used"]]]
        worst = {k: max((r for r in v if r["ks"] == k), key=lambda r: r["budget_new"]) for k in s["cells"] if any(r["ks"] == k for r in v)}
        out[rel] = {"cells": len(worst), "held": sum(r["budget_new"] <= 1.0 for r in worst.values()),
                    "above_by_ci": sum(r["budget_new_ci95"][0] > 1.0 for r in worst.values()),
                    "within_sampling_error": sum(r["budget_new"] > 1.0 >= r["budget_new_ci95"][0] for r in worst.values()),
                    "budget_max": max((r["budget_new"] for r in worst.values()), default=None),
                    "ratio": {f: float(np.median([r["ratio"] for r in v if r["ks"][0] == f])) for f in "UM" if any(r["ks"][0] == f for r in v)}}
        out[rel]["Q1i"] = f"HELD_{out[rel]['held']}/{out[rel]['cells']}_CELLS"
    r1q = [json.loads((run / "pools" / f"{k}.json").read_text())["R1q"]["pass"] for k in plan["pools"]]
    gate = {"R1i": {"largest_dev_lsb": r1, "pass": r1 <= 1e-9}, "R1q": {"pools": len(r1q), "pass": all(r1q)},
            "R3i": {"changed": [f for f, h in plan["inputs"].items() if sha256_file(ROOT / f) != h]}}
    gate["R3i"]["pass"] = not gate["R3i"]["changed"]
    write_json(run / "decision_s6i.json", {"gate": gate, "selections": out, "cases": rows, "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(json.dumps({"gate": gate, "selections": out}, indent=1))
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
