"""S6k: what the final cells of S6d tolerate (protocol: experiments/S6k_protocol.md).

The step S5k/S5s (update threshold, activation-energy spread in the cell budget, temperature factor of the PCM) on the
final conditions of the selections of S6d. The terms, the budget and the device options are those of S5k; the pool
evaluation, the guard and the PCM voltage at the supply node are those of S6d (replica rule).

    python experiments/S6k_tolerance.py run [--smoke] [--run results/S6k_<stamp>]    # prints results/S6k_<stamp>; --run goes on
    python experiments/S6k_tolerance.py decide --run results/S6k_<stamp>
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S6d_selection as D  # noqa: E402,F401  (replica rule, guard 1.0 and supply-node values of the selections, in this process)
import S5k_sensitivity as K  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.pcm_iv import replica_vt  # noqa: E402

CFG = json.loads((ROOT / "experiments" / "S6k_config.json").read_text())
I, N, P, E4, T, Q, PT = K.I, K.N, K.P, K.E4, K.T, K.Q, K.PT
FILES = ["experiments/S6k_config.json", "experiments/S6k_tolerance.py", "experiments/S5k_config.json", "experiments/S5k_sensitivity.py",
         "experiments/S6d_selection.py", "experiments/S6d_config.json", "experiments/S5i_poolsignoff.py", "experiments/S5f_terms.py",
         "src/pcm_acam/pcm_iv.py", "src/pcm_acam/row_model.py"]
_CX: Dict[str, I.Ctx] = {}


def context(run: Path) -> I.Ctx:
    if str(run) not in _CX:
        _CX[str(run)] = I.Ctx(run)
    return _CX[str(run)]


# ------------------------------------------------------------------------------------- the three parts for one condition
def update_part(mp: List[dict], pp: List[dict], L: float) -> dict:
    lim = min(mp + pp, key=lambda p: K.r_tol(p, L))
    rt = K.r_tol(lim, L)
    per_r = {}
    for r in K.CFG["update_thresholds_r"]:
        per_r[f"{r:g}"] = {f"{src}_over_L{tag}": max(K.budget(p, r, div) for p in pts) / L
                           for src, pts in (("model", mp), ("pool", pp)) for tag, div in (("", 12.0), ("_one_sided", 3.0))}
    return {"per_r": per_r, "r_tolerated_model": min(K.r_tol(p, L) for p in mp), "r_tolerated_pool": min(K.r_tol(p, L) for p in pp),
            "r_tolerated": rt, "dev": abs(K.budget(lim, rt) / L - 1.0) if rt > 0 else 0.0}


def spread_part(cx: I.Ctx, mp: List[dict], pp: List[dict], L: float, ls: str) -> Optional[dict]:
    """The activation-energy spread that the cell budget holds (the book-keeping of S4t), and the smallest difference
    between read and programming temperature at the spread of the literature."""
    best = span = None
    for src, pts in (("model", mp), ("pool", pp)):
        for p in pts:
            c = K.lsb_per_mev(cx, p["pair"], ls)
            if c == 0.0:
                continue
            s = math.sqrt(max(L * L - K.budget(p, cx.r_stale) ** 2, 0.0)) / c
            tp, tr = K.kelvin(p["pair"])
            d = K.inv_t(p["pair"]) * min(s / PT["literature_sigma_meV"], 1.0)
            t_star = 1.0 / (1.0 / tp - d) if tr > tp else 1.0 / (1.0 / tp + d)
            rec = {"sigma_meV": s, "source": src, "pair": p["pair"], "a": p["a"], "lsb_per_meV": c, "span_K": abs(t_star - tp),
                   "t_prog_c": tp - PT["kelvin_offset"],
                   "dev": abs(K.budget(p, cx.r_stale, 12.0, s * c) / L - 1.0) if s > 0 else 0.0}
            best = rec if best is None or s < best["sigma_meV"] else best
            span = rec if span is None or rec["span_K"] < span["span_K"] else span
    return None if best is None else {"tolerated": best, "smallest_span": span}


def pcm_voltage(node: str, d_v: float, a: float, read) -> float:
    """Nominal voltage across the PCM: D at the input remap; at the supply node D / a with a linear read and V* with a
    nonlinear one."""
    if node != "supply":
        return d_v
    return d_v / a if read is None else replica_vt(d_v, a, read[0])


def factor_part(cx: I.Ctx, row: dict, pp: List[dict], files: Dict[str, str]) -> dict:
    """A temperature factor common to all PCM devices at the binding pair, in the pools. The references track it as they
    track the drift, so that the compensation sees the product a f."""
    scn, ks, col, L, pair = row["scenario"], row["ks"], row["col"], row["L"], row["pair"]
    key = Q.parse_ks(ks)
    node, d_v = key[1], key[2]
    g, ls, top = cx.guard[node], T.lk(col), 14 if col.startswith("e14") else 15
    read = None if row["read"] is None else tuple(row["read"])
    tp_tag, tr_tag = pair.split(">")
    tp_c, tr_c = K.temp_of(tp_tag), K.temp_of(tr_tag)
    inst = {tg: N.load_pools(ROOT / files[tg]) for tg in dict.fromkeys([tp_tag, tr_tag])}
    cfg_c = N.cell_cfg_of(cx.cfg4, cx.e3b, key, cx.n)
    cm_p, cm_r = (E4.CellModel(inst[tg], cfg_c, P.DESIGN, "6T2M") for tg in (tp_tag, tr_tag))
    v_sw = max(cm_r.v_sp_nom.values())
    temps = (27.0,) if scn == "C" else (-40.0, 27.0, 85.0)
    own = {nm: K.factor_of(o, tp_c, tr_c) for nm, o in PT["options"].items()}
    scen = {nm: sorted({K.factor_of(o, x, y) for x in temps for y in (-40.0, 27.0, 85.0)}) for nm, o in PT["options"].items()}
    dl_ref = {p["name"]: cx.tm.e_dl(cm_r.map_curve, d_v, node, p["a"])[ls] for p in pp}

    def at(f: float) -> dict:
        rec = {"factor": f, "points": {}, "feasible": True}
        for p in pp:
            a2 = p["a"] * f
            v_pcm = pcm_voltage(node, d_v, a2, read)
            if node == "supply":
                v_line, limit = v_sw + v_pcm, min(K.vdd_of(tr_tag) - PT["v_margin"], PT["sl_full_scale_v"])
            else:
                v_line = float(E4.map_voltage(cm_r.map_curve, np.array([1.0]), a2, d_v, cm_r.g_lo, cm_r.g_hi)[0])
                limit = K.vdd_of(tr_tag) - PT["v_margin"]
            rec["feasible"] = bool(rec["feasible"] and v_line <= limit)
            lv = I.levels_any(cm_p, cm_r, cx.n, a2, node, read)
            e_sys, tl = K.e_sys_of(lv, top), I.tails(lv, top)
            dl2 = cx.tm.e_dl(cm_r.map_curve, d_v, node, a2)[ls]
            dl = p["dl"] * dl2 / dl_ref[p["name"]] if dl_ref[p["name"]] > 0 else p["dl"]
            sl = cx.tm.e_sl(a2, d_v, node, ls)
            b = math.sqrt((e_sys / g) ** 2 + p["rep0"] ** 2 * (1.0 + cx.r_stale ** 2 / (12.0 * p["q"] ** 2)) + dl ** 2 + sl ** 2)
            rec["points"][p["name"]] = {"a_total": a2, "e_sys": e_sys, "share_ok": min(tl[t]["n"] / ((top + 1) * cx.n) for t in P.TYPES),
                                        "e_DL": dl, "e_SL": sl, "budget_over_L": b / L, "pcm_voltage_v": v_pcm, "line_voltage_v": v_line}
        rec["worst_budget_over_L"] = max(v["budget_over_L"] for v in rec["points"].values())
        return rec

    base = at(1.0)

    def judged(rec: dict) -> dict:
        ok = all(v["budget_over_L"] <= 1.0 and v["share_ok"] >= base["points"][nm]["share_ok"] - PT["share_drop_allowed"]
                 for nm, v in rec["points"].items())
        return dict(rec, within=bool(rec["feasible"] and ok))

    grid = sorted(PT["factor_grid"])
    table = [judged(base if f == 1.0 else at(f)) for f in grid]
    i1 = grid.index(1.0)
    rng = None
    if table[i1]["within"]:
        lo = hi = i1
        while hi + 1 < len(grid) and table[hi + 1]["within"]:
            hi += 1
        while lo and table[lo - 1]["within"]:
            lo -= 1
        rng = {"low": grid[lo], "high": grid[hi], "low_at_grid_end": lo == 0, "high_at_grid_end": hi == len(grid) - 1}
    opts = {}
    for nm in PT["options"]:
        sc = [table[i1] if f == 1.0 else judged(at(f)) for f in scen[nm]]
        opts[nm] = {"own_pair": {k: v for k, v in (table[i1] if own[nm] == 1.0 else judged(at(own[nm]))).items()},
                    "scenario_factors": [{k: s[k] for k in ("factor", "within", "feasible", "worst_budget_over_L")} for s in sc],
                    "all_scenario_factors_within": bool(all(s["within"] for s in sc))}
    room = min(math.sqrt(max(L * L - K.budget(p, cx.r_stale) ** 2, 0.0)) for p in pp)
    slope = {"projected_coefficient": PT["dlnG_dT_per_K"]["projected_coefficient"],
             "arrhenius_0.2eV": PT["options"]["arrhenius_0.2eV"]["ea_eV"] / (PT["k_eV_per_K"] * (tr_c + PT["kelvin_offset"]) ** 2)}
    return {"temps_c": [tp_c, tr_c], "linear_read": read is None, "grid": table, "tolerated": rng, "options": opts,
            "dev": max(abs(base["points"][p["name"]]["e_sys"] - row["points"][p["name"]]["e_sys"]) for p in pp),
            "dl_dev": max([abs(dl_ref[p["name"]] / p["dl"] - 1.0) for p in pp if p["dl"] > 0], default=0.0),
            "replica_array_difference_K": {nm: room / (15.0 * s * cx.tm.g_rms[ls]) for nm, s in slope.items()}}


def cond_job(job: dict) -> dict:
    cx, row = context(Path(job["sel"])), job["row"]
    ks, col, L = row["ks"], row["col"], row["L"]
    g, ls = cx.guard[ks.split("|")[1]], T.lk(col)
    mp = K.points_model(cx, row["scenario"], ks, col)
    pp = [{"pair": row["pair"], "name": nm, "a": pt["a"], "cell": pt["e_sys"] / g, "rep0": cx.tm0.e_rep(pt["a"], ls),
           "q": cx.q[round(pt["a"], 12)], "dl": pt["e_DL"], "sl": pt["e_SL"]} for nm, pt in row["points"].items()]
    out = {k: row[k] for k in ("scenario", "ks", "col", "L", "pair", "slots", "read")}
    out["r1k"] = {"model_dev": abs(max(K.budget(p, cx.r_stale) for p in mp) / L - row["model_lower_over_L"]),
                  "pool_dev": max(abs(K.budget(p, cx.r_stale) / L - row["points"][p["name"]]["budget_sys_over_L"]) for p in pp)}
    out["update"] = update_part(mp, pp, L)
    out["ea"] = spread_part(cx, mp, pp, L, ls)
    out["factor"] = factor_part(cx, row, pp, job["files"])
    return out


# ------------------------------------------------------------------------------------- run
def jobs_of(rel: str) -> List[dict]:
    sel = ROOT / rel
    st = json.loads((sel / "state.json").read_text())
    rows = json.loads((sel / f"confirm_r{st['round']}.json").read_text())["rows"]
    files: Dict[str, str] = {}
    for r in range(st["round"] + 1):
        f = sel / f"confirm_r{r}.json"
        if f.exists():
            files.update({k: v["file"] for k, v in json.loads(f.read_text())["pools"].items()})
    return [{"sel": str(sel), "row": row, "files": {tg: files[f"{N.hw_name(Q.parse_ks(row['ks'])[3:])}@{tg}"] for tg in row["pair"].split(">")}}
            for row in rows]


def phase_run(args) -> int:
    run = ROOT / args.run if args.run else make_run_dir(ROOT / "results", "S6k", args.smoke)
    log, t0 = make_logger(run / "run.log"), time.time()
    info = {"experiment": "S6k", "smoke": args.smoke, "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": {f: sha256_file(ROOT / f) for f in FILES}}
    if args.run:                              # go on with the selections that are missing
        old = json.loads((run / "run_info.json").read_text())
        if old["sha256"] != info["sha256"] or old["smoke"] != args.smoke:
            raise SystemExit("the run was started with other files")
        info["start_jst"] = old["start_jst"]
    else:
        write_json(run / "config_used.json", CFG, indent=1)
        write_json(run / "run_info.json", info, indent=1)
    for rel in CFG["selections"]:
        if (run / f"conditions_{Path(rel).name}.json").exists():
            continue
        jobs = jobs_of(rel)
        if args.smoke:                        # the first condition of every node, read law and design
            first = {}
            for j in jobs:
                first.setdefault((j["row"]["ks"][0], j["row"]["ks"].split("|")[1], j["row"]["read"] is None), j)
            jobs = list(first.values())
        t1 = time.time()
        with ProcessPoolExecutor(max_workers=CFG["workers"]) as ex:
            res = list(ex.map(cond_job, jobs))
        write_json(run / f"conditions_{Path(rel).name}.json", {"selection": rel, "conditions": res}, indent=1)
        log(f"{Path(rel).name}: {len(res)} conditions ({time.time() - t1:.0f} s)")
    write_json(run / "run_info.json", info | {"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s_last_start": round(time.time() - t0, 1)}, indent=1)
    print(run.relative_to(ROOT))
    return decide(run)


# ------------------------------------------------------------------------------------- reading
def summary(res: List[dict]) -> dict:
    """Counts and quartiles over a set of conditions (definitions of S5k)."""
    if not res:
        return {"conditions": 0}
    out = {"conditions": len(res), "update": {}, "factor": {}}
    for r in K.CFG["update_thresholds_r"]:
        v = [c["update"]["per_r"][f"{r:g}"] for c in res]
        out["update"][f"{r:g}"] = {"within": sum(max(x["model_over_L"], x["pool_over_L"]) <= 1.0 for x in v),
                                   "within_one_sided": sum(max(x["model_over_L_one_sided"], x["pool_over_L_one_sided"]) <= 1.0 for x in v),
                                   "largest_over_L": max(max(x["model_over_L"], x["pool_over_L"]) for x in v)}
    ea = [c["ea"] for c in res if c["ea"]]
    lit = CFG["criteria"]["ii_spread_meV"]
    out["r_tolerated"] = K.quart([c["update"]["r_tolerated"] for c in res])
    out["spread"] = {"conditions": len(ea), "tolerating": sum(e["tolerated"]["sigma_meV"] >= lit for e in ea),
                     "sigma_meV": K.quart([e["tolerated"]["sigma_meV"] for e in ea]), "span_K": K.quart([e["smallest_span"]["span_K"] for e in ea])}
    for nm in PT["options"]:
        two = [c for c in res if c["factor"]["temps_c"][0] != c["factor"]["temps_c"][1]]
        out["factor"][nm] = {"own_pair": [sum(c["factor"]["options"][nm]["own_pair"]["within"] for c in two), len(two)],
                             "every_factor": {lab: [sum(c["factor"]["options"][nm]["all_scenario_factors_within"] for c in s), len(s)]
                                              for lab, s in (("linear", [c for c in res if c["factor"]["linear_read"]]),
                                                             ("nonlinear", [c for c in res if not c["factor"]["linear_read"]]), ("both", res))},
                             "replica_array_difference_K": K.quart([c["factor"]["replica_array_difference_K"][nm] for c in res])}
    tol = [c["factor"]["tolerated"] for c in res if c["factor"]["tolerated"]]
    out["factor_range"] = {"none": len(res) - len(tol), "low": K.quart([t["low"] for t in tol]), "high": K.quart([t["high"] for t in tol])}
    return out


def against_s5s(res: List[dict]) -> dict:
    """R5k: the conditions at the input remap that the S5s run also holds."""
    old = {tuple(str(c[k]) for k in CFG["compared_with_s5s"]["key"]): c
           for c in json.loads((ROOT / CFG["s5s_run"] / "conditions.json").read_text())["conditions"]}
    n = conds = 0
    worst, bad = 0.0, []

    def walk(a, b, path):
        nonlocal n, worst
        if isinstance(a, dict):
            for k in a:
                if k in b and k not in ("r1k", "slots", "dev", "dl_dev", "pcm_voltage_v"):
                    walk(a[k], b[k], f"{path}/{k}")
        elif isinstance(a, list):
            if len(a) != len(b):
                bad.append([path, "length"])
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{path}[{i}]")
        else:
            n += 1
            if isinstance(a, float) and isinstance(b, (int, float)):
                d = 0.0 if a == b else abs(a - b) / max(1.0, abs(a), abs(b))
                worst = max(worst, d if math.isfinite(d) else math.inf)
                if not d <= CFG["compared_with_s5s"]["tolerance_rel"]:
                    bad.append([path, a, b])
            elif a != b:
                bad.append([path, a, b])

    for c in res:
        o = old.get(tuple(str(c[k]) for k in CFG["compared_with_s5s"]["key"]))
        if o is not None and c["ks"].split("|")[1] == CFG["compared_with_s5s"]["node"]:
            conds += 1
            walk(c, o, f"{c['ks']} {c['col']}")
    return {"conditions": conds, "values": n, "largest_rel": worst, "differ": bad[:20], "pass": not bad}


def sources() -> dict:
    out = {}
    for rel in CFG["selections"]:
        sel = ROOT / rel
        d, c = (json.loads((sel / f).read_text()) for f in ("decision_s6d.json", "independent_check.json"))
        out[rel] = {"status": json.loads((sel / "state.json").read_text())["status"], "gate": bool(d["gate"]["pass"]), "check": bool(c["pass"])}
    return {"selections": out, "pass": all(v["status"] == "confirmed" and v["gate"] and v["check"] for v in out.values())}


def decide(run: Path) -> int:
    smoke = json.loads((run / "run_info.json").read_text())["smoke"]
    cr, out, allc = CFG["criteria"], {}, []
    for rel in CFG["selections"]:
        res = json.loads((run / f"conditions_{Path(rel).name}.json").read_text())["conditions"]
        allc += res
        sets = {"all": res} | {f"{f}": [c for c in res if c["ks"][0] == f] for f in "UM"} \
            | {f"{f} {nd}": [c for c in res if c["ks"][0] == f and c["ks"].split("|")[1] == nd] for f in "UM" for nd in ("dac_remap", "supply")} \
            | {f"{s} {f}": [c for c in res if c["ks"][0] == f and c["scenario"] == s] for s in "CG" for f in "UM"}
        s = {k: summary(v) for k, v in sets.items()}
        n, a = len(res), s["all"]
        crit = {"i": {"within": [a["update"][r]["within"] for r in cr["i_update_thresholds_r"]], "of": n,
                      "holds": all(a["update"][r]["within"] == n for r in cr["i_update_thresholds_r"])},
                "ii": {"tolerating": a["spread"]["tolerating"], "of": a["spread"]["conditions"], "holds": a["spread"]["tolerating"] == 0},
                "iii": {"none": a["factor"][cr["iii_none_within_at_every_factor"]]["every_factor"]["both"],
                        "fewer_than_half": a["factor"][cr["iii_fewer_than_half_within_at_every_factor"]]["every_factor"]["both"]}}
        crit["iii"]["holds"] = crit["iii"]["none"][0] == 0 and 2 * crit["iii"]["fewer_than_half"][0] < n
        lab = {f"Q1k|r={r}": f"MEET_BUDGET_{v['within']}/{n}" for r, v in a["update"].items()}
        lab["Q2k"] = f"TOLERATE_15MEV_{a['spread']['tolerating']}/{a['spread']['conditions']}"
        lab["Q3k"] = "WITHIN_AT_EVERY_FACTOR_{}/{} (linear read, -0.3 % per K)".format(*a["factor"]["projected_coefficient"]["every_factor"]["linear"])
        out[rel] = {"summary": s, "criteria": crit, "labels": lab}
    r2v = {pr: K.lsb_per_mev(context(ROOT / CFG["selections"][0]), pr, "l16") for pr in PT["s4t_lsb_per_mev"]}
    mx = lambda f: max(f(c) for c in allc)
    gate = {"R1k": {"model": mx(lambda c: c["r1k"]["model_dev"]), "pool": mx(lambda c: c["r1k"]["pool_dev"]), "tolerated_r": mx(lambda c: c["update"]["dev"]),
                    "tolerated_spread": mx(lambda c: c["ea"]["tolerated"]["dev"] if c["ea"] else 0.0)},
            "R2k": {"values": r2v, "pass": all(abs(v - PT["s4t_lsb_per_mev"][p]) <= 1e-3 for p, v in r2v.items())},
            "R3k": {"pool_lsb": mx(lambda c: c["factor"]["dev"]), "data_line": mx(lambda c: c["factor"]["dl_dev"])},
            "R5k": against_s5s(allc), "R6k": sources()}
    gate["R1k"]["pass"] = max(gate["R1k"].values()) <= 1e-9
    gate["R3k"]["pass"] = gate["R3k"]["pool_lsb"] <= 1e-12 and gate["R3k"]["data_line"] <= 0.02
    gate["pass"] = all(v["pass"] for v in gate.values())
    dec = {"experiment": "S6k", "smoke": smoke, "gate": gate,
           "labels": {k: v["labels"] for k, v in out.items()} if gate["pass"] and not smoke else {},
           "selections": out, "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision_s6k.json", dec, indent=1)
    print(json.dumps({"gate": {k: v["pass"] if isinstance(v, dict) else v for k, v in gate.items()},
                      "selections": {k: {"labels": v["labels"], "criteria": {c: x["holds"] for c, x in v["criteria"].items()}} for k, v in out.items()}}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("run")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--run", help="go on with a run that was stopped")
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    return phase_run(args) if args.phase == "run" else decide(ROOT / args.run)


if __name__ == "__main__":
    sys.exit(main())
