"""S5k: what the final cells of S5i tolerate (protocol: experiments/S5k_protocol.md).

    python experiments/S5k_sensitivity.py run [--smoke]        # prints results/S5k_<stamp>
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

import S5i_poolsignoff as I  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

Q, N, P, E4, T = I.Q, I.N, I.P, I.E4, I.T
CFG = json.loads((ROOT / "experiments" / "S5k_config.json").read_text())
PT = CFG["pcm_temperature"]
FILES = ["experiments/S5k_config.json", "experiments/S5k_sensitivity.py", "experiments/S5k_protocol.md",
         "experiments/S5i_poolsignoff.py", "experiments/S5i_config.json", "experiments/S5i_amendment_2.json",
         "experiments/S5f_terms.py", "experiments/S4p_nonisothermal.py", "experiments/E4_forest_system.py",
         "src/pcm_acam/row_model.py"]
_CX: Dict[str, I.Ctx] = {}


def temp_of(tag: str) -> float:
    t = tag.split("_v")[0][2:]
    return -float(t[1:]) if t.startswith("m") else float(t)


def vdd_of(tag: str) -> float:
    return float(tag.split("_v")[1]) / 100.0 if "_v" in tag else 1.8


def kelvin(pair: str) -> List[float]:
    return [temp_of(tg) + PT["kelvin_offset"] for tg in pair.split(">")]


def inv_t(pair: str) -> float:
    """|1/T_R - 1/T_P| in 1/K."""
    tp, tr = kelvin(pair)
    return abs(1.0 / tr - 1.0 / tp)


def lsb_per_mev(cx: I.Ctx, pair: str, ls: str) -> float:
    """The S4t term: 15 sigma_zeta rms_l(G_l / dG) for an activation-energy spread of 1 meV."""
    return 15.0 * 1e-3 / PT["k_eV_per_K"] * inv_t(pair) * cx.tm.g_rms[ls]


def factor_of(option: dict, tp_c: float, tr_c: float) -> float:
    """Conductance at the read temperature over conductance at the programming temperature, common to all devices."""
    if "alpha_per_K" in option:
        a_, t0 = option["alpha_per_K"], option["t0_c"]
        return (1.0 + a_ * (tp_c - t0)) / (1.0 + a_ * (tr_c - t0))
    k, off = PT["k_eV_per_K"], PT["kelvin_offset"]
    return math.exp(-option["ea_eV"] / k * (1.0 / (tr_c + off) - 1.0 / (tp_c + off)))


def alpha_of(f: float, tp_c: float, tr_c: float, t0: float) -> Optional[float]:
    """The resistance coefficient per K that gives the factor f, in the form of the projected option."""
    den = (tp_c - t0) - f * (tr_c - t0)
    return None if den == 0.0 else (f - 1.0) / den


def points_model(cx: I.Ctx, scn: str, ks: str, col: str) -> List[dict]:
    """Every stored point (pair, drift factor) of the scenario: cell error over the guard and the three terms, with
    the replica term split into the estimate alone and its q."""
    node, d_v = ks.split("|")[1], float(ks.split("|")[2])
    g, ls = cx.guard[node], T.lk(col)
    out = []
    for pr, cols in cx.vals.get(ks, {}).items():
        if pr not in cx.pairs[scn] or col not in cols or cx.edl.get(ks, {}).get(pr.split(">")[1]) is None:
            continue
        st = cols[col]
        for e, a in ((st[0], st[1]), (st[2], 1.0), (st[3], cx.a["1y"]), (st[4], cx.a["1d"]), (st[5], cx.a["30d"])):
            out.append({"pair": pr, "a": a, "cell": I.fin(e) / g, "rep0": cx.tm0.e_rep(a, ls), "q": cx.q[round(a, 12)],
                        "dl": cx.edl[ks][pr.split(">")[1]][ls][cx.gi(a)], "sl": cx.tm.e_sl(a, d_v, node, ls)})
    return out


def budget(p: dict, r: float, div: float = 12.0, extra: float = 0.0) -> float:
    """div 12: the held estimate is centred in its step (S5i); div 3: it is the estimate at the update."""
    return math.sqrt(p["cell"] ** 2 + p["rep0"] ** 2 * (1.0 + r * r / (div * p["q"] ** 2)) + p["dl"] ** 2 + p["sl"] ** 2
                     + extra ** 2)


def r_tol(p: dict, L: float) -> float:
    """Largest update threshold with the budget at L (0 if the point exceeds without staleness)."""
    room = (L * L - p["cell"] ** 2 - p["dl"] ** 2 - p["sl"] ** 2) / p["rep0"] ** 2 - 1.0
    return math.sqrt(12.0 * p["q"] ** 2 * room) if room > 0 else 0.0


def e_sys_of(lv: dict, top: int) -> float:
    """Larger branch type; infinite if a level has no usable instance."""
    v = list(I.enc_rms(lv, top).values())
    return math.inf if any(not math.isfinite(x) for x in v) else max(v)


def cond_job(job: dict) -> dict:
    run = Path(job["s5i"])
    if str(run) not in _CX:
        _CX[str(run)] = I.Ctx(run)
    cx = _CX[str(run)]
    row = job["row"]
    scn, ks, col, L, pair = row["scenario"], row["ks"], row["col"], row["L"], row["pair"]
    key = Q.parse_ks(ks)
    fam, node, d_v, k, inv, w, l = key
    g, ls = cx.guard[node], T.lk(col)
    r_run = cx.r_stale
    out = {k_: row[k_] for k_ in ("scenario", "ks", "col", "L", "pair", "slots", "read")}
    mp = points_model(cx, scn, ks, col)
    pp = [{"pair": pair, "name": nm, "a": pt["a"], "cell": pt["e_sys"] / g, "rep0": cx.tm0.e_rep(pt["a"], ls),
           "q": cx.q[round(pt["a"], 12)], "dl": pt["e_DL"], "sl": pt["e_SL"]} for nm, pt in row["points"].items()]
    out["r1k"] = {"model_dev": abs(max(budget(p, r_run) for p in mp) / L - row["model_lower_over_L"]),
                  "pool_dev": max(abs(budget(p, r_run) / L - row["points"][p["name"]]["budget_sys_over_L"]) for p in pp)}
    # A: update threshold
    lim = min(mp + pp, key=lambda p: r_tol(p, L))
    rt = r_tol(lim, L)
    out["update"] = {"per_r": {f"{r:g}": {"model_over_L": max(budget(p, r) for p in mp) / L,
                                          "pool_over_L": max(budget(p, r) for p in pp) / L,
                                          "model_over_L_one_sided": max(budget(p, r, 3.0) for p in mp) / L,
                                          "pool_over_L_one_sided": max(budget(p, r, 3.0) for p in pp) / L}
                               for r in CFG["update_thresholds_r"]},
                     "r_tolerated_model": min(r_tol(p, L) for p in mp),
                     "r_tolerated_pool": min(r_tol(p, L) for p in pp), "r_tolerated": rt}
    out["r1k"]["tolerated_r_dev"] = abs(budget(lim, rt) / L - 1.0) if rt > 0 else 0.0
    # B: activation-energy spread held against the cell budget (S4t)
    best, span = None, None
    for src, pts in (("model", mp), ("pool", pp)):
        for p in pts:
            c = lsb_per_mev(cx, p["pair"], ls)
            if c == 0.0:
                continue
            s = math.sqrt(max(L * L - budget(p, r_run) ** 2, 0.0)) / c
            tp, tr = kelvin(p["pair"])
            d = inv_t(p["pair"]) * min(s / PT["literature_sigma_meV"], 1.0)
            t_star = 1.0 / (1.0 / tp - d) if tr > tp else 1.0 / (1.0 / tp + d)
            rec = {"sigma_meV": s, "source": src, "pair": p["pair"], "a": p["a"], "lsb_per_meV": c,
                   "span_K": abs(t_star - tp), "t_prog_c": tp - PT["kelvin_offset"],
                   "capped_at_pair": bool(s >= PT["literature_sigma_meV"]),
                   "dev": abs(budget(p, r_run, 12.0, s * c) / L - 1.0) if s > 0 else 0.0}
            if best is None or s < best["sigma_meV"]:
                best = rec
            if span is None or rec["span_K"] < span["span_K"]:
                span = rec
    out["ea"] = None if best is None else {"tolerated": best, "smallest_span": span}
    # C: a temperature factor common to all PCM devices, at the binding pair, in the pools
    tp_tag, tr_tag = pair.split(">")
    tp_c, tr_c = temp_of(tp_tag), temp_of(tr_tag)
    inst = {tg: N.load_pools(ROOT / job["pools"][tg]) for tg in dict.fromkeys([tp_tag, tr_tag])}
    cfg_c = N.cell_cfg_of(cx.cfg4, cx.e3b, key, cx.n)
    cm_p = E4.CellModel(inst[tp_tag], cfg_c, P.DESIGN, "6T2M")
    cm_r = E4.CellModel(inst[tr_tag], cfg_c, P.DESIGN, "6T2M")
    read = None if row["read"] is None else tuple(row["read"])
    top = 14 if col.startswith("e14") else 15
    temps = (27.0,) if scn == "C" else (-40.0, 27.0, 85.0)
    own = {nm: factor_of(o, tp_c, tr_c) for nm, o in PT["options"].items()}
    scen = {nm: sorted({factor_of(o, a_, b_) for a_ in temps for b_ in (-40.0, 27.0, 85.0)})
            for nm, o in PT["options"].items()}
    v_max = min(vdd_of(tr_tag) - PT["v_margin"], PT["sl_full_scale_v"])
    dl_ref = {p["name"]: cx.tm.e_dl(cm_r.map_curve, d_v, node, p["a"])[ls] for p in pp}

    def at_factor(f: float) -> dict:
        rec = {"factor": f, "points": {}, "feasible": True}
        for p in pp:
            a2 = p["a"] * f
            if node == "supply":
                v_top = max(cm_r.v_sp_nom.values()) + d_v / a2          # supply line
                limit = v_max
            else:
                v_top = float(E4.map_voltage(cm_r.map_curve, np.array([1.0]), a2, d_v, cm_r.g_lo, cm_r.g_hi)[0])
                limit = vdd_of(tr_tag) - PT["v_margin"]                # data line at the top of the input range
            if v_top > limit:
                rec["feasible"] = False
            lv = I.levels_any(cm_p, cm_r, cx.n, a2, node, read)
            e_sys = e_sys_of(lv, top)
            tl = I.tails(lv, top)
            share = min(tl[t]["n"] / ((top + 1) * cx.n) for t in P.TYPES)
            dl2 = cx.tm.e_dl(cm_r.map_curve, d_v, node, a2)[ls]
            dl = p["dl"] * dl2 / dl_ref[p["name"]] if dl_ref[p["name"]] > 0 else p["dl"]
            sl = cx.tm.e_sl(a2, d_v, node, ls)
            b = math.sqrt((e_sys / g) ** 2 + p["rep0"] ** 2 * (1.0 + r_run ** 2 / (12.0 * p["q"] ** 2)) + dl ** 2 + sl ** 2)
            rec["points"][p["name"]] = {"a_total": a2, "e_sys": e_sys, "share_ok": share, "e_DL": dl, "e_SL": sl,
                                        "budget_over_L": b / L, "read_voltage_v": d_v / a2 if node == "supply" else d_v,
                                        "line_voltage_v": v_top}
        rec["worst_budget_over_L"] = max(v["budget_over_L"] for v in rec["points"].values())
        return rec

    base = at_factor(1.0)
    r3 = max(abs(base["points"][p["name"]]["e_sys"] - row["points"][p["name"]]["e_sys"]) for p in pp)
    dl_dev = max(abs(dl_ref[p["name"]] / p["dl"] - 1.0) for p in pp if p["dl"] > 0) if any(p["dl"] > 0 for p in pp) else 0.0

    def judged(rec: dict) -> dict:
        ok = all(v["budget_over_L"] <= 1.0
                 and v["share_ok"] >= base["points"][nm]["share_ok"] - PT["share_drop_allowed"]
                 for nm, v in rec["points"].items())
        rec["within"] = bool(rec["feasible"] and ok)
        return rec

    grid = sorted(PT["factor_grid"])
    table = [judged(base if f == 1.0 else at_factor(f)) for f in grid]
    i1 = grid.index(1.0)
    lo = hi = None
    if table[i1]["within"]:
        lo, hi = i1, i1
        while hi + 1 < len(grid) and table[hi + 1]["within"]:
            hi += 1
        while lo - 1 >= 0 and table[lo - 1]["within"]:
            lo -= 1
    t0 = PT["options"]["projected_coefficient"]["t0_c"]
    rng = None
    if lo is not None:
        rng = {"low": grid[lo], "high": grid[hi], "low_at_grid_end": lo == 0, "high_at_grid_end": hi == len(grid) - 1,
               "first_outside_low": None if lo == 0 else grid[lo - 1],
               "first_outside_high": None if hi == len(grid) - 1 else grid[hi + 1]}
        if tp_c != tr_c:
            rng["alpha_per_K_at_low"] = alpha_of(grid[lo], tp_c, tr_c, t0)
            rng["alpha_per_K_at_high"] = alpha_of(grid[hi], tp_c, tr_c, t0)
    opts = {}
    r3b = 0.0
    for nm in PT["options"]:
        rec = judged(at_factor(own[nm])) if own[nm] != 1.0 else dict(table[i1])
        sc = [judged(at_factor(f)) if f != 1.0 else table[i1] for f in scen[nm]]
        opts[nm] = {"own_pair": rec, "scenario_factors": [{"factor": s_["factor"], "within": s_["within"],
                                                           "feasible": s_["feasible"],
                                                           "worst_budget_over_L": s_["worst_budget_over_L"]} for s_ in sc],
                    "all_scenario_factors_within": bool(all(s_["within"] for s_ in sc))}
    if read is None and tp_c != tr_c:                 # R3k: another evaluation path at a factor other than 1
        f = own["projected_coefficient"]
        for p in pp:
            ref = P.cell_levels_2(inst[tp_tag], inst[tr_tag], cfg_c, node, cx.n, p["a"] * f, "tracked")
            r3b = max(r3b, I.dev_of(ref, I.levels_any(cm_p, cm_r, cx.n, p["a"] * f, node, None)))
    # the room at the binding pair as a temperature difference between replicas and array
    room = min(math.sqrt(max(L * L - budget(p, r_run) ** 2, 0.0)) for p in pp)
    tr_k = tr_c + PT["kelvin_offset"]
    slope = {"projected_coefficient": PT["dlnG_dT_per_K"]["projected_coefficient"],
             "arrhenius_0.2eV": PT["options"]["arrhenius_0.2eV"]["ea_eV"] / (PT["k_eV_per_K"] * tr_k ** 2)}
    out["factor"] = {"temps_c": [tp_c, tr_c], "linear_read": read is None, "grid": table, "tolerated": rng,
                     "options": opts, "r3k_dev": r3, "r3k_other_path_dev": r3b, "dl_curve_dev": dl_dev,
                     "share_ok_at_1": min(v["share_ok"] for v in base["points"].values()),
                     "replica_array_difference_K": {nm: room / (15.0 * s_ * cx.tm.g_rms[ls]) for nm, s_ in slope.items()}}
    return out


def s5f_counts(cx: I.Ctx) -> dict:
    """The arithmetic of S5i amendment 2 on the S5f records: lower bound of every chosen record with the staleness."""
    sel = json.loads((ROOT / CFG["s5f_run"] / "selections.json").read_text())["selections"]
    recs = []
    for x in sel:
        col = I.col_of(x["group"])
        for tab in ("U", "M"):
            for r in x[tab].values():
                if isinstance(r, dict) and "ks" in r and "L_lsb" in r:
                    recs.append((x["scenario"], r["ks"], col, r["L_lsb"]))
    out = {"records": len(recs)}
    for r_ in CFG["amendment_2_counts"]:
        v = [max(budget(p, float(r_)) for p in points_model(cx, scn, ks, col)) / L for scn, ks, col, L in recs]
        out[r_] = [sum(x > 1.0 for x in v), max(v)]
    return out


def quart(v: List[Optional[float]]) -> Optional[dict]:
    v = sorted(x for x in v if x is not None and math.isfinite(x))
    return None if not v else {"n": len(v), "min": v[0], "q1": float(np.percentile(v, 25)),
                               "median": float(np.percentile(v, 50)), "q3": float(np.percentile(v, 75)), "max": v[-1]}


def phase_run(args) -> int:
    run = make_run_dir(ROOT / "results", "S5k", args.smoke)
    log = make_logger(run / "run.log")
    s5i = ROOT / (CFG["s5i_smoke_run"] if args.smoke else CFG["s5i_run"])
    st = json.loads((s5i / "state.json").read_text())
    if not args.smoke and st["status"] != "confirmed":
        raise SystemExit(f"the S5i run is not confirmed (status {st['status']})")
    t0 = time.time()
    write_json(run / "config_used.json", CFG, indent=1)
    info = {"experiment": "S5k", "smoke": args.smoke, "s5i_run": s5i.name, "s5i_state": st,
            "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": {f: sha256_file(ROOT / f) for f in FILES}}
    rows = json.loads((s5i / f"confirm_r{st['round']}.json").read_text())["rows"]
    pools = {}
    for r in range(st["round"] + 1):
        f = s5i / f"confirm_r{r}.json"
        if f.exists():
            pools.update(json.loads(f.read_text())["pools"])
    if args.smoke:
        rows = rows[:CFG["smoke"]["max_conditions"]]
    jobs = []
    for row in rows:
        fam, node, d_v, k, inv, w, l = Q.parse_ks(row["ks"])
        jobs.append({"s5i": str(s5i), "row": row,
                     "pools": {tg: pools[f"{N.hw_name((k, inv, w, l))}@{tg}"]["file"] for tg in row["pair"].split(">")}})
    log(f"run: {len(jobs)} conditions of {s5i.name}")
    with ProcessPoolExecutor(max_workers=CFG["workers"]) as ex:
        res = list(ex.map(cond_job, jobs))
    write_json(run / "conditions.json", {"conditions": res}, indent=1)
    cx = I.Ctx(s5i)
    a1y, r_run = cx.a["1y"], cx.r_stale
    # checks
    exp = CFG["amendment_2_counts"]
    am = {k_: list(v) for k_, v in exp.items()} if args.smoke else s5f_counts(cx)   # the smoke holds no S5f records
    am["computed"] = not args.smoke
    r1 = {"max_model_dev": max(c["r1k"]["model_dev"] for c in res), "max_pool_dev": max(c["r1k"]["pool_dev"] for c in res),
          "max_tolerated_r_dev": max(c["r1k"]["tolerated_r_dev"] for c in res),
          "max_tolerated_sigma_dev": max([c["ea"]["tolerated"]["dev"] for c in res if c["ea"]], default=0.0),
          "amendment_2": am}
    r1["pass"] = bool(max(r1[k_] for k_ in ("max_model_dev", "max_pool_dev", "max_tolerated_r_dev",
                                           "max_tolerated_sigma_dev")) <= 1e-9
                      and all(am[k_][0] == exp[k_][0] and abs(am[k_][1] - exp[k_][1]) <= 5e-5 for k_ in exp))
    r2v = {pr: lsb_per_mev(cx, pr, "l16") for pr in PT["s4t_lsb_per_mev"]}
    r2 = {"values": r2v, "pass": bool(all(abs(v - PT["s4t_lsb_per_mev"][pr]) <= 1e-3 for pr, v in r2v.items()))}
    r3 = {"max_dev_lsb": max(c["factor"]["r3k_dev"] for c in res),
          "max_other_path_dev_lsb": max(c["factor"]["r3k_other_path_dev"] for c in res),
          "max_dl_curve_dev": max(c["factor"]["dl_curve_dev"] for c in res)}
    r3["pass"] = bool(r3["max_dev_lsb"] <= 1e-12 and r3["max_other_path_dev_lsb"] <= 1e-9 and r3["max_dl_curve_dev"] <= 0.02)
    gate = bool(r1["pass"] and r2["pass"] and r3["pass"])
    # A
    upd = {}
    for r in CFG["update_thresholds_r"]:
        k_ = f"{r:g}"
        pr_ = [c["update"]["per_r"][k_] for c in res]
        upd[k_] = {"updates_first_year_drift_only": math.ceil(abs(math.log(a1y)) / -math.log(1.0 - r)),
                   "exceed_model": sum(x["model_over_L"] > 1.0 for x in pr_),
                   "exceed_pool": sum(x["pool_over_L"] > 1.0 for x in pr_),
                   "exceed_either": sum(max(x["model_over_L"], x["pool_over_L"]) > 1.0 for x in pr_),
                   "worst_over_L": max(max(x["model_over_L"], x["pool_over_L"]) for x in pr_),
                   "exceed_either_one_sided": sum(max(x["model_over_L_one_sided"], x["pool_over_L_one_sided"]) > 1.0
                                                  for x in pr_)}
    groups = {f"{scn} {fam}": [c for c in res if c["scenario"] == scn and c["ks"].startswith(fam)]
              for scn in ("C", "G") for fam in ("U", "M")}
    rt = {"all": quart([c["update"]["r_tolerated"] for c in res]),
          **{k_: quart([c["update"]["r_tolerated"] for c in v]) for k_, v in groups.items()}}
    # B
    lit = PT["literature_sigma_meV"]
    ea = {k_: {"sigma_meV": quart([c["ea"]["tolerated"]["sigma_meV"] for c in v if c["ea"]]),
               "smallest_span_K": quart([c["ea"]["smallest_span"]["span_K"] for c in v if c["ea"]]),
               "smallest_span_K_by_programming_temperature": {
                   f"{t:g}": quart([c["ea"]["smallest_span"]["span_K"] for c in v
                                    if c["ea"] and c["ea"]["smallest_span"]["t_prog_c"] == t]) for t in (-40.0, 27.0, 85.0)}}
          for k_, v in groups.items()}
    slot = {(c["scenario"], s): c for c in res for s in c["slots"]}
    ratios = []
    for (scn, s), cm_ in sorted(slot.items()):
        grp, fam, nodes = s.split(" ")
        cu = slot.get((scn, f"{grp} U {nodes.split('>')[0]}")) if fam == "M" else None
        if cu and cu["ea"] and cm_["ea"] and cu["ea"]["tolerated"]["sigma_meV"] > 0:
            ratios.append({"scenario": scn, "slot": s, "sigma_U_meV": cu["ea"]["tolerated"]["sigma_meV"],
                           "sigma_M_meV": cm_["ea"]["tolerated"]["sigma_meV"],
                           "ratio": cm_["ea"]["tolerated"]["sigma_meV"] / cu["ea"]["tolerated"]["sigma_meV"]})
    # C
    lin = [c for c in res if c["factor"]["linear_read"]]
    fac = {}
    for nm in PT["options"]:
        fac[nm] = {}
        for lab, sel in (("linear_read", lin), ("nonlinear_read", [c for c in res if not c["factor"]["linear_read"]])):
            two = [c for c in sel if c["factor"]["temps_c"][0] != c["factor"]["temps_c"][1]]
            fac[nm][lab] = {
                "conditions": len(sel), "pair_with_two_temperatures": len(two),
                "within_at_own_pair": sum(c["factor"]["options"][nm]["own_pair"]["within"] for c in two),
                "not_feasible_at_own_pair": sum(not c["factor"]["options"][nm]["own_pair"]["feasible"] for c in two),
                "within_at_every_factor_of_the_scenario": sum(c["factor"]["options"][nm]["all_scenario_factors_within"]
                                                              for c in sel),
                "by_scenario": {scn: {"conditions": sum(c["scenario"] == scn for c in sel),
                                      "within_at_every_factor": sum(c["factor"]["options"][nm]["all_scenario_factors_within"]
                                                                    for c in sel if c["scenario"] == scn)}
                                for scn in ("C", "G")},
                "worst_budget_over_L_at_own_pair": quart([c["factor"]["options"][nm]["own_pair"]["worst_budget_over_L"]
                                                          for c in two])}
    tol = [c["factor"]["tolerated"] for c in res]
    rng = {"not_within_at_factor_1": sum(t_ is None for t_ in tol),
           "low": quart([t_["low"] for t_ in tol if t_]), "high": quart([t_["high"] for t_ in tol if t_]),
           "low_at_grid_end": sum(t_["low_at_grid_end"] for t_ in tol if t_),
           "high_at_grid_end": sum(t_["high_at_grid_end"] for t_ in tol if t_),
           "by_node": {nd: {"low": quart([c["factor"]["tolerated"]["low"] for c in res
                                          if c["factor"]["tolerated"] and c["ks"].split("|")[1] == nd]),
                            "high": quart([c["factor"]["tolerated"]["high"] for c in res
                                           if c["factor"]["tolerated"] and c["ks"].split("|")[1] == nd])}
                       for nd in ("dac_remap", "supply")}}
    grad = {nm: quart([c["factor"]["replica_array_difference_K"][nm] for c in res]) for nm in PT["options"]}
    pj = fac["projected_coefficient"]["linear_read"]
    labels = {"Q1k": {f"r={k_}": f"MEET_BUDGET_{len(res) - v['exceed_either']}/{len(res)} "
                                 f"({v['updates_first_year_drift_only']} updates in the first year for drift alone)"
                      for k_, v in upd.items()},
              "Q2k": f"S4T_BOOKKEEPING_CELLS_TOLERATING_{lit:g}MEV_"
                     f"{sum(c['ea'] is not None and c['ea']['tolerated']['sigma_meV'] >= lit for c in res)}"
                     f"/{sum(c['ea'] is not None for c in res)}",
              "Q3k": f"PROJECTED_COEFFICIENT_AT_BINDING_PAIR_POOLS_WITHIN_BUDGET_AT_EVERY_FACTOR_OF_THE_SCENARIO_"
                     f"{pj['within_at_every_factor_of_the_scenario']}/{pj['conditions']} (linear read)"}
    out = {"gate": {"R1k": r1, "R2k": r2, "R3k": r3, "pass": gate}, "labels": labels if gate else {},
           "labels_if_gate_passed": labels, "conditions": len(res), "update_threshold_of_the_run": r_run,
           "update_threshold": upd, "r_tolerated": rt, "ea_in_cell_budget": ea, "ea_slot_ratios": ratios,
           "ea_ratio_M_over_U": quart([x["ratio"] for x in ratios]), "temperature_factor": fac,
           "tolerated_factor_range": rng, "replica_array_temperature_difference_K": grad,
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision.json", out, indent=1)
    info.update({"end_jst": out["end_jst"], "elapsed_s": round(time.time() - t0, 1)})
    write_json(run / "run_info.json", info, indent=1)
    log(f"run: done ({info['elapsed_s']} s)")
    print(run.relative_to(ROOT))
    print(json.dumps({"gate": {"R1k": r1["pass"], "R2k": r2["pass"], "R3k": r3["pass"]}, "labels": labels}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("run")
    p.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    return phase_run(args)


if __name__ == "__main__":
    sys.exit(main())
