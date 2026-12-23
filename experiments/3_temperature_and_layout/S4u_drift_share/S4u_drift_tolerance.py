"""S4u: share of the cross-temperature error caused by the PCM drift compensation (Part A), and the PCM
activation-energy spread each design tolerates within the baseline's area (Part B).

Part A evaluates the S4q final cells with S4q's two-point model at drift factors a = 1 (no drift, no compensation),
a(1 day), a(30 days) and a(1 year), at all temperature pairs of each cell's binding corner and supply.
Part B searches all candidate rows of the S4q spaces: for each group, the co-design row and the baseline row of at
most the baseline-of-record's area and energy that tolerate the largest spread, with the S4q clipping rule.

    python experiments/S4u_drift_tolerance.py init [--smoke]
    python experiments/S4u_drift_tolerance.py run --run results/S4u_<stamp> [--workers 2]
    python experiments/S4u_drift_tolerance.py decide --run results/S4u_<stamp>

Plan: experiments/S4u_config.json; written description: experiments/S4u_protocol.md.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
import zlib
from pathlib import Path
from typing import Dict, List

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402
import S4t_pcm_temperature as T  # noqa: E402

from pcm_acam.io_utils import environment_info, make_run_dir, now_jst, write_json  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S4u_config.json"
PROTOCOL = ROOT / "experiments" / "S4u_protocol.md"
CODE = Path(__file__).resolve()
TEMPS = (-40, 27, 85)


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text())


def hashes(cfg_q: dict) -> Dict[str, str]:
    out = {str(p.relative_to(ROOT)): S.sha256_file(p) for p in
           (CFG_PATH, PROTOCOL, CODE, ROOT / "experiments" / "S4t_config.json",
            ROOT / "experiments" / "S4t_pcm_temperature.py")}
    out.update(S.hashes(cfg_q))
    return out


# ----------------------------------------------------------------------------------------------- Part A job
_CFGS = None
_MODELS: Dict[str, object] = {}


def _model(tag: str):
    global _CFGS
    if _CFGS is None:
        _CFGS = S.load_all()
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = _CFGS
    if tag not in _MODELS:
        _MODELS[tag] = S.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, tag)
    return _MODELS[tag]


def part_a_job(job: dict) -> dict:
    t0 = time.time()
    jcfg = S.load_all()[1] if _CFGS is None else _CFGS[1]
    grid = S.J.nl_grid(jcfg)
    key = S.parse_ks(job["ks"])
    corner, vdd = job["combo"]
    tags = {t: S.tag_of(corner, t, vdd) for t in TEMPS}
    m27 = _model(tags[27])
    facs = {"none": 1.0, "1d": m27.a["1d"], "30d": m27.a["30d"], "1y": m27.a["1y"]}
    out = {}
    for tp in TEMPS:
        for tr in TEMPS:
            mp, mr = _model(tags[tp]), _model(tags[tr])
            out[f"{tags[tp]}>{tags[tr]}"] = {name: S.pair_values(mp, mr, key, a, grid)[0] for name, a in facs.items()}
    return {"ks": job["ks"], "combo": [corner, vdd], "a": facs, "values": out, "elapsed_s": round(time.time() - t0, 1)}


# ----------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    cfg_q = json.loads((ROOT / cfg["reuse"]["s4q_config"]).read_text())
    run = make_run_dir(ROOT / "results", "S4u", args.smoke)
    write_json(run / "run_info_init.json", {"experiment": "S4u", "phase": "init", "smoke": args.smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": hashes(cfg_q), "environment": environment_info()})
    write_json(run / "config_used.json", cfg)
    print(run.relative_to(ROOT))
    return 0


def final_selections(q_run: Path) -> List[dict]:
    return [x for x in json.loads((q_run / "selections.json").read_text())["selections"]
            if x["scenario"] in ("C", "G") and not x.get("model_only") and x.get("status") == "decided"]


def phase_run(args) -> int:
    cfg = load_cfg()
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    run = ROOT / args.run
    smoke = run.name.endswith("_smoke")
    q_run = ROOT / cfg["reuse"]["s4q_run"]
    plan = json.loads((q_run / "plan.json").read_text())
    log = S.make_logger(run / "run.log")
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"experiment": "S4u", "phase": "run", "start_jst": now_jst().isoformat(timespec="seconds"),
                "sha256": hashes(cfg_q), "workers": args.workers})
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    sel = S.Selector(cfg_q, plan, base, T.Store(cfg_q, run, tags25, q_run), tags25, guard, False)
    store = sel.store
    groups = {g["name"]: g for g in S.group_defs(cfg_q, jcfg)}
    finals = final_selections(q_run)

    # ---- Part A
    pa_path = run / "part_a.json"
    pa = json.loads(pa_path.read_text()) if pa_path.exists() else {"cells": {}}
    cells: Dict[str, dict] = {}
    for x in finals:
        if float(x["group"].split("|")[-1]) not in (0.2, 0.3):
            continue
        g = groups[x["group"]]
        for des, fac in (("U", 1.10), ("M", 1.0), ("Mplus", 1.0)):
            if not x.get(des):
                continue
            ks = x[des]["ks"]
            b = S.binding(sel, x["scenario"], g, ks, fac)
            c = cells.setdefault(ks, {"best": -1.0, "pair": None, "roles": []})
            c["roles"].append({"scenario": x["scenario"], "group": x["group"], "designer": des, "factor": fac,
                               "limit_lsb": b["limit_lsb"], "e_over_limit_1y": b["e_over_limit"], "pair": b["pair"]})
            if b["e_over_limit"] > c["best"]:
                c["best"], c["pair"] = b["e_over_limit"], b["pair"]
    order = sorted(cells)
    if smoke:
        order = order[:cfg["smoke"]["part_A_cells"]]
    jobs = []
    for ks in order:
        if ks in pa["cells"]:
            continue
        corner, temp, vdd = None, None, None
        name, _ = base.combo_of_tag[cells[ks]["pair"][1]]
        corner, vdd = next((c_, v_) for c_, v_ in S.combos(cfg_q) if S.combo_name(c_, v_) == name)
        jobs.append({"ks": ks, "combo": [corner, vdd]})
    log(f"Part A: {len(order)} cells, {len(jobs)} to evaluate")

    def on_a(r_):
        r_["roles"] = cells[r_["ks"]]["roles"]
        pa["cells"][r_["ks"]] = r_
        write_json(pa_path, S.s4.clean(pa), indent=1)
        log(f"Part A {r_['ks']} at {r_['combo']} ({r_['elapsed_s']} s)")
    if jobs:
        S.run_pool(part_a_job, jobs, args.workers, on_a)

    # ---- Part B
    pt = json.loads((ROOT / cfg["reuse"]["s4t_config"]).read_text())["pcm_temperature"]
    unit = T.PCMSpaces(base, 1.0, pt)
    pb_cfg = cfg["part_B"]
    max_cp = cfg["smoke"]["max_new_mc_cellpoints"] if smoke else pb_cfg["max_new_mc_cellpoints"]
    max_e2 = cfg["smoke"]["max_new_energy_rows"] if smoke else pb_cfg["max_new_energy_rows"]
    cs = cfg_q["clipping_signoff"]
    mcfg = cfg_q["monte_carlo"]

    def sigma_vec(scn: str, col: str, lim: np.ndarray) -> np.ndarray:
        s = np.full(base.n, np.inf)
        for tp, tr in sel.ent[scn][0]:
            e = np.asarray(base.err(tp, tr, col), float)
            e = np.where(np.isfinite(e), e, np.inf)
            t = unit.term(tp, tr, col)
            if t == 0.0:
                s = np.where(e <= lim * (1 + 1e-12), s, -np.inf)
            else:
                s = np.minimum(s, np.sqrt(np.maximum(lim * lim - e * e, 0.0)) / t)
        return s

    todo = [(scn, x) for x in finals for scn in pb_cfg["scenarios"]
            if x["scenario"] == scn and x.get("U") and x.get("M")
            and (not smoke or x["group"] in cfg["smoke"]["groups"])]
    results: Dict[str, dict] = {}
    status = "decided"
    while True:
        need_e2: Dict[int, set] = {}
        need_mc: Dict[tuple, int] = {}
        for scn, x in todo:
            g = groups[x["group"]]
            iu = base.keys.index(x["U"]["ks"])
            a_u0, e_u0 = float(base.area[iu]), sel.e2_wc(iu, scn)
            cv, _ = sel.cvals(scn, g["enc"])
            cmax = np.max(cv, axis=0)
            feas = sel.feasible(scn)
            res = {"scenario": scn, "group": x["group"], "U0": x["U"]["ks"], "A_U0": a_u0, "E_U0": e_u0,
                   "M0": x["M"]["ks"]}
            for des, fam, fac in (("M_star", "M", 1.0), ("U_star", "U", 1.10)):
                lim = fac * g["target_lsb"] * sel.node_guard
                sv = sigma_vec(scn, g["col"], lim)
                ok = feas & (sel.fam == fam) & (base.area <= a_u0 + 1e-12) & (cmax <= cs["cutoff"][fam]) & (sv >= 0)
                idx = sorted(np.nonzero(ok)[0], key=lambda i: (-sv[i], base.area[i], base.keys[i]))
                pick, pend = None, False
                for i in idx:
                    miss = sel.e2_missing(i, scn)
                    if miss:
                        need_e2.setdefault(i, set()).update(miss)
                        pend = True
                        break
                    if sel.e2_wc(i, scn) > e_u0 * (1 + 1e-12):
                        continue
                    st, jobs_, used = sel.clip(i, scn, g["enc"], fam, False)
                    if st == "pending":
                        for hw, tg, b_, ch, p_, n_ in jobs_:
                            need_mc[(tuple(hw), tg, b_, ch, p_)] = n_
                        pend = True
                        break
                    if st == "pass":
                        pick = {"ks": base.keys[i], "area": float(base.area[i]), "E2_fJ": sel.e2_wc(i, scn),
                                "sigma_max_meV": float(sv[i]), "clip_model_max": float(cmax[i]), "mc": used}
                        break
                res[des] = "pending" if pend else pick
            lim_u = 1.10 * g["target_lsb"] * sel.node_guard
            res["U0_sigma_max_meV"] = float(sigma_vec(scn, g["col"], lim_u)[iu])
            results[f"{scn}|{x['group']}"] = res
        if need_e2:
            if len(store.e2_new) + len(need_e2) > max_e2:
                status = "budget_exceeded"
                log("energy budget would be exceeded")
                break
            jobs = []
            for i, tgs in sorted(need_e2.items()):
                fam_, node, d, k, inv, w, l = base.key_t[i]
                recs = {tg: {"inv": inv, "k": k, "w": w, "l": l, "d_v": d, "node": node,
                             "energy_fJ": float(base.iso[tg]["energy_fJ"][i]),
                             "v_sp_UINV": float(base.iso[tg]["v_sp_UINV"][i])} for tg in sorted(tgs)}
                jobs.append({"ks": base.keys[i], "recs": recs})

            def on_e(r_):
                store.e2_new.setdefault(r_["ks"], {}).update(r_["e2"])
                for tg, v in r_["e2"].items():
                    store.e2[(S.parse_ks(r_["ks"]), tg)] = float(v)
                store.save_e2()
            S.run_pool(S.energy_job, jobs, args.workers, on_e)
            log(f"Part B: energies of {len(jobs)} rows")
            continue
        if not need_mc:
            break
        simulated = {(tuple(x["hw"]), x["pvt"]) for x in store.mc_new} | {(k_[0], k_[1]) for k_ in need_mc}
        if len(simulated) > max_cp:
            status = "budget_exceeded"
            log(f"{len(simulated)} new Monte Carlo cell-points would exceed {max_cp}")
            break
        jobs = []
        for (hw, tg, b_, ch, p_), n_ in sorted(need_mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2],
                                                                               kv[0][3], kv[0][4])):
            seed = [mcfg["base_seed"], zlib.crc32(S.cell_name(hw).encode()), plan["tags"].index(tg),
                    S.BRANCHES.index(b_), ch, p_]
            jobs.append({"hw": list(hw), "pvt": tg, "branch": b_, "chunk": ch, "part": p_, "n": n_, "seed": seed})
        log(f"Part B: {len(jobs)} Monte Carlo jobs")

        def on_mc(r_):
            store.add_mc(r_)
            log(f"{r_['cell']} {r_['pvt']} {r_['branch']} chunk {r_['chunk']} part {r_['part']} ({r_['elapsed_s']} s)")
        S.run_pool(S.mc_job, jobs, args.workers, on_mc)
    write_json(run / "part_b.json", S.s4.clean({"status": status, "results": results,
                                                 "n_e2_rows_new": len(store.e2_new), "n_mc_new": len(store.mc_new),
                                                 "e2_conflicts": store.e2_conflicts,
                                                 "mc_duplicates": store.duplicates}), indent=1)
    log(f"Part B: {status}")
    return 0


def phase_decide(args) -> int:
    cfg = load_cfg()
    cfg_q = json.loads((ROOT / cfg["reuse"]["s4q_config"]).read_text())
    run = ROOT / args.run
    q_run = ROOT / cfg["reuse"]["s4q_run"]
    write_json(run / "run_info_decide.json", {"experiment": "S4u", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg_q)})
    jcfg = S.load_all()[1]
    plan = json.loads((q_run / "plan.json").read_text())
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    pa = json.loads((run / "part_a.json").read_text())["cells"]
    pb = json.loads((run / "part_b.json").read_text())
    # R1u, R2u
    r1_worst, r2_worst, n1 = 0.0, 0.0, 0
    for ks, c in pa.items():
        i = base.keys.index(ks)
        for pk, v in c["values"].items():
            tp, tr = pk.split(">")
            for col, x in v["1y"].items():
                if col not in ("e15", "e14", "e14_nl") and not col.startswith("e15|"):
                    continue
                s = float(base.err(tp, tr, col)[i])
                d = abs(x - s)
                if d > 1e-12:
                    r1_worst = max(r1_worst, d / max(abs(s), 1e-300))
                n1 += 1
            if tp == tr:
                for col in ("e15", "e14"):
                    r2_worst = max(r2_worst, abs(v["none"][col]))
    r1 = {"pass": r1_worst <= 1e-9 and n1 > 0, "compared": n1, "largest_rel": r1_worst}
    r2 = {"pass": r2_worst <= 1e-9, "largest_lsb": r2_worst}
    # Q1u, Q2u
    labels, roles = {}, []
    for ks, c in pa.items():
        for role in c["roles"]:
            col = next(g["col"] for g in S.group_defs(cfg_q, jcfg) if g["name"] == role["group"])
            ent = [(tp, tr) for tp, tr in (pk.split(">") for pk in c["values"])
                   if role["scenario"] == "G" or base.combo_of_tag[tp][1] == 27]
            row = {"ks": ks, **{k_: role[k_] for k_ in ("scenario", "group", "designer", "limit_lsb")}}
            for name in ("none", "1d", "30d", "1y"):
                row[f"e_over_limit_{name}"] = max(c["values"][f"{tp}>{tr}"][name][col] for tp, tr in ent) / role["limit_lsb"]
            row["ratio_none_1y"] = row["e_over_limit_none"] / row["e_over_limit_1y"]
            roles.append(row)
    for scn in ("C", "G"):
        rs = [r for r in roles if r["scenario"] == scn]
        if not rs:
            continue
        rat = sorted(r["ratio_none_1y"] for r in rs)
        med = float(np.median(rat))
        labels[f"Q1u_{scn}"] = (f"DRIFT_MAJOR_{scn}" if med <= 0.6 else f"DRIFT_MINOR_{scn}" if med >= 0.9
                                else f"DRIFT_PARTIAL_{scn}") + f" (median {med:.3f}, {rat[0]:.3f}-{rat[-1]:.3f})"
        n_ok = sum(r["e_over_limit_none"] <= 0.5 for r in rs)
        labels[f"Q2u_{scn}"] = f"ROLES_WITHIN_LIMIT_WITHOUT_DRIFT_{scn}_{n_ok}/{len(rs)}"
    # Q3u
    q3 = []
    for k_, r in pb["results"].items():
        tg = float(r["group"].split("|")[-1])
        m, u = r.get("M_star"), r.get("U_star")
        ok = isinstance(m, dict) and isinstance(u, dict)
        q3.append({"key": k_, "target": tg, "M_sigma": m["sigma_max_meV"] if ok else None,
                   "U_sigma": u["sigma_max_meV"] if ok else None,
                   "ratio": (m["sigma_max_meV"] / u["sigma_max_meV"]) if ok and u["sigma_max_meV"] > 0 else None,
                   "M_area": m["area"] if ok else None, "U_area": u["area"] if ok else None,
                   "U0_sigma": r.get("U0_sigma_max_meV"), "decided": ok})
    for scn in ("C", "G"):
        rs = [q for q in q3 if q["key"].startswith(scn + "|") and q["target"] in (0.2, 0.3) and q["decided"]]
        if not rs:
            continue
        wins = sum(q["M_sigma"] > q["U_sigma"] for q in rs)
        labels[f"Q3u_{scn}"] = (f"TOLERANCE_ADVANTAGE_{scn}" if wins >= 0.75 * len(rs) else f"TOLERANCE_MIXED_{scn}") \
            + f" ({wins}/{len(rs)})"
    dec = {"gate": {"R1u": r1, "R2u": r2}, "labels": labels if (r1["pass"] and r2["pass"]) else {},
           "labels_if_gate_passed": labels, "roles": roles, "tolerance": q3, "part_b_status": pb["status"],
           "n_e2_rows_new": pb["n_e2_rows_new"], "n_mc_new": pb["n_mc_new"]}
    write_json(run / "decision.json", S.s4.clean(dec), indent=1)
    print(json.dumps({"R1u": r1, "R2u": r2, "labels": labels}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    for name in ("run", "decide"):
        b = sub.add_parser(name)
        b.add_argument("--run", required=True)
        b.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
