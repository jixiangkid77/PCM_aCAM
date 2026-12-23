"""S4r: device-pool confirmation of the S4q cells selected only for the nonlinear reads.

S4q confirmed in device pools the cells of its linear-read groups at 0.2 and 0.3 LSB in C and G (13 cells, 24
roles). The nonlinear-read groups (level 14: V0 1 V, beta 0; level 15: the nine grid reads) selected further cells,
all at the input remap, whose error does not depend on the PCM read; they rest on the two-point model. Among them is
the baseline of the only group where the advantage failed (C, level 14, nonlinear read, 0.2 LSB), which meets its
limit in the model by 0.97 %, inside the accuracy of the model. This experiment confirms all of them with the S4q
procedure (same pools, evaluation and bootstrap) and replaces a role that exceeds its limit by the next selection of
the S4q rules, confirmed in the same way.

Phases:
    python experiments/S4r_nlconfirm.py init [--smoke]
    python experiments/S4r_nlconfirm.py confirm --run results/S4r_<stamp> [--workers 2]
    python experiments/S4r_nlconfirm.py decide --run results/S4r_<stamp>

Plan: experiments/S4r_config.json; written description: experiments/S4r_protocol.md. Every pool and evaluation whose
output exists is skipped, so the confirm phase can be resumed; the follow-up selections are recomputed from the
stored records at every start.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
import zlib
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as Q  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

N, P, J, s4 = Q.N, Q.P, Q.J, Q.s4
CFG_PATH = ROOT / "experiments" / "S4r_config.json"
PROTOCOL = ROOT / "experiments" / "S4r_protocol.md"
FAILING = ("C", "W14|nonlinear|0.2")


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict) -> Dict[str, str]:
    out = {str(p.relative_to(ROOT)): sha256_file(p) for p in (CFG_PATH, Path(__file__).resolve(), PROTOCOL)}
    out.update(Q.hashes(Q.load_cfg()))
    return out


def qrun_of(cfg: dict) -> Path:
    return ROOT / cfg["reuse"]["s4q_run"]


def is_nonlinear(gname: str) -> bool:
    return gname.split("|")[1] != "linear"


def conf_name(scn: str, ks: str, pair: List[str]) -> str:
    return f"{scn}__{ks.replace('|', '_').replace('/', 'x')}__{pair[0]}__{pair[1]}.json"


# --------------------------------------------------------------------------------------------- stores and selector
class StoreR(Q.Store):
    """The S4q store (stored energies and Monte Carlo records of S4mc ... S4q) plus the records of this run; new
    energies and records are written to this run only."""

    def __init__(self, qcfg: dict, qrun: Path, rrun: Path, tags25: List[str]):
        super().__init__(qcfg, qrun, tags25)
        self.mc_old = self.mc_old + self.mc_new
        self.e2_path = rrun / "energy.json"
        self.e2_new = json.loads(self.e2_path.read_text()) if self.e2_path.exists() else {}
        for ks, d in self.e2_new.items():
            for tg, v in d.items():
                self.e2[(Q.parse_ks(ks), tg)] = float(v)
        self.mc_path = rrun / "mc.json"
        self.mc_new = json.loads(self.mc_path.read_text())["rows"] if self.mc_path.exists() else []
        self.index()


class SelectorR(Q.Selector):
    """The S4q selection rules with rows excluded per group and designer (follow-up rounds)."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.excl: Dict[Tuple[str, str, str], set] = {}

    def select(self, scn: str, g: dict, model_only: bool = False) -> dict:
        r, col, enc = g["target_lsb"], g["col"], g["enc"]
        cut = self.cfg["clipping_signoff"]["cutoff"]
        feas = self.feasible(scn)
        em = self.emax(scn, col)
        cv, _ = self.cvals(scn, enc)
        cmax = np.max(cv, axis=0)
        need_e2, need_mc = set(), []
        out = {"scenario": scn, "group": g["name"], "status": "pending"}

        def pool(fams, factor, des):
            lim = factor * r * self.node_guard
            ccut = np.array([cut[f] for f in self.fam])
            ok = feas & np.isin(self.fam, fams) & (em <= lim) & (cmax <= ccut)
            for i in self.excl.get((scn, g["name"], des), ()):
                ok[i] = False
            idx = np.nonzero(ok)[0]
            return sorted(idx, key=lambda i: (self.sp.area[i], self.sp.keys[i])), lim

        def search(fams, factor, cap, des):
            idx, lim = pool(fams, factor, des)
            j = 0
            while j < len(idx):
                a0 = self.sp.area[idx[j]]
                level = [i for i in idx[j:] if abs(self.sp.area[i] - a0) <= 1e-12]
                j += len(level)
                miss = {i: self.e2_missing(i, scn) for i in level}
                if any(miss.values()):
                    for i, m_ in miss.items():
                        if m_:
                            need_e2.add((i, tuple(m_)))
                    return "pending"
                passing, pending = [], False
                for i in level:
                    e2 = self.e2_wc(i, scn)
                    if e2 > cap:
                        continue
                    st, jobs, used = self.clip(i, scn, enc, self.fam[i], False)
                    if st == "pass":
                        passing.append({"ks": self.sp.keys[i], "family": str(self.fam[i]),
                                        "area": float(self.sp.area[i]), "e2_wc": e2,
                                        "e_over_limit": float(em[i] / lim[i]), "clip_model_max": float(cmax[i]),
                                        "mc": used})
                    elif st == "pending":
                        pending = True
                        need_mc.extend(jobs)
                if pending:
                    return "pending"
                if passing:
                    return min(passing, key=lambda t: t["e2_wc"])
            return "none"

        u = search(["U"], 1.10, math.inf, "U")
        if u == "pending":
            out.update({"need_e2": sorted(need_e2), "need_mc": need_mc})
            return out
        if u == "none":
            out.update({"status": "no_U", "U": None, "M": None, "need_e2": [], "need_mc": []})
            return out
        m_ = search(["M"], 1.0, u["e2_wc"], "M")
        if m_ == "pending":
            out.update({"need_e2": sorted(need_e2), "need_mc": need_mc})
            return out
        out.update({"status": "decided", "U": u, "M": None if m_ == "none" else m_, "need_e2": [], "need_mc": []})
        out["ratio_M"] = out["M"]["area"] / u["area"] if out["M"] else None
        return out


def models_and_sel(cfg: dict, rrun: Path):
    qcfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = Q.load_all()
    qrun = qrun_of(cfg)
    qplan = json.loads((qrun / "plan.json").read_text())
    tags25 = J.all_tags(jcfg)
    guard = json.loads((ROOT / qcfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    sp = Q.Spaces(qrun, qplan, J.nl_grid(jcfg))
    store = StoreR(qcfg, qrun, rrun, tags25)
    sel = SelectorR(qcfg, qplan, sp, store, tags25, guard, False)
    groups = {g["name"]: g for g in Q.group_defs(qcfg, jcfg)}
    return qcfg, qplan, sp, store, sel, groups


def resolve(sel: SelectorR, store: StoreR, sp, qplan: dict, scn: str, g: dict, workers: int, budget: dict,
            log) -> dict:
    """Selection of one group with the S4q rules, computing missing energies and Monte Carlo records (S4q jobs and
    seeds) within the budget."""
    qcfg = sel.cfg
    mcfg = qcfg["monte_carlo"]
    while True:
        x = sel.select(scn, g)
        if x["status"] != "pending":
            return x
        if x["need_e2"]:
            if len(store.e2_new) + len(x["need_e2"]) > budget["max_energy_rows"]:
                return dict(x, status="budget_energy")
            jobs = []
            for i, tgs in x["need_e2"]:
                fam, node, d, k, inv, w, l = sp.key_t[i]
                recs = {tg: {"inv": inv, "k": k, "w": w, "l": l, "d_v": d, "node": node,
                             "energy_fJ": float(sp.iso[tg]["energy_fJ"][i]),
                             "v_sp_UINV": float(sp.iso[tg]["v_sp_UINV"][i])} for tg in sorted(tgs)}
                jobs.append({"ks": sp.keys[i], "recs": recs})

            def on_e(r_):
                store.e2_new.setdefault(r_["ks"], {}).update(r_["e2"])
                for tg, v in r_["e2"].items():
                    store.e2[(Q.parse_ks(r_["ks"]), tg)] = float(v)
                store.save_e2()
            Q.run_pool(Q.energy_job, jobs, workers, on_e)
            log(f"follow-up energies: {len(jobs)} rows")
            continue
        need = {}
        for hw, tg, b, ch, p, n in x["need_mc"]:
            need[(tuple(hw), tg, b, ch, p)] = n
        cps = {(tuple(r_["hw"]), r_["pvt"]) for r_ in store.mc_new} | {(k_[0], k_[1]) for k_ in need}
        if len(cps) > budget["max_mc_cellpoints"]:
            return dict(x, status="budget_mc")
        jobs = []
        for (hw, tg, b, ch, p), n in sorted(need.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2],
                                                                         kv[0][3], kv[0][4])):
            seed = [mcfg["base_seed"], zlib.crc32(Q.cell_name(hw).encode()), qplan["tags"].index(tg),
                    Q.BRANCHES.index(b), ch, p]
            jobs.append({"hw": list(hw), "pvt": tg, "branch": b, "chunk": ch, "part": p, "n": n, "seed": seed})

        def on_mc(r_):
            store.add_mc(r_)
            log(f"follow-up Monte Carlo {r_['cell']} {r_['pvt']} {r_['branch']} chunk {r_['chunk']} part "
                f"{r_['part']}: c14 {r_['share'][14]:.4f} c15 {r_['share'][15]:.4f}")
        Q.run_pool(Q.mc_job, jobs, workers, on_mc)


# --------------------------------------------------------------------------------------------- confirmation
def rel(p: Path) -> str:
    try:
        return str(p.relative_to(ROOT))
    except ValueError:
        return str(p)


def pool_path(rrun: Path, qrun: Path, hw: tuple, tg: str) -> Tuple[Path, bool]:
    name = f"{N.hw_name(hw)}@{tg}.npz"
    if (qrun / "pools" / name).exists():
        return qrun / "pools" / name, True
    return rrun / "pools" / name, False


def confirm_cell(job: dict) -> dict:
    """The S4q confirm_job with the pair in the file name and pools taken from S4q where they exist."""
    qcfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = Q.load_all()
    rrun, qrun = Path(job["run"]), Path(job["qrun"])
    out = rrun / "confirm" / conf_name(job["scenario"], job["ks"], job["pair"])
    if out.exists():
        return json.loads(out.read_text())
    t0 = time.time()
    key = Q.parse_ks(job["ks"])
    fam, node, d, k, inv, w, l = key
    n = job["n"]
    hw = (k, inv, w, l)
    inst = {tg: N.load_pools(pool_path(rrun, qrun, hw, tg)[0]) for tg in dict.fromkeys(job["pair"])}
    tp, tr = job["pair"]
    cfg_c = N.cell_cfg_of(cfg4, e3b, key, n)
    a = N.E4.a_uniform(float(cfg4["times_inference_s"]["1y"]), cfg4["pcm_model"]["t0"])
    lv = P.cell_levels_2(inst[tp], inst[tr], cfg_c, node, n, a, "tracked")
    res = {"scenario": job["scenario"], "ks": job["ks"], "pair": job["pair"], "n": n, "roles": job["roles"],
           "round": job["round"], "system": {},
           "pools": {tg: rel(pool_path(rrun, qrun, hw, tg)[0]) for tg in dict.fromkeys(job["pair"])}}
    for enc, top in Q.TOP.items():
        res["system"][enc] = P.summarize(lv, top, qcfg["confirmation"]["bootstrap_replicates"],
                                         [qcfg["confirmation"]["base_seed"], zlib.crc32(job["ks"].encode()), top])
    res["elapsed_s"] = round(time.time() - t0, 1)
    tmp = out.with_suffix(".tmp")
    write_json(tmp, s4.clean(res), indent=1)
    os.replace(tmp, out)
    return res


def round0_cells(cfg: dict, qrun: Path) -> Tuple[List[dict], List[dict]]:
    """Cells of the nonlinear-read groups at the confirmed targets that S4q did not confirm, with the S4q pair rule;
    and the nonlinear roles that S4q's confirmation already covers (same cell, same pair)."""
    sel = json.loads((qrun / "selections.json").read_text())["selections"]
    qconf = {(c["scenario"], c["ks"]): c for c in json.loads((qrun / "confirm_plan.json").read_text())["cells"]
             if c.get("confirmed")}
    cells: Dict[Tuple[str, str], dict] = {}
    for x in sel:
        if x["model_only"] or x["scenario"] not in cfg["cells"]["scenarios"] or x.get("status") != "decided":
            continue
        if float(x["group"].split("|")[2]) not in cfg["cells"]["targets_lsb"] or not is_nonlinear(x["group"]):
            continue
        for des in ("U", "M", "Mplus"):
            y = x.get(des)
            if not y:
                continue
            c = cells.setdefault((x["scenario"], y["ks"]), {"scenario": x["scenario"], "ks": y["ks"], "roles": []})
            c["roles"].append({"group": x["group"], "designer": des, "binding": y["binding"]})
    todo, covered = [], []
    for (scn, ks), c in sorted(cells.items()):
        b = max(c["roles"], key=lambda r_: r_["binding"]["e_over_limit"])["binding"]
        c["pair"] = list(b["pair"])
        if (scn, ks) in qconf and list(qconf[(scn, ks)]["pair"]) == c["pair"]:
            c["covered_by"] = "S4q"
            covered.append(c)
        else:
            todo.append(c)
    return todo, covered


def evaluate_roles(cfg: dict, sp, c: dict, res: dict, tol: dict) -> List[dict]:
    i = sp.index[Q.parse_ks(c["ks"])]
    tp, tr = c["pair"]
    rows = []
    for role in c["roles"]:
        enc = role["group"].split("|")[0]
        col = "e14" if enc == "W14" else "e15"
        lim = role["binding"]["limit_lsb"]
        s_ = res["system"][enc]
        b95 = s_["bootstrap95"]["e_sys"]
        row = {"scenario": c["scenario"], "ks": c["ks"], "pair": c["pair"], "group": role["group"],
               "designer": role["designer"], "round": res.get("round", 0), "limit": lim,
               "model_e_over_limit": role["binding"]["e_over_limit"], "e_sys": s_["e_sys"],
               "e_sys_over_limit": s_["e_sys"] / lim, "boot95_over_limit": [b95[0] / lim, b95[1] / lim],
               "pass_limit": bool(s_["e_sys"] <= lim)}
        for b in Q.TYPES2:
            mod = float(sp.err(tp, tr, f"{col}_{b}")[i])
            sysv = float(s_["enc"][b])
            row[f"model_{b}"], row[f"system_{b}"] = mod, sysv
            row[f"pass_model_{b}"] = bool(abs(mod - sysv) <= max(tol["rel"] * sysv, tol["abs_lsb"]))
        rows.append(row)
    return rows


# --------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    write_json(run / "config_used.json", cfg)
    write_json(run / "run_info_init.json", {"experiment": "S4r", "phase": "init", "smoke": bool(args.smoke),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "sha256": hashes(cfg)})
    write_json(run / "plan.json", {"smoke": bool(args.smoke), "s4q_run": cfg["reuse"]["s4q_run"]}, indent=1)
    make_logger(run / "run.log")("init")
    print(run.relative_to(ROOT))
    return 0


def phase_confirm(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    smoke = plan["smoke"]
    qrun = qrun_of(cfg)
    log = make_logger(run / "run.log")
    write_json(run / f"run_info_confirm_{now_jst().strftime('%H%M%S')}.json",
               {"experiment": "S4r", "phase": "confirm", "start_jst": now_jst().isoformat(timespec="seconds"),
                "sha256": hashes(cfg), "workers": args.workers})
    (run / "pools").mkdir(exist_ok=True)
    (run / "confirm").mkdir(exist_ok=True)
    cc = cfg["smoke"] if smoke else cfg["confirmation"]
    n = cc["n_instances"]
    qcfg, qplan, sp, store, sel, groups = models_and_sel(cfg, run)
    tol = qcfg["validation"]["tolerance"]
    budget = {"max_energy_rows": cc["max_energy_rows"], "max_mc_cellpoints": cc["max_mc_cellpoints"]}
    todo, covered = round0_cells(cfg, qrun)
    if smoke:
        todo = todo[:cfg["smoke"]["n_cells"]]
    t0 = time.time()
    pools_used: set = set()
    rounds = []

    def confirm_round(rnd: int, cells: List[dict]) -> List[dict]:
        jobs, need = [], set()
        for c in cells:
            fam, node, d, k, inv, w, l = Q.parse_ks(c["ks"])
            hw = (k, inv, w, l)
            for tg in c["pair"]:
                p_, from_q = pool_path(run, qrun, hw, tg)
                if not from_q:
                    need.add((hw, tg))
        new = {x for x in need if x not in pools_used}
        if len(pools_used | new) > cc["max_pools"]:
            log(f"round {rnd}: {len(pools_used | new)} pools would exceed the budget of {cc['max_pools']}")
            return []
        pools_used.update(new)
        pjobs = [{"run": str(run), "hw": list(hw), "tag": tg, "n": n} for hw, tg in sorted(new, key=str)]
        Q.run_pool(Q.pool_job, pjobs, args.workers,
                   lambda r_: log(f"pool {N.hw_name(tuple(r_['hw']))}@{r_['tag']}: R1q {r_['R1q']['pass']} "
                                  f"({r_['elapsed_s']} s; {time.time() - t0:.0f} s)"))
        for c in cells:
            jobs.append({"run": str(run), "qrun": str(qrun), "scenario": c["scenario"], "ks": c["ks"],
                         "pair": c["pair"], "roles": c["roles"], "n": n, "round": rnd})
        out = []
        Q.run_pool(confirm_cell, jobs, args.workers, lambda r_: out.append(r_))
        rows = []
        for c in cells:
            res = json.loads((run / "confirm" / conf_name(c["scenario"], c["ks"], c["pair"])).read_text())
            if smoke and rnd == 0 and c is cells[0] and cfg["smoke"].get("force_fail_first_role"):
                res = json.loads(json.dumps(res))
                for enc in res["system"]:
                    res["system"][enc]["e_sys"] = 10.0
            rows += evaluate_roles(cfg, sp, c, res, tol)
        for r_ in rows:
            log(f"round {rnd} {r_['scenario']} {r_['group']} {r_['designer']} {r_['ks']} {r_['pair']}: e_sys / limit "
                f"{r_['e_sys_over_limit']:.4f} (model {r_['model_e_over_limit']:.4f}), pass {r_['pass_limit']}")
        return rows

    rows = confirm_round(0, todo)
    rounds.append({"round": 0, "cells": todo, "rows": rows})
    # follow-up rounds: a U or M role that exceeds its limit is excluded from its group's selection, and the group's
    # new U and M (S4q rules) are confirmed in the next round (a cell already confirmed at the same pair is reused)
    state: Dict[Tuple[str, str], dict] = {}
    failing = [r_ for r_ in rows if not r_["pass_limit"] and r_["designer"] in ("U", "M")]
    for rnd in range(1, cc["max_rounds"] + 1):
        if not failing:
            break
        grp: Dict[Tuple[str, str], dict] = {}
        for r_ in failing:
            key = (r_["scenario"], r_["group"])
            st = state.setdefault(key, {"excluded": {"U": [], "M": []}, "rounds": []})
            if r_["ks"] not in st["excluded"][r_["designer"]]:
                st["excluded"][r_["designer"]].append(r_["ks"])
            sel.excl.setdefault((r_["scenario"], r_["group"], r_["designer"]), set()).add(
                sp.index[Q.parse_ks(r_["ks"])])
            grp[key] = st
        new_cells: Dict[Tuple[str, str, Tuple[str, str]], dict] = {}
        for (scn, gname), st in grp.items():
            g = groups[gname]
            x = resolve(sel, store, sp, qplan, scn, g, args.workers, budget, log)
            st["selection"] = {k_: v for k_, v in x.items() if not k_.startswith("need_")}
            st["rounds"].append(rnd)
            if x["status"] != "decided" or not x.get("M"):
                st["closed"] = x["status"]
                log(f"round {rnd}: {scn} {gname} follow-up selection {x['status']}")
                continue
            for des, fac in (("U", 1.10), ("M", 1.0)):
                b = Q.binding(sel, scn, g, x[des]["ks"], fac)
                ck = (scn, x[des]["ks"], tuple(b["pair"]))
                c = new_cells.setdefault(ck, {"scenario": scn, "ks": x[des]["ks"], "pair": list(b["pair"]),
                                              "roles": []})
                c["roles"].append({"group": gname, "designer": des, "binding": b})
            log(f"round {rnd}: {scn} {gname} follow-up U {x['U']['ks']} M {x['M']['ks']} ratio {x['ratio_M']:.3f}")
        cells = list(new_cells.values())
        rows = confirm_round(rnd, cells) if cells else []
        rounds.append({"round": rnd, "cells": cells, "rows": rows})
        for (scn, gname), st in grp.items():
            mine = [r_ for r_ in rows if r_["scenario"] == scn and r_["group"] == gname]
            st["last_round_pass"] = bool(mine) and all(r_["pass_limit"] for r_ in mine)
        failing = [r_ for r_ in rows if not r_["pass_limit"] and r_["designer"] in ("U", "M")]
    out = {"round0_covered_by_s4q": covered, "rounds": rounds,
           "followups": {f"{k_[0]}|{k_[1]}": v for k_, v in state.items()}, "pools_built": len(pools_used),
           "n_mc_new": len(store.mc_new), "n_e2_rows_new": len(store.e2_new), "elapsed_s": round(time.time() - t0, 1)}
    write_json(run / "confirm_result.json", s4.clean(out), indent=1)
    log(f"confirm phase done: {len(todo)} cells in round 0, {len(rounds) - 1} follow-up rounds, {len(pools_used)} "
        f"pools built ({time.time() - t0:.0f} s)")
    return 0


def phase_decide(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    qrun = qrun_of(cfg)
    log = make_logger(run / "decide.log")
    write_json(run / "run_info_decide.json", {"experiment": "S4r", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg)})
    qcfg, qplan, sp, store, sel, groups = models_and_sel(cfg, run)
    tol = qcfg["validation"]["tolerance"]
    checks, out = {}, {}
    # R1r: the S4q selections of the nonlinear groups (C, G, 0.2 and 0.3 LSB) are reproduced from the stored records
    qsel = {(x["scenario"], x["group"]): x for x in json.loads((qrun / "selections.json").read_text())["selections"]
            if not x["model_only"]}
    r1 = []
    for (scn, gname), x in sorted(qsel.items()):
        if scn not in cfg["cells"]["scenarios"] or not is_nonlinear(gname):
            continue
        if float(gname.split("|")[2]) not in cfg["cells"]["targets_lsb"]:
            continue
        y = sel.select(scn, groups[gname])
        same = (y.get("status") == x.get("status") and all((y.get(d) or {}).get("ks") == (x.get(d) or {}).get("ks")
                                                           for d in ("U", "M")))
        r1.append({"scenario": scn, "group": gname, "pass": bool(same)})
    out["R1r"] = {"groups": len(r1), "pass": bool(r1) and all(x["pass"] for x in r1),
                  "failed": [x for x in r1 if not x["pass"]]}
    checks["R1r"] = out["R1r"]["pass"]
    # R2r: every new pool's nominal switching points equal the model's
    r2 = []
    for p in sorted((run / "pools").glob("*.json")):
        x = json.loads(p.read_text())
        r2.append({"pool": p.stem, "pass": bool(x["R1q"]["pass"])})
    out["R2r"] = {"pools": len(r2), "pass": all(x["pass"] for x in r2)}
    checks["R2r"] = out["R2r"]["pass"]
    # R3r: the confirmation code reproduces one S4q evaluation exactly (S4q pools)
    ref = cfg["checks"]["R3r_reference"]
    qres = json.loads((qrun / "confirm" / f"{ref['scenario']}__{ref['ks'].replace('|', '_').replace('/', 'x')}.json")
                      .read_text())
    rres = confirm_cell({"run": str(run), "qrun": str(qrun), "scenario": ref["scenario"], "ks": ref["ks"],
                         "pair": qres["pair"], "roles": qres["roles"], "n": qres["n"], "round": "R3r"})
    diff = max(abs(rres["system"][e]["e_sys"] - qres["system"][e]["e_sys"]) for e in Q.TOP)
    diff_b = max(abs(a_ - b_) for e in Q.TOP for a_, b_ in zip(rres["system"][e]["bootstrap95"]["e_sys"],
                                                               qres["system"][e]["bootstrap95"]["e_sys"]))
    out["R3r"] = {"reference": ref, "max_abs_diff_e_sys": diff, "max_abs_diff_boot": diff_b,
                  "pass": bool(diff <= 1e-12 and diff_b <= 1e-12)}
    checks["R3r"] = out["R3r"]["pass"]
    labels: Dict[str, str] = {}
    cr = json.loads((run / "confirm_result.json").read_text()) if (run / "confirm_result.json").exists() else None
    if cr:
        rows0 = cr["rounds"][0]["rows"]
        # completeness: every U and M role of the nonlinear groups is evaluated in round 0 or covered by S4q
        have = {(x["scenario"], x["group"], x["designer"]) for x in rows0}
        have |= {(c["scenario"], r_["group"], r_["designer"]) for c in cr["round0_covered_by_s4q"] for r_ in c["roles"]}
        missing = [f"{scn}:{gname}:{d}" for (scn, gname), x in sorted(qsel.items())
                   if scn in cfg["cells"]["scenarios"] and is_nonlinear(gname)
                   and float(gname.split("|")[2]) in cfg["cells"]["targets_lsb"] and x.get("status") == "decided"
                   for d in ("U", "M") if (scn, gname, d) not in have]
        out["R4r"] = {"missing_roles": missing, "pass": not missing}
        checks["R4r"] = out["R4r"]["pass"]
        fails = [f"{x['scenario']}:{x['group']}:{x['designer']}" for x in rows0 if not x["pass_limit"]]
        mfail = [f"{x['scenario']}:{x['group']}:{x['designer']}" for x in rows0
                 if not (x["pass_model_L6T"] and x["pass_model_UINV"])]
        labels["Q4n"] = "FINAL_CELLS_HOLD_IN_SYSTEM_NL" if not fails else "FINAL_CELLS_EXCEED_NL_" + ",".join(fails)
        labels["Q1c"] = ("NONISO_MODEL_HOLDS_PROSPECTIVE_NL" if not mfail else
                         f"NONISO_MODEL_FAILS_PROSPECTIVE_NL_{len(mfail)}_OF_{len(rows0)}")
        # system-checked selections: S4q for the groups whose roles all met their limits, the follow-up otherwise
        fu = cr["followups"]
        sysres = {}
        for (scn, gname), x in qsel.items():
            if scn not in ("C", "G") or float(gname.split("|")[2]) not in cfg["criteria"]["targets_lsb"]:
                continue
            k_ = f"{scn}|{gname}"
            if k_ in fu:
                f = fu[k_]
                s_ = f.get("selection", {})
                ok = (s_.get("status") == "decided" and bool(s_.get("M")) and not f.get("closed")
                      and f.get("last_round_pass", False))
                sysres[k_] = {"ratio": s_.get("ratio_M") if ok else None,
                              "status": "system_checked" if ok else "unresolved", "excluded": f["excluded"]}
            else:
                # every U and M role of the group met its limit: in S4q (linear groups and covered cells) or in
                # round 0 of this run (otherwise the group would have a follow-up)
                sysres[k_] = {"ratio": x.get("ratio_M"), "status": "system_checked", "excluded": None}
        out["system_checked"] = sysres
        for scn in ("C", "G"):
            bad, unres = [], []
            for k_, v in sysres.items():
                if not k_.startswith(scn + "|"):
                    continue
                g_ = k_.split("|", 1)[1]
                if v["status"] != "system_checked" or v["ratio"] is None:
                    unres.append(g_)
                elif v["ratio"] > cfg["criteria"]["ratio_max"]:
                    bad.append(f"{g_}:{v['ratio']:.3f}")
            parts = []
            if unres:
                parts.append(f"UNRESOLVED_{scn}_SYSTEM_" + ",".join(sorted(unres)))
            if bad:
                parts.append(f"ADVANTAGE_FAILS_{scn}_SYSTEM_" + ",".join(sorted(bad)))
            labels[f"Q2s_{scn}"] = ";".join(parts) if parts else f"CO_DESIGN_ADVANTAGE_HOLDS_{scn}_SYSTEM"
        fk = f"{FAILING[0]}|{FAILING[1]}"
        r_fail = [x for x in rows0 if x["scenario"] == FAILING[0] and x["group"] == FAILING[1]
                  and x["designer"] in ("U", "M")]
        if r_fail and all(x["pass_limit"] for x in r_fail):
            labels["Q5"] = "FAILURE_HOLDS_IN_SYSTEM"
        elif fk in sysres and sysres[fk]["status"] == "system_checked":
            labels["Q5"] = f"FAILURE_CHANGES_IN_SYSTEM_{sysres[fk]['ratio']:.3f}"
        else:
            labels["Q5"] = "FAILURE_UNRESOLVED"
        out["confirmation_rows"] = [x for rd in cr["rounds"] for x in rd["rows"]]
    gate_ok = cr is not None and all(checks.values())
    out["checks"] = checks
    out["decisions"] = labels if gate_ok else {"gate": "CHECKS_FAILED" if cr else "NO_CONFIRMATION",
                                               "not_decided": labels}
    write_json(run / "decision.json", s4.clean(out), indent=1)
    log(f"checks {checks}; decisions {out['decisions']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("phase", choices=["init", "confirm", "decide"])
    ap.add_argument("--run")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    return {"init": phase_init, "confirm": phase_confirm, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
