"""S4v: cross-temperature sign-off over the whole drift range, from programming (a = 1) to one year (a(1y)).

Part A evaluates stored cells (S4q final selections, S4t final selections, S4u Part B stars) with S4q's two-point
model on a grid of drift factors between a(1y) and 1, at every corner, supply and temperature pair of their scenario.
Part B repeats the S4q selections of C and G with one more condition: the error stays within the limit at every
drift factor of the grid.

    python experiments/S4v_drift_range.py init [--smoke]
    python experiments/S4v_drift_range.py run --run results/S4v_<stamp> [--workers 2]
    python experiments/S4v_drift_range.py decide --run results/S4v_<stamp>

Plan: experiments/S4v_config.json; written description: experiments/S4v_protocol.md.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402
import S4t_pcm_temperature as T  # noqa: E402

from pcm_acam.io_utils import environment_info, make_run_dir, now_jst, write_json  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S4v_config.json"
PROTOCOL = ROOT / "experiments" / "S4v_protocol.md"
CODE = Path(__file__).resolve()
TEMPS = (-40, 27, 85)
N_STEPS = 50
DESIGNERS = (("U", ["U"], 1.10), ("M", ["M"], 1.0), ("Mplus", ["M", "U"], 1.0))


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text())


def hashes(cfg_q: dict) -> Dict[str, str]:
    out = {str(p.relative_to(ROOT)): S.sha256_file(p) for p in
           (CFG_PATH, PROTOCOL, CODE, ROOT / "experiments" / "S4t_config.json",
            ROOT / "experiments" / "S4t_pcm_temperature.py")}
    out.update(S.hashes(cfg_q))
    return out


# ----------------------------------------------------------------------------------------------- drift grid
def a_grid(a1y: float, a1d: float, a30d: float) -> List[float]:
    g = [1.0 - k * (1.0 - a1y) / N_STEPS for k in range(N_STEPS)] + [a1y]
    return sorted(set(g + [a1d, a30d]), reverse=True)


# ----------------------------------------------------------------------------------------------- range job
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


def range_job(job: dict) -> dict:
    """One combo, several rows: per row, pair and column [max over the grid, a at the max, e(1), e(a1y), e(1d),
    e(30d)]."""
    t0 = time.time()
    if _CFGS is None:
        _model(S.tag_of(job["combo"][0], 27, job["combo"][1]))
    grid = S.J.nl_grid(_CFGS[1])
    corner, vdd = job["combo"]
    tags = {t: S.tag_of(corner, t, vdd) for t in TEMPS}
    m27 = _model(tags[27])
    a1y, a1d, a30d = m27.a["1y"], m27.a["1d"], m27.a["30d"]
    ag = a_grid(a1y, a1d, a30d)
    out = {}
    for row in job["rows"]:
        key = S.parse_ks(row["ks"])
        res = {}
        for tp, tr in row["pairs"]:
            mp, mr = _model(tags[tp]), _model(tags[tr])
            vals = [S.pair_values(mp, mr, key, a, grid)[0] for a in ag]
            cols = vals[0].keys()
            rec = {}
            for c in cols:
                xs = [v[c] for v in vals]
                j = int(np.argmax(xs))
                rec[c] = [float(xs[j]), float(ag[j]), float(xs[0]), float(xs[ag.index(a1y)]),
                          float(xs[ag.index(a1d)]), float(xs[ag.index(a30d)])]
            res[f"{tags[tp]}>{tags[tr]}"] = rec
        out[row["ks"]] = res
    return {"combo": [corner, vdd], "a": {"1y": a1y, "1d": a1d, "30d": a30d, "n_grid": len(ag)}, "rows": out,
            "elapsed_s": round(time.time() - t0, 1)}


class Range:
    """Stored range values: vals[ks][tagP>tagR][col] = [max, a_at_max, e1, e1y, e1d, e30d]."""

    def __init__(self, run: Path, base: S.Spaces, cfg_q: dict, plan: dict):
        self.path = run / "range.json"
        d = json.loads(self.path.read_text()) if self.path.exists() else {"vals": {}, "a": {}}
        self.vals: Dict[str, Dict[str, dict]] = d["vals"]
        self.a: Dict[str, dict] = d["a"]
        self.base = base
        self.combos = [(c, int(v) / 100.0) for c, v in (tuple(x.split("_v")) for x in plan["combos"])]

    def save(self) -> None:
        tmp = self.path.with_suffix(".tmp")
        write_json(tmp, S.s4.clean({"vals": self.vals, "a": self.a}))
        tmp.replace(self.path)

    def missing(self, ks: str, ent: List[tuple]) -> List[tuple]:
        v = self.vals.get(ks, {})
        return [(tp, tr) for tp, tr in ent if f"{tp}>{tr}" not in v]

    def role_max(self, ks: str, ent: List[tuple], col: str, idx: int = 0) -> Optional[tuple]:
        """Largest stored value (index idx of the record) over the entries, with its pair; None if missing."""
        v = self.vals.get(ks)
        if v is None:
            return None
        best = (-math.inf, None)
        for tp, tr in ent:
            r = v.get(f"{tp}>{tr}")
            if r is None:
                return None
            x = r[col][idx]
            x = math.inf if not math.isfinite(x) else x
            if x > best[0]:
                best = (x, (tp, tr), r[col][1])
        return best

    def jobs_for(self, need: Dict[str, set]) -> List[dict]:
        """Jobs per combo for the missing (row, pair) entries."""
        by_combo: Dict[str, Dict[str, set]] = {}
        for ks, pairs in need.items():
            for tp, tr in pairs:
                name, t_p = self.base.combo_of_tag[tp]
                _, t_r = self.base.combo_of_tag[tr]
                by_combo.setdefault(name, {}).setdefault(ks, set()).add((t_p, t_r))
        jobs = []
        for name, rows in sorted(by_combo.items()):
            corner, vdd = next((c, v) for c, v in self.combos if S.combo_name(c, v) == name)
            jobs.append({"combo": [corner, vdd],
                         "rows": [{"ks": ks, "pairs": sorted(p)} for ks, p in sorted(rows.items())]})
        return jobs

    def add(self, r: dict) -> None:
        name = S.combo_name(*r["combo"])
        self.a[name] = r["a"]
        for ks, res in r["rows"].items():
            self.vals.setdefault(ks, {}).update(res)


class Store(T.Store):
    """S4q Store of this run, plus the energies and Monte Carlo records of S4q, S4t and S4u."""

    def __init__(self, cfg_q: dict, run: Path, tags25: List[str], q_run: Path, more: List[Path]):
        super().__init__(cfg_q, run, tags25, q_run)
        for p in more:
            for ks, d in json.loads((p / "energy.json").read_text()).items():
                for tg, v in d.items():
                    k_ = (S.parse_ks(ks), tg)
                    if k_ in self.e2 and abs(self.e2[k_] - float(v)) > 1e-9:
                        self.e2_conflicts.append(f"{ks} {tg} {p.name}")
                    self.e2.setdefault(k_, float(v))
            self.mc_old += [dict(x) for x in json.loads((p / "mc.json").read_text())["rows"]]
        self.index()


# ----------------------------------------------------------------------------------------------- selection
def select_range(sel: S.Selector, rng: Range, scn: str, g: dict, use_range: bool) -> dict:
    """The S4q selection (Monte Carlo rule) with the range condition added when use_range is set."""
    r, col, enc = g["target_lsb"], g["col"], g["enc"]
    cut = sel.cfg["clipping_signoff"]["cutoff"]
    feas = sel.feasible(scn)
    em = sel.emax(scn, col)
    cv, _ = sel.cvals(scn, enc)
    cmax = np.max(cv, axis=0)
    ent = sel.ent[scn][0]
    need_e2, need_mc, need_rng = set(), [], {}
    out = {"scenario": scn, "group": g["name"], "status": "pending"}

    def pool(fams, factor):
        lim = factor * r * sel.node_guard
        ccut = np.array([cut[f] for f in sel.fam])
        ok = feas & np.isin(sel.fam, fams) & (em <= lim) & (cmax <= ccut)
        return sorted(np.nonzero(ok)[0], key=lambda i: (sel.sp.area[i], sel.sp.keys[i])), lim

    def search(fams, factor, cap):
        idx, lim = pool(fams, factor)
        j = 0
        while j < len(idx):
            a0 = sel.sp.area[idx[j]]
            level = [i for i in idx[j:] if abs(sel.sp.area[i] - a0) <= 1e-12]
            j += len(level)
            miss = {i: sel.e2_missing(i, scn) for i in level}
            if any(miss.values()):
                for i, m_ in miss.items():
                    if m_:
                        need_e2.add((i, tuple(m_)))
                return "pending"
            cand = []
            for i in level:
                e2 = sel.e2_wc(i, scn)
                if e2 > cap:
                    continue
                st, jobs, used = sel.clip(i, scn, enc, sel.fam[i], False)
                if st == "fail":
                    continue
                cand.append((i, e2, st, jobs, used))
            rinfo = {}
            if use_range:
                waiting = False
                for i, *_ in cand:
                    ks = sel.sp.keys[i]
                    m_ = rng.missing(ks, ent)
                    if m_:
                        need_rng.setdefault(ks, set()).update(m_)
                        waiting = True
                if waiting:
                    return "pending"
                for i, *_ in cand:
                    rinfo[i] = rng.role_max(sel.sp.keys[i], ent, col)
                cand = [c for c in cand if rinfo[c[0]][0] <= lim[c[0]]]
            passing, pending = [], False
            for i, e2, st, jobs, used in cand:
                if st == "pending":
                    pending = True
                    need_mc.extend(jobs)
                    continue
                rec = {"ks": sel.sp.keys[i], "family": str(sel.fam[i]), "area": float(sel.sp.area[i]),
                       "e2_wc": e2, "e_over_limit": float(em[i] / lim[i]), "clip_model_max": float(cmax[i]),
                       "mc": used, "limit_lsb": float(lim[i])}
                if use_range:
                    x, pr, a_ = rinfo[i]
                    rec.update({"range_over_limit": float(x / lim[i]), "range_pair": list(pr), "range_a": a_})
                passing.append(rec)
            if pending:
                return "pending"
            if passing:
                return min(passing, key=lambda t: t["e2_wc"])
        return "none"

    u = search(["U"], 1.10, math.inf)
    if u in ("pending",):
        out.update({"need_e2": sorted(need_e2), "need_mc": need_mc, "need_rng": need_rng})
        return out
    if u == "none":
        out.update({"status": "no_U", "U": None, "M": None, "Mplus": None, "need_e2": [], "need_mc": [],
                    "need_rng": {}})
        return out
    m_ = search(["M"], 1.0, u["e2_wc"])
    mp = search(["M", "U"], 1.0, u["e2_wc"])
    if "pending" in (m_, mp):
        out.update({"need_e2": sorted(need_e2), "need_mc": need_mc, "need_rng": need_rng})
        return out
    out.update({"status": "decided", "U": u, "M": None if m_ == "none" else m_,
                "Mplus": None if mp == "none" else mp, "need_e2": [], "need_mc": [], "need_rng": {}})
    out["ratio_M"] = out["M"]["area"] / u["area"] if out["M"] else None
    out["ratio_Mplus"] = out["Mplus"]["area"] / u["area"] if out["Mplus"] else None
    return out


# ----------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    cfg_q = json.loads((ROOT / cfg["reuse"]["s4q_config"]).read_text())
    run = make_run_dir(ROOT / "results", "S4v", args.smoke)
    write_json(run / "run_info_init.json", {"experiment": "S4v", "phase": "init", "smoke": args.smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": hashes(cfg_q), "environment": environment_info()})
    write_json(run / "config_used.json", cfg)
    print(run.relative_to(ROOT))
    return 0


def part_a_roles(cfg: dict, cfg_q: dict, jcfg: dict, sel: S.Selector) -> List[dict]:
    groups = {g["name"]: g for g in S.group_defs(cfg_q, jcfg)}
    roles = []
    q = json.loads((ROOT / cfg["reuse"]["s4q_run"] / "selections.json").read_text())["selections"]
    for x in q:
        if x["scenario"] not in ("C", "G") or x.get("model_only") or x.get("status") != "decided":
            continue
        for des, _, fac in DESIGNERS:
            if x.get(des):
                roles.append({"src": "S4q", "scenario": x["scenario"], "group": x["group"], "designer": des,
                              "ks": x[des]["ks"], "col": groups[x["group"]]["col"],
                              "limit_lsb": x[des]["binding"]["limit_lsb"], "sigma_meV": 0.0})
    t = json.loads((ROOT / cfg["reuse"]["s4t_run"] / "table.json").read_text())["rows"]
    for x in t:
        if x["model_only"] or x["status"] != "decided" or x["scenario"] not in ("C", "G"):
            continue
        for des, _, _ in DESIGNERS:
            v = x.get(des)
            if isinstance(v, dict):
                roles.append({"src": "S4t", "scenario": x["scenario"], "group": x["group"], "designer": des,
                              "ks": v["ks"], "col": groups[x["group"]]["col"], "limit_lsb": v["limit_lsb"],
                              "sigma_meV": float(x["sigma_Ea_meV"])})
    pb = json.loads((ROOT / cfg["reuse"]["s4u_run"] / "part_b.json").read_text())["results"]
    for k_, x in pb.items():
        g = groups[x["group"]]
        for des, ks, fac in (("U0", x["U0"], 1.10), ("M_star", x.get("M_star"), 1.0),
                             ("U_star", x.get("U_star"), 1.10)):
            ks = ks["ks"] if isinstance(ks, dict) else ks
            if not isinstance(ks, str) or ks == "pending":
                continue
            i = sel.sp.keys.index(ks)
            roles.append({"src": "S4u", "scenario": x["scenario"], "group": x["group"], "designer": des, "ks": ks,
                          "col": g["col"], "limit_lsb": float(fac * g["target_lsb"] * sel.node_guard[i]),
                          "sigma_meV": None})
    return roles


def phase_run(args) -> int:
    cfg = load_cfg()
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    run = ROOT / args.run
    smoke = run.name.endswith("_smoke")
    q_run = ROOT / cfg["reuse"]["s4q_run"]
    plan = json.loads((q_run / "plan.json").read_text())
    log = S.make_logger(run / "run.log")
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"experiment": "S4v", "phase": "run", "start_jst": now_jst().isoformat(timespec="seconds"),
                "sha256": hashes(cfg_q), "workers": args.workers})
    log("run: start")
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    store = Store(cfg_q, run, tags25, q_run, [ROOT / cfg["reuse"]["s4t_run"], ROOT / cfg["reuse"]["s4u_run"]])
    sel = S.Selector(cfg_q, plan, base, store, tags25, guard, False)
    rng = Range(run, base, cfg_q, plan)
    groups = [g for g in S.group_defs(cfg_q, jcfg) if not smoke or g["name"] in cfg["smoke"]["groups"]]
    ex = ProcessPoolExecutor(max_workers=args.workers)

    def eval_range(need: Dict[str, set], what: str) -> None:
        jobs = rng.jobs_for(need)
        if not jobs:
            return
        t1 = time.time()
        futs = [ex.submit(range_job, j) for j in jobs]
        for f in as_completed(futs):
            r_ = f.result()
            rng.add(r_)
            rng.save()
            log(f"{what}: range of {len(r_['rows'])} rows at {S.combo_name(*r_['combo'])} ({r_['elapsed_s']} s)")
        log(f"{what}: {sum(len(p) for p in need.values())} row-pairs of {len(need)} rows ({time.time() - t1:.0f} s)")

    # ---- R3v: the selection code without the range condition reproduces S4q
    q_sel = {(x["scenario"], x["group"]): x for x in
             json.loads((q_run / "selections.json").read_text())["selections"]
             if x["scenario"] in ("C", "G") and not x.get("model_only")}
    r3 = {"compared": 0, "mismatch": [], "pending": []}
    for scn in ("C", "G"):
        for g in groups:
            x = select_range(sel, rng, scn, g, False)
            y = q_sel[(scn, g["name"])]
            r3["compared"] += 1
            if x["status"] == "pending":
                r3["pending"].append(f"{scn}|{g['name']}")
                continue
            for des, _, _ in DESIGNERS:
                a_ = (x.get(des) or {}).get("ks")
                b_ = (y.get(des) or {}).get("ks")
                if a_ != b_ or x["status"] != y["status"]:
                    r3["mismatch"].append(f"{scn}|{g['name']}|{des}: {a_} vs {b_}")
    r3["pass"] = not r3["mismatch"] and not r3["pending"]
    write_json(run / "r3v.json", r3)
    log(f"R3v: {'pass' if r3['pass'] else 'FAIL'} ({r3['compared']} groups, {len(r3['mismatch'])} mismatches, "
        f"{len(r3['pending'])} pending)")

    # ---- Part A
    roles = part_a_roles(cfg, cfg_q, jcfg, sel)
    if smoke:
        keep = sorted({r_["ks"] for r_ in roles if r_["src"] == "S4q"})[:cfg["smoke"]["part_A_items"]]
        roles = [r_ for r_ in roles if r_["ks"] in keep]
    need: Dict[str, set] = {}
    for r_ in roles:
        m_ = rng.missing(r_["ks"], sel.ent[r_["scenario"]][0])
        if m_:
            need.setdefault(r_["ks"], set()).update(m_)
    log(f"Part A: {len(roles)} roles of {len({r_['ks'] for r_ in roles})} cells; {len(need)} cells to evaluate")
    eval_range(need, "Part A")
    write_json(run / "part_a_roles.json", roles, indent=1)

    # ---- Part B
    max_cp = cfg["smoke"]["max_new_mc_cellpoints"] if smoke else cfg["part_B"]["max_new_mc_cellpoints"]
    max_e2 = cfg["smoke"]["max_new_energy_rows"] if smoke else cfg["part_B"]["max_new_energy_rows"]
    mcfg = cfg_q["monte_carlo"]
    status, rounds = "decided", 0
    t0 = time.time()
    while True:
        res = [select_range(sel, rng, scn, g, True) for scn in cfg["part_B"]["scenarios"] for g in groups]
        need_rng: Dict[str, set] = {}
        need_e2: Dict[int, set] = {}
        need_mc: Dict[tuple, int] = {}
        for x in res:
            for ks, p in x.get("need_rng", {}).items():
                need_rng.setdefault(ks, set()).update(p)
            for i, tgs in x.get("need_e2", []):
                need_e2.setdefault(i, set()).update(tgs)
            for hw, tg, b, ch, p, n in x.get("need_mc", []):
                need_mc[(tuple(hw), tg, b, ch, p)] = n
        rounds += 1
        if need_rng:
            eval_range(need_rng, f"Part B round {rounds}")
            continue
        if need_e2:
            if len(store.e2_new) + len(need_e2) > max_e2:
                status = "budget_exceeded"
                log(f"budget: {len(store.e2_new) + len(need_e2)} energy rows would exceed {max_e2}; stopping")
                break
            jobs = []
            for i, tgs in sorted(need_e2.items()):
                fam, node, d, k, inv, w, l = base.key_t[i]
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
            log(f"Part B round {rounds}: energies of {len(jobs)} rows; {len(store.e2_new)} rows with new energies")
            continue
        if not need_mc:
            break
        simulated = {(tuple(x["hw"]), x["pvt"]) for x in store.mc_new} | {(k_[0], k_[1]) for k_ in need_mc}
        if len(simulated) > max_cp:
            status = "budget_exceeded"
            log(f"budget: {len(simulated)} new Monte Carlo cell-points would exceed {max_cp}; stopping")
            break
        jobs = []
        for (hw, tg, b, ch, p), n in sorted(need_mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2],
                                                                             kv[0][3], kv[0][4])):
            seed = [mcfg["base_seed"], zlib.crc32(S.cell_name(hw).encode()), plan["tags"].index(tg),
                    S.BRANCHES.index(b), ch, p]
            jobs.append({"hw": list(hw), "pvt": tg, "branch": b, "chunk": ch, "part": p, "n": n, "seed": seed})
        jobs.sort(key=lambda x: (x["branch"] != "upper", -x["n"]))
        log(f"Part B round {rounds}: {len(jobs)} Monte Carlo jobs")

        def on_mc(r_):
            store.add_mc(r_)
            log(f"{r_['cell']} {r_['pvt']} {r_['branch']} chunk {r_['chunk']} part {r_['part']}: c14 "
                f"{r_['share'][14]:.4f} c15 {r_['share'][15]:.4f} ({r_['elapsed_s']} s)")
        S.run_pool(S.mc_job, jobs, args.workers, on_mc)
    ex.shutdown()
    out = {"status": status, "rounds": rounds, "elapsed_s": round(time.time() - t0, 1),
           "e2_conflicts": store.e2_conflicts, "mc_duplicates": store.duplicates,
           "n_e2_rows_new": len(store.e2_new), "n_mc_new": len(store.mc_new), "selections": []}
    for x in res:
        out["selections"].append({k_: v for k_, v in x.items() if not k_.startswith("need_")})
    write_json(run / "part_b.json", S.s4.clean(out), indent=1)
    log(f"Part B: {status}; {sum(x.get('status') == 'decided' for x in res)} of {len(res)} decided")
    return 0


def phase_decide(args) -> int:
    cfg = load_cfg()
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    run = ROOT / args.run
    q_run = ROOT / cfg["reuse"]["s4q_run"]
    write_json(run / "run_info_decide.json", {"experiment": "S4v", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg_q)})
    plan = json.loads((q_run / "plan.json").read_text())
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    sel = S.Selector(cfg_q, plan, base, S.Store(cfg_q, run, tags25), tags25, guard, False)
    rng = Range(run, base, cfg_q, plan)
    # R1v, R2v
    r1_worst, r2_worst, n1 = 0.0, 0.0, 0
    for ks, v in rng.vals.items():
        i = base.keys.index(ks)
        for pk, rec in v.items():
            tp, tr = pk.split(">")
            for col, x in rec.items():
                if col not in base.cols:
                    continue
                s = float(base.err(tp, tr, col)[i])
                if not math.isfinite(s) and not math.isfinite(x[3]):
                    n1 += 1
                    continue
                d = abs(x[3] - s)
                if d > 1e-12:
                    r1_worst = max(r1_worst, d / max(abs(s), 1e-300))
                n1 += 1
            if tp == tr:
                for col in ("e15", "e14"):
                    r2_worst = max(r2_worst, abs(rec[col][2]))
    r1 = {"pass": r1_worst <= 1e-9 and n1 > 0, "compared": n1, "largest_rel": r1_worst}
    r2 = {"pass": r2_worst <= 1e-9, "largest_lsb": r2_worst}
    r3 = json.loads((run / "r3v.json").read_text())
    gate = r1["pass"] and r2["pass"] and r3["pass"]
    # Part A roles
    pt = json.loads((ROOT / cfg["reuse"]["s4t_config"]).read_text())["pcm_temperature"]
    unit = T.PCMSpaces(base, 1.0, pt)
    roles = json.loads((run / "part_a_roles.json").read_text())
    rows = []
    for r_ in roles:
        ent = sel.ent[r_["scenario"]][0]
        v = rng.vals.get(r_["ks"])
        if v is None or rng.missing(r_["ks"], ent):
            continue
        lim, col = r_["limit_lsb"], r_["col"]
        row = dict(r_)
        if r_["src"] == "S4u":
            s_rng, s_1y = math.inf, math.inf
            for tp, tr in ent:
                x = v[f"{tp}>{tr}"][col]
                t = unit.term(tp, tr, col)
                for k_, idx in (("rng", 0), ("1y", 3)):
                    e = x[idx]
                    if t == 0.0:
                        s_ = math.inf if e <= lim * (1 + 1e-12) else -math.inf
                    else:
                        s_ = math.sqrt(max(lim * lim - e * e, 0.0)) / t if e < lim else 0.0
                    if k_ == "rng":
                        s_rng = min(s_rng, s_)
                    else:
                        s_1y = min(s_1y, s_)
            row.update({"sigma_max_range_meV": s_rng, "sigma_max_1y_meV": s_1y})
        else:
            sig = r_["sigma_meV"] or 0.0

            def tot(idx):
                best = (-math.inf, None, None)
                for tp, tr in ent:
                    x = v[f"{tp}>{tr}"][col]
                    t = unit.term(tp, tr, col) * sig
                    e = math.sqrt(x[idx] ** 2 + t * t)
                    if e > best[0]:
                        best = (e, f"{tp}>{tr}", x[1])
                return best
            m, pr, a_ = tot(0)
            row.update({"range_over_limit": m / lim, "range_pair": pr, "range_a": a_,
                        "a1_over_limit": tot(2)[0] / lim, "a1y_over_limit": tot(3)[0] / lim,
                        "a1d_over_limit": tot(4)[0] / lim, "a30d_over_limit": tot(5)[0] / lim})
            ends = max(row["a1_over_limit"], row["a1y_over_limit"])
            row["interior"] = bool(row["range_over_limit"] > 1.01 * ends)
        rows.append(row)
    labels = {}
    q_roles = [x for x in rows if x["src"] == "S4q" and float(x["group"].split("|")[-1]) in (0.2, 0.3)]
    for scn in ("C", "G"):
        rs = [x for x in q_roles if x["scenario"] == scn]
        bad = [x for x in rs if x["range_over_limit"] > 1.0]
        labels[f"Q1v_{scn}"] = (f"RANGE_SIGNOFF_HOLDS_{scn}" if not bad else
                                f"RANGE_SIGNOFF_FAILS_{scn}_{len(bad)}/{len(rs)}")
    pb = json.loads((run / "part_b.json").read_text())
    for scn, lab in (("C", "Q2v"), ("G", "Q3v")):
        xs = [x for x in pb["selections"] if x["scenario"] == scn and float(x["group"].split("|")[-1]) in (0.2, 0.3)]
        pend = [x["group"] for x in xs if x["status"] == "pending"]
        nod = [x["group"] for x in xs if x["status"] == "no_U" or (x["status"] == "decided" and not x.get("M"))]
        fails = [f"{x['group']}:{x['ratio_M']:.3f}" for x in xs if x["status"] == "decided" and x.get("M")
                 and x["ratio_M"] > 0.80]
        if pend:
            labels[lab] = f"INCOMPLETE_{scn}_{len(pend)}"
        elif nod:
            labels[lab] = f"NO_DESIGN_{scn}_" + ",".join(nod)
        elif fails:
            labels[lab] = f"ADVANTAGE_FAILS_{scn}_" + ",".join(fails)
        else:
            labels[lab] = f"CO_DESIGN_ADVANTAGE_HOLDS_{scn}"
        if pend and fails:
            labels[lab] += "; fails among decided: " + ",".join(fails)
    pa = [x for x in rows if "interior" in x]
    labels["Q4v"] = f"INTERIOR_MAX_{sum(x['interior'] for x in pa)}/{len(pa)}"
    # changes against S4q
    q_sel = {(x["scenario"], x["group"]): x for x in json.loads((q_run / "selections.json").read_text())["selections"]
             if x["scenario"] in ("C", "G") and not x.get("model_only")}
    changes = []
    for x in pb["selections"]:
        y = q_sel[(x["scenario"], x["group"])]
        if x["status"] != "decided":
            changes.append({"scenario": x["scenario"], "group": x["group"], "status": x["status"]})
            continue
        for des, _, _ in DESIGNERS:
            a_, b_ = x.get(des), y.get(des)
            if (a_ or {}).get("ks") != (b_ or {}).get("ks"):
                changes.append({"scenario": x["scenario"], "group": x["group"], "designer": des,
                                "old": b_ and {k_: b_[k_] for k_ in ("ks", "area", "e2_wc")},
                                "new": a_ and {k_: a_[k_] for k_ in ("ks", "area", "e2_wc", "range_over_limit")},
                                "ratio_M_old": y.get("ratio_M"), "ratio_M_new": x.get("ratio_M")})
    dec = {"gate": {"R1v": r1, "R2v": r2, "R3v": {k_: r3[k_] for k_ in ("pass", "compared")}},
           "labels": labels if gate else {}, "labels_if_gate_passed": labels, "roles": rows, "changes": changes,
           "part_b_status": pb["status"], "n_e2_rows_new": pb["n_e2_rows_new"], "n_mc_new": pb["n_mc_new"],
           "e2_conflicts": pb["e2_conflicts"], "mc_duplicates_different": [d for d in pb["mc_duplicates"]
                                                                           if "different" in d]}
    write_json(run / "decision.json", S.s4.clean(dec), indent=1)
    print(json.dumps({"R1v": r1, "R2v": r2, "R3v": r3["pass"], "labels": labels}, indent=1))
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
