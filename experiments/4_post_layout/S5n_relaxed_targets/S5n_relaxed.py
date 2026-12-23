"""S5n: the final selection rule (S5i) at relaxed error targets, 0.4 and 0.6 LSB, on the S5m spaces
(protocol: experiments/S5n_protocol.md).

    python3 experiments/S5n_relaxed.py init [--smoke]                       # prints results/S5n_<stamp>
    python3 experiments/S5n_relaxed.py advance --run results/S5n_<stamp> --budget-min 60    # repeat until confirmed
    python3 experiments/S5n_relaxed.py decide --run results/S5n_<stamp>
    python3 experiments/S5i_independent/s5i_independent_check.py --run results/S5n_<stamp>   # R5n

The S5i code runs unchanged; its plans are changed in this process only:
- S4q: the groups at the relaxed targets (and the prune limit of S5m, for the record);
- S5f: the targets, the budgets of new work, and the space run (the S4q files with the S5m space files);
- S5i: the records start from the final S5i run (copied), its pools are a pool source, its range values a range run.
The staleness term (r = 0.0025, S5i amendment 2) is already in the copied terms. There is no S5f run at the relaxed
targets, so the S5i step R1i is replaced by R1n: with the targets 0.2 and 0.3 LSB and the exclusions of the S5i run,
the selection code of this process reproduces the final S5i selections from the copied records without new work.

The run folder is laid out as an S5i run (config_used.json holds the effective S5i plan of this process, r1i.json the
R1n record, decision.json the S5i decision), so that the S5i independent check runs on it unchanged. The S5n plan is
stored as s5n_config_used.json and the S5n results as decision_s5n.json.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5i_poolsignoff as I  # noqa: E402
from S5l_final_arrays import R_MAX, quart  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import environment_info, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

F, Q, N = I.F, I.Q, I.N
CFG_PATH = ROOT / "experiments" / "S5n_config.json"
PROTOCOL = ROOT / "experiments" / "S5n_protocol.md"
CODE = Path(__file__).resolve()
CFG = json.loads(CFG_PATH.read_text())
S5I_RUN = ROOT / CFG["s5i_run"]
_LOAD_CFG_Q = Q.load_cfg


def load_cfg_q_relaxed() -> dict:
    """The S4q plan with the groups at the relaxed targets (or at 0.2 and 0.3 LSB for R1n)."""
    cfg = _LOAD_CFG_Q()
    cfg["groups"] = dict(cfg["groups"], targets_lsb=list(F.CFG["targets_lsb"]))
    cfg["prune"] = dict(cfg["prune"], loosest_target_lsb=float(CFG["s5m_prune_loosest_target_lsb"]))
    return cfg


Q.load_cfg = load_cfg_q_relaxed
F.CFG["targets_lsb"] = list(CFG["targets_lsb"])
F.CFG["budgets"] = dict(F.CFG["budgets"], **CFG["budgets"])
# the smoke budgets that the S5i code applies at run time are set here as well, so that the stored S5f plan
# (s5f_config_used.json) holds the effective smoke budgets
F.CFG["smoke"] = dict(F.CFG["smoke"], groups=list(CFG["smoke"]["groups"]), **CFG["smoke"]["s5f_budgets"])
I.CFG["pool_sources"] = list(I.CFG["pool_sources"]) + [CFG["s5i_run"] + "/pools"]
I.CFG["range_runs"] = list(I.CFG["range_runs"]) + [CFG["s5i_run"] + "/sel"]
I.CFG["smoke"] = dict(I.CFG["smoke"], s5f_budgets=dict(CFG["smoke"]["s5f_budgets"]))
I.CFG["max_rounds"] = int(CFG["max_rounds"])


def use_space_run(run: Path) -> None:
    """The S4q run as seen by S5f: its files with the S5m space files (built by init)."""
    F.ECFG["reuse"]["s4q_run"] = str((run / "s4q").relative_to(ROOT))


def hashes() -> dict:
    out = {str(p.relative_to(ROOT)): sha256_file(p) for p in (CFG_PATH, PROTOCOL, CODE)}
    out.update(F.hashes(Q.load_cfg()))
    for name in ("S5i_poolsignoff.py", "S5i_config.json", "S5i_amendment_2.json", "S5i_amendment_3.json"):
        out[f"experiments/{name}"] = sha256_file(ROOT / "experiments" / name)
    return out


# ----------------------------------------------------------------------------------------------- phases
def s5m_gate() -> dict:
    """The S5m spaces are used only if R1m-R3m passed (S5m protocol)."""
    m_src = ROOT / CFG["s5m_run"]
    r12 = json.loads((m_src / "r1m.json").read_text())
    r3 = json.loads((m_src / "independent_check.json").read_text())
    out = {"run": CFG["s5m_run"], "R1m_R2m": bool(r12.get("R1m_R2m_pass")), "R3m": bool(r3.get("pass")),
           "r3m_script_sha256": r3.get("script_sha256")}
    out["pass"] = out["R1m_R2m"] and out["R3m"]
    return out


def phase_init(args) -> int:
    gate = s5m_gate()
    if not gate["pass"]:
        raise SystemExit(f"the S5m checks did not pass: {gate}")
    run = make_run_dir(ROOT / "results", "S5n", args.smoke)
    # the S4q run with the S5m spaces (hard links; every file is read only)
    q_src, m_src = ROOT / CFG["s4q_run"], ROOT / CFG["s5m_run"]
    qd = run / "s4q"
    (qd / "space").mkdir(parents=True)
    for p in q_src.iterdir():
        if p.is_file():
            os.link(p, qd / p.name)
    plan = json.loads((q_src / "plan.json").read_text())
    for name in plan["combos"]:
        os.link(m_src / "space" / f"{name}.json.gz", qd / "space" / f"{name}.json.gz")
    # the records of the final S5i run (copies: the selection writes to them)
    sd = I.sel_dir(run)
    sd.mkdir()
    src = S5I_RUN / "sel"
    for name in CFG["copy"]:
        p = src / name
        if p.is_dir():
            shutil.copytree(p, sd / name)
        else:
            shutil.copy2(p, sd / name)
    # the effective plans of this process: S5i (read by the S5i independent check, R5n), S5f, and this plan
    use_space_run(run)
    write_json(run / "config_used.json", I.CFG, indent=1)
    write_json(run / "s5f_config_used.json", {"CFG": F.CFG, "ECFG_reuse": F.ECFG["reuse"]}, indent=1)
    write_json(run / "s5n_config_used.json", CFG, indent=1)
    spaces = {f"s4q/space/{p.name}": sha256_file(p) for p in sorted((qd / "space").iterdir())}
    # I write the paths in the records relative to the repository root
    write_json(run / "run_info_init.json", {"experiment": "S5n", "smoke": args.smoke,
                                            "copied_from": str(src.relative_to(ROOT)),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "s5m_gate": gate, "sha256": hashes(), "sha256_spaces": spaces,
                                            "environment": environment_info()}, indent=1)
    I.save_state(run, {"phase": "r1n", "round": 0, "excluded": [], "selected_round": -1, "status": "running",
                       "history": []})
    print(run.relative_to(ROOT))
    return 0


def run_r1n(run: Path, log) -> bool:
    """R1n, a dry round: with the targets 0.2 and 0.3 LSB and the S5i exclusions, one pass of the S5f selection
    (select_group on every scenario and group, as the first round of S5f phase_run) requests no work, decides every
    group and gives the final S5i selections. Nothing is computed or written to the records."""
    sd = I.sel_dir(run)
    smoke = I.is_smoke(run)
    s5i_state = json.loads((S5I_RUN / "state.json").read_text())
    base = json.loads((S5I_RUN / "sel" / "selections.json").read_text())
    keys = ("n_e2_rows_new", "n_mc_new", "n_delay_new", "n_layouts_new", "n_exact_rows", "n_edl_rows")
    I.BudgetX.excluded = {(e[0], e[1], e[2], round(float(e[3]), 9)) for e in s5i_state["excluded"]}
    F.Budget = I.BudgetX
    targets, smoke_b = list(F.CFG["targets_lsb"]), dict(F.CFG["smoke"])
    F.CFG["targets_lsb"] = list(CFG["r1n"]["targets_lsb"])
    F.CFG["smoke"] = dict(smoke_b, groups=list(CFG["smoke"]["r1n_groups"]))
    t0 = time.time()
    try:
        cfg_q, plan, base_sp, store, sel, rng, groups, guard = F.load_state(sd, smoke)
        td = json.loads((sd / "terms.json").read_text())
        bud_ = F.Budget(sd, td, guard)
        lay = F.Layouts(sd)
        delay = F.Delay(sd)
        need = {"e2": set(), "mc": [], "exact": {}, "edl": {}, "delay": set()}
        res = [F.select_group(sel, rng, bud_, delay, lay, scn, g, need) for scn in F.CFG["scenarios"] for g in groups]
        counts = {"n_e2_rows_new": len(store.e2_new), "n_mc_new": len(store.mc_new), "n_delay_new": len(delay.own),
                  "n_layouts_new": len(lay.new), "n_exact_rows": len(bud_.bud), "n_edl_rows": len(bud_.edl)}
    finally:
        F.CFG["targets_lsb"], F.CFG["smoke"] = targets, smoke_b
        I.BudgetX.excluded = set()
    work = {k: len(v) for k, v in need.items()}
    names = set(CFG["smoke"]["r1n_groups"]) if smoke else None
    ref = [F._norm_sel(x) for x in base["selections"] if names is None or x["group"] in names]
    got = [F._norm_sel(x) for x in res]
    decided = all(x["status"] == "decided" for x in res)
    same = decided and got == ref
    out = {"status": "decided" if decided else "pending", "selections_equal": same, "compared": len(ref),
           "mismatch": [f"{x['scenario']}|{x['group']}" for x, n_ in zip(res, got) if n_ not in ref][:20],
           "work_requested": work, "counters": {k: [base[k], counts[k]] for k in keys},
           "exclusions": len(s5i_state["excluded"]), "seconds": round(time.time() - t0, 1)}
    out["pass"] = bool(same and sum(work.values()) == 0 and all(base[k] == counts[k] for k in keys))
    write_json(run / "r1n_selections.json", F.S.s4.clean({"selections": res}), indent=1)
    write_json(run / "r1n.json", out, indent=1)
    write_json(run / "r1i.json", out, indent=1)            # the same record under the S5i name (S5i decide, R5n)
    log(f"R1n: {'pass' if out['pass'] else 'FAIL'} ({out['compared']} selections, work requested "
        f"{sum(work.values())}, {out['seconds']} s)")
    return out["pass"]


def phase_advance(args) -> int:
    run = ROOT / args.run
    use_space_run(run)
    st = I.state(run)
    if st["phase"] == "r1n":
        log = Q.make_logger(run / "run.log")
        ok = run_r1n(run, log)
        st["phase"] = "rounds"
        if not ok:
            st["status"] = "r1n_failed"
        I.save_state(run, st)
        if not ok:
            return 1
    return I.phase_advance(args)


# ----------------------------------------------------------------------------------------------- results
def median_class(medians) -> str:
    """Q1nT, Q1nD: HOLDS if every median <= 0.80; LOST if there is none or every median >= 1.00; else REDUCED."""
    ms = [m for m in medians if m is not None]
    if not ms or all(m >= 1.0 for m in ms):
        return "LOST"
    return "HOLDS" if all(m <= R_MAX for m in ms) else "REDUCED"


def q1n_class(k: int, m1, m2) -> str:
    """Q1n: HOLDS if k >= 9 of 12 and m1, m2 <= 0.80; LOST if no chosen pair or m1, m2 >= 1.00; else REDUCED."""
    c = median_class([m1, m2])
    if c == "HOLDS" and k < CFG["q1n"]["min_groups"]:
        return "REDUCED"
    return c


def _med(q):
    return q["median"] if q else None


def part_b(sd: Path) -> dict:
    """As S5l part B: the distinct chosen pairs (scenario, group, U node, M node) of the array choices with the 8-bit
    table, with r_cell (layout areas) and the largest M/U ratio of the stored delay comparison; here also per target,
    over distinct cell pairs (U cell, M cell), with the group counts, the causes of a missing co-design and Q1n."""
    dec = json.loads((sd / "decision.json").read_text())
    sel = {(x["scenario"], x["group"]): x for x in json.loads((sd / "selections.json").read_text())["selections"]}
    pairs, grp = {}, {}
    for g in dec["groups"]:
        scn, t = g["scenario"], g["group"].split("|")[2]
        e = grp.setdefault((scn, t, g["group"]), {"pairs": set(), "cases": 0, "not_chosen": {}})
        for ch in g["choices"]:
            c8 = ch["lut8"]
            e["cases"] += 1
            st_ = c8.get("status")
            if st_ != "chosen":
                if st_ == "no_U":
                    cause = "no_baseline"
                else:
                    ms = [sel[(scn, g["group"])]["M"].get(f"{c8['U_node']}>{n}") for n in F.CFG["nodes"]]
                    cause = ("search_limit" if any(isinstance(m, dict) and m.get("status") == "none_within_budget"
                                                   for m in ms) else "none")
                e["not_chosen"][cause] = e["not_chosen"].get(cause, 0) + 1
                continue
            pk = (scn, g["group"], c8["U_node"], c8["M_node"])
            pairs[pk] = {"U": c8["U"], "M": c8["M"], "r_cell": float(c8["r_cell"]),
                         "delay_worst_ratio": float(max(c8["delay"]["worst"].values()))}
            e["pairs"].add(pk)

    def summ(keys) -> dict:
        vs = [pairs[k] for k in keys]
        cells = {(v["U"], v["M"]): v for v in vs}
        return {"distinct_pairs": len(vs), "r_cell": quart([v["r_cell"] for v in vs]),
                "delay_worst_ratio": quart([v["delay_worst_ratio"] for v in vs]),
                "pairs_r_cell_le_0.80": sum(1 for v in vs if v["r_cell"] <= R_MAX),
                "distinct_cell_pairs": len(cells), "r_cell_cells": quart([v["r_cell"] for v in cells.values()]),
                "cell_pairs_r_cell_le_0.80": sum(1 for v in cells.values() if v["r_cell"] <= R_MAX)}

    out = {"by_scenario": {}, "by_scenario_target": {}, "groups": {},
           "pairs": [{"scenario": k[0], "group": k[1], "U_node": k[2], "M_node": k[3], **v}
                     for k, v in sorted(pairs.items())]}
    for k, e in sorted(grp.items()):
        rs = [pairs[p]["r_cell"] for p in e["pairs"]]
        out["groups"][f"{k[0]}|{k[2]}"] = {"median_r_cell": quart(rs)["median"] if rs else None,
                                          "pairs": len(e["pairs"]), "not_chosen": e["not_chosen"]}
    for scn in sorted({k[0] for k in grp}):
        out["by_scenario"][scn] = summ([k for k in pairs if k[0] == scn])
        for t in sorted({k[1] for k in grp if k[0] == scn}, key=float):
            gks = sorted(k for k in grp if k[0] == scn and k[1] == t)
            s = summ(sorted({p for k in gks for p in grp[k]["pairs"]}))
            adv, why, causes = 0, {}, {}
            for k in gks:
                e = grp[k]
                above = [f"{p[2]}>{p[3]} {pairs[p]['r_cell']:.3f}" for p in sorted(e["pairs"])
                         if pairs[p]["r_cell"] > R_MAX]
                if e["not_chosen"]:
                    why[k[2]] = {"not_chosen": e["not_chosen"], "cases": e["cases"], "r_cell_above": above}
                    # a group whose only shortfall is the search limit is undetermined
                    c_ = ("undetermined" if set(e["not_chosen"]) == {"search_limit"} and not above
                          else "no_co_design")
                    causes[c_] = causes.get(c_, 0) + 1
                elif above:
                    why[k[2]] = {"r_cell_above": above}
                    causes["r_cell_above"] = causes.get("r_cell_above", 0) + 1
                else:
                    adv += 1
            m1, m2 = _med(s["r_cell"]), _med(s["r_cell_cells"])
            s.update({"groups": len(gks), "advantage_groups": adv, "groups_without_advantage": causes,
                      "class": q1n_class(adv, m1, m2), "without_advantage": why})
            out["by_scenario_target"][f"{scn}|{t}"] = s
    return out


def paired_change(pb: dict, pb_ref: dict) -> dict:
    """Per scenario and group, the change of its median r_cell from the present target (0.2, 0.3) to the relaxed one
    (0.4, 0.6), in the order of the targets."""
    out = {}
    for lo, hi in zip(CFG["r1n"]["targets_lsb"], CFG["targets_lsb"]):
        rows = []
        for k, v in sorted(pb["groups"].items()):
            scn, enc, read, t = k.split("|")
            if float(t) != float(hi):
                continue
            ref = pb_ref["groups"].get(f"{scn}|{enc}|{read}|{lo:g}")
            a, b = (ref or {}).get("median_r_cell"), v["median_r_cell"]
            rows.append({"scenario": scn, "group": f"{enc}|{read}", "present": a, "relaxed": b,
                         "change": (b - a) if a is not None and b is not None else None})
        ch = [r["change"] for r in rows if r["change"] is not None]
        out[f"{lo:g}>{hi:g}"] = {"groups": rows, "change": quart(ch), "increased": sum(1 for c in ch if c > 0),
                                 "compared": len(ch)}
    return out


def q3n_per_target(sd: Path) -> dict:
    """The S5f labels Q1f-Q3f of sel/decision.json, counted per target (same formulas as S5f phase_decide)."""
    dec = json.loads((sd / "decision.json").read_text())
    out = {}
    for g in dec["groups"]:
        t = g["group"].split("|")[2]
        for ch in g["choices"]:
            key = f"{g['scenario']}|{ch['bound']}|{ch['dataset']}|{t}"
            c8, c10 = ch["lut8"], ch["lut10"]
            n = out.setdefault(key, {"all": 0, "m": 0, "safe": 0, "cell": 0, "adv8": 0, "adv10": 0})
            n["all"] += 1
            if c8.get("status") == "chosen":
                n["m"] += 1
                n["safe"] += int(bool(c8["delay"]["pass"]))
                n["cell"] += int(c8["r_cell"] <= 0.80)
                n["adv8"] += int(c8["r_eff"] <= 0.80)
            if c10.get("status") == "chosen":
                n["adv10"] += int(c10["r_eff"] <= 0.80)
    return {k: {"Q1f": f"CO_DESIGN_EXISTS_{n['m']}/{n['all']}; DELAY_SAFE_{n['safe']}/{n['m']}",
                "Q2f": f"CELL_ADVANTAGE_{n['cell']}/{n['all']}",
                "Q3f": f"ARRAY_ADVANTAGE_{n['adv8']}/{n['all']} (provisional; 10-bit table {n['adv10']}/{n['all']})"}
            for k, n in sorted(out.items())}


def mechanism(sd: Path) -> dict:
    """Per scenario and target: search statuses per slot type; budget value over L, model clipping and Monte Carlo
    use of the chosen records; delay rejections per M search; for the chosen M slots, A(M)/A(U) with and without
    the delay condition (layout areas; a cell rejected for delay passed every other condition, so the smallest of the
    chosen cell and the cells rejected for delay is the choice without it); for the M slots without a chosen cell
    (none, or none within budget) that rejected cells for delay, the smallest of them over A(U)."""
    sel = json.loads((sd / "selections.json").read_text())["selections"]
    area = {ks: float(c["area_um2"]) for ks, c in F.Layouts(sd).idx.items()}
    acc: dict = {}
    for x in sel:
        a = acc.setdefault(f"{x['scenario']}|{x['group'].split('|')[2]}",
                           {"status": {"U": {}, "M": {}}, "budget_over_L": [], "clip_model_max": [], "with_mc": 0,
                            "chosen": 0, "delay_rejections": [], "r_slot": [], "r_slot_without_delay": [],
                            "r_not_chosen_smallest_rejected_for_delay": [], "area_U": [], "area_M": []})
        for role in ("U", "M"):
            for slot, v in x[role].items():
                s_ = "chosen" if E_is_rec(v) and v.get("status") is None else str(v.get("status"))
                a["status"][role][s_] = a["status"][role].get(s_, 0) + 1
                if s_ == "chosen":
                    a["chosen"] += 1
                    a["budget_over_L"].append(float(v["budget_over_L"]))
                    a["clip_model_max"].append(float(v["clip_model_max"]))
                    a["with_mc"] += int(bool(v.get("mc")))
                    if v["ks"] in area:
                        a[f"area_{role}"].append(area[v["ks"]])
                if role != "M":
                    continue
                rej = v.get("rejected_before", []) if s_ == "chosen" else v.get("rejected", [])
                dl = [r_["ks"] for r_ in rej if r_.get("reason") == "delay" and r_["ks"] in area]
                a["delay_rejections"].append(sum(1 for r_ in rej if r_.get("reason") == "delay"))
                u = x["U"].get(slot.split(">")[0])
                if not (E_is_rec(u) and u["ks"] in area):
                    continue
                if s_ == "chosen" and v["ks"] in area:
                    a["r_slot"].append((u["ks"], v["ks"], area[v["ks"]] / area[u["ks"]]))
                    m0 = min([v["ks"]] + dl, key=lambda k_: (area[k_], k_))
                    a["r_slot_without_delay"].append((u["ks"], m0, area[m0] / area[u["ks"]]))
                elif dl:
                    m0 = min(dl, key=lambda k_: (area[k_], k_))
                    a["r_not_chosen_smallest_rejected_for_delay"].append((u["ks"], m0, area[m0] / area[u["ks"]]))
    out = {}

    def cells(v):          # distinct cell pairs (U cell, M cell)
        return {(x_[0], x_[1]): x_[2] for x_ in v}

    for k, a in sorted(acc.items()):
        t_ = cells(a["r_slot"])
        d_ = cells(a["r_slot_without_delay"] + a["r_not_chosen_smallest_rejected_for_delay"])
        out[k] = {"status": a["status"], "chosen": a["chosen"], "with_mc": a["with_mc"],
                  "budget_over_L": quart(a["budget_over_L"]), "clip_model_max": quart(a["clip_model_max"]),
                  "delay_rejections_per_M_search": quart(a["delay_rejections"]),
                  "delay_rejections_total": int(sum(a["delay_rejections"])),
                  "r_slot": quart([x_[2] for x_ in a["r_slot"]]),
                  "r_slot_le_0.80": sum(1 for x_ in a["r_slot"] if x_[2] <= R_MAX),
                  "r_slot_without_delay": quart([x_[2] for x_ in a["r_slot_without_delay"]]),
                  "r_slot_without_delay_le_0.80": sum(1 for x_ in a["r_slot_without_delay"] if x_[2] <= R_MAX),
                  "r_not_chosen_smallest_rejected_for_delay":
                      quart([x_[2] for x_ in a["r_not_chosen_smallest_rejected_for_delay"]]),
                  "q1nT_cells": {"distinct_cell_pairs": len(t_), "r": quart(list(t_.values())),
                                 "class": median_class([_med(quart(list(t_.values())))])},
                  "q1nD_cells": {"distinct_cell_pairs": len(d_), "r": quart(list(d_.values())),
                                 "class": median_class([_med(quart(list(d_.values())))]),
                                 "note": "chosen M slots and M slots without a chosen cell that rejected cells for "
                                         "delay; smallest layout area among the chosen and delay-rejected cells"},
                  "layout_area_U_um2": quart(a["area_U"]), "layout_area_M_um2": quart(a["area_M"])}
    return out


def pool_clipping(run: Path) -> dict:
    """Clipped share of the instance-levels at the binding point of every condition evaluated (first evaluation),
    the larger of the two branch types, per scenario and target."""
    acc: dict = {}
    r = 0
    while (run / f"confirm_r{r}.json").exists():
        for row in json.loads((run / f"confirm_r{r}.json").read_text())["rows"]:
            if row.get("from_earlier_round"):
                continue
            t = row["slots"][0].split(" ")[0].split("|")[2]
            sh = max(v["clipped"] / max(v["clipped"] + v["n"], 1) for v in row["tails_at_binding"].values())
            acc.setdefault(f"{row['scenario']}|{t}", []).append(sh)
        r += 1
    return {k: quart(v) for k, v in sorted(acc.items())}


def E_is_rec(x) -> bool:
    return isinstance(x, dict) and "ks" in x


def check_r6n(pb_i: dict) -> dict:
    """R6n: the part B code on the final S5i run gives the S5l part B numbers per scenario."""
    ref = json.loads((ROOT / CFG["s5l_run"] / "decision.json").read_text())["part_b"]["final"]["summary"]["by_scenario"]
    dev, mism = 0.0, []
    for scn, r in ref.items():
        m = pb_i["by_scenario"].get(scn)
        if m is None:
            mism.append(f"{scn}: missing")
            continue
        for k in ("distinct_pairs", "pairs_r_cell_le_0.80"):
            if m[k] != r[k]:
                mism.append(f"{scn} {k}: {m[k]} != {r[k]}")
        for q in ("r_cell", "delay_worst_ratio"):
            for s_ in ("n", "min", "q1", "median", "q3", "max"):
                a, b = float(m[q][s_]), float(r[q][s_])
                dev = max(dev, abs(a - b) / max(abs(b), 1e-300))
    return {"scenarios": sorted(ref), "max_rel_dev": dev, "mismatch": mism,
            "pass": bool(not mism and dev <= 1e-12)}


def write_s5a_pairs(sd: Path) -> dict:
    """R7n: the first new U and the first new M cell of this run (delay records not in the copied S5i records) go to
    sel/s5a/pairs.json, which the S5a independent check reads (S5f phase_decide writes the first copied cells there)."""
    old = set(json.loads((S5I_RUN / "sel" / "delay.json").read_text()))
    own = F.Delay(sd).own
    new = [k for k, v in own.items() if k not in old and not v.get("failed")]
    u0 = next((k for k in new if k.startswith("U|")), None)
    m0 = next((k for k in new if k.startswith("M|")), None)
    if u0 and m0:
        write_json(sd / "s5a" / "pairs.json", [{"U": u0, "M": m0, "groups": [], "pair": "p00"}], indent=1)
    return {"U": u0, "M": m0, "new_delay_cells": len(new), "written": bool(u0 and m0)}


def statuses(sd: Path) -> dict:
    """Group and slot statuses of the stored selections (also for a run that did not end confirmed)."""
    s = json.loads((sd / "selections.json").read_text())
    out = {"status": s.get("status"), "groups": {}}
    for x in s.get("selections", []):
        out["groups"][f"{x['scenario']}|{x['group']}"] = {
            "status": x["status"],
            "U": {k: ("chosen" if E_is_rec(v) and v.get("status") is None else v.get("status")) for k, v in x["U"].items()},
            "M": {k: ("chosen" if E_is_rec(v) and v.get("status") is None else v.get("status")) for k, v in x["M"].items()}}
    out.update({k: s.get(k) for k in ("n_e2_rows_new", "n_mc_new", "n_delay_new", "n_layouts_new", "n_exact_rows",
                                      "n_edl_rows")})
    return out


def phase_decide(args) -> int:
    run = ROOT / args.run
    use_space_run(run)
    st = I.state(run)
    sd = I.sel_dir(run)
    smoke = I.is_smoke(run)
    # the S5i decision (Q1i-Q3i = Q2n; gate R1i = R1n, R2i = R2n, R3i = R3n) and, if confirmed, the S5f decision
    I.phase_decide(argparse.Namespace(run=args.run))
    dec_i = json.loads((run / "decision.json").read_text())
    if not (sd / "decision.json").exists() and smoke and (sd / "selections.json").exists() and \
            json.loads((sd / "selections.json").read_text()).get("status") == "decided":
        F.phase_decide(argparse.Namespace(run=str(sd.relative_to(ROOT))))     # smoke: the reports without labels
    out = {"gate": {"R1n": dec_i["gate"]["R1i"], "R2n": dec_i["gate"]["R2i"], "R3n": dec_i["gate"]["R3i"],
                    "status": st["status"]}, "labels": {}, "labels_if_gate_passed": {},
           "selection_statuses": statuses(sd), "pool_signoff": {"history": st["history"], "excluded": st["excluded"]}}
    pb_i = part_b(S5I_RUN / "sel")
    r6 = check_r6n(pb_i)
    out["gate"]["R6n"] = r6
    if (sd / "decision.json").exists():
        dec_f = json.loads((sd / "decision.json").read_text())
        g_f = dec_f["gate"]
        r4 = {k: bool(g_f[k]["pass"]) for k in ("R1f", "R2f", "R3f", "R4f", "R5f")}
        r4["selection_status"] = g_f["selection_status"]
        r4["pass"] = bool(all(r4[k] for k in ("R1f", "R2f", "R3f", "R4f", "R5f")) and r4["selection_status"] == "decided")
        r4["inherited"] = "R1f-R3f are records copied from S5f and S5i; R4f covers rows with stored S4v values only"
        out["gate"]["R4n"] = r4
        out["R7n_pairs"] = write_s5a_pairs(sd)
        pb = part_b(sd)
        mech, mech_i = mechanism(sd), mechanism(S5I_RUN / "sel")
        labels = {}
        for k, v in pb["by_scenario_target"].items():
            m1, m2 = _med(v["r_cell"]), _med(v["r_cell_cells"])
            c_ = v["groups_without_advantage"]
            labels[f"Q1n|{k}"] = (f"{v['class']}: ADVANTAGE_GROUPS_{v['advantage_groups']}/{v['groups']}"
                                  f" (undetermined {c_.get('undetermined', 0)}), median r_cell "
                                  + (f"{m1:.3f} (distinct cell pairs {m2:.3f})" if m1 is not None else "none"))
        for k, v in mech.items():
            for q, name in (("q1nT_cells", "Q1nT"), ("q1nD_cells", "Q1nD")):
                m = _med(v[q]["r"])
                labels[f"{name}|{k}"] = f"{v[q]['class']}: median {m:.3f}" if m is not None else f"{v[q]['class']}"
        labels.update({f"Q2n|{k}": v for k, v in dec_i["labels_if_gate_passed"].items()})
        for k, v in dec_f["labels_if_gate_passed"].items():
            # without the S5e comparison, which has no choices at these targets
            labels[f"Q3n|{k[4:]}|{k[:3]}"] = v.split("; S5e ")[0] + (")" if "; S5e " in v else "")
        for k, v in q3n_per_target(sd).items():
            labels.update({f"Q3n|{k}|{q}": s_ for q, s_ in v.items()})
        gate = bool(out["gate"]["R1n"]["pass"] and out["gate"]["R2n"]["pass"] and out["gate"]["R3n"]["pass"]
                    and r4["pass"] and r6["pass"] and st["status"] == "confirmed" and not smoke)
        out["gate"]["pass"] = gate
        out.update({"labels": labels if gate else {}, "labels_if_gate_passed": labels,
                    "part_b": {"s5n": pb, "s5i_final": pb_i}, "paired_change": paired_change(pb, pb_i),
                    "mechanism": {"s5n": mech, "s5i_final": mech_i},
                    "pool_clipping": {"s5n": pool_clipping(run), "s5i_final": pool_clipping(S5I_RUN)}})
    else:
        out["gate"]["pass"] = False
    out["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "decision_s5n.json", out, indent=1)
    print(json.dumps({"gate": {k: (v.get("pass") if isinstance(v, dict) else v) for k, v in out["gate"].items()},
                      "Q1n": {k: v for k, v in out["labels_if_gate_passed"].items() if k.startswith("Q1n")}},
                     indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    b = sub.add_parser("advance")
    b.add_argument("--run", required=True)
    b.add_argument("--budget-min", type=float, default=0.0)
    c = sub.add_parser("decide")
    c.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "advance": phase_advance, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
