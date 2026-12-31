"""S6d, selections: the rule of S5p with the replica supply rule and one guard, for uniform baselines and for
baselines whose pull-down is sized apart (protocol: experiments/S6d_protocol.md).

The code of S5p (with S5n, S5i and S5f behind it) runs unchanged except for four functions replaced in this process:
the two-point law and the pool evaluation (replica rule for nonlinear reads at the supply node), and the loading of
the state (guard 1.0 at both nodes; range values of supply rows only from this run).

    python experiments/S6d_selection.py init --baseline uniform|decoupled --form each|life --space results/S6d_space_<stamp>
                                             [--records-from results/S6d_..., repeatable] [--smoke]
                                             [--fine results/S6j_space_<stamp>]     (co-design dividers in half steps, S6j;
                                                                                     the last of its runs)
                                             [--static-energy tolerance]            (amendment 2: the static energy of a
                                                                                     co-design cell within 5 % of its baseline)
                                             [--exclusions-from results/S6d_...]    (amendment 5: start with the exclusions of
                                                                                     a confirmed selection of the same baselines)
    python experiments/S6d_selection.py advance --run results/S6d_<baseline>_<form>_<stamp> --budget-min 80     (repeat)
    python experiments/S6d_selection.py decide --run results/S6d_<baseline>_<form>_<stamp>
    python experiments/S6d_selection.py screen-check --run results/S6d_<baseline>_<form>_<stamp>
    python experiments/S6d_selection.py follow-up --run results/S6d_<baseline>_<form>_<stamp> --postlayout results/S6h_<stamp>
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import sys
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S5p_leakage as P  # noqa: E402  (installs the leakage and footprint conditions)
import S6d_space as SP  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.pcm_iv import replica_vt  # noqa: E402

R, I, F, S = P.R, P.I, P.F, P.S
CFG = SP.CFG
SEL = json.loads((ROOT / "experiments" / "S6d_selection.json").read_text())
REF = ROOT / CFG["s5p_run"]                                 # the selections this step replaces
GUARD = {k: float(CFG["guard"][k]) for k in ("dac_remap", "supply")}
FILES = ["experiments/S6d_config.json", "experiments/S6d_selection.json", "experiments/S6d_selection.py",
         "experiments/S6d_space.py"]
SUPPLY = "|supply|"

# ----------------------------------------------------------------------------------------------- the changed rules
SP.install_rule()                                           # two-point law: replica rule at the supply node


def levels_any(cm_p, cm_r, n: int, a: float, node: str, read, a_hat: Optional[float] = None,
               sl_step: Optional[float] = None, dl_bits: Optional[int] = None) -> Dict[str, tuple]:
    """The pool evaluation of S5i; at the supply node a nonlinear read gets the voltage of the replica rule. The old
    evaluation takes D / a_hat as the PCM voltage, so the replica voltage V* is passed to it as a_hat = D / V*."""
    if node != "supply" or read is None:
        return _levels_any(cm_p, cm_r, n, a, node, read, a_hat, sl_step, dl_bits)
    d = cm_p.d_v
    v = replica_vt(d, a if a_hat is None else a_hat, read[0])
    return _levels_any(cm_p, cm_r, n, a, node, read, d / v, sl_step, dl_bits)


_levels_any = I.levels_any
I.levels_any = levels_any
_load_state = F.load_state


def load_state(run: Path, smoke: bool):
    """F.load_state with the guard of this step, and with the range values of supply rows only from this run (those of
    the earlier runs hold the linear rule)."""
    cfg_q, plan, base, store, sel, rng, groups, _guard = _load_state(run, smoke)
    sel.guard = dict(GUARD)
    sel.node_guard = np.array([GUARD[k[1]] for k in sel.sp.key_t])
    for ks in [k for k in rng.vals if SUPPLY in k]:
        if ks in rng.own_vals:
            rng.vals[ks] = rng.own_vals[ks]
        else:
            del rng.vals[ks]
    return cfg_q, plan, base, store, sel, rng, groups, dict(GUARD)


F.load_state = load_state
_ctx_init, _ctx_reload = I.Ctx.__init__, I.Ctx.reload


def ctx_init(self, run: Path):
    _ctx_init(self, run)
    self.guard = dict(GUARD)


def ctx_reload(self) -> None:
    _ctx_reload(self)
    own = json.loads((self.sel / "range.json").read_text())["vals"]
    self.vals = {ks: v for ks, v in self.vals.items() if SUPPLY not in ks}
    self.vals.update({ks: v for ks, v in own.items() if SUPPLY in ks})


I.Ctx.__init__, I.Ctx.reload = ctx_init, ctx_reload

# the plans of this process: S5p as the start and as the reference of the reports
F.CFG["budgets"] = dict(F.CFG["budgets"], **SEL["budgets"])
F.CFG["smoke"] = dict(F.CFG["smoke"], groups=list(SEL["smoke"]["groups"]), **SEL["smoke"]["s5f_budgets"])
I.CFG["smoke"] = dict(I.CFG["smoke"], s5f_budgets=dict(SEL["smoke"]["s5f_budgets"]))
I.CFG["max_rounds"] = int(SEL["max_rounds"])
P.S5I_RUN = R.S5I_RUN = REF


def check_reference(pb_ref: dict) -> dict:
    """In the place of R6p: the pair statistic of this process on the records of S5p gives what S5p stored."""
    stored = json.loads((REF / "decision_s5p.json").read_text())["part_b"]["s5p"]
    mine = json.loads(json.dumps(S.s4.clean(pb_ref)))
    return {"reference": f"{CFG['s5p_run']}/decision_s5p.json", "pass": bool(mine == stored)}


R.check_r6n = check_reference


STATIC = {"ratio": 1.0}
_search = F.select_f


def select_f(*a, **kw):
    """The search of S5p; a co-design search (it knows its baseline, the argument ref) may exceed the static energy of the
    baseline by the ratio of the run (amendment 2; 1 in the runs before it)."""
    if a[11] is not None:
        a = a[:10] + (a[10] * STATIC["ratio"],) + a[11:]
    return _search(*a, **kw)


F.select_f = select_f


# ----------------------------------------------------------------------------------------------- spaces of a run
def fine_runs(last: Optional[Path]) -> List[Path]:
    """The runs of the finer co-design dividers, in their order: each names the one before it."""
    out: List[Path] = []
    while last is not None:
        out.insert(0, last)
        after = json.loads((last / "plan.json").read_text()).get("after")
        last = ROOT / after if after else None
    return out


def merged_space(space: Path, name: str, added: List[str], fine: Dict[Path, List[str]]) -> dict:
    """The space file of S5m with the new columns of the supply rows and, for the decoupled baselines, the added rows;
    with `fine` also the rows of the finer co-design dividers (S6j).
    A supply row that the space step dropped keeps its linear columns and has no nonlinear ones."""
    old = SP.read_space(SP.M_RUN / "space" / f"{name}.json.gz")
    new = SP.read_space(space / "space" / f"{name}.json.gz")["rows"]
    nl = [c for c in next(iter(new.values()))["iso"]["27"] if c.startswith("e15|") or c == "e14_nl"]
    for i, ks in enumerate(old["keys"]):
        if SUPPLY not in ks:
            continue
        for tab in ("iso", "pairs"):
            for k in old[tab]:
                if ks in new:
                    old[tab][k][i] = new[ks][tab][k]
                elif old[tab][k][i] is not None:
                    old[tab][k][i] = {c: v for c, v in old[tab][k][i].items() if c not in nl}
    old["keys"] += added
    old["prune"] += [None] * len(added)
    for tab in ("iso", "pairs"):
        for k in old[tab]:
            old[tab][k] += [new[ks][tab][k] for ks in added]
    for run, fine_rows in fine.items():
        more = SP.read_space(run / "space" / f"{name}.json.gz")["rows"]
        old["keys"] += fine_rows
        old["prune"] += [None] * len(fine_rows)
        for tab in ("iso", "pairs"):
            for k in old[tab]:
                old[tab][k] += [more[ks][tab][k] for ks in fine_rows]
    return old


def added_rows(space: Path) -> List[str]:
    """The rows of a space step that S5m does not hold and that every corner and supply keeps, in the order of the step:
    the decoupled baselines (S6d) or the finer co-design dividers (S6j)."""
    plan = json.loads((space / "plan.json").read_text())
    known = set(SP.read_space(SP.M_RUN / "space" / f"{plan['combos'][0]}.json.gz")["keys"])
    keep = None
    for n in plan["combos"]:
        rows = [ks for ks in SP.read_space(space / "space" / f"{n}.json.gz")["rows"] if ks not in known]
        keep = rows if keep is None else [k for k in keep if k in set(rows)]
    return keep


# ----------------------------------------------------------------------------------------------- phases
def meta_of(run: Path) -> dict:
    return json.loads((run / "s6d.json").read_text())


def phase_init(args) -> int:
    smoke, space = bool(args.smoke), ROOT / args.space
    delay_budget(args.fine)
    if not json.loads((space / "check.json").read_text())["pass"]:
        raise SystemExit("the checks of the spaces did not pass")
    fine = ROOT / args.fine if args.fine else None
    if fine is not None and not json.loads((fine / "check.json").read_text())["pass"]:
        raise SystemExit("the checks of the finer spaces did not pass")
    old = [e for e in json.loads((REF / "state.json").read_text())["excluded"] if SUPPLY not in e[1]]
    carried = carried_exclusions(args, old)
    run = make_run_dir(ROOT / "results", f"S6d_{args.baseline}_{args.form}", smoke)
    q_src, qd = ROOT / R.CFG["s4q_run"], run / "s4q"
    (qd / "space").mkdir(parents=True)
    for p in q_src.iterdir():
        if p.is_file():
            os.link(p, qd / p.name)
    added = added_rows(space) if args.baseline == "decoupled" else []
    fine_rows = {r: added_rows(r) for r in fine_runs(fine)}
    for name in json.loads((q_src / "plan.json").read_text())["combos"]:
        with gzip.open(qd / "space" / f"{name}.json.gz", "wt", encoding="utf-8", compresslevel=6) as f:
            json.dump(S.s4.clean(merged_space(space, name, added, fine_rows)), f)
    # records: layouts, delay, energies, Monte Carlo and data-line terms carry over; range and budget values of
    # supply rows do not
    sources = list(args.records_from or []) or [SEL["records_from"]]
    src, sd = I.sel_dir(ROOT / sources[0]), I.sel_dir(run)
    sd.mkdir()
    for name in R.CFG["copy"]:
        p = src / name
        shutil.copytree(p, sd / name) if p.is_dir() else shutil.copy2(p, sd / name)
    if not args.records_from:
        rg = json.loads((sd / "range.json").read_text())
        rg["vals"] = {ks: v for ks, v in rg["vals"].items() if SUPPLY not in ks}
        write_json(sd / "range.json", rg)
        bd = json.loads((sd / "budget.json").read_text())
        write_json(sd / "budget.json", {ks: v for ks, v in bd.items() if SUPPLY not in ks})
    R.use_space_run(run)
    pools = [] if smoke else list(SEL["pools_from"]) + [s for s in sources if s.startswith("results/S6d_")]
    write_json(run / "s5p.json", {"form": args.form, "pools_from": pools, "records_from": None}, indent=1)
    write_json(run / "s6d.json", {"experiment": "S6d", "baseline": args.baseline, "form": args.form, "smoke": smoke,
                                  "space": args.space, "added_rows": len(added), "fine": args.fine, "fine_rows": {r.name: len(v) for r, v in fine_rows.items()},
                                  "records_from": sources, "static_energy": args.static_energy,
                                  "static_energy_ratio": float(SEL["static_energy_ratio"][args.static_energy]),
                                  "excluded_from_s5p": old,
                                  "exclusions_from": args.exclusions_from, "excluded_from_selection": carried,
                                  "start_jst": now_jst().isoformat(timespec="seconds"),
                                  "sha256": {f: sha256_file(ROOT / f) for f in FILES} | P.hashes(),
                                  "sha256_space": {p.name: sha256_file(p) for p in sorted((space / "space").glob("*.json.gz"))},
                                  "sha256_fine": {f"{r.name}/{p.name}": sha256_file(p) for r in fine_rows for p in sorted((r / "space").glob("*.json.gz"))}},
               indent=1)
    for name, obj in (("config_used.json", I.CFG), ("s5f_config_used.json", json.loads(json.dumps({"CFG": F.CFG, "ECFG_reuse": F.ECFG["reuse"]})
                                                                    .replace("supply 0.91", "supply 1 in S6d"))),
                      ("s5n_config_used.json", R.CFG), ("s5p_config_used.json", P.CFG), ("s6d_config_used.json", {"S6d": CFG, "selection": SEL})):
        write_json(run / name, obj, indent=1)
    I.save_state(run, {"phase": "r1p", "round": 0, "excluded": [], "selected_round": -1, "status": "running", "history": []})
    print(run.relative_to(ROOT))
    return 0


def carried_exclusions(args, old: list) -> list:
    """Amendment 5: the exclusions of a confirmed selection of the same baselines and spaces, beyond those of S5p. They
    say that a cell exceeds its limit at a condition, in the pools or after extraction, and do not depend on the form of
    the leakage condition."""
    if not args.exclusions_from:
        return []
    src = ROOT / args.exclusions_from
    meta, st = meta_of(src), I.state(src)
    same = [meta["baseline"] == args.baseline, meta["space"] == args.space, meta.get("fine") == args.fine,
            meta.get("static_energy", "strict") == args.static_energy, meta["excluded_from_s5p"] == old]
    if st["status"] != "confirmed" or not all(same):
        raise SystemExit("the exclusions must come from a confirmed selection of the same baselines, spaces and energy rule")
    return [e for e in st["excluded"] if e not in old]


def delay_budget(fine: Optional[str]) -> None:
    """The number of cells that a search may give up for their post-layout records grows with the finer dividers."""
    F.CFG["rule"]["delay_budget_per_search"] = int(SEL["delay_budget_per_search"]["fine" if fine else "old"])


def phase_advance(args) -> int:
    run = ROOT / args.run
    delay_budget(meta_of(run).get("fine"))
    STATIC["ratio"] = float(meta_of(run).get("static_energy_ratio", 1.0))
    R.use_space_run(run)
    st = I.state(run)
    if st["phase"] == "r1p":
        # the leakage model against the stored records (R2p): same model and records as in S5p, taken from there; the
        # selections of S5p themselves are not repeated here, R4d compares the baselines at the input remap with them
        r2 = json.loads((REF / "r2p.json").read_text())
        old = json.loads((REF / "run_info_init.json").read_text())["sha256"]
        same = {f: old[f] for f in ("experiments/S5p_leak_model.py", "experiments/S5p_config.json")}
        r2["taken_from"], r2["pass"] = CFG["s5p_run"], bool(r2["pass"] and same and all(sha256_file(ROOT / f) == h for f, h in same.items()))
        write_json(run / "r2p.json", r2, indent=1)
        write_json(run / "r1i.json", {"pass": True, "note": "not used: the comparison with S5p is R4d"}, indent=1)
        st["phase"] = "rounds"
        st["excluded"] = meta_of(run)["excluded_from_s5p"] + meta_of(run).get("excluded_from_selection", [])
        if not r2["pass"]:
            st["status"] = "r2p_failed"
        I.save_state(run, st)
        if st["status"] != "running":
            return 1
    P.conditions_on(run)
    return I.phase_advance(args)


def same_baselines(run: Path, ref: Path) -> dict:
    """R3j: every baseline of the selection is that of the reference selection (same kind of baselines, form `each`), unless a
    condition that exceeded in the pools of one of the two excluded it."""
    pick = lambda r: {(x["scenario"], x["group"], n): ((v or {}).get("ks") if isinstance(v, dict) else v)
                      for x in json.loads((I.sel_dir(r) / "selections.json").read_text())["selections"] for n, v in x["U"].items()}
    a, b = pick(run), pick(ref)
    if meta_of(run)["smoke"]:
        b = {k: v for k, v in b.items() if k in a}
    exc = {(e[0], e[1]) for r in (run, ref) for e in I.state(r)["excluded"]}
    bad = [[*k, str(a.get(k)), str(b[k])] for k in b if a.get(k) != b[k] and (k[0], b[k]) not in exc and (k[0], a.get(k)) not in exc]
    return {"reference": str(ref.relative_to(ROOT)), "compared": len(b), "differ": bad, "pass": not bad and len(a) == len(b)}


def against_form_each(run: Path, ref: Path) -> dict:
    """Amendment 5: the searches of a selection of the form `life` against those of the form `each` with the same baseline.
    By the bound of amendment 3 a chosen cell of the form `each` also passes here, so that the cell of the form `life` has
    no larger footprint; exceptions: the pools of this run excluded that cell, or the limit of rejections ended the search."""
    load = lambda r: {(x["scenario"], x["group"]): x for x in json.loads((I.sel_dir(r) / "selections.json").read_text())["selections"]}
    a, b = load(run), load(ref)
    new = {(e[0], e[1]) for e in I.state(run)["excluded"]} - {(e[0], e[1]) for e in I.state(ref)["excluded"]}
    out: Dict[str, list] = {k: [] for k in ("same", "smaller", "only_in_life", "in_neither", "other_baseline", "excluded", "not_as_bounded")}
    for g, x in a.items():
        for lab, m in x["M"].items():
            n, o = lab.split(">")[0], b[g]["M"].get(lab) or {}
            ks = lambda s: (s["U"].get(n) or {}).get("ks") if isinstance(s["U"].get(n), dict) else None
            p, q = (m or {}).get("ks"), o.get("ks")
            row = [*g, lab, q, p]
            if ks(x) != ks(b[g]):
                out["other_baseline"].append(row)
            elif q is None:
                out["in_neither" if p is None else "only_in_life"].append(row)
            elif p == q:
                out["same"].append(row)
            elif p is not None and m["area"] <= o["area"] + 1e-9:
                out["smaller"].append(row)
            else:
                out["excluded" if (g[0], q) in new else "not_as_bounded"].append(row)
    return {"reference": str(ref.relative_to(ROOT)), "counts": {k: len(v) for k, v in out.items()}} | out


def baseline_check(run: Path) -> dict:
    """R4d: with the uniform baselines every baseline at the input remap is the cell of S5p, unless a condition that
    exceeded in the pools of this run excluded it."""
    old = {(x["scenario"], x["group"]): x for x in json.loads((REF / "sel" / "selections.json").read_text())["selections"]}
    new_exc = {(e[0], e[1]) for e in I.state(run)["excluded"]}
    same, bad = 0, []
    for x in json.loads((I.sel_dir(run) / "selections.json").read_text())["selections"]:
        a, b = (v["U"].get("dac_remap") for v in (x, old[(x["scenario"], x["group"])]))
        a, b = ((v.get("ks"), v.get("status")) if isinstance(v, dict) else v for v in (a, b))
        if a == b or (isinstance(b, tuple) and (x["scenario"], b[0]) in new_exc):
            same += 1
        else:
            bad.append([x["scenario"], x["group"], str(a), str(b)])
    return {"compared": same + len(bad), "differ": bad, "pass": not bad}


def ratios(run: Path) -> dict:
    """Per scenario and target: the layout-area ratio of every group against its smallest baseline (`smallest`, one of two
    baselines of equal area, as S5p; `smallest_all`, both of them) and against a baseline at the same node (the smallest
    ratio where both nodes have one)."""
    rows = json.loads((run / "decision_s5p.json").read_text())["slots"]["rows"]
    out: Dict[str, dict] = {}
    groups = {}
    for r in rows:
        groups.setdefault((r["scenario"], r["group"]), []).append(r)
    for (scn, grp), rs in groups.items():
        e = out.setdefault(f"{scn}|{grp.split('|')[2]}", {"smallest": {}, "smallest_all": {}, "same_node": {}, "baseline": {}})
        ch = [r for r in rs if r["status"] == "chosen"]
        areas = {r["U_node"]: (r["area_U"], r["U"]) for r in rs if r.get("area_U") is not None}
        lo = min(v[0] for v in areas.values()) if areas else None
        e["baseline"][grp] = {n: {"area": v[0], "ks": v[1]} for n, v in areas.items()}
        e["smallest"][grp] = min((r["r_slot"] for r in ch if r["area_U"] <= lo + 1e-9), default=None)
        # smallest baselines of equal area at both nodes: the co-design has to hold against each of them
        tied = [n for n, v in areas.items() if v[0] <= lo + 1e-9] if areas else []
        best = [min((r["r_slot"] for r in ch if r["U_node"] == n), default=None) for n in tied]
        e["smallest_all"][grp] = max(best) if best and None not in best else None
        e["same_node"][grp] = min((r["r_slot"] for r in ch if r["U_node"] == r["M_node"]), default=None)
    for e in out.values():
        for k in ("smallest", "smallest_all", "same_node"):
            v = [x for x in e[k].values() if x is not None]
            e[k + "_counts"] = {f"{t:g}": sum(x <= t for x in v) for t in SEL["ratio_counts"]} | {"groups": len(e[k]), "with_cell": len(v)}
    return out


def screen_report(run: Path) -> dict:
    """The footprint limit of the rows that were evaluated anew (supply rows, decoupled baselines): every chosen cell
    stays below it, and the searches at the supply node that ended without a cell."""
    cap, top, none = CFG["screen"]["area_um2"], {}, []
    added = set(added_rows(ROOT / meta_of(run)["space"])) if meta_of(run)["baseline"] == "decoupled" else set()
    runs, near = fine_runs(ROOT / meta_of(run)["fine"] if meta_of(run).get("fine") else None), {}
    for x in json.loads((I.sel_dir(run) / "selections.json").read_text())["selections"]:
        for fam in ("U", "M"):
            for slot, c in x[fam].items():
                if not isinstance(c, dict) or "ks" not in c:
                    if slot.split(">")[-1] == "supply":
                        none.append([x["scenario"], x["group"], fam, slot, (c or {}).get("status") if isinstance(c, dict) else str(c)])
                elif SUPPLY in c["ks"] or c["ks"] in added:
                    k = c["ks"].split("|")[1]
                    top[k] = max(top.get(k, 0.0), c["area"])
    if runs:                                              # chosen co-design cells close to the footprint limit of S6j
        fine = json.loads((ROOT / "experiments" / "S6j_config.json").read_text())["screen_wide" if len(runs) > 1 else "screen"]["area_um2"]
        near = {"limit_um2": fine, "within_10_percent": sorted({c["ks"] for x in json.loads((I.sel_dir(run) / "selections.json").read_text())["selections"]
                                                                for c in x["M"].values() if isinstance(c, dict) and c.get("area", 0.0) > 0.9 * fine})}
    return {"limit_um2": cap, "largest_chosen_um2": top, "searches_without_a_cell": none, "fine": near,
            "pass": all(v < cap[k] for k, v in top.items())}


def phase_decide(args) -> int:
    run = ROOT / args.run
    meta = meta_of(run)
    delay_budget(meta.get("fine"))
    STATIC["ratio"] = float(meta.get("static_energy_ratio", 1.0))
    P.phase_decide(args)
    d = json.loads((run / "decision_s5p.json").read_text())
    g = d["gate"]
    gate = {k: g[k] for k in ("R2p", "R2p_new_records", "R3p", "R4p", "R5p", "R6p") if k in g}
    gate["status"] = g["status"]
    if meta["baseline"] == "uniform" and (run / "sel" / "selections.json").exists():
        gate["R4d"] = baseline_check(run)
        ref = next((ROOT / r for r in meta["records_from"] if r.startswith("results/S6d_uniform_each_")), None)
        if meta.get("fine") and meta["form"] == "each" and ref is not None:
            gate["R3j"] = same_baselines(run, ref)
    if meta.get("exclusions_from") and (run / "sel" / "selections.json").exists():
        gate["R3j"] = same_baselines(run, ROOT / meta["exclusions_from"])
    if (run / "sel" / "selections.json").exists():
        gate["screen"] = screen_report(run)
    tag = f"{meta['baseline']}|{meta['form']}"
    labels = {k.replace("Q1p|", "Q1d|").replace("Q2p|", "Q2d|").replace(f"|{meta['form']}|", f"|{tag}|"): v
              for k, v in d["labels_if_gate_passed"].items()}
    rt = ratios(run) if "slots" in d else {}
    for k, e in rt.items():                                # Q2d: against both of two smallest baselines of equal area
        n = {c: e[c + "_counts"][f"{0.8:g}"] for c in ("smallest_all", "smallest", "same_node")}
        labels[f"Q2d|{tag}|{k}"] = (f"SMALLEST_BASELINE_{n['smallest_all']}/12 (one of two equal ones: {n['smallest']}/12); "
                                    f"SAME_NODE_{n['same_node']}/12")
    ok = bool(all(v["pass"] for v in gate.values() if isinstance(v, dict)) and gate["status"] == "confirmed" and not meta["smoke"])
    extra = {}
    if meta["form"] == "life" and meta.get("exclusions_from") and "R3j" in gate:
        extra["against_form_each"] = against_form_each(run, ROOT / meta["exclusions_from"])
    out = {"experiment": "S6d", "baseline": meta["baseline"], "form": meta["form"], "fine": meta.get("fine"),
           "static_energy": meta.get("static_energy", "strict"), "static_energy_ratio": STATIC["ratio"], "gate": gate | {"pass": ok},
           "labels": labels if ok else {}, "labels_if_gate_passed": labels, "ratios": rt, **extra,
           "exclusions_of_this_run": [e for e in I.state(run)["excluded"]
                                      if e not in meta["excluded_from_s5p"] + meta.get("excluded_from_selection", [])],
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision_s6d.json", out, indent=1)
    print(json.dumps({"gate": {k: (v.get("pass") if isinstance(v, dict) else v) for k, v in out["gate"].items()}, "labels": labels},
                     indent=1))
    return 0


def phase_screen_check(args) -> int:
    """R10p of S5p. A cell for which the generator finds no place for a contact counts as not buildable, as one whose
    layout fails the design rules, and the next one takes its place."""
    make = P.F.Layouts.make

    def make_or_skip(self, ks, log):
        try:
            return make(self, ks, log)
        except AssertionError:
            self.failed.add(ks)
            log(f"layout of {ks}: none from the generator")
            return False
    P.F.Layouts.make = make_or_skip
    return P.phase_screen_check(args)


def phase_follow_up(args) -> int:
    """Amendment 4: a further round of a confirmed selection, in a folder of its own. The cells whose budget with the
    error of the extracted cell (S6h) exceeds the limit are excluded at every condition of the last round where that is
    so, as those that exceed in the pools; `advance` then repeats the searches concerned."""
    src, post = ROOT / args.run, ROOT / args.postlayout
    meta, st = meta_of(src), I.state(src)
    if st["status"] != "confirmed":
        raise SystemExit("the selection is not confirmed")
    ratio: Dict[str, float] = {}
    for c in json.loads((post / "decision.json").read_text())["cases"]:
        if c["budget_extracted_over_L"] > 1.0:
            ratio[c["ks"]] = max(ratio.get(c["ks"], 0.0), c["ratio"])
    out = []
    for r in json.loads((src / f"confirm_r{st['round']}.json").read_text())["rows"]:
        if r["ks"] in ratio:
            e = r["points"][r["binding_point"]]["e_sys"] / r["L"]
            b = float(np.sqrt(r["budget_sys_over_L"] ** 2 + (ratio[r["ks"]] ** 2 - 1.0) * e ** 2))
            if b > 1.0:
                out.append({"condition": [r["scenario"], r["ks"], r["col"], r["L"]], "budget_pool_over_L": r["budget_sys_over_L"],
                            "ratio_extracted": ratio[r["ks"]], "budget_extracted_over_L": b})
    if not out:
        raise SystemExit("no condition exceeds with the extracted error")
    run = make_run_dir(ROOT / "results", f"S6d_{meta['baseline']}_{meta['form']}", meta["smoke"])
    shutil.copytree(src, run, dirs_exist_ok=True, ignore=shutil.ignore_patterns("decision*.json", "independent_check.*", "r10p.json", "run_info_*.json",
                                                                                "edl.json.gz", "run.log"))
    st.update({"status": "running", "round": st["round"] + 1, "excluded": st["excluded"] + [o["condition"] for o in out]})
    I.save_state(run, st)
    write_json(run / "s6d.json", meta | {"follows": args.run, "postlayout_run": args.postlayout, "postlayout_exclusions": out,
                                         "start_jst": now_jst().isoformat(timespec="seconds"),
                                         "sha256": {f: sha256_file(ROOT / f) for f in FILES} | P.hashes()}, indent=1)
    print(run.relative_to(ROOT))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--baseline", choices=list(CFG["selections"]), required=True)
    a.add_argument("--form", choices=list(CFG["forms"]), required=True)
    a.add_argument("--space", required=True)
    a.add_argument("--records-from", action="append")
    a.add_argument("--fine", help="spaces of the co-design dividers in half steps (S6j)")
    a.add_argument("--static-energy", choices=list(SEL["static_energy_ratio"])[:2], default="strict")
    a.add_argument("--exclusions-from", help="confirmed selection whose exclusions the run starts with (amendment 5)")
    a.add_argument("--smoke", action="store_true")
    b = sub.add_parser("advance")
    b.add_argument("--run", required=True)
    b.add_argument("--budget-min", type=float, default=0.0)
    for name in ("decide", "screen-check"):
        sub.add_parser(name).add_argument("--run", required=True)
    c = sub.add_parser("follow-up")
    c.add_argument("--run", required=True)
    c.add_argument("--postlayout", required=True, help="run of S6h on the final cells of the selection")
    args = ap.parse_args()
    return {"init": phase_init, "advance": phase_advance, "decide": phase_decide,
            "screen-check": phase_screen_check, "follow-up": phase_follow_up}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
