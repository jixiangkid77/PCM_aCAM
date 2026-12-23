"""S5p: the final selection rule with a leakage condition on the co-design cell (0.2 and 0.3 LSB).

S5a recorded the leakage weight of every pair (Q5a: the co-design cell within 5 % of its baseline in 6 of 19 pairs),
but the weight was never a condition of the selection. Here the co-design searches of the final rule (S5i) get two
more conditions:

  leakage    the post-layout leakage weight of the co-design cell is at most 1.05 times that of its baseline.
             Form "each": at every condition and drift end of the delay records (the form of Q5a and of the delay
             condition). Form "life": per condition, the larger of the two drift ends of each cell (run and reported
             as well).
  footprint  a co-design row must have a smaller footprint than its baseline.

A nominal model (S5p_leak_model.py) screens the rows before the post-layout evaluation. The S5i and S5n code runs
unchanged; three functions are wrapped in this process, and the wrappers do nothing until the check R1p has passed.

    python experiments/S5p_leakage.py init --form each [--smoke]
    python experiments/S5p_leakage.py advance --run results/S5p_each_<stamp> --budget-min 100       (repeat)
    python experiments/S5p_leakage.py decide --run results/S5p_each_<stamp>
    python experiments/S5p_leakage.py screen-check --run results/S5p_each_<stamp>                    (check R10p)
    python experiments/S5p_leakage.py init --form life --records-from results/S5p_each_<stamp>      (then as above)
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
os.chdir(ROOT)

import S5n_relaxed as R  # noqa: E402
import S5p_leak_model as LM  # noqa: E402
from S5l_final_arrays import R_MAX, quart  # noqa: E402
from pcm_acam.io_utils import environment_info, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

I, F, Q = R.I, R.F, R.Q
S, E = F.S, F.E
CFG_PATH = ROOT / "experiments" / "S5p_config.json"
PROTOCOL = ROOT / "experiments" / "S5p_protocol.md"
CODE = Path(__file__).resolve()
CFG = json.loads(CFG_PATH.read_text())
S5I_RUN = ROOT / CFG["s5i_run"]
LIMIT, PRE = float(CFG["leak"]["limit"]), float(CFG["leak"]["prefilter"])
SPREAD_MAX = PRE / LIMIT
COUNTERS = ("n_e2_rows_new", "n_mc_new", "n_delay_new", "n_layouts_new", "n_exact_rows", "n_edl_rows")

# the plans of this process: the targets of S5i, on the spaces and with the record copies of S5n
assert list(R.CFG["r1n"]["targets_lsb"]) == list(CFG["targets_lsb"])
assert int(R.CFG["q1n"]["min_groups"]) == int(CFG["q1p"]["min_groups"])      # R.part_b gives the class of Q1p
F.CFG["targets_lsb"] = list(CFG["targets_lsb"])
F.CFG["budgets"] = dict(F.CFG["budgets"], **CFG["budgets"])
F.CFG["smoke"] = dict(F.CFG["smoke"], groups=list(CFG["smoke"]["groups"]), **CFG["smoke"]["s5f_budgets"])
I.CFG["pool_sources"] = list(I.CFG["pool_sources"]) + [CFG["s5n_run"] + "/pools"]
I.CFG["smoke"] = dict(I.CFG["smoke"], s5f_budgets=dict(CFG["smoke"]["s5f_budgets"]))
I.CFG["max_rounds"] = int(CFG["max_rounds"])

# ----------------------------------------------------------------------------------------------- the two conditions
LEAK = {"on": False, "form": None, "ref": None, "run": None}
_MODEL = {"lm": None, "w": {}, "new": 0}


def hw(key_t) -> str:
    _f, node, d, k, inv, w, l = key_t
    return f"{node}|{float(d):g}|{float(k):g}|{inv}|{float(w):g}|{float(l):g}"


def model_w(key_t) -> dict:
    h = hw(key_t)
    if h not in _MODEL["w"]:
        if _MODEL["lm"] is None:
            _MODEL["lm"] = LM.LeakModel()
        _MODEL["w"][h] = _MODEL["lm"].cell(key_t)
        _MODEL["new"] += 1
    return _MODEL["w"][h]


def load_weights(run: Path) -> None:
    p = run / "leak_model.json"
    if p.exists():
        _MODEL["w"].update(json.loads(p.read_text())["weights"])


def save_weights() -> None:
    if LEAK["run"] is not None and _MODEL["new"]:
        tmp = LEAK["run"] / "leak_model.tmp"
        write_json(tmp, {"conditions": LM.CONDITIONS, "ends": list(LM.ENDS), "weights": _MODEL["w"]}, indent=None)
        tmp.replace(LEAK["run"] / "leak_model.json")
        _MODEL["new"] = 0


_feasible = S.Selector.feasible


def feasible(self, scn):
    """The feasible rows; in a co-design search also smaller than the baseline and inside the model screen."""
    ok = _feasible(self, scn)
    ref = LEAK["ref"]
    if not LEAK["on"] or ref is None:
        return ok
    ck = ("leak", ref, LEAK["form"], scn)
    if ck not in self.cache:
        if not hasattr(self, "_kidx"):
            self._kidx = {ks: i for i, ks in enumerate(self.sp.keys)}
        iu = self._kidx[ref]
        wu, a_u = model_w(self.sp.key_t[iu]), float(self.sp.area[iu])
        m = np.zeros(self.sp.n, bool)
        for i in np.nonzero(ok & (np.asarray(self.fam) == "M") & (np.asarray(self.sp.area, float) < a_u))[0]:
            m[i] = LM.ratio(model_w(self.sp.key_t[i]), wu, LEAK["form"]) <= PRE
        self.cache[ck] = m
        save_weights()
    return ok & self.cache[ck]


S.Selector.feasible = feasible
_compare = E.Delay.compare


def compare(self, m_ks: str, u_ks: str) -> dict:
    """The delay condition and, once the conditions are on, the leakage condition on the post-layout records."""
    c = _compare(self, m_ks, u_ks)
    if LEAK["on"]:
        wm, wu = LM.record_weights(self.get(m_ks)), LM.record_weights(self.get(u_ks))
        r = {f: float(LM.ratio(wm, wu, f)) for f in ("each", "life")}
        c["leak"] = {"form": LEAK["form"], "ratio": r, "limit": LIMIT, "pass": bool(r[LEAK["form"]] <= LIMIT)}
        if not c["leak"]["pass"]:
            c["pass"] = False
            c["failing"] = list(c["failing"]) + ["leak_weight"]
    return c


E.Delay.compare = compare
_select_f = F.select_f


def select_f(*a, **kw):
    """F.select_f; a co-design search (families ["M"]) knows its baseline, the argument ref."""
    fams, ref = a[8], a[11]
    LEAK["ref"] = ref if (LEAK["on"] and list(fams) == ["M"]) else None
    try:
        return _select_f(*a, **kw)
    finally:
        LEAK["ref"] = None


F.select_f = select_f


def meta_of(run: Path) -> dict:
    return json.loads((run / "s5p.json").read_text())


def conditions_on(run: Path) -> dict:
    meta = meta_of(run)
    I.CFG["pool_sources"] = list(I.CFG["pool_sources"]) + [p + "/pools" for p in meta["pools_from"]
                                                           if p + "/pools" not in I.CFG["pool_sources"]]
    LEAK.update(on=True, form=meta["form"], run=run)
    load_weights(run)
    return meta


def hashes() -> dict:
    files = (CFG_PATH, PROTOCOL, CODE, Path(LM.__file__).resolve(), ROOT / "experiments" / "S5l_final_arrays.py",
             ROOT / "experiments" / "S5l_config.json")
    out = {str(p.relative_to(ROOT)): sha256_file(p) for p in files}
    out.update(R.hashes())
    return out


def is_rec(v) -> bool:
    """A chosen record of a selection (not a status)."""
    return E.is_rec(v) and v.get("status") is None


# ----------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    gate = R.s5m_gate()
    if not gate["pass"]:
        raise SystemExit(f"the S5m checks did not pass: {gate}")
    # records to start from: the final S5i records, or those of an earlier S5p run (the same cells need no second
    # layout and evaluation; R1p then shows that these records still give the final S5i selections)
    src_run = (ROOT / args.records_from) if args.records_from else None
    pools_from = list(args.pools_from or [])
    for p in ([args.records_from] if args.records_from else []) + pools_from:
        r_ = ROOT / p
        if not (r_ / "s5p.json").exists() or not (r_ / "state.json").exists():
            raise SystemExit(f"{p} is not an S5p run folder")
        if I.is_smoke(r_) != bool(args.smoke):
            raise SystemExit(f"{p}: a smoke run and a main run do not share records or pools")
        if I.state(r_)["status"] == "running":
            raise SystemExit(f"{p} has not ended")
    if args.records_from and args.records_from not in pools_from:
        pools_from.append(args.records_from)
    run = make_run_dir(ROOT / "results", f"S5p_{args.form}", args.smoke)
    q_src, m_src = ROOT / R.CFG["s4q_run"], ROOT / R.CFG["s5m_run"]
    qd = run / "s4q"
    (qd / "space").mkdir(parents=True)
    for p in q_src.iterdir():
        if p.is_file():
            os.link(p, qd / p.name)
    plan = json.loads((q_src / "plan.json").read_text())
    for name in plan["combos"]:
        os.link(m_src / "space" / f"{name}.json.gz", qd / "space" / f"{name}.json.gz")
    sd = I.sel_dir(run)
    sd.mkdir()
    src = I.sel_dir(src_run) if src_run else S5I_RUN / "sel"
    for name in R.CFG["copy"]:
        p = src / name
        if p.is_dir():
            shutil.copytree(p, sd / name)
        else:
            shutil.copy2(p, sd / name)
    R.use_space_run(run)
    write_json(run / "s5p.json", {"form": args.form, "pools_from": pools_from,
                                  "records_from": args.records_from or None}, indent=1)
    write_json(run / "config_used.json", I.CFG, indent=1)
    write_json(run / "s5f_config_used.json", {"CFG": F.CFG, "ECFG_reuse": F.ECFG["reuse"]}, indent=1)
    write_json(run / "s5n_config_used.json", R.CFG, indent=1)
    write_json(run / "s5p_config_used.json", CFG, indent=1)
    spaces = {f"s4q/space/{p.name}": sha256_file(p) for p in sorted((qd / "space").iterdir())}
    write_json(run / "run_info_init.json", {"experiment": "S5p", "form": args.form, "smoke": args.smoke,
                                            "copied_from": str(src.relative_to(ROOT)),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "s5m_gate": gate, "sha256": hashes(), "sha256_spaces": spaces,
                                            "environment": environment_info()}, indent=1)
    I.save_state(run, {"phase": "r1p", "round": 0, "excluded": [], "selected_round": -1, "status": "running",
                       "history": []})
    print(run.relative_to(ROOT))
    return 0


def r2p_stored(lm) -> dict:
    r2 = LM.validate(LM.stored_delay_records(CFG["r2p"]["records"]), lm)
    r2.update(records=list(CFG["r2p"]["records"]), spread_max=SPREAD_MAX)
    r2["pass"] = bool(r2["values"] > 0 and r2["spread"] <= SPREAD_MAX)
    return r2


def phase_advance(args) -> int:
    run = ROOT / args.run
    R.use_space_run(run)
    st = I.state(run)
    if st["phase"] == "r1p":
        log = Q.make_logger(run / "run.log")
        meta = meta_of(run)
        # R1p: with both conditions off, the copied records give the final S5i selections without new work
        ok = R.run_r1n(run, (lambda msg: None) if meta.get("records_from") else log)
        if meta.get("records_from"):
            # R.run_r1n compares the counters with those of the final S5i run; the counters of copied records are
            # those of the run they come from
            r1 = json.loads((run / "r1n.json").read_text())
            ref = json.loads((I.sel_dir(ROOT / meta["records_from"]) / "selections.json").read_text())
            r1["counters"] = {k: [ref[k], v[1]] for k, v in r1["counters"].items()}
            r1["counters_reference"] = meta["records_from"]
            r1["pass"] = ok = bool(r1["selections_equal"] and sum(r1["work_requested"].values()) == 0
                                   and all(a == b for a, b in r1["counters"].values()))
            for name in ("r1n.json", "r1i.json"):
                write_json(run / name, r1, indent=1)
            log(f"R1p with the records of {meta['records_from']}: {'pass' if ok else 'FAIL'} ({r1['compared']} "
                f"selections, equal {r1['selections_equal']}, work requested {sum(r1['work_requested'].values())})")
        # R2p: the nominal model against the stored post-layout records
        _MODEL["lm"] = LM.LeakModel()          # one model per process: its sweeps serve the check and the screen
        r2 = r2p_stored(_MODEL["lm"])
        write_json(run / "r2p.json", r2, indent=1)
        log(f"R2p: {r2['values']} values of {r2['cells']} cells, model / record - 1 in [{r2['min']:+.4f}, "
            f"{r2['max']:+.4f}], spread {r2['spread']:.4f} (limit {SPREAD_MAX:.4f}), pass {r2['pass']}")
        st["phase"] = "rounds"
        st["excluded"] = json.loads((S5I_RUN / "state.json").read_text())["excluded"]
        if not (ok and r2["pass"]):
            st["status"] = "r1p_failed" if not ok else "r2p_failed"
        I.save_state(run, st)
        if st["status"] != "running":
            return 1
    conditions_on(run)
    return I.phase_advance(args)


# ----------------------------------------------------------------------------------------------- reports
def load_sel(sd: Path, smoke: bool):
    """The selector of the run (spaces, stored energies and Monte Carlo records) and its groups; read only."""
    _cfg_q, _plan, _base, _store, sel, _rng, groups, _guard = F.load_state(sd, smoke)
    return sel, {g["name"]: g for g in groups}


def search_rows(sel, scn: str, g: dict, node: str) -> list:
    """The rows a co-design search of the rule starts from, in its order (S5f select_f: feasible, family M, error
    limit, model clipping, node), before the two conditions of S5p. For the reports and the check R10p only."""
    cut = sel.cfg["clipping_signoff"]["cutoff"]
    em = sel.emax(scn, g["col"])
    cv, _ = sel.cvals(scn, g["enc"])
    lim = g["target_lsb"] * sel.node_guard
    ccut = np.array([cut[f] for f in sel.fam])
    ok = _feasible(sel, scn) & (np.asarray(sel.fam) == "M") & (em <= lim) & (np.max(cv, axis=0) <= ccut)
    ok &= np.array([k[1] == node for k in sel.sp.key_t])
    return sorted(np.nonzero(ok)[0], key=lambda i: (sel.sp.area[i], sel.sp.keys[i]))


def failing_class(r_: dict) -> str:
    """A rejected cell by what it failed on the post-layout records."""
    if r_.get("reason") != "delay":
        return str(r_.get("reason"))
    f = set(r_.get("failing") or [])
    if f == {"leak_weight"}:
        return "leakage_only"
    return "delay_and_leakage" if "leak_weight" in f else "delay_only"


def slots(sd: Path, sel, gmap: dict, form: str) -> dict:
    """Every co-design slot of the final selections: layout areas, the ratio to its own baseline, the stored leakage
    ratios, the rejected cells by what they failed, how many rows each of the two conditions leaves, and what became
    of the cell that the final S5i run chose in this slot."""
    lay, delay = F.Layouts(sd), F.Delay(sd)
    area = {ks: float(c["area_um2"]) for ks, c in lay.idx.items()}
    kidx = {ks: i for i, ks in enumerate(sel.sp.keys)}
    fp = np.asarray(sel.sp.area, float)
    s5i = {(x["scenario"], x["group"]): x
           for x in json.loads((S5I_RUN / "sel" / "selections.json").read_text())["selections"]}
    rows = []
    for x in json.loads((sd / "selections.json").read_text())["selections"]:
        scn, g = x["scenario"], gmap[x["group"]]
        xi = s5i[(scn, x["group"])]
        us = {n: u for n, u in x["U"].items() if is_rec(u) and u["ks"] in area}
        a_min = min((area[u["ks"]] for u in us.values()), default=None)
        for un, u in us.items():
            iu = kidx[u["ks"]]
            wu = model_w(sel.sp.key_t[iu])
            for n in F.CFG["nodes"]:
                m = x["M"].get(f"{un}>{n}")
                idx = search_rows(sel, scn, g, n)
                small = [i for i in idx if fp[i] < fp[iu]]
                ratio = {i: float(LM.ratio(model_w(sel.sp.key_t[i]), wu, form)) for i in small}
                row = {"scenario": scn, "group": x["group"], "U_node": un, "M_node": n, "U": u["ks"],
                       "area_U": area[u["ks"]], "smallest_U": bool(area[u["ks"]] == a_min),
                       "search_rows": len(idx), "with_smaller_footprint": len(small),
                       "inside_screen": sum(1 for v in ratio.values() if v <= PRE)}
                if is_rec(m) and m["ks"] in area:
                    rej = m.get("rejected_before", [])
                    row.update(status="chosen", M=m["ks"], area_M=area[m["ks"]], r_slot=area[m["ks"]] / area[u["ks"]],
                               leak=m.get("delay", {}).get("leak", {}).get("ratio"),
                               model_ratio=float(LM.ratio(model_w(sel.sp.key_t[kidx[m["ks"]]]), wu, form)))
                else:
                    rej = (m or {}).get("rejected", []) if isinstance(m, dict) else []
                    row.update(status=(m if isinstance(m, str) else (m or {}).get("status", "none")))
                row["rejected"] = [{"ks": r_["ks"], "class": failing_class(r_)} for r_ in rej]
                # the cell of the final S5i run in this slot, if that run had the same baseline
                ui, mi = xi["U"].get(un), xi["M"].get(f"{un}>{n}")
                if not (is_rec(ui) and ui["ks"] == u["ks"]):
                    fate = "other_baseline"
                elif not is_rec(mi):
                    fate = "s5i_none"
                elif row.get("M") == mi["ks"]:
                    fate = "kept"
                elif fp[kidx[mi["ks"]]] >= fp[iu]:
                    fate = "footprint"
                elif LM.ratio(model_w(sel.sp.key_t[kidx[mi["ks"]]]), wu, form) > PRE:
                    fate = "screen"
                elif LM.ratio(LM.record_weights(delay.get(mi["ks"])), LM.record_weights(delay.get(u["ks"])),
                              form) > LIMIT:
                    fate = "leakage_on_records"
                else:
                    fate = "other"
                row["s5i_cell"] = {"M": mi["ks"] if is_rec(mi) else None, "fate": fate}
                rows.append(row)
    save_weights()
    return {"rows": rows}


def count(v) -> dict:
    out: dict = {}
    for x in v:
        out[x] = out.get(x, 0) + 1
    return dict(sorted(out.items()))


def slot_summary(sl: dict) -> dict:
    """Per scenario and target: groups with a chosen cell at r <= R_MAX against the smallest baseline of the group and
    against a baseline at the same node; slot statuses; the rejected cells by what they failed; the searches that ended
    at the rejection limit; what each condition leaves; the cells of the final S5i run by what became of them."""
    out = {}
    for scn, t in sorted({(r["scenario"], r["group"].split("|")[2]) for r in sl["rows"]}):
        rows = [r for r in sl["rows"] if r["scenario"] == scn and r["group"].split("|")[2] == t]
        groups = sorted({r["group"] for r in rows})
        best_small, best_same = [], []
        for g in groups:
            a = [r["r_slot"] for r in rows if r["group"] == g and r["status"] == "chosen" and r["smallest_U"]]
            b = [r["r_slot"] for r in rows if r["group"] == g and r["status"] == "chosen" and r["U_node"] == r["M_node"]]
            best_small.append(min(a) if a else None)
            best_same.append(min(b) if b else None)

        def f(v):
            return {"groups": len(v), "with_cell": sum(x is not None for x in v),
                    "le_r_max": sum(x is not None and x <= R_MAX for x in v),
                    "r": quart([x for x in v if x is not None])}

        chosen = [r for r in rows if r["status"] == "chosen"]
        limit = [r for r in rows if r["status"] == "none_within_budget"]
        out[f"{scn}|{t}"] = {
            "against_smallest_baseline": f(best_small), "same_node": f(best_same),
            "slots": len(rows), "status": count(r["status"] for r in rows),
            "status_by_slot_type": {k: count(r["status"] for r in rows if f"{r['U_node']}>{r['M_node']}" == k)
                                    for k in sorted({f"{r['U_node']}>{r['M_node']}" for r in rows})},
            "rejected_cells": count(x["class"] for r in rows for x in r["rejected"]),
            "searches_at_rejection_limit": {"n": len(limit),
                                            "with_a_leakage_rejection": sum(
                                                1 for r in limit if any("leakage" in x["class"] for x in r["rejected"]))},
            "slots_without_rows": {"search_rows": sum(1 for r in rows if r["search_rows"] == 0),
                                   "with_smaller_footprint": sum(1 for r in rows if r["with_smaller_footprint"] == 0),
                                   "inside_screen": sum(1 for r in rows if r["inside_screen"] == 0)},
            "rows": {k: int(sum(r[k] for r in rows)) for k in ("search_rows", "with_smaller_footprint", "inside_screen")},
            "s5i_cells": count(r["s5i_cell"]["fate"] for r in rows),
            "r_slot": quart([r["r_slot"] for r in chosen]),
            "leak_ratio_each": quart([r["leak"]["each"] for r in chosen if r.get("leak")]),
            "leak_ratio_life": quart([r["leak"]["life"] for r in chosen if r.get("leak")]),
            "model_over_record_ratio": quart([r["model_ratio"] / r["leak"][sl["form"]] for r in chosen
                                              if r.get("leak")])}
    return out


def array_cases(sd: Path) -> dict:
    """Per scenario and target: the array cases (dataset and bound arrangement, 8-bit table) by status."""
    out: dict = {}
    for g in json.loads((sd / "decision.json").read_text())["groups"]:
        k = f"{g['scenario']}|{g['group'].split('|')[2]}"
        for ch in g["choices"]:
            c8 = ch["lut8"]
            s_ = f"{c8.get('status')}|U at {c8.get('U_node')}"
            out.setdefault(k, {})[s_] = out.setdefault(k, {}).get(s_, 0) + 1
    return {k: dict(sorted(v.items())) for k, v in sorted(out.items())}


def pair_changes(pb: dict, pb_ref: dict, sel) -> dict:
    """The chosen pairs of the array choices (scenario, group, U node, M node) of the final S5i selections and of this
    run, per scenario and target, and the S5i pairs on the basis of this run (co-design footprint below the
    baseline's)."""
    kidx = {ks: i for i, ks in enumerate(sel.sp.keys)}
    fp = np.asarray(sel.sp.area, float)
    key = lambda p: (p["scenario"], p["group"], p["U_node"], p["M_node"])
    ref, new = {key(p): p for p in pb_ref["pairs"]}, {key(p): p for p in pb["pairs"]}
    names = {k[1] for k in new} | {g.split("|", 1)[1] for g in pb["groups"]}
    out = {}
    for scn, t in sorted({(k[0], k[1].split("|")[2]) for k in ref if k[1] in names}):
        kr = [k for k in ref if k[0] == scn and k[1].split("|")[2] == t and k[1] in names]
        kn = [k for k in new if k[0] == scn and k[1].split("|")[2] == t]
        small = [k for k in kr if fp[kidx[ref[k]["M"]]] < fp[kidx[ref[k]["U"]]]]
        both = [k for k in kr if k in new]
        base3 = {k[:3] for k in kn}
        out[f"{scn}|{t}"] = {
            "s5i_pairs": len(kr), "s5i_r_cell": quart([ref[k]["r_cell"] for k in kr]),
            "s5i_pairs_r_cell_ge_1": sum(1 for k in kr if ref[k]["r_cell"] >= 1.0),
            "s5i_pairs_with_smaller_footprint": len(small),
            "s5i_r_cell_of_those": quart([ref[k]["r_cell"] for k in small]),
            "pairs": len(kn), "r_cell": quart([new[k]["r_cell"] for k in kn]),
            "pairs_r_cell_ge_1": sum(1 for k in kn if new[k]["r_cell"] >= 1.0),
            "s5i_pairs_with_a_pair_here": len(both),
            "of_those_same_cells": sum(1 for k in both if (new[k]["U"], new[k]["M"]) == (ref[k]["U"], ref[k]["M"])),
            "r_cell_change_of_those": quart([new[k]["r_cell"] - ref[k]["r_cell"] for k in both]),
            "s5i_pairs_whose_baseline_has_no_pair_here": sum(1 for k in kr if k[:3] not in base3),
            "pairs_not_in_s5i": sum(1 for k in kn if k not in ref)}
    return out


def paired(pb: dict, pb_ref: dict) -> dict:
    """Per scenario and group, the change of the median r_cell from the final S5i selections to this run."""
    rows = []
    for k, v in sorted(pb["groups"].items()):
        ref = pb_ref["groups"].get(k)
        a, b = (ref or {}).get("median_r_cell"), v["median_r_cell"]
        rows.append({"group": k, "s5i": a, "s5p": b, "change": (b - a) if a is not None and b is not None else None})
    ch = [r["change"] for r in rows if r["change"] is not None]
    return {"groups": rows, "change": quart(ch), "increased": sum(1 for c in ch if c > 1e-12), "compared": len(ch),
            "lost": sum(1 for r in rows if r["s5i"] is not None and r["s5p"] is None)}


def check_r9p(sd: Path, st: dict) -> dict:
    """R9p: the two conditions act on co-design searches only, so every baseline selection equals that of the final
    S5i run, unless a condition that exceeded in the pools of this run excluded the S5i cell."""
    s5i = {(x["scenario"], x["group"]): x
           for x in json.loads((S5I_RUN / "sel" / "selections.json").read_text())["selections"]}
    old = {(e[0], e[1]) for e in json.loads((S5I_RUN / "state.json").read_text())["excluded"]}
    new = {(e[0], e[1]) for e in st["excluded"]} - old
    norm = lambda v: (v.get("ks"), v.get("status")) if isinstance(v, dict) else v
    same, explained, unexplained = 0, [], []
    for x in json.loads((sd / "selections.json").read_text())["selections"]:
        xi = s5i[(x["scenario"], x["group"])]
        for n in F.CFG["nodes"]:
            a, b = x["U"].get(n), xi["U"].get(n)
            if norm(a) == norm(b):
                same += 1
            elif isinstance(b, dict) and (x["scenario"], b.get("ks")) in new:
                explained.append(f"{x['scenario']}|{x['group']}|{n}")
            else:
                unexplained.append(f"{x['scenario']}|{x['group']}|{n}")
    return {"baseline_slots": same + len(explained) + len(unexplained), "equal": same,
            "changed_by_an_exclusion_of_this_run": explained, "unexplained": unexplained,
            "pass": not unexplained}


def write_s5a_pairs(sd: Path, start_keys: set) -> dict:
    """R11p: a chosen pair whose co-design cell got its delay record in this run goes to sel/s5a/pairs.json, which the
    S5a independent check reads. Both cells need their records in sel/s5a; without such a pair, the first cell
    evaluated in this run with any baseline evaluated in sel/s5a."""
    own = {k: v for k, v in F.Delay(sd).own.items() if not v.get("failed")}
    new = [k for k in own if k not in start_keys]
    pair = None
    for x in json.loads((sd / "selections.json").read_text())["selections"]:
        for slot, m in x["M"].items():
            u = x["U"].get(slot.split(">")[0])
            if pair is None and is_rec(m) and is_rec(u) and m["ks"] in new and u["ks"] in own:
                pair = {"U": u["ks"], "M": m["ks"], "groups": [f"{x['scenario']}|{x['group']}"], "chosen_pair": True}
    if pair is None:
        m0 = next((k for k in new if k.startswith("M|")), None)
        u0 = next((k for k in new if k.startswith("U|")), None) or next((k for k in own if k.startswith("U|")), None)
        if m0 and u0:
            pair = {"U": u0, "M": m0, "groups": [], "chosen_pair": False}
    if pair is not None:
        write_json(sd / "s5a" / "pairs.json", [dict(pair, pair="p00")], indent=1)
    return {"pair": pair, "delay_cells_of_this_run": len(new), "written": pair is not None}


def phase_decide(args) -> int:
    run = ROOT / args.run
    R.use_space_run(run)
    meta = conditions_on(run)
    form = meta["form"]
    st, sd, smoke = I.state(run), I.sel_dir(run), I.is_smoke(run)
    I.phase_decide(argparse.Namespace(run=args.run))
    dec_i = json.loads((run / "decision.json").read_text())
    if not (sd / "decision.json").exists() and smoke and (sd / "selections.json").exists() and \
            json.loads((sd / "selections.json").read_text()).get("status") == "decided":
        F.phase_decide(argparse.Namespace(run=str(sd.relative_to(ROOT))))
    r2 = json.loads((run / "r2p.json").read_text())
    out = {"form": form, "records_from": meta.get("records_from"),
           "gate": {"R1p": dec_i["gate"]["R1i"],
                    "R2p": {k: r2[k] for k in ("values", "cells", "min", "max", "spread", "spread_max", "pass")},
                    "R3p": dec_i["gate"]["R2i"], "R4p": dec_i["gate"]["R3i"], "status": st["status"]},
           "labels": {}, "labels_if_gate_passed": {}, "selection_statuses": R.statuses(sd),
           "pool_signoff": {"history": st["history"], "excluded": st["excluded"]}}
    pb_i = R.part_b(S5I_RUN / "sel")
    r6 = R.check_r6n(pb_i)
    out["gate"]["R6p"] = r6
    # R2p on the records that the stored ones do not hold: those of this run and, with --records-from, of the run
    # whose records were copied. The screen needs the spread over stored and new cells together.
    start = I.sel_dir(ROOT / meta["records_from"]) if meta.get("records_from") else S5I_RUN / "sel"
    start_keys = set(json.loads((start / "delay.json").read_text()))
    s5i_keys = set(json.loads((S5I_RUN / "sel" / "delay.json").read_text()))
    own = json.loads((sd / "delay.json").read_text())
    new = {k: v for k, v in own.items() if k not in s5i_keys}
    if _MODEL["lm"] is None:
        _MODEL["lm"] = LM.LeakModel()
    r2n = LM.validate(new, _MODEL["lm"])
    r2n["cells_of_this_run"] = sum(1 for k in new if k not in start_keys)
    r2n["spread_with_stored"] = r2["spread"] if not r2n["values"] else \
        float((1.0 + max(r2["max"], r2n["max"])) / (1.0 + min(r2["min"], r2n["min"])))
    r2n["spread_max"] = SPREAD_MAX
    r2n["pass"] = bool(r2n["spread_with_stored"] <= SPREAD_MAX)
    out["gate"]["R2p_new_records"] = r2n
    if (sd / "decision.json").exists():
        dec_f = json.loads((sd / "decision.json").read_text())
        g_f = dec_f["gate"]
        r5 = {k: bool(g_f[k]["pass"]) for k in ("R1f", "R2f", "R3f", "R4f", "R5f")}
        r5["selection_status"] = g_f["selection_status"]
        r5["pass"] = bool(all(r5[k] for k in ("R1f", "R2f", "R3f", "R4f", "R5f")) and r5["selection_status"] == "decided")
        out["gate"]["R5p"] = r5
        r9 = check_r9p(sd, st)
        out["gate"]["R9p"] = r9
        out["R11p_pair"] = write_s5a_pairs(sd, start_keys)
        sel, gmap = load_sel(sd, smoke)
        pb = R.part_b(sd)
        sl = dict(slots(sd, sel, gmap, form), form=form)
        ss = slot_summary(sl)
        cases = array_cases(sd)
        labels = {}
        for k, v in pb["by_scenario_target"].items():
            m1, m2 = R._med(v["r_cell"]), R._med(v["r_cell_cells"])
            c_ = v["groups_without_advantage"]
            n_ch = sum(n for s_, n in cases.get(k, {}).items() if s_.startswith("chosen"))
            labels[f"Q1p|{form}|{k}"] = (
                f"{v['class']}: ADVANTAGE_GROUPS_{v['advantage_groups']}/{v['groups']} (undetermined "
                f"{c_.get('undetermined', 0)}), ARRAY_CASES_WITH_CO_DESIGN_{n_ch}/{sum(cases.get(k, {}).values())}, "
                f"pairs {v['distinct_pairs']}, median r_cell "
                + (f"{m1:.3f} (distinct cell pairs {m2:.3f})" if m1 is not None else "none"))
        for k, v in ss.items():
            a, b = v["against_smallest_baseline"], v["same_node"]
            labels[f"Q2p|{form}|{k}"] = (f"SMALLEST_BASELINE_{a['le_r_max']}/{a['groups']}; "
                                         f"SAME_NODE_{b['le_r_max']}/{b['groups']}")
        gate = bool(out["gate"]["R1p"]["pass"] and r2["pass"] and r2n["pass"] and out["gate"]["R3p"]["pass"]
                    and out["gate"]["R4p"]["pass"] and r5["pass"] and r6["pass"] and r9["pass"]
                    and st["status"] == "confirmed" and not smoke)
        out["gate"]["pass"] = gate
        out.update({"labels": labels if gate else {}, "labels_if_gate_passed": labels,
                    "part_b": {"s5p": pb, "s5i_final": pb_i}, "array_cases": {"s5p": cases,
                                                                              "s5i_final": array_cases(S5I_RUN / "sel")},
                    "pair_changes": pair_changes(pb, pb_i, sel), "paired_change": paired(pb, pb_i),
                    "slots": sl, "slot_summary": ss,
                    "pool_clipping": R.pool_clipping(run)})
    else:
        out["gate"]["pass"] = False
    out["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "decision_s5p.json", out, indent=1)
    print(json.dumps({"gate": {k: (v.get("pass") if isinstance(v, dict) else v) for k, v in out["gate"].items()},
                      "labels": out["labels_if_gate_passed"]}, indent=1))
    return 0


def phase_screen_check(args) -> int:
    """R10p: the co-design rows that the screen dropped with the model ratio nearest above its limit get a layout and
    a post-layout record (in <run>/screen_check, apart from the records of the selection); each must fail the leakage
    condition on its record."""
    run = ROOT / args.run
    R.use_space_run(run)
    meta = conditions_on(run)
    form = meta["form"]
    sd, smoke = I.sel_dir(run), I.is_smoke(run)
    log = Q.make_logger(run / "run.log")
    plan = CFG["screen_check"]
    n_max, hi = int(plan["cells_smoke" if smoke else "cells"]), float(plan["ratio_max"])
    out_dir = run / "screen_check"
    sub = out_dir / "s5a"
    sub.mkdir(parents=True, exist_ok=True)
    if not (sub / "config_used.json").exists():
        write_json(sub / "config_used.json", E.ACFG)
    sel, gmap = load_sel(sd, smoke)
    kidx = {ks: i for i, ks in enumerate(sel.sp.keys)}
    fp = np.asarray(sel.sp.area, float)
    lay_sel, delay_sel = F.Layouts(sd), F.Delay(sd)
    cand: dict = {}
    for x in json.loads((sd / "selections.json").read_text())["selections"]:
        for un, u in x["U"].items():
            if not is_rec(u) or delay_sel.get(u["ks"]) is None or delay_sel.failed(u["ks"]):
                continue
            iu = kidx[u["ks"]]
            wu = model_w(sel.sp.key_t[iu])
            for n in F.CFG["nodes"]:
                for i in search_rows(sel, x["scenario"], gmap[x["group"]], n):
                    if fp[i] >= fp[iu]:
                        break
                    r = float(LM.ratio(model_w(sel.sp.key_t[i]), wu, form))
                    if PRE < r <= hi:
                        k = (sel.sp.keys[i], u["ks"])
                        cand[k] = min(r, cand.get(k, r))
    save_weights()
    lay, delay = F.Layouts(out_dir), F.Delay(out_dir)
    rows, done = [], set()
    for (m_ks, u_ks), r in sorted(cand.items(), key=lambda kv: (kv[1], kv[0])):
        if len(done) >= n_max:
            break
        if m_ks in done or any(x["M"] == m_ks for x in rows):
            continue
        row = {"M": m_ks, "U": u_ks, "model_ratio": r}
        rec, src = delay_sel.get(m_ks), "records of the selection"
        if rec is None:
            rec, src = delay.get(m_ks), "screen_check"
        if rec is None:
            if m_ks in lay_sel.failed or m_ks in lay.failed:
                rows.append(dict(row, status="unbuildable"))
                continue
            if lay_sel.has(m_ks):
                entry = lay_sel.idx[m_ks]
            elif lay.has(m_ks) or lay.make(m_ks, log):
                entry = lay.idx[m_ks]
            else:
                rows.append(dict(row, status="unbuildable"))
                continue
            t1 = time.time()
            try:
                rec = dict(E.evaluate_cell(m_ks, entry, sub, log), source="S5p screen check")
            except RuntimeError as e_:
                rec = {"source": "S5p screen check", "cell": entry["name"], "failed": str(e_)[-1500:], "metrics": {}}
            delay.add(m_ks, rec)
            log(f"R10p: record of {rec['cell']} {m_ks} ({time.time() - t1:.0f} s)")
        if rec.get("failed"):
            rows.append(dict(row, status="not_evaluable"))
            continue
        wm, wu = LM.record_weights(rec), LM.record_weights(delay_sel.get(u_ks))
        rr = float(LM.ratio(wm, wu, form))
        rows.append(dict(row, status="evaluated", record_from=src, record_ratio=rr, fails_on_record=bool(rr > LIMIT),
                         model_over_record=r / rr))
        done.add(m_ks)
    ev = [x for x in rows if x["status"] == "evaluated"]
    out = {"form": form, "limit": LIMIT, "prefilter": PRE, "ratio_max": hi, "cells_planned": n_max,
           "screened_pairs_in_range": len(cand), "screened_cells_in_range": len({k[0] for k in cand}),
           "rows": rows, "evaluated": len(ev),
           "not_evaluated": count(x["status"] for x in rows if x["status"] != "evaluated"),
           "pass": bool(all(x["fails_on_record"] for x in ev)),
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "r10p.json", out, indent=1)
    log(f"R10p: {len(ev)} cells evaluated, {sum(x['fails_on_record'] for x in ev)} fail on their records, "
        f"pass {out['pass']}")
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=1))
    return 0 if out["pass"] else 1


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--form", required=True, choices=["each", "life"])
    a.add_argument("--smoke", action="store_true")
    a.add_argument("--pools-from", nargs="*", default=[])
    a.add_argument("--records-from")
    b = sub.add_parser("advance")
    b.add_argument("--run", required=True)
    b.add_argument("--budget-min", type=float, default=0.0)
    c = sub.add_parser("decide")
    c.add_argument("--run", required=True)
    d = sub.add_parser("screen-check")
    d.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "advance": phase_advance, "decide": phase_decide,
            "screen-check": phase_screen_check}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
