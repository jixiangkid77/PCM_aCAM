"""S6h: S6b for the final cells of S6d (protocol: experiments/S6h_protocol.md).

The code of S6b runs unchanged, with the replica supply rule at the supply node (S6_replica_rule.py): the branch
supplies of the netlists and the pool evaluation put V*, a s(V*) = s(D), across the PCM for a nonlinear read.

    python experiments/S6h_postlayout_mc.py init --selection results/S6d_<baseline>_<form>_<stamp> [--selection ...] [--smoke]
    python experiments/S6h_postlayout_mc.py run --run results/S6h_<stamp> --budget-min 70  # repeat until complete
    python experiments/S6h_postlayout_mc.py decide --run results/S6h_<stamp>
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path
from typing import Dict

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S6_final_cells as FC  # noqa: E402
import S6_replica_rule as RULE  # noqa: E402
import S6b_postlayout_mc as B  # noqa: E402
import S5j_system as J  # noqa: E402
import S5r_row_leakage as R  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

RULE.install(J, R)
CFG = json.loads((ROOT / "experiments" / "S6h_config.json").read_text())
S6B = ROOT / CFG["s6b_run"]
FILES = ["experiments/S6h_config.json", "experiments/S6h_postlayout_mc.py", "experiments/S6_replica_rule.py",
         "experiments/S6_final_cells.py"] + list(B.FILES)
_Map, _case, _run = B.D5.Map, B.case_fn, B.run_netlist
_SHORT: list = []                                              # ends of the shortened transients of a case


class Map(_Map):
    """The input map and supplies of S5d; the branch supplies hold the replica voltage for the read law in force."""

    def __init__(self, ch: dict, node: str, d: float, a: float):
        super().__init__(ch, node, d, a if node == "dac_remap" else RULE.factor(d, node, a, RULE._READ[0]))


def run_netlist(text: str, timeout: int = 1800) -> dict:
    """ngspice; a match-line transient that stops converging is run again to half its end with the same time step. The
    decisions are read where the reference row crosses its threshold, at about a third of the full end."""
    try:
        return _run(text, timeout=timeout)
    except RuntimeError as err:
        tran = re.search(r"^\.tran (\S+) (\S+) 0 (\S+)$", text, re.M)
        if tran is None or "timestep too small" not in str(err).lower():
            raise
        end = 0.5 * float(tran[2])
        v = _run(text.replace(tran[0], f".tran {tran[1]} {end:.6g} 0 {tran[3]}"), timeout=timeout)
        if v["v(mlr)"][-1] >= B.ACFG["ml"]["v_ref_frac"] * v["v(mlr)"][0]:
            raise
        _SHORT.append(end)
        return v


def case_fn(a: dict) -> dict:
    """A case that fails is logged and the run goes on; it stays open for the next segment."""
    case = json.loads((Path(a["run"]) / "plan.json").read_text())["cases"][a["case"]]
    _SHORT.clear()
    try:
        with RULE.reading(None if case["read"] is None else tuple(case["read"])):
            r = _case(a)
    except RuntimeError as err:
        return {"name": f"FAILED {case['name']} ({str(err).strip().splitlines()[-1][:160]})", "elapsed_s": None}
    if _SHORT:
        out = Path(a["run"]) / "cases" / f"{case['name']}.json"
        write_json(out, json.loads(out.read_text()) | {"transients_to_half_end": list(_SHORT)}, indent=None)
    return r


B.D5.Map, B.case_fn, B.run_netlist = Map, case_fn, run_netlist


def phase_init(args) -> int:
    FC.PAIRS["rule"] = args.pairs
    smoke, best, sources = bool(args.smoke), {}, {}
    files: Dict[str, dict] = {}
    for rel in args.selection:
        sel = ROOT / rel
        pairs = FC.final_pairs(sel)
        last = FC.last_round(sel)
        for r_ in sorted(sel.glob("confirm_r*.json")):
            files.update(json.loads(r_.read_text()).get("pools", {}))
        rows = FC.conditions(sel, pairs)
        if any(r["binding_point"] != B.CFG["point"] for r in rows):
            raise SystemExit("a final cell that binds at another time than one year")
        for r in sorted(rows, key=lambda r: -r["budget_sys_over_L"]):
            k = (r["ks"], r["pair"])
            if k not in best or r["budget_sys_over_L"] > best[k]["budget_sys_over_L"]:
                best[k] = r
        sources[rel] = {"pairs": len(pairs), "cells": sorted({p[f] for p in pairs for f in ("U", "M")}), "round": last.get("round")}
    old = json.loads((S6B / "plan.json").read_text())
    stored_of = {(c["ks"], ">".join(c["pair"]), json.dumps(c["read"]), c["col"]): c["name"] for c in old["cases"]}
    lay, cells, cases, stored = FC.layout_index(CFG["layouts"] + [f"{s}/sel" for s in args.selection]), {}, [], []
    run = make_run_dir(ROOT / "results", "S6h", smoke)
    (run / "cases").mkdir()
    for (ks, pair), r in sorted(best.items()):
        name = stored_of.get((ks, pair, json.dumps(r["read"]), r["col"]))
        f = B.A.key_fields(ks)
        if name is not None and (f["node"] == "dac_remap" or r["read"] is None):
            stored.append({"ks": ks, "pair": pair, "case": name})
            continue
        if smoke and len(cases) >= CFG["smoke"]["cases"]:
            continue
        if ks not in cells:
            nm = f"h{len(cells):03d}"
            cells[ks] = FC.extract(ks, lay[ks], nm, run / "pex") | {"final_pairs": sum(ks in s["cells"] for s in sources.values())}
        pt = r["points"][B.CFG["point"]]
        tp, tr = FC.split_pair(pair)
        hw = B.N.hw_name(B.Q.parse_ks(ks)[3:])
        cases.append({"name": f"{cells[ks]['name']}_{tp}_{tr}", "ks": ks, "pair": [tp, tr], "scenario": r["scenario"],
                      "pools": {tg: {"file": files[f"{hw}@{tg}"]["file"], "sha256": sha256_file(ROOT / files[f"{hw}@{tg}"]["file"])}
                                for tg in dict.fromkeys((tp, tr))},
                      "col": r["col"], "read": r["read"], "top": 14 if r["col"].startswith("e14") else 15, "a": pt["a"], "L": r["L"],
                      "guard": r["guard"], "stored_enc": pt["enc"], "e_model": pt["e_model"], "e_rep": pt["e_rep"],
                      "e_DL": pt["e_DL"], "e_SL": pt["e_SL"], "budget_pool_over_L": r["budget_sys_over_L"]})
    sm = CFG["smoke"]
    write_json(run / "plan.json", {
        "cells": cells, "cases": cases, "stored": stored, "sources": sources,
        "totals": {"cells": len(cells), "cases": len(cases), "stored": len(stored)},
        "instances": sm["instances"] if smoke else B.CFG["instances"],
        "transient_instances": sm["transient_instances"] if smoke else B.CFG["transient"]["instances"],
        "inputs": FC.input_hashes(args.selection) | {f"{CFG['s6b_run']}/decision.json": sha256_file(S6B / "decision.json")}}, indent=1)
    write_json(run / "config_used.json", {"S6h": CFG, "S6b": B.CFG}, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6h", "pairs": args.pairs, "smoke": smoke, "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT), {"cells": len(cells), "cases": len(cases), "stored": len(stored)})
    return 0


def phase_take_over(args) -> int:
    """Finished cases of earlier runs for the same cell, layout, read law, temperature pair, pools (SHA-256) and budget
    terms. Only the name of the case and the paths differ; both become those of this run."""
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())

    def content(c: dict, cells: dict) -> str:
        d = {k: v for k, v in c.items() if k not in ("name", "pools")}
        d["pools"] = {t: v["sha256"] for t, v in c["pools"].items()}
        d["layout"] = cells[c["ks"]]["sha256"]
        return json.dumps(d, sort_keys=True)
    done, taken = {}, {}
    for rel in args.source:
        old = json.loads((ROOT / rel / "plan.json").read_text())
        for c in old["cases"]:
            f = ROOT / rel / "cases" / f"{c['name']}.json"
            if f.exists() and old["instances"] == plan["instances"] and old["transient_instances"] == plan["transient_instances"]:
                done.setdefault(content(c, old["cells"]), (rel, f))
    for c in plan["cases"]:
        out, hit = run / "cases" / f"{c['name']}.json", done.get(content(c, plan["cells"]))
        if hit and not out.exists():
            write_json(out, json.loads(hit[1].read_text()) | {"case": c}, indent=None)
            taken[c["name"]] = {"from": hit[0], "case": hit[1].stem, "sha256": sha256_file(hit[1])}
    write_json(run / "cases_taken_over.json", taken, indent=1)
    print(len(taken), "of", len(plan["cases"]), "cases taken over")
    return 0


def phase_decide(args) -> int:
    """The decision of S6b on the new cases, then all final cells with the cases taken from S6b."""
    rc = B.phase_decide(args)
    run = ROOT / args.run
    plan, mine = json.loads((run / "plan.json").read_text()), json.loads((run / "decision.json").read_text())
    old = {c["name"]: c for c in json.loads((S6B / "decision.json").read_text())["cases"]}
    rows = mine["cases"] + [dict(old[s["case"]], taken_from=CFG["s6b_run"]) for s in plan["stored"]]
    out, labels, ok = {}, {}, bool(mine["gate"]["pass"]) and not run.name.endswith("_smoke")
    folder = lambda x: S6B if x.get("taken_from") else run
    for rel, s in plan["sources"].items():
        v = [x for x in rows if x["ks"] in s["cells"]]
        held = {k: bool([x for x in v if x["ks"] == k]) and all(x["budget"] == "held" for x in v if x["ks"] == k) for k in s["cells"]}
        agree: Dict[str, list] = {}
        for x in v:                                              # match-line decisions of the cases of this selection
            for d in json.loads((folder(x) / "cases" / f"{x['name']}.json").read_text())["decisions"]:
                for q in d["rows"]:
                    e = agree.setdefault(f"{q[2]:g}", [0, 0])
                    e[0], e[1] = e[0] + bool(q[5]), e[1] + 1
        labels[rel] = {"Q1h": f"EXTRACTED_AGREES_{sum(x['within'] for x in v)}/{len(v)}",
                       "Q2h": f"BUDGET_HELD_{sum(held.values())}/{len(held)}_CELLS",
                       **{f"Q3h|{d}": f"DECISION_AGREES_{a}/{n}" for d, (a, n) in agree.items()}}
        ok = ok and {x["ks"] for x in v} == set(s["cells"])
        out[rel] = {"cells": len(held), "cases": len(v), "exceeded": sorted(k for k, h in held.items() if not h),
                    "ratio": [min(x["ratio"] for x in v), max(x["ratio"] for x in v)],
                    "budget_extracted_over_L_max": max(x["budget_extracted_over_L"] for x in v),
                    "all_cells_covered": {x["ks"] for x in v} == set(s["cells"])}
    write_json(run / "decision_s6h.json", {"gate": {k: v["pass"] if isinstance(v, dict) else v for k, v in mine["gate"].items()},
                                           "labels": labels if ok else {}, "labels_if_gate_passed": labels, "selections": out, "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(json.dumps({"labels": labels, "selections": out}, indent=1))
    return rc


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
    q.add_argument("--workers", type=int, default=0)
    sub.add_parser("decide").add_argument("--run", required=True)
    q = sub.add_parser("take-over", help="use finished cases of earlier runs that are the same")
    q.add_argument("--run", required=True)
    q.add_argument("--source", action="append", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": B.phase_run, "decide": phase_decide, "take-over": phase_take_over}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
