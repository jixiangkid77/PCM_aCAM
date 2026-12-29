#!/usr/bin/env python3
"""S6h check R4h: independent check of the plan, the simulated bounds and the decisions of the Monte Carlo of the extracted
final cells of S6d.

Written from experiments/S6h_protocol.md, experiments/S6h_config.json, the protocols and plans of S6b and S6d, and the
stored records, without reading S6h_postlayout_mc.py, S6b_postlayout_mc.py, S6_replica_rule.py or S6_final_cells.py. Used
from earlier checks: the netlists of the extracted cells and the readers of the records of
experiments/S6b_independent/s6b_independent_check.py, and the replica voltage V* of
experiments/S6d_independent/own_law.py. The pool evaluation with the replica rule, the plan, the simulation of a case and
the decisions are written here.

    OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 experiments/S6h_independent/s6h_independent_check.py \
        --run results/S6h_<stamp>[_smoke] [--out FILE] [--cases N] [--instances N] [--levels 0,7,14] [--no-sim]

--cases N: cases simulated again (default 3, a seeded choice that covers both nodes, both designs, the read laws and the
temperature pairs; all in a smoke run). --instances N: seeded instances per case beside the nominal one (default 3).
--no-sim: test aid, the result is not R4h. --supply-rule linear: test aid for records made with the older rule D / a.

Parts:
  plan         pairs of every selection against its stored array choices; sign-off rows of the slots of the pairs in the
               round that the selection names; budgets of these rows from their terms; the case of a cell at a temperature
               pair is the condition with the largest budget at one year, over all selections of the plan. Every entry of
               the plan, every cell with its layout and extracted subcircuits. For the cases taken from S6b: allowed (input
               remap or linear read) and equal to the condition of S6b in cell, pair, read law, column, programmed levels,
               drift factor, limit, guard, budget terms, sign-off error and pool files; S6b itself passed its check.
  case files   complete, and with the condition of the plan
  pools        own evaluation with V* on the instances of the case and on all instances of the pools; the sign-off error of
               each selection with the supply rule of that selection
  supply rule  every case: the lower bounds of the nominal extracted cell against the nominal device curves under the rule
               of the protocol; at the supply node with a nonlinear read they must lie nearer to V* than to D / a
  simulation   chosen cases with own netlists: switching points, verify, read with V_SL = V_sw,nom(R) + V*
  decision     every number, flag and label of decision.json from the case files
  selections   every number and label of decision_s6h.json from the case files of this run and of S6b; the match-line
               decisions in the case files of S6b against its own labels

Readings of open points:
  - `e_pool_2000_lsb` and the budget with the extracted error use the pool error that the run computed again. The protocol
    of S6b names the stored one. Both agree within 1e-9 LSB when R3b passes; both readings are tested.
  - Intervals: 2000 resamples of the instances, numpy default_rng([seed of the plan, crc32(name of the case)]).multinomial.
    This use of the seed was found on the stored intervals of S6b, whose code the protocol runs unchanged.
  - A selection counts the cases of its own conditions (cell and temperature pair). The other reading, all cases of its
    cells, is tested too; it can charge a selection with a case of another one.
  - A cell without a case is not held. In a main run every condition of a selection must have a case.

Output: <run>/independent_check.json with the tallies per part; exit code 0 if R4h passes.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import re
import sys
import time
import zlib
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "S6d_independent"))
from typical_pairs import typical_ids  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]


def _load(name: str, path: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


sys.path.insert(0, str(ROOT / "src"))
B = _load("s6b_check_of_s6h", "S6b_independent/s6b_independent_check.py")
L = _load("own_law_of_s6h", "S6d_independent/own_law.py")

CONFIG, CONFIG_B = "experiments/S6h_config.json", "experiments/S6b_config.json"
CONFIG_D, CONFIG_E3B = "experiments/S6d_config.json", "experiments/E3b_config.json"
SEED = [20261224, 6, 8]
TIE = 1e-12
TERMS = ("e_rep", "e_DL", "e_SL")
TOL = {**B.TOL, "pool_lsb": 1e-9, "nominal_lsb": 0.005}
Malformed = B.Malformed


# --------------------------------------------------------------------------------------------- selections
def rule_of(run: str) -> str:
    """Supply rule of a selection for nonlinear reads at the supply node: V* since S6d, D / a before."""
    return "replica" if Path(run).name.startswith("S6d_") else "linear"


def guard_of(run: str, node: str) -> float:
    if Path(run).name.startswith("S6d_"):
        return float(B.read_json(ROOT / CONFIG_D)["guard"][node])
    return B.GUARD[node]


def v_read(key: dict, read, a: float, rule: str) -> float:
    """Nominal PCM voltage of the read."""
    if key["node"] == "dac_remap":
        return key["d"]
    return key["d"] / a if read is None or rule == "linear" else L.v_star(key["d"], a, read[0])


PAIRS = {"rule": "all"}


def load_selection(t, part: str, run: str) -> dict:
    """Pairs of the array choice, the sign-off rows behind them, and one record per use (role of a pair)."""
    folder = ROOT / run
    state = B.read_json(folder / "state.json")
    k = int(state["selected_round"])
    t.same(part, "status of the selection", run, state.get("status"), "confirmed")
    conf = B.read_json(folder / f"confirm_r{k}.json")
    pairs = B.read_json(folder / "decision_s5p.json")["part_b"]["s5p"]["pairs"]
    chosen = set()
    for g in B.read_json(folder / "sel" / "decision.json")["groups"]:
        for c in g.get("choices") or []:
            x = c["lut8"]
            if x.get("status") == "chosen":
                chosen.add((g["scenario"], g["group"], x["U_node"], x["M_node"], x["U"], x["M"]))
    mine = [tuple(p[q] for q in ("scenario", "group", "U_node", "M_node", "U", "M")) for p in pairs]
    t.same(part, "pairs of the selection are its distinct array choices", run, sorted(mine), sorted(chosen))
    if PAIRS["rule"] == "typical":                                         # one pair per scenario, target and baseline node
        kept = typical_ids(folder)
        pairs = [p for p, m in zip(pairs, mine) if m[:4] in kept]
        mine = [m for m in mine if m[:4] in kept]
    slots = {}
    for r in conf["rows"]:
        for s in r["slots"]:
            slots.setdefault((r["scenario"], s, r["ks"]), []).append(r)
    uses = []
    for scn, group, u, m, ku, km in mine:
        cols = []
        for role, ks, slot in (("U", ku, f"{group} U {u}"), ("M", km, f"{group} M {u}>{m}")):
            rows = slots.get((scn, slot, ks), [])
            if len(rows) != 1:
                raise Malformed(f"{len(rows)} sign-off rows of {run} for the slot {scn} {slot} of {ks}")
            uses.append({"role": role, "ks": ks, "row": rows[0], "run": run, "slot": f"{scn} {slot}"})
            cols.append(rows[0]["col"])
        t.same(part, "both cells of a pair have one error column", f"{run} {scn} {group}", cols[0], cols[1])
    seen = set()
    for x in uses:
        r = x["row"]
        x["cond"] = condition(r, conf, run)
        if id(r) in seen:
            continue
        seen.add(id(r))
        c, w = x["cond"], f"{run} {r['scenario']} {r['ks']} {r['pair']} {r['col']} L {r['L']:g}"
        pt = r["points"]["1y"]
        t.same(part, "read law of the sign-off row", w, r["read"], c["read"])
        t.num(part, "guard of the sign-off row", w, r["guard"], guard_of(run, c["key"]["node"]), 0.0)
        t.num(part, "drift factor of one year in the sign-off row", w, pt["a"], c["a"], TOL["value"])
        t.num(part, "budget over the limit of the sign-off row", w, pt["budget_sys_over_L"], c["budget"], TOL["value"])
        t.same(part, "the sign-off row does not exceed its limit", w, bool(r["exceeds"]), False)
        if r["binding_point"] != "1y":
            t.note(f"{w}: the sign-off binds at {r['binding_point']} ({r['budget_sys_over_L']:.4f} of the limit), the case "
                   f"covers one year ({c['budget']:.4f})")
    return {"run": run, "round": k, "pairs": pairs, "uses": uses, "cells": sorted({x["ks"] for x in uses}),
            "records": sorted(f"{run}/{f}" for f in ("decision_s5p.json", "state.json", *(q.name for q in folder.glob("confirm_r*.json"))))}


def condition(r: dict, conf: dict, run: str) -> dict:
    """A sign-off row as the condition of a case, at one year."""
    pt, key = r["points"]["1y"], B.parse_ks(r["ks"])
    pair = r["pair"].split(">")
    c = {"ks": r["ks"], "key": key, "pair": pair, "scenario": r["scenario"], "col": r["col"],
         "read": B.read_of_col(r["col"]), "top": B.top_of_col(r["col"]), "a": ((B.YEAR_S + B.T0_S) / B.T0_S) ** -B.NU,
         "L": r["L"], "guard": guard_of(run, key["node"]), "stored_enc": {x: pt["enc"][x] for x in B.TYPE_OF.values()},
         "e_model": pt["e_model"], **{q: pt[q] for q in TERMS},
         "pools": {g: conf["pools"][B.pool_name(key, g)]["file"] for g in pair}, "run": run}
    c["budget"] = B.budget(max(c["stored_enc"].values()), c)
    return c


# --------------------------------------------------------------------------------------------- plan
ENTRIES = ("name", "ks", "pair", "scenario", "pools", "col", "read", "top", "a", "L", "guard", "stored_enc", "e_model",
           *TERMS, "budget_pool_over_L")


def merge(sels: list) -> dict:
    """Case of every cell and temperature pair: the conditions with the largest budget (all of them if they tie)."""
    at = {}
    for s in sels:
        for x in s["uses"]:
            at.setdefault((x["ks"], ">".join(x["cond"]["pair"])), []).append(x["cond"])
    return {k: [c for c in v if c["budget"] >= max(q["budget"] for q in v) - TIE] for k, v in at.items()}


def pick(tied: list, stored: dict) -> dict:
    """Of conditions with the same largest budget, the one that the record names."""
    return next((c for c in tied if (c["scenario"], c["col"]) == (stored.get("scenario"), stored.get("col"))), tied[0])


def inverter(name: str) -> dict:
    """Sizes (um): INV_Sx<m>: both devices of INV_S with W and L times sqrt(m); INV_Sn<m>: the nMOS only."""
    base = B.read_json(ROOT / CONFIG_E3B)["circuit"]["inverters"]
    if name in base:
        return {q: float(base[name][q]) for q in ("wn", "ln", "wp", "lp")}
    m = re.fullmatch(r"INV_S([xn])(\d+)", name)
    if not m:
        raise Malformed(f"inverter {name!r}")
    f, s = math.sqrt(int(m.group(2))), base["INV_S"]
    return {"wn": s["wn"] * f, "ln": s["ln"] * f, "wp": s["wp"] * (f if m.group(1) == "x" else 1.0),
            "lp": s["lp"] * (f if m.group(1) == "x" else 1.0)}


def twin(ks: str, layouts: list, cache: dict, first: str, stored):
    """The stored layout with its record, if it is a clean layout of the same cell in a listed run and draws the same as
    the first one."""
    drawing = lambda f: [ln for ln in (ROOT / f).read_text(encoding="utf-8").splitlines() if not ln.startswith("timestamp ")]
    for run in layouts:
        for c in cache.setdefault(run, B.read_json(ROOT / run / "cells.json")["cells"]):
            f = f"{run}/cells/{c['name']}/{c['name']}.mag"
            if f == stored and B.parse_ks(c["cell"]) == B.parse_ks(ks) and c.get("clean") is True and drawing(f) == drawing(first):
                return f, c
    return None


def check_cell(t, run: Path, ks: str, c: dict, layouts: list, cache: dict, final: dict) -> None:
    P, key = "plan", B.parse_ks(ks)
    path, rec = B.layout_of(ks, layouts, cache)
    if rec is None:
        t.fail(P, "clean layout of the cell", ks, c.get("layout"))
        return
    if c.get("layout") != path:                                  # a second drawing of the cell, equal but for its time stamp
        other = twin(ks, layouts, cache, path, c.get("layout"))
        if other is not None:
            path, rec = other
            t.note(f"cell {ks}: the run uses {path}, equal to the first drawing in the list except for the time stamp")
    dev = rec["drawn"]["devices"]
    drawn = {r: {"w": dev[d]["w_drawn"] / 1000.0, "l": dev[d]["l_design"] / 1000.0, "fingers": dev[d]["fingers"]}
             for r, d in B.DRAWN_OF_ROLE.items()}
    iv, k = inverter(key["inv"]), key["k"]
    of_key = {"div_x": (key["w"], key["l"]), "div_y": (key["w"], key["l"]), "inv_n": (iv["wn"], iv["ln"]),
              "inv_p": (iv["wp"], iv["lp"]), "pd_lo": (0.42 * math.sqrt(k), 0.15 * math.sqrt(k))}
    of_key["pd_up"] = of_key["pd_lo"]
    mine = {"name": c["name"], "key": ks, "node": key["node"], "d": key["d"], "subname": f"cellmm_{c['name']}",
            "subname_plain": f"cell_{c['name']}", "layout": path, "sha256": B.sha256(ROOT / path),
            "w_um": rec["w_nm"] / 1000.0, "h_um": rec["h_nm"] / 1000.0, "area_um2": rec["area_um2"]}
    for q in sorted((set(c) | set(mine)) - {"sizes", "final_pairs"}):
        if q not in mine or q not in c:
            t.fail(P, "entry of a cell without a counterpart", f"{ks} {q}", c.get(q), mine.get(q))
        elif isinstance(mine[q], float):
            t.num(P, f"cell: {q}", ks, c[q], mine[q], TOL["value"])
        else:
            t.same(P, f"cell: {q}", ks, c[q], mine[q])
    t.reading("number of final pairs of a cell", final[ks])(t, P, ks, c.get("final_pairs"))
    t.same(P, "roles of the sizes", ks, sorted(c["sizes"]), sorted(drawn))
    for r, d in B.DRAWN_OF_ROLE.items():
        s, w = c["sizes"].get(r, {}), f"{ks} {r}"
        t.reading("width of a device (um)", {"drawn": drawn[r]["w"], "design": dev[d]["w_design"] / 1000.0})(t, P, w, s.get("w"))
        t.num(P, "length of a device (um)", w, s.get("l"), drawn[r]["l"], TOL["value"])
        t.same(P, "fingers", w, s.get("fingers"), drawn[r]["fingers"])
        # the grid of the layout is 5 nm per finger; the names round W and L to 0.1 nm
        t.num(P, "width of the drawn device against the name of the cell (um)", w, drawn[r]["w"], of_key[r][0],
              0.0025 * drawn[r]["fingers"] + 1e-4)
        t.num(P, "length of the drawn device against the name of the cell (um)", w, drawn[r]["l"], of_key[r][1], 0.0025 + 1e-4)
    t.same(P, "layout copy used by the extraction", ks, B.sha256(run / "pex" / c["name"] / Path(path).name), mine["sha256"])
    B.check_subcircuits(t, run, c, drawn)


def same_condition(t, where: str, a: dict, b: dict, pools_b: dict) -> list:
    """A condition of S6d against that of S6b whose simulation it takes over; returns the differing entries."""
    P, bad = "plan", []

    def test(what, fn, *args):
        if not fn(P, f"case taken from S6b: {what}", where, *args):
            bad.append(what)
    for q in ("ks", "pair", "col", "read", "top"):
        test(q, t.same, b[q], a[q])
    for q in ("a", "L", "guard", *TERMS):
        test(q, t.num, b[q], a[q], TOL["value"])
    for x in B.TYPE_OF.values():
        test(f"sign-off error {x}", t.num, b["stored_enc"][x], a["stored_enc"][x], TOL["value"])
    for g in a["pair"]:
        test("pool file", t.same, pools_b[g]["sha256"], B.sha256(ROOT / a["pools"][g]))
    return bad


def check_plan(t, run: Path, plan: dict, cfg: dict, cfg_b: dict, smoke: bool, rule: str) -> dict:
    P = "plan"
    t.same(P, "config of the run", "config_used.json", B.read_json(run / "config_used.json"), {"S6h": cfg, "S6b": cfg_b})
    info = B.read_json(run / "run_info_init.json")
    t.same(P, "experiment", "run_info_init.json", info.get("experiment"), "S6h")
    for f in (CONFIG, CONFIG_B):
        t.same(P, "hash of a plan file", f, info["sha256"].get(f), B.sha256(ROOT / f))
    known = {"cells", "cases", "stored", "sources", "totals", "instances", "transient_instances", "inputs"}
    for k in sorted(set(plan) ^ known):
        t.fail(P, "entry of the plan without a counterpart", k, k in plan, k in known)
    sources = list(plan["sources"])
    if not smoke:
        t.same(P, "the selections are main runs of S6d", "plan.json",
               [s for s in sources if not Path(s).name.startswith("S6d_") or s.endswith("_smoke")], [])
        there = {str(d.relative_to(ROOT)) for d in (ROOT / "results").glob("S6d_*") if (d / "decision_s6d.json").exists()
                 and not d.name.endswith("_smoke")}
        left = sorted(there - set(sources))
        if left:
            t.note(f"selections of S6d on the disk that this run does not cover: {', '.join(left)}")
    PAIRS["rule"] = info.get("pairs", "all")
    sels = [load_selection(t, P, s) for s in sources]
    for s in sels:
        st = plan["sources"][s["run"]]
        t.same(P, "number of pairs of a selection", s["run"], st.get("pairs"), len(s["pairs"]))
        t.same(P, "cells of a selection", s["run"], sorted(st.get("cells", [])), s["cells"])
        t.same(P, "round of a selection", s["run"], st.get("round"), s["round"])
        t.same(P, "entries of a selection", s["run"], sorted(st), ["cells", "pairs", "round"])
    cases = merge(sels)

    s6b = ROOT / cfg["s6b_run"]
    chk = B.read_json(s6b / "independent_check.json")
    t.same(P, "S6b passed its independent check", cfg["s6b_run"], [chk.get("pass"), chk.get("smoke")], [True, False])
    plan_b = B.read_json(s6b / "plan.json")
    of_b = {(c["ks"], ">".join(c["pair"])): c for c in plan_b["cases"]}
    want_stored, want_new, taken = {}, {}, {}
    for k, tied in cases.items():
        b = of_b.get(k)
        fits = [c for c in tied if b is not None and b["col"] == c["col"] and b["read"] == c["read"]]
        if fits and (fits[0]["key"]["node"] == "dac_remap" or fits[0]["read"] is None):
            want_stored[k] = fits
        else:
            want_new[k] = tied
    seen = set()
    for x in plan["stored"]:
        k = (x["ks"], x["pair"])
        t.same(P, "case taken from S6b is listed once", " ".join(k), k in seen, False)
        seen.add(k)
        if k not in want_stored:
            t.fail(P, "case may be taken from S6b (cell, pair, column; input remap or linear read)", " ".join(k), x["case"], False)
            continue
        t.same(P, "entries of a case taken from S6b", " ".join(k), sorted(x), ["case", "ks", "pair"])
        t.same(P, "case taken from S6b: name", " ".join(k), x["case"], of_b[k]["name"])
        c = want_stored[k][0]
        t.same_as_s6b.append({"case": x["case"], "differs in": same_condition(t, " ".join(k), c, of_b[k], of_b[k]["pools"])})
        taken[k] = {"name": x["case"], "cond": c, "of_b": of_b[k]}
    for k in sorted(set(want_stored) - seen):
        t.fail(P, "case that S6b holds is taken from there", " ".join(k), None, of_b[k]["name"])

    counts = {}
    for s in sels:
        for p in s["pairs"]:
            for q in ("U", "M"):
                counts.setdefault(p[q], {}).setdefault(s["run"], 0)
                counts[p[q]][s["run"]] += 1
    final = {ks: {"sum over the selections": sum(v.values()), "largest of the selections": max(v.values()),
                  "number of selections with the cell": len(v)}
             for ks, v in counts.items()}

    derived, have = {}, set()
    for c in plan["cases"]:
        k = (c.get("ks"), ">".join(c.get("pair") or []))
        w = f"case {c.get('name')}"
        if k not in cases:
            t.fail(P, "case of the plan is not a case of the sign-off", w, list(k))
            continue
        t.same(P, "case of the plan has to be simulated here", w, k in want_new, True)
        t.same(P, "case of the plan is listed once", w, k in have, False)
        have.add(k)
        m = pick(cases[k], c)
        cell = plan["cells"].get(k[0])
        if cell is None:
            t.fail(P, "cell of the case is in the plan", w, None, k[0])
            continue
        mine = {q: m[q] for q in ENTRIES if q in m}
        mine.update(name="_".join([cell["name"], *m["pair"]]), budget_pool_over_L=m["budget"],
                    pools={g: {"file": f, "sha256": B.sha256(ROOT / f)} for g, f in m["pools"].items()})
        B.compare_tree(t, P, w, c, mine)
        derived[mine["name"]] = {**mine, "rule": rule}
    if smoke:
        t.same(P, "number of cases of the smoke", "plan.json", len(plan["cases"]), cfg["smoke"]["cases"])
    else:
        for k in sorted(set(want_new) - have):
            t.fail(P, "case of the sign-off is in the plan", " ".join(k), None, "expected")
    t.same(P, "cells of the plan are those of its cases", "plan.json", sorted(plan["cells"]), sorted({k[0] for k in have}))
    names = [c["name"] for c in plan["cells"].values()]
    t.same(P, "names of the cells are distinct", "plan.json", len(set(names)), len(names))
    t.same(P, "instances", "plan.json", plan["instances"], cfg["smoke"]["instances"] if smoke else cfg_b["instances"])
    t.same(P, "transient instances", "plan.json", plan["transient_instances"],
           cfg["smoke"]["transient_instances"] if smoke else cfg_b["transient"]["instances"])
    t.same(P, "totals", "plan.json", plan["totals"], {"cells": len(plan["cells"]), "cases": len(plan["cases"]),
                                                      "stored": len(plan["stored"])})
    layouts = list(dict.fromkeys([*cfg["layouts"], *(f"{s}/sel" for s in sources if (ROOT / s / "sel/cells.json").exists())]))
    cache = {}
    for ks, c in plan["cells"].items():
        if ks in final:
            check_cell(t, run, ks, c, layouts, cache, final)
        else:
            t.fail(P, "cell of the plan is a final cell", ks, c.get("name"))
    for f, h in plan["inputs"].items():
        t.same(P, "hash of an input", f, h, B.sha256(ROOT / f))
    t.same(P, "inputs: decision, state and all sign-off rounds of every selection, and the decision of S6b", "plan.json",
           sorted(plan["inputs"]), sorted([f"{cfg['s6b_run']}/decision.json", *(f for q in sels for f in q["records"])]))
    return {"derived": derived, "sels": sels, "cases": cases, "new": want_new, "taken": taken, "plan_b": plan_b}


# --------------------------------------------------------------------------------------------- pools
def pool_errors(pp, pr, map_p, map_r, c: dict, rule: str, idx) -> tuple:
    """Errors (LSB) and clipping flags, (instances, 16): verify on the pool of P, read on that of R at the PCM voltage of
    the supply rule. idx: rows of the pools, 0 is the nominal device."""
    key, a, read = B.parse_ks(c["ks"]), c["a"], c["read"]
    d, k = key["d"], np.asarray(idx)
    v, m = v_read(key, read, a, rule), a if key["node"] == "dac_remap" else 1.0
    dp, dr = pp.v_sp[k] - pp.v_sp[0], pr.v_sp[k] - pr.v_sp[0]
    e, cl = np.empty((k.size, 16)), np.empty((k.size, 16), bool)
    for j in range(16):
        s_d = float(B.s_read(d, read, j))
        line = float(np.interp(math.log(float(B.g_level(j)) * d), map_p.ln_i, map_p.vg))
        with np.errstate(all="ignore"):
            chord = pp.i_at(k, np.full(k.size, line)) / B.s_read(d - dp, read, j) * s_d / d
            cl[:, j] = ~np.isfinite(chord) | (chord > B.G_MAX)
            amp = np.maximum(np.where(cl[:, j], B.G_MAX, chord), 0.0) * d / s_d
            at = pr.v_at(k, a * amp * B.s_read(v - dr, read, j))
        fin = np.isfinite(at)
        x = (map_r.i_at(np.where(fin, at, 0.0)) / (m * d) - B.G_LO) / (B.G_HI - B.G_LO)
        x = np.where(fin, x, np.where(at > 0, B.X_CAP, -B.X_CAP))
        e[:, j] = 15.0 * np.clip(x, -B.X_CAP, B.X_CAP) - j
    return e, cl


def enc_rms(e: np.ndarray, cl: np.ndarray, top: int, weights=None):
    """Rms over the levels 0 to top of the per-level rms over the usable instances; weights: (resamples, instances)."""
    ok = (~cl & (np.abs(e) <= 15.0))[:, :top + 1]
    x = np.where(ok, e[:, :top + 1] ** 2, 0.0)
    if weights is None:
        return float(math.sqrt(np.mean(x.sum(0) / ok.sum(0))))
    return np.sqrt(((weights @ x) / (weights @ ok.astype(float))).mean(axis=1))


class PoolCache:
    def __init__(self, keep: int = 4):
        self.keep, self.at = keep, {}

    def __call__(self, path) -> dict:
        k = str(path)
        if k not in self.at:
            while len(self.at) >= self.keep:
                self.at.pop(next(iter(self.at)))
            self.at[k] = B.load_pool(Path(path))
        return self.at[k]


def check_pools(t, recs: dict, conds: dict) -> None:
    P, load = "pools", PoolCache()
    for name, r in recs.items():
        c = r.c
        pp, pr = (load(ROOT / c["pools"][g]["file"]) for g in c["pair"])
        n = pp["L6T"].v_sp.size - 1
        t.same(P, "instances of the pools", name, n, 2000)
        t.num(P, "g_max of the pool evaluation (uS)", name, r.raw["pool"]["g_max_us"], B.G_MAX * 1e6, TOL["value"])
        lines = pp["L6T"].nominal, pr["L6T"].nominal
        origin = conds[name]["run"]
        for b in B.BRANCHES:
            y = B.TYPE_OF[b]
            e, cl = pool_errors(pp[y], pr[y], *lines, c, c["rule"], np.arange(n + 1))
            t.num(P, "error on all instances of the pools (LSB)", f"{name} {b}", r.pool_enc[y], enc_rms(e[1:], cl[1:], r.top),
                  TOL["pool_lsb"])
            so = (e, cl) if rule_of(origin) == c["rule"] else pool_errors(pp[y], pr[y], *lines, c, rule_of(origin), np.arange(n + 1))
            t.num(P, "sign-off error with the supply rule of its selection (LSB)", f"{name} {b}", c["stored_enc"][y],
                  enc_rms(so[0][1:], so[1][1:], r.top), TOL["pool_lsb"])
            for i in range(1, r.n + 1):
                for j in range(r.top + 1):
                    w = f"{name} {b} instance {i} level {j}"
                    t.same(P, "clipping flag of the pools", w, bool(r.pool_clip[b][i - 1, j]), bool(cl[i, j]))
                    if not cl[i, j]:
                        t.num(P, "error of an instance in the pools (LSB)", w, float(r.pool_e[b][i - 1, j]), float(e[i, j]),
                              TOL["pool_lsb"])
            if b == "lo":
                check_rule(t, name, r, c, pp, pr, e[0], cl[0])


def check_rule(t, name: str, r, c: dict, pp: dict, pr: dict, e0: np.ndarray, cl0: np.ndarray) -> None:
    """The supplies of the netlists: lower bounds of the nominal extracted cell against the nominal device curves."""
    P, use = "supply rule", ~cl0[:r.top + 1]
    ext = r.bound["lo"][0, :r.top + 1][use]
    near = float(np.max(np.abs(ext - e0[:r.top + 1][use])))
    t.num(P, "lower bounds of the nominal cell against the device curves (LSB)", name, near, 0.0, TOL["nominal_lsb"])
    key = B.parse_ks(c["ks"])
    row = {"case": name, "rule": c["rule"], "largest_deviation_lsb": near}
    if key["node"] == "supply" and c["read"] is not None:
        other = "linear" if c["rule"] == "replica" else "replica"
        eo, _ = pool_errors(pp["L6T"], pr["L6T"], pp["L6T"].nominal, pr["L6T"].nominal, c, other, np.array([0]))
        far = float(np.max(np.abs(ext - eo[0, :r.top + 1][use])))
        t.same(P, "the netlists follow the supply rule of the protocol", name, near < far, True)
        row["deviation_from_the_other_rule_lsb"] = far
    t.rule_rows.append(row)


# --------------------------------------------------------------------------------------------- simulation
def choose_cases(recs: dict, n_cases, smoke: bool) -> list:
    """All of a smoke run; otherwise the seeded choice, out of 4000, that covers most: nodes, designs, curvature
    exponents, V0, temperature pairs, supplies and corners, dividers sized apart from the pull-down, fingers."""
    names = sorted(recs)
    n = min(len(names), len(names) if smoke and n_cases is None else 3 if n_cases is None else n_cases)
    if n == len(names):
        return names

    def marks(c: dict) -> set:
        k, tags = B.parse_ks(c["ks"]), [B.parse_tag(g) for g in c["pair"]]
        own = k["family"] == "U" and abs(k["w"] - 0.42 * math.sqrt(k["k"])) > 0.01
        return {("node", k["node"], c["read"] is None), ("design", k["family"], own), ("beta", str(c["read"] and c["read"][1])),
                ("v0", str(c["read"] and c["read"][0])), ("temp", tags[0][1], tags[1][1]), ("corner", tags[0][0]),
                ("vdd", tags[0][2]), ("d", k["d"]), ("top", c["top"]), ("cell", c["ks"])}
    m = {x: marks(recs[x].c) for x in names}
    rng, best = np.random.default_rng(SEED), (-1, None)
    for _ in range(4000):
        got = [names[i] for i in rng.choice(len(names), n, replace=False)]
        nodes = {q[1] for x in got for q in m[x] if q[0] == "node"}
        score = len(set().union(*(m[x] for x in got))) + 10 * len(nodes)
        if score > best[0]:
            best = (score, sorted(got))
    return best[1]


def simulate_case(t, run: Path, plan: dict, r, insts: list, levels: list, draws: dict) -> dict:
    P, c, name = "simulation", r.c, r.c["name"]
    key, a, read = B.parse_ks(c["ks"]), c["a"], c["read"]
    d = key["d"]
    bench = B.Bench(run, plan["cells"][c["ks"]], c, insts, draws)
    sw = {}
    for p, tag in zip(("p", "r"), c["pair"]):
        sw[p] = bench.switching(tag)
        for i in insts:
            for q in ("vsw_lo", "vsw_up", "vy"):
                t.num(P, "switching point (V)", f"{name} {tag} instance {i} {q}", float(r.sw[p][q][i]), sw[p][i][q],
                      TOL["switching_v"])
        for q, x in (("vsw", "vsw_lo"), ("vsw_up", "vsw_up"), ("vy", "vy")):
            t.num(P, "characterization of the nominal cell (V)", f"{name} {tag} {q}", r.char[p][q], sw[p][0][x],
                  TOL["switching_v"])
    grid, cur = bench.nominal_map(c["pair"][0], sw["p"][0])
    line = {j: B.gate_at(grid, cur, float(B.g_level(j)) * d) for j in levels}
    amp = {}
    for (i, j, b), current in bench.verify(c["pair"][0], sw["p"], line).items():
        q, w = "vsw_lo" if b == "lo" else "vy", f"{name} {b} instance {i} level {j}"
        g = current / float(B.s_read(sw["p"][0][q] + d - sw["p"][i][q], read, j))
        chord, stored = g * float(B.s_read(d, read, j)) / d, float(r.amp[b][i, j])
        if abs(chord / B.G_MAX - 1.0) > TOL["amplitude_rel"]:
            t.same(P, "clipping flag of the verify", w, bool(r.clip[b][i, j]), bool(chord > B.G_MAX))
        if r.clip[b][i, j]:                          # stored at 25 uS or as verified; such bounds enter no statistics
            limit = B.G_MAX * d / float(B.s_read(d, read, j))
            g = limit if abs(stored / limit - 1.0) < abs(stored / g - 1.0) else g
        t.num(P, "PCM amplitude (relative)", w, stored, g, TOL["amplitude_rel"], relative=True)
        amp[(i, j, b)] = g
    got = bench.read(c["pair"][1], sw["r"], amp, a, v_read(key, read, a, c["rule"]), a if key["node"] == "dac_remap" else 1.0)
    for (i, j, b), e in got.items():
        t.num(P, "bound error at the read (LSB)", f"{name} {b} instance {i} level {j}", float(r.bound[b][i, j]), e, TOL["bound_lsb"])
    for (i, j, b), e in bench.read(c["pair"][0], sw["p"], {k: v for k, v in amp.items() if k[0] == 0}, 1.0, d, 1.0).items():
        t.num(P, "nominal bound at P without drift (LSB)", f"{name} {b} level {j}", float(r.nom_p[b][j]), e, TOL["bound_lsb"])
    dev = [abs(float(r.bound[b][i, j]) - e) for (i, j, b), e in got.items()
           if math.isfinite(e) and math.isfinite(r.bound[b][i, j])]
    return {"case": name, "ks": c["ks"], "instances": insts, "levels": levels, "bounds": len(got),
            "largest_deviation_lsb": max(dev) if dev else None}


# --------------------------------------------------------------------------------------------- decision
class Case(B.Case):
    """Case file whose budget starts from the pool error of the run (reading 'recomputed') or of the sign-off."""
    source = "recomputed"

    def base(self) -> dict:
        return self.pool_enc if self.source == "recomputed" else self.c["stored_enc"]

    def ratios(self, weights=None) -> tuple:
        e = {b: self.rms(b, "ext", weights) for b in B.BRANCHES}
        p = {b: self.rms(b, "pool", weights) for b in B.BRANCHES}
        with np.errstate(invalid="ignore", divide="ignore"):
            ratio = np.maximum(e["lo"], e["up"]) / np.maximum(p["lo"], p["up"])
            err = np.maximum(*[self.base()[B.TYPE_OF[b]] * e[b] / p[b] for b in B.BRANCHES])
        c = self.c
        return ratio, np.sqrt((err / c["guard"]) ** 2 + sum(c[q] ** 2 for q in TERMS)) / c["L"]


def branch_row(t, r: Case, b: str) -> dict:
    e, p = r.bound[b][1:, :r.top + 1][r.ok[b]], r.pool_e[b][:, :r.top + 1][r.ok[b]]
    x, y = r.clip[b][1:], r.pool_clip[b]
    cut = r.top + 1
    ext, pool, dif = float(r.rms(b, "ext")[0]), float(r.rms(b, "pool")[0]), e - p
    return {"e_extracted_lsb": ext, "e_pool_same_instances_lsb": pool, "e_pool_2000_lsb": r.base()[B.TYPE_OF[b]],
            "ratio": ext / pool, "difference_rms_lsb": float(math.sqrt(np.mean(dif ** 2))),
            "difference_mean_lsb": float(np.mean(dif)), "difference_largest_lsb": float(np.max(np.abs(dif))),
            "correlation": float(np.corrcoef(e, p)[0, 1]), "clipped_extracted": B.counts(t, x[:, :cut], x),
            "clipped_pool": B.counts(t, y[:, :cut], y), "clipping_differs": B.counts(t, (x != y)[:, :cut], x != y)}


def recompute(t, run: Path, plan: dict, recs: dict, cfg_b: dict, smoke: bool, stored: dict) -> tuple:
    """decision.json from the case files: (tree of values and tests, plain summary per case)."""
    crit, order = cfg_b["criteria"], [c["name"] for c in plan["cases"]]
    first = {c.get("name"): c for c in stored.get("cases", [])}
    fits = {q: 0 for q in ("recomputed", "sign-off")}
    for name, r in recs.items():
        for q in fits:
            r.source = q
            fits[q] += B.close((first.get(name) or {}).get("budget_extracted_over_L"), float(r.ratios()[1][0]))
    source = max(fits, key=fits.get)
    for r in recs.values():
        r.source = source
    t.base_reading = [q for q, n in fits.items() if n == len(recs)]
    reps, seed = int(cfg_b["bootstrap"]["replicates"]), int(cfg_b["bootstrap"]["seed"])

    def ends(name: str) -> list:
        """2.5 and 97.5 % points of the ratio and of the budget; the instances are resampled as in S6b."""
        r = recs[name]
        w = np.random.default_rng([seed, zlib.crc32(name.encode())]).multinomial(r.n, [1.0 / r.n] * r.n, reps)
        return [float(v) for v in B.interval_values(r, w.astype(float))]
    other = {str(c.get("budget")) for c in first.values() if c.get("budget") != "held"}
    out, plain, r1, r2, r3 = {}, {}, {}, {}, {}
    for name in order:
        r, c = recs[name], recs[name].c
        rows = {b: branch_row(t, r, b) for b in B.BRANCHES}
        ratio, bud = (float(v[0]) for v in r.ratios())
        ci = ends(name)
        old = max(c["stored_enc"].values())
        within = bool(abs(ratio - 1.0) <= crit["ratio_tol"])
        out[name] = {**{q: c[q] for q in ("name", "ks", "pair", "scenario", "col", "read", "L", "guard")},
                     "final_pairs": plan["cells"][c["ks"]]["final_pairs"], "branches": rows, "ratio": ratio,
                     "ratio_ci95": ci[:2], "within": within, "e_pool_lsb": old, "e_model_lsb": c["e_model"],
                     "budget_pool_over_L": B.budget(old, c), "budget_extracted_over_L": bud,
                     "budget_extracted_ci95": ci[2:], "budget": B.budget_word(bud, other)}
        plain[(c["ks"], ">".join(c["pair"]))] = {
            "name": name, "ratio": ratio, "within": within, "budget": bud, "branch": {b: rows[b]["ratio"] for b in rows},
            "decisions": tally_of(r)}
        sw = [abs(float(r.sw[p][q][0]) - r.char[p][k]) for p in ("p", "r")
              for k, q in (("vsw", "vsw_lo"), ("vsw_up", "vsw_up"), ("vy", "vy"))]
        r1[name] = {"case": name, "switching_v": max(sw), "nominal_at_p_lsb":
                    {lab: float(max(np.max(np.abs(r.nom_p[b][:z])) for b in B.BRANCHES))
                     for lab, z in (("levels 0 to 15", 16), ("encoded levels", r.top + 1))}}
        for b in B.BRANCHES:
            r2[f"{name} {b}"] = {"case": name, "branch": b, "found_share": B.found_share(r, b)}
        r3[name] = {"case": name, "max_dev_lsb": max(abs(r.pool_enc[y] - c["stored_enc"][y]) for y in B.TYPE_OF.values())}

    now = {**{f: h for f, h in plan["inputs"].items()}, **{c["layout"]: c["sha256"] for c in plan["cells"].values()},
           **{p["file"]: p["sha256"] for c in plan["cases"] for p in c["pools"].values()}}
    changed = sorted(f for f, h in now.items() if B.sha256(ROOT / f) != h)
    strict = {"R1b": all(x["switching_v"] <= crit["nominal_tol_v"] and max(x["nominal_at_p_lsb"].values())
                         <= crit["nominal_tol_lsb"] for x in r1.values()),
              "R2b": all(min(x["found_share"].values()) >= crit["share_found"] for x in r2.values())}
    loose = {"R1b": all(x["switching_v"] <= crit["nominal_tol_v"] and x["nominal_at_p_lsb"]["encoded levels"]
                        <= crit["nominal_tol_lsb"] for x in r1.values()),
             "R2b": all(max(x["found_share"].values()) >= crit["share_found"] for x in r2.values())}
    for x in r1.values():
        x["nominal_at_p_lsb"] = t.reading("nominal_at_p_lsb", x["nominal_at_p_lsb"])
    for x in r2.values():
        x["found_share"] = t.reading("found_share", x["found_share"])
    verdict = {}
    for k in strict:
        verdict[k] = strict[k]
        if strict[k] != loose[k]:                    # the level range that the protocol leaves open decides
            verdict[k] = (stored.get("gate") or {}).get(k, {}).get("pass")
            t.note(f"{k} depends on whether levels that are not programmed count; the stored verdict is kept")
    gate = {"R1b": {"rows": r1, "pass": verdict["R1b"]}, "R2b": {"rows": r2, "pass": verdict["R2b"]},
            "R3b": {"rows": r3, "pass": all(x["max_dev_lsb"] <= crit["pool_tol_lsb"] for x in r3.values())},
            "R5b": {"changed": changed, "pass": not changed}}
    gate["pass"] = all(gate[k]["pass"] for k in ("R1b", "R2b", "R3b", "R5b"))
    tally = B.check_transients(t, recs, cfg_b, plan["transient_instances"])
    held = {}
    for (ks, _), x in plain.items():
        held[ks] = held.get(ks, True) and x["budget"] <= 1.0
    labels = {"Q1b": f"EXTRACTED_AGREES_{sum(x['within'] for x in plain.values())}/{len(plain)}",
              "Q2b": f"BUDGET_HELD_{sum(held.values())}/{len(held)}_CELLS",
              **{f"Q3b|{d:g}": f"DECISION_AGREES_{k}/{n}" for d, (k, n) in tally.items()}}
    summary = {q: {f: float(getattr(np, f)([c[q] for c in out.values()])) for f in ("min", "median", "max")}
               for q in ("ratio", "budget_pool_over_L", "budget_extracted_over_L")} if out else {}
    return {"gate": gate, "labels": labels if gate["pass"] and not smoke else {}, "labels_if_gate_passed": labels,
            "cases": out, "summary": summary}, plain


def tally_of(r) -> dict:
    out = {}
    vdd = B.parse_tag(r.c["pair"][1])[2]
    for x in r.raw["decisions"]:
        for _, _, delta, side, v_ml, _ in x["rows"]:
            q = out.setdefault(f"{float(delta):g}", [0, 0])
            q[0] += int((B.number(v_ml) < vdd / 2.0) == (side == "out"))
            q[1] += 1
    return out


def check_decision(t, run: Path, plan: dict, recs: dict, cfg_b: dict, smoke: bool) -> tuple:
    P = "decision"
    B.check_flags(t, recs)
    stored = B.read_json(run / "decision.json")
    mine, plain = recompute(t, run, plan, recs, cfg_b, smoke, stored)
    st = {}
    for k in mine:
        t.same(P, "section of the decision is stored", k, k in stored, True)
        st[k] = stored.get(k)

    def by(rows, *keys) -> dict:
        out = {}
        for x in rows if isinstance(rows, list) else []:
            k = " ".join(str(x.get(q)) for q in keys)
            if k in out:
                t.fail(P, "row listed twice", k)
            out[k] = x
        return out
    st["cases"] = by(st["cases"], "name")
    st["gate"] = json.loads(json.dumps(st["gate"] or {}))
    for k, keys in (("R1b", ("case",)), ("R2b", ("case", "branch")), ("R3b", ("case",))):
        if isinstance(st["gate"].get(k), dict):
            st["gate"][k]["rows"] = by(st["gate"][k].get("rows"), *keys)
    for k in mine:
        B.compare_tree(t, P, k, st[k], mine[k])
    t.same(P, "sections of the decision", "decision.json", sorted(set(stored) - set(mine)), ["end_jst"])
    return mine["gate"], plain


# --------------------------------------------------------------------------------------------- decision per selection
def check_selections(t, run: Path, x: dict, plain: dict, gate: dict, cfg: dict, cfg_b: dict, smoke: bool) -> dict:
    """decision_s6h.json: the cases of this run and those taken from S6b, per selection."""
    P = "selections"
    st = B.read_json(run / "decision_s6h.json")
    t.same(P, "sections", "decision_s6h.json", sorted(st), ["end_jst", "gate", "labels", "labels_if_gate_passed", "selections"])
    t.same(P, "gate", "decision_s6h.json", st.get("gate"),
           {**{k: bool(gate[k]["pass"]) for k in ("R1b", "R2b", "R3b", "R5b")}, "pass": bool(gate["pass"])})
    rows, s6b = dict(plain), ROOT / cfg["s6b_run"]
    dec_b, whole = B.read_json(s6b / "decision.json"), {}
    at = {c["name"]: c for c in dec_b["cases"]}
    names = {q["name"]: k for k, q in x["taken"].items()}
    for c in x["plan_b"]["cases"]:                   # the numbers of S6b again from its case files
        r = Case(s6b, c, int(x["plan_b"]["instances"]))
        for d, (a, n) in tally_of(r).items():
            q = whole.setdefault(d, [0, 0])
            q[0], q[1] = q[0] + a, q[1] + n
        if c["name"] not in names:
            continue
        ratio, bud = (float(v[0]) for v in r.ratios())
        rows[names[c["name"]]] = {
            "name": c["name"], "ratio": ratio, "within": bool(abs(ratio - 1.0) <= cfg_b["criteria"]["ratio_tol"]), "budget": bud,
            "branch": {b: float(r.rms(b, "ext")[0] / r.rms(b, "pool")[0]) for b in B.BRANCHES}, "decisions": tally_of(r)}
        t.num(P, "ratio of a case taken from S6b", c["name"], at[c["name"]]["ratio"], ratio, TOL["value"])
        t.num(P, "budget of a case taken from S6b", c["name"], at[c["name"]]["budget_extracted_over_L"], bud, TOL["value"])
    for d, (a, n) in whole.items():                  # its case files are not among the hashed inputs, its decision is
        t.same(P, "match-line decisions of the case files of S6b against its label", d, dec_b["labels"].get(f"Q3b|{d}"),
               f"DECISION_AGREES_{a}/{n}")
    t.same(P, "selections", "decision_s6h.json", sorted(st["selections"]), sorted(s["run"] for s in x["sels"]))
    fits, report, trees, labels, every = None, {}, {}, {}, True
    for s in x["sels"]:
        own = {(u["ks"], ">".join(u["cond"]["pair"])) for u in s["uses"]}
        readings = {"cases of its own conditions": sorted(k for k in own if k in rows),
                    "all cases of its cells": sorted(k for k in rows if k[0] in s["cells"])}
        covered = set(s["cells"]) <= {k[0] for k in readings["cases of its own conditions"]}
        every = every and covered
        if not smoke:
            t.same(P, "every condition of the selection has a case", s["run"], sorted(" ".join(k) for k in own - set(rows)), [])
        for lab, keys in readings.items():
            r, seen = [rows[k]["ratio"] for k in keys], {k[0] for k in keys}
            not_held = sorted({k[0] for k in keys if not rows[k]["budget"] <= 1.0} | (set(s["cells"]) - seen))
            trees[(s["run"], lab)] = {
                "cells": len(s["cells"]), "cases": len(keys), "exceeded": not_held, "ratio": [min(r), max(r)] if r else None,
                "budget_extracted_over_L_max": max((rows[k]["budget"] for k in keys), default=None), "all_cells_covered": covered}
            total = {}
            for k in keys:
                for d, (a, n) in rows[k]["decisions"].items():
                    q = total.setdefault(d, [0, 0])
                    q[0], q[1] = q[0] + a, q[1] + n
            labels[(s["run"], lab)] = {
                "Q1h": f"EXTRACTED_AGREES_{sum(rows[k]['within'] for k in keys)}/{len(keys)}",
                "Q2h": f"BUDGET_HELD_{len(s['cells']) - len(not_held)}/{len(s['cells'])}_CELLS",
                **{f"Q3h|{d}": f"DECISION_AGREES_{a}/{n}" for d, (a, n) in total.items()}}
        got = {lab for lab in readings if equal(st["selections"].get(s["run"]), trees[(s["run"], lab)])
               and equal((st.get("labels_if_gate_passed") or {}).get(s["run"]), labels[(s["run"], lab)])}
        fits = got if fits is None else fits & got
        report[s["run"]] = own_view(s, rows, own)
    t.selection_reading = sorted(fits or [])
    use = "all cases of its cells" if t.selection_reading == ["all cases of its cells"] else "cases of its own conditions"
    for s in x["sels"]:
        B.compare_tree(t, P, s["run"], st["selections"].get(s["run"]), trees[(s["run"], use)])
    ready = {s["run"]: labels[(s["run"], use)] for s in x["sels"]}
    B.compare_tree(t, P, "labels_if_gate_passed", st.get("labels_if_gate_passed"), ready)
    B.compare_tree(t, P, "labels", st.get("labels"), ready if gate["pass"] and every and not smoke else {})
    if use == "all cases of its cells":
        t.note("decision_s6h.json counts for a selection all cases of its cells, also those of another selection")
    if not every:
        t.note("`exceeded` of decision_s6h.json also names the cells without a case; `selections` of the output here keeps them apart")
    return report


def equal(stored, mine) -> bool:
    q = B.Tally()
    B.compare_tree(q, "x", "", stored, mine)
    return q.differ() == 0


def own_view(s: dict, rows: dict, own: set) -> dict:
    """Information, not compared: cells above the limit and cells without a case apart; every condition of the selection
    (also the ones with a smaller budget at the same cell and pair) with the branch ratios of its case."""
    over, done = [], set()
    for u in s["uses"]:
        c = u["cond"]
        k = (c["ks"], ">".join(c["pair"]))
        i = (k, c["scenario"], c["col"], c["L"])
        if k not in rows or i in done:
            continue
        done.add(i)
        bud = B.budget(max(c["stored_enc"][B.TYPE_OF[b]] * rows[k]["branch"][b] for b in B.BRANCHES), c)
        if bud > 1.0:
            over.append({"ks": c["ks"], "pair": k[1], "scenario": c["scenario"], "col": c["col"], "L": c["L"],
                         "budget_pool_over_L": c["budget"], "budget_extracted_over_L": bud})
    return {"cells_above_the_limit": sorted({k[0] for k in own if k in rows and not rows[k]["budget"] <= 1.0}),
            "cells_without_a_case": sorted(set(s["cells"]) - {k[0] for k in own if k in rows}),
            "conditions_with_a_case": len(done), "conditions_above_the_limit_with_the_ratios_of_their_case": over}


# --------------------------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description="S6h check R4h")
    ap.add_argument("--run", required=True, help="results/S6h_<stamp> or a copy of it")
    ap.add_argument("--out", default=None, help="output file (default <run>/independent_check.json)")
    ap.add_argument("--cases", type=int, default=None, help="simulated cases (default 3; all in a smoke run)")
    ap.add_argument("--instances", type=int, default=3, help="seeded instances per simulated case beside the nominal one")
    ap.add_argument("--levels", default="0,7,14", help="simulated levels")
    ap.add_argument("--no-sim", action="store_true", help="leave out the simulation (test aid; the result is not R4h)")
    ap.add_argument("--supply-rule", choices=("replica", "linear"), default="replica", help="test aid")
    args = ap.parse_args()
    t0, run, t = time.time(), Path(args.run), B.Tally()
    aid = args.no_sim or args.supply_rule != "replica"
    out = Path(args.out) if args.out else run / f"independent_check{'_test' if aid else ''}.json"
    t.same_as_s6b, t.rule_rows, t.selection_reading, t.base_reading = [], [], None, None
    x = {"recs": {}, "smoke": None, "sample": [], "report": None}

    def step(part: str, fn) -> bool:
        t.part(part)
        try:
            fn()
            return True
        except Exception as err:                                                       # noqa: BLE001
            text = str(err) if isinstance(err, Malformed) else f"{type(err).__name__}: {err}"
            t.fail(part, "part ended early", part, B.clean(text))
            return False

    cfg, cfg_b = B.read_json(ROOT / CONFIG), B.read_json(ROOT / CONFIG_B)

    def plan_part():
        x["smoke"] = run.resolve().name.endswith("_smoke")
        t.same("plan", "a smoke run is named as one", "run_info_init.json", bool(B.read_json(run / "run_info_init.json")["smoke"]), x["smoke"])
        x["plan"] = B.read_json(run / "plan.json")
        x.update(check_plan(t, run, x["plan"], cfg, cfg_b, x["smoke"], args.supply_rule))

    def files_part():
        names = [c["name"] for c in x["plan"]["cases"]]
        have = {f.stem for f in (run / "cases").glob("*.json")}
        for name in sorted(have - set(names)):
            t.fail("case files", "case file without a case of the plan", name)
        if not names:
            t.fail("case files", "the plan has cases", "plan.json", 0, "at least one")
        for name in names:
            c = x["derived"].get(name)
            if name not in have or c is None:
                t.fail("case files", "case file is missing" if name not in have else "case has no counterpart in the sign-off", name)
                continue
            r = Case(run, c, int(x["plan"]["instances"]))
            B.compare_tree(t, "case files", f"{name} / case", r.raw["case"], {k: v for k, v in c.items() if k != "rule"})
            x["recs"][name] = r

    def pools_part():
        conds = {n: pick(x["cases"][(c["ks"], ">".join(c["pair"]))], c) for n, c in x["derived"].items()}
        check_pools(t, x["recs"], conds)

    def decision_part():
        if len(x["recs"]) != len(x["plan"]["cases"]):
            raise Malformed("not every case of the plan can be read")
        x["gate"], x["plain"] = check_decision(t, run, x["plan"], x["recs"], cfg_b, x["smoke"])

    def selections_part():
        if "plain" not in x:
            raise Malformed("needs the values of the cases")
        x["report"] = check_selections(t, run, x, x["plain"], x["gate"], cfg, cfg_b, x["smoke"])

    def sim_part():
        n = int(x["plan"]["instances"])
        e4 = B.read_json(ROOT / "experiments" / "E4_config.json")["pools"]
        rng = np.random.default_rng([e4["base_seed"], e4["rng_stream"]])
        draws = {k: rng.standard_normal((e4["n_instances"], 4))[:n] for k in DRAW_ORDER}
        levels = [int(v) for v in args.levels.split(",")]
        pick_ = np.random.default_rng(SEED + [1])
        for name in choose_cases(x["recs"], args.cases, x["smoke"]):
            insts = [0] + sorted(int(i) + 1 for i in pick_.choice(n, min(args.instances, n), replace=False))
            t1 = time.time()
            x["sample"].append(simulate_case(t, run, x["plan"], x["recs"][name], insts, levels, draws))
            print(f"  {name}: instances {insts[1:]}, largest deviation "
                  f"{B.clean(x['sample'][-1]['largest_deviation_lsb'])} LSB, {time.time() - t1:.0f} s", flush=True)

    parts = ["plan", "case files", "pools", "supply rule", "decision", "selections"] + ([] if args.no_sim else ["simulation"])
    if step("plan", plan_part) and step("case files", files_part):
        t.part("supply rule")
        step("pools", pools_part)
        step("decision", decision_part)
        step("selections", selections_part)
        if not args.no_sim:
            step("simulation", sim_part)
    good = all(k in t.parts and t.parts[k]["compared"] > 0 for k in parts) and t.differ() == 0
    result = {"check": "R4h", "pass": None if aid else good, "complete": not aid, "run": run.resolve().name, "smoke": x["smoke"],
              "values_compared": sum(p["compared"] for p in t.parts.values()), "values_differ": t.differ(), "parts": t.parts,
              "cases_taken_from_s6b": {"number": len(t.same_as_s6b), "not_identical": [q for q in t.same_as_s6b if q["differs in"]]},
              "supply_rule_of_the_netlists": t.rule_rows, "simulated": x["sample"], "selections": x["report"],
              "readings_that_hold": {**t.readings, "error behind the budget": t.base_reading, "cases of a selection": t.selection_reading},
              "tolerances": TOL, "notes": t.notes,
              "settings": {"seed": SEED, "levels": args.levels, "instances_per_case": args.instances, "supply_rule": args.supply_rule},
              "script_sha256": B.sha256(Path(__file__)), "seconds": round(time.time() - t0, 1)}
    if aid:
        result["pass_as_test"] = good
    out.write_text(json.dumps(result, indent=1, default=B.clean) + "\n", encoding="utf-8")
    for k, p in t.parts.items():
        print(f"{k}: {p['compared']} values, {p['differ']} differ")
        for m in p["first_mismatches"][:5]:
            print(f"    {m['what']} | {m['where']} | stored {m['stored']} | recomputed {m['recomputed']}")
    for q in t.notes:
        print(f"note: {q}")
    print(("PASS" if good else "FAIL") + (" (smoke run)" if x["smoke"] else "") + (" (test aid: not R4h)" if aid else ""))
    return 0 if good else 1


DRAW_ORDER = ("div_lo", "pd_lo", "b1n", "b1p", "b2n", "b2p", "div_hi", "un", "up", "pd_hi")      # E4 plan, stream of the pools


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as err:                                                           # noqa: BLE001
        print(f"the check could not be made: {type(err).__name__}: {B.clean(str(err))}")
        print("FAIL")
        sys.exit(1)
