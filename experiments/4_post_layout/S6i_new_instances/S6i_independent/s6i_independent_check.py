#!/usr/bin/env python3
"""S6i check R2i: independent check of the final cells of S6d on 2000 new mismatch instances.

Written from experiments/S6i_protocol.md, experiments/S6i_config.json, the protocols of S5i, S6b and S6d, the pool plan of
E4 (experiments/E4_config.json, entry `pools`) and the stored records, without reading S6i_new_instances.py,
S6_replica_rule.py or S6_final_cells.py. Used from earlier checks: the reader of the selections, the pool evaluation with
the replica voltage V* and the inverter sizes of experiments/S6h_independent/s6h_independent_check.py, and what that file
takes from the checks of S6b and S6d. Project code: the ngspice batch run of src/pcm_acam/spice_iv.py and the pool
containers of src/pcm_acam/row_model.py.

    OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 experiments/S6i_independent/s6i_independent_check.py \
        --run results/S6i_<stamp>[_smoke] [--out FILE] [--pools N] [--instances N] [--no-sim]

--pools N: pools whose devices are simulated again (default 6, a seeded choice over corners, temperatures and inverters;
all in a smoke run). --instances N: seeded instances per pool beside the nominal one (default 4). --no-sim: test aid, the
result is not R2i. --pool-seed N: test aid, base seed of the draws in place of that of the plan.

Parts:
  plan        a use is a cell with an error column and a limit in a pair of a selection; its case is the sign-off condition
              with the largest budget at one year over all scenarios and selections. Every entry of the plan, the pools
              that the cases need, the uses and cells of every selection.
  draws       own draws: numpy default_rng([base seed, 5]), ten blocks of 2000 x 4 standard normals in the order of the E4
              plan. In every new pool the switching points of both branches and the divider currents follow the new draws of
              their own devices instance by instance (share of the variance that a quadratic form of these draws explains)
              and not those of the E4 seed (linear form). Nominal device as in the pool of the sign-off, no instance in common with it.
              File hashes, nominal test R1q.
  devices     chosen pools: switching point of the pull-down, switching input of the inverter and divider current at six
              data-line voltages for seeded instances, with own netlists
  errors      own evaluation of every case on the old and on the new pools
  decision    every number, interval, gate entry and label of decision_s6i.json. Intervals: 2000 multinomial resamples of the
              instances, stream [seed, 0] for the new and [seed, 1] for the old ones, the same for every case

Reported without a comparison (`statistics`): sampling error of the old and the new estimate, the interval of their ratio,
the errors against the two-point model, the budget on both samples together, and how many cells would lie above their limit
on new instances if every error were that of the sign-off. All pools of a sample hold the same instances, so all cells
share its deviation: resamples are common to all cells.

Output: <run>/independent_check.json; exit code 0 if R2i passes. A run is a smoke run if its folder ends in _smoke.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("s6h_check_of_s6i", ROOT / "experiments/S6h_independent/s6h_independent_check.py")
H = importlib.util.module_from_spec(_spec)
sys.modules["s6h_check_of_s6i"] = H
_spec.loader.exec_module(H)
B, Malformed = H.B, H.Malformed

CONFIG = "experiments/S6i_config.json"
SEED = [20261224, 6, 9]
N_INST = 2000
TERMS = H.TERMS
TOL = {"value": 1e-9, "r1i_lsb": 1e-9, "nominal_v": 1e-9, "switching_v": 1e-4, "ln_current": 5e-4, "r1q_v": 1e-6}
EXPLAINED_MIN, EXPLAINED_OLD_MAX, RESIDUAL_MAX = 0.999, 0.03, 0.2       # share of the variance; residual in standard deviations
GATES = 6
OWN_RESAMPLES = 2000


# --------------------------------------------------------------------------------------------- plan
def use_key(c: dict) -> tuple:
    return c["ks"], c["col"], round(float(c["L"]), 9)


def show(k: tuple) -> str:
    return f"{k[0]} {k[1]} L {k[2]:g}"


def pool_of(ks: str, tag: str) -> str:
    return B.pool_name(B.parse_ks(ks), tag)


def check_plan(t, run: Path, plan: dict, cfg: dict, smoke: bool) -> dict:
    P = "plan"
    t.same(P, "config of the run", "config_used.json", B.read_json(run / "config_used.json"), cfg)
    info = B.read_json(run / "run_info_init.json")
    t.same(P, "experiment", "run_info_init.json", info.get("experiment"), "S6i")
    t.same(P, "hash of the plan file", CONFIG, info["sha256"].get(CONFIG), B.sha256(ROOT / CONFIG))
    e4 = B.read_json(ROOT / "experiments/E4_config.json")["pools"]
    t.same(P, "base seed differs from that of all earlier pools", CONFIG, cfg["seed"] == e4["base_seed"], False)
    t.same(P, "drift point", CONFIG, cfg["point"], "1y")
    for k in sorted(set(plan) ^ {"cases", "pools", "sources", "totals", "inputs"}):
        t.fail(P, "entry of the plan without a counterpart", k, k in plan)
    sources = list(plan["sources"])
    if not smoke:
        t.same(P, "the selections are main runs of S6d", "plan.json",
               [s for s in sources if not Path(s).name.startswith("S6d_") or s.endswith("_smoke")], [])
        there = {str(d.relative_to(ROOT)) for d in (ROOT / "results").glob("S6d_*") if (d / "decision_s6d.json").exists()
                 and not d.name.endswith("_smoke")}
        if there - set(sources):
            t.note(f"selections of S6d on the disk that this run does not cover: {', '.join(sorted(there - set(sources)))}")
    H.PAIRS["rule"] = info.get("pairs", "all")
    sels = [H.load_selection(t, P, s) for s in sources]
    at = {}
    for s in sels:
        for u in s["uses"]:
            at.setdefault(use_key(u["cond"]), []).append(u["cond"])
        st = plan["sources"][s["run"]]
        t.same(P, "entries of a selection", s["run"], sorted(st), ["cells", "used"])
        t.same(P, "cells of a selection", s["run"], sorted(st["cells"]), s["cells"])
        t.same(P, "columns of the cells of a selection", s["run"], sorted(map(list, st["used"])),
               sorted(map(list, {(u["ks"], u["cond"]["col"]) for u in s["uses"]})))
    best = {k: max(c["budget"] for c in v) for k, v in at.items()}
    top = {k: [c for c in v if c["budget"] >= best[k] - H.TIE] for k, v in at.items()}
    cases, order = {}, []
    for c in plan["cases"]:
        k = use_key(c)
        w = show(k)
        if k not in top:
            t.fail(P, "case of the plan is a use of a selection", w, k[0])
            continue
        t.same(P, "case listed once", w, k in cases, False)
        m = next((q for q in top[k] if q["scenario"] == c.get("scenario")), top[k][0])
        mine = {**{q: m[q] for q in ("ks", "col", "read", "pair", "scenario", "a", "L", "guard", "top", "e_model", *TERMS)},
                "enc_signoff": m["stored_enc"], "budget_signoff": m["budget"], "pools_signoff": m["pools"]}
        for g, f in (c.get("pools_signoff") or {}).items():      # the same pool lies in the folder of every round
            if g in m["pools"] and f != m["pools"][g] and (ROOT / f).exists() and B.sha256(ROOT / f) == B.sha256(ROOT / m["pools"][g]):
                m = {**m, "pools": {**m["pools"], g: f}}
                mine["pools_signoff"] = m["pools"]
                t.note("some pools of the sign-off are taken from an earlier round of the selection: the same bytes")
        B.compare_tree(t, P, w, c, mine)
        cases[k] = m
        order.append(k)
    if smoke:
        t.same(P, "number of cases of the smoke", "plan.json", len(plan["cases"]), cfg["smoke"]["cases"])
    else:
        t.same(P, "every use of the selections has a case", "plan.json", sorted(show(k) for k in set(top) - set(cases)), [])
    pools = {pool_of(c["ks"], g): {"hw": [B.parse_ks(c["ks"])[q] for q in ("k", "inv", "w", "l")], "tag": g}
             for c in cases.values() for g in c["pair"]}
    B.compare_tree(t, P, "pools", plan["pools"], pools)
    t.same(P, "totals", "plan.json", plan["totals"], {"cases": len(plan["cases"]), "pools": len(plan["pools"])})
    now = {f: B.sha256(ROOT / f) for f in plan["inputs"]}
    for f, h in plan["inputs"].items():
        t.same(P, "hash of an input", f, h, now[f])
    t.same(P, "inputs: decision, state and all sign-off rounds of every selection, and the old pools of the cases", "plan.json",
           sorted(plan["inputs"]), sorted({f for q in sels for f in q["records"]} | {f for c in cases.values() for f in c["pools"].values()}))
    for q in sels:
        t.same(P, "all final cells bind at one year", q["run"],
               sorted({show(use_key(u["cond"])) for u in q["uses"] if u["row"]["binding_point"] != "1y"}), [])
    return {"sels": sels, "cases": cases, "order": order, "pools": pools, "all": at,
            "changed": sorted(f for f, h in plan["inputs"].items() if h != now[f])}


def near_pairs(at: dict, cases: dict, share: float = 0.03) -> list:
    """Uses whose sign-off at another temperature pair (the other scenario) comes close to the largest budget: the new
    instances do not cover that pair."""
    out = []
    for k, m in cases.items():
        rest = {">".join(c["pair"]): c["budget"] for c in at[k] if c["pair"] != m["pair"]}
        out += [{"use": show(k), "pair": ">".join(m["pair"]), "budget": m["budget"], "other_pair": p, "other_budget": b}
                for p, b in rest.items() if b >= (1.0 - share) * m["budget"]]
    return out


# --------------------------------------------------------------------------------------------- draws
def own_draws(base: int, stream: int) -> dict:
    rng = np.random.default_rng([base, stream])
    return {k: rng.standard_normal((N_INST, 4)) for k in H.DRAW_ORDER}


def furthest(y: np.ndarray, x: np.ndarray, n: int = 2) -> list:
    """The n rows with the largest residual of the quadratic form."""
    m = x.shape[1]
    a = np.column_stack([np.ones(len(y)), *x.T] + [x[:, i] * x[:, j] for i in range(m) for j in range(i, m)])
    return [int(i) for i in np.argsort(-np.abs(y - a @ np.linalg.lstsq(a, y, rcond=None)[0]))[:n]]


def explained(y: np.ndarray, x: np.ndarray, quadratic: bool = True) -> tuple:
    """Share of the variance of y that a linear or quadratic form of the columns of x explains; largest residual over the
    standard deviation of y."""
    n, m = x.shape
    cols = [np.ones(n), *x.T] + [x[:, i] * x[:, j] for i in range(m) for j in range(i, m) if quadratic]
    a = np.column_stack(cols)
    res = y - a @ np.linalg.lstsq(a, y, rcond=None)[0]
    var = float(np.var(y))
    return 1.0 - float(np.mean(res ** 2)) / var, float(np.max(np.abs(res)) / math.sqrt(var))


def check_draws(t, run: Path, x: dict, cfg: dict, seed: int) -> None:
    P = "draws"
    e4 = B.read_json(ROOT / "experiments/E4_config.json")["pools"]
    new, old = own_draws(seed, e4["rng_stream"]), own_draws(e4["base_seed"], e4["rng_stream"])
    signoff = {pool_of(c["ks"], g): f for c in x["cases"].values() for g, f in c["pools"].items()}
    folder = {p.name for p in (run / "pools").glob("*") if p.suffix in (".npz", ".json")}
    t.same(P, "files of the pools", "pools", sorted(folder), sorted(f"{n}{s}" for n in x["pools"] for s in (".json", ".npz")))
    for name, q in x["pools"].items():
        f = run / "pools" / f"{name}.npz"
        if not f.exists() or not f.with_suffix(".json").exists():
            t.fail(P, "pool is missing", name)
            continue
        rec, p = B.read_json(f.with_suffix(".json")), B.load_pool(f)
        t.same(P, "record of the pool", name, [rec.get(k) for k in ("hw", "tag", "n")], [q["hw"], q["tag"], N_INST])
        t.same(P, "hash of the pool", name, rec.get("sha256"), B.sha256(f))
        ref = B.load_pool(ROOT / signoff[name])
        for y in B.TYPE_OF.values():
            w, a, b = f"{name} {y}", p[y], ref[y]
            t.same(P, "shape of the pool", w, [a.v_sp.shape[0], *a.dln.shape], [N_INST + 1, N_INST + 1, a.vg_c.size])
            t.same(P, "finite values", w, bool(np.isfinite(a.v_sp).all() and np.isfinite(a.dln).all()), True)
            t.num(P, "nominal switching point (V)", w, float(a.v_sp[0]), float(b.v_sp[0]), TOL["nominal_v"])
            t.num(P, "nominal switching point of the record (V)", w, rec["nominal"][y], float(a.v_sp[0]), TOL["nominal_v"])
            dev = abs(float(rec["nominal"][y]) - float(rec["nominal"][f"model_{y}"]))
            t.num(P, "R1q: deviation from the model (V)", w, rec["R1q"][y], dev, 1e-12)
            x["r1q"] &= t.same(P, "R1q", w, bool(rec["R1q"]["pass"]) and dev <= TOL["r1q_v"], True)
            same = a.nominal.ln_i.shape == b.nominal.ln_i.shape and np.array_equal(a.vg_c, b.vg_c)
            t.same(P, "grids as in the pool of the sign-off", w, bool(same), True)
            if same:
                t.num(P, "nominal divider curve (ln I)", w, float(np.max(np.abs(a.nominal.ln_i - b.nominal.ln_i))), 0.0, 1e-9)
            t.num(P, "largest deviation of the row of the nominal device", w, float(np.max(np.abs(a.dln[0]))), 0.0, 1e-6)
            t.same(P, "instances in common with the pool of the sign-off", w,
                   int((np.abs(a.v_sp[1:] - b.v_sp[1:]) < 1e-9).sum()), 0)
            sw = ("pd_lo",) if y == "L6T" else ("pd_hi", "un", "up")
            div = "div_lo" if y == "L6T" else "div_hi"
            dv = a.v_sp[1:] - a.v_sp[0]
            mid = int(np.argmin(np.abs(np.interp(a.vg_c, a.nominal.vg, a.nominal.ln_i) - math.log(12.5e-6 * 0.2))))
            for what, v, keys, more in (("switching point", dv, sw, []),
                                        ("divider current", a.dln[1:, mid].astype(float), (div,), [dv / np.std(dv)])):
                # the divider curve is taken at the switching point of the instance, which adds to its variance
                r, big = explained(v, np.column_stack([new[k] for k in keys] + more))
                t.same(P, f"{what} follows the new draws of its devices", w, bool(r >= EXPLAINED_MIN), True)
                if big > RESIDUAL_MAX:            # the smallest devices leave the quadratic form in the tails: simulate those
                    x["far"].setdefault(name, set()).update(
                        i + 1 for i in furthest(v, np.column_stack([new[k] for k in keys] + more)))
                r_old = explained(v, np.column_stack([old[k] for k in keys]), False)[0]
                t.same(P, f"{what} does not follow the draws of the E4 seed", w, bool(r_old <= EXPLAINED_OLD_MAX), True)
                lo = x["draw_fit"].setdefault(what, {"smallest explained share": 1.0, "largest residual (sd)": 0.0,
                                                     "largest share by the draws of the E4 seed": 0.0})
                for q, val, f in (("smallest explained share", r, min), ("largest residual (sd)", big, max),
                                  ("largest share by the draws of the E4 seed", r_old, max)):
                    lo[q] = f(lo[q], val)


# --------------------------------------------------------------------------------------------- devices
def choose_pools(pools: dict, n_pools, smoke: bool) -> list:
    names = sorted(pools)
    n = min(len(names), len(names) if smoke and n_pools is None else 6 if n_pools is None else n_pools)
    if n == len(names):
        return names
    m = {x: {("corner", B.parse_tag(q["tag"])[0]), ("temp", B.parse_tag(q["tag"])[1]), ("vdd", B.parse_tag(q["tag"])[2]),
             ("inv", q["hw"][1]), ("k", q["hw"][0]), ("l", q["hw"][3])} for x, q in pools.items()}
    rng, best = np.random.default_rng(SEED), (-1, None)
    for _ in range(4000):
        got = [names[i] for i in rng.choice(len(names), n, replace=False)]
        score = len(set().union(*(m[x] for x in got)))
        if score > best[0]:
            best = (score, sorted(got))
    return best[1]


def simulate_pool(t, run: Path, name: str, q: dict, insts: list, draws: dict) -> dict:
    """Own netlists of the six devices, each alone: pull-downs and inverter with the instance's draws, then the dividers at
    the switching points found."""
    P, p = "devices", B.load_pool(run / "pools" / f"{name}.npz")
    corner, temp, vdd = B.parse_tag(q["tag"])
    k, inv, w, l = q["hw"]
    iv, wp, lp = H.inverter(inv), 0.42 * math.sqrt(k), 0.15 * math.sqrt(k)
    head = [f'.include "{B.MODELS / f"sky130_subset_{corner}.lib.spice"}"', f".temp {temp:g}", B.SPICE_OPTIONS, "vg g 0 0"]

    def mm(z, i) -> str:
        return "" if i == 0 else " " + " ".join(f"mm_{x}={v:.12g}" for x, v in zip(B.PARAMS, draws[z][i - 1]))
    stop = max(1.8, vdd)
    net = ["* switching points", *head, f"vdd vdd 0 {vdd:.12g}"]
    for i in insts:
        for s in ("lo", "hi"):
            net += [f"v{s}{i} {s}{i} 0 {vdd:.12g}", f"x{s}{i} {s}{i} g 0 0 sky130_fd_pr__nfet_01v8_lvt w={wp:.9g} l={lp:.9g}{mm('pd_' + s, i)}"]
        net += [f"xn{i} z{i} g 0 0 sky130_fd_pr__nfet_01v8 w={iv['wn']:.9g} l={iv['ln']:.9g}{mm('un', i)}",
                f"xp{i} z{i} g vdd vdd sky130_fd_pr__pfet_01v8 w={iv['wp']:.9g} l={iv['lp']:.9g}{mm('up', i)}"]
    v = B.run_netlist("\n".join(net + [f".dc vg 0 {stop:.9g} 0.0005", ".end"]) + "\n")
    g, sw, worst = v["v(g)"], {}, {"switching_v": 0.0, "ln_current": 0.0}
    for i in insts:
        at = {s: B.first_crossing(g, np.log(np.maximum(-v[f"i(v{s}{i})"], 1e-18)), math.log(B.I_UNIT * wp / lp)) for s in ("lo", "hi")}
        use = g <= vdd
        sw[("L6T", i)], sw[("UINV", i)] = at["lo"], B.first_crossing(g[use], v[f"v(z{i})"][use], at["hi"])
    net = ["* dividers", *head]
    for (y, i), vs in sw.items():
        net += [f"v{y}{i} d{y}{i} 0 {vs:.12g}",
                f"x{y}{i} d{y}{i} g 0 0 sky130_fd_pr__nfet_01v8 w={w:.9g} l={l:.9g}{mm('div_lo' if y == 'L6T' else 'div_hi', i)}"]
    v = B.run_netlist("\n".join(net + [f".dc vg 0 {vdd:.9g} 0.005", ".end"]) + "\n")
    g = v["v(g)"]
    for (y, i), vs in sw.items():
        a, where = p[y], f"{name} {y} instance {i}"
        t.num(P, "switching point (V)", where, float(a.v_sp[i]), vs, TOL["switching_v"])
        worst["switching_v"] = max(worst["switching_v"], abs(float(a.v_sp[i]) - vs))
        nom = np.interp(a.vg_c, a.nominal.vg, a.nominal.ln_i)
        inside = np.flatnonzero((nom > math.log(1e-8)) & (a.vg_c <= vdd))
        for j in inside[np.linspace(0, inside.size - 1, GATES).astype(int)]:
            mine = float(np.interp(a.vg_c[j], g, np.log(np.maximum(-v[f"i(v{y.lower()}{i})"], 1e-30))))
            stored = float(nom[j] + a.dln[i, j])
            t.num(P, "divider current (ln I)", f"{where} {a.vg_c[j]:.3f} V", stored, mine, TOL["ln_current"])
            worst["ln_current"] = max(worst["ln_current"], abs(stored - mine))
    return {"pool": name, "instances": insts, **worst}


# --------------------------------------------------------------------------------------------- errors
def evaluate(c: dict, files: list, load, rule: str) -> dict:
    """Squared errors and usable flags of the instances 1 to n at the programmed levels, per branch."""
    pp, pr = (load(f) for f in files)
    n, out = pp["L6T"].v_sp.size - 1, {}
    for y in B.TYPE_OF.values():
        e, cl = H.pool_errors(pp[y], pr[y], pp["L6T"].nominal, pr["L6T"].nominal, c, rule, np.arange(1, n + 1))
        ok = (~cl & (np.abs(e) <= 15.0))[:, :c["top"] + 1]
        out[y] = (np.where(ok, e[:, :c["top"] + 1] ** 2, 0.0), ok.astype(float), int(cl[:, :c["top"] + 1].sum()))
    return out


def rms_of(v: dict, w=None) -> dict:
    """Error per branch; w: weights (resamples, instances)."""
    if w is None:
        return {y: float(math.sqrt(np.mean(s.sum(0) / o.sum(0)))) for y, (s, o, _) in v.items()}
    return {y: np.sqrt(((w @ s) / (w @ o)).mean(axis=1)) for y, (s, o, _) in v.items()}


def worst(e: dict):
    return np.maximum(*e.values())


def budget(e, c: dict):
    return np.sqrt((np.asarray(e) / c["guard"]) ** 2 + sum(c[q] ** 2 for q in TERMS)) / c["L"]


def check_errors(t, run: Path, x: dict) -> None:
    P, load = "errors", H.PoolCache(4)
    for k in x["order"]:
        c, w = x["cases"][k], show(k)
        old = evaluate(c, [ROOT / c["pools"][g] for g in c["pair"]], load, "replica")
        new = evaluate(c, [run / "pools" / f"{pool_of(c['ks'], g)}.npz" for g in c["pair"]], load, "replica")
        eo, en = rms_of(old), rms_of(new)
        for y in eo:
            so = eo[y]
            if H.rule_of(c["run"]) != "replica":
                so = rms_of(evaluate(c, [ROOT / c["pools"][g] for g in c["pair"]], load, "linear"))[y]
            t.num(P, "sign-off error from the old pools (LSB)", f"{w} {y}", c["stored_enc"][y], so, TOL["r1i_lsb"])
        x["values"][k] = {"old": old, "new": new, "e_old": eo, "e_new": en,
                          "dev": max(abs(eo[y] - c["stored_enc"][y]) for y in eo)}


# --------------------------------------------------------------------------------------------- intervals
def resamples(seed: int, reps: int) -> dict:
    """Weights of the resamples, the same for every case: stream [seed, 0] for the new instances, [seed, 1] for the old."""
    return {q: np.random.default_rng([seed, i]).multinomial(N_INST, [1.0 / N_INST] * N_INST, reps).astype(float)
            for i, q in enumerate(("new", "old"))}


# --------------------------------------------------------------------------------------------- decision
def ends(v: np.ndarray) -> list:
    return [float(q) for q in np.percentile(v, [2.5, 97.5])]


def check_decision(t, run: Path, x: dict, cfg: dict, smoke: bool) -> None:
    P = "decision"
    st = B.read_json(run / "decision_s6i.json")
    t.same(P, "sections", "decision_s6i.json", sorted(st), ["cases", "end_jst", "gate", "selections"])
    rows = {}
    for r in st["cases"]:
        k = use_key(r)
        t.same(P, "case listed once", show(k), k in rows, False)
        rows[k] = r
    t.same(P, "cases of the decision are those of the plan", "decision_s6i.json", sorted(map(show, rows)), sorted(map(show, x["order"])))
    w = resamples(int(cfg["bootstrap"]["seed"]), int(cfg["bootstrap"]["replicates"]))
    for k in x["order"]:
        c, v = x["cases"][k], x["values"][k]
        e_old, e_new, new = float(worst(c["stored_enc"])), float(worst(v["e_new"])), worst(rms_of(v["new"], w["new"]))
        m = {"ks": c["ks"], "col": c["col"], "scenario": c["scenario"], "pair": c["pair"], "L": c["L"], "budget_signoff": c["budget"],
             "e_model": c["e_model"], "e_signoff": e_old, "e_new": e_new, "ratio": e_new / e_old, "budget_new": float(budget(e_new, c)),
             "budget_new_ci95": ends(budget(new, c)),
             "ratio_ci95": ends(new / worst(rms_of(v["old"], w["old"])))}
        B.compare_tree(t, P, show(k), rows.get(k), m)
        x["plain"][k] = {"ratio": m["ratio"], "budget_new": m["budget_new"], "low": m["budget_new_ci95"][0]}
    dev = max((v["dev"] for v in x["values"].values()), default=math.inf)
    B.compare_tree(t, P, "gate", st["gate"], {
        "R1i": {"largest_dev_lsb": float(dev), "pass": bool(dev <= TOL["r1i_lsb"])},
        "R1q": {"pools": len(x["pools"]), "pass": bool(x["r1q"])}, "R3i": {"changed": x["changed"], "pass": not x["changed"]}})
    t.same(P, "the evaluation on the old pools gives the sign-off errors (R1i)", "gate", bool(dev <= TOL["r1i_lsb"]), True)
    selections(t, st, x, smoke)


def selections(t, st: dict, x: dict, smoke: bool) -> None:
    P, trees, fits = "decision", {}, None
    t.same(P, "selections", "decision_s6i.json", sorted(st["selections"]), sorted(s["run"] for s in x["sels"]))
    for s in x["sels"]:
        own = {use_key(u["cond"]) for u in s["uses"]}
        cols = {k[:2] for k in own}
        for lab, keys in (("its own uses", [k for k in x["order"] if k in own]),
                          ("all cases with its cells and columns", [k for k in x["order"] if k[:2] in cols])):
            for med in ("cases", "cells, the case with the largest budget"):
                for near in ("no use above", "a use within"):
                    trees[(s["run"], f"{lab}; median over the {med}; within the interval: {near}")] = tree_of(keys, x["plain"], med, near)
        got = {lab for (r, lab), v in trees.items() if r == s["run"] and H.equal(st["selections"].get(r), v)}
        fits = got if fits is None else fits & got
        if not smoke:
            t.same(P, "every cell of the selection has a case", s["run"], sorted(set(s["cells"]) - {k[0] for k in x["order"]}), [])
    x["reading"] = sorted(fits or [])
    first = "its own uses; median over the cases; within the interval: no use above"
    use = next((r for r in (first, *x["reading"]) if r in (fits or ())), first)
    for s in x["sels"]:
        B.compare_tree(t, P, s["run"], st["selections"].get(s["run"]), trees[(s["run"], use)])
    if fits and not any(r.startswith("its own") for r in fits):
        t.note("decision_s6i.json counts for a selection also the limits that only another selection uses")


def tree_of(keys: list, plain: dict, med: str, near: str) -> dict:
    """near: a cell above its limit counts as within the sampling error if none of its uses has its interval above the
    limit, or already if one use above the limit has an interval that reaches it."""
    cells = {}
    for k in keys:
        cells.setdefault(k[0], []).append(k)
    held = {ks for ks, v in cells.items() if all(plain[k]["budget_new"] <= 1.0 for k in v)}
    above = {ks for ks, v in cells.items() if any(plain[k]["low"] > 1.0 for k in v)}
    inside = {ks for ks, v in cells.items() if any(plain[k]["budget_new"] > 1.0 >= plain[k]["low"] for k in v)}
    pick = keys if med == "cases" else [max(v, key=lambda k: plain[k]["budget_new"]) for v in cells.values()]
    ratio = {f: [plain[k]["ratio"] for k in pick if k[0].startswith(f + "|")] for f in ("U", "M")}
    return {"cells": len(cells), "held": len(held), "above_by_ci": len(above),
            "within_sampling_error": len(inside - above if near == "no use above" else inside),
            "budget_max": max((plain[k]["budget_new"] for k in keys), default=None),
            "ratio": {f: float(np.median(v)) for f, v in ratio.items() if v}, "Q1i": f"HELD_{len(held)}/{len(cells)}_CELLS"}


# --------------------------------------------------------------------------------------------- statistics
def statistics(x: dict) -> dict:
    """Information only. The resamples of a sample are common to all cells, because its pools hold the same instances."""
    rng = np.random.default_rng(SEED + [3])
    w = {q: rng.multinomial(N_INST, [1.0 / N_INST] * N_INST, OWN_RESAMPLES).astype(float) for q in ("old", "new")}
    keys, rows, lnr, bud, est = x["order"], {}, {"old": [], "new": []}, [], []
    for k in keys:
        c, v = x["cases"][k], x["values"][k]
        point = {q: float(worst(v[f"e_{q}"])) for q in w}
        got = {q: worst(rms_of(v[q], w[q])) for q in w}
        for q in w:
            lnr[q].append(np.log(got[q] / point[q]))
        joint = float(worst({y: math.sqrt(0.5 * (v["e_old"][y] ** 2 + v["e_new"][y] ** 2)) for y in v["e_old"]}))
        lr = math.log(point["new"] / point["old"]) + lnr["new"][-1] - lnr["old"][-1]
        # budgets on new instances if the error were that of the sign-off: its value times the sampling deviation
        bud.append(budget(point["old"] * np.exp(lnr["new"][-1]), c))
        est.append([math.log(point["new"] / point["old"]), math.log(point["old"] / c["e_model"]), math.log(point["new"] / c["e_model"])])
        rows[show(k)] = {"pair": ">".join(c["pair"]), "e_old": point["old"], "e_new": point["new"], "e_model": c["e_model"],
                         "relative_standard_error_old": float(np.std(lnr["old"][-1])), "relative_standard_error_new": float(np.std(lnr["new"][-1])),
                         "ratio": point["new"] / point["old"], "ratio_interval_both_samples": np.exp(np.percentile(lr, [2.5, 97.5])).tolist(),
                         "budget_old": float(budget(point["old"], c)), "budget_new": float(budget(point["new"], c)),
                         "budget_both_samples": float(budget(joint, c)),
                         "clipped_old_new": [sum(q[2] for q in v[s].values()) for s in ("old", "new")]}
    lo, ln, est = np.array(lnr["old"]), np.array(lnr["new"]), np.array(est)
    out = {"cases": rows}
    for f in ("U", "M"):
        at = [i for i, k in enumerate(keys) if k[0].startswith(f + "|")]
        if not at:
            continue
        d = np.median(est[at, 0][:, None] + ln[at] - lo[at], axis=0)
        out[f"design {f}"] = {
            "uses": len(at), "median_new_over_old": float(np.exp(np.median(est[at, 0]))),
            "interval_common_resamples": np.exp(np.percentile(d, [2.5, 97.5])).tolist(),
            "median_old_over_model": float(np.exp(np.median(est[at, 1]))), "median_new_over_model": float(np.exp(np.median(est[at, 2]))),
            "median_correlation_between_uses": float(np.median(np.corrcoef(ln[at])[np.triu_indices(len(at), 1)])) if len(at) > 1 else None}
    cells = sorted({k[0] for k in keys})
    member = np.array([[k[0] == c for k in keys] for c in cells])
    above = (np.array(bud) > 1.0)
    count = np.array([(member @ above[:, b].astype(int) > 0).sum() for b in range(OWN_RESAMPLES)])
    both = {k[0] for k in keys if rows[show(k)]["budget_both_samples"] > 1.0}
    out["cells above the limit"] = {
        "cells": len(cells), "on_the_new_instances": len({k[0] for k in keys if rows[show(k)]["budget_new"] > 1.0}),
        "on_both_samples_together": len(both),
        "expected_if_every_error_were_that_of_the_sign_off": {"median": float(np.median(count)), "mean": float(count.mean()),
                                                             "95_percent": np.percentile(count, [2.5, 97.5]).tolist()}}
    return out


# --------------------------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description="S6i check R2i")
    ap.add_argument("--run", required=True, help="results/S6i_<stamp> or a copy of it")
    ap.add_argument("--out", default=None, help="output file (default <run>/independent_check.json)")
    ap.add_argument("--pools", type=int, default=None, help="simulated pools (default 6; all in a smoke run)")
    ap.add_argument("--instances", type=int, default=4, help="seeded instances per simulated pool beside the nominal one")
    ap.add_argument("--no-sim", action="store_true", help="leave out the device simulation (test aid; the result is not R2i)")
    ap.add_argument("--pool-seed", type=int, default=None, help="test aid: base seed of the draws in place of that of the plan")
    args = ap.parse_args()
    t0, run, t = time.time(), Path(args.run), B.Tally()
    aid = args.no_sim or args.pool_seed is not None
    out = Path(args.out) if args.out else run / f"independent_check{'_test' if aid else ''}.json"
    x = {"values": {}, "plain": {}, "draw_fit": {}, "far": {}, "sample": [], "reading": None, "r1q": True}
    cfg = B.read_json(ROOT / CONFIG)
    seed = cfg["seed"] if args.pool_seed is None else args.pool_seed

    def step(part: str, fn) -> bool:
        t.part(part)
        try:
            fn()
            return True
        except Exception as err:                                                       # noqa: BLE001
            text = str(err) if isinstance(err, Malformed) else f"{type(err).__name__}: {err}"
            t.fail(part, "part ended early", part, B.clean(text))
            return False

    def plan_part():
        x["plan"] = B.read_json(run / "plan.json")
        x["smoke"] = run.resolve().name.endswith("_smoke")
        x.update(check_plan(t, run, x["plan"], cfg, x["smoke"]))

    def sim_part():
        e4 = B.read_json(ROOT / "experiments/E4_config.json")["pools"]
        draws, rng = own_draws(seed, e4["rng_stream"]), np.random.default_rng(SEED + [1])
        todo = [(n, [0] + sorted(int(i) + 1 for i in rng.choice(N_INST, args.instances, replace=False)))
                for n in choose_pools(x["pools"], args.pools, x["smoke"])]
        for name, insts in todo + [(n, [0] + sorted(v)) for n, v in sorted(x["far"].items())]:
            t1 = time.time()
            x["sample"].append(simulate_pool(t, run, name, x["pools"][name], insts, draws))
            s = x["sample"][-1]
            print(f"  {name}: instances {insts[1:]}, largest deviation {s['switching_v']:.1e} V, {s['ln_current']:.1e} in ln I, "
                  f"{time.time() - t1:.0f} s", flush=True)

    stat = None
    if step("plan", plan_part) and x["cases"]:
        step("draws", lambda: check_draws(t, run, x, cfg, seed))
        if step("errors", lambda: check_errors(t, run, x)):
            step("decision", lambda: check_decision(t, run, x, cfg, x["smoke"]))
            try:
                stat = {**statistics(x), "uses with another pair within 3 % of the largest budget": near_pairs(x["all"], x["cases"])}
            except Exception as err:                                                   # noqa: BLE001
                t.note(f"statistics not made: {type(err).__name__}: {B.clean(str(err))}")
        if not args.no_sim:
            step("devices", sim_part)
    parts = ["plan", "draws", "errors", "decision"] + ([] if args.no_sim else ["devices"])
    good = all(k in t.parts and t.parts[k]["compared"] > 0 for k in parts) and t.differ() == 0
    result = {"check": "R2i", "pass": None if aid else good, "complete": not aid, "run": run.resolve().name, "smoke": x.get("smoke"),
              "values_compared": sum(p["compared"] for p in t.parts.values()), "values_differ": t.differ(), "parts": t.parts,
              "response_to_the_draws": x["draw_fit"], "simulated": x["sample"],
              "readings_that_hold": {"selections": x["reading"]}, "statistics": stat, "tolerances": TOL, "notes": t.notes,
              "settings": {"seed": SEED, "instances_per_pool": args.instances, "seed_of_the_draws": seed,
                           "own_resamples": OWN_RESAMPLES},
              "script_sha256": B.sha256(Path(__file__)), "seconds": round(time.time() - t0, 1)}
    if aid:
        result["pass_as_test"] = good
    out.write_text(json.dumps(result, indent=1, default=B.clean) + "\n", encoding="utf-8")
    for k, p in t.parts.items():
        print(f"{k}: {p['compared']} values, {p['differ']} differ")
        for m in p["first_mismatches"][:5]:
            print(f"    {m['what']} | {m['where']} | stored {m['stored']} | recomputed {m['recomputed']}")
    if stat:
        q = stat["cells above the limit"]
        e = q["expected_if_every_error_were_that_of_the_sign_off"]
        print(f"cells above the limit on the new instances: {q['on_the_new_instances']} of {q['cells']}; expected from sampling alone "
              f"{e['median']:.0f} ({e['95_percent'][0]:.0f} to {e['95_percent'][1]:.0f}); on both samples together {q['on_both_samples_together']}")
        for f in ("U", "M"):
            s = stat.get(f"design {f}")
            if s:
                a, b = s["interval_common_resamples"]
                print(f"median ratio of new to old error, {f}: {s['median_new_over_old']:.4f} ({a:.4f} to {b:.4f}, common resamples of both samples)")
    for q in t.notes:
        print(f"note: {q}")
    print(("PASS" if good else "FAIL") + (" (smoke run)" if x.get("smoke") else "") + (" (test aid: not R2i)" if aid else ""))
    return 0 if good else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as err:                                                           # noqa: BLE001
        print(f"the check could not be made: {type(err).__name__}: {B.clean(str(err))}")
        print("FAIL")
        sys.exit(1)
