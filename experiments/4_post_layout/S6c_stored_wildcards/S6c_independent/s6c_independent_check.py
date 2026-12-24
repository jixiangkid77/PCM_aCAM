"""S6c check R3c: independent check of the forest counts with the unused bounds held by the PCM of the cell, of the bound
of such a stored device in SPICE, and of every number, interval, reading and label of decision.json.

Written from experiments/S6c_protocol.md, experiments/S6c_config.json, the protocols of S6a and S5r and the stored
records (plan.json, jobs/*.json, decision.json). I did not open, import or print experiments/S6c_stored_wildcards.py or
experiments/S6a_segmented_rows.py, and nothing here imports them. From the independent checks of S6a and S5r (imported
unchanged) I use the forests, the units with their draws, the programming, PCM state and bounds of the constrained
devices, the weight of a matched analog bound (node solution, inverter, pull-down), the vote, the resampling and the
tally of compared values. The stored devices (draws, conductance, input-referred bound, violation, leakage), the clamped
inputs, the segment sums with them, the lower bounds, the netlists and every statistic of the decision are written here.
The definitions of the switching points and the device sizes for the netlists come from the plans E3b, E4, S4e and S4j
and from the text of the pool builder (build_pools of experiments/S4n_system_pvt.py, not called here), the mismatch draws
of the instances from pool_draws of E4.

    OMP_NUM_THREADS=1 python3 experiments/S6c_independent/s6c_independent_check.py --run results/S6c_<stamp>
        [--jobs N] [--units N] [--parts P[,P...]] [--out FILE]

--run: the run folder, relative to the workspace, or any other folder with a copy of a run. --jobs N: jobs evaluated from
the pools (default 10, a smoke run: all), a seeded choice: new cells first, then new pairs of condition and node.
--units N: units per dataset and job (default 1, digits always one more; a smoke run: all). --parts: only these parts, a
test aid; the result then goes to independent_check_partial.json and does not pass. Writes <run>/independent_check.json
(or FILE); the last line printed is PASS or FAIL, the exit code 0 or 1. One process; nothing else is written. A part that
cannot be evaluated counts as a difference. A run without all job files or without decision.json is checked as far as it
goes; it is not complete and does not pass.

Parts:
  plan        pairs, cells, jobs, units and totals from the S5r plan and the config; constants of the protocol; R0c
  inputs      SHA-256 of the input files, pools and instruments (R5c), and the files of every job against those of S6a
  job_files   every job file against the plan, R1c (bypass = S6a), R2c, and relations that its counts must obey
  counts      correct, changed and matched of every arm for the chosen jobs and units, from pools and instruments
  lower       largest weight of a stored lower bound at the input 0, for every job
  spice       input-referred bound of stored upper bounds, full branch in SPICE against my evaluation
  decision    every number, interval, reading, label and gate entry of decision.json from the job files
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
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


S6A = _load_module("s6a_independent_check", ROOT / "experiments" / "S6a_independent" / "s6a_independent_check.py")
S5R, S5J, N = S6A.S5R, S6A.S5J, S6A.N
E4 = S5R.E4
Part, relative = S6A.Part, S6A.relative

from pcm_acam.pcm_model import nu_mean_std, prog_sigma  # noqa: E402  (src is on the path through the checks above)
from pcm_acam.spice_iv import MM_KEYS, run_netlist  # noqa: E402

NOT_READ = ("S6c_stored_wildcards", "S6a_segmented_rows", "S5r_row_leakage")     # never opened or imported here
CONFIG = "experiments/S6c_config.json"
MODELS = ROOT / "third_party" / "sky130_fd_pr_subset_skew"
PARTS = ("plan", "inputs", "job_files", "counts", "lower", "spice", "decision")

# ---- constants of the protocol
CONDITIONS = S6A.CONDITIONS                                               # programming point > read point (S5r)
TIMES = ("t0", "1y")
SENSING = ("ideal", "m16")
RANGES = ("full", "clamped")
CASES = ("window", "set")
G_OPEN = (25.0, 27.5, 30.0, 32.5, 35.0, 40.0)
LOWER_OPEN = (0.1, 0.5, 1.0)
CLAMP = 14.5 / 15.0
SEGMENT = 16
G_TOP = 25.0                                                              # uS, state whose statistics are used above it
STREAM = 6300
DEVICE_SEEDS = 3
LIMIT_LOSS, MARGIN_PAIR = 0.25, 0.25
CASES_OF_PAIRS = [18, 9, 7]                                               # of the 52 cases, for the first three pairs
TOTALS = {"pairs": 5, "cells": 10, "jobs": 30}

# ---- choices of this check
SEED = 20261224
JOBS_MAIN, UNITS_MAIN = 10, 1
TOL = 1e-9
TOL_WEIGHT_REL = 1e-6
TOL_BOUND_LSB = 0.05                                                      # SPICE against my evaluation
X_COMPARED = 1.0 + 3.0 / 15.0                                             # up to 3 LSB above full scale
TOL_SWITCH_V = 0.2e-3
SPICE_RANDOM, SPICE_NEAR = 2, 2                                           # instances per time, case and G_open
SWEEP_STEPS = 600

NOTES = [
    "Draws of the stored upper bounds (the protocol only says 'a stream of its own'; the first convention that I tried "
    "gives every count): generator seeded with [base seed of the forests, dataset index, split, device seed, 6300]; the "
    "free upper bounds in the order row, then feature; instance numbers 1 to 2000, then one normal draw per bound for the "
    "programming noise, one for the drift exponent and one per bound and time of the five E4 times for the read noise, of "
    "which the time in question is used.",
    "Conductance of a stored upper bound: G_open times the state of a 25 uS device relative to 25 uS; the read noise is "
    "that of the drawn 25 uS device (its programmed value), not of its nominal value. At t0 there is programming noise "
    "only, so the cases window and set are the same.",
    "Read law of a stored upper bound: V0 at G_open itself (above 25 uS as well). With V0 at 25 uS single counts differ.",
    "A constraint x <= 1 (level 15) of the tree keeps its place: it is not a free bound, also where the encoding makes it "
    "digital.",
    "A stored upper bound more than 3 LSB inside weighs w0, the nominal pull-down at the gate voltage 0. The rule of S5r "
    "for analog bounds takes the pull-down of the instance there; with it single counts of the segments of 16 cells differ "
    "from the stored ones (far_stored_bounds_with_the_pull_down_of_their_instance gives how many, and by how much).",
    "Matched pairs of an arm: the rows that are read as a match under the sensing of the arm.",
    "Stored lower bounds: nominal conductance without PCM draws, over the instances 1 to 2000 at the input 0; at one year "
    "it has the uniform drift of the exponent 0.049 and the compensation follows it exactly. A lower bound is violated if "
    "the input 0 does not lie above it.",
    "added loss per unit: 100 (correct with the bypass - correct with the stored bounds) / n_test; pairs: M - U; "
    "rows_lost_share: 1 - matched pairs over those of the bypass, summed over the units of a dataset; clamp_gain_pp: "
    "accuracy of the bypass with this input range minus that with the full range.",
    "Resampling: the interval of the mean over the datasets uses the draws of S6a (one stream over the datasets in turn). "
    "For the interval of a single dataset the stream starts anew and draws for this dataset only. The protocol does not "
    "state this, and S6a has no such intervals. My first version took the draws of the dataset from the joint stream; the "
    "smoke run cannot tell the two apart (two splits), the complete main run did: 2343 interval ends of single datasets "
    "and the 12 readings and 8 numbers of readings that follow from them differed. I then took over the convention of the "
    "step. The joint stream is kept as a second reading (second_reading_joint_stream), which is reported and not compared "
    "with the decision.",
    "The place of the largest added loss is accepted if the stored place holds the largest value.",
    "Where no G_open is enough the protocol does not say what Q2c reads; any text that counts no pairs is accepted there.",
    "The hashes of the experiment files that I did not open are not checked.",
]


def g_text(g: float) -> str:
    return f"{g:g}"


def arms_of(sensing: str, rng: str) -> list:
    """Names of the arms of one sensing and input range: the bypass first, then case and G_open."""
    return [f"{sensing}|{rng}|bypass"] + [f"{sensing}|{rng}|{c}|{g_text(g)}" for c in CASES for g in G_OPEN]


ARMS = [a for s in SENSING for r in RANGES for a in arms_of(s, r)]


def guarded(part: Part, what: str, fn, default=None):
    """fn(); an exception is a difference of the part (first line of its text only)."""
    try:
        return fn()
    except Exception as exc:  # noqa: BLE001
        text = (str(exc).splitlines() or [""])[0][:200]
        part._count("evaluation", False, what, f"{type(exc).__name__}: {relative(text)}", None,
                    why="this part could not be evaluated")
        return default


# ================================================================================================ plan
def pairs_from_s5r(p: Part, cfg: dict, s5r_plan: dict) -> list:
    """The pairs of the config with the cells, read law and groups that the plan of S5r gives them (form each)."""
    by = {}
    for q in s5r_plan["sources"][cfg["source"]]:
        by.setdefault((q["U"], q["M"]), []).append(q)
    p.exact("pairs of the form each in the S5r plan", "cases, distinct pairs", [52, 20],
            [sum(map(len, by.values())), len(by)])
    out = []
    for i, want in enumerate(cfg["pairs"]):
        hits = by.get((want["U"], want["M"]), [])
        if not p.true("pairs of the config in the S5r plan", f"pair {i}", bool(hits)):
            continue
        first = hits[0]
        out.append({**{k: first[k] for k in ("scenario", "group", "U_node", "M_node", "U", "M", "col", "r_cell")},
                    "cells": {f: S5R.cell_name(first[f], first["col"]) for f in ("U", "M")},
                    "groups": [f"{q['scenario']}|{q['group']}" for q in hits], "read": first["read"]})
    p.exact("choice of the pairs", "cases of the first three pairs", CASES_OF_PAIRS, [len(q["groups"]) for q in out[:3]])
    p.exact("choice of the pairs", "most frequent pairs of the plan", CASES_OF_PAIRS,
            sorted((len(v) for v in by.values()), reverse=True)[:3])
    p.exact("choice of the pairs", "nodes of the last two pairs", [["supply", "dac_remap"], ["supply", "supply"]],
            [[q["U_node"], q["M_node"]] for q in out[3:]])
    return out


def expected(pairs: list, conditions: list, units: list, replicas: int) -> dict:
    jobs = {}
    for q in pairs:
        for fam in ("U", "M"):
            key = N.parse_ks(q[fam])
            hw = N.hw_name(N.hw_of(key))
            for c in conditions:
                at_p, at_r = CONDITIONS[c]
                name = f"{c}__{q['cells'][fam]}"
                jobs[name] = {"name": name, "cell": q["cells"][fam], "condition": c, "ks": q[fam], "key": list(key),
                              "node": key[1], "col": q["col"], "read": q["read"], "top": S5R.top_of(q["col"]), "n": 2000,
                              "pair": [at_p, at_r], "pool_p": f"{hw}@{at_p}", "instrument": f"{hw}@{at_r}",
                              "replicas": replicas, "units": units}
    return jobs


def check_plan(p: Part, x: dict) -> dict:
    cfg, plan, info = x["cfg"], x["plan"], x["info"]
    p.tree("config_used.json = experiments/S6c_config.json", "config", S5R.load(ROOT / CONFIG), cfg, 0.0)
    p.tree("constants of the protocol against the config", "config",
           {"g_open_us": list(G_OPEN), "input_clamp_lsb": {"full": None, "clamped": 14.5}, "segment": f"m{SEGMENT}",
            "lower_open_us": list(LOWER_OPEN), "grid": {"times": list(TIMES), "noise": "1"}, "device_seeds": DEVICE_SEEDS,
            "rng_stream": STREAM, "source": "each", "expected_totals": TOTALS, "drift": sorted(CASES),
            "criteria": {"added_loss_pp": LIMIT_LOSS, "pair_margin_pp": MARGIN_PAIR},
            "bootstrap": {"replicates": 2000, "base_seed": 20261211}},
           {**{k: cfg.get(k) for k in ("g_open_us", "input_clamp_lsb", "segment", "lower_open_us", "grid", "device_seeds",
                                       "rng_stream", "source", "expected_totals", "criteria", "bootstrap")},
            "drift": sorted(cfg.get("drift", {}))}, 0.0)
    pairs = pairs_from_s5r(p, cfg, x["s5r_plan"])
    datasets, splits, seeds = list(x["env"].cfg4["datasets"]), list(x["s5r_cfg"]["units"]["split_seeds"]), DEVICE_SEEDS
    conditions = list(CONDITIONS)

    def totals(ps, js):
        return {"pairs": len(ps), "cells": len({c for q in ps for c in q["cells"].values()}), "jobs": len(js)}
    p.tree("totals of the config = protocol", "totals", TOTALS, totals(pairs, expected(pairs, conditions, [], 0)), 0.0)
    if x["smoke"]:
        s = cfg["smoke"]
        pairs, conditions, datasets = pairs[:s["pairs"]], s["conditions"], s["datasets"]
        splits, seeds = s["split_seeds"], s["device_seeds"]
    units = [[d, s, k] for d in datasets for s in splits for k in range(seeds)]
    if not x["smoke"]:
        p.exact("units", "number", 150, len(units))
    jobs = expected(pairs, conditions, units, x["s5r_cfg"]["replicas"])
    old = {j["name"]: j for j in x["s5r_plan"]["jobs"]}
    for name, j in jobs.items():                                          # every job is a job of S5r
        for k in ("cell", "condition", "ks", "node", "col", "read", "top", "n", "pair", "pool_p", "instrument", "replicas"):
            p.exact("jobs against those of S5r", f"{name}/{k}", j[k], old.get(name, {}).get(k))
    want = [{k: v for k, v in q.items() if k != "read"} for q in pairs]
    p.tree("pairs of plan.json", "pairs", want, plan["pairs"])
    stored = {j["name"]: j for j in plan["jobs"]}
    p.exact("jobs of plan.json", "number", len(jobs), len(plan["jobs"]))
    p.exact("jobs of plan.json", "names", sorted(jobs), sorted(stored))
    for name in sorted(set(jobs) & set(stored)):
        out = str(stored[name].get("out", ""))
        p.tree("jobs of plan.json", f"jobs/{name}", {**jobs[name], "out": out}, stored[name], 0.0)
        p.true("jobs of plan.json", f"jobs/{name}: file in jobs/", out.endswith(f"/jobs/{name}.json"))
    p.tree("totals", "plan.json", totals(pairs, jobs), plan["totals"], 0.0)
    p.tree("totals", "run_info_init.json", totals(pairs, jobs), info["totals"], 0.0)
    p.exact("run_info_init.json", "experiment", "S6c", info.get("experiment"))
    r0c = {"s5r_independent_check": bool(x["s5r_check"].get("pass") and x["s5r_check"].get("complete")),
           "s6a_gate": bool(x["s6a_dec"]["gate"].get("pass")) and bool(x["s6a_dec"].get("labels")),
           "s6a_independent_check": bool(x["s6a_check"].get("pass") and x["s6a_check"].get("complete")),
           "bootstrap_as_s6a": cfg["bootstrap"] == x["s6a_cfg"]["bootstrap"]}
    p.tree("R0c of plan.json", "R0c", r0c, plan["R0c"])
    return {"pairs": pairs, "jobs": jobs, "units": units, "conditions": conditions, "R0c": all(r0c.values())}


# ================================================================================================ input files
def check_inputs(p: Part, x: dict, results: dict) -> list:
    """Hashes; returns the input files that have changed (R5c)."""
    cfg, plan = x["cfg"], x["plan"]
    p.exact("input files named in plan.json", "names",
            sorted([f"{cfg['s5r_run']}/{f}" for f in ("plan.json", "independent_check.json")]
                   + [f"{cfg['s6a_run']}/{f}" for f in ("plan.json", "decision.json", "independent_check.json")]),
            sorted(plan["inputs"]))
    changed = []
    for f, h in sorted(plan["inputs"].items()):
        now = S5R.sha256_of(ROOT / f) if (ROOT / f).is_file() else None
        if not p.exact("input files: SHA-256 now = at init", f, now, h):
            changed.append(f)
    for f, h in sorted(x["info"].get("sha256", {}).items()):
        if Path(f).stem not in NOT_READ:
            p.exact("code and configuration files: SHA-256 now = at init", f,
                    S5R.sha256_of(ROOT / f) if (ROOT / f).is_file() else None, h)
    for name, r in sorted(results.items()):
        old, w = x["s6a_job"](name), f"jobs/{name}"
        for k in ("pool_p", "instrument", "sha_p", "sha_instrument", "sha_pool_r"):
            p.exact("pools and instruments: file and hash = those of S6a", f"{w}/{k}", old[k], r.get(k))
        for path_key, sha_key in (("pool_p", "sha_p"), ("instrument", "sha_instrument")):
            f = ROOT / old[path_key]
            p.exact("pools and instruments: SHA-256 of the file", f"{w}/{path_key}",
                    S5R.sha256_of(f) if f.is_file() else None, r.get(sha_key))
    return changed


# ================================================================================================ job files
def counts_of(r: dict, what: str, arm: str) -> np.ndarray:
    return np.asarray(r[what][arm], float)


def check_job_files(p: Part, x: dict, jobs: dict, results: dict, on_disk: list) -> dict:
    """Fields and relations of every job file; returns what the gate reads (R1c, R2c)."""
    p.true("job files of the run folder", "jobs/: only jobs of the plan", set(on_disk) <= set(jobs))
    gate = {"R1c": {"values": 0, "failed": [], "pass": True}, "R2c": {"failed": [], "pass": True}}
    for name, r in sorted(results.items()):
        guarded(p, f"jobs/{name}", lambda: one_job_file(p, x, name, jobs[name], r, gate))
    return gate


def one_job_file(p: Part, x: dict, name: str, j: dict, r: dict, gate: dict) -> None:
    w = f"jobs/{name}"
    for k in ("name", "cell", "condition", "ks", "col", "read", "node", "pair", "top", "n", "units"):
        p.exact("fields of the job file = plan", f"{w}/{k}", j[k], r.get(k))
    p.exact("fields of the job file = plan", f"{w}/times", list(TIMES), r.get("times"))
    shape = [len(j["units"]), len(TIMES)]
    for k in ("correct", "changed", "matched"):
        p.exact("arms of the job file", f"{w}/{k}", sorted(ARMS), sorted(r[k]))
        for a in ARMS:
            v = np.asarray(r[k].get(a, []))
            if not p.true("shape and type of the counts", f"{w}/{k} {a}", list(v.shape) == shape
                          and v.dtype.kind in "iu"):
                return
    nt, cr = np.asarray(r["n_test"], float), np.asarray(r["c_ref"], float)
    if not p.true("shape and type of the counts", f"{w}/n_test, c_ref", nt.shape == cr.shape == (shape[0],)):
        return
    c = {k: {a: counts_of(r, k, a) for a in ARMS} for k in ("correct", "changed", "matched")}
    # R1c: the bypass with the full input range against S6a
    old = x["s6a_job"](name)
    at = {tuple(u): i for i, u in enumerate(old["units"])}
    ix = np.array([at[tuple(u)] for u in j["units"]])
    ti = [old["grid"]["times"].index(t) for t in TIMES]

    def of_s6a(a):
        return np.asarray(a)[ix][:, ti, old["grid"]["noise"].index("1")]
    n0, bad0 = p.compared, p.differ
    for a, b in (("ideal|full|bypass", "is"), ("m16|full|bypass", "m16")):
        for k in ("correct", "changed"):
            p.counts(f"R1c: {k} of the bypass = S6a", f"{w}/{a}", of_s6a(old[k][b]), r[k][a])
    values, differ = p.compared - n0, p.differ - bad0
    m_old = of_s6a(old["matched"])
    p.counts("matched of the bypass = S6a", f"{w}/ideal", m_old, r["matched"]["ideal|full|bypass"])
    p.counts("matched of the bypass = S6a", f"{w}/m16", m_old - of_s6a(old["removed"]["m16"]),
             r["matched"]["m16|full|bypass"])
    for k in ("n_test", "c_ref"):
        p.counts(f"{k} = S6a", w, np.asarray(old[k])[ix], r[k])
    same = all(r.get(k) == old[k] for k in ("sha_p", "sha_instrument", "sha_pool_r"))
    p.tree("record R1c of the job file", f"{w}/r1c",
           {"values": values, "differ": differ, "same_files": same, "pass": differ == 0 and same}, r.get("r1c"), 0.0)
    gate["R1c"]["values"] += values
    if differ or not same:
        gate["R1c"]["failed"].append(name)
    # R2c: matched rows under ideal sensing against G_open, up to the bypass
    step = math.inf
    for rng in RANGES:
        for case in CASES:
            m = np.stack([c["matched"][f"ideal|{rng}|{case}|{g_text(g)}"] for g in G_OPEN]
                         + [c["matched"][f"ideal|{rng}|bypass"]])
            d = np.diff(m, axis=0)
            step = min(step, float(d.min()))
            for bad in np.argwhere(d < 0)[:5]:
                p.true("R2c: a larger G_open keeps the matched rows", f"{w}/{rng}|{case}/step {int(bad[0])}, unit "
                       f"{int(bad[1])}, {TIMES[int(bad[2])]}", False)
    p.true("R2c: a larger G_open keeps the matched rows", w, step >= 0)
    p.tree("record R2c of the job file", f"{w}/r2c", {"smallest_step": int(step), "pass": step >= 0}, r.get("r2c"), 0.0)
    if step < 0:
        gate["R2c"]["failed"].append(name)
    # relations that hold whatever the bounds are
    q = "relations between the stored counts"
    for a in ARMS:
        cor, chg, mat = (c[k][a] for k in ("correct", "changed", "matched"))
        p.true(q, f"{w}/{a}: 0 <= correct, changed <= n_test",
               np.all((cor >= 0) & (cor <= nt[:, None]) & (chg >= 0) & (chg <= nt[:, None])))
        p.true(q, f"{w}/{a}: |correct - c_ref| <= changed", np.all(np.abs(cor - cr[:, None]) <= chg))
        s, _, rest = a.partition("|")
        if s == "m16":
            p.true(q, f"{w}/{a}: matched <= matched with ideal sensing", np.all(mat <= c["matched"][f"ideal|{rest}"]))
        elif not a.endswith("bypass"):
            base = f"{s}|{rest.split('|')[0]}|bypass"
            same_rows = mat == c["matched"][base]
            p.true(q, f"{w}/{a}: no row lost, same counts as the bypass",
                   np.all((cor == c["correct"][base])[same_rows]) and np.all((chg == c["changed"][base])[same_rows]))
        if "|set|" in a:
            other = a.replace("|set|", "|window|")
            p.true(q, f"{w}/{a}: t0 as window", all(np.array_equal(c[k][a][:, 0], c[k][other][:, 0]) for k in c))


# ================================================================================================ stored upper bounds
class Free:
    """The upper bounds without a constraint of one unit, in the order row, feature, with their own draws."""

    def __init__(self, env, u, ds: str, split: int, seed: int):
        rows = u.rows
        self.shape = (rows.row_start.size, u.x.shape[1])
        used = np.zeros(self.shape, dtype=bool)
        up = u.kind == 1
        used[rows.cons_row[up], rows.cons_feat[up]] = True
        self.row, self.feat = np.nonzero(~used)
        k = self.row.size
        rng = np.random.default_rng([env.cfg4["base_seed"], env.names.index(ds), split, seed, STREAM])
        self.idx = rng.integers(1, 2001, k)
        self.z_prog, self.z_nu = rng.standard_normal(k), rng.standard_normal(k)
        self.z_read = rng.standard_normal((len(env.times), k))
        self.env = env

    def conductance(self, g_open: float, time_label: str, case: str) -> np.ndarray:
        """Conductance now (uS, chord at D): G_open times the relative state of a device programmed to 25 uS."""
        p = self.env.p
        top = np.array(G_TOP)
        rel = np.maximum(1.0 + float(prog_sigma(top, p)) / G_TOP * self.z_prog, 0.0)
        t_idx, t_inf = self.env.t_of(time_label)
        if t_inf == 0:
            return g_open * rel
        t = t_inf + p.t0
        mean, spread = nu_mean_std(top, p)
        nu = np.abs(mean + spread * self.z_nu) if case == "window" else np.zeros(self.idx.size)
        base = np.maximum(rel ** p.read_exp, p.read_floor)
        noise = np.minimum(p.read_q0 / base, p.read_qmax) * math.sqrt(math.log((t + p.t_read) / (2.0 * p.t_read)))
        return np.maximum(g_open * rel * (t / p.t0) ** (-nu) * (1.0 + noise * self.z_read[t_idx]), 0.0)


def v0_at(read, g_us):
    return read[0] * (np.asarray(g_us, float) / S5J.G_REF) ** read[1]


def bound_of(rp, kind: int, idx, g_now, g_law: float, a_hat: float) -> np.ndarray:
    """Input-referred bound of devices written to a conductance without a verify: the PCM current at the switching point
    of the instance, the data line at which its divider conducts it, and the input that the map puts there."""
    cm, d, remap = rp.cm_r, rp.d, rp.node == "dac_remap"
    pool = cm.pool[kind]
    v_pcm = (d if remap else d / a_hat) - (pool.v_sp[idx] - cm.v_sp_nom[kind])
    if rp.read is None:
        cur = g_now * 1e-6 * v_pcm
    else:
        v0 = v0_at(rp.read, g_law)
        cur = g_now * 1e-6 * d * np.sinh(v_pcm / v0) / np.sinh(d / v0)
    v = pool.v_at(idx, cur)
    inside = np.isfinite(v)
    i_nom = cm.map_curve.i_at(np.where(inside, v, 0.0))
    x = (i_nom / ((a_hat if remap else 1.0) * d) * 1e6 - cm.g_lo) / (cm.g_hi - cm.g_lo)
    return np.where(inside, x, np.where(v > 0, S5J.X_DIGITAL, -S5J.X_DIGITAL))


def evaluate(rp, u, pcm, free: Free, time_label: str) -> dict:
    """{arm: [correct, changed, matched]} of one unit at one time. The arms `m16 other|...` take the stored bounds far
    inside with the pull-down of their instance; they are only reported."""
    rows, w0, out = u.rows, rp.w0, {}
    x_dev, g_now, _ = rp.bounds(u.theta, u.kind, u.idx, pcm.now, pcm.a_hat)
    held = np.where(u.analog, x_dev, S5J.X_DIGITAL)
    ka = np.flatnonzero(u.analog)
    n_rows, n_feat = free.shape
    seg = np.arange(n_feat) // SEGMENT
    m_g = np.bincount(seg)
    n_seg, limit = m_g.size, 1.0 + (2 * m_g - 1) * w0
    # a stored bound more than 3 LSB inside weighs w0; other reading: the pull-down of its instance at the gate voltage 0
    off = rp.chain[1].w(free.idx, np.zeros(free.idx.size)) - w0
    off_sum = np.zeros((n_rows, n_seg))
    np.add.at(off_sum, (free.row, seg[free.feat]), off)
    number = np.full(free.shape, -1)
    number[free.row, free.feat] = np.arange(free.idx.size)
    cases = ("window",) if free.env.t_of(time_label)[1] == 0 else CASES      # right after programming there is no drift
    stored = {(c, g): bound_of(rp, 1, free.idx, free.conductance(g, time_label, c), g, pcm.a_hat)
              for c in cases for g in G_OPEN}
    for rng in RANGES:
        x = u.x if rng == "full" else np.minimum(u.x, CLAMP)
        match = S5R.match_rows(x, rows, held)
        s, r = np.nonzero(match)
        pair_no = np.full(match.shape, -1)
        pair_no[s, r] = np.arange(s.size)
        ss, kk = np.nonzero(match[:, rows.cons_row[ka]])
        kk = ka[kk]
        w = rp.weights(u.theta[kk], u.kind[kk], u.idx[kk], g_now[kk], x[ss, rows.cons_feat[kk]], pcm.a_hat, x_dev[kk])
        if not np.all(np.isfinite(w)):
            raise ValueError("a weight of a matched bound is not finite")
        at = pair_no[ss, rows.cons_row[kk]] * n_seg + seg[rows.cons_feat[kk]]
        s_g = np.bincount(at, weights=w - w0, minlength=s.size * n_seg).reshape(-1, n_seg) + 2 * m_g * w0

        def count(keep):
            ma = np.zeros(match.shape, dtype=bool)
            ma[s[keep], r[keep]] = True
            pred = S5R.predict(ma, rows, u.classes)
            return [int(np.sum(pred == u.y)), int(np.sum(pred != u.ref_own)), int(keep.sum())]
        out[f"ideal|{rng}|bypass"] = count(np.ones(s.size, dtype=bool))
        out[f"m16|{rng}|bypass"] = count(~(s_g >= limit).any(axis=1))
        xs = x[s]                                                          # inputs of the matched pairs
        levels = np.unique(xs)
        for (case, g), xb in stored.items():
            grid = np.full(free.shape, np.inf)
            grid[free.row, free.feat] = xb
            b = grid[r]
            keep = ~(xs > b).any(axis=1)
            near = keep[:, None] & ~(b - xs > 3.0 / S5R.LSB)
            pp, ff = np.nonzero(near)
            k, xv = number[r[pp], ff], xs[pp, ff]
            # the weight depends on the bound and the input only: every combination once
            _, first, back = np.unique(k * levels.size + np.searchsorted(levels, xv), return_index=True,
                                       return_inverse=True)
            kf = k[first]
            theta_law = (g - rp.cm_p.g_lo) / (rp.cm_p.g_hi - rp.cm_p.g_lo)    # level at which the read law has V0(G_open)
            wn = rp.weights(np.full(kf.size, theta_law), np.ones(kf.size, dtype=int), free.idx[kf],
                            free.conductance(g, time_label, case)[kf], xv[first], pcm.a_hat, xb[kf])
            if not np.all(np.isfinite(wn)):
                raise ValueError("a weight of a stored bound is not finite")
            at = pp * n_seg + seg[ff]
            total = s_g + np.bincount(at, weights=wn[back] - w0, minlength=s.size * n_seg).reshape(-1, n_seg)
            other = total + off_sum[r] - np.bincount(at, weights=off[k], minlength=s.size * n_seg).reshape(-1, n_seg)
            res = {"ideal": count(keep), "m16": count(keep & ~(total >= limit).any(axis=1)),
                   "m16 other": count(keep & ~(other >= limit).any(axis=1))}
            for sensing, v in res.items():
                for c in ((case,) if len(cases) > 1 else CASES):
                    out[f"{sensing}|{rng}|{c}|{g_text(g)}"] = v
    return out


def choose_units(units: list, per_dataset: int, job_no: int) -> list:
    """Indices: per dataset the first of a seeded order, one more for digits."""
    out = []
    for di, ds in enumerate(dict.fromkeys(u[0] for u in units)):
        ix = [i for i, u in enumerate(units) if u[0] == ds]
        order = np.random.default_rng([SEED, 2, job_no, di]).permutation(len(ix))
        out += [ix[k] for k in order[:per_dataset + (ds == "digits")]]
    return sorted(out)


def choose_jobs(jobs: dict, n: int) -> list:
    """Seeded choice: every time the first job of the order that brings most of: a new cell, a new pair of condition and
    node, a new pair of condition and encoding."""
    rest = [sorted(jobs)[i] for i in np.random.default_rng([SEED, 1]).permutation(len(jobs))]
    seen, out = set(), []
    while rest and len(out) < n:
        def marks(name):
            j = jobs[name]
            return [("cell", j["cell"]), (j["condition"], j["node"]), (j["condition"], j["top"])]
        best = max(rest, key=lambda name: tuple(m not in seen for m in marks(name)))
        seen.update(marks(best))
        rest.remove(best)
        out.append(best)
    return out


def read_point(x: dict, job: dict):
    """Pools and instrument of a job, from the files that S6a used for it."""
    old = x["s6a_job"](job["name"])
    return S5R.ReadPoint(x["env"], job, ROOT / old["pool_p"], ROOT / old["instrument"])


def check_counts(p: Part, x: dict, jobs: dict, results: dict, n_jobs: int, n_units: int) -> list:
    env, cache = x["env"], x["cache"]
    done, other = [], x["far_reading"]
    for name in choose_jobs({k: jobs[k] for k in results}, n_jobs):
        job, res, t_start = jobs[name], results[name], time.time()
        sel = choose_units(job["units"], n_units, sorted(jobs).index(name))

        def one():
            rp = read_point(x, job)
            for i in sel:
                ds, split, seed = job["units"][i]
                key = (ds, split, seed, job["n"], job["replicas"], job["top"])
                u, w = cache.unit(*key), f"jobs/{name}/{ds}|{split}|{seed}"
                free = Free(env, u, ds, split, seed)
                p.exact("n_test", w, int(u.y.size), res["n_test"][i])
                p.exact("c_ref", w, int(np.sum(u.ref_own == u.y)), res["c_ref"][i])
                ideal = np.where(u.analog, u.theta, S5J.X_DIGITAL)
                clamped = S5R.match_rows(np.minimum(u.x, CLAMP), u.rows, ideal)
                same = np.array_equal(S5R.predict(clamped, u.rows, u.classes), u.ref_own)
                p.true("the ideal 4-bit CAM decides the same with clamped inputs", w, same)
                for ti, tl in enumerate(TIMES):
                    mine = evaluate(rp, u, cache.pcm_of(key, u, "1", tl, ">".join(job["pair"])), free, tl)
                    for arm in ARMS:
                        kind = "bypass" if arm.endswith("bypass") else "stored bounds"
                        for k, what in enumerate(("correct", "changed", "matched")):
                            p.exact(f"{what}, {arm.split('|')[0]}, {kind}", f"{w}/{tl}/{arm}", mine[arm][k],
                                    res[what][arm][i][ti])
                        if arm.startswith("m16") and kind != "bypass":
                            a, b = mine[arm], mine[arm.replace("m16", "m16 other", 1)]
                            other["arms"] += 1
                            other["arms_with_another_count"] += a != b
                            other["largest_change_of_accuracy_pp"] = max(other["largest_change_of_accuracy_pp"],
                                                                         100.0 * abs(a[0] - b[0]) / u.y.size)
        guarded(p, f"jobs/{name}", one)
        done.append({"job": name, "units": ["|".join(str(v) for v in job["units"][i]) for i in sel]})
        print(f"  {name}: {len(sel)} units ({time.time() - t_start:.0f} s)", flush=True)
    return done


# ================================================================================================ stored lower bounds
def check_lower(p: Part, x: dict, jobs: dict, results: dict) -> None:
    idx = np.arange(1, 2001)
    kind = np.zeros(idx.size, dtype=int)
    for name in sorted(results):
        def one(name=name):
            rp, stored = read_point(x, jobs[name]), results[name]["lower_open"]
            p.exact("structure", f"jobs/{name}/lower_open", [sorted(TIMES), sorted(map(g_text, LOWER_OPEN))],
                    [sorted(stored), sorted(stored[TIMES[0]])])
            for tl, a in (("t0", 1.0), ("1y", x["env"].a_unif("1y"))):
                for g in LOWER_OPEN:
                    w, e = f"jobs/{name}/lower_open/{tl}/{g_text(g)}", stored[tl][g_text(g)]
                    now = np.full(idx.size, a * g)
                    # level 0 of the window for the curvature of the read
                    ww = rp.weights(np.zeros(idx.size), kind, idx, now, np.zeros(idx.size), a)
                    xb = bound_of(rp, 0, idx, now, rp.cm_p.g_lo, a)
                    big = float(ww.max())
                    p.close("largest weight (relative)", f"{w}/largest_weight", big, e["largest_weight"], TOL_WEIGHT_REL,
                            big)
                    p.close("weight at gate 0 (relative)", f"{w}/w0", rp.w0, e["w0"], TOL_WEIGHT_REL, rp.w0)
                    p.close("share of violated lower bounds", f"{w}/violated", float(np.mean(xb >= 0.0)), e["violated"])
        guarded(p, f"jobs/{name}/lower_open", one)


# ================================================================================================ SPICE
class Bench:
    """My netlists of the upper branch of one cell at its read point: PCM as a current source with the read law, divider,
    inverter, pull-down; the bound is the data line at which the pull-down conducts 100 nA W/L at VDD."""

    def __init__(self, ks: str, tag: str, draws: dict):
        _, self.node, d, k, inverter, w, l = ks.split("|")
        self.d, self.div, self.draws = float(d), f"w={float(w):g} l={float(l):g}", draws
        pw, pl = round(0.42 * math.sqrt(float(k)), 4), round(0.15 * math.sqrt(float(k)), 4)
        self.pd, self.i_sw = f"w={pw:g} l={pl:g}", 100e-9 * pw / pl
        kind, factor = re.fullmatch(r"INV_S(?:([xn])(\d+))?", inverter).groups()
        fn = math.sqrt(int(factor)) if factor else 1.0                   # Sx: both devices scaled, Sn: the nMOS only
        fp = fn if kind == "x" else 1.0
        self.inv_n, self.inv_p = f"w={round(2.0 * fn, 4):g} l={round(0.15 * fn, 4):g}", \
            f"w={round(0.42 * fp, 4):g} l={round(4.0 * fp, 4):g}"
        volt = re.search(r"_v(\d)(\d+)$", tag)
        self.vdd = float(f"{volt.group(1)}.{volt.group(2)}") if volt else 1.8
        self.head = ["* stored upper bound", f'.include "{MODELS / f"sky130_subset_{tag[:2]}.lib.spice"}"',
                     f".temp {S5J.temp_of(tag):g}", ".options reltol=1e-6 vntol=1e-9 abstol=1e-15",
                     f"vdd vdd 0 {self.vdd:g}"]
        self.nominal()

    def mm(self, role: str, i: int) -> str:
        """Mismatch draws of instance i (0: nominal)."""
        return "" if i == 0 else " " + " ".join(f"mm_{q}={v:.12g}" for q, v in zip(MM_KEYS, self.draws[role][i - 1]))

    def output(self, j, i: int, y: str) -> list:
        return [f"xp{j} z{j} {y} vdd vdd sky130_fd_pr__pfet_01v8 {self.inv_p}{self.mm('up', i)}",
                f"xn{j} z{j} {y} 0 0 sky130_fd_pr__nfet_01v8 {self.inv_n}{self.mm('un', i)}",
                f"vm{j} m{j} 0 {self.vdd:g}",
                f"xm{j} m{j} z{j} 0 0 sky130_fd_pr__nfet_01v8_lvt {self.pd}{self.mm('pd_hi', i)}"]

    def run(self, lines: list, sweep: str) -> dict:
        return run_netlist("\n".join(self.head + lines + [sweep, ".end"]) + "\n")

    def crossing(self, v: np.ndarray, cur: np.ndarray, rising: bool) -> float:
        """Sweep voltage at which the pull-down current passes its switching current (ln interpolation)."""
        y = np.log(np.maximum(cur, 1e-18)) - math.log(self.i_sw)
        y = y if rising else -y
        hit = np.flatnonzero((y[:-1] < 0) & (y[1:] >= 0))
        if hit.size == 0:
            return math.nan
        i = int(hit[0])
        return float(v[i] - y[i] / (y[i + 1] - y[i]) * (v[i + 1] - v[i]))

    def nominal(self) -> None:
        """Switching voltages of the nominal pull-down and of the nominal inverter with its pull-down; the nominal lower
        divider at the first of them gives the input map."""
        v = self.run(["vs s 0 0", f"vq q 0 {self.vdd:g}", f"xq q s 0 0 sky130_fd_pr__nfet_01v8_lvt {self.pd}"]
                     + self.output("n", 0, "s"), f".dc vs 0 {self.vdd:g} 0.0002")
        self.v_sw = self.crossing(v["v(s)"], -v["i(vq)"], True)
        self.v_y = self.crossing(v["v(s)"], -v["i(vmn)"], False)
        v = self.run(["vdl dl 0 0"] + self.map_device(), f".dc vdl 0 {self.vdd:g} 0.0005")
        self.dl, self.i_map = v["v(dl)"], -v["i(vh)"]

    def map_device(self) -> list:
        return [f"vh h 0 {self.v_sw:.12g}", f"xh h dl 0 0 sky130_fd_pr__nfet_01v8 {self.div}"]

    def data_line(self, x: float, m: float) -> float:
        g = 2.5 + 20.0 * x
        return float(np.interp(math.log(m * self.d * g * 1e-6), np.log(np.maximum(self.i_map, 1e-18)), self.dl))

    def bounds(self, read, devices: list, a_hat: float, x_from: float, x_to: float) -> np.ndarray:
        """Inputs at which the devices (instance, conductance now, G_open) switch; -inf / inf outside the sweep."""
        remap = self.node == "dac_remap"
        m, v_sl = (a_hat, self.v_y + self.d) if remap else (1.0, self.v_y + self.d / a_hat)
        lo, hi = self.data_line(x_from, m), self.data_line(x_to, m)
        net = ["vdl dl 0 0", f"vsl sl 0 {v_sl:.12g}"] + self.map_device()
        for j, (i, g, g_open) in enumerate(devices):
            if read is None:
                law = f"{g * 1e-6:.12g}*v(sl,y{j})"
            else:
                v0 = float(v0_at(read, g_open))
                law = f"{g * 1e-6 * self.d / math.sinh(self.d / v0):.12g}*sinh(v(sl,y{j})/{v0:.12g})"
            net += [f"bg{j} sl y{j} i={law}",
                    f"xd{j} y{j} dl 0 0 sky130_fd_pr__nfet_01v8 {self.div}{self.mm('div_hi', i)}"]
            net += self.output(j, i, f"y{j}")
        v = self.run(net, f".dc vdl {lo:.6f} {hi:.6f} {(hi - lo) / SWEEP_STEPS:.9f}")
        dl, ln_map, out = v["v(dl)"], np.log(-v["i(vh)"]), []
        for j in range(len(devices)):
            cur = -v[f"i(vm{j})"]
            at = self.crossing(dl, cur, True)
            if math.isnan(at):
                out.append(-math.inf if cur[0] >= self.i_sw else math.inf)
            else:
                out.append((math.exp(np.interp(at, dl, ln_map)) / (m * self.d) * 1e6 - 2.5) / 20.0)
        return np.array(out)


def choose_spice_jobs(jobs: dict) -> list:
    """One job per node and condition, seeded, every time a cell that was not taken yet if there is one."""
    order = [sorted(jobs)[i] for i in np.random.default_rng([SEED, 3]).permutation(len(jobs))]
    out, cells = [], set()
    for node in ("supply", "dac_remap"):
        for cond in CONDITIONS:
            hits = [n for n in order if jobs[n]["node"] == node and jobs[n]["condition"] == cond]
            if hits:
                out.append(next((n for n in hits if jobs[n]["cell"] not in cells), hits[0]))
                cells.add(jobs[out[-1]]["cell"])
    return out


def check_spice(p: Part, x: dict, jobs: dict) -> dict:
    env, cache = x["env"], x["cache"]
    draws = E4.pool_draws(env.cfg4, 2000)
    rep = {"jobs": [], "bounds": 0, "compared_up_to_3_lsb_above_full_scale": 0, "largest_deviation_lsb": 0.0}
    for no, name in enumerate(choose_spice_jobs(jobs)):
        job, t_start = jobs[name], time.time()

        def one():
            rp, rng = read_point(x, job), np.random.default_rng([SEED, 4, no])
            bench = Bench(job["ks"], job["pair"][1], draws)
            for what, v, kind in (("pull-down", bench.v_sw, 0), ("inverter", bench.v_y, 1)):
                p.close("nominal switching voltages (V)", f"{name}/{what}", v, rp.cm_r.v_sp_nom[kind], TOL_SWITCH_V)
            i = int(rng.integers(len(job["units"])))
            ds, split, seed = job["units"][i]
            key = (ds, split, seed, job["n"], job["replicas"], job["top"])
            u = cache.unit(*key)
            free = Free(env, u, ds, split, seed)
            n_near, largest = 0, 0.0
            for tl in TIMES:
                pcm = cache.pcm_of(key, u, "1", tl, ">".join(job["pair"]))
                devices, mine, names = [], [], []
                for case in (("window",) if tl == "t0" else CASES):
                    for g in G_OPEN:
                        now = free.conductance(g, tl, case)
                        xb = bound_of(rp, 1, free.idx, now, g, pcm.a_hat)
                        near = np.flatnonzero(xb <= X_COMPARED)
                        pick = list(rng.choice(free.idx.size, SPICE_RANDOM, replace=False)) + \
                            list(rng.choice(near, min(SPICE_NEAR, near.size), replace=False))
                        for k in pick:
                            devices.append((int(free.idx[k]), float(now[k]), g))
                            mine.append(float(xb[k]))
                            names.append(f"{name}/{ds}|{split}|{seed}/{tl}/{case}|{g_text(g)}/bound {int(k)}")
                start = max(min(0.6, min(mine) - 0.15), -0.1)
                sim = bench.bounds(rp.read, devices, pcm.a_hat, start, X_COMPARED + 0.1)
                for w, a, b in zip(names, mine, sim):
                    rep["bounds"] += 1
                    if a <= X_COMPARED or b <= X_COMPARED:
                        p.close("bound of a stored device (LSB)", w, 15.0 * a, 15.0 * float(b), TOL_BOUND_LSB)
                        n_near += 1
                        largest = max(largest, 15.0 * abs(a - float(b)))
                    else:
                        p.true("bound more than 3 LSB above full scale in both", w, True)
            rep["jobs"].append({"job": name, "unit": f"{ds}|{split}|{seed}", "compared": n_near,
                                "largest_deviation_lsb": largest})
            rep["compared_up_to_3_lsb_above_full_scale"] += n_near
            rep["largest_deviation_lsb"] = max(rep["largest_deviation_lsb"], largest)
        guarded(p, f"SPICE {name}", one)
        print(f"  {name} ({time.time() - t_start:.0f} s)", flush=True)
    return rep


# ================================================================================================ decision
class Decision:
    """Everything of decision.json that follows from the job files. The interval of a single dataset is resampled as if the
    unit list held this dataset only (the stream starts anew for each); joint=True takes the draws of the dataset from
    the stream over all datasets instead, which is that of the interval of the mean."""

    def __init__(self, x: dict, chosen: dict, results: dict, joint: bool = False):
        cfg = x["cfg"]
        self.pairs, self.jobs, self.units = chosen["pairs"], chosen["jobs"], chosen["units"]
        self.r = results
        self.points = [(c, t) for c in chosen["conditions"] for t in TIMES]
        reps = cfg["smoke"]["bootstrap_replicates"] if x["smoke"] else cfg["bootstrap"]["replicates"]
        self.g = S5J.Groups(self.units, reps, cfg["bootstrap"]["base_seed"], [])
        self.datasets = self.g.datasets
        self.single = self.g.idx if joint else \
            {ds: S5J.Groups([u for u in self.units if u[0] == ds], reps, cfg["bootstrap"]["base_seed"], []).idx[ds]
             for ds in self.datasets}
        self.members = {ds: np.array([i for i, u in enumerate(self.units) if u[0] == ds]) for ds in self.datasets}
        self.cells = {}
        for q in self.pairs:
            for f in ("U", "M"):
                self.cells[q["cells"][f]] = {"ks": q[f], "col": q["col"]}
        self.nearest = {"added loss": math.inf, "pairs": math.inf}

    def acc(self, cell: str, point: tuple, arm: str) -> np.ndarray:
        """Accuracy of every unit in %."""
        r = self.r[f"{point[0]}__{cell}"]
        return 100.0 * np.asarray(r["correct"][arm], float)[:, TIMES.index(point[1])] / np.asarray(r["n_test"], float)

    def added(self, cell: str, point: tuple, arm: str) -> np.ndarray:
        s, rng = arm.split("|")[:2]
        return self.acc(cell, point, f"{s}|{rng}|bypass") - self.acc(cell, point, arm)

    @staticmethod
    def ci(v: np.ndarray) -> list:
        return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]

    def stats(self, v: np.ndarray) -> dict:
        """Mean over the splits per dataset and over the datasets, each with its percentile interval."""
        sm = self.g.split_means(v)
        boot = {ds: sm[ds][self.g.idx[ds]].mean(axis=1) for ds in self.datasets}
        out = {ds: {"mean": float(sm[ds].mean()), "ci95": self.ci(sm[ds][self.single[ds]].mean(axis=1))}
               for ds in self.datasets}
        out["mean"] = {"mean": float(np.mean([out[ds]["mean"] for ds in self.datasets])),
                       "ci95": self.ci(np.mean([boot[ds] for ds in self.datasets], axis=0))}
        return out

    def at_most(self, ci: list) -> str:
        self.nearest["added loss"] = min([self.nearest["added loss"]] + [abs(e - LIMIT_LOSS) for e in ci])
        return "at_most" if ci[1] <= LIMIT_LOSS else ("above" if ci[0] > LIMIT_LOSS else "open")

    def equal(self, ci: list) -> str:
        self.nearest["pairs"] = min([self.nearest["pairs"]] + [abs(abs(e) - MARGIN_PAIR) for e in ci])
        if ci[0] >= -MARGIN_PAIR and ci[1] <= MARGIN_PAIR:
            return "equal"
        return "different" if ci[0] > MARGIN_PAIR or ci[1] < -MARGIN_PAIR else "open"

    def cell_entries(self) -> dict:
        out = {}
        for cn, head in self.cells.items():
            points = {}
            for pt in self.points:
                r, ti, e = self.r[f"{pt[0]}__{cn}"], TIMES.index(pt[1]), {}
                for arm in ARMS:
                    s, rng = arm.split("|")[:2]
                    if arm.endswith("bypass"):
                        gain = self.stats(self.acc(cn, pt, arm) - self.acc(cn, pt, f"{s}|full|bypass"))
                        e[arm] = {"clamp_gain_pp": gain["mean"]["mean"]}
                        continue
                    st = self.stats(self.added(cn, pt, arm))
                    for v in st.values():
                        v["reading"] = self.at_most(v["ci95"])
                    m, m0 = (np.asarray(r["matched"][a], float)[:, ti] for a in (arm, f"{s}|{rng}|bypass"))
                    e[arm] = {"added_loss_pp": st, "rows_lost_share": {ds: float(1.0 - m[ix].sum() / m0[ix].sum())
                                                                       for ds, ix in self.members.items()}}
                points["|".join(pt)] = e
            out[cn] = {**head, "points": points}
        return out

    def everything(self) -> dict:
        cells = self.cell_entries()
        read, labels, enough = {}, {}, {}
        for s in SENSING:
            for case in CASES:
                for rng in RANGES:
                    group = f"{s}|{rng}|{case}"
                    read[group], ok = {}, []
                    for g in G_OPEN:
                        arm = f"{group}|{g_text(g)}"
                        es = [(e["points"][pt][arm]["added_loss_pp"], cn, pt) for cn, e in cells.items()
                              for pt in e["points"]]
                        single = [(e[ds], cn, pt, ds) for e, cn, pt in es for ds in self.datasets]
                        bad = sum(e["reading"] != "at_most" for e, *_ in single)
                        top = max(single, key=lambda t: t[0]["mean"])
                        read[group][g_text(g)] = {
                            "all_at_most": bad == 0, "not_at_most": bad, "of": len(single),
                            "largest": {"pp": top[0]["mean"], "cell": top[1], "point": top[2], "dataset": top[3]},
                            "largest_five_dataset_mean_pp": max(e["mean"]["mean"] for e, *_ in es)}
                        ok.append(bad == 0)
                    from_g = None                                          # the smallest from which on all of them hold
                    for g, good in zip(reversed(G_OPEN), reversed(ok)):
                        if not good:
                            break
                        from_g = g
                    enough[group] = from_g
                    labels[f"Q1c|{group}"] = "NOT_ENOUGH" if from_g is None else f"ENOUGH_FROM_{g_text(from_g)}"
        pairs = []
        for q in self.pairs:
            arms = {}
            for arm in ARMS:
                if arm.endswith("bypass"):
                    continue
                arms[arm] = {}
                for pt in self.points:
                    st = self.stats(self.added(q["cells"]["M"], pt, arm) - self.added(q["cells"]["U"], pt, arm))["mean"]
                    arms[arm]["|".join(pt)] = {**st, "reading": self.equal(st["ci95"])}
            pairs.append({**{k: q[k] for k in ("scenario", "group", "U", "M", "col", "groups")}, "arms": arms})
        for case in CASES:
            for rng in RANGES:
                g = enough[f"ideal|{rng}|{case}"]
                if g is None:
                    labels[f"Q2c|{rng}|{case}"] = None
                    continue
                rs = [v["reading"] for e in pairs for v in e["arms"][f"ideal|{rng}|{case}|{g_text(g)}"].values()]
                labels[f"Q2c|{rng}|{case}"] = f"PAIRS_EQUAL_{sum(v == 'equal' for v in rs)}/{len(rs)}"
        lower = {}
        for g in map(g_text, LOWER_OPEN):
            es = [self.r[n]["lower_open"][t][g] for n in self.jobs for t in TIMES]
            lower[g] = {"largest_weight_over_w0": max(e["largest_weight"] / e["w0"] for e in es),
                        "largest_weight": max(e["largest_weight"] for e in es),
                        "largest_violated_share": max(e["violated"] for e in es)}
        return {"cells": cells, "read": read, "pairs": pairs, "lower_open": lower, "labels_if_gate_passed": labels}


def compare_streams(mine: dict, other: dict) -> dict:
    """How the decision changes if the intervals of the single datasets come from the joint stream."""
    out = {"interval_ends_of_single_datasets": 0, "interval_ends_that_differ": 0, "largest_difference_pp": 0.0,
           "readings_of_single_datasets": 0, "readings_that_differ": [], "numbers_not_at_most": 0,
           "numbers_not_at_most_that_differ": [], "all_at_most_that_differ": [], "labels": 0, "labels_that_differ": [],
           "other_values_that_differ": 0}
    for cn, e in mine["cells"].items():
        for pt, arms in e["points"].items():
            for arm, v in arms.items():
                for ds, a in v.get("added_loss_pp", {}).items():
                    b = other["cells"][cn]["points"][pt][arm]["added_loss_pp"][ds]
                    if ds == "mean":
                        out["other_values_that_differ"] += a != b
                        continue
                    for p, q in zip(a["ci95"], b["ci95"]):
                        out["interval_ends_of_single_datasets"] += 1
                        out["interval_ends_that_differ"] += abs(p - q) > TOL
                        out["largest_difference_pp"] = max(out["largest_difference_pp"], abs(p - q))
                    out["readings_of_single_datasets"] += 1
                    if a["reading"] != b["reading"]:
                        out["readings_that_differ"].append({"where": f"{cn}/{pt}/{arm}/{ds}", "ci95": a["ci95"],
                                                            "ci95_joint": b["ci95"], "reading": a["reading"],
                                                            "reading_joint": b["reading"]})
    for group, by_g in mine["read"].items():
        for g, a in by_g.items():
            b = other["read"][group][g]
            out["numbers_not_at_most"] += 1
            if a["not_at_most"] != b["not_at_most"]:
                out["numbers_not_at_most_that_differ"].append([f"{group}|{g}", a["not_at_most"], b["not_at_most"]])
            if a["all_at_most"] != b["all_at_most"]:
                out["all_at_most_that_differ"].append(f"{group}|{g}")
    for k, v in mine["labels_if_gate_passed"].items():
        out["labels"] += 1
        if v != other["labels_if_gate_passed"][k]:
            out["labels_that_differ"].append([k, v, other["labels_if_gate_passed"][k]])
    out["other_values_that_differ"] += mine["pairs"] != other["pairs"]
    return out


def pair_key(e: dict) -> str:
    return f"{e.get('U')} {e.get('M')}"


def check_decision(p: Part, dec: dict, mine: dict, gate: dict, smoke: bool) -> None:
    p.exact("sections of decision.json", "sections",
            sorted(("gate", "labels", "labels_if_gate_passed", "read", "lower_open", "pairs", "cells", "end_jst")),
            sorted(dec))
    p.tree("cells", "cells", mine["cells"], dec.get("cells"))
    stored = dec.get("lower_open", {})
    p.exact("lower_open", "lower_open", sorted(mine["lower_open"]), sorted(stored))
    for g in sorted(set(mine["lower_open"]) & set(stored)):                # relative: the weights are far below one
        p.exact("lower_open", f"lower_open/{g}", sorted(mine["lower_open"][g]), sorted(stored[g]))
        for k, v in mine["lower_open"][g].items():
            p.close("lower_open (relative)", f"lower_open/{g}/{k}", v, stored[g].get(k), TOL, v or 1.0)
    stored = dec.get("pairs", [])
    p.exact("pairs", "number", len(mine["pairs"]), len(stored))
    p.tree("pairs", "pairs", {pair_key(e): e for e in mine["pairs"]}, {pair_key(e): e for e in stored})
    # read: the place of the largest value is checked by the value that it holds
    ours = json.loads(json.dumps(mine["read"]))
    for group, by_g in ours.items():
        for g, e in by_g.items():
            top = dec.get("read", {}).get(group, {}).get(g, {}).get("largest", {})
            try:
                arm = mine["cells"][top["cell"]]["points"][top["point"]][f"{group}|{g}"]
                v = arm["added_loss_pp"][top["dataset"]]["mean"]
                if abs(v - e["largest"]["pp"]) <= TOL and top["dataset"] != "mean":
                    e["largest"].update({k: top[k] for k in ("cell", "point", "dataset")})
            except (KeyError, TypeError):
                pass
    p.tree("read", "read", ours, dec.get("read"))
    labels = dict(mine["labels_if_gate_passed"])
    for k, v in labels.items():
        if v is None:                                                      # Q2c without a G_open: not in the protocol
            s = dec.get("labels_if_gate_passed", {}).get(k)
            labels[k] = s if s is None or (isinstance(s, str) and "PAIRS_EQUAL" not in s) else "no number of pairs"
    labels = {k: v for k, v in labels.items() if v is not None or k in dec.get("labels_if_gate_passed", {})}
    p.tree("labels_if_gate_passed", "labels_if_gate_passed", labels, dec.get("labels_if_gate_passed"))
    p.tree("gate", "gate", gate, dec.get("gate"))
    p.tree("labels", "labels", labels if gate["pass"] and not smoke else {}, dec.get("labels"))


# ================================================================================================ main
def main() -> int:
    ap = argparse.ArgumentParser(description="S6c independent check (R3c)")
    ap.add_argument("--run", required=True, help="run folder (or a copy of one)")
    ap.add_argument("--jobs", type=int, default=0, help=f"jobs from the pools (default {JOBS_MAIN}; a smoke run: all)")
    ap.add_argument("--units", type=int, default=0,
                    help=f"units per dataset and job (default {UNITS_MAIN}, digits one more; a smoke run: all)")
    ap.add_argument("--parts", default="", help="only these parts, separated by commas (a test aid)")
    ap.add_argument("--out", help="file for the result (default <run>/independent_check.json)")
    args = ap.parse_args()
    run = S6A.run_folder(args.run)
    if not run.is_dir():
        print(f"no run folder {relative(run)}")
        print("FAIL")
        return 1
    only = [s for s in args.parts.split(",") if s]
    if set(only) - set(PARTS):
        ap.error(f"parts are {', '.join(PARTS)}")
    out_path = Path(args.out) if args.out else \
        run / ("independent_check_partial.json" if only else "independent_check.json")
    try:
        return check(run, args, only or list(PARTS), out_path)
    except Exception as exc:  # noqa: BLE001
        error = f"{type(exc).__name__}: {relative((str(exc).splitlines() or [''])[0][:200])}"
        S5J.write_json(out_path, {"check": "R3c", "experiment": "S6c", "run": run.name, "pass": False, "complete": False,
                                  "error": error}, indent=1)
        print(f"the check could not be carried out: {error}")
        print("FAIL")
        return 1


def check(run: Path, args, wanted: list, out_path: Path) -> int:
    t_start = time.time()
    cfg, plan, info = (S5R.load(run / f) for f in ("config_used.json", "plan.json", "run_info_init.json"))
    s5r_run, s6a_run = ROOT / cfg["s5r_run"], ROOT / cfg["s6a_run"]
    s5r_cfg, jobs_s6a = S5R.load(s5r_run / "config_used.json"), {}

    def s6a_job(name):
        if name not in jobs_s6a:
            jobs_s6a[name] = S5R.load(s6a_run / "jobs" / f"{name}.json")
        return jobs_s6a[name]
    env = S5J.Env(s5r_cfg)
    x = {"cfg": cfg, "plan": plan, "info": info, "smoke": bool(info.get("smoke")), "env": env, "cache": S5R.Cache(env),
         "s5r_cfg": s5r_cfg, "s5r_plan": S5R.load(s5r_run / "plan.json"),
         "s5r_check": S5R.load(s5r_run / "independent_check.json"),
         "s6a_cfg": S5R.load(s6a_run / "config_used.json"), "s6a_dec": S5R.load(s6a_run / "decision.json"),
         "s6a_check": S5R.load(s6a_run / "independent_check.json"), "s6a_job": s6a_job,
         "far_reading": {"arms": 0, "arms_with_another_count": 0, "largest_change_of_accuracy_pp": 0.0}}
    parts = {k: Part(k) for k in PARTS}
    print("plan", flush=True)
    chosen = guarded(parts["plan"], "plan", lambda: check_plan(parts["plan"], x))
    if chosen is None:
        chosen = {"pairs": plan["pairs"], "jobs": {j["name"]: j for j in plan["jobs"]}, "units": plan["jobs"][0]["units"],
                  "conditions": list(dict.fromkeys(j["condition"] for j in plan["jobs"])), "R0c": False}
    for m in NOT_READ:
        parts["plan"].exact("not imported", m, False, m in sys.modules)
    jobs = chosen["jobs"]
    disk = sorted(f.stem for f in (run / "jobs").glob("*.json"))
    results = {n: S5R.load(run / "jobs" / f"{n}.json") for n in disk if n in jobs}
    dec = S5R.load(run / "decision.json") if (run / "decision.json").exists() else None
    have_all = set(jobs) <= set(results)
    complete = have_all and dec is not None and set(wanted) == set(PARTS)
    changed, gate, sample, spice, mine, nearest, streams = None, None, [], {}, None, {}, None
    if "inputs" in wanted or "decision" in wanted:
        print("input files", flush=True)
        changed = guarded(parts["inputs"], "inputs", lambda: check_inputs(parts["inputs"], x, results))
    if "job_files" in wanted or "decision" in wanted:
        print("job files", flush=True)
        gate = check_job_files(parts["job_files"], x, jobs, results, disk)
    if "counts" in wanted:
        print("counts from the pools and instruments", flush=True)
        sample = check_counts(parts["counts"], x, jobs, results, args.jobs or (len(jobs) if x["smoke"] else JOBS_MAIN),
                              args.units or (len(chosen["units"]) if x["smoke"] else UNITS_MAIN))
    if "lower" in wanted:
        print("stored lower bounds", flush=True)
        check_lower(parts["lower"], x, jobs, results)
    if "spice" in wanted:
        print("stored upper bounds in SPICE", flush=True)
        spice = check_spice(parts["spice"], x, jobs)
    if "decision" in wanted and have_all:
        print("decision from the job files", flush=True)
        d = guarded(parts["decision"], "job files", lambda: Decision(x, chosen, results))
        mine = guarded(parts["decision"], "statistics", d.everything) if d is not None else None
        if mine is not None:
            nearest = {k: v for k, v in d.nearest.items() if math.isfinite(v)}
            streams = guarded(parts["decision"], "second reading of the resampling",
                              lambda: compare_streams(mine, Decision(x, chosen, results, joint=True).everything()))
        if mine is not None and dec is not None:
            g = {"R0c": {"pass": chosen["R0c"]}, "R1c": gate["R1c"], "R2c": gate["R2c"],
                 "R5c": {"changed": changed, "pass": changed == []}}
            for k in ("R1c", "R2c"):
                g[k]["pass"] = not g[k]["failed"]
            g["pass"] = all(e["pass"] for e in g.values())
            guarded(parts["decision"], "comparison", lambda: check_decision(parts["decision"], dec, mine, g, x["smoke"]))

    rep = {k: q.report() for k, q in parts.items() if k in wanted or q.compared}
    total, differ = (sum(e[k] for e in rep.values()) for k in ("values_compared", "values_that_differ"))
    ok = bool(complete and all(e["pass"] for e in rep.values()))
    out = {"check": "R3c", "experiment": "S6c", "run": run.name, "smoke": x["smoke"],
           "date_jst": S5J.now_jst().isoformat(timespec="seconds"), "pass": ok, "complete": complete,
           "job_files": f"{len(results)} of {len(jobs)}", "decision": dec is not None, "parts_checked": list(rep),
           "values_compared": total, "values_that_differ": differ, "parts": rep,
           "first_differences": [b for q in parts.values() for b in q.bad[:15]],
           "recomputed_from_pools": {"seed": SEED, "sample": sample},
           "far_stored_bounds_with_the_pull_down_of_their_instance": x["far_reading"], "spice": spice,
           "labels_recomputed": mine["labels_if_gate_passed"] if mine else None,
           "nearest_interval_end_to_a_limit_pp": nearest,
           "second_reading_joint_stream": streams,
           "tolerances": {"counts_labels_flags": "exact", "means_intervals_shares": TOL, "weights_relative": TOL_WEIGHT_REL,
                          "bounds_in_spice_lsb": TOL_BOUND_LSB, "switching_voltages_v": TOL_SWITCH_V},
           "notes": NOTES}
    S5J.write_json(out_path, S5R._plain(out), indent=1)
    print(f"S6c independent check (R3c) of {run.name}: {len(results)} of {len(jobs)} job files, decision.json "
          f"{'present' if dec is not None else 'missing'}")
    for k, e in rep.items():
        print(f"  {k}: {e['values_compared']} values compared, {e['values_that_differ']} differ")
        for q, v in e["quantities"].items():
            if v["differ"]:
                print(f"    {q}: {v['differ']} of {v['compared']} differ")
    if spice:
        print(f"  SPICE: {spice['compared_up_to_3_lsb_above_full_scale']} of {spice['bounds']} bounds up to 3 LSB above "
              f"full scale, largest deviation {spice['largest_deviation_lsb']:.5f} LSB")
    if streams:
        print(f"  second reading (single datasets from the joint stream): {len(streams['readings_that_differ'])} of "
              f"{streams['readings_of_single_datasets']} readings, {len(streams['numbers_not_at_most_that_differ'])} of "
              f"{streams['numbers_not_at_most']} numbers of readings not at most, {len(streams['labels_that_differ'])} of "
              f"{streams['labels']} labels differ")
    for b in out["first_differences"][:30]:
        print(f"  {b['part']}: {b['quantity']} at {b['where']}: stored {str(b['stored'])[:90]}, recomputed "
              f"{str(b['recomputed'])[:90]}" + (f" ({b['why']})" if b.get("why") else ""))
    print(f"  {total} values compared, {differ} differ; {time.time() - t_start:.0f} s")
    if not complete:
        print("  not complete: the check does not pass")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
