"""S6g check R4g: independent check of the forest counts of the final cells (ideal sensing, match-line leakage without and
with segments, bypassed and stored unconstrained bounds), of the plan with its files, and of every number, interval,
reading and label of decision_s6g.json.

Written from experiments/S6g_protocol.md, experiments/S6g_config.json, experiments/S6d_protocol.md (replica supply rule),
the protocols of S5r, S6a and S6c, and the stored records (plan.json, jobs/*.json, rows/*.json, decision_s6g.json). I did
not open experiments/S6g_forests.py, S6_replica_rule.py, S6_final_cells.py, S6c_stored_wildcards.py,
S6a_segmented_rows.py or S5r_row_leakage.py, and nothing here imports them. From the earlier independent checks (imported
unchanged) I use: the forests, units and draws, the PCM state and the resampling draws (S5j check), the vote (S5r check),
the tally (S6a check), the draws and the conductance of the stored upper bounds (S6c check), and the supply voltage of the
replica rule by bisection (experiments/S6d_independent/own_law.py), against which I compare my closed form. Written here:
the programming and the bounds with the supply rule, the node solution and the weights, the stored bounds and their
sums, the segments, the plan, the row records and every statistic. The stored curves are read with the storage classes of
src/pcm_acam/row_model.py.

    OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 experiments/S6g_independent/s6g_independent_check.py \\
        --run results/S6g_<stamp>[_smoke] [--jobs N] [--units N] [--spice N] [--lower-drift uniform|replica]
        [--out FILE]

--run: the run folder, relative to the workspace, or any other folder with a copy of a run.
--jobs N: jobs evaluated from the pools and instruments (default: all in a smoke run, else 60; a seeded choice that covers
the conditions, families, nodes, read laws, encodings and the pull-downs apart from the dividers first).
--units N: units of every such job (default: all in a smoke run, else 10; the datasets in turn, seeded per job).
--spice N: pools and instruments built by the run whose devices are simulated again (default 4 of each, seeded; 0: none).
--lower-drift: factor by which a stored lower bound has drifted after one year. `uniform` (default) is what the protocol
says: the uniform drift with the exponent 0.049. `replica` is a_hat of the replica devices. The other reading is always
evaluated as well and reported with the number of stored counts that differ from it.
--out FILE: default <run>/independent_check.json. The last line printed is PASS or FAIL; the exit code is 0 or 1. One
process; nothing else is written. A part that cannot be evaluated counts as a difference; a run with
missing files is checked as far as it goes and does not pass.

Parts:
  plan        selections, pairs, cells, read laws, conditions with the sign-off pair, jobs, units, pools, instruments, totals
  files       SHA-256 of the inputs, pools and instruments; the source folder of every pool; records of pools of the run
  job_files   every job file against the plan, relations that its counts must obey, the records R1g and R2g
  R1g         the arms with the bypass against the job files of S6a (own comparison)
  counts      correct, changed and matched of every arm for the chosen jobs and units, from pools and instruments
  spice       pools and instruments that the run itself has built: switching points, divider, pull-down and inverter curves
              of the nominal device and of seeded instances against own netlists
  rows        the row records: arithmetic of every case, the rule R4r of S5r, and S, S_nu and the weights from the pools
  decision    every number, interval, reading, label and gate entry of decision_s6g.json from the job files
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "S6d_independent"))
from typical_pairs import typical_ids  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


S6C = _load_module("s6c_independent_check", ROOT / "experiments" / "S6c_independent" / "s6c_independent_check.py")
S6A, S5R, S5J, N, E4 = S6C.S6A, S6C.S5R, S6C.S5J, S6C.N, S6C.E4
OWN_LAW = _load_module("own_law", ROOT / "experiments" / "S6d_independent" / "own_law.py")
Part, relative = S6A.Part, S6A.relative

from pcm_acam.pcm_model import apply_programming_noise  # noqa: E402  (src is on the path through the checks above)

NOT_READ = ("S6g_forests", "S6_replica_rule", "S6_final_cells", "S6c_stored_wildcards", "S6a_segmented_rows",
            "S5r_row_leakage")                                             # never opened or imported here
CONFIG = "experiments/S6g_config.json"
PARTS = ("plan", "files", "job_files", "R1g", "counts", "spice", "rows", "decision")

# ---- constants of the protocol
CONDITIONS = {"tt27": ["tt27", "tt27"], "ss27_m40_v162": ["ss27_v162", "ssm40_v162"],
              "ff27_85_v198": ["ff27_v198", "ff85_v198"]}                  # programming point > read point (S5r)
SIGNOFF = "signoff"
TIMES = ("t0", "1y")
SEGMENT = {"row": None, "m16": 16, "m8": 8}
SENSING = ("ideal",) + tuple(SEGMENT)
G_OPEN = (35.0, 40.0)
G_LOWER = 0.1
STREAM_LOWER = 6301
MARGIN_EQUAL, LIMIT_ADDED = 0.5, 0.25
BYPASS = "bypass"
STORED = tuple(f"{g:g}" for g in G_OPEN)
ARMS = tuple(f"{s}|{b}" for s in SENSING for b in (BYPASS,) + STORED)
ARMS_IDEAL = tuple(a for a in ARMS if a.startswith("ideal|"))
WHAT = ("correct", "changed", "matched")
FAR = 3.0 / 15.0                                                           # 3 LSB of the 4-bit inputs
EDGE = 1e-5                                                               # relative distance to the threshold, see the notes
G_REF = 12.5                                                               # uS, reference of the read law and the replica
X_NONE = 10.0                                                              # bound that no input reaches

# ---- choices of this check
SEED = 20261224
JOBS_MAIN, UNITS_MAIN, SPICE_FILES = 60, 10, 4
TOL, TOL_REL = 1e-9, 1e-6
TOL_SWITCH_V, TOL_LN_I, TOL_LN_SURFACE, TOL_GATE_V = 0.2e-3, 2e-3, 0.02, 1e-3     # own netlists against the stored curves

NOTES = [
    "Supply rule: V_PCM of the nominal branch is D at the input remap, D / a_hat at the supply node with the linear read, "
    "and V* = V0 asinh(sinh(D / V0) / a_hat) with the curvature V0 = V0_ref of a replica at 12.5 uS with a nonlinear read. "
    "It enters the input-referred bound and the source line of the node solution.",
    "Stored lower bounds: the stream is seeded with [base seed of the forests, dataset index, split, device seed, 6301]; "
    "the unconstrained lower bounds in the order row, then feature; instance numbers 1 to 2000 for all of them, then one "
    "normal draw each for the programming noise. The protocol gives the stream only. In the smoke run "
    "S6g_20261224_1926_smoke 74 of 1728 counts of the arms with leakage and stored bounds differ with the two draws in the "
    "other order, 8 with this order; those 8 follow from the drift factor (next note).",
    "Stored lower bounds after one year: the protocol says that they drift with the uniform factor. In this repository "
    "(S5j, S5r, S6c) that is ((t + t0) / t0)^-0.049 = 0.4969. The job files follow the estimate a_hat of the replica "
    "devices (about 0.502 at one year) instead: with it every count of the smoke run agrees. --lower-drift selects the "
    "reading that the counts are compared with; the other one is evaluated as well (readings_of_the_stored_lower_bounds). In "
    "60 jobs with ten units each on the cells of S5p, both evaluated here, 44 of 16560 counts differ between the two, the "
    "accuracy of a single unit by at most 0.07 percentage points.",
    "Stored lower bounds: no read noise; the weight at the input 0 stands for every input; V0 of the read law at the "
    "lowest level of the window, 2.5 uS (S6c). The protocol of S6g does not say this, and the smoke run cannot show it: it "
    "has beta = 0 only. V0 at 0.1 uS instead changes little for beta = -0.5 and much for beta = +0.5, where V0 falls to a "
    "few 10 mV (single units by up to 92 percentage points in the same 60 jobs). It is evaluated wherever beta is not 0 "
    "and reported next to the other readings.",
    "Stored upper bounds: draws, conductance and V0 (at G_open) as in S6c; a bound more than 3 LSB inside weighs the "
    "pull-down of its own instance at the gate voltage 0, as the protocol says.",
    "A digital bound (level 15 of the W14 encoding) keeps its place and weighs w0 in every arm.",
    "Matched pairs of an arm: the rows read as a match under the sensing of the arm.",
    "Resampling: the splits of every dataset are drawn anew from one stream over the datasets in turn (S5j to S6a). The "
    "decision stores intervals of the mean over the datasets only; for single datasets it stores means.",
    "Q2g: the protocol says `at most 0.25 percentage points` without naming the interval. I read the mean; the count with "
    "the upper end of the interval is given next to it (q2_with_the_interval).",
    "Q2g: the labels cover the three conditions, as those of Q1g with `conditions`. Stored bounds with ideal sensing are also "
    "evaluated at the sign-off pair; the labels with it are in the reported values where they read differently.",
    "M_WORSE and M_BETTER are counted on their own; a pair can be in both. EQUAL needs every condition and time.",
    "R3g: the gate entry passes if the rule R4r of S5r holds for every class of the row records (plain cases within 0.05 "
    "in ln for 90 % and within 0.02 in the median, upper cases inside the bracket). The protocol names R4r and adds that the "
    "decisions of circuit and rule are reported.",
    "The crossing times of SPICE are raw data; they are checked through the ratios, the sides of the threshold and R4r.",
    "The hashes of the experiment files that I did not open are not checked.",
    "The seeded choice of the cells for the row checks is checked by number and class only: the protocol does not give its "
    "generator. `Three per family` are three jobs, a cell at one of the two conditions, among the transistor sizes that S5r "
    "did not hold; a first version of this check counted cells.",
    "Rows at the threshold: the two evaluations of a weight agree to about 1e-6 (interpolation of the stored curves, "
    "stopping rule of the node solution). A count may differ by as many rows as lie within 1e-5 of the threshold in the "
    "evaluation here; every such count is listed under counts_that_differ_by_a_row_at_the_threshold.",
]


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
def column_of(group: str) -> str:
    """Error column of a group `<encoding>|<read>|<target>`."""
    enc, read, _ = group.split("|")
    base = {"W14": "e14", "W15": "e15"}[enc]
    if read == "linear":
        return base
    return f"{base}_nl" if read == "nonlinear" else f"{base}|{read}"


def read_of(col: str):
    """Read law [V0_ref, beta] of an error column; None for the linear read."""
    if col in ("e14", "e15"):
        return None
    if col.endswith("_nl"):
        return [1.0, 0.0]
    v, b = re.fullmatch(r"e1[45]\|v([0-9.]+)_b([+-][0-9.]+)", col).groups()
    return [float(v), float(b)]


def selection_name(run: Path) -> tuple:
    """(baseline, form) of a selection."""
    f = run / "s6d.json"
    if f.is_file():
        d = S5R.load(f)
        return d["baseline"], d["form"]
    return "s5p", "-"


def signoff_of(folder: str, pairs: list) -> dict:
    """{(ks, col): [(budget, pair of tags)]} over the uses of the cells in the chosen pairs."""
    run = ROOT / folder
    state = S5R.load(run / "state.json")
    rows = S5R.load(run / f"confirm_r{state['selected_round']}.json")["rows"]
    uses = {}
    for q in pairs:
        col = column_of(q["group"])
        uses.setdefault((q["U"], col), set()).add((q["scenario"], f"{q['group']} U {q['U_node']}"))
        uses.setdefault((q["M"], col), set()).add((q["scenario"], f"{q['group']} M {q['U_node']}>{q['M_node']}"))
    out = {}
    for r in rows:
        want = uses.get((r["ks"], r["col"]), set())
        if any((r["scenario"], s) in want for s in r["slots"]):
            top = max(p["budget_sys_over_L"] for p in r["points"].values())
            out.setdefault((r["ks"], r["col"]), []).append((top, r["pair"].split(">")))
    return out


def check_plan(p: Part, x: dict) -> dict:
    cfg, plan, info, smoke = x["cfg"], x["plan"], x["info"], x["smoke"]
    p.tree("config_used.json = experiments/S6g_config.json", "config", S5R.load(ROOT / CONFIG), cfg, 0.0)
    want = {"segments": list(SEGMENT), "g_open_us": list(G_OPEN), "g_lower_us": G_LOWER, "rng_stream_lower": STREAM_LOWER,
            "grid": {"times": list(TIMES), "noise": "1"}, "bootstrap": {"replicates": 2000, "base_seed": 20261211},
            "main_arm": "m8|40"}
    p.tree("constants of the protocol against the config", "config", want, {k: cfg.get(k) for k in want}, 0.0)
    p.tree("constants of the protocol against the config", "criteria", {"q1_margin_pp": 0.5, "q2_tol_pp": 0.25},
           {k: cfg["criteria"][k] for k in ("q1_margin_pp", "q2_tol_pp")}, 0.0)
    p.exact("bootstrap as in S6a", "config", x["s6a_cfg"]["bootstrap"], cfg["bootstrap"])
    p.exact("run_info_init.json", "experiment", "S6g", info.get("experiment"))
    p.exact("run_info_init.json", "smoke", smoke, bool(info.get("smoke")))
    # selections
    folders = list(plan["selections"])
    p.exact("selections", "each named once", len(folders), len(set(folders)))
    names = {}
    for f in folders:
        guarded(p, f, lambda f=f: names.update({f: selection_name(ROOT / f)}))
        state = guarded(p, f"{f}/state.json", lambda f=f: S5R.load(ROOT / f / "state.json"), {})
        p.exact("selections", f"{f}: status", "confirmed", state.get("status"))
        if not smoke:
            p.true("selections", f"{f}: a main run of S6d", Path(f).name.startswith("S6d_") and "smoke" not in f)
    p.exact("selections", "distinct baselines and forms", len(folders), len(set(names.values())))
    if not smoke:
        x["report"]["selections"] = {f: "|".join(names.get(f, ("?", "?"))) for f in folders}
        p.true("selections", "one to four", 1 <= len(folders) <= 4)
    # pairs
    p.exact("sources of plan.json", "names", sorted(folders), sorted(plan["sources"]))
    pairs, sign = {}, {}
    for f in folders:
        stored = plan["sources"].get(f, [])
        chosen = guarded(p, f"{f}/decision_s5p.json",
                         lambda f=f: S5R.load(ROOT / f / "decision_s5p.json")["part_b"]["s5p"]["pairs"], [])
        if info.get("pairs") == "typical":                                 # one pair per scenario, target and baseline node
            kept = typical_ids(ROOT / f)
            chosen = [q for q in chosen if tuple(q[k] for k in ("scenario", "group", "U_node", "M_node")) in kept]
        mine = []
        for q in chosen:
            col = column_of(q["group"])
            mine.append({**{k: q[k] for k in ("scenario", "group", "U_node", "M_node", "U", "M", "r_cell")}, "col": col,
                         "cells": {s: S5R.cell_name(q[s], col) for s in ("U", "M")}})

        def ident(q):
            return " ".join(str(q.get(k)) for k in ("scenario", "group", "U_node", "M_node"))
        if smoke:                                                          # the protocol gives the number only
            p.exact("pairs of plan.json", f"{f}: number of a smoke run", cfg["smoke"]["pairs"], len(stored))
            keep = {ident(q) for q in stored}
            mine = [q for q in mine if ident(q) in keep]
        p.exact("pairs of plan.json", f"{f}: identities", sorted(map(ident, mine)), sorted(map(ident, stored)))
        p.tree("pairs of plan.json", f, {ident(q): q for q in mine}, {ident(q): q for q in stored})
        pairs[f] = mine
        for k, v in (guarded(p, f"{f}: sign-off records", lambda f=f, mine=mine: signoff_of(f, mine), {})).items():
            sign.setdefault(k, []).extend(v)
    # cells
    cells = {}
    for f in folders:
        for q in pairs[f]:
            for s in ("U", "M"):
                cells.setdefault(q["cells"][s], {"ks": q[s], "col": q["col"], "read": read_of(q["col"])})
    for cn, c in cells.items():
        recs = sign.get((c["ks"], c["col"]), [])
        if p.true("sign-off records of every cell", cn, bool(recs)):
            top = max(recs, key=lambda t: t[0])
            c["signoff"], c["b"] = top[1], top[0]
            ties = {tuple(r[1]) for r in recs if r[0] == top[0]}
            if len(ties) > 1:
                x["report"].setdefault("ties_of_the_largest_budget", []).append(cn)
        else:
            c["signoff"], c["b"] = None, None
    p.exact("cells of plan.json", "names", sorted(cells), sorted(plan["cells"]))
    p.tree("cells of plan.json", "cells", cells, plan["cells"])
    # units and jobs
    c5 = x["s5r_cfg"]
    datasets = list(x["env"].cfg4["datasets"])
    splits, seeds = list(c5["units"]["split_seeds"]), int(c5["units"]["device_seeds"])
    if smoke:
        datasets, splits, seeds = cfg["smoke"]["datasets"], cfg["smoke"]["split_seeds"], cfg["smoke"]["device_seeds"]
    units = [[d, s, k] for d in datasets for s in splits for k in range(seeds)]
    if not smoke:
        p.exact("units", "5 data sets, 10 splits, 6 device seeds", [5, 10, 6, 300], [len(datasets), len(splits), seeds,
                                                                                    len(units)])
    jobs = {}
    for cn, c in cells.items():
        key = N.parse_ks(c["ks"])
        hw = N.hw_name(N.hw_of(key))
        for cond in list(CONDITIONS) + [SIGNOFF]:
            pr = CONDITIONS.get(cond) or c["signoff"]
            if pr is None:
                continue
            name = f"{cond}__{cn}"
            jobs[name] = {"name": name, "cell": cn, "condition": cond, "ks": c["ks"], "key": list(key), "node": key[1],
                          "col": c["col"], "read": c["read"], "top": S5R.top_of(c["col"]), "n": 2000, "pair": pr,
                          "pool_p": f"{hw}@{pr[0]}", "instrument": f"{hw}@{pr[1]}", "units": units,
                          "replicas": c5["replicas"]}
    p.exact("replicas", "config of S5r", 1024, c5["replicas"])
    stored = {j["name"]: j for j in plan["jobs"]}
    p.exact("jobs of plan.json", "number", len(jobs), len(plan["jobs"]))
    p.exact("jobs of plan.json", "names", sorted(jobs), sorted(stored))
    for name in sorted(set(jobs) & set(stored)):
        p.tree("jobs of plan.json", f"jobs/{name}", jobs[name], stored[name], 0.0)
    # pools and instruments that the jobs need
    need_p = {n for j in jobs.values() for n in (j["pool_p"], j["instrument"])}
    need_i = {j["instrument"] for j in jobs.values() if j["condition"] != SIGNOFF}
    hw_of = {}
    for j in jobs.values():
        for n in (j["pool_p"], j["instrument"]):
            hw_of[n] = [list(N.hw_of(N.parse_ks(j["ks"]))), n.split("@")[1]]
    for kind, need in (("pools", need_p), ("instruments", need_i)):
        p.exact(f"{kind} of plan.json", "names", sorted(need), sorted(plan[kind]))
        for n in sorted(need & set(plan[kind])):
            p.exact(f"{kind} of plan.json", f"{n}: hardware and tag", hw_of[n], [plan[kind][n]["hw"], plan[kind][n]["tag"]])
    build = {k: sum(v.get("file") is None for v in plan[k].values()) for k in ("pools", "instruments")}
    totals = {"pairs": {f: len(q) for f, q in pairs.items()}, "cells": len(cells), "jobs": len(jobs), "pools": len(need_p),
              "instruments": len(need_i), "pools_to_build": build["pools"], "instruments_to_build": build["instruments"],
              "row_checks": len(plan["rows"])}
    p.tree("totals", "plan.json", totals, plan["totals"], 0.0)
    p.tree("totals", "run_info_init.json", totals, info["totals"], 0.0)
    # row checks
    rc, by = cfg["row_check"], {"U": set(), "M": set()}
    p.exact("row checks", "each named once", len(plan["rows"]), len(set(plan["rows"])))
    for name in plan["rows"]:
        j = jobs.get(name)
        if p.true("row checks", f"{name}: a job of the run", j is not None):
            p.true("row checks", f"{name}: condition of the plan", j["condition"] in rc["conditions"])
            by[j["ks"][0]].add(j["cell"])
            if not smoke:
                p.true("row checks", f"{name}: a cell that S5r did not hold", j["cell"] not in x["s5r_cells"])
    new = {s: {j["cell"] for j in jobs.values() if j["ks"][0] == s and j["cell"] not in x["s5r_cells"]} for s in by}
    for s in by:
        # the plan draws jobs (a cell at one of the two conditions) among the transistor sizes that S5r did not hold
        pick = [n for n, j in jobs.items() if j["ks"][0] == s and j["condition"] in rc["conditions"] and (smoke or j["ks"] not in x["s5r_sizes"])]
        n = cfg["smoke"]["row_checks"] if smoke else min(rc["new_cells_per_family"], len(pick))
        p.exact("row checks", f"jobs of the family {s}", n, sum(jobs[r]["ks"][0] == s for r in plan["rows"] if r in jobs))
    x["report"]["cells_that_S5r_did_not_hold"] = {s: len(v) for s, v in new.items()}
    return {"pairs": pairs, "names": names, "cells": cells, "jobs": jobs, "units": units}


# ================================================================================================ files
def file_of(x: dict, kind: str, name: str):
    """The file of a pool or an instrument: that of the plan, or the one that the run has built."""
    e = x["plan"][kind].get(name, {})
    return ROOT / e["file"] if e.get("file") else x["run"] / kind / f"{name}.npz"


def same_arrays(a: Path, b: Path) -> bool:
    with np.load(a, allow_pickle=False) as p, np.load(b, allow_pickle=False) as q:
        return sorted(p.files) == sorted(q.files) and all(np.array_equal(p[k], q[k], equal_nan=p[k].dtype.kind == "f")
                                                          for k in p.files)


def check_files(p: Part, x: dict, chosen: dict, results: dict) -> list:
    """Hashes; returns the input files that have changed (R5g)."""
    cfg, plan, changed = x["cfg"], x["plan"], []
    p.true("input files", "the decision of every selection is an input",
           all(f"{f}/decision_s5p.json" in plan["inputs"] for f in plan["selections"]))
    for f, h in sorted(plan["inputs"].items()):
        now = S5R.sha256_of(ROOT / f) if (ROOT / f).is_file() else None
        if not p.exact("input files: SHA-256 now = at init", f, now, h):
            changed.append(f)
    for f, h in sorted(x["info"].get("sha256", {}).items()):
        if Path(f).stem not in NOT_READ:
            p.exact("code and configuration files: SHA-256 now = at init", f,
                    S5R.sha256_of(ROOT / f) if (ROOT / f).is_file() else None, h)
    sha = {}
    for kind, sources in (("pools", cfg["pool_sources"]), ("instruments", cfg["instrument_sources"])):
        folders = list(sources) + [f for f in plan["selections"] if f not in sources]
        for name, e in sorted(plan[kind].items()):
            f = file_of(x, kind, name)
            now = S5R.sha256_of(f) if f.is_file() else None
            sha[(kind, name)] = now
            if not p.true(f"{kind}: file exists", name, now is not None):
                continue
            rec_file = f.with_suffix(".json")
            rec = S5R.load(rec_file) if rec_file.is_file() else {}
            p.exact(f"{kind}: SHA-256 of the file = its record", name, now, rec.get("sha256"))
            if e.get("file"):
                p.exact(f"{kind}: SHA-256 of the file = plan.json", name, now, e.get("sha256"))
                held = [s for s in folders if (ROOT / s / kind / f"{name}.npz").is_file()]
                here = str(Path(e["file"]).parent.parent)
                if p.true(f"{kind}: file in a source folder", name, here in held) and held[0] != here:
                    p.true(f"{kind}: same arrays as in the first source folder", name,
                           same_arrays(f, ROOT / held[0] / kind / f"{name}.npz"))
            else:
                p.exact(f"{kind} of the run: record", f"{name}: hardware and tag", [e["hw"], e["tag"]],
                        [rec.get("hw"), rec.get("tag")])
                p.true(f"{kind} of the run: record", f"{name}: not in a source folder before",
                       not any((ROOT / s / kind / f"{name}.npz").is_file() for s in sources))
            if kind == "pools" and not e.get("file"):
                p.exact("pools of the run: record", f"{name}: instances", 2000, rec.get("n"))
                nom = rec.get("nominal", {})
                for t in ("L6T", "UINV"):
                    p.close("pools of the run: nominal switching point = model (V)", f"{name}/{t}", nom.get(f"model_{t}"),
                            nom.get(t), 1e-6)
    for name, r in sorted(results.items()):
        j, w = chosen["jobs"][name], f"jobs/{name}"
        ideal = j["condition"] == SIGNOFF
        pairs = [("pool_p", "sha_p", "pools", j["pool_p"])]
        pairs.append(("pool_r", "sha_r", "pools", j["instrument"]) if ideal else
                     ("instrument", "sha_instrument", "instruments", j["instrument"]))
        for file_key, sha_key, kind, n in pairs:
            p.exact("files named in the job file", f"{w}/{sha_key}", sha.get((kind, n)), r.get(sha_key))
            stored, want = str(r.get(file_key)), file_of(x, kind, n)
            ok = (ROOT / stored).resolve() == want.resolve() or \
                (plan[kind].get(n, {}).get("file") is None and stored.endswith(f"/{kind}/{n}.npz"))
            p.true("files named in the job file", f"{w}/{file_key}", ok)
        if not ideal:
            p.exact("files named in the job file", f"{w}/sha_pool_r", sha.get(("pools", j["instrument"])),
                    r.get("sha_pool_r"))
    return changed


# ================================================================================================ job files
def arms_of(condition: str) -> tuple:
    return ARMS_IDEAL if condition == SIGNOFF else ARMS


def check_job_files(p: Part, jobs: dict, results: dict, on_disk: list) -> dict:
    p.true("job files of the run folder", "jobs/: only jobs of the plan", set(on_disk) <= set(jobs))
    gate = {"values": 0, "failed": []}
    for name, r in sorted(results.items()):
        guarded(p, f"jobs/{name}", lambda: one_job_file(p, name, jobs[name], r, gate))
    return gate


def one_job_file(p: Part, name: str, j: dict, r: dict, gate: dict) -> None:
    w = f"jobs/{name}"
    for k in ("name", "cell", "condition", "ks", "col", "read", "node", "pair", "top", "n", "units"):
        p.exact("fields of the job file = plan", f"{w}/{k}", j[k], r.get(k))
    p.exact("fields of the job file = plan", f"{w}/times", list(TIMES), r.get("times"))
    arms, shape = arms_of(j["condition"]), (len(j["units"]), len(TIMES))
    c = {}
    for k in WHAT:
        p.exact("arms of the job file", f"{w}/{k}", sorted(arms), sorted(r[k]))
        for a in arms:
            v = np.asarray(r[k].get(a, []))
            if not p.true("shape and type of the counts", f"{w}/{k}/{a}", v.shape == shape and v.dtype.kind in "iu"):
                return
            c[k, a] = v
    nt, cr = np.asarray(r["n_test"]), np.asarray(r["c_ref"])
    if not p.true("shape and type of the counts", f"{w}/n_test, c_ref", nt.shape == cr.shape == (shape[0],)):
        return
    q = "relations between the stored counts"
    for a in arms:
        cor, chg, mat = (c[k, a] for k in WHAT)
        p.true(q, f"{w}/{a}: 0 <= correct, changed <= n_test",
               np.all((cor >= 0) & (cor <= nt[:, None]) & (chg >= 0) & (chg <= nt[:, None])))
        p.true(q, f"{w}/{a}: |correct - c_ref| <= changed", np.all(np.abs(cor - cr[:, None]) <= chg))
        s, b = a.split("|")
        p.true(q, f"{w}/{a}: matched <= matched with ideal sensing", np.all(mat <= c["matched", f"ideal|{b}"]))
    for lo, hi in zip(STORED, STORED[1:] + (BYPASS,)):                      # same draws: a larger G_open loses no row
        a, b = f"ideal|{lo}", f"ideal|{hi}"
        p.true(q, f"{w}: matched {a} <= {b}", np.all(c["matched", a] <= c["matched", b]))
        same = c["matched", a] == c["matched", b]
        for k in ("correct", "changed"):
            p.true(q, f"{w}: {k} of {a} and {b} the same where no row is lost", np.all((c[k, a] == c[k, b])[same]))
    # R2g: five device seeds of one split, correct and changed at both times
    first = j["units"][0][1]
    n = 2 * len(TIMES) * sum(u[1] == first and u[2] < 5 for u in j["units"])
    rec = r.get("r2g") or {}
    p.tree("record R2g of the job file", f"{w}/r2g", {"values": n, "differ": 0, "pass": True}, rec, 0.0)
    gate["values"] += int(rec.get("values", 0))
    if not rec.get("pass"):
        gate["failed"].append(name)


def check_r1g(p: Part, x: dict, jobs: dict, results: dict) -> dict:
    """The arms with the bypass against S6a. Input remap or linear read: both times, the gate entry. Supply node with a
    nonlinear read: t0 only, where a = 1 and both supply rules give V = D (not part of the gate)."""
    gate, extra = {"jobs": 0, "values": 0, "pass": True}, {"jobs": 0, "values": 0}
    p.exact("run of S6a", "gate and check", [True, True], [bool(x["s6a_dec"]["gate"].get("pass")),
                                                           bool(x["s6a_check"].get("pass"))])
    for name, r in sorted(results.items()):
        j, f = jobs[name], ROOT / x["cfg"]["s6a_run"] / "jobs" / f"{name}.json"
        rec = r.get("r1g") or {}
        if j["condition"] == SIGNOFF or not f.is_file():
            p.exact("record R1g of the job file", f"jobs/{name}: no job of S6a", 0, rec.get("values"))
            continue

        def one():
            old = S5R.load(f)
            at = {tuple(u): i for i, u in enumerate(old["units"])}
            ix = np.array([at[tuple(u)] for u in j["units"]])
            ti = [old["grid"]["times"].index(t) for t in TIMES]

            def of_s6a(v):
                return np.asarray(v)[ix][:, ti, old["grid"]["noise"].index("1")]
            changed_rule = j["node"] == "supply" and j["read"] is not None
            nt = 1 if changed_rule else len(TIMES)
            n0, d0 = p.compared, p.differ
            for a, b in zip(SENSING, ("is",) + tuple(SEGMENT)):
                for k in ("correct", "changed"):
                    p.counts(f"{k} of the bypass = S6a" + (" (supply node, t0)" if changed_rule else ""),
                             f"jobs/{name}/{a}", of_s6a(old[k][b])[:, :nt], np.asarray(r[k][f"{a}|{BYPASS}"])[:, :nt])
            n, d = p.compared - n0, p.differ - d0
            for a in SENSING:
                m = of_s6a(old["matched"]) - (0 if a == "ideal" else of_s6a(old["removed"][a]))
                p.counts("matched of the bypass = S6a" + (" (supply node, t0)" if changed_rule else ""), f"jobs/{name}/{a}",
                         m[:, :nt], np.asarray(r["matched"][f"{a}|{BYPASS}"])[:, :nt])
            for k in ("n_test", "c_ref"):
                p.counts(f"{k} = S6a", f"jobs/{name}", np.asarray(old[k])[ix], np.asarray(r[k]))
            if changed_rule:
                extra["jobs"] += 1
                extra["values"] += n
                p.exact("record R1g of the job file", f"jobs/{name}: another supply rule", 0, rec.get("values"))
                return
            same = all(old[k] == r.get(k) for k in ("sha_p", "sha_instrument", "sha_pool_r"))
            p.true("files of the job = those of S6a", f"jobs/{name}", same)
            p.tree("record R1g of the job file", f"jobs/{name}/r1g", {"values": n, "differ": d, "same_files": same,
                                                                      "pass": d == 0 and same}, rec, 0.0)
            gate["jobs"] += 1
            gate["values"] += n
            gate["pass"] &= d == 0 and same
        guarded(p, f"jobs/{name}", one)
    x["report"]["R1g_supply_node_at_t0"] = extra
    return gate


# ================================================================================================ the cell
def root_of(fn, lo: np.ndarray, hi: np.ndarray, tol: float, steps: int = 80) -> np.ndarray:
    """Root of a function that falls from lo to hi (Chandrupatla's method on arrays); fn(v, k): values at v for the
    entries k. An end is returned where the sign does not change."""
    k_all = np.arange(lo.size)
    out = np.empty(lo.size)
    f_lo, f_hi = fn(lo, k_all), fn(hi, k_all)
    out[f_lo <= 0] = lo[f_lo <= 0]
    up = (f_lo > 0) & (f_hi >= 0)
    out[up] = hi[up]
    k = np.flatnonzero((f_lo > 0) & (f_hi < 0))
    a, b, fa, fb = hi[k], lo[k], f_hi[k], f_lo[k]                          # b: newest point, a: other side, c: previous
    c, fc = a.copy(), fa.copy()
    t = np.full(k.size, 0.5)
    for _ in range(steps):
        if k.size == 0:
            break
        v = a + t * (b - a)
        fv = fn(v, k)
        same = np.sign(fv) == np.sign(fa)
        c, fc = np.where(same, a, b), np.where(same, fa, fb)
        b, fb = np.where(same, b, a), np.where(same, fb, fa)
        a, fa = v, fv
        best, width = np.where(np.abs(fa) < np.abs(fb), a, b), np.abs(b - a)
        done = (width < tol) | (fa == 0)
        out[k[done]] = best[done]
        go = ~done
        k, a, b, c, fa, fb, fc, width = (q[go] for q in (k, a, b, c, fa, fb, fc, width))
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            xi, phi = (a - b) / (c - b), (fa - fb) / (fc - fb)
            inverse = (phi ** 2 < xi) & ((1 - phi) ** 2 < 1 - xi)
            t = np.where(inverse, fa / (fb - fa) * fc / (fb - fc) + (c - a) / (b - a) * fa / (fc - fa) * fb / (fc - fb),
                         0.5)
        edge = 0.5 * tol / np.maximum(width, 1e-300)
        t = np.clip(np.where(np.isfinite(t), t, 0.5), edge, 1 - edge)
    out[k] = 0.5 * (a + b)
    return out


def sinh_read(v, v0):
    return v0 * np.sinh(v / v0)


class Cell:
    """One job: programming on the pool of P, reading on the instrument of R (or on its pool, for ideal sensing)."""

    def __init__(self, env, job: dict, pool_p: Path, at_r: Path, leakage: bool):
        cfg_c = N.cell_cfg_of(env.cfg4, env.e3b, N.parse_ks(job["ks"]), job["n"])
        inst = E4.Instrument.load(at_r) if leakage else N.load_pools(at_r)
        self.p = E4.CellModel(N.load_pools(pool_p), cfg_c, N.DESIGN, "6T2M")
        self.r = E4.CellModel(inst, cfg_c, N.DESIGN, "6T2M")
        self.d, self.g_lo, self.dg = float(self.p.d_v), self.p.g_lo, self.p.g_hi - self.p.g_lo
        self.remap, self.read = job["node"] == "dac_remap", job["read"]
        if leakage:
            self.surf, self.chain = inst.surfaces[N.DESIGN], (inst.chains["L6T"], inst.chains["UINV"])
            self.w0 = self.chain[0].w0()
            if abs(self.w0 - self.chain[1].w0()) > 1e-15:
                raise ValueError("the two chains have different nominal pull-downs")

    def v0(self, g_us):
        """Curvature of the read of a device whose level is g_us (uS)."""
        return None if self.read is None else self.read[0] * (np.asarray(g_us, float) / G_REF) ** self.read[1]

    def supply(self, a: float) -> float:
        """PCM voltage of the nominal branch at the switching point after the drift factor a."""
        if self.remap:
            return self.d
        if self.read is None:
            return self.d / a
        v = self.read[0]
        return v * math.asinh(math.sinh(self.d / v) / a)

    def factor(self, a: float) -> float:
        """Factor of the input map."""
        return a if self.remap else 1.0

    def data_line(self, cm, x, m: float):
        """Data-line voltage of an input x: the nominal lower divider conducts m D G(x)."""
        i = m * self.d * (self.g_lo + np.asarray(x, float) * self.dg) * 1e-6
        return np.interp(np.log(i), cm.map_curve.ln_i, cm.map_curve.vg)

    def program(self, theta, kind, idx):
        """Conductance (uS, chord at D) after the threshold verify at P."""
        line, g = self.data_line(self.p, theta, 1.0), np.empty(theta.shape)
        for kd in (0, 1):
            k = np.flatnonzero(kind == kd)
            pool = self.p.pool[kd]
            v = self.d - (pool.v_sp[idx[k]] - self.p.v_sp_nom[kd])
            with np.errstate(all="ignore"):
                if self.read is None:
                    chord = v
                else:
                    v0 = self.v0(self.g_lo + theta[k] * self.dg)
                    chord = self.d * sinh_read(v, v0) / sinh_read(self.d, v0)
                got = pool.i_at(idx[k], line[k]) / chord * 1e6
            g[k] = np.clip(np.where(np.isfinite(got), got, self.p.g_max), 0.0, self.p.g_max)
        return g

    def pcm_current(self, g_us, v, v0):
        """Current (A) of a device of the chord conductance g_us at the voltage v."""
        if v0 is None:
            return g_us * 1e-6 * v
        return g_us * 1e-6 * self.d * sinh_read(v, v0) / sinh_read(self.d, v0)

    def switching_current(self, kd: int, idx, g_us, v0, a: float):
        pool = self.r.pool[kd]
        return self.pcm_current(g_us, self.supply(a) - (pool.v_sp[idx] - self.r.v_sp_nom[kd]), v0)

    def bound(self, kd: int, idx, g_us, v0, a: float):
        """Input-referred bound at R."""
        cur = self.switching_current(kd, idx, g_us, v0, a)
        v = self.r.pool[kd].v_at(idx, cur)
        inside = np.isfinite(v)
        x = (self.r.map_curve.i_at(np.where(inside, v, 0.0)) / (self.factor(a) * self.d) * 1e6 - self.g_lo) / self.dg
        return np.where(inside, np.clip(x, -X_NONE, X_NONE), np.where(v > 0, X_NONE, -X_NONE))

    def bounds(self, theta, kind, idx, g_us, a: float):
        x, v0 = np.empty(theta.shape), self.v0(self.g_lo + theta * self.dg)
        for kd in (0, 1):
            k = np.flatnonzero(kind == kd)
            x[k] = self.bound(kd, idx[k], g_us[k], None if v0 is None else v0[k], a)
        return x

    def weight(self, kd: int, idx, g_us, v0, x, a: float):
        """Weight of matched bounds: divider node between PCM and divider of the instance, then its inverter (upper
        bound) and its pull-down."""
        if idx.size == 0:
            return np.zeros(0)
        pool = self.r.pool[kd]
        v_sp = pool.v_sp[idx]
        i_k = pool.i_at(idx, self.data_line(self.r, x, self.factor(a)))
        ln_i, grid = np.log(i_k), self.surf.vg
        gate = root_of(lambda v, k: ln_i[k] - np.log(self.surf.current(v, v_sp[k])), np.full(idx.size, grid[0]),
                       np.full(idx.size, grid[-1]), 1e-12)
        scale = i_k / self.surf.current(gate, v_sp)
        top = self.r.v_sp_nom[kd] + self.supply(a)

        def balance(v, k):
            return self.pcm_current(g_us[k], top - v, None if v0 is None else v0[k]) \
                - scale[k] * self.surf.current(gate[k], v)
        node = root_of(balance, np.zeros(idx.size), np.full(idx.size, top), 1e-13)
        return self.chain[kd].w(idx, self.chain[kd].gate(idx, node))

    def off(self, kd: int, idx):
        return self.chain[kd].w(idx, np.zeros(idx.size))


# ================================================================================================ the forests
def matches(x: np.ndarray, rows, bound: np.ndarray) -> np.ndarray:
    """(samples, rows): no constraint violated; lower: x > bound, upper: x <= bound."""
    v = x[:, rows.cons_feat]
    bad = np.where(rows.cons_kind[None, :] == 0, v <= bound[None, :], v > bound[None, :])
    out = np.ones((x.shape[0], rows.row_start.size), dtype=bool)
    has = np.flatnonzero(rows.row_ncons > 0)
    out[:, has] = ~np.logical_or.reduceat(bad, rows.row_start[has], axis=1)
    return out


class FreeLower:
    """The lower bounds without a constraint of one unit, in the order row, feature, with their own draws."""

    def __init__(self, env, u, ds: str, split: int, seed: int):
        self.shape = (u.rows.row_start.size, u.x.shape[1])
        used = np.zeros(self.shape, dtype=bool)
        lo = u.rows.cons_kind == 0
        used[u.rows.cons_row[lo], u.rows.cons_feat[lo]] = True
        self.row, self.feat = np.nonzero(~used)
        rng = np.random.default_rng([env.cfg4["base_seed"], env.names.index(ds), split, seed, STREAM_LOWER])
        self.idx = rng.integers(1, 2001, self.row.size)
        z = rng.standard_normal(self.row.size)
        self.written = apply_programming_noise(np.full(z.size, G_LOWER), z, env.p)


class Segments:
    """Sums per segment of 8 cells, and the segments of 16 cells and the undivided row built from them."""

    def __init__(self, n_feat: int, w0: float):
        self.n8, self.w0 = math.ceil(n_feat / 8), w0
        self.of = np.arange(n_feat) // 8
        size = np.bincount(self.of)
        self.join = {"m8": np.arange(self.n8), "m16": np.arange(self.n8) // 2, "row": np.zeros(self.n8, dtype=int)}
        self.cells = {a: np.bincount(g, weights=size) for a, g in self.join.items()}

    def per(self, n: int, at: np.ndarray, feat: np.ndarray, w: np.ndarray) -> np.ndarray:
        """(n, segments of 8) sums of w for the entries at (matched pair or row) and feature."""
        return np.bincount(at * self.n8 + self.of[feat], weights=w, minlength=n * self.n8).reshape(n, self.n8)

    def mismatch(self, arm: str, above: np.ndarray) -> np.ndarray:
        """above: sums of (weight - w0). True where a segment reaches 1 + (2 m - 1) w0."""
        g, m = self.join[arm], self.cells[arm]
        s = np.stack([above[:, g == i].sum(axis=1) for i in range(m.size)], axis=1)
        return (s + 2 * m * self.w0 >= 1.0 + (2 * m - 1) * self.w0).any(axis=1)

    def at_edge(self, arm: str, above: np.ndarray) -> np.ndarray:
        """True where the largest segment of a pair lies within EDGE of the threshold, on either side."""
        g, m = self.join[arm], self.cells[arm]
        s = np.stack([above[:, g == i].sum(axis=1) for i in range(m.size)], axis=1)
        limit = 1.0 + (2 * m - 1) * self.w0
        return np.abs(((s + 2 * m * self.w0) / limit).max(axis=1) - 1.0) <= EDGE


class UnitState:
    """One unit at one time in one cell: the matched pairs and the weights of the constrained bounds."""

    def __init__(self, cell: Cell, u, g_prog, pcm, leakage: bool):
        self.cell, self.u, self.a = cell, u, pcm.a_hat
        rows = u.rows
        self.g = pcm.now(g_prog)
        self.x_b = cell.bounds(u.theta, u.kind, u.idx, self.g, self.a)
        self.match = matches(u.x, rows, np.where(u.analog, self.x_b, X_NONE))
        self.s, self.r = np.nonzero(self.match)
        if not leakage:
            return
        self.seg = Segments(u.x.shape[1], cell.w0)
        self.no = np.full(self.match.shape, -1)
        self.no[self.s, self.r] = np.arange(self.s.size)
        ka = np.flatnonzero(u.analog)
        ss, kk = np.nonzero(self.match[:, rows.cons_row[ka]])
        self.ss, self.kk = ss, ka[kk]
        self.w = self.weights()
        self.entry = self.no[self.ss, rows.cons_row[self.kk]]
        self.above = self.seg.per(self.s.size, self.entry, rows.cons_feat[self.kk], self.w - cell.w0)

    def weights(self) -> np.ndarray:
        u, c, kk = self.u, self.cell, self.kk
        x = u.x[self.ss, u.rows.cons_feat[kk]]
        far = (u.kind[kk] == 1) & (self.x_b[kk] - x > FAR)
        w = np.full(kk.size, np.nan)
        w[far] = c.off(1, u.idx[kk[far]])
        for kd in (0, 1):
            e = np.flatnonzero((u.kind[kk] == kd) & ~far)
            k = kk[e]
            w[e] = c.weight(kd, u.idx[k], self.g[k], None if c.read is None else c.v0(c.g_lo + u.theta[k] * c.dg), x[e],
                            self.a)
        if not np.all(np.isfinite(w)):
            raise ValueError("a weight of a matched bound is not finite")
        return w

    def count(self, keep=None) -> tuple:
        ma = self.match
        if keep is not None:
            ma = np.zeros(self.match.shape, dtype=bool)
            ma[self.s[keep], self.r[keep]] = True
        pred = S5R.predict(ma, self.u.rows, self.u.classes)
        return (int(np.sum(pred == self.u.y)), int(np.sum(pred != self.u.ref_own)),
                int(self.s.size if keep is None else keep.sum()))


def lower_readings(cell: Cell, drift: str) -> dict:
    """{name: (drift factor, conductance of the curvature)}; the first one is compared with the stored counts."""
    other = {"uniform": "replica", "replica": "uniform"}[drift]
    out = {drift: (drift, cell.g_lo), other: (other, cell.g_lo)}
    if cell.read is not None and cell.read[1] != 0:
        out[f"{drift}, V0 at {G_LOWER:g} uS"] = (drift, G_LOWER)
    return out


def evaluate(cell: Cell, st: UnitState, up, low: FreeLower, tl: str, env, leakage: bool, drift: str) -> dict:
    """{reading: {arm: (correct, changed, matched)}}; the arms that do not depend on the reading are in the first one."""
    u, a, n = st.u, st.a, st.s.size
    st.edge = {}
    out = {f"ideal|{BYPASS}": st.count()}
    readings, res, low_row = {}, {}, {}
    if leakage:
        for arm in SEGMENT:
            out[f"{arm}|{BYPASS}"] = st.count(~st.seg.mismatch(arm, st.above))
            st.edge[f"{arm}|{BYPASS}"] = int(st.seg.at_edge(arm, st.above).sum())
        readings = lower_readings(cell, drift)
        for name, (f, g_law) in readings.items():
            now = low.written * (a if f == "replica" else env.a_unif(tl))
            v0 = None if cell.read is None else np.full(low.idx.size, float(cell.v0(g_law)))
            w = cell.weight(0, low.idx, now, v0, np.zeros(low.idx.size), a)
            if not np.all(np.isfinite(w)):
                raise ValueError("a weight of a stored lower bound is not finite")
            low_row[name] = st.seg.per(low.shape[0], low.row, low.feat, w - cell.w0)
            res[name] = {}
        off = cell.off(1, up.idx) - cell.w0
        off_row = st.seg.per(up.shape[0], up.row, up.feat, off)
    pool = cell.r.pool[1]
    reach = pool.i_at(up.idx, np.full(up.idx.size, float(cell.data_line(cell.r, 1.0 + FAR + 1e-6, cell.factor(a)))))
    for g, tag in zip(G_OPEN, STORED):
        now = up.conductance(g, tl, "window")
        v0 = None if cell.read is None else np.full(up.idx.size, float(cell.v0(g)))
        close = np.flatnonzero(cell.switching_current(1, up.idx, now, v0, a) <= reach)     # within 3 LSB of the input 1
        grid, number = np.full(up.shape, np.inf), np.full(up.shape, -1)
        grid[up.row[close], up.feat[close]] = cell.bound(1, up.idx[close], now[close],
                                                         None if v0 is None else v0[close], a)
        number[up.row[close], up.feat[close]] = close
        rows_hit = np.zeros(up.shape[0], dtype=bool)
        rows_hit[up.row[close]] = True
        q = np.flatnonzero(rows_hit[st.r])                                 # pairs whose row holds such a bound
        xs, b = u.x[st.s[q]], grid[st.r[q]]
        keep = np.ones(n, dtype=bool)
        keep[q] = ~(xs > b).any(axis=1)
        out[f"ideal|{tag}"] = st.count(keep)
        if not leakage:
            continue
        pp, ff = np.nonzero(np.isfinite(b) & ~(b - xs > FAR) & keep[q][:, None])
        k = number[st.r[q[pp]], ff]
        w = cell.weight(1, up.idx[k], now[k], None if v0 is None else v0[k], xs[pp, ff], a)
        if not np.all(np.isfinite(w)):
            raise ValueError("a weight of a stored upper bound is not finite")
        above = st.above + off_row[st.r] + st.seg.per(n, q[pp], ff, w - cell.w0 - off[k])
        for name in readings:
            total = above + low_row[name][st.r]
            for arm in SEGMENT:
                res[name][f"{arm}|{tag}"] = st.count(keep & ~st.seg.mismatch(arm, total))
                if name == drift:
                    st.edge[f"{arm}|{tag}"] = int((keep & st.seg.at_edge(arm, total)).sum())
    if not res:
        return {drift: out}
    res[drift] = {**out, **res[drift]}
    return res


def marks_of(j: dict) -> list:
    k = N.parse_ks(j["ks"])
    tied = abs(0.42 * math.sqrt(k[3]) - k[5]) < 1e-3 and abs(0.15 * math.sqrt(k[3]) - k[6]) < 1e-3
    law = "linear" if j["read"] is None else ("nonlinear" if j["read"][1] == 0 else "nonlinear, beta")
    leak = j["condition"] != SIGNOFF
    return [("node, law, sensing", j["node"], law, leak), ("condition", j["condition"]), ("family", j["ks"][0], leak),
            ("baseline with its own pull-down", j["ks"][0] == "U" and not tied, leak), ("encoding", j["top"], leak),
            ("read", json.dumps(j["read"])), ("cell", j["cell"]), ("condition and node", j["condition"], j["node"])]


def choose_jobs(jobs: dict, n: int) -> list:
    """Seeded choice: always the job that brings most new marks, in the order of marks_of."""
    names = sorted(jobs)
    order = [names[i] for i in np.random.default_rng([SEED, 1]).permutation(len(names))]
    if n >= len(order):
        return names
    seen, out = set(), []
    while len(out) < n:
        best = max((q for q in order if q not in out), key=lambda q: tuple(m not in seen for m in marks_of(jobs[q])))
        seen.update(marks_of(jobs[best]))
        out.append(best)
    return out


def check_counts(p: Part, x: dict, chosen: dict, results: dict, n_jobs: int, n_units: int, drift: str) -> dict:
    env, cache, jobs = x["env"], x["cache"], chosen["jobs"]
    done, other = [], {}
    low_info = {"stored": 0, "violated_at_the_input_0": 0, "largest_bound_lsb": -math.inf}
    for name in choose_jobs({k: jobs[k] for k in results}, n_jobs):
        job, r, t0 = jobs[name], results[name], time.time()
        leakage = job["condition"] != SIGNOFF
        sel = S6A.choose_units(job["units"], n_units, sorted(jobs).index(name))

        def one():
            pool_p, at_r = file_of(x, "pools", job["pool_p"]), \
                file_of(x, "instruments" if leakage else "pools", job["instrument"])
            cell = Cell(env, job, pool_p, at_r, leakage)
            if leakage:
                p.true("pools inside the instrument = pool of the read point", f"jobs/{name}",
                       S5R.same_pools(at_r, file_of(x, "pools", job["instrument"])))
            for i in sel:
                ds, split, seed = job["units"][i]
                key = (ds, split, seed, job["n"], job["replicas"], job["top"])
                u, w = cache.unit(*key), f"jobs/{name}/{ds}|{split}|{seed}"
                up = S6C.Free(env, u, ds, split, seed)
                low = FreeLower(env, u, ds, split, seed)
                g_prog = cell.program(u.theta, u.kind, u.idx)
                p.exact("n_test", w, int(u.y.size), r["n_test"][i])
                p.exact("c_ref", w, int(np.sum(u.ref_own == u.y)), r["c_ref"][i])
                for ti, tl in enumerate(TIMES):
                    pcm = cache.pcm_of(key, u, "1", tl, None)
                    if not cell.remap and cell.read is not None:
                        p.close("supply voltage of the replica rule against a bisection (V)", f"{w}/{tl}",
                                OWN_LAW.v_star(cell.d, pcm.a_hat, cell.read[0]), cell.supply(pcm.a_hat), 1e-12)
                    st = UnitState(cell, u, g_prog, pcm, leakage)
                    mine = evaluate(cell, st, up, low, tl, env, leakage, drift)
                    rule = "supply node, nonlinear" if not cell.remap and cell.read is not None else "other cells"
                    for arm, v in mine[drift].items():
                        for q, what in enumerate(WHAT):
                            got = r[what][arm][i][ti]
                            if v[q] != got and abs(v[q] - got) <= st.edge.get(arm, 0):
                                x["report"].setdefault("counts_that_differ_by_a_row_at_the_threshold", []).append(
                                    {"at": f"{w}/{tl}/{arm}", "count": what, "recomputed": v[q], "stored": got,
                                     "rows_at_the_threshold": st.edge[arm]})
                                got = v[q]
                            p.exact(f"{what}, {arm}, {rule}", f"{w}/{tl}", v[q], got)
                    for reading in mine:
                        o = other.setdefault(reading, {"counts": 0, "differ": 0, "correct_or_changed_that_differ": 0,
                                                       "largest_change_of_accuracy_pp": 0.0, "differ_from_the_first_reading": 0,
                                                       "largest_change_against_the_first_reading_pp": 0.0, "where": []})
                        for arm, v in mine[reading].items():
                            if arm.startswith("ideal") or arm.endswith(BYPASS):
                                continue
                            first = mine[drift][arm]
                            o["differ_from_the_first_reading"] += sum(int(a != b) for a, b in zip(v, first))
                            o["largest_change_against_the_first_reading_pp"] = max(
                                o["largest_change_against_the_first_reading_pp"], 100.0 * abs(v[0] - first[0]) / u.y.size)
                            s = tuple(r[what][arm][i][ti] for what in WHAT)
                            o["counts"] += 3
                            o["differ"] += sum(int(a != b) for a, b in zip(v, s))
                            o["correct_or_changed_that_differ"] += sum(int(a != b) for a, b in zip(v[:2], s[:2]))
                            o["largest_change_of_accuracy_pp"] = max(o["largest_change_of_accuracy_pp"],
                                                                     100.0 * abs(v[0] - s[0]) / u.y.size)
                            if v != s and len(o["where"]) < 12:
                                o["where"].append({"at": f"{name}/{ds}|{split}|{seed}/{tl}/{arm}", "recomputed": v,
                                                   "stored": s})
                    if leakage:
                        now = low.written * (env.a_unif(tl) if drift == "uniform" else pcm.a_hat)
                        v0 = None if cell.read is None else np.full(low.idx.size, float(cell.v0(cell.g_lo)))
                        xb = cell.bound(0, low.idx, now, v0, pcm.a_hat)
                        low_info["stored"] += xb.size
                        low_info["violated_at_the_input_0"] += int(np.sum(xb >= 0.0))
                        low_info["largest_bound_lsb"] = max(low_info["largest_bound_lsb"], 15.0 * float(xb.max()))
        guarded(p, f"jobs/{name}", one)
        done.append({"job": name, "units": ["|".join(str(v) for v in job["units"][i]) for i in sel]})
        print(f"  {name}: {len(sel)} units ({time.time() - t0:.0f} s)", flush=True)
    x["report"]["stored_lower_bounds"] = low_info
    return {"sample": done, "readings_of_the_stored_lower_bounds": other}


# ================================================================================================ SPICE
def check_spice(p: Part, x: dict, chosen: dict, n_files: int) -> list:
    """Devices of the pools and instruments that the run has built, simulated with own netlists."""
    done, draws = [], E4.pool_draws(x["env"].cfg4, 2000)
    ks_of = {n: j["ks"] for j in chosen["jobs"].values() for n in (j["pool_p"], j["instrument"])}
    def curves(name, b, inst, who):
        """Pull-down weight at 0.75 VDD, inverter transfer, nominal divider over the drain voltage."""
        low, up, surf = inst.chains["L6T"], inst.chains["UINV"], inst.surfaces[N.DESIGN]
        net, mid = ["vs s 0 0"], 0.75 * b.vdd
        for i in who:
            for role in ("pd_lo", "pd_hi"):
                net += [f"v{role}{i} n{role}{i} 0 {mid:g}",
                        f"x{role}{i} n{role}{i} s 0 0 sky130_fd_pr__nfet_01v8_lvt {b.pd}{b.mm(role, i)}"]
            net += b.output(i, i, "s")
        drains = (0.05, 0.2, 0.5, 0.9)
        for q, d in enumerate(drains):
            net += [f"vy{q} y{q} 0 {d:g}", f"xy{q} y{q} s 0 0 sky130_fd_pr__nfet_01v8 {b.div}"]
        v = b.run(net, f".dc vs 0 {b.vdd:g} 0.0005")
        s = v["v(s)"]
        ref = float(np.interp(b.v_sw, s, np.log(-v["i(vpd_lo0)"])))
        gate = np.array([0.0, 0.1, 0.2, 0.3, b.v_sw])
        for i in who:
            for role, chain in (("pd_lo", low), ("pd_hi", up)):
                sim = np.interp(gate, s, np.log(np.maximum(-v[f"i(v{role}{i})"], 1e-30))) - ref
                p.close("weight of the pull-down (ln)", f"{name}/{role}/{i}",
                        float(np.max(np.abs(sim - np.log(chain.w(np.full(5, i), gate))))), 0.0, 5 * TOL_LN_I)
            at = up.v_sp[i] + np.array([-0.05, -0.01, 0.01, 0.05])               # the stored transfer covers +-60 mV
            sim = np.interp(at, s, v[f"v(z{i})"])
            p.close("inverter output (V)", f"{name}/{i}", float(np.max(np.abs(sim - up.gate(np.full(4, i), at)))), 0.0,
                    TOL_GATE_V)
        for q, d in enumerate(drains):
            g = np.interp(np.log([2e-7, 1e-6, 4e-6]), np.log(np.maximum(-v[f"i(vy{q})"], 1e-30)), s)
            sim = np.interp(g, s, np.log(np.maximum(-v[f"i(vy{q})"], 1e-30)))
            p.close("nominal divider over the drain voltage (ln)", f"{name}/{d:g} V",
                    float(np.max(np.abs(sim - np.log(surf.current(g, d))))), 0.0, TOL_LN_SURFACE)

    for no, kind in enumerate(("pools", "instruments")):
        built = sorted(n for n, e in x["plan"][kind].items() if not e.get("file") and n in ks_of)
        for k in sorted(np.random.default_rng([SEED, 5, no]).permutation(len(built))[:n_files]):
            name, t0 = built[k], time.time()

            def one():
                rng = np.random.default_rng([SEED, 6, no, int(k)])
                f, tag = file_of(x, kind, name), name.split("@")[1]
                inst = E4.Instrument.load(f)
                pools = [inst.pools[N.DESIGN, t] for t in ("L6T", "UINV")]
                b = S6C.Bench(ks_of[name], tag, draws)
                who = [0] + sorted(int(i) for i in rng.integers(1, 2001, 3))
                # switching points: pull-down of the lower bound at VDD, inverter with the pull-down of the upper bound
                net = ["vs s 0 0"]
                for i in who:
                    net += [f"vq{i} q{i} 0 {b.vdd:g}",
                            f"xq{i} q{i} s 0 0 sky130_fd_pr__nfet_01v8_lvt {b.pd}{b.mm('pd_lo', i)}"] + b.output(i, i, "s")
                v = b.run(net, f".dc vs 0 {b.vdd:g} 0.0002")
                for i in who:
                    for kd, (cur, rising) in enumerate(((-v[f"i(vq{i})"], True), (-v[f"i(vm{i})"], False))):
                        p.close("switching point (V)", f"{name}/{'lower upper'.split()[kd]}/{i}",
                                b.crossing(v["v(s)"], cur, rising), float(pools[kd].v_sp[i]), TOL_SWITCH_V)
                # divider curves at the switching point of the instance
                net = ["vg g 0 0"]
                for kd, role in enumerate(("div_lo", "div_hi")):
                    for i in who:
                        net += [f"vd{kd}_{i} d{kd}_{i} 0 {float(pools[kd].v_sp[i]):.12g}",
                                f"xd{kd}_{i} d{kd}_{i} g 0 0 sky130_fd_pr__nfet_01v8 {b.div}{b.mm(role, i)}"]
                v = b.run(net, f".dc vg 0 {b.vdd:g} 0.001")
                for kd in (0, 1):
                    at = np.interp(np.log([2e-7, 1e-6, 4e-6]), pools[kd].nominal.ln_i, pools[kd].nominal.vg)
                    for i in who:
                        sim = np.interp(at, v["v(g)"], np.log(np.maximum(-v[f"i(vd{kd}_{i})"], 1e-30)))
                        dev = float(np.max(np.abs(sim - pools[kd].ln_i(np.full(3, i), at))))
                        p.close("divider current (ln)", f"{name}/{'lower upper'.split()[kd]}/{i}", dev, 0.0, TOL_LN_I)
                if kind == "instruments":
                    curves(name, b, inst, who)
            guarded(p, f"{kind}/{name}", one)
            done.append(f"{kind}/{name}")
            print(f"  {kind}/{name} ({time.time() - t0:.0f} s)", flush=True)
    return done


# ================================================================================================ row records
def check_rows(p: Part, x: dict, chosen: dict, records: dict) -> dict:
    """Arithmetic of the cases, the rule R4r of S5r per class, and the sums from the pools and instruments."""
    rc, env, cache = x["s5r_cfg"]["row_check"], x["env"], x["cache"]
    acc, out = {}, {"files": len(records), "rows": 0, "same_decision": 0, "cells": set()}

    def row_sums(p, w, rec, job):
        cell = Cell(env, job, file_of(x, "pools", job["pool_p"]), file_of(x, "instruments", job["instrument"]), True)
        states = {}
        for i, c in enumerate(rec["cases"]):
            key = (*c["unit"], job["n"], job["replicas"], job["top"])
            at = (tuple(c["unit"]), c["time"], c["noise"])
            if at not in states:
                u = cache.unit(*key)
                states[at] = (u, UnitState(cell, u, cell.program(u.theta, u.kind, u.idx),
                                           cache.pcm_of(key, u, c["noise"], c["time"], None), True))
            u, st = states[at]
            e = np.flatnonzero((st.ss == c["sample"]) & (u.rows.cons_row[st.kk] == c["row"]))
            v = f"{w}/case {i}"
            if not p.true("row cases: matched with ideal sensing", v, st.match[c["sample"], c["row"]]):
                continue
            kinds, ww, base = u.kind[st.kk[e]], st.w[e], 2 * u.x.shape[1] * cell.w0
            p.exact("row cases: kinds of the bounds", v, [int(k) for k in kinds], c["kinds"])
            s_all, s_low = base + float(np.sum(ww - cell.w0)), base + float(np.sum((ww - cell.w0)[kinds == 0]))
            p.close("row cases: S from the pools (relative)", v, s_all, c["S"], TOL_REL, c["S"])
            p.close("row cases: S_nu from the pools (relative)", v, s_low, c["S_nu"], TOL_REL, c["S_nu"])
            p.close("row cases: weights from the pools", v,
                    float(np.max(np.abs(ww - np.asarray(c["w_model"])), initial=0.0)) if ww.size == len(c["w_model"])
                    else None, 0.0, TOL_REL)

    for name, rec in sorted(records.items()):
        def one():
            job, w = chosen["jobs"][name], f"rows/{name}"
            p.exact("fields of the row record", f"{w}/job", name, rec["job"])
            p.exact("fields of the row record", f"{w}/n", len(rec["cases"]), rec["n"])
            m = re.fullmatch(r"[a-z]{2}(m?)(\d+)(?:_v(\d)(\d+))?", job["pair"][1])
            p.exact("fields of the row record", f"{w}/temperature and supply",
                    [int(m.group(2)) * (-1 if m.group(1) else 1),
                     float(f"{m.group(3)}.{m.group(4)}") if m.group(3) else 1.8],
                    [rec["temp"], rec["vdd"]])
            for sha_key, kind, n in (("sha_p", "pools", job["pool_p"]), ("sha_instrument", "instruments", job["instrument"]),
                                     ("sha_pool_r", "pools", job["instrument"])):
                p.exact("files named in the row record", f"{w}/{sha_key}", S5R.sha256_of(file_of(x, kind, n)), rec[sha_key])
            p.exact("units and points of the row record", w,
                    sorted("|".join(map(str, u + t)) for u in rc["units"] for t in rc["points"]),
                    sorted({"|".join(map(str, c["unit"] + [c["time"], c["noise"]])) for c in rec["cases"]}))
            out["cells"].add(job["cell"])
            cls = acc.setdefault(f"{job['condition']}|{'linear' if job['read'] is None else 'nonlinear'}|{job['ks'][0]}",
                                 {"plain": [], "plain_without_crossing": 0, "upper": 0, "upper_inside": 0, "cases": 0,
                                  "same_decision": 0})
            row_cases(p, w, rec, rc, cls, out)
            row_sums(p, w, rec, job)
        guarded(p, f"rows/{name}", one)

    res = {}
    for k, a in sorted(acc.items()):
        ln, n = np.abs(a["plain"]), len(a["plain"]) + a["plain_without_crossing"]
        share = float(np.sum(ln <= rc["tol_ln"])) / n if n else None
        med = float(np.median(a["plain"])) if a["plain"] else None
        up = a["upper_inside"] / a["upper"] if a["upper"] else None
        res[k] = {"cases": a["cases"], "same_decision": a["same_decision"], "plain": n, "plain_share_within_0.05": share,
                  "plain_median_ln": med, "plain_largest_ln": float(ln.max()) if ln.size else None, "upper": a["upper"],
                  "upper_share_inside": up,
                  "pass": bool(n >= rc["min_plain_cases_per_class"] and share >= rc["share"] and med is not None
                               and abs(med) <= rc["median_tol_ln"] and (up is None or up >= rc["share"]))}
    out["cells"] = len(out["cells"])
    return {**out, "classes": res, "pass": bool(res) and all(e["pass"] for e in res.values())}


def row_cases(p: Part, w: str, rec: dict, rc: dict, cls: dict, out: dict) -> None:
    latest = {}
    for c in rec["cases"]:
        u = "|".join(map(str, c["unit"]))
        latest[u] = max(latest.get(u, 0.0), c["t_pred_nu"])
    q = "row cases: arithmetic"
    for u, ref in rec["references"].items():
        p.close(q, f"{w}/{u}/t_stop", min(rc["t_stop_over_slowest"] * latest[u], rc["t_stop_cap_over_ts"] * ref["t_s"])
                / ref["t_stop"], 1.0, TOL)
    for i, c in enumerate(rec["cases"]):
        v, ref = f"{w}/case {i}", rec["references"]["|".join(map(str, c["unit"]))]
        w0, n = ref["w0"], c["n_feat"]
        thr, ww, kd = 1.0 + (2 * n - 1) * w0, np.asarray(c["w_model"], float), np.asarray(c["kinds"], int)
        s_all = float(ww.sum()) + (2 * n - ww.size) * w0
        s_low = float(ww[kd == 0].sum()) + (2 * n - int(np.sum(kd == 0))) * w0
        for what, mine, stored in (("threshold", thr, c["threshold"]), ("S", s_all, c["S"]), ("S_nu", s_low, c["S_nu"]),
                                   ("t_pred", ref["t_s"] * thr / c["S"], c["t_pred"]),
                                   ("t_pred_nu", ref["t_s"] * thr / c["S_nu"], c["t_pred_nu"]),
                                   ("t_stop", ref["t_stop"], c["t_stop"])):
            p.close(q, f"{v}/{what}", mine / stored, 1.0, TOL)
        p.exact(q, f"{v}/bounds", [ww.size, kd.size], [c["analog_bounds"]] * 2)
        crossed = c["t_sim"] is not None
        if crossed:
            p.close(q, f"{v}/ln_ratio", math.log(c["t_sim"] / c["t_pred"]), c["ln_ratio"], TOL)
            p.close(q, f"{v}/ln_ratio_nu", math.log(c["t_sim"] / c["t_pred_nu"]), c["ln_ratio_nu"], TOL)
        rule, spice = c["S"] >= c["threshold"], crossed and c["t_sim"] <= ref["t_s"]
        p.exact("row cases: decision of the rule", v, rule, c["mismatch_model"])
        p.exact("row cases: decision of the circuit", v, spice, c["mismatch_spice"])
        out["rows"] += 1
        out["same_decision"] += rule == spice
        cls["cases"] += 1
        cls["same_decision"] += int(rule == spice)
        if c["S"] - c["S_nu"] >= rc["upper_part"] * c["S"]:
            cls["upper"] += 1
            cls["upper_inside"] += int(c["ln_ratio"] >= -rc["tol_ln"] and c["ln_ratio_nu"] <= rc["tol_ln"]) if crossed \
                else int(c["t_pred_nu"] * math.exp(rc["tol_ln"]) >= c["t_stop"])
        elif crossed:
            cls["plain"].append(c["ln_ratio"])
        else:
            cls["plain_without_crossing"] += 1


# ================================================================================================ decision
class Decision:
    """Everything of decision_s6g.json that follows from the job files."""

    def __init__(self, x: dict, chosen: dict, results: dict):
        cfg = x["cfg"]
        self.c, self.r = chosen, results
        reps = cfg["smoke"]["bootstrap_replicates"] if x["smoke"] else cfg["bootstrap"]["replicates"]
        g = S5J.Groups(chosen["units"], reps, cfg["bootstrap"]["base_seed"], [])
        self.datasets = g.datasets
        # resamples as numbers of times every split is drawn: (replicates, splits) per dataset
        self.draws = {ds: np.stack([np.sum(g.idx[ds] == s, axis=1) for s in range(len(g.splits[ds]))], axis=1).astype(float)
                      / len(g.splits[ds]) for ds in g.datasets}
        self.groups = g
        self.nearest = {"Q1g": math.inf, "Q2g": math.inf}

    def loss(self, cell: str, cond: str) -> tuple:
        """(arms and times, loss in pp per unit, added loss in pp per unit)."""
        r = self.r[f"{cond}__{cell}"]
        n, ref = np.asarray(r["n_test"], float)[:, None], np.asarray(r["c_ref"], float)[:, None]
        base = np.asarray(r["correct"][f"ideal|{BYPASS}"], float)
        heads, loss, added = [], [], []
        for a in arms_of(cond):
            c = np.asarray(r["correct"][a], float)
            heads += [(a, t) for t in TIMES]
            loss.append(100.0 * (ref - c) / n)
            added.append(100.0 * (base - c) / n)
        return heads, np.concatenate(loss, axis=1), np.concatenate(added, axis=1)

    def stats(self, v: np.ndarray) -> list:
        """One entry per column of v (units, columns): mean over the datasets of the means over the splits, percentile
        interval of the mean over the datasets, mean of every dataset."""
        sm = self.groups.split_means(v)
        per = {ds: sm[ds].mean(axis=0) for ds in self.datasets}
        boot = np.mean([self.draws[ds] @ sm[ds] for ds in self.datasets], axis=0)
        ci = np.percentile(boot, [2.5, 97.5], axis=0)
        mean = np.mean([per[ds] for ds in self.datasets], axis=0)
        return [{"mean": float(mean[i]), "ci95": [float(ci[0, i]), float(ci[1, i])],
                 "per_dataset": {ds: float(per[ds][i]) for ds in self.datasets}} for i in range(v.shape[1])]

    def reading(self, ci: list) -> str:
        self.nearest["Q1g"] = min([self.nearest["Q1g"]] + [abs(abs(e) - MARGIN_EQUAL) for e in ci])
        if ci[0] >= -MARGIN_EQUAL and ci[1] <= MARGIN_EQUAL:
            return "equal"
        return "different" if ci[0] > MARGIN_EQUAL or ci[1] < -MARGIN_EQUAL else "open"

    def everything(self) -> dict:
        conds = list(CONDITIONS) + [SIGNOFF]
        cells, per_unit = {}, {}
        for cn, head in self.c["cells"].items():
            points = {}
            for cond in conds:
                heads, loss, added = self.loss(cn, cond)
                per_unit[cn, cond] = (heads, loss)
                for (a, t), l_, d_ in zip(heads, self.stats(loss), self.stats(added)):
                    e = {"loss_pp": l_}
                    if a != f"ideal|{BYPASS}":
                        e["added_loss_pp"] = d_
                        self.nearest["Q2g"] = min(self.nearest["Q2g"], abs(d_["mean"] - LIMIT_ADDED))
                    points.setdefault(f"{cond}|{t}", {})[a] = e
            cells[cn] = {"ks": head["ks"], "col": head["col"], "signoff": head["signoff"], "points": points}
        selections, labels, interval, with_signoff = {}, {}, {}, {}

        def inside_three(k):
            return not k.startswith(SIGNOFF)
        for folder, pairs in self.c["pairs"].items():
            baseline, form = self.c["names"][folder]
            distinct = {}
            for q in pairs:
                distinct.setdefault((q["U"], q["M"], q["col"]), {"cells": q["cells"], "groups": []})["groups"].append(
                    f"{q['scenario']}|{q['group']}")
            entries, members = [], {"U": [], "M": []}
            for (u, m, col), q in distinct.items():
                arms = {a: {} for a in ARMS}
                for cond in conds:
                    heads, lu = per_unit[q["cells"]["U"], cond]
                    _, lm = per_unit[q["cells"]["M"], cond]
                    for (a, t), s in zip(heads, self.stats(lu - lm)):       # accuracy of M minus accuracy of U
                        arms[a][f"{cond}|{t}"] = {**s, "reading": self.reading(s["ci95"])}
                entries.append({"U": u, "M": m, "col": col, "groups": q["groups"], "arms": arms})
                for s in ("U", "M"):
                    if q["cells"][s] not in members[s]:
                        members[s].append(q["cells"][s])
            for a in ARMS:
                for part, inside in (("conditions", lambda k: not k.startswith(SIGNOFF)),
                                     (SIGNOFF, lambda k: k.startswith(SIGNOFF))):
                    sets = [[e for k, e in q["arms"][a].items() if inside(k)] for q in entries]
                    if not any(sets):
                        continue
                    eq = sum(all(e["reading"] == "equal" for e in s) for s in sets)
                    worse = sum(any(e["ci95"][1] < -MARGIN_EQUAL for e in s) for s in sets)
                    better = sum(any(e["ci95"][0] > MARGIN_EQUAL for e in s) for s in sets)
                    labels[f"Q1g|{baseline}|{form}|{a}|{part}"] = \
                        f"EQUAL_{eq}/{len(entries)}; M_WORSE_{worse}; M_BETTER_{better}"
            for s in ("U", "M"):
                for a in ARMS[1:]:
                    every = [[e[a]["added_loss_pp"] for e in cells[cn]["points"].values() if a in e] for cn in members[s]]
                    rows = [[e[a]["added_loss_pp"] for k, e in cells[cn]["points"].items() if a in e and inside_three(k)]
                            for cn in members[s]]
                    top = max(e["mean"] for r in rows for e in r)
                    key = f"Q2g|{baseline}|{form}|{a}|{s}"
                    with_signoff[key] = (f"AT_MOST_{sum(all(e['mean'] <= LIMIT_ADDED for e in r) for r in every)}/{len(every)}; "
                                         f"largest {max(e['mean'] for r in every for e in r):.2f} pp")
                    labels[key] = f"AT_MOST_{sum(all(e['mean'] <= LIMIT_ADDED for e in r) for r in rows)}/{len(rows)}; " \
                        f"largest {top:.2f} pp"
                    n = sum(all(e["ci95"][1] <= LIMIT_ADDED for e in r) for r in rows)
                    interval[key] = f"AT_MOST_{n}/{len(rows)}; largest {top:.2f} pp"
            selections[folder] = {"baseline": baseline, "form": form, "pairs": len(pairs), "distinct": entries,
                                  "cells": members}
        return {"selections": selections, "cells": cells, "labels": labels, "interval": interval,
                "with_signoff": {k: v for k, v in with_signoff.items() if v != labels[k]}}


def check_decision(p: Part, dec: dict, mine: dict, gate: dict, rows: dict, smoke: bool) -> dict:
    p.exact("sections of the decision", "names", sorted(("gate", "labels", "labels_if_gate_passed", "selections", "cells",
                                                         "end_jst")), sorted(dec))

    def by_pair(sel):
        out = {}
        for f, s in (sel or {}).items():
            t = {k: v for k, v in s.items() if k != "distinct"}
            t["cells"] = {k: sorted(v) for k, v in (s.get("cells") or {}).items()}
            t["distinct"] = {f"{q.get('U')} {q.get('M')} {q.get('col')}": {**q, "groups": sorted(q.get("groups", []))}
                             for q in s.get("distinct", [])}
            t["number"] = len(s.get("distinct", []))
            out[f] = t
        return out
    p.tree("pairs of the selections", "selections", by_pair(mine["selections"]), by_pair(dec.get("selections")))
    p.tree("cells", "cells", mine["cells"], dec.get("cells"))
    lab = dec.get("labels_if_gate_passed") or {}
    p.exact("labels", "names", sorted(mine["labels"]), sorted(lab))
    q2 = {"of": 0, "mean": 0, "interval": 0}
    for k, v in mine["labels"].items():
        if k.startswith("Q2g"):
            q2["of"] += 1
            q2["mean"] += v == lab.get(k)
            q2["interval"] += mine["interval"][k] == lab.get(k)
        p.exact(f"labels {k[:3]}", k, v, lab.get(k))
    g = dec.get("gate") or {}
    p.exact("gate", "entries", sorted(("R1g", "R2g", "R3g", "R5g", "pass")), sorted(g))
    for k in ("R1g", "R2g", "R5g"):
        p.tree("gate", k, gate[k], g.get(k), 0.0)
    e = g.get("R3g") or {}
    p.exact("gate", "R3g/fields", sorted(("cells", "rows", "same_decision", "pass")), sorted(e))
    p.true("gate", "R3g/cells", e.get("cells") in (rows["files"], rows["cells"]))
    for k in ("rows", "same_decision", "pass"):
        p.exact("gate", f"R3g/{k}", rows[k], e.get(k))
    ok = all(gate[k]["pass"] for k in ("R1g", "R2g", "R5g")) and rows["pass"]
    p.exact("gate", "pass", ok, g.get("pass"))
    p.tree("labels written", "labels", mine["labels"] if ok and not smoke else {}, dec.get("labels"), 0.0)
    return q2


# ================================================================================================ main
def main() -> int:
    ap = argparse.ArgumentParser(description="S6g check R4g")
    ap.add_argument("--run", required=True)
    ap.add_argument("--jobs", type=int, default=0)
    ap.add_argument("--units", type=int, default=0)
    ap.add_argument("--spice", type=int, default=SPICE_FILES)
    ap.add_argument("--lower-drift", choices=("uniform", "replica"), default="uniform")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    t_start = time.time()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    out_path = Path(args.out) if args.out else run / "independent_check.json"
    missing = [f for f in ("config_used.json", "plan.json", "run_info_init.json") if not (run / f).is_file()]
    if missing:
        print(f"missing in {run.name}: {', '.join(missing)}\nFAIL")
        return 1
    cfg, plan, info = (S5R.load(run / f) for f in ("config_used.json", "plan.json", "run_info_init.json"))
    s5r_run, s6a_run = ROOT / cfg["s5r_run"], ROOT / cfg["s6a_run"]
    env = S5J.Env(S5R.load(ROOT / "experiments" / "S5j_config.json"))
    x = {"run": run, "cfg": cfg, "plan": plan, "info": info, "smoke": bool(info.get("smoke")), "env": env,
         "cache": S5R.Cache(env), "s5r_cfg": S5R.load(s5r_run / "config_used.json"),
         "s5r_cells": {j["cell"] for j in S5R.load(s5r_run / "plan.json")["jobs"]},
         "s5r_sizes": {j["ks"] for j in S5R.load(s5r_run / "plan.json")["jobs"]},
         "s6a_cfg": S5R.load(s6a_run / "config_used.json"), "s6a_dec": S5R.load(s6a_run / "decision.json"),
         "s6a_check": S5R.load(s6a_run / "independent_check.json"), "report": {}}
    parts = {k: Part(k) for k in PARTS}
    print("plan", flush=True)
    chosen = guarded(parts["plan"], "plan", lambda: check_plan(parts["plan"], x))
    for m in NOT_READ:
        parts["plan"].exact("not imported", m, False, m in sys.modules)
    complete, lacks, results, records, dec, sample, rows, spice, q2, nearest = \
        False, [], {}, {}, None, {}, None, [], None, None
    if chosen is not None:
        jobs = chosen["jobs"]
        disk = sorted(f.stem for f in (run / "jobs").glob("*.json"))
        for n in disk:
            if n in jobs:
                r = guarded(parts["job_files"], f"jobs/{n}", lambda n=n: S5R.load(run / "jobs" / f"{n}.json"))
                if r is not None:
                    results[n] = r
        for n in plan["rows"]:
            f = run / "rows" / f"{n}.json"
            if f.is_file():
                r = guarded(parts["rows"], f"rows/{n}", lambda f=f: S5R.load(f))
                if r is not None:
                    records[n] = r
        if (run / "decision_s6g.json").is_file():
            dec = guarded(parts["decision"], "decision_s6g.json", lambda: S5R.load(run / "decision_s6g.json"))
        lacks = [f"jobs/{n}.json" for n in sorted(jobs) if n not in results] + \
            [f"rows/{n}.json" for n in plan["rows"] if n not in records] + ([] if dec is not None else ["decision_s6g.json"])
        complete = not lacks
        print("files", flush=True)
        changed = guarded(parts["files"], "files", lambda: check_files(parts["files"], x, chosen, results))
        print("job files", flush=True)
        r2g = check_job_files(parts["job_files"], jobs, results, disk)
        r1g = check_r1g(parts["R1g"], x, jobs, results)
        print("counts from the pools and instruments", flush=True)
        n_jobs = args.jobs or (len(jobs) if x["smoke"] else JOBS_MAIN)
        n_units = args.units or (len(chosen["units"]) if x["smoke"] else UNITS_MAIN)
        sample = check_counts(parts["counts"], x, chosen, results, n_jobs, n_units, args.lower_drift)
        print("pools and instruments built by the run, in SPICE", flush=True)
        spice = guarded(parts["spice"], "spice", lambda: check_spice(parts["spice"], x, chosen, args.spice), [])
        print("row records", flush=True)
        rows = guarded(parts["rows"], "rows", lambda: check_rows(parts["rows"], x, chosen, records))
        if set(jobs) <= set(results):
            print("decision from the job files", flush=True)
            d = guarded(parts["decision"], "job files", lambda: Decision(x, chosen, results))
            mine = guarded(parts["decision"], "statistics", d.everything) if d is not None else None
            if mine is not None:
                nearest = d.nearest
            if mine is not None and dec is not None and rows is not None:
                gate = {"R1g": r1g, "R2g": {"values": r2g["values"], "pass": not r2g["failed"]},
                        "R5g": {"changed": changed, "pass": changed == []}}
                q2 = guarded(parts["decision"], "comparison",
                             lambda: check_decision(parts["decision"], dec, mine, gate, rows, x["smoke"]))
                x["report"]["q2_with_the_interval"] = mine["interval"]
                x["report"]["q2_that_read_differently_with_the_signoff_pair"] = mine["with_signoff"]
    rep = {k: q.report() for k, q in parts.items() if q.compared or k != "spice"}      # nothing built or --spice 0: left out
    total, differ = (sum(e[k] for e in rep.values()) for k in ("values_compared", "values_that_differ"))
    ok = bool(complete and all(e["pass"] for e in rep.values()))
    out = {"check": "R4g", "experiment": "S6g", "run": run.name, "smoke": x["smoke"],
           "date_jst": S5J.now_jst().isoformat(timespec="seconds"), "pass": ok, "complete": complete, "missing": lacks,
           "drift_of_the_stored_lower_bounds": args.lower_drift, "values_compared": total, "values_that_differ": differ,
           "parts": rep, "first_differences": [b for q in parts.values() for b in q.bad[:15]],
           "recomputed_from_pools": {"seed": SEED, **sample}, "simulated_again": spice, "row_records": rows,
           "labels_Q2g_that_agree_with": q2, "nearest_value_to_a_limit_pp": nearest, "reported": x["report"],
           "tolerances": {"counts_labels_flags": "exact", "means_intervals": TOL, "sums_and_weights_of_the_rows": TOL_REL},
           "notes": NOTES}
    S5J.write_json(out_path, S5R._plain(out), indent=1)
    print(f"S6g independent check (R4g) of {run.name}: {len(results)} job files, {len(records)} row records, decision "
          f"{'present' if dec is not None else 'missing'}; stored lower bounds with the {args.lower_drift} drift factor")
    for k, e in rep.items():
        print(f"  {k}: {e['values_compared']} values compared, {e['values_that_differ']} differ")
        for q, v in e["quantities"].items():
            if v["differ"]:
                print(f"    {q}: {v['differ']} of {v['compared']} differ")
    for name, o in (sample.get("readings_of_the_stored_lower_bounds") or {}).items():
        print(f"  stored lower bounds, reading `{name}`: {o['differ']} of {o['counts']} counts of the arms with leakage and "
              f"stored bounds differ from the job files ({o['correct_or_changed_that_differ']} of correct or changed)")
    if q2:
        print(f"  Q2g: {q2['mean']} of {q2['of']} labels agree with the mean, {q2['interval']} with the interval")
    for b in out["first_differences"][:30]:
        print(f"  {b['part']}: {b['quantity']} at {b['where']}: stored {str(b['stored'])[:90]}, recomputed "
              f"{str(b['recomputed'])[:90]}" + (f" ({b['why']})" if b.get("why") else ""))
    print(f"  {total} values compared, {differ} differ; {time.time() - t_start:.0f} s")
    if not complete:
        print(f"  not complete ({len(lacks)} files missing: {', '.join(lacks[:4])}): the check does not pass")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
