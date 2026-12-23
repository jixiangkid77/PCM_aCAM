"""S6a check R3s: independent check of the forest counts with a divided match line, and of every number, reading, label
and area that decision.json derives from them.

Written from experiments/S6a_protocol.md, experiments/S6a_config.json, experiments/S5r_protocol.md and the stored
records (plan.json, jobs/*.json, rows/*.json, decision.json). I did not open, import or print
experiments/S6a_segmented_rows.py or experiments/S5r_row_leakage.py, and nothing here imports them. From the independent
check of S5r (experiments/S5r_independent/s5r_independent_check.py, imported unchanged) I use the programming, the PCM
state and the bounds, the weights of the pull-downs of the matched bounds, the matching under ideal sensing, the vote,
the means over the splits with their resamples (with its seed) and the reader of the S5p slots. The assignment of the cells to segments, the
sums and thresholds of the segments, the reading with the upper bounds off, the arms with a scaled threshold, every
statistic built on the losses, the readings of a pair, the labels, the amplifier areas and the row-check rules are
written here.

    OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 experiments/S6a_independent/s6a_independent_check.py \
        --run results/S6a_<stamp>[_smoke] [--jobs N] [--units N] [--out FILE]

--run: the run folder, relative to the workspace or any other folder that holds a copy of a run (every file of the run
is taken from this folder, whatever plan.json says about its place). --jobs N: jobs recomputed from the pools (default:
all in a smoke run, else 24, a seeded choice that holds every combination of condition, family, node and encoding).
--units N: units per job (default: all in a smoke run, else 10, two per dataset, a seeded choice of its own for every
job). Writes <run>/independent_check.json (or FILE). The last line printed is PASS or FAIL; the exit code is 0 or 1.
One process, no circuit simulation, nothing else is written. A part that cannot be evaluated counts as a difference.

Parts:
  plan                the plan of the run from the S5p and S5r records: pairs, cells, areas, jobs, totals, row-check
                      jobs, and the constants of the protocol against the plan
  inputs              SHA-256 of the input files, the pools and the instruments; R0s and R5s
  job_files           every job file against the plan, and relations that its counts must obey
  counts_from_pools   the counts of every arm of the chosen jobs and units, recomputed from pools and instruments
  statistics          cells, pairs, read, labels, amplifier areas from the stored counts of all jobs
  R1s                 the undivided row against the job files of S5r
  R2s                 the readings of the undivided row against the decision of S5r (main run only)
  R4s                 the row-check records by the rules of the protocol, and the segment sums of their cases from pools
  gate                the gate entries and the labels that follow from them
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
S5R_CHECK = ROOT / "experiments" / "S5r_independent" / "s5r_independent_check.py"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


S5R = _load_module("s5r_independent_check", S5R_CHECK)
S5J, N = S5R.S5J, S5R.N

NOT_READ = ("S6a_segmented_rows", "S5r_row_leakage")                    # never opened or imported by this check
CONDITIONS = {"tt27": ["tt27", "tt27"], "ss27_m40_v162": ["ss27_v162", "ssm40_v162"],
              "ff27_85_v198": ["ff27_v198", "ff85_v198"]}               # programming point > read point (S5r protocol)
TIMES = ("t0", "1y")
NOISE = "1"
READINGS = ("static", "nu")
DIVISIONS = {"row": (None, "consecutive"), "m16": (16, "consecutive"), "m8": (8, "consecutive"),
             "m4": (4, "consecutive"), "m8i": (8, "interleaved")}
SIZES_READ = ("m16", "m8", "m4")                                         # read by Q1s, largest first
SCALED = {"m8_lo": ("m8", 0.95), "m8_hi": ("m8", 1.05)}
CRITERIA = {"q1_margin_pp": 0.5, "q2_tol_pp": 0.25, "cost_tol_pp": 0.25, "cost_large_pp": 1.0, "r_max": 0.8}
AREAS = (0, 10, 25, 50, 100)
TOTALS = {"pairs": 52, "distinct": 43, "cells": 85, "jobs": 255}
ROW_RULES = {"tol_ln": 0.05, "share": 0.9, "median_tol_ln": 0.02, "upper_part": 0.02, "min_plain_cases_per_size": 24,
             "sizes": ["m8", "m4"], "units": [["breast_cancer", 0, 0], ["digits", 0, 0]],
             "points": [["t0", "1"], ["1y", "1"]], "jobs_per_class": 1}
S5R_ARM = {"is": "is", "row": "xt", "row_nu": "xt_nu"}                   # arms that S5r stored for the undivided row
S5R_REMOVED = {"row": "removed", "row_nu": "removed_nu"}
S5R_READING = {"static": "xt", "nu": "xt_nu"}

TOL = 1e-9
TOL_SUM_REL = 1e-6                                                       # segment sums: my own node solution
TOL_TIME_REL = 1e-12
SAMPLE_SEED = 20261224
JOBS_MAIN, UNITS_MAIN = 24, 10

NOTES = [
    "Matched row: the row matches under ideal sensing (no bound violated). Removed pairs of an arm: matched (sample, row) "
    "pairs that at least one segment reads as a mismatch. A digital bound (level 15 of W14) and an unconstrained bound "
    "weigh w0.",
    "Reading nu: S_g is the sum of the weights of the analog lower bounds of the segment plus w0 for every other "
    "pull-down of the segment.",
    "Intervals: 'different' if the interval lies strictly outside the margin, 'equal' if inside with the ends included; "
    "'above' if the lower end is strictly above the limit, 'at_most' if the upper end is at or below it (S5r).",
    "cause of a reading (not defined in the S6a protocol, taken from S5r): above -> leakage; different -> M_better if the "
    "mean is negative, ideal_sensing if the two cells are different with a positive mean under ideal sensing, else "
    "leakage; none otherwise.",
    "Q1s counts pairs, not distinct pairs; Q2s, cost and its summaries run over the distinct cells of all pairs.",
    "The label of the largest segment is compared as a number of cells: 8, '8' and 'm8' are read as the same value.",
    "Row check: a case is an upper case if the analog upper bounds hold at least 2 % of S. A segment that does not cross "
    "within the simulated time is outside for a plain case (and left out of the median) and inside for an upper case if "
    "the later prediction lies beyond the simulated time (S5r). The mismatch of SPICE is a crossing at or before that of "
    "the reference segment.",
    "The seeded choice of the row-check jobs is checked by number and class only: the protocol does not give its generator. "
    "The same holds for the choice of the cases of a row-check job.",
    "The crossing times of SPICE (t_sim) are raw data. They are checked through the side of the threshold and the "
    "statistics per size; a change that moves none of these is not visible to this check.",
    "The hashes of the two experiment files that I did not open are not checked.",
]


# ================================================================================================ bookkeeping
def relative(text: str) -> str:
    return str(text).replace(str(ROOT) + "/", "").replace(str(ROOT), ".")


class Part:
    """Values compared and values that differ in one part of the check, with the quantities they belong to. `exact` has
    the signature of the tally of the S5r check, whose reader of the S5p slots writes into it."""

    def __init__(self, name: str):
        self.name, self.q, self.bad = name, {}, []
        self.compared = self.differ = 0

    def _count(self, q: str, ok: bool, where: str, ours, stored, dev=None, why: str = "") -> bool:
        e = self.q.setdefault(q, {"compared": 0, "differ": 0, "largest_deviation": 0.0})
        e["compared"] += 1
        self.compared += 1
        if dev is not None and math.isfinite(dev):
            e["largest_deviation"] = max(e["largest_deviation"], dev)
        if not ok:
            e["differ"] += 1
            self.differ += 1
            if len(self.bad) < 60:
                rec = {"part": self.name, "quantity": q, "where": relative(where), "stored": S5R._plain(stored),
                       "recomputed": S5R._plain(ours)}
                if why:
                    rec["why"] = relative(why)
                self.bad.append(rec)
        return ok

    def exact(self, q: str, where: str, ours, stored) -> bool:
        """Same value and same kind of value (a flag is not a number)."""
        a, b = S5R._plain(ours), S5R._plain(stored)
        return self._count(q, a == b and isinstance(a, bool) == isinstance(b, bool), where, a, b)

    def close(self, q: str, where: str, ours, stored, tol: float = TOL, relative_to: float = None) -> bool:
        number = all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in (ours, stored))
        if not number:
            return self._count(q, ours is None and stored is None, where, ours, stored, why="not a finite number")
        dev = abs(float(ours) - float(stored))
        if relative_to is not None:
            dev /= abs(relative_to)
        return self._count(q, dev <= tol, where, ours, stored, dev)

    def tree(self, q: str, where: str, ours, stored, tol: float = TOL) -> None:
        """Two structures in both directions: a key that only one of them has is a difference."""
        ours = S5R._plain(ours)
        if isinstance(stored, dict) and isinstance(ours, dict):
            for k in list(ours) + [k for k in stored if k not in ours]:
                w = f"{where}/{k}"
                if k not in ours:
                    self._count(q, False, w, None, stored[k], why="stored key without a recomputed counterpart")
                elif k not in stored:
                    self._count(q, False, w, ours[k], None, why="recomputed key that is not stored")
                else:
                    self.tree(q, w, ours[k], stored[k], tol)
        elif isinstance(stored, list) and isinstance(ours, list):
            if len(ours) != len(stored):
                self._count(q, False, where, len(ours), len(stored), why="lists of different length")
                return
            for i, (a, b) in enumerate(zip(ours, stored)):
                self.tree(q, f"{where}[{i}]", a, b, tol)
        elif isinstance(stored, (dict, list)) or isinstance(ours, (dict, list)):
            self._count(q, False, where, ours, stored, why="structures differ")
        elif ours is None or stored is None or isinstance(ours, (str, bool)) or isinstance(stored, (str, bool)):
            self.exact(q + " (labels and flags)", where, ours, stored)
        else:
            self.close(q, where, ours, stored, tol)

    def counts(self, q: str, where: str, ours, stored) -> bool:
        """Integer arrays element by element."""
        a, b = np.asarray(ours), np.asarray(stored)
        if a.shape != b.shape or b.dtype.kind not in "iu":
            return self._count(q, False, where, list(a.shape), list(b.shape), why="shape or type of the counts differs")
        diff = np.argwhere(a != b)
        e = self.q.setdefault(q, {"compared": 0, "differ": 0, "largest_deviation": 0.0})
        same = int(a.size - len(diff))
        e["compared"] += same
        self.compared += same
        for pos in diff:
            t = tuple(pos)
            self._count(q, False, f"{where}{[int(v) for v in pos]}", int(a[t]), int(b[t]), abs(float(a[t]) - float(b[t])))
        return len(diff) == 0

    def true(self, q: str, where: str, ok) -> bool:
        return self.exact(q, where, True, bool(ok))

    def report(self) -> dict:
        return {"pass": self.differ == 0 and self.compared > 0, "values_compared": self.compared,
                "values_that_differ": self.differ, "quantities": self.q}


def guarded(part: Part, what: str, fn, default=None):
    try:
        return fn()
    except Exception as exc:  # noqa: BLE001
        part._count("evaluation", False, what, f"{type(exc).__name__}: {relative(exc)}", None,
                    why="this part could not be evaluated")
        return default


def summary(values) -> dict:
    v = np.asarray(list(values), float)
    if v.size == 0:
        return {"n": 0, "min": None, "median": None, "max": None}
    return {"n": int(v.size), "min": float(v.min()), "median": float(np.median(v)), "max": float(v.max())}


# ================================================================================================ the plan from records
def pairs_of_s5p(p: Part, cfg: dict) -> list:
    """The chosen pairs of the form each with their cells, error column, read law and layout areas, from S5p."""
    run = ROOT / cfg["s5p_run"]
    dec = S5R.load(run / "decision_s5p.json")
    rows, state = S5R.last_rows(run)
    p.exact("S5p run", "status", "confirmed", state.get("status"))
    p.exact("S5p run", "form", "each", dec.get("form"))
    base = [{k: q.get(k) for k in ("scenario", "group", "U_node", "M_node", "U", "M", "r_cell")}
            for q in dec["part_b"]["s5p"]["pairs"]]
    pairs = S5R.pairs_with_rows(p, "S5p slots of the last round", rows, base)
    slots = {}
    for r in dec["slots"]["rows"]:
        if r.get("status") == "chosen":
            slots.setdefault((r["scenario"], r["group"], r["U_node"], r["M_node"]), []).append(r)
    layouts = {S5R.norm_ks(c["cell"]): c["area_um2"] for c in S5R.load(run / "sel" / "cells.json")["cells"]}
    for q in pairs:
        w = pair_id(q)
        hit = slots.get((q["scenario"], q["group"], q["U_node"], q["M_node"]), [])
        if not p.exact("S5p chosen slot of every pair", w, 1, len(hit)):
            q["area_U"] = q["area_M"] = None
            continue
        p.exact("S5p chosen slot of every pair", f"{w}: cells", [q["U"], q["M"]], [hit[0]["U"], hit[0]["M"]])
        q["area_U"], q["area_M"] = hit[0]["area_U"], hit[0]["area_M"]
        p.close("S5p area ratio of every pair", w, q["area_M"] / q["area_U"], q["r_cell"])
        for fam in ("U", "M"):
            a = layouts.get(S5R.norm_ks(q[fam]))
            if a is not None:
                p.close("S5p layout areas of the slots and of the layout records", f"{w}/{fam}", a, q[f"area_{fam}"])
    return pairs


def pair_id(q: dict) -> str:
    return " ".join(str(q.get(k)) for k in ("scenario", "group", "U_node", "M_node"))


def target_of(q: dict) -> str:
    return f"{q['scenario']}|{q['group'].split('|')[-1]}"


def expected_jobs(pairs: list, units: list, replicas: int) -> dict:
    cells = {}
    for q in pairs:
        for fam in ("U", "M"):
            cells[q["cells"][fam]] = {"ks": q[fam], "col": q["col"], "read": q["read"]}
    jobs = {}
    for cn, c in cells.items():
        key = N.parse_ks(c["ks"])
        hw = N.hw_name(N.hw_of(key))
        for cond, (at_p, at_r) in CONDITIONS.items():
            name = f"{cond}__{cn}"
            jobs[name] = {"name": name, "cell": cn, "condition": cond, "ks": c["ks"], "key": list(key), "node": key[1],
                          "col": c["col"], "read": c["read"], "top": S5R.top_of(c["col"]), "n": 2000,
                          "pair": [at_p, at_r], "pool_p": f"{hw}@{at_p}", "instrument": f"{hw}@{at_r}",
                          "replicas": replicas, "units": units}
    return jobs


def check_plan(p: Part, cfg: dict, plan: dict, info: dict, smoke: bool, s5r: dict) -> dict:
    """Pairs, jobs and totals; returns the pairs (with cells and areas) and jobs that the rest of the check uses."""
    frozen = S5R.load(ROOT / "experiments" / "S6a_config.json")
    p.tree("config_used.json = experiments/S6a_config.json", "config", frozen, cfg, 0.0)
    want = {"divisions": {k: {"cells": v[0], "order": v[1]} for k, v in DIVISIONS.items()},
            "read_sizes": list(SIZES_READ), "threshold_arms": {k: list(v) for k, v in SCALED.items()},
            "amplifier_areas_um2": list(AREAS), "grid": {"times": list(TIMES), "noise": [NOISE]},
            "tie_dataset": ["digits"], "criteria": CRITERIA, "source": "each", "expected_totals": TOTALS,
            "bootstrap": {"replicates": 2000, "base_seed": 20261211}}
    p.tree("constants of the protocol against the plan", "config", want,
           {k: cfg.get("segments" if k == "divisions" else k) for k in want}, 0.0)
    p.tree("constants of the protocol against the plan", "config/row_check", ROW_RULES,
           {k: cfg["row_check"].get(k) for k in ROW_RULES}, 0.0)
    pairs = pairs_of_s5p(p, cfg)
    for q in pairs:
        q["cells"] = {fam: S5R.cell_name(q[fam], q["col"]) for fam in ("U", "M")}
    full_units = [[d, s, k] for d in s5r["env"].cfg4["datasets"] for s in s5r["cfg"]["units"]["split_seeds"]
                  for k in range(s5r["cfg"]["units"]["device_seeds"])]
    p.exact("units of the S5r plan", "300 units", 300, len(full_units))

    def totals(pl, jobs):
        return {"pairs": len(pl), "distinct": len({(q["U"], q["M"], q["col"]) for q in pl}),
                "cells": len({c for q in pl for c in q["cells"].values()}), "jobs": len(jobs)}
    p.tree("totals of the S5p records = protocol", "totals", TOTALS,
           totals(pairs, expected_jobs(pairs, [], s5r["cfg"]["replicas"])), 0.0)
    by_s5r = {pair_id(q): q for q in s5r["plan"]["sources"]["each"]}
    p.exact("pairs of S5p = pairs of the S5r run", "identities", sorted(pair_id(q) for q in pairs), sorted(by_s5r))
    for q in pairs:
        if pair_id(q) in by_s5r:
            for k in ("U", "M", "col", "read", "cells", "r_cell"):
                p.exact("pairs of S5p = pairs of the S5r run", f"{pair_id(q)}/{k}", q[k], by_s5r[pair_id(q)].get(k))
    units = full_units
    if smoke:
        sm = cfg["smoke"]
        pairs = [q for q in pairs if q["scenario"] in sm["scenarios"] and q["group"] in sm["groups"]]
        units = [[d, s, k] for d in sm["datasets"] for s in sm["split_seeds"] for k in range(sm["device_seeds"])]
    jobs = expected_jobs(pairs, units, s5r["cfg"]["replicas"])
    # the plan of the run
    fields = ("scenario", "group", "U_node", "M_node", "U", "M", "col", "r_cell", "cells", "area_U", "area_M")
    stored = {pair_id(q): q for q in plan["pairs"]}
    p.exact("pairs of plan.json", "number", len(pairs), len(plan["pairs"]))
    p.tree("pairs of plan.json", "pairs", {pair_id(q): {k: q[k] for k in fields} for q in pairs}, stored)
    pj = {j["name"]: j for j in plan["jobs"]}
    p.exact("jobs of plan.json", "number", len(jobs), len(plan["jobs"]))
    p.exact("jobs of plan.json", "names", sorted(jobs), sorted(pj))
    for name in sorted(set(jobs) & set(pj)):
        out = pj[name].get("out", "")
        p.tree("jobs of plan.json", f"jobs/{name}", {**jobs[name], "out": out}, pj[name], 0.0)
        p.true("jobs of plan.json", f"jobs/{name}: file in jobs/", out.endswith(f"/jobs/{name}.json"))
    p.tree("totals of plan.json", "totals", totals(pairs, jobs), plan["totals"], 0.0)
    p.tree("totals of run_info_init.json", "totals", totals(pairs, jobs), info["totals"], 0.0)
    p.exact("run_info_init.json", "a smoke run holds a part of the pairs", smoke, len(plan["pairs"]) < TOTALS["pairs"])
    # one row-check job per condition and family (a smoke run: as many as its plan says)
    classes = []
    for e in plan["row_check"]:
        j = jobs.get(e["job"])
        p.true("row-check jobs of plan.json", f"{e['job']}: a job of the run", j is not None)
        if j is not None:
            p.exact("row-check jobs of plan.json", f"{e['job']}: class", [j["condition"], j["ks"][0]], e["class"])
            p.true("row-check jobs of plan.json", f"{e['job']}: file in rows/", e["out"].endswith(f"/rows/{e['job']}.json"))
        classes.append(tuple(e["class"]))
    if smoke:
        p.exact("row-check jobs of plan.json", "number", cfg["smoke"]["row_check_jobs"], len(classes))
    else:
        p.exact("row-check jobs of plan.json", "one per condition and family",
                sorted((c, f) for c in CONDITIONS for f in ("U", "M")), sorted(classes))
    return {"pairs": pairs, "jobs": jobs, "units": units}


# ================================================================================================ inputs
def check_inputs(p: Part, cfg: dict, plan: dict, info: dict, results: dict, rows: dict, s5r: dict) -> dict:
    r5r_run = ROOT / cfg["s5r_run"]
    wanted = [f"{cfg['s5r_run']}/{f}" for f in ("plan.json", "decision.json", "independent_check.json")] + \
             [f"{cfg['s5p_run']}/decision_s5p.json"]
    p.exact("input files named in plan.json", "names", sorted(wanted), sorted(plan["inputs"]))
    changed = []
    for f, h in sorted(plan["inputs"].items()):
        if not p.exact("input files: SHA-256 now = at init", f, S5R.sha256_of(ROOT / f), h):
            changed.append(f)
    for f, h in sorted(info.get("sha256", {}).items()):
        if Path(f).stem not in NOT_READ:
            p.exact("code and configuration files: SHA-256 now = at init", f,
                    S5R.sha256_of(ROOT / f) if (ROOT / f).exists() else None, h)
    # pools and instruments: the job files and row files name the files of S5r, and these have the hashes of S5r
    for kind, recs in (("jobs", results), ("rows", rows)):
        for name, r in sorted(recs.items()):
            old, w = s5r["jobs"](name), f"{kind}/{name}"
            for path_key, sha_key in (("pool_p", "sha_p"), ("instrument", "sha_instrument")):
                p.exact("pools and instruments: file = that of S5r", f"{w}/{path_key}", old[path_key], r.get(path_key))
                p.exact("pools and instruments: hash = that of S5r", f"{w}/{sha_key}", old[sha_key], r.get(sha_key))
                f = ROOT / str(r.get(path_key))
                p.exact("pools and instruments: SHA-256 of the file", f"{w}/{path_key}",
                        S5R.sha256_of(f) if f.is_file() else None, r.get(sha_key))
            p.exact("pools and instruments: hash = that of S5r", f"{w}/sha_pool_r", old["sha_pool_r"], r.get("sha_pool_r"))
            f, _ = S5R.used_file(r5r_run, s5r["plan"], "pools", Path(old["instrument"]).stem)
            p.exact("pools and instruments: SHA-256 of the file", f"{w}/pool of the read point",
                    S5R.sha256_of(f) if f is not None else None, r.get("sha_pool_r"))
    # R0s
    dec_ok = bool(s5r["dec"]["gate"].get("pass")) and bool(s5r["dec"].get("labels"))
    chk = S5R.load(r5r_run / "independent_check.json")
    c5 = s5r["cfg"]
    keys = all(cfg["criteria"][k] == c5["criteria"][k] for k in ("q1_margin_pp", "q2_tol_pp", "cost_tol_pp",
                                                                  "cost_large_pp")) and \
        cfg["bootstrap"] == c5["bootstrap"] and cfg["tie_dataset"] == c5["tie_dataset"]
    r0s = {"s5r_gate": dec_ok, "s5r_independent_check": bool(chk.get("pass") and chk.get("complete")),
           "keys_as_s5r": bool(keys)}
    p.tree("R0s of plan.json", "R0s", r0s, plan["R0s"])
    return {"R0s": all(r0s.values()), "changed": changed}


# ================================================================================================ counts from the pools
def arm_names() -> list:
    out = ["is"]
    for d in DIVISIONS:
        out += [d, f"{d}_nu"]
    return out + list(SCALED)


def segments(n_feat: int, division: str):
    """Segment of every feature and the number of cells of every segment."""
    cells, order = DIVISIONS[division]
    f = np.arange(n_feat)
    if cells is None:
        seg = np.zeros(n_feat, dtype=int)
    elif order == "consecutive":
        seg = f // cells
    else:
        seg = f % math.ceil(n_feat / cells)
    return seg, np.bincount(seg)


class Matched:
    """The matched (sample, row) pairs of one unit at one point with the weights of their analog bounds."""

    def __init__(self, rp, u, pcm):
        x_dev, g_now, _ = rp.bounds(u.theta, u.kind, u.idx, pcm.now, pcm.a_hat)
        rows = u.rows
        self.u, self.w0, self.n_feat = u, rp.w0, u.x.shape[1]
        self.match = S5R.match_rows(u.x, rows, np.where(u.analog, x_dev, S5J.X_DIGITAL))
        self.s, self.r = np.nonzero(self.match)
        number = np.full(self.match.shape, -1)
        number[self.s, self.r] = np.arange(self.s.size)
        ka = np.flatnonzero(u.analog)
        ss, kk = np.nonzero(self.match[:, rows.cons_row[ka]])
        kk = ka[kk]
        self.w = rp.weights(u.theta[kk], u.kind[kk], u.idx[kk], g_now[kk], u.x[ss, rows.cons_feat[kk]], pcm.a_hat,
                            x_dev[kk])
        if not np.all(np.isfinite(self.w)):
            raise ValueError("a weight of a matched bound is not finite")
        self.entry = number[ss, rows.cons_row[kk]]                 # matched pair of every weight
        self.feat, self.upper = rows.cons_feat[kk], u.kind[kk] == 1

    def sums(self, division: str, nu: bool) -> tuple:
        """S_g of every matched pair and segment, and the threshold of every segment."""
        seg, m_g = segments(self.n_feat, division)
        on = ~self.upper if nu else np.ones(self.upper.shape, dtype=bool)
        flat = self.entry[on] * m_g.size + seg[self.feat[on]]
        size = self.s.size * m_g.size
        w_sum = np.bincount(flat, weights=self.w[on], minlength=size).reshape(self.s.size, m_g.size)
        n_on = np.bincount(flat, minlength=size).reshape(self.s.size, m_g.size)
        return w_sum + (2 * m_g[None, :] - n_on) * self.w0, 1.0 + (2 * m_g - 1) * self.w0

    def removed(self, arm: str) -> np.ndarray:
        """Matched pairs that at least one segment reads as a mismatch."""
        factor, nu = 1.0, arm.endswith("_nu")
        division = arm[:-3] if nu else arm
        if arm in SCALED:
            division, factor = SCALED[arm]
        s_g, t_g = self.sums(division, nu)
        return (s_g >= factor * t_g[None, :]).any(axis=1)

    def counts(self, arm: str, ref: np.ndarray) -> tuple:
        ma, n_rem = self.match, 0
        if arm != "is":
            rem = self.removed(arm)
            n_rem = int(rem.sum())
            ma = self.match.copy()
            ma[self.s[rem], self.r[rem]] = False
        pred = S5R.predict(ma, self.u.rows, self.u.classes)
        return int(np.sum(pred == self.u.y)), int(np.sum(pred != ref)), n_rem


def choose_jobs(jobs: dict, n: int) -> list:
    """Seeded choice: first jobs that bring a new value of condition, family, node or encoding, then a new combination of
    them, then a new read law, then the rest in seeded order."""
    names = sorted(jobs)
    order = [names[i] for i in np.random.default_rng([SAMPLE_SEED, 1]).permutation(len(names))]
    if n >= len(order):
        return names
    seen, out = set(), []

    def marks(name):
        j = jobs[name]
        v = (j["condition"], j["ks"][0], j["node"], j["top"])
        return [("value", i, x) for i, x in enumerate(v)], ("class",) + v, ("law", json.dumps(j["read"]))
    while len(out) < n:
        def gain(name):
            single, cls, law = marks(name)
            return (sum(m not in seen for m in single), cls not in seen, law not in seen)
        best = max((x for x in order if x not in out), key=gain)            # the first of the best in seeded order
        single, cls, law = marks(best)
        seen.update(single + [cls, law])
        out.append(best)
    return out


def choose_units(units: list, n: int, job_no: int) -> list:
    """Indices of n units: the datasets in turn, within a dataset in an order seeded per job."""
    if n >= len(units):
        return list(range(len(units)))
    datasets = list(dict.fromkeys(u[0] for u in units))
    queues = []
    for di, ds in enumerate(datasets):
        ix = [i for i, u in enumerate(units) if u[0] == ds]
        queues.append([ix[k] for k in np.random.default_rng([SAMPLE_SEED, 2, job_no, di]).permutation(len(ix))])
    out = []
    while len(out) < n:
        for q in queues:
            if q and len(out) < n:
                out.append(q.pop(0))
    return sorted(out)


def read_point(env, job: dict, rec: dict):
    return S5R.ReadPoint(env, job, ROOT / rec["pool_p"], ROOT / rec["instrument"])


def check_counts(p: Part, env, cache, jobs: dict, results: dict, n_jobs: int, n_units: int) -> list:
    have = {k: j for k, j in jobs.items() if k in results}
    chosen = choose_jobs(have, n_jobs)
    done = []
    for name in chosen:
        job, res = jobs[name], results[name]
        t_start = time.time()
        sel = choose_units(job["units"], n_units, sorted(jobs).index(name))

        def one():
            rp = read_point(env, job, res)
            for i in sel:
                ds, split, seed = job["units"][i]
                key = (ds, split, seed, job["n"], job["replicas"], job["top"])
                u = cache.unit(*key)
                w = f"jobs/{name}/{ds}|{split}|{seed}"
                bounds_of = np.c_[u.rows.cons_row, u.rows.cons_feat, u.rows.cons_kind]
                p.exact("at most one lower and one upper bound per row and feature", w, len(bounds_of),
                        len(np.unique(bounds_of, axis=0)))
                p.exact("n_test", w, int(u.y.size), res["n_test"][i])
                p.exact("c_ref", w, int(np.sum(u.ref_own == u.y)), res["c_ref"][i])
                for ti, tl in enumerate(TIMES):
                    m = Matched(rp, u, cache.pcm_of(key, u, NOISE, tl, ">".join(job["pair"])))
                    p.exact("matched", f"{w}/{tl}", int(m.s.size), res["matched"][i][ti][0])
                    for arm in arm_names():
                        cor, chg, rem = m.counts(arm, u.ref_own)
                        p.exact(f"correct {arm}", f"{w}/{tl}", cor, res["correct"][arm][i][ti][0])
                        p.exact(f"changed {arm}", f"{w}/{tl}", chg, res["changed"][arm][i][ti][0])
                        if arm != "is":
                            p.exact(f"removed {arm}", f"{w}/{tl}", rem, res["removed"][arm][i][ti][0])
        guarded(p, f"jobs/{name}", one)
        done.append({"job": name, "units": ["|".join(str(x) for x in job["units"][i]) for i in sel]})
        print(f"  {name}: {len(sel)} units ({time.time() - t_start:.1f} s)", flush=True)
    return done


# ================================================================================================ job files
def check_job_files(p: Part, jobs: dict, results: dict, on_disk: list, features: dict, s5r: dict) -> None:
    p.exact("job files of the run folder", "jobs/", sorted(jobs), sorted(on_disk))
    arms = arm_names()
    fields = ("name", "cell", "condition", "ks", "col", "read", "node", "pair", "top", "n", "units")
    for name, r in sorted(results.items()):
        if name not in jobs:
            continue
        w, j = f"jobs/{name}", jobs[name]
        for k in fields:
            p.exact("fields of the job file = plan", f"{w}/{k}", j[k], r.get(k))
        p.exact("fields of the job file = plan", f"{w}/grid", {"times": list(TIMES), "noise": [NOISE]}, r.get("grid"))
        for k, want in (("correct", arms), ("changed", arms), ("removed", arms[1:])):
            p.exact("arms of the job file", f"{w}/{k}", sorted(want), sorted(r[k]))
        shape = (len(j["units"]), len(TIMES), 1)
        c = {k: {a: np.asarray(r[k].get(a, []), float) for a in arms if k != "removed" or a != "is"}
             for k in ("correct", "changed", "removed")}
        matched, n_test = np.asarray(r["matched"], float), np.asarray(r["n_test"], float)
        shapes = {np.shape(v) for k in c for v in c[k].values()} | {matched.shape}
        if not p.exact("shape of the stored counts", w, [list(shape)], [list(s) for s in sorted(shapes)]):
            continue
        # relations between stored numbers that hold whatever the bounds are
        nt, cr = n_test[:, None, None], np.asarray(r["c_ref"], float)[:, None, None]
        q = "relations between the stored counts"
        for a in arms:
            p.true(q, f"{w}/{a}: 0 <= correct, changed <= n_test", np.all((c["correct"][a] >= 0) & (c["correct"][a] <= nt)
                                                                         & (c["changed"][a] >= 0) & (c["changed"][a] <= nt)))
            p.true(q, f"{w}/{a}: |correct - c_ref| <= changed", np.all(np.abs(c["correct"][a] - cr) <= c["changed"][a]))
        for a in arms[1:]:
            p.true(q, f"{w}/{a}: removed <= matched", np.all((c["removed"][a] >= 0) & (c["removed"][a] <= matched)))
            same = np.all(c["removed"][a] == 0, axis=(1, 2))
            p.true(q, f"{w}/{a}: no pair removed, same counts as is",
                   np.all((c["correct"][a] == c["correct"]["is"])[same]) and
                   np.all((c["changed"][a] == c["changed"]["is"])[same]))
        p.true(q, f"{w}: removed at 0.95 T >= at T >= at 1.05 T",
               np.all((c["removed"]["m8_lo"] >= c["removed"]["m8"]) & (c["removed"]["m8"] >= c["removed"]["m8_hi"])))
        # a row that fits into one segment is the undivided row
        old = s5r["jobs"](name)
        at = {tuple(u): i for i, u in enumerate(old["units"])}
        at_old = [at[tuple(u)] for u in j["units"]]
        t_old, n_old = [old["grid"]["times"].index(t) for t in TIMES], old["grid"]["noise"].index(NOISE)
        for ds in dict.fromkeys(u[0] for u in j["units"]):
            ix = np.array([i for i, u in enumerate(j["units"]) if u[0] == ds])
            for d in DIVISIONS:
                if d == "row" or segments(features[ds], d)[1].size > 1:
                    continue
                for suffix in ("", "_nu"):
                    for k in ("correct", "changed", "removed"):
                        p.counts("rows of one segment = undivided row", f"{w}/{ds}/{k} {d}{suffix}",
                                 c[k][f"row{suffix}"][ix].astype(int), c[k][d + suffix][ix].astype(int))
            if segments(features[ds], "m8")[1].size == 1:                   # then the scaled arms are those of S5r
                for a, b in (("m8_lo", "xt_lo"), ("m8_hi", "xt_hi")):
                    for k in ("correct", "changed"):
                        o = np.asarray(old[k][b])[np.array(at_old)[ix]][:, t_old, n_old]
                        p.counts("scaled thresholds of rows of one segment = S5r", f"{w}/{ds}/{k} {a}", o,
                                 np.asarray(r[k][a])[ix][:, :, 0])


# ================================================================================================ statistics
class Statistics:
    """Everything of decision.json that follows from the stored counts, the pairs and their areas."""

    def __init__(self, cfg: dict, smoke: bool, chosen: dict, results: dict, features: dict):
        self.pairs, self.jobs, self.features = chosen["pairs"], chosen["jobs"], features
        reps = cfg["smoke"]["bootstrap_replicates"] if smoke else cfg["bootstrap"]["replicates"]
        self.g = S5J.Groups(chosen["units"], reps, cfg["bootstrap"]["base_seed"], cfg["tie_dataset"])
        self.points = [(c, t) for c in CONDITIONS for t in TIMES]
        self.loss, self.share = {}, {}
        for name, j in self.jobs.items():
            r = results[name]
            nt, cr = (np.asarray(r[k], float) for k in ("n_test", "c_ref"))
            for ti, t in enumerate(TIMES):
                k = (j["cell"], j["condition"], t)
                self.loss[k] = {a: 100.0 * (cr - np.asarray(r["correct"][a], float)[:, ti, 0]) / nt for a in arm_names()}
                m = np.asarray(r["matched"], float)[:, ti, 0].sum()
                self.share[k] = {a: float(np.asarray(r["removed"][a], float)[:, ti, 0].sum() / m) for a in arm_names()[1:]}
        self.nearest = {}

    def stat(self, v: np.ndarray, limits=()) -> dict:
        """Mean over the datasets of the means over the splits, percentile interval, and the means per dataset."""
        sm = self.g.split_means(v)
        per = {ds: float(sm[ds].mean()) for ds in self.g.datasets}
        boot = self.g.boot(sm, self.g.idx, self.g.datasets)
        ci = [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))]
        for lim in limits:
            d = min(abs(e - lim) for e in ci)
            self.nearest[lim] = min(self.nearest.get(lim, math.inf), d)
        return {"mean": float(np.mean(list(per.values()))), "ci95": ci, "per_dataset": per}

    @staticmethod
    def q1(s: dict) -> str:
        lo, hi = s["ci95"]
        m = CRITERIA["q1_margin_pp"]
        return "different" if lo > m or hi < -m else ("equal" if lo >= -m and hi <= m else "open")

    @staticmethod
    def at_most(s: dict, limit: float) -> str:
        lo, hi = s["ci95"]
        return "above" if lo > limit else ("at_most" if hi <= limit else "open")

    def cells(self) -> dict:
        out = {}
        for j in self.jobs.values():
            e = out.setdefault(j["cell"], {"ks": j["ks"], "col": j["col"], "points": {}})
            for t in TIMES:
                k = (j["cell"], j["condition"], t)
                pt = {"loss_is_pp": self.stat(self.loss[k]["is"])["mean"]}
                for a in arm_names()[1:]:
                    s = self.stat(self.loss[k][a] - self.loss[k]["is"], (CRITERIA["cost_tol_pp"], CRITERIA["cost_large_pp"]))
                    pt[a] = {"cost_pp": s["mean"], "ci95": s["ci95"], "per_dataset": s["per_dataset"],
                             "at_most": self.at_most(s, CRITERIA["cost_tol_pp"]),
                             "above_large": bool(s["ci95"][0] > CRITERIA["cost_large_pp"]), "removed_share": self.share[k][a]}
                e["points"][f"{j['condition']}|{t}"] = pt
        return out

    def pair(self, q: dict) -> dict:
        out = {k: q[k] for k in ("scenario", "group", "U_node", "M_node", "U", "M", "col", "r_cell", "area_U", "area_M")}
        out["sizes"] = {}
        margin, tol = CRITERIA["q1_margin_pp"], CRITERIA["q2_tol_pp"]
        for d in DIVISIONS:
            points, q1s, q2s, fails, largest = {}, [], [], False, -math.inf
            for c, t in self.points:
                lu, lm = self.loss[(q["cells"]["U"], c, t)], self.loss[(q["cells"]["M"], c, t)]
                ideal = self.stat(lm["is"] - lu["is"])
                ideal_worse = self.q1(ideal) == "different" and ideal["mean"] > 0
                pt = {}
                for rd in READINGS:
                    a = d if rd == "static" else f"{d}_nu"
                    diff = self.stat(lm[a] - lu[a], (margin, -margin))
                    cost = self.stat((lm[a] - lm["is"]) - (lu[a] - lu["is"]), (tol,))
                    v1, v2 = self.q1(diff), self.at_most(cost, tol)
                    by_leakage = v2 == "above" or (v1 == "different" and diff["mean"] > 0 and not ideal_worse)
                    cause = None
                    if by_leakage:
                        cause = "leakage"
                    elif v1 == "different":
                        cause = "M_better" if diff["mean"] < 0 else "ideal_sensing"
                    pt[rd] = {"diff_pp": {k: diff[k] for k in ("mean", "ci95")},
                              "cost_diff_pp": {k: cost[k] for k in ("mean", "ci95")}, "q1": v1, "q2": v2, "cause": cause}
                    q1s.append(v1)
                    q2s.append(v2)
                    fails |= by_leakage
                    largest = max(largest, cost["mean"])
                points[f"{c}|{t}"] = pt
            out["sizes"][d] = {
                "points": points,
                "Q1": "different" if "different" in q1s else ("equal" if set(q1s) == {"equal"} else "open"),
                "Q2": "above" if "above" in q2s else ("at_most" if set(q2s) == {"at_most"} else "open"),
                "fails_by_leakage": bool(fails), "largest_cost_diff_pp": largest}
        au, am = q["area_U"], q["area_M"]
        m_of = {d: DIVISIONS[d][0] for d in SIZES_READ}
        out["amplifier_area_um2"] = {d: m * (CRITERIA["r_max"] * au - am) / (1.0 - CRITERIA["r_max"]) for d, m in m_of.items()}
        out["ratio_with_amplifiers"] = {d: {str(a): (m * am + a) / (m * au + a) for a in AREAS} for d, m in m_of.items()}
        return out

    def everything(self) -> dict:
        cells, pairs = self.cells(), [self.pair(q) for q in self.pairs]
        targets = list(dict.fromkeys(target_of(q) for q in self.pairs))
        read = {}
        for d in DIVISIONS:
            read[d] = {}
            for t in targets + ["all"]:
                rs = [r["sizes"][d] for q, r in zip(self.pairs, pairs) if t in ("all", target_of(q))]
                read[d][t] = {"pairs": len(rs), "fail_by_leakage": sum(r["fails_by_leakage"] for r in rs),
                              "Q1": {v: sum(r["Q1"] == v for r in rs) for v in ("equal", "open", "different")},
                              "Q2": {v: sum(r["Q2"] == v for r in rs) for v in ("at_most", "open", "above")},
                              "largest_cost_diff_pp": summary(r["largest_cost_diff_pp"] for r in rs)}
            cost = {}
            for c, t in self.points:
                for rd in READINGS:
                    es = [e["points"][f"{c}|{t}"][d if rd == "static" else f"{d}_nu"] for e in cells.values()]
                    cost[f"{c}|{t}|{rd}"] = {"cost_pp": summary(e["cost_pp"] for e in es),
                                             "above_large": sum(e["above_large"] for e in es),
                                             "at_most": sum(e["at_most"] == "at_most" for e in es)}
            read[d]["cost"] = cost
        labels, free = {}, []
        for d in SIZES_READ:
            for t in targets:
                n = read[d][t]["fail_by_leakage"]
                labels[f"Q1s|{d}|{t}"] = "NO_PAIR_FAILS" if n == 0 else f"PAIRS_FAIL_{n}"
            if read[d]["all"]["fail_by_leakage"] == 0:
                free.append(DIVISIONS[d][0])
        labels["Q1s|largest_segment_without_a_failing_pair"] = max(free) if free else "NONE"
        labels["Q2s|cells_above_1pp"] = {d: max(e["above_large"] for e in read[d]["cost"].values())
                                         for d in ("row",) + SIZES_READ}
        return {
            "cells": cells, "pairs": pairs, "read": read, "labels_if_gate_passed": labels,
            "amplifiers_per_row": {d: {ds: int(segments(n, d)[1].size) for ds, n in self.features.items()} for d in SIZES_READ},
            "amplifier_area_um2": {d: summary(r["amplifier_area_um2"][d] for r in pairs) for d in SIZES_READ},
            "pairs_at_most_r_max": {d: {str(a): sum(r["ratio_with_amplifiers"][d][str(a)] <= CRITERIA["r_max"] for r in pairs)
                                        for a in AREAS} for d in SIZES_READ}}


LARGEST = "Q1s|largest_segment_without_a_failing_pair"


def with_plain_size(labels):
    """The labels with the largest segment as a number of cells, however it is written."""
    if not isinstance(labels, dict) or LARGEST not in labels:
        return labels
    v = labels[LARGEST]
    m = re.fullmatch(r"m?(\d+)( cells)?", str(v)) if not isinstance(v, bool) else None
    return {**labels, LARGEST: int(m.group(1)) if m else v}


def check_statistics(p: Part, dec: dict, mine: dict) -> None:
    for sec in ("read", "amplifiers_per_row", "amplifier_area_um2", "pairs_at_most_r_max", "cells"):
        p.tree(sec, sec, mine[sec], dec.get(sec))
    p.tree("labels_if_gate_passed", "labels_if_gate_passed", with_plain_size(mine["labels_if_gate_passed"]),
           with_plain_size(dec.get("labels_if_gate_passed")))
    stored = dec.get("pairs", [])
    p.exact("pairs", "pairs (number)", len(mine["pairs"]), len(stored))
    p.tree("pairs", "pairs", {pair_id(r): r for r in mine["pairs"]}, {pair_id(r): r for r in stored})


# ================================================================================================ R1s, R2s
def check_r1s(p: Part, results: dict, s5r: dict) -> dict:
    values, failed = 0, []
    for name, r in sorted(results.items()):
        old = s5r["jobs"](name)
        at = {tuple(u): i for i, u in enumerate(old["units"])}
        ix = np.array([at[tuple(u)] for u in r["units"]])
        ti, ni = [old["grid"]["times"].index(t) for t in TIMES], old["grid"]["noise"].index(NOISE)

        def of_s5r(a):
            return np.asarray(a)[ix][:, ti, ni][:, :, None]
        n0, bad0 = p.compared, p.differ
        for a, b in S5R_ARM.items():
            for k in ("correct", "changed"):
                p.counts(f"{k} {a} = S5r {b}", f"jobs/{name}", of_s5r(old[k][b]), r[k][a])
        for a, b in S5R_REMOVED.items():
            p.counts(f"removed {a} = S5r {b}", f"jobs/{name}", of_s5r(old[b]), r["removed"][a])
        n, bad = p.compared - n0, p.differ - bad0
        same = all(r.get(k) == old[k] for k in ("sha_p", "sha_instrument", "sha_pool_r"))
        p.tree("r1s record of the job file", f"jobs/{name}/r1s",
               {"values": n, "differ": bad, "same_files": same, "pass": bad == 0 and same}, r.get("r1s"), 0.0)
        p.counts("matched = S5r", f"jobs/{name}", of_s5r(old["matched"]), r["matched"])
        for k in ("n_test", "c_ref"):
            p.counts(f"{k} = S5r", f"jobs/{name}", np.asarray(old[k])[ix], r[k])
        values += n
        if bad or not same:
            failed.append(name)
    return {"jobs": len(results), "values": values, "failed": failed, "pass": not failed}


def check_r2s(p: Part, mine: dict, s5r: dict, smoke: bool) -> dict:
    """The undivided row against the decision of S5r: differences of every pair (main run: compared value by value)."""
    old = {pair_id(r): r for r in s5r["dec"]["sources"]["each"]["pairs"]}
    differ, largest = [], 0.0
    for r in mine["pairs"]:
        o, s, w = old[pair_id(r)], r["sizes"]["row"], pair_id(r)
        a, b = [s["Q1"], s["Q2"], s["fails_by_leakage"]], [o["Q1r"], o["Q2r"], o["fails_by_leakage"]]
        if a != b:
            differ.append([r["scenario"], r["group"]])
        if not smoke:
            for k, x, y in zip(("Q1", "Q2", "fails_by_leakage"), a, b):
                p.exact("readings of the undivided row = S5r", f"{w}/{k}", x, y)
        for pk, pt in s["points"].items():
            c, t = pk.split("|")
            for rd in READINGS:
                so = o["conditions"][c]["points"][f"{t}|{NOISE}"]["arms"][S5R_READING[rd]]
                for f in ("diff_pp", "cost_diff_pp"):
                    x = [pt[rd][f]["mean"]] + pt[rd][f]["ci95"]
                    y = [so[f]["mean"]] + so[f]["ci95"]
                    largest = max([largest] + [abs(i - k) for i, k in zip(x, y)])
                    if not smoke:
                        for i, nm in enumerate(("mean", "lower end", "upper end")):
                            p.close("means and intervals of the undivided row = S5r", f"{w}/{pk}/{rd}/{f} {nm}", x[i], y[i])
                if not smoke:
                    for f in ("q1", "q2", "cause"):
                        p.exact("readings of the points of the undivided row = S5r", f"{w}/{pk}/{rd}/{f}", pt[rd][f], so[f])
    if not smoke:
        cells5 = s5r["dec"]["cells"]
        for cn, e in mine["cells"].items():
            for pk, pt in e["points"].items():
                c, t = pk.split("|")
                so = cells5[f"{c}__{cn}"]["points"][f"{t}|{NOISE}"]
                w = f"cells/{cn}/{pk}"
                p.close("cells with the undivided row = S5r", f"{w}/loss_is_pp", pt["loss_is_pp"], so["loss_pp"]["is"])
                for a, b in (("row", "xt"), ("row_nu", "xt_nu")):
                    p.close("cells with the undivided row = S5r", f"{w}/{a}", pt[a]["cost_pp"], so["cost_pp"][b]["mean"])
                    for i in range(2):
                        p.close("cells with the undivided row = S5r", f"{w}/{a}/ci95[{i}]", pt[a]["ci95"][i],
                                so["cost_pp"][b]["ci95"][i])
                    p.close("cells with the undivided row = S5r", f"{w}/{a}/removed_share", pt[a]["removed_share"],
                            so["removed_share"][b])
    return {"pairs": len(mine["pairs"]), "readings_that_differ": sorted(differ), "largest_deviation_pp": largest,
            "pass": smoke or (not differ and largest <= TOL)}


# ================================================================================================ R4s
def check_r4s(p: Part, env, cache, cfg: dict, smoke: bool, plan: dict, jobs: dict, rows: dict, on_disk: list) -> dict:
    planned = [e["job"] for e in plan["row_check"]]
    p.exact("row files of the run folder", "rows/", sorted(planned), sorted(on_disk))
    rule, rc = ROW_RULES, cfg["row_check"]
    acc = {s: {"plain": [], "plain_late": 0, "upper": 0, "inside": 0, "same": 0, "cases": 0} for s in rule["sizes"]}
    for name in planned:
        rec = rows.get(name)
        if rec is None:
            continue
        j = jobs[name]
        p.exact("fields of the row file", f"rows/{name}", [name, [j["condition"], j["ks"][0]]],
                [rec.get("job"), rec.get("task_class")])
        p.exact("fields of the row file", f"rows/{name}/references", sorted(rule["sizes"]), sorted(rec["references"]))
        rp = guarded(p, f"rows/{name}: pools", lambda: read_point(env, j, rec))
        state, seen = {}, set()
        per_point = {}
        for ci, c in enumerate(rec["cases"]):
            size, w = c["size"], f"rows/{name}/case {ci}"
            ref, m = rec["references"][size], DIVISIONS[size][0]
            a = acc[size]
            a["cases"] += 1
            # what the plan allows
            who = (size, *c["unit"], c["time"])
            per_point[who] = per_point.get(who, 0) + 1
            ident = who + (c["sample"], c["row"], c["segment"])
            p.true("row-check cases: allowed by the plan", f"{w}: unit, point and range of S",
                   c["unit"] in rule["units"] and [c["time"], c["noise"]] in rule["points"] and ident not in seen
                   and rc["s_range"][0] <= c["S"] <= rc["s_range"][1])
            seen.add(ident)
            # arithmetic of the case
            pred, pred_nu = ref["t_s"] * c["threshold"] / c["S"], ref["t_s"] * c["threshold"] / c["S_nu"]
            p.close("row-check cases: predictions (relative)", f"{w}/t_pred", pred, c["t_pred"], TOL_TIME_REL, pred)
            p.close("row-check cases: predictions (relative)", f"{w}/t_pred_nu", pred_nu, c["t_pred_nu"], TOL_TIME_REL, pred_nu)
            p.exact("row-check cases: side of the threshold", f"{w}/mismatch_model", bool(c["S"] >= c["threshold"]),
                    c["mismatch_model"])
            crossed = c["t_sim"] is not None and math.isfinite(c["t_sim"])
            p.exact("row-check cases: side of the threshold", f"{w}/mismatch_spice", bool(crossed and c["t_sim"] <= ref["t_s"]),
                    c["mismatch_spice"])
            p.true("row-check cases: crossing within the simulated time", f"{w}/t_sim",
                   not crossed or 0 < c["t_sim"] <= c["t_stop"])
            p.exact("row-check cases: simulated time", f"{w}/t_stop", ref["t_stop"], c["t_stop"])
            # classification
            ln = math.log(c["t_sim"] / pred) if crossed else None
            if c["S"] - c["S_nu"] >= rule["upper_part"] * c["S"]:
                a["upper"] += 1
                if crossed:
                    a["inside"] += ln >= -rule["tol_ln"] and math.log(c["t_sim"] / pred_nu) <= rule["tol_ln"]
                else:
                    a["inside"] += pred_nu * math.exp(rule["tol_ln"]) >= c["t_stop"]
            elif crossed:
                a["plain"].append(ln)
            else:
                a["plain_late"] += 1
            a["same"] += c["mismatch_model"] == c["mismatch_spice"]

            # sums, threshold and content of the segment from the pools
            def from_pools():
                ds, split, seed = c["unit"]
                k = (ds, split, seed, c["time"])
                if k not in state:
                    key = (ds, split, seed, j["n"], j["replicas"], j["top"])
                    u = cache.unit(*key)
                    m_ = Matched(rp, u, cache.pcm_of(key, u, c["noise"], c["time"], ">".join(j["pair"])))
                    state[k] = (m_, {(s, nu): m_.sums(s, nu) for s in rule["sizes"] for nu in (False, True)})
                m_, sums = state[k]
                hit = np.flatnonzero((m_.s == c["sample"]) & (m_.r == c["row"]))
                if not p.exact("row-check cases from the pools: row matches", w, 1, int(hit.size)):
                    return
                seg, m_g = segments(m_.n_feat, size)
                g = c["segment"]
                if not p.true("row-check cases from the pools: full segment", w, 0 <= g < m_g.size and m_g[g] == m):
                    return
                for q, nu in (("S", False), ("S_nu", True)):
                    s_g, t_g = sums[(size, nu)]
                    p.close("row-check cases from the pools: sums (relative)", f"{w}/{q}", float(s_g[hit[0], g]), c[q],
                            TOL_SUM_REL, c[q])
                p.close("row-check cases from the pools: threshold", f"{w}/threshold", float(t_g[g]), c["threshold"])
                rw, u = m_.u.rows, m_.u
                here = (rw.cons_row == c["row"]) & (seg[rw.cons_feat] == g)
                p.exact("row-check cases from the pools: bounds of the segment", f"{w}/analog, digital",
                        [int(np.sum(here & u.analog)), int(np.sum(here & ~u.analog))], [c["analog_bounds"], c["digital"]])
            if rp is not None:
                guarded(p, f"{w}: from the pools", from_pools)
        for size, ref in rec["references"].items():
            w = f"rows/{name}/references/{size}"
            p.exact("row-check references", f"{w}/cells", DIVISIONS[size][0], ref["cells"])
            late = [ref["t_s"] * c["threshold"] / c["S_nu"] for c in rec["cases"] if c["size"] == size]
            if late:
                # within 1e-3: the cap can come from the reference segment simulated alone (t_s_alone)
                stop = min(rc["t_stop_over_slowest"] * max(late), rc["t_stop_cap_over_ts"] * ref["t_s"])
                p.close("row-check references", f"{w}/t_stop (relative)", stop, ref["t_stop"], 1e-3, stop)
        most = rc["cases_spread"] + rc["cases_near"] + rc["cases_upper"]
        for size in rule["sizes"]:
            for un in rule["units"]:
                for tl, _ in rule["points"]:
                    n = per_point.get((size, *un, tl), 0)
                    p.true("row-check cases: number per size, unit and point", f"rows/{name}/{size}/{un[0]}/{tl}: {n}",
                           0 < n <= most)
    per = {}
    for size, a in acc.items():
        ln = np.asarray(a["plain"], float)
        n_plain = int(ln.size + a["plain_late"])
        within = int(np.sum(np.abs(ln) <= rule["tol_ln"]))
        med = float(np.median(ln)) if ln.size else None
        ok = n_plain > 0 and within >= rule["share"] * n_plain and med is not None and abs(med) <= rule["median_tol_ln"] \
            and a["inside"] >= rule["share"] * a["upper"] and (smoke or n_plain >= rule["min_plain_cases_per_size"])
        per[size] = {"cases": a["cases"], "plain": n_plain, "plain_within": within, "plain_median_ln": med,
                     "plain_largest_abs_ln": float(np.max(np.abs(ln))) if ln.size else None, "upper": a["upper"],
                     "upper_inside": int(a["inside"]), "same_side": int(a["same"]), "pass": bool(ok)}
    return {"per_size": per, "pass": all(e["pass"] for e in per.values())}


# ================================================================================================ main
def run_folder(text: str) -> Path:
    run = Path(text)
    if not run.is_absolute():
        run = ROOT / run if (ROOT / run).is_dir() else Path.cwd() / run
    return run.resolve()


def main() -> int:
    ap = argparse.ArgumentParser(description="S6a independent check (R3s)")
    ap.add_argument("--run", "--run-dir", dest="run", required=True, help="run folder (or a copy of one)")
    ap.add_argument("--jobs", type=int, default=0, help="jobs recomputed from the pools (default 24; a smoke run: all)")
    ap.add_argument("--units", type=int, default=0, help="units per recomputed job (default 10; a smoke run: all)")
    ap.add_argument("--out", help="file for the result (default <run>/independent_check.json)")
    args = ap.parse_args()
    run = run_folder(args.run)
    if not run.is_dir():
        print(f"no run folder {relative(run)}")
        print("FAIL")
        return 1
    out_path = Path(args.out) if args.out else run / "independent_check.json"
    try:
        return check(run, args, out_path)
    except Exception as exc:  # noqa: BLE001
        # a run whose files cannot be read does not pass, and an older result of the check does not stay in place
        error = f"{type(exc).__name__}: {relative(exc)}"
        S5J.write_json(out_path, {"check": "R3s", "experiment": "S6a", "run": run.name, "pass": False, "complete": False,
                                  "error": error}, indent=1)
        print(f"the check could not be carried out: {error}")
        print("FAIL")
        return 1


def check(run: Path, args, out_path: Path) -> int:
    t_start = time.time()
    cfg, plan, info = (S5R.load(run / f) for f in ("config_used.json", "plan.json", "run_info_init.json"))
    smoke = bool(info.get("smoke"))
    parts = {k: Part(k) for k in ("plan", "inputs", "job_files", "counts_from_pools", "statistics", "R1s", "R2s", "R4s",
                                  "gate")}
    r5r_run = ROOT / cfg["s5r_run"]
    s5r_cfg = S5R.load(r5r_run / "config_used.json")
    env = S5J.Env(s5r_cfg)
    old_jobs = {}

    def s5r_job(name):
        if name not in old_jobs:
            old_jobs[name] = S5R.load(r5r_run / "jobs" / f"{name}.json")
        return old_jobs[name]
    s5r = {"cfg": s5r_cfg, "env": env, "plan": S5R.load(r5r_run / "plan.json"),
           "dec": S5R.load(r5r_run / "decision.json"), "jobs": s5r_job}

    print("plan from the S5p and S5r records", flush=True)
    chosen = guarded(parts["plan"], "plan", lambda: check_plan(parts["plan"], cfg, plan, info, smoke, s5r))
    if chosen is None:
        chosen = {"pairs": plan["pairs"], "jobs": {j["name"]: j for j in plan["jobs"]}, "units": plan["jobs"][0]["units"]}
    jobs = chosen["jobs"]
    disk = {k: sorted(f.stem for f in (run / k).glob("*.json")) for k in ("jobs", "rows")}
    results = {n: S5R.load(run / "jobs" / f"{n}.json") for n in disk["jobs"] if n in jobs}
    rows = {n: S5R.load(run / "rows" / f"{n}.json") for n in disk["rows"] if n in jobs}
    dec = S5R.load(run / "decision.json") if (run / "decision.json").exists() else None
    missing = sorted(set(jobs) - set(results))
    complete = not missing and dec is not None and {e["job"] for e in plan["row_check"]} <= set(rows)
    features = {ds: int(N.bundle(ds, 0, env.cfg4["bits"])["x"].shape[1]) for ds in env.cfg4["datasets"]}

    print("input files", flush=True)
    r0 = guarded(parts["inputs"], "inputs", lambda: check_inputs(parts["inputs"], cfg, plan, info, results, rows, s5r),
                 {"R0s": False, "changed": None})
    print("job files", flush=True)
    guarded(parts["job_files"], "job files", lambda: check_job_files(parts["job_files"], jobs, results, disk["jobs"], features,
                                                                    s5r))
    r1s = guarded(parts["R1s"], "R1s", lambda: check_r1s(parts["R1s"], results, s5r), {"pass": False})
    print("counts from the pools and instruments", flush=True)
    cache = S5R.Cache(env)
    n_jobs = args.jobs or (len(jobs) if smoke else JOBS_MAIN)
    n_units = args.units or (len(chosen["units"]) if smoke else UNITS_MAIN)
    sample = check_counts(parts["counts_from_pools"], env, cache, jobs, results, n_jobs, n_units)
    print("row check", flush=True)
    r4s = guarded(parts["R4s"], "R4s", lambda: check_r4s(parts["R4s"], env, cache, cfg, smoke, plan, jobs, rows,
                                                         disk["rows"]), {"pass": False})
    mine, nearest = None, {}
    if complete:
        print("statistics from the stored counts", flush=True)
        st = guarded(parts["statistics"], "statistics", lambda: Statistics(cfg, smoke, chosen, results, features))
        mine = guarded(parts["statistics"], "statistics", st.everything) if st is not None else None
        if mine is not None:
            nearest = {f"{k:g} pp": v for k, v in sorted(st.nearest.items())}
            guarded(parts["statistics"], "comparison", lambda: check_statistics(parts["statistics"], dec, mine))
            r2s = guarded(parts["R2s"], "R2s", lambda: check_r2s(parts["R2s"], mine, s5r, smoke), {"pass": False})
            g = parts["gate"]
            changed = r0["changed"]
            gate = {"R0s": {"pass": r0["R0s"]}, "R1s": r1s, "R2s": r2s, "R4s": r4s,
                    "R5s": {"changed": changed, "pass": changed == []}}
            gate["pass"] = all(e["pass"] for e in gate.values())
            stored = json.loads(json.dumps(dec.get("gate", {})))
            stored.get("R2s", {}).pop("note", None)
            if isinstance(stored.get("R2s", {}).get("readings_that_differ"), list):
                stored["R2s"]["readings_that_differ"].sort()
            g.tree("gate", "gate", gate, stored)
            labels = with_plain_size(mine["labels_if_gate_passed"]) if gate["pass"] and not smoke else {}
            g.tree("labels", "labels", labels, with_plain_size(dec.get("labels")))
            known = {"gate", "labels", "labels_if_gate_passed", "read", "amplifiers_per_row", "amplifier_area_um2",
                     "pairs_at_most_r_max", "pairs", "cells", "end_jst"}
            g.exact("sections of decision.json", "sections", sorted(known), sorted(dec))
    else:
        parts["statistics"]._count("evaluation", False, "run", "complete", f"{len(missing)} jobs without a file, decision.json "
                                   f"{'present' if dec is not None else 'missing'}", why="the run is not complete")
    for m in NOT_READ:
        parts["plan"].exact("not imported", m, False, m in sys.modules)

    rep = {k: q.report() for k, q in parts.items()}
    if smoke:
        rep["R2s"] = {**rep["R2s"], "pass": rep["R2s"]["values_that_differ"] == 0,
                      "note": "not read on a smoke run: its units are a part of those of S5r"}
    total, differ = (sum(e[k] for e in rep.values()) for k in ("values_compared", "values_that_differ"))
    ok = bool(complete and all(e["pass"] for e in rep.values()))
    out = {"check": "R3s", "experiment": "S6a", "run": run.name, "smoke": smoke,
           "date_jst": S5J.now_jst().isoformat(timespec="seconds"), "pass": ok, "complete": complete,
           "values_compared": total, "values_that_differ": differ, "parts": rep,
           "first_differences": [b for q in parts.values() for b in q.bad[:15]],
           "recomputed_from_pools": {"jobs": len(sample), "jobs_of_the_run": len(jobs), "seed": SAMPLE_SEED, "sample": sample},
           "labels_recomputed": mine["labels_if_gate_passed"] if mine else None,
           "nearest_interval_end_to_a_limit": nearest,
           "tolerances": {"counts_labels_flags": "exact", "means_intervals_ratios_areas": TOL,
                          "segment_sums_relative": TOL_SUM_REL, "predicted_times_relative": TOL_TIME_REL},
           "notes": NOTES, "seconds": round(time.time() - t_start, 1)}
    S5J.write_json(out_path, S5R._plain(out), indent=1)
    print(f"S6a independent check (R3s) of {run.name}: {len(sample)} of {len(jobs)} jobs from the pools")
    for k, e in rep.items():
        print(f"  {k}: {e['values_compared']} values compared, {e['values_that_differ']} differ")
        for q, v in e["quantities"].items():
            if v["differ"]:
                print(f"    {q}: {v['differ']} of {v['compared']} differ")
    for b in out["first_differences"][:40]:
        print(f"  {b['part']}: {b['quantity']} at {b['where']}: stored {str(b['stored'])[:90]}, recomputed "
              f"{str(b['recomputed'])[:90]}" + (f" ({b['why']})" if b.get("why") else ""))
    print(f"  {total} values compared, {differ} differ; {out['seconds']} s")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
