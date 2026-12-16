"""S5q: forest accuracy of the cells chosen with the leakage condition of S5p (protocol: experiments/S5q_protocol.md).

S5p changed the final cells of both forms of the leakage condition (each, life). I run S5j Part A on the final
conditions of a confirmed S5p run the way S5o did for S5n: the S5j code (S5j_system.py, unchanged) evaluates the jobs,
and the run loop, the reading per scenario and target, the statistics and the reproduction check are those of S5o
(S5o_relaxed_accuracy.py, unchanged), with this plan handed to both modules. This file selects the conditions of one
form, checks the source run, can take the result files of identical jobs from another S5q run, compares every
condition that S5j also ran with its stored S5j job, and writes the decision.

    python experiments/S5q_accuracy.py init --form each [--smoke]                       # prints results/S5q_each_<stamp>
    python experiments/S5q_accuracy.py init --form life --reuse results/S5q_each_<stamp>
    python experiments/S5q_accuracy.py run --run results/S5q_<form>_<stamp> --budget-min 70     # repeat until done
    python experiments/S5q_accuracy.py decide --run results/S5q_<form>_<stamp>
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5j_system as J  # noqa: E402
import S5o_relaxed_accuracy as O  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

CFG = json.loads((ROOT / "experiments" / "S5q_config.json").read_text())
S5J_CFG = json.loads((ROOT / "experiments" / "S5j_config.json").read_text())
S5O_CFG = json.loads((ROOT / "experiments" / "S5o_config.json").read_text())
# The functions of S5j and S5o read their plan from the module attribute CFG; I hand both this plan. The keys that the
# job evaluation reads are those of S5j, and the grid, the criteria and the reproduction jobs are those of S5o (R4q).
J.CFG = CFG
O.CFG = CFG
FILES = ["experiments/S5q_config.json", "experiments/S5q_accuracy.py", "experiments/S5o_relaxed_accuracy.py",
         "experiments/S5o_config.json"] + list(J.FILES)
TL, NL = CFG["label_point"]["time"], CFG["label_point"]["noise"]
FORMS = tuple(CFG["source_runs"])


def dotted(d: dict, key: str):
    for k in key.split("."):
        d = d[k]
    return d


def chosen_slots(src: Path) -> set:
    """(scenario, slot) of every search of the S5p selections that chose a cell."""
    st = json.loads((src / "decision_s5p.json").read_text())["selection_statuses"]["groups"]
    out = set()
    for g, v in st.items():
        scn, group = g.split("|", 1)
        for fam in ("U", "M"):
            for node, s in v[fam].items():
                if s == "chosen":
                    out.add((scn, f"{group} {fam} {node}"))
    return out


def file_hashes() -> Dict[str, str]:
    """SHA-256 of the plan and code files named in FILES and of every module of this repository that is loaded."""
    mods = {str(Path(m.__file__).resolve().relative_to(ROOT)) for m in list(sys.modules.values())
            if getattr(m, "__file__", None) and Path(m.__file__).suffix == ".py"
            and ROOT in Path(m.__file__).resolve().parents and Path(m.__file__).exists()}
    return {f: sha256_file(ROOT / f) for f in sorted(set(FILES) | mods)}


def plan_entry(job: dict) -> dict:
    return {k: v for k, v in job.items() if k != "out"}


# ----------------------------------------------------------------------------------------------- init
def phase_init(args) -> int:
    form, smoke = args.form, bool(args.smoke)
    src = ROOT / CFG["source_runs"][form]
    ctx = J.load_ctx()
    # the S5p run must be confirmed, for the smoke as well (the smoke runs a subset of its final conditions)
    rows, pools, st = J.final_conditions(src, False)
    dec_p = json.loads((src / "decision_s5p.json").read_text())
    slots_rows = {(r["scenario"], s) for r in rows for s in r["slots"]}
    slots_sel = chosen_slots(src)
    passed = {}
    for k, f in CFG["source_checks"].items():
        d_ = json.loads((src / f).read_text())
        passed[k] = bool(d_["gate"]["pass"] if k == "gate" else d_["pass"])
    r4 = {"form": form, "form_of_source": dec_p["form"], "source_status": st["status"], "conditions": len(rows),
          "slots": len(slots_rows), "chosen_slots_of_the_selections": len(slots_sel),
          "slots_equal_chosen": slots_rows == slots_sel,
          "slots_held_once": len(slots_rows) == sum(len(r["slots"]) for r in rows),
          "source_checks_passed": passed, "keys_as_s5j": {k: CFG[k] == S5J_CFG[k] for k in CFG["same_as_s5j"]},
          "keys_as_s5o": {k: dotted(CFG, k) == dotted(S5O_CFG, k) for k in CFG["same_as_s5o"]}}
    expected = O.expected_counts(rows, slots_rows)
    n = int(json.loads((src / "config_used.json").read_text())["n_instances"])
    units = J.unit_list(ctx["cfg4"], smoke)
    sm, r1 = CFG["smoke"], CFG["r1j"]
    r1_units = [u for u in units if u[1] == r1["split"] and u[2] < (sm["r1j_device_seeds"] if smoke
                                                                  else r1["device_seeds"])]
    if smoke:
        rows = [r for r in rows if any(s.split(" ")[0] in sm["groups"] for s in r["slots"])]
    sha = file_hashes()
    if args.reuse:
        other = ROOT / args.reuse
        oi = json.loads((other / "run_info_init.json").read_text())
        od = json.loads((other / "decision_s5q.json").read_text())
        if oi["sha256"] != sha or bool(oi["smoke"]) != smoke or not od["gate"]["pass"]:
            raise SystemExit(f"--reuse {args.reuse}: other code or plan, other kind of run, or its gate did not pass")
    run = make_run_dir(ROOT / "results", f"S5q_{form}", smoke)
    (run / "jobs").mkdir()
    jobs, bad_pools = [], []
    for row in rows:
        job, bad = O.job_of(row, pools, n, units, r1_units, run / "jobs")
        jobs.append(job)
        bad_pools += bad
    r4["pools_failed"] = bad_pools
    r4["pass"] = bool(r4["form_of_source"] == form and r4["source_status"] == "confirmed" and r4["slots_equal_chosen"]
                      and r4["slots_held_once"] and not bad_pools and all(passed.values())
                      and all(r4["keys_as_s5j"].values()) and all(r4["keys_as_s5o"].values())
                      and len({j["name"] for j in jobs}) == len(jobs))
    if not r4["pass"]:
        raise SystemExit(f"R4q fails: {json.dumps(r4)}")
    for enc, top in J.TOP.items():
        jobs.append({"name": f"ref_{enc}", "part": "ref", "top": top, "n": n, "units": [list(u) for u in units],
                     "replicas": CFG["replicas"], "grid": dict(CFG["reference"]),
                     "out": str((run / "jobs" / f"ref_{enc}.json").relative_to(ROOT))})
    jobs.sort(key=lambda j: (j["part"] != "ref", j["name"]))
    # R6q: two S5j jobs, run again with their own grid and units (the full S5j units, also in a smoke run)
    rp = CFG["reproduction"]
    s5j_jobs = {j["name"]: j for j in json.loads((ROOT / rp["s5j_run"] / "jobs.json").read_text())["jobs"]}
    (run / "repro").mkdir()
    repro = []
    for nm in rp["jobs"]:
        j = dict(s5j_jobs[nm])
        if sha256_file(ROOT / j["pool_p"]) != j["sha_p"] or sha256_file(ROOT / j["pool_r"]) != j["sha_r"]:
            raise SystemExit(f"R6q: a pool of {nm} changed")
        j["out"] = str((run / "repro" / f"{nm}.json").relative_to(ROOT))
        repro.append(j)
    # result files of identical jobs from another S5q run of the same code and plan (the forms share most conditions)
    copies = {}
    if args.reuse:
        # a reproduction job has the name of a condition job, so the two lists are matched separately
        for f, mine in (("jobs.json", jobs), ("repro.json", repro)):
            theirs = {j["name"]: j for j in json.loads((other / f).read_text())["jobs"]}
            for j in mine:
                o = theirs.get(j["name"])
                if o is None or plan_entry(o) != plan_entry(j):
                    continue
                shutil.copyfile(ROOT / o["out"], ROOT / j["out"])
                copies[j["out"]] = {"from": o["out"], "sha256": sha256_file(ROOT / j["out"])}
    write_json(run / "jobs.json", {"jobs": jobs}, indent=1)
    write_json(run / "repro.json", {"s5j_run": rp["s5j_run"], "jobs": repro}, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {
        "experiment": "S5q", "form": form, "smoke": smoke, "source_run": src.name, "source_state": st,
        "n_instances": n, "units": len(units),
        "jobs": {p_: sum(j["part"] == p_ for j in jobs) for p_ in ("A", "ref")}, "reproduction_jobs": len(repro),
        "expected_per_scenario_target": expected, "R4q": r4,
        "reuse": {"run": args.reuse, "copies": copies,
                  "note": "result files copied from that run, by output path of this run"} if args.reuse else None,
        "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": sha}, indent=1)
    print(run.relative_to(ROOT))
    return 0


# ----------------------------------------------------------------------------------------------- decide
def r6_common(jobs: List[dict]) -> dict:
    """Every condition of this run that S5j also ran, against its stored S5j job: the condition and its pools must be
    the same, and the counts, a_hat, test-set sizes and reference counts must be equal for every common unit at every
    common time, PCM setting and kappa."""
    s5j = ROOT / CFG["reproduction"]["s5j_run"]
    theirs = {j["name"]: j for j in json.loads((s5j / "jobs.json").read_text())["jobs"] if j["part"] != "ref"}
    out = {"conditions": 0, "values": 0, "n_differ": 0, "differ": [], "other_condition": []}
    for j in jobs:
        o = theirs.get(j["name"])
        if j["part"] != "A" or o is None:
            continue
        keys = ("scenario", "ks", "key", "col", "L", "pair", "node", "read", "top", "n", "sha_p", "sha_r", "replicas")
        if any(j[k] != o.get(k) for k in keys):
            out["other_condition"].append(j["name"])
            continue
        mine = json.loads((ROOT / j["out"]).read_text())
        old = json.loads((s5j / "jobs" / f"{j['name']}.json").read_text())
        gm, go = mine["grid"], old["grid"]
        km, ko = [float(k) for k in gm["kappa"]], [float(k) for k in go["kappa"]]
        u_old = {tuple(u): i for i, u in enumerate(old["units"])}
        out["conditions"] += 1
        for iu, u in enumerate(mine["units"]):
            ou = u_old[tuple(u)]
            for fld in ("n_test", "c_ref"):
                out["values"] += 1
                if mine[fld][iu] != old[fld][ou]:
                    out["differ"].append([j["name"], fld, u])
            for it, tl in enumerate(gm["times"]):
                for js, nz in enumerate(gm["noise"]):
                    if tl not in go["times"] or nz not in go["noise"]:
                        continue
                    io, jo = go["times"].index(tl), go["noise"].index(nz)
                    out["values"] += 1
                    if mine["a_hat"][iu][it][js] != old["a_hat"][ou][io][jo]:
                        out["differ"].append([j["name"], "a_hat", tl, nz, u])
                    for ik, kp in enumerate(km):
                        if kp not in ko:
                            continue
                        for fld in ("correct", "changed"):
                            out["values"] += 1
                            if mine[fld][iu][it][js][ik] != old[fld][ou][io][jo][ko.index(kp)]:
                                out["differ"].append([j["name"], fld, tl, nz, kp, u])
    out["n_differ"] = len(out["differ"])
    out["differ"] = out["differ"][:20]
    out["pass"] = bool(out["conditions"] > 0 and out["n_differ"] == 0 and not out["other_condition"])
    return out


def copies_intact(info: dict) -> dict:
    """The result files taken from another S5q run still equal their source files."""
    re = info.get("reuse")
    if not re:
        return {"copies": 0, "pass": True}
    bad = [out for out, c in re["copies"].items()
           if not (sha256_file(ROOT / c["from"]) == c["sha256"] == sha256_file(ROOT / out))]
    return {"copies": len(re["copies"]), "from": re["run"], "changed": bad, "pass": not bad}


def s5j_condition_names() -> set:
    s5j = ROOT / CFG["reproduction"]["s5j_run"]
    return {j["name"] for j in json.loads((s5j / "jobs.json").read_text())["jobs"] if j["part"] != "ref"}


def new_cells(dec: dict, points: Dict[str, Dict[str, dict]], old: set) -> dict:
    """The conditions that S5j did not evaluate and the slots whose M is such a condition, read separately at every
    point: the counts of Q2q and Q1q and the spread of the added loss and of the differences M - U."""
    cond_of = {(c["scenario"], s): c["name"] for c in dec["conditions"] for s in c["slots"]}
    out = {}
    for pk, point in points.items():
        o = out[pk] = {}
        for k, e in point.items():
            cs = [c for c in e["condition_rows"] if c["name"] not in old]
            ss = [x for x in e["slot_rows"] if cond_of[(x["scenario"], x["slot"])] not in old]
            o[k] = {"conditions": len(cs), "slots": len(ss),
                    "Q2_at_most_0.25pp": O.counts([c["q2"] for c in cs], ("at_most", "open", "above")),
                    "Q2_at_most_0.1pp": O.counts([c["q2_at_0.1"] for c in cs], ("at_most", "open", "above")),
                    "Q1_within_0.5pp": O.counts([x["q1"] for x in ss], ("equal", "open", "different")),
                    "Q1_within_0.25pp": O.counts([x["q1_at_0.25"] for x in ss], ("equal", "open", "different")),
                    "added_loss_pp": O.summary([c["added_loss_pp"] for c in cs]),
                    "diff_loss_M_minus_U_pp": O.summary([x["diff_loss_pp"] for x in ss]),
                    "condition_names": sorted(c["name"] for c in cs),
                    "slot_names": sorted(f"{x['scenario']} {x['slot']}" for x in ss)}
    return out


def shared_reading(points: Dict[str, Dict[str, dict]], s5j_points: Dict[str, Dict[str, dict]], smoke: bool) -> dict:
    """The conditions and slots that S5j also holds: at one year their means and intervals must equal those read
    from the S5j run (same counts, same units, same resamples). A smoke run has other units and is not compared."""
    if smoke:
        return {"compared": 0, "max_dev_pp": None, "pass": True, "note": "smoke: other units, not compared"}
    dev, n_c, n_s = 0.0, 0, 0
    for pk, theirs in s5j_points.items():
        mine = points[pk]
        tc = {c["name"]: c for e in theirs.values() for c in e["condition_rows"]}
        ts = {(x["scenario"], x["slot"]): x for e in theirs.values() for x in e["slot_rows"]}
        for e in mine.values():
            for c in e["condition_rows"]:
                o = tc.get(c["name"])
                if o is not None:
                    n_c += 1
                    dev = max(dev, abs(o["added_loss_pp"] - c["added_loss_pp"]),
                              *(abs(x - y) for x, y in zip(o["ci95"], c["ci95"])))
            for x in e["slot_rows"]:
                o = ts.get((x["scenario"], x["slot"]))
                if o is not None and (o["U"], o["M"]) == (x["U"], x["M"]):
                    n_s += 1
                    dev = max(dev, abs(o["diff_loss_pp"] - x["diff_loss_pp"]),
                              *(abs(a_ - b_) for a_, b_ in zip(o["ci95"], x["ci95"])))
    return {"compared": n_c + n_s, "conditions": n_c, "slots": n_s, "max_dev_pp": dev,
            "pass": bool(n_c > 0 and dev == 0.0)}


def phase_decide(args) -> int:
    run = ROOT / args.run
    smoke = O.is_smoke(run)
    jobs = json.loads((run / "jobs.json").read_text())["jobs"]
    repro = json.loads((run / "repro.json").read_text())["jobs"]
    missing = [j["name"] for j in jobs + repro if not (ROOT / j["out"]).exists()]
    if missing:
        raise SystemExit(f"{len(missing)} jobs not done: {missing[:5]}")
    J.phase_decide(argparse.Namespace(run=str(run)))      # decision.json in the S5j format (R1q = R1j, R2q = R2j)
    dec = json.loads((run / "decision.json").read_text())
    info = json.loads((run / "run_info_init.json").read_text())
    form = info["form"]
    res = {j["name"]: json.loads((ROOT / j["out"]).read_text()) for j in jobs if j["part"] != "ref"}
    stat = O.stats_of(res, smoke)
    pb = json.loads((ROOT / CFG["source_runs"][form] / "decision_s5p.json").read_text())["part_b"]["s5p"]
    advantage = {}
    for k, v in pb["by_scenario_target"].items():
        scn, tg = k.split("|")
        for g in pb["groups"]:
            if g.startswith(f"{scn}|") and g.endswith(f"|{tg}"):
                advantage[g] = g.split("|", 1)[1] not in v["without_advantage"]
    q2_tol, margin = CFG["pass_rule"]["q2_added_loss_pp"], CFG["pass_rule"]["q1_margin_pp"]
    points = {f"{tl}|{nz}": O.read_point(dec, res, stat, tl, nz, q2_tol, margin, advantage, f"S5q {form}")
              for tl in CFG["reported_points"]["times"] for nz in CFG["reported_points"]["noise"]}
    per = points[f"{TL}|{NL}"]
    # completeness: every condition and slot of the S5p records has an outcome (smoke: those of its groups)
    exp, planned = info["expected_per_scenario_target"], CFG["expected_totals"][form]
    complete = {k: (per.get(k, {}).get("conditions"), per.get(k, {}).get("slots"), v["conditions"], v["slots"])
                for k, v in exp.items()}
    totals_as_planned = {k: [v["conditions"], v["slots"]] for k, v in exp.items()} == planned
    complete_ok = totals_as_planned and (smoke or all(a == c and b == d for a, b, c, d in complete.values()))
    r6 = {"s5o_form": O.r6o(run, jobs), "common_conditions": r6_common(jobs)}
    r6["pass"] = bool(r6["s5o_form"]["pass"] and r6["common_conditions"]["pass"])
    gate = {"R1q": dec["gate"]["R1j"]["pass"], "R2q": dec["gate"]["R2j"]["pass"], "R4q": info["R4q"]["pass"],
            "R6q": r6, "complete": {"pass": bool(complete_ok), "totals_as_planned": bool(totals_as_planned),
                                    "per_scenario_target": complete},
            "copies": copies_intact(info)}
    gate["reading"] = O.consistency(dec, {nz: points[f"{TL}|{nz}"] for nz in CFG["part_a"]["noise"]})
    labels = {f"S5q|{form}|{k}": (
        f"{v['verdict']}: Q1 different {v['Q1_within_0.5pp']['different']} of {v['slots']} slots "
        f"(equal {v['Q1_within_0.5pp']['equal']}, open {v['Q1_within_0.5pp']['open']}; at +-0.25 pp "
        f"equal {v['Q1_within_0.25pp']['equal']}), Q2 above {v['Q2_at_most_0.25pp']['above']} of "
        f"{v['conditions']} conditions (at most {v['Q2_at_most_0.25pp']['at_most']}, "
        f"open {v['Q2_at_most_0.25pp']['open']})") for k, v in per.items()}
    # the final S5i cells (no leakage condition), read the same way from the S5j run (for comparison, no label)
    s5j_run = ROOT / CFG["reproduction"]["s5j_run"]
    s5j_dec = json.loads((s5j_run / "decision.json").read_text())
    s5j_jobs = json.loads((s5j_run / "jobs.json").read_text())["jobs"]
    s5j_res = {j["name"]: json.loads((s5j_run / "jobs" / f"{j['name']}.json").read_text()) for j in s5j_jobs
               if j["part"] != "ref"}
    s5j_stat = O.stats_of(s5j_res, False)
    s5j_points = {f"1y|{nz}": O.read_point(s5j_dec, s5j_res, s5j_stat, "1y", nz, q2_tol, margin, None, "S5j")
                  for nz in ("unif", "0.25", "1")}
    gate["reading_s5j"] = O.consistency(s5j_dec, {nz: s5j_points[f"1y|{nz}"] for nz in ("unif", "0.25", "1")})
    gate["reading_shared"] = shared_reading(points, s5j_points, smoke)
    gate["pass"] = bool(gate["R1q"] and gate["R2q"] and gate["R4q"] and r6["pass"] and complete_ok
                        and gate["copies"]["pass"] and gate["reading"]["pass"] and gate["reading_s5j"]["pass"]
                        and gate["reading_shared"]["pass"])
    out = {"form": form, "gate": gate, "labels": labels if gate["pass"] and not smoke else {},
           "labels_if_gate_passed": labels, "per_scenario_target": per, "points": points,
           "new_cells": new_cells(dec, points, s5j_condition_names()),
           "s5j_same_reading": s5j_points, "pass_rule": CFG["pass_rule"]["text"],
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision_s5q.json", out, indent=1)
    print(json.dumps({"gate": {k: (v["pass"] if isinstance(v, dict) else v) for k, v in gate.items()},
                      "labels_if_gate_passed": labels}, indent=1))
    return 0


def main() -> int:
    os.chdir(ROOT)                  # the stored job paths are relative to the repository
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("init")
    p.add_argument("--form", required=True, choices=FORMS)
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--reuse", default=None)
    p = sub.add_parser("run")
    p.add_argument("--run", required=True)
    p.add_argument("--budget-min", type=float, default=70.0)
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": O.phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
