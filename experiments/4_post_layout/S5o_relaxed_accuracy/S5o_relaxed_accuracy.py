"""S5o: forest accuracy of the cells chosen at the relaxed targets of S5n (protocol: experiments/S5o_protocol.md).

I run S5j Part A with the S5j code (S5j_system.py, unchanged) on the final conditions of the confirmed S5n run: the
same forests, units, PCM settings, replica estimate, statistics and intervals, at t0 and one year, with uniform drift
and with the AIHWKit statistics at s = 0.25 and 1, kappa 0 (ideal cell) and 1 (the cell). This file selects the
conditions, runs the jobs, reproduces two S5j jobs in this environment, and reads the S5j statistics per scenario and
target against the pass rule fixed in the S5n protocol (one year, s = 1).

    python experiments/S5o_relaxed_accuracy.py init [--smoke]                       # prints results/S5o_<stamp>
    python experiments/S5o_relaxed_accuracy.py run --run results/S5o_<stamp> --budget-min 100   # repeat until done
    python experiments/S5o_relaxed_accuracy.py decide --run results/S5o_<stamp>
"""
from __future__ import annotations

import argparse
import json
import multiprocessing
import os
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5j_system as J  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

CFG = json.loads((ROOT / "experiments" / "S5o_config.json").read_text())
S5J_CFG = json.loads((ROOT / "experiments" / "S5j_config.json").read_text())
# The S5j functions read their plan from the module attribute CFG; I hand them this plan. The keys that the job
# evaluation reads (units, replicas, PCM temperature, random streams, R1j units) are those of S5j (R4o), and the
# reproduction jobs (R6o) show that a job evaluates here exactly as it did in S5j.
J.CFG = CFG
FILES = ["experiments/S5o_config.json", "experiments/S5o_relaxed_accuracy.py"] + list(J.FILES)
TL, NL = CFG["label_point"]["time"], CFG["label_point"]["noise"]


def is_smoke(run: Path) -> bool:
    return run.name.endswith("_smoke")


def target_of(slot: str) -> str:
    """Error target (LSB) of a slot such as 'W15|linear|0.4 M supply>dac_remap'."""
    return slot.split(" ")[0].split("|")[-1]


def chosen_slots(src: Path) -> set:
    """(scenario, slot) of every search of the S5n selections that chose a cell."""
    st = json.loads((src / "decision_s5n.json").read_text())["selection_statuses"]["groups"]
    out = set()
    for g, v in st.items():
        scn, group = g.split("|", 1)
        for fam in ("U", "M"):
            for node, s in v[fam].items():
                if s == "chosen":
                    out.add((scn, f"{group} {fam} {node}"))
    return out


def expected_counts(rows: List[dict], slots: set) -> Dict[str, dict]:
    """Conditions and M slots (with the U they replace) per scenario and target, from the S5n records."""
    out: Dict[str, dict] = {}
    for r in rows:
        tg = {target_of(s) for s in r["slots"]}
        assert len(tg) == 1, r["ks"]
        out.setdefault(f"{r['scenario']}|{tg.pop()}", {"conditions": 0, "slots": 0})["conditions"] += 1
    for scn, s in slots:
        group, fam, nodes = s.split(" ")
        if fam == "M":
            assert (scn, f"{group} U {nodes.split('>')[0]}") in slots, s
            out[f"{scn}|{target_of(s)}"]["slots"] += 1
    return dict(sorted(out.items()))


def job_of(row: dict, pools: dict, n: int, units: list, r1_units: list, out_dir: Path) -> tuple:
    key = J.Q.parse_ks(row["ks"])
    fam, node, d, k, inv, w, l = key
    tp, tr = row["pair"].split(">")
    files, hashes, bad = {}, {}, []
    for role, tg in (("p", tp), ("r", tr)):
        rec = pools[f"{J.N.hw_name((k, inv, w, l))}@{tg}"]
        f = ROOT / rec["file"]
        stored = json.loads(f.with_suffix(".json").read_text())["sha256"]
        hashes[role] = sha256_file(f)
        if not rec["pass"] or hashes[role] != stored:
            bad.append(rec["file"])
        files[role] = rec["file"]
    name = J.cname(row)
    grid = CFG["part_a"]
    job = {"name": name, "part": "A", "scenario": row["scenario"], "ks": row["ks"], "key": list(key),
           "col": row["col"], "L": row["L"], "pair": row["pair"], "slots": row["slots"], "node": node,
           "read": row["read"], "top": J.TOP["W14"] if row["col"].startswith("e14") else J.TOP["W15"],
           "n": n, "pool_p": files["p"], "pool_r": files["r"], "sha_p": hashes["p"], "sha_r": hashes["r"],
           "units": [list(u) for u in units], "r1j_units": [list(u) for u in r1_units], "replicas": CFG["replicas"],
           "grid": {k_: grid[k_] for k_ in ("times", "noise", "kappa")},
           "out": str((out_dir / f"{name}.json").relative_to(ROOT))}
    return job, bad


# ----------------------------------------------------------------------------------------------- init
def phase_init(args) -> int:
    run = make_run_dir(ROOT / "results", "S5o", args.smoke)
    src = ROOT / CFG["source_run"]
    ctx = J.load_ctx()
    # the S5n run must be confirmed, for the smoke as well (the smoke runs a subset of its final conditions)
    rows, pools, st = J.final_conditions(src, False)
    slots_rows = {(r["scenario"], s) for r in rows for s in r["slots"]}
    slots_sel = chosen_slots(src)
    sc = CFG["source_checks"]
    passed = {}
    for k, f in sc.items():
        d_ = json.loads((src / f).read_text())
        passed[k] = bool(d_["gate"]["pass"] if k == "gate" else d_["pass"])
    r4 = {"source_status": st["status"], "conditions": len(rows), "slots": len(slots_rows),
          "chosen_slots_of_the_selections": len(slots_sel), "slots_equal_chosen": slots_rows == slots_sel,
          "slots_held_once": len(slots_rows) == sum(len(r["slots"]) for r in rows),
          "source_checks_passed": passed, "keys_as_s5j": {k: CFG[k] == S5J_CFG[k] for k in CFG["same_as_s5j"]}}
    expected = expected_counts(rows, slots_rows)
    c5i = json.loads((src / "config_used.json").read_text())
    n = int(c5i["n_instances"])
    units = J.unit_list(ctx["cfg4"], args.smoke)
    sm, r1 = CFG["smoke"], CFG["r1j"]
    r1_units = [u for u in units if u[1] == r1["split"] and u[2] < (sm["r1j_device_seeds"] if args.smoke
                                                                  else r1["device_seeds"])]
    if args.smoke:
        rows = [r for r in rows if any(s.split(" ")[0] in sm["groups"] for s in r["slots"])]
    (run / "jobs").mkdir()
    jobs, bad_pools = [], []
    for row in rows:
        job, bad = job_of(row, pools, n, units, r1_units, run / "jobs")
        jobs.append(job)
        bad_pools += bad
    r4["pools_failed"] = bad_pools
    r4["pass"] = bool(r4["source_status"] == "confirmed" and r4["slots_equal_chosen"] and r4["slots_held_once"]
                      and not bad_pools and all(passed.values()) and all(r4["keys_as_s5j"].values())
                      and len({j["name"] for j in jobs}) == len(jobs))
    if not r4["pass"]:
        raise SystemExit(f"R4o fails: {json.dumps(r4)}")
    for enc, top in J.TOP.items():
        jobs.append({"name": f"ref_{enc}", "part": "ref", "top": top, "n": n, "units": [list(u) for u in units],
                     "replicas": CFG["replicas"], "grid": dict(CFG["reference"]),
                     "out": str((run / "jobs" / f"ref_{enc}.json").relative_to(ROOT))})
    jobs.sort(key=lambda j: (j["part"] != "ref", j["name"]))
    # R6o: two S5j jobs, run again with their own grid and units (the full S5j units, also in a smoke run)
    rp = CFG["reproduction"]
    s5j_jobs = {j["name"]: j for j in json.loads((ROOT / rp["s5j_run"] / "jobs.json").read_text())["jobs"]}
    (run / "repro").mkdir()
    repro = []
    for nm in rp["jobs"]:
        j = dict(s5j_jobs[nm])
        if sha256_file(ROOT / j["pool_p"]) != j["sha_p"] or sha256_file(ROOT / j["pool_r"]) != j["sha_r"]:
            raise SystemExit(f"R6o: a pool of {nm} changed")
        j["out"] = str((run / "repro" / f"{nm}.json").relative_to(ROOT))
        repro.append(j)
    write_json(run / "jobs.json", {"jobs": jobs}, indent=1)
    write_json(run / "repro.json", {"s5j_run": rp["s5j_run"], "jobs": repro}, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {
        "experiment": "S5o", "smoke": args.smoke, "source_run": src.name, "source_state": st, "n_instances": n,
        "units": len(units), "jobs": {p_: sum(j["part"] == p_ for j in jobs) for p_ in ("A", "ref")},
        "reproduction_jobs": len(repro), "expected_per_scenario_target": expected, "R4o": r4,
        "start_jst": now_jst().isoformat(timespec="seconds"),
        "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT))
    return 0


# ----------------------------------------------------------------------------------------------- run
def _job(job: dict) -> dict:
    # the job paths are stored relative to the repository; the S5j job function takes them as given
    return J.job_fn(dict(job, out=str(ROOT / job["out"])))


def phase_run(args) -> int:
    """As the S5j run phase: no job starts after the budget, running jobs finish, the next segment resumes. The
    reproduction jobs run after the jobs of the plan. The worker processes are forked, so they hold this plan."""
    run = ROOT / args.run
    log = make_logger(run / "run.log")
    jobs = json.loads((run / "jobs.json").read_text())["jobs"] + json.loads((run / "repro.json").read_text())["jobs"]
    todo = [j for j in jobs if not (ROOT / j["out"]).exists()]
    budget = args.budget_min * 60.0
    t0 = time.time()
    log(f"run: start ({len(todo)} of {len(jobs)} jobs to do, budget {args.budget_min} min)")
    info = {"start_jst": now_jst().isoformat(timespec="seconds"), "todo": len(todo)}
    done = 0
    it = iter(todo)
    with ProcessPoolExecutor(max_workers=CFG["workers"], mp_context=multiprocessing.get_context("fork")) as ex:
        pending = set()
        while True:
            while len(pending) < CFG["workers"] and time.time() - t0 < budget:
                j = next(it, None)
                if j is None:
                    break
                pending.add(ex.submit(_job, j))
            if not pending:
                break
            fin, pending = wait(pending, return_when=FIRST_COMPLETED)
            for f in fin:
                r = f.result()
                done += 1
                log(f"  {r['name']}: {r['elapsed_s']} s ({done} of {len(todo)})")
    left = sum(not (ROOT / j["out"]).exists() for j in jobs)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "done": done, "left": left,
                 "elapsed_s": round(time.time() - t0, 1)})
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json", info, indent=1)
    log(f"run: {'complete' if left == 0 else f'{left} jobs left'} ({info['elapsed_s']} s)")
    return 0


# ----------------------------------------------------------------------------------------------- decide
def counts(vals: List[str], order: tuple) -> Dict[str, int]:
    return {k: sum(v == k for v in vals) for k in order}


def summary(xs: List[float]) -> dict:
    if not xs:
        return {"n": 0}
    a = np.sort(np.asarray(xs, float))
    return {"n": int(a.size), "min": float(a[0]), "median": float(np.median(a)), "max": float(a[-1])}


def r6o(run: Path, jobs: List[dict]) -> dict:
    """The reference jobs against the S5j reference jobs at every common time and PCM setting, and the reproduction
    jobs against the stored S5j jobs in every field but the run time."""
    rp = json.loads((run / "repro.json").read_text())
    s5j = ROOT / rp["s5j_run"]
    out = {"ref": {}, "repro": {}}
    for j in jobs:
        if j["part"] != "ref":
            continue
        mine = json.loads((ROOT / j["out"]).read_text())
        old = json.loads((s5j / "jobs" / f"{j['name']}.json").read_text())
        u_old = {tuple(u): i for i, u in enumerate(old["units"])}
        compared, differ = 0, []
        for it, tl in enumerate(mine["grid"]["times"]):
            for js, nz in enumerate(mine["grid"]["noise"]):
                if tl not in old["grid"]["times"] or nz not in old["grid"]["noise"]:
                    continue
                io, jo = old["grid"]["times"].index(tl), old["grid"]["noise"].index(nz)
                for iu, u in enumerate(mine["units"]):
                    ou = u_old[tuple(u)]
                    for fld in ("correct", "changed"):
                        compared += 1
                        if mine[fld][iu][it][js][0] != old[fld][ou][io][jo][0]:
                            differ.append([fld, tl, nz, u])
                    compared += 1
                    if mine["a_hat"][iu][it][js] != old["a_hat"][ou][io][jo]:
                        differ.append(["a_hat", tl, nz, u])
        out["ref"][j["name"]] = {"compared": compared, "differ": differ[:20], "n_differ": len(differ)}
    for j in rp["jobs"]:
        mine = json.loads((ROOT / j["out"]).read_text())
        old = json.loads((s5j / "jobs" / f"{j['name']}.json").read_text())
        keys = sorted((set(mine) | set(old)) - {"elapsed_s"})
        diff = [k for k in keys if mine.get(k) != old.get(k)]
        out["repro"][j["name"]] = {"fields_compared": len(keys), "fields_differ": diff}
    out["pass"] = bool(all(v["n_differ"] == 0 and v["compared"] > 0 for v in out["ref"].values())
                       and all(not v["fields_differ"] for v in out["repro"].values()) and len(out["repro"]) == len(rp["jobs"]))
    return out


def read_point(dec: dict, res: Dict[str, dict], stat, tl: str, nz: str, q2_tol: float, margin: float,
               advantage: Optional[Dict[str, bool]], tag: str) -> dict:
    """Q1 and Q2 per scenario and target at one time and PCM setting, from the stored counts of the jobs (res) with
    the S5j statistics; dec gives the conditions and slots in the S5j format."""
    out: Dict[str, dict] = {}

    def at(name: str, kappa: float):
        g = res[name]["grid"]
        return (slice(None), g["times"].index(tl), g["noise"].index(nz), [float(k) for k in g["kappa"]].index(kappa))

    loss = {nm: J.loss_arrays(r["n_test"], r["c_ref"], r["correct"], r["changed"])[0] for nm, r in res.items()}
    stat_nt = stat[1]
    for c in dec["conditions"]:
        tg = {target_of(s) for s in c["slots"]}
        assert len(tg) == 1, c["name"]
        e = out.setdefault(f"{c['scenario']}|{tg.pop()}", {"conditions": [], "slots": []})
        add = loss[c["name"]][at(c["name"], 1.0)] - loss[c["name"]][at(c["name"], 0.0)]
        ci = stat[0].interval(add)
        per = stat[0].per_dataset(add)
        e["conditions"].append({
            "name": c["name"], "family": c["family"], "L": c["L"], "pair": c["pair"], "slots": c["slots"],
            "added_loss_pp": stat[0].mean(add), "ci95": ci, "q2": J.at_most(ci, q2_tol),
            "q2_at_0.1": J.at_most(ci, CFG["also_reported_added_loss_pp"]),
            "largest_dataset": max(per.items(), key=lambda kv: kv[1]),
            "without_tie_dataset_pp": stat_nt.mean(add), "e_forest_lsb": c["e_forest_lsb"],
            "groups_have_advantage": None if advantage is None else
            [advantage.get(f"{c['scenario']}|{s.split(' ')[0]}") for s in c["slots"]]})
    by = {(c["scenario"], s): c for c in dec["conditions"] for s in c["slots"]}
    for (scn, s), cm in sorted(by.items()):
        group, fam, nodes = s.split(" ")
        if fam != "M":
            continue
        cu = by[(scn, f"{group} U {nodes.split('>')[0]}")]
        e = out.setdefault(f"{scn}|{target_of(s)}", {"conditions": [], "slots": []})
        dl = loss[cm["name"]][at(cm["name"], 1.0)] - loss[cu["name"]][at(cu["name"], 1.0)]
        ci = stat[0].interval(dl)
        e["slots"].append({"scenario": scn, "slot": s, "U": cu["ks"], "M": cm["ks"], "diff_loss_pp": stat[0].mean(dl), "ci95": ci,
                           "q1": J.equal_within(ci, margin), "q1_at_0.25": J.equal_within(ci, 0.25),
                           "group_has_advantage": None if advantage is None else advantage.get(f"{scn}|{group}")})
    res_out = {}
    for k, e in sorted(out.items()):
        cs, ss = e["conditions"], e["slots"]
        q1 = counts([s["q1"] for s in ss], ("equal", "open", "different"))
        q2 = counts([c["q2"] for c in cs], ("at_most", "open", "above"))
        res_out[k] = {
            "source": tag, "time": tl, "noise": nz, "conditions": len(cs), "slots": len(ss),
            "Q1_within_0.5pp": q1, "Q1_within_0.25pp": counts([s["q1_at_0.25"] for s in ss], ("equal", "open", "different")),
            "Q2_at_most_0.25pp": q2, "Q2_at_most_0.1pp": counts([c["q2_at_0.1"] for c in cs], ("at_most", "open", "above")),
            "Q2_point_estimates_within_0.25pp": sum(c["added_loss_pp"] <= q2_tol for c in cs),
            "added_loss_pp": summary([c["added_loss_pp"] for c in cs]),
            "added_loss_pp_U": summary([c["added_loss_pp"] for c in cs if c["family"] == "U"]),
            "added_loss_pp_M": summary([c["added_loss_pp"] for c in cs if c["family"] == "M"]),
            "added_loss_without_tie_dataset_pp": summary([c["without_tie_dataset_pp"] for c in cs]),
            "largest_dataset_added_loss": max(([c["largest_dataset"][1], c["largest_dataset"][0], c["name"]] for c in cs),
                                              default=None),
            "e_forest_lsb": summary([c["e_forest_lsb"] for c in cs]),
            "e_forest_over_L": summary([c["e_forest_lsb"] / c["L"] for c in cs]),
            "diff_loss_M_minus_U_pp": summary([s["diff_loss_pp"] for s in ss]),
            "verdict": "PASS" if q1["different"] == 0 and q2["above"] == 0 else "FAIL",
            "condition_rows": cs, "slot_rows": ss,
            "above": [c for c in cs if c["q2"] == "above"],
            "different": [dict(s, direction="M lower loss" if s["diff_loss_pp"] < 0 else "M higher loss")
                          for s in ss if s["q1"] == "different"]}
    return res_out


def stats_of(res: Dict[str, dict], smoke: bool) -> tuple:
    units = next(iter(res.values()))["units"]
    reps = CFG["smoke"]["bootstrap_replicates"] if smoke else CFG["bootstrap"]["replicates"]
    return (J.Stat(units, reps, [CFG["bootstrap"]["base_seed"], 1]),
            J.Stat(units, reps, [CFG["bootstrap"]["base_seed"], 2], tuple(CFG["tie_dataset"])))


def consistency(dec: dict, points: Dict[str, Dict[str, dict]]) -> dict:
    """My reading at one year (every PCM setting of points, keyed by noise) against the S5j-format decision: the means
    and intervals of every condition and slot must be identical (the same S5j statistics on the same counts).
    compared counts the distinct conditions and slots."""
    dev, names = 0.0, set()
    for nz, point in points.items():
        mine_c = {c["name"]: c for e in point.values() for c in e["condition_rows"]}
        mine_s = {(s["scenario"], s["slot"]): s for e in point.values() for s in e["slot_rows"]}
        if len(mine_c) != len(dec["conditions"]) or len(mine_s) != len(dec["slots"]):
            return {"compared": 0, "max_dev_pp": None, "pass": False}
        for c in dec["conditions"]:
            a, m = c[nz]["added_loss_pp"], mine_c[c["name"]]
            dev = max(dev, abs(a["mean"] - m["added_loss_pp"]), *(abs(x - y) for x, y in zip(a["ci95"], m["ci95"])))
            names.add(("c", c["name"]))
        for s in dec["slots"]:
            a, m = s[nz]["diff_loss_pp"], mine_s[(s["scenario"], s["slot"])]
            dev = max(dev, abs(a["mean"] - m["diff_loss_pp"]), *(abs(x - y) for x, y in zip(a["ci95"], m["ci95"])))
            names.add(("s", s["scenario"], s["slot"]))
    return {"compared": len(names), "max_dev_pp": dev, "pass": bool(names and dev == 0.0)}


def phase_decide(args) -> int:
    run = ROOT / args.run
    smoke = is_smoke(run)
    jobs = json.loads((run / "jobs.json").read_text())["jobs"]
    repro = json.loads((run / "repro.json").read_text())["jobs"]
    missing = [j["name"] for j in jobs + repro if not (ROOT / j["out"]).exists()]
    if missing:
        raise SystemExit(f"{len(missing)} jobs not done: {missing[:5]}")
    J.phase_decide(argparse.Namespace(run=str(run)))      # decision.json in the S5j format (R1o = R1j, R2o = R2j)
    dec = json.loads((run / "decision.json").read_text())
    info = json.loads((run / "run_info_init.json").read_text())
    res = {j["name"]: json.loads((ROOT / j["out"]).read_text()) for j in jobs if j["part"] != "ref"}
    stat = stats_of(res, smoke)
    src = ROOT / CFG["source_run"]
    pb = json.loads((src / "decision_s5n.json").read_text())["part_b"]["s5n"]
    advantage = {}
    for k, v in pb["by_scenario_target"].items():
        scn, tg = k.split("|")
        for g in pb["groups"]:
            if g.startswith(f"{scn}|") and g.endswith(f"|{tg}"):
                advantage[g] = g.split("|", 1)[1] not in v["without_advantage"]
    q2_tol, margin = CFG["pass_rule"]["q2_added_loss_pp"], CFG["pass_rule"]["q1_margin_pp"]
    points = {f"{tl}|{nz}": read_point(dec, res, stat, tl, nz, q2_tol, margin, advantage, "S5o")
              for tl in CFG["reported_points"]["times"] for nz in CFG["reported_points"]["noise"]}
    per = points[f"{TL}|{NL}"]
    # completeness: every condition and slot of the S5n records has an outcome (smoke: those of its groups)
    exp = info["expected_per_scenario_target"]
    complete = {k: (per.get(k, {}).get("conditions"), per.get(k, {}).get("slots"), v["conditions"], v["slots"])
                for k, v in exp.items()}
    totals_as_planned = all([v["conditions"], v["slots"]] == CFG["expected_totals"][k] for k, v in exp.items()) \
        and len(exp) == len(CFG["expected_totals"]) - 1
    complete_ok = totals_as_planned and (smoke or all(a == c and b == d for a, b, c, d in complete.values()))
    gate = {"R1o": dec["gate"]["R1j"]["pass"], "R2o": dec["gate"]["R2j"]["pass"], "R4o": info["R4o"]["pass"],
            "R6o": r6o(run, jobs), "complete": {"pass": bool(complete_ok), "totals_as_planned": bool(totals_as_planned),
                                                "per_scenario_target": complete}}
    gate["reading"] = consistency(dec, {nz: points[f"{TL}|{nz}"] for nz in CFG["part_a"]["noise"]})
    gate["pass"] = bool(gate["R1o"] and gate["R2o"] and gate["R4o"] and gate["R6o"]["pass"] and complete_ok
                        and gate["reading"]["pass"])
    labels = {f"S5o|{k}": (f"{v['verdict']}: Q1 different {v['Q1_within_0.5pp']['different']} of {v['slots']} slots "
                           f"(equal {v['Q1_within_0.5pp']['equal']}, open {v['Q1_within_0.5pp']['open']}; at +-0.25 pp "
                           f"equal {v['Q1_within_0.25pp']['equal']}), Q2 above {v['Q2_at_most_0.25pp']['above']} of "
                           f"{v['conditions']} conditions (at most {v['Q2_at_most_0.25pp']['at_most']}, "
                           f"open {v['Q2_at_most_0.25pp']['open']})")
              for k, v in per.items()}
    # the cells of the present targets, read the same way from the S5j run (for comparison, no label)
    s5j_run = ROOT / CFG["reproduction"]["s5j_run"]
    s5j_dec = json.loads((s5j_run / "decision.json").read_text())
    s5j_jobs = json.loads((s5j_run / "jobs.json").read_text())["jobs"]
    s5j_res = {j["name"]: json.loads((s5j_run / "jobs" / f"{j['name']}.json").read_text()) for j in s5j_jobs
               if j["part"] != "ref"}
    s5j_stat = stats_of(s5j_res, False)
    s5j_points = {f"1y|{nz}": read_point(s5j_dec, s5j_res, s5j_stat, "1y", nz, q2_tol, margin, None, "S5j")
                  for nz in ("unif", "0.25", "1")}
    gate["reading_s5j"] = consistency(s5j_dec, {nz: s5j_points[f"1y|{nz}"] for nz in ("unif", "0.25", "1")})
    gate["pass"] = bool(gate["pass"] and gate["reading_s5j"]["pass"])
    out = {"gate": gate, "labels": labels if gate["pass"] and not smoke else {},
           "labels_if_gate_passed": labels, "per_scenario_target": per, "points": points,
           "s5j_same_reading": s5j_points, "pass_rule": CFG["pass_rule"]["text"],
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision_s5o.json", out, indent=1)
    print(json.dumps({"gate": {k: (v["pass"] if isinstance(v, dict) else v) for k, v in gate.items()},
                      "labels_if_gate_passed": labels}, indent=1))
    return 0


def main() -> int:
    os.chdir(ROOT)                  # the stored job paths are relative to the repository
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("init")
    p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("run")
    p.add_argument("--run", required=True)
    p.add_argument("--budget-min", type=float, default=100.0)
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
