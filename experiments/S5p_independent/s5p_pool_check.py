"""S5p check R8p (amendment 1): the S5i independent check on an S5p run, read with the starting exclusions.

The S5i independent check (experiments/S5i_independent/s5i_independent_check.py) compares the list `excluded` of
state.json with the union of the exceeding conditions of the rounds of the run. An S5p run starts from the exclusions
of the final S5i run (S5p protocol, What is done), so its list is those followed by its own, and the S5i check reports
two differences: the union (group R4i) and the order of the list (group reported).

I run the S5i check unchanged, as its own process, and read its output. R8p passes if
  1. the check finds the run complete and compares values in the group R4i;
  2. its only differences are these two items;
  3. in the union item the stored list is the starting exclusions together with the check's own list, and in the
     order item it is the starting exclusions followed by the check's own list;
  4. the stored list has no duplicate, and no starting exclusion is a condition of a round of this run (the
     conditions of plan_r<k>.json and the rows of confirm_r<k>.json).

    python3 experiments/S5p_independent/s5p_pool_check.py --run results/S5p_<form>_<stamp> [--anchors 12]

It writes <run>/independent_check.json and <run>/independent_check_stdout.txt (the S5i check) and
<run>/independent_check_r8p.json (this reading); exit code 0 if R8p passes.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CHECK = ROOT / "experiments" / "S5i_independent" / "s5i_independent_check.py"
PLAN = ROOT / "experiments" / "S5p_config.json"
UNION = "state.json: excluded is the union of the exceeding lists of the rounds followed up"
ORDER = "state.json: order of excluded"


def key(x) -> tuple:
    return (x[0], x[1], x[2], round(float(x[3]), 9))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--anchors", type=int, default=12)
    a = ap.parse_args()
    run = Path(a.run)
    run = run if run.is_absolute() else ROOT / run
    rel = str(run.relative_to(ROOT))
    out_i = run / "independent_check.json"
    p = subprocess.run([sys.executable, str(CHECK), "--run", rel, "--anchors", str(a.anchors), "--out", str(out_i)],
                       cwd=ROOT, capture_output=True, text=True)
    (run / "independent_check_stdout.txt").write_text(p.stdout + p.stderr, encoding="utf-8")
    if not out_i.exists():
        print(p.stdout[-2000:], p.stderr[-2000:])
        raise SystemExit("the S5i independent check wrote no output")
    d = json.loads(out_i.read_text())
    s5i_run = ROOT / json.loads(PLAN.read_text())["s5i_run"]
    start = [list(x) for x in json.loads((s5i_run / "state.json").read_text())["excluded"]]
    stored = [list(x) for x in json.loads((run / "state.json").read_text())["excluded"]]
    fails = []
    if not d.get("complete"):
        fails.append("the S5i check does not find the run complete")
    if not d["counts"]["compared_R4i"]:
        fails.append("no value compared in the group R4i")
    mm = d.get("mismatches", [])
    other = [m for m in mm if m.get("quantity") not in (UNION, ORDER)]
    for m in other:
        fails.append(f"difference outside the exclusion list: [{m.get('group')}] {m.get('quantity')} at {m.get('where')}")
    by = {m["quantity"]: m for m in mm if m.get("quantity") in (UNION, ORDER)}
    if len(mm) - len(other) != len(by):
        fails.append("an exclusion item is listed more than once")
    own = None
    if start and set(by) != {UNION, ORDER}:
        fails.append(f"expected both exclusion items to differ, found {sorted(by)}")
    if UNION in by:
        m = by[UNION]
        if m.get("group") != "R4i" or sorted(map(key, m["stored"])) != sorted(map(key, start + m["ours"])):
            fails.append("union item: the stored list is not the starting exclusions together with the check's list")
    if ORDER in by:
        m = by[ORDER]
        own = [list(x) for x in m["ours"]]
        if [key(x) for x in m["stored"]] != [key(x) for x in start + own]:
            fails.append("order item: the stored list is not the starting exclusions followed by the check's list")
        if [key(x) for x in m["stored"]] != [key(x) for x in stored]:
            fails.append("order item: the stored list of the check is not that of state.json")
    if [key(x) for x in stored[:len(start)]] != [key(x) for x in start]:
        fails.append("state.json: the list does not begin with the exclusions of the final S5i run")
    if len({key(x) for x in stored}) != len(stored):
        fails.append("state.json: duplicate in the list")
    # no starting exclusion among the conditions of a round of this run
    sk, back, k = {key(x) for x in start}, [], 0
    while (run / f"plan_r{k}.json").exists():
        conds = [(c["scenario"], c["ks"], c["col"], c["L"]) for c in
                 json.loads((run / f"plan_r{k}.json").read_text())["conditions"]]
        if (run / f"confirm_r{k}.json").exists():
            conds += [(r["scenario"], r["ks"], r["col"], r["L"]) for r in
                      json.loads((run / f"confirm_r{k}.json").read_text())["rows"]]
        back += [f"round {k}: {' '.join(map(str, c))}" for c in conds if key(c) in sk]
        k += 1
    for b in sorted(set(back)):
        fails.append(f"a starting exclusion is a condition of {b}")
    out = {"check": "S5p R8p (the S5i independent check, read with the starting exclusions; amendment 1)",
           "run": rel, "s5i_check": {"file": str(CHECK.relative_to(ROOT)), "exit_code": p.returncode,
                                     "output": str(out_i.relative_to(ROOT)), "pass": d.get("pass"),
                                     "complete": d.get("complete"), "counts": d.get("counts")},
           "starting_exclusions": {"from": str((s5i_run / "state.json").relative_to(ROOT)), "n": len(start)},
           "exclusions_of_this_run": own if own is not None else [list(x) for x in stored[len(start):]],
           "stored_exclusions": len(stored), "rounds": k,
           "differences_of_the_s5i_check": [{"group": m.get("group"), "quantity": m.get("quantity")} for m in mm],
           "failures": fails, "pass": not fails}
    (run / "independent_check_r8p.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    c = d["counts"]
    print(f"S5p R8p on {rel}: {'PASS' if out['pass'] else 'FAIL'}")
    print(f"  S5i check: R4i {c['compared_R4i']} values compared, {c['mismatched_R4i']} differ; reported "
          f"{c['compared_reported']} compared, {c['mismatched_reported']} differ; rounds {c['rounds']}, distinct "
          f"conditions {c['conditions_distinct']}, pool files {c['pool_files']}")
    print(f"  exclusions: {len(start)} at the start, {len(stored) - len(start)} of this run; differences of the S5i "
          f"check: {[m.get('quantity') for m in mm]}")
    for f in fails:
        print("  FAIL", f)
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
