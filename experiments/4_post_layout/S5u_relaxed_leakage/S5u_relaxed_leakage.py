"""S5u: the relaxed-target selections with the leakage and footprint conditions (protocol: experiments/S5u_protocol.md).

S5n ran the final rule of S5i at 0.4 and 0.6 LSB. S5p gave the co-design searches of that rule two more conditions
(leakage weight within 5 % of the baseline; a smaller footprint than the baseline), at 0.2 and 0.3 LSB. Here the S5p
code (S5p_leakage.py, with the S5n, S5i and S5f code behind it) runs unchanged at the targets of S5n, from the records
of the final S5n run. This file sets the targets, the starting run and the caps, replaces the check R6p (which reads
the S5l run) by its counterpart on the S5n run, and reads the result against S5n.

    python experiments/S5u_relaxed_leakage.py init [--smoke]                                   # prints the run folder
    python experiments/S5u_relaxed_leakage.py advance --run results/S5u_each_<stamp> --budget-min 50      (repeat)
    python experiments/S5u_relaxed_leakage.py decide --run results/S5u_each_<stamp>
    python experiments/S5u_relaxed_leakage.py screen-check --run results/S5u_each_<stamp>             (check R10u)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5p_leakage as P  # noqa: E402  (installs the two conditions; they do nothing until the dry round has passed)

sys.argv = _ARGV

from pcm_acam.io_utils import now_jst, sha256_file, write_json  # noqa: E402

R, I, F = P.R, P.I, P.F
CFG_PATH = ROOT / "experiments" / "S5u_config.json"
CFG = json.loads(CFG_PATH.read_text())
FILES = ["experiments/S5u_config.json", "experiments/S5u_relaxed_leakage.py", "experiments/S5u_protocol.md"]
REF = ROOT / CFG["s5i_run"]                      # the final S5n run
FORM = CFG["form"]

# the plans of this process: the targets of S5n; the final S5n run as the start and as the reference
assert list(CFG["targets_lsb"]) == list(R.CFG["targets_lsb"]) and CFG["s5i_run"] == P.CFG["s5n_run"]
F.CFG["targets_lsb"] = list(CFG["targets_lsb"])
F.CFG["budgets"] = dict(F.CFG["budgets"], **CFG["budgets"])
F.CFG["smoke"] = dict(F.CFG["smoke"], groups=list(CFG["smoke"]["groups"]), **CFG["smoke"]["s5f_budgets"])
I.CFG["smoke"] = dict(I.CFG["smoke"], s5f_budgets=dict(CFG["smoke"]["s5f_budgets"]))
P.S5I_RUN = REF                                  # records to copy, starting exclusions, reference of the reports
R.S5I_RUN = REF                                  # the dry round compares with the selections of this run ...
R.CFG["r1n"] = dict(R.CFG["r1n"], targets_lsb=list(CFG["targets_lsb"]))          # ... at its own targets
R.CFG["smoke"] = dict(R.CFG["smoke"], r1n_groups=list(CFG["smoke"]["groups"]))
_MADE: list = []
_make_run_dir = P.make_run_dir


def make_run_dir(base, name, smoke):
    _MADE.append(_make_run_dir(base, name.replace("S5p_", "S5u_"), smoke))
    return _MADE[-1]


P.make_run_dir = make_run_dir


def _dev(a, b, path: str, out: dict) -> None:
    """Largest relative deviation of the numbers and the places where two records differ otherwise."""
    num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out["mismatch"].append(f"{path}/{k}: on one side only")
            else:
                _dev(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            out["mismatch"].append(f"{path}: {len(a)} and {len(b)} entries")
        for i, (x, y) in enumerate(zip(a, b)):
            _dev(x, y, f"{path}/{i}", out)
    elif num(a) and num(b):
        out["values"] += 1
        dev = abs(a - b) / max(abs(b), 1e-300) if a != b else 0.0
        if dev > out["max_rel_dev"]:
            out["max_rel_dev"], out["at"] = dev, path
    else:
        out["values"] += 1
        if a != b:
            out["mismatch"].append(f"{path}: {a!r} != {b!r}")


def check_r6u(pb_ref: dict) -> dict:
    """R6u, in the place of R6p: the pair statistic of this process on the final S5n records gives what the S5n
    decision stored (per scenario, per scenario and target, per group, and the pairs)."""
    stored = json.loads((REF / "decision_s5n.json").read_text())["part_b"]["s5n"]
    mine = json.loads(json.dumps(F.S.s4.clean(pb_ref)))
    out = {"reference": f"{CFG['s5i_run']}/decision_s5n.json", "values": 0, "max_rel_dev": 0.0, "at": None,
           "mismatch": []}
    _dev(mine, stored, "part_b", out)
    out["mismatches"] = len(out["mismatch"])
    out["mismatch"] = out["mismatch"][:20]
    out["pass"] = bool(out["values"] > 0 and not out["mismatches"] and out["max_rel_dev"] <= 1e-12)
    return out


R.check_r6n = check_r6u


def phase_init(args) -> int:
    smoke = bool(args.smoke)
    rc = P.phase_init(argparse.Namespace(form=FORM, smoke=smoke, records_from=None,
                                         pools_from=[] if smoke else list(CFG["pools_from"])))
    write_json(_MADE[0] / "s5u.json", {"experiment": "S5u", "form": FORM, "smoke": smoke, "plan": CFG,
                                       "reference_run": CFG["s5i_run"],
                                       "sha256": {f: sha256_file(ROOT / f) for f in FILES if (ROOT / f).exists()},
                                       "start_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    return rc


def cond_key(r: dict) -> tuple:
    return (r["scenario"], r["ks"], r["col"], round(float(r["L"]), 9), r["pair"])


def st_of(r: dict) -> str:
    """Scenario and target of a condition, from its first slot ('<group> <family> <node>', group ending in the
    target)."""
    return f"{r['scenario']}|{r['slots'][0].split(' ')[0].split('|')[2]}"


def final_conditions(run: Path) -> list:
    st = json.loads((run / "state.json").read_text())
    return json.loads((run / f"confirm_r{st['selected_round']}.json").read_text())["rows"]


def phase_decide(args) -> int:
    run = ROOT / args.run
    rc = P.phase_decide(args)
    d = json.loads((run / "decision_s5p.json").read_text())
    g = d["gate"]
    names = {"R1p": "R1u", "R2p": "R2u", "R2p_new_records": "R2u_new_records", "R3p": "R3u", "R4p": "R4u",
             "R5p": "R5u", "R6p": "R6u", "R9p": "R9u", "status": "status", "pass": "pass"}
    gate = {names[k]: v for k, v in g.items() if k in names}
    rename = lambda k: k.replace("Q1p|", "Q1u|").replace("Q2p|", "Q2u|").replace(f"|{FORM}|", "|")
    labels = {rename(k): v for k, v in d["labels_if_gate_passed"].items()}
    ref_labels = json.loads((REF / "decision_s5n.json").read_text())["labels"]
    against = {}
    for k, v in (d.get("part_b") or {}).get("s5p", {}).get("by_scenario_target", {}).items():
        o = d["part_b"]["s5i_final"]["by_scenario_target"][k]
        against[k] = {"s5n_label": ref_labels.get(f"Q1n|{k}"), "class_s5n": o["class"], "class": v["class"],
                      "advantage_groups_s5n": o["advantage_groups"], "advantage_groups": v["advantage_groups"],
                      "groups": v["groups"], "median_r_cell_s5n": R._med(o["r_cell"]),
                      "median_r_cell": R._med(v["r_cell"]), "distinct_pairs_s5n": o["distinct_pairs"],
                      "distinct_pairs": v["distinct_pairs"], "holds": bool(v["class"] == "HOLDS")}
    conds = {}
    if json.loads((run / "state.json").read_text())["status"] == "confirmed":
        rows, old = final_conditions(run), {cond_key(r) for r in final_conditions(REF)}
        new = [r for r in rows if cond_key(r) not in old]
        conds = {"conditions": len(rows), "in_the_final_conditions_of_s5n": len(rows) - len(new), "new": len(new),
                 "new_by_scenario_and_target": {k: sum(1 for r in new if st_of(r) == k)
                                                for k in sorted({st_of(r) for r in new})},
                 "new_conditions": [" ".join(str(r[k]) for k in ("scenario", "ks", "col", "L", "pair")) for r in new]}
    out = {"experiment": "S5u", "form": FORM, "smoke": bool(I.is_smoke(run)), "reference_run": CFG["s5i_run"],
           "gate": gate, "labels": labels if gate.get("pass") else {}, "labels_if_gate_passed": labels,
           "against_s5n": against, "final_conditions": conds,
           "sha256": {f: sha256_file(ROOT / f) for f in FILES if (ROOT / f).exists()},
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision_s5u.json", out, indent=1)
    print(json.dumps({"gate": {k: (v.get("pass") if isinstance(v, dict) else v) for k, v in gate.items()},
                      "labels": labels, "against_s5n": {k: [v["class_s5n"], v["class"]] for k, v in against.items()},
                      "final_conditions": {k: v for k, v in conds.items() if k != "new_conditions"}}, indent=1))
    return rc


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    b = sub.add_parser("advance")
    b.add_argument("--run", required=True)
    b.add_argument("--budget-min", type=float, default=0.0)
    c = sub.add_parser("decide")
    c.add_argument("--run", required=True)
    d = sub.add_parser("screen-check")
    d.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "advance": P.phase_advance, "decide": phase_decide,
            "screen-check": P.phase_screen_check}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
