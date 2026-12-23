"""S5m: the S4q candidate spaces extended to relaxed error targets (protocol: experiments/S5m_protocol.md).

    python3 experiments/S5m_space.py init [--smoke]                    # prints results/S5m_<stamp>
    python3 experiments/S5m_space.py run --run results/S5m_<stamp>      # starts at most two combos; repeat until done
    python3 experiments/S5m_space.py check --run results/S5m_<stamp>    # R1m and R2m

S4q pruned, at every combo whose 27 C point belongs to the S4j set, the rows whose smallest error column at that
point exceeds 0.3 LSB x 1.1 x guard: such rows were never evaluated at -40 C, 85 C or as pairs. The relaxed targets of
the next step (0.4 and 0.6 LSB) need them. This step runs the S4q space job unchanged with the prune limit at
0.6 LSB; nothing else of S4q changes. The four combos that S4q did not prune are linked from the S4q run.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S4q_noniso as S  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S5m_config.json"
PROTOCOL = ROOT / "experiments" / "S5m_protocol.md"
CODE = Path(__file__).resolve()
CFG = json.loads(CFG_PATH.read_text())
Q_RUN = ROOT / CFG["s4q_run"]
TOL = 1e-12
_S4Q_LOAD_CFG = S.load_cfg
_S4Q_ROW_SPACE = S.row_space
SMOKE_KEYS: List[str] = []


def load_cfg_relaxed() -> dict:
    """The S4q plan with the prune limit at the loosest relaxed target; everything else as frozen."""
    cfg = _S4Q_LOAD_CFG()
    cfg["prune"] = dict(cfg["prune"], loosest_target_lsb=float(CFG["prune_loosest_target_lsb"]))
    return cfg


def row_space_smoke(jcfg, p0cfg, hcfg, smoke):
    """Smoke run: the fixed subset of rows (in S4q row order) instead of the S4q smoke rows."""
    rows = _S4Q_ROW_SPACE(jcfg, p0cfg, hcfg, None)
    keep = set(SMOKE_KEYS)
    return [r for r in rows if S.ks_of(r) in keep]


S.load_cfg = load_cfg_relaxed          # read by S4q_noniso.load_all inside space_job (also in forked workers)


def read_space(path: Path) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def hashes() -> Dict[str, str]:
    out = {str(p.relative_to(ROOT)): sha256_file(p) for p in (CFG_PATH, PROTOCOL, CODE)}
    out.update(S.hashes(_S4Q_LOAD_CFG()))
    return out


def smoke_keys(combo: str) -> List[str]:
    """The smoke rows of the configuration, chosen from the S4q space file of the combo."""
    d = read_space(Q_RUN / "space" / f"{combo}.json.gz")
    cfg = load_cfg_relaxed()
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    pr = cfg["prune"]
    kept_u, kept_m, new_u, new_m, clip, infeas = [], [], [], [], [], []
    for i, (ks, reason) in enumerate(zip(d["keys"], d["prune"])):
        fam = ks.split("|")[0]
        if reason is None:
            (kept_u if fam == "U" else kept_m).append(ks)
        elif reason == "error_27":
            v = d["iso"]["27"][i]
            node = ks.split("|")[1]
            e_min = min(x for c, x in v.items() if c in ("e15", "e14", "e14_nl") or c.startswith("e15|"))
            lim = pr["loosest_target_lsb"] * pr["loosest_factor"] * guard[node]
            if e_min <= lim and min(v["c14"], v["c15"]) <= pr["cutoff"][fam]:
                (new_u if fam == "U" else new_m).append(ks)
        elif reason == "clipping_27":
            clip.append(ks)
        elif reason == "infeasible_27":
            infeas.append(ks)
    return kept_u[:10] + kept_m[:10] + new_u[:10] + new_m[:10] + clip[:4] + infeas[:4]


# ----------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    run = make_run_dir(ROOT / "results", "S5m", args.smoke)
    (run / "space").mkdir()
    plan = json.loads((Q_RUN / "plan.json").read_text())
    if args.smoke:
        combo = CFG["smoke"]["combo"]
        keys = smoke_keys(combo)
        write_json(run / "smoke_rows.json", {"combo": combo, "keys": keys}, indent=1)
        corner, v = combo.split("_v")
        vdd = int(v) / 100.0
        plan = dict(plan, smoke=True, combos=[combo], tags=[S.tag_of(corner, t, vdd) for t in S.TEMPS],
                    rows=len(keys))
    linked = []
    for name in plan["combos"]:
        corner, v = name.split("_v")
        if S.tag_of(corner, 27, int(v) / 100.0) not in plan["s4j_tags"]:     # never pruned by S4q
            os.link(Q_RUN / "space" / f"{name}.json.gz", run / "space" / f"{name}.json.gz")
            linked.append(name)
    write_json(run / "plan.json", plan, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S5m", "smoke": args.smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "linked_from_s4q": linked, "sha256": hashes(),
                                            "environment": environment_info(), "ngspice": S.ngspice_version()},
               indent=1)
    print(run.relative_to(ROOT))
    return 0


def phase_run(args) -> int:
    run = ROOT / args.run
    smoke = run.name.endswith("_smoke")
    plan = json.loads((run / "plan.json").read_text())
    log = make_logger(run / "run.log")
    if smoke:
        SMOKE_KEYS[:] = json.loads((run / "smoke_rows.json").read_text())["keys"]
        S.row_space = row_space_smoke
    todo = [n for n in plan["combos"] if not (run / "space" / f"{n}.json.gz").exists()]
    start = todo[:int(CFG["combos_per_invocation"])]
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"start_jst": now_jst().isoformat(timespec="seconds"), "combos": start, "left_after": todo[len(start):],
                "sha256": hashes()}, indent=1)
    log(f"run: {len(todo)} combos to do, starting {start}")
    if not start:
        return 0
    jobs = []
    for name in start:
        corner, v = name.split("_v")
        vdd = int(v) / 100.0
        jobs.append({"run": str(run), "corner": corner, "vdd": vdd, "smoke": smoke,
                     "prune": S.tag_of(corner, 27, vdd) in plan["s4j_tags"]})
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=int(CFG["workers"])) as ex:
        futs = {ex.submit(S.space_job, j): j for j in jobs}
        for f in as_completed(futs):
            s = f.result()
            log(f"{s['combo']}: {s['kept']} of {s['rows']} rows kept, {s['feasible_all']} feasible at all three "
                f"temperatures, pruned {s['pruned']}; R2q {s['R2q_max_rel']:.2e} ({s['R2q_nonfinite_mismatches']} "
                f"non-finite); {s['elapsed_s']} s")
    left = [n for n in plan["combos"] if not (run / "space" / f"{n}.json.gz").exists()]
    log(f"run: {len(left)} combos left ({time.time() - t0:.0f} s)")
    return 0


# ----------------------------------------------------------------------------------------------- checks
def rel(a, b) -> float:
    if a is None or b is None:
        return 0.0 if a is None and b is None else math.inf
    a, b = float(a), float(b)
    if not (math.isfinite(a) and math.isfinite(b)):
        return 0.0 if (math.isnan(a) and math.isnan(b)) or a == b else math.inf
    return abs(a - b) / max(abs(b), 1e-300)


def rec_dev(x, y) -> float:
    """Largest relative difference between two row records (dicts of numbers, or None)."""
    if x is None or y is None:
        return 0.0 if x is None and y is None else math.inf
    if set(x) != set(y):
        return math.inf
    return max((rel(x[c], y[c]) for c in x), default=0.0)


def phase_check(args) -> int:
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    cfg = load_cfg_relaxed()
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    pr = cfg["prune"]
    out = {"combos": {}, "fail": []}
    for name in plan["combos"]:
        new = read_space(run / "space" / f"{name}.json.gz")
        old = read_space(Q_RUN / "space" / f"{name}.json.gz")
        corner, v = name.split("_v")
        pruned_here = S.tag_of(corner, 27, int(v) / 100.0) in plan["s4j_tags"]
        oi = {k: i for i, k in enumerate(old["keys"])}
        c = {"rows": len(new["keys"]), "keys_known": all(k in oi for k in new["keys"]),
             "keys_equal": new["keys"] == old["keys"], "dev_27": 0.0, "dev_kept": 0.0, "reason_mismatch": [],
             "newly_kept": 0, "newly_kept_feasible_all": 0, "new_reason_clipping": 0}
        for i, ks in enumerate(new["keys"]):
            j = oi.get(ks)
            if j is None:
                continue
            ro, rn = old["prune"][j], new["prune"][i]
            c["dev_27"] = max(c["dev_27"], rec_dev(new["iso"]["27"][i], old["iso"]["27"][j]))
            if ro is None:
                for t in ("-40", "85"):
                    c["dev_kept"] = max(c["dev_kept"], rec_dev(new["iso"][t][i], old["iso"][t][j]))
                for pk in old["pairs"]:
                    c["dev_kept"] = max(c["dev_kept"], rec_dev(new["pairs"][pk][i], old["pairs"][pk][j]))
            # the prune reason expected from the stored 27 C values
            if ro in ("infeasible_27", "clipping_27") or ro is None or not pruned_here:
                want = ro
            else:
                iso27 = old["iso"]["27"][j]
                fam, node = ks.split("|")[:2]
                e_min = min(x for cc, x in iso27.items() if cc in ("e15", "e14", "e14_nl") or cc.startswith("e15|"))
                if e_min > pr["loosest_target_lsb"] * pr["loosest_factor"] * guard[node]:
                    want = "error_27"
                elif min(iso27["c14"], iso27["c15"]) > pr["cutoff"][fam]:
                    want = "clipping_27"
                else:
                    want = None
            if rn != want:
                c["reason_mismatch"].append([ks, ro, rn, want])
            if ro == "error_27" and rn is None:
                c["newly_kept"] += 1
                c["newly_kept_feasible_all"] += int(all(new["iso"][t][i] is not None for t in ("-40", "27", "85")))
            if ro == "error_27" and rn == "clipping_27":
                c["new_reason_clipping"] += 1
        s = new["summary"]
        c.update({"R2q_max_rel": s["R2q_max_rel"], "R2q_nonfinite": s["R2q_nonfinite_mismatches"],
                  "kept": s["kept"], "kept_s4q": old["summary"]["kept"], "elapsed_s": s.get("elapsed_s")})
        ok = (c["keys_known"] and (c["keys_equal"] or plan.get("smoke")) and c["dev_27"] <= TOL
              and c["dev_kept"] <= TOL and not c["reason_mismatch"] and c["R2q_max_rel"] <= TOL
              and c["R2q_nonfinite"] == 0)
        c["reason_mismatch"] = c["reason_mismatch"][:20]
        c["pass"] = bool(ok)
        if not ok:
            out["fail"].append(name)
        out["combos"][name] = c
        print(f"{name}: rows {c['rows']}, kept {c['kept']} (S4q {c['kept_s4q']}), newly kept {c['newly_kept']} "
              f"({c['newly_kept_feasible_all']} feasible at all three temperatures), now pruned for clipping "
              f"{c['new_reason_clipping']}; dev 27 C {c['dev_27']:.2e}, kept rows {c['dev_kept']:.2e}; "
              f"R2q {c['R2q_max_rel']:.2e}; {'ok' if ok else 'FAIL'}")
    out["R1m_R2m_pass"] = not out["fail"]
    write_json(run / "r1m.json", out, indent=1)
    print(f"R1m and R2m: {'PASS' if out['R1m_R2m_pass'] else 'FAIL'} ({len(plan['combos'])} combos)")
    return 0 if out["R1m_R2m_pass"] else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    b = sub.add_parser("run")
    b.add_argument("--run", required=True)
    c = sub.add_parser("check")
    c.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "check": phase_check}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
