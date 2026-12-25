"""S6j: spaces of the co-design dividers in half steps (protocol: experiments/S6j_protocol.md).

The rows are evaluated by the code of S6d_space (two-point law with the replica rule at the supply node, reads at -40, 27
and 85 C, all corners and supplies); only the list of rows is new.

    python experiments/S6j_space.py init [--after results/S6j_space_<stamp>]    (prints results/S6j_space_<stamp>; with --after
                                                                                 the rows that the wide screen adds to that run)
    python experiments/S6j_space.py run --run results/S6j_space_<stamp> --budget-min 114      (repeat until complete)
    python experiments/S6j_space.py check --run results/S6j_space_<stamp>
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S6d_space as SP  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

S = SP.S
CFG = json.loads((ROOT / "experiments" / "S6j_config.json").read_text())
D_RUN = ROOT / CFG["s6d_space"]
FILES = ["experiments/S6j_config.json", "experiments/S6j_space.py", "experiments/S6d_config.json", "experiments/S6d_space.py"]
READS = ("27", "27>-40", "27>85")


def old_errors(combo: str) -> Dict[str, float]:
    """Error of every co-design row of the old grid at one corner and supply: the smallest of its columns, each at its
    largest over the three reads; infinite without an operating point or where the row is clipped."""
    old = SP.read_space(SP.M_RUN / "space" / f"{combo}.json.gz")
    new = SP.read_space(D_RUN / "space" / f"{combo}.json.gz")["rows"]
    cut, out = S.load_all()[0]["prune"]["cutoff"]["M"], {}
    for i, ks in enumerate(old["keys"]):
        if ks[0] != "M":
            continue
        rec = [old["iso"]["27"][i], old["pairs"]["27>-40"][i], old["pairs"]["27>85"][i]]
        if None in rec or min(rec[0]["c14"], rec[0]["c15"]) > cut:
            out[ks] = math.inf
            continue
        if ks in new:                                    # supply rows with the replica rule
            rec = [new[ks]["iso"]["27"], new[ks]["pairs"]["27>-40"], new[ks]["pairs"]["27>85"]]
        out[ks] = worst(rec)
    return out


def worst(rec: List[dict]) -> float:
    cols = [c for c in rec[1] if c in ("e15", "e14", "e14_nl") or c.startswith("e15|")]
    return min(max(float(r[c]) for r in rec) for c in cols)


def neighbours(x: float, grid: List[float]) -> List[float]:
    if x in grid:
        return [x]
    i = int(np.searchsorted(grid, x))
    return [grid[i - 1], grid[i]]


def fine_rows(combos: List[str], screen: dict) -> Tuple[List[str], Dict[str, List[str]], dict]:
    """The new rows, their neighbours in the old grid, and what the screen leaves out."""
    _, _, _, _, p0cfg, _, hcfg = S.load_all()
    w_old, l_old = p0cfg["co_design_space_M"]["w_div_um"], p0cfg["co_design_space_M"]["l_div_um"]
    err = {n: old_errors(n) for n in combos}
    old = [S.parse_ks(k) for k in err[combos[0]]]
    f, area_inv = S.p0.footprint, {}
    ref = SP.read_space(SP.M_RUN / "space" / f"{combos[-1]}.json.gz")
    for i, ks in enumerate(ref["keys"]):                 # footprint of the inverter of a cell
        k, r = S.parse_ks(ks), ref["iso"]["27"][i]
        if r is not None and k[4] not in area_inv:
            area_inv[k[4]] = r["area_um2"] - 2.0 * f(*S.p0.pd_size(k[3])) - 2.0 * f(k[5], k[6])
    rows, near, left = [], {}, {"all": 0, "area": 0, "error": 0}
    rest = sorted({(k[3], k[4], k[1], k[2]) for k in old})
    for (k_pd, inv, node, d), w, l in itertools.product(rest, CFG["w_div_um"], CFG["l_div_um"]):
        if w in w_old and l in l_old:
            continue
        left["all"] += 1
        if area_inv[inv] + 2.0 * f(*S.p0.pd_size(k_pd)) + 2.0 * f(w, l) > screen["area_um2"]:
            left["area"] += 1
            continue
        nb = [S.ks_of(("M", node, d, k_pd, inv, a, b)) for a in neighbours(w, w_old) for b in neighbours(l, l_old)]
        if max(min(err[n][q] for q in nb) for n in combos) > screen["error_lsb"]:
            left["error"] += 1
            continue
        ks = S.ks_of(("M", node, d, k_pd, inv, w, l))
        rows.append(ks)
        near[ks] = nb
    return rows, near, left


def phase_init(args) -> int:
    run = make_run_dir(ROOT / "results", "S6j_space", False)
    (run / "space").mkdir()
    order = SP.CFG["combo_order"]
    rows, near, left = fine_rows(order, CFG["screen_wide" if args.after else "screen"])
    if args.after:
        done = set(json.loads((ROOT / args.after / "rows.json").read_text())["new"])
        rows = [k for k in rows if k not in done]
        near, left = {k: near[k] for k in rows}, dict(left, evaluated_before=len(done))
    inputs = [f"{SP.CFG['s5m_run']}/space/{n}.json.gz" for n in order] + [f"{CFG['s6d_space']}/space/{n}.json.gz" for n in order]
    write_json(run / "plan.json", {"combos": order, "carry": None, "after": args.after, "screened": dict(left, kept=len(rows)),
                                   "inputs": {f: sha256_file(ROOT / f) for f in inputs}}, indent=1)
    write_json(run / "rows.json", {"old": [], "new": rows}, indent=None)
    write_json(run / "neighbours.json", near, indent=None)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S6j_space", "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": {f: sha256_file(ROOT / f) for f in FILES}}, indent=1)
    print(run.relative_to(ROOT), left, len(rows), "rows")
    return 0


def phase_run(args) -> int:
    SP.CFG["screen"]["ratios_from"] = math.inf           # the ratios of S6d compare decoupled rows with their baseline
    return SP.phase_run(args)


def phase_check(args) -> int:
    """R1j: at P = R the two-point law gives the isothermal model. R2j: rows whose best neighbour exceeds the loosest limit
    against that neighbour, over this run and the one before it."""
    run, tol = ROOT / args.run, float(CFG["check_tol"])
    plan, near = json.loads((run / "plan.json").read_text()), json.loads((run / "neighbours.json").read_text())
    before = ROOT / plan["after"] if plan.get("after") else None
    sc = CFG["screen_wide" if before else "screen"]
    r1, n1, low, kept, combos = 0.0, 0, [math.inf, None], None, {}
    near_before = json.loads((before / "neighbours.json").read_text()) if before else {}
    for n in plan["combos"]:
        d, err = SP.read_space(run / "space" / f"{n}.json.gz"), old_errors(n)
        stored = dict(SP.read_space(before / "space" / f"{n}.json.gz")["rows"], **d["rows"]) if before else d["rows"]
        s = d["summary"]
        r1, n1 = max(r1, s["R2d_max_rel"]), n1 + s["R2d_values"]
        combos[n] = {k: s[k] for k in ("rows", "kept", "dead_here", "elapsed_s")}
        kept = set(d["rows"]) if kept is None else kept & set(d["rows"])
        for ks, r in stored.items():
            e = worst([r["iso"]["27"], r["pairs"]["27>-40"], r["pairs"]["27>85"]])
            base = min(err[q] for q in (near.get(ks) or near_before[ks]))
            if SP.CFG["prune_lsb"] <= base <= sc["error_lsb"] and e / base < low[0]:
                low = [e / base, f"{ks} {n} {base:.3f}"]
    out = {"combos": combos, "after": plan.get("after"), "kept_everywhere": len(kept), "R1j": {"max_rel": r1, "values": n1, "pass": bool(r1 <= tol and n1 > 0)},
           "R2j": {"lowest_ratio": low, "smallest_error_left_out_lsb": low[0] * sc["error_lsb"],
                   "pass": bool(low[0] * sc["error_lsb"] >= SP.CFG["prune_lsb"])},
           "inputs_changed": [f for f, h in plan["inputs"].items() if sha256_file(ROOT / f) != h]}
    out["pass"] = bool(out["R1j"]["pass"] and out["R2j"]["pass"] and not out["inputs_changed"])
    write_json(run / "check.json", out, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "combos"}))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="phase", required=True)
    sub.add_parser("init").add_argument("--after")
    q = sub.add_parser("run")
    q.add_argument("--run", required=True)
    q.add_argument("--budget-min", type=float, default=100.0)
    q.add_argument("--workers", type=int, default=2)
    sub.add_parser("check").add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "check": phase_check}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
