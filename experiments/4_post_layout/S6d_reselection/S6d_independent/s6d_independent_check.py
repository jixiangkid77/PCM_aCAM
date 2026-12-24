"""S6d check R3d: independent check of the spaces (part A) and of the selections (part B).

I wrote this check from experiments/S6d_protocol.md, the plans S6d_config.json and S6d_selection.json, the protocols of
S5p, S5n, S5m, S5i, S5f and S4q, the docstring of S4q_law.py, the shared library, the earlier independent checks
(S5i_independent, S5n_independent, S5p_independent) and the stored records. I did not read or import
experiments/S6d_space.py, experiments/S6d_selection.py or experiments/S6_replica_rule.py; the script stops if one of
them is loaded.

    OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 experiments/S6d_independent/s6d_independent_check.py
        [--space results/S6d_space_<stamp>] [--selection results/S6d_<uniform|decoupled>_<each|life>_<stamp>] ...
        --out <file.json>

--selection can be given several times. With two selections of the same form, one uniform and one decoupled, Q3d is
computed as well. Exit code 0 if everything passes, 1 if not; missing or incomplete files fail.

Part A (--space), module space_part.py, own sweeps and own law in own_law.py:
  A1 files: 15 corners and supplies, plans, input hashes, every row either stored with complete values or dropped;
  A2 rows.json against the rule of 'screen' from the stored values of S5m;
  A3 R1d: linear and other columns of the supply rows against S5m, all values; R2d: the linear columns of the
     decoupled supply rows at P = R against S5m rows with the same pull-down, inverter and D, all values; closed forms
     for footprint, energy and switching points; own sweeps for the rest (A5);
  A4 R7d: the ratios behind the screen, from the kept rows, and limit times ratios against 0.33 LSB;
  A5 seeded rows of every class and corner recomputed with own sweeps and own law: all error columns at the three
     isothermal points and the six pairs, and the top-level clipping. Dropped rows, and rows that the screen left out
     nearest to the limits, recomputed at 27 C and in the reads after programming at 27 C: none of their error columns
     may stay within 0.33 LSB in all three reads with a clipping within the cutoff (then the row could enter a group).
Part B (--selection), module selection_part.py:
  B1 files and plans of the run, the guard and the supply rule;
  B2 every search in the order of the rule from the stored records: the rows ahead fail for a proved reason, the chosen
     cell meets every condition (the search checks of S5n and S5p, with the guard and the supply rule as options); their
     full output goes to <out>_searches_<run>.json. For baseline searches that end without a cell: the rows that the
     screen left out for their footprint fail as well (own sweeps);
  B3 range values of seeded supply rows with a nonlinear read recomputed with own sweeps and the replica rule;
  B4 the pool sign-off: terms, pool error of seeded conditions from the stored pools, budget values, decisions;
  B5 labels and counts of Q1d, Q2d (and Q1p, Q2p for an S5p run), R4d, Q3d from the records and layout areas.
"""

from __future__ import annotations

import argparse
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

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for q in (ROOT / "src", ROOT / "experiments", HERE):
    sys.path.insert(0, str(q))

FORBIDDEN = ("S6d_space", "S6d_selection", "S6_replica_rule")

import own_law as L  # noqa: E402


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (float, np.floating)):
        return float(o) if math.isfinite(o) else None
    if isinstance(o, Path):
        return o.name
    return o


def constants() -> dict:
    """Circuit constants, inverter sizes and model files, from the library configurations."""
    import S4_cell_system as S4
    import S4j_pvt_extended as J
    import S4n_system_pvt as N
    _, jcfg, cfg4, e3b, _, _ = N.load_all()
    hcfg = json.loads((ROOT / "experiments" / "S4h_config.json").read_text(encoding="utf-8"))
    names = sorted(set(hcfg["inverters"]["set_u"]) | set(hcfg["inverters"]["set_m"]))
    c = cfg4["circuit"]
    g_lo, g_hi = float(c["g_lo_us"]), float(c["g_hi_us"])
    return {"inverters": {n: S4.inv_dict(e3b, n) for n in names}, "lib_of": lambda x: J.lib_of(jcfg, x).resolve(),
            "g_lo": g_lo, "g_hi": g_hi, "g": g_lo + L.LV * (g_hi - g_lo),
            "a1y": L.drift(float(cfg4["times_inference_s"]["1y"]), float(cfg4["pcm_model"]["t0"])),
            "times": {k: float(cfg4["times_inference_s"][k]) for k in ("1d", "30d", "1y")},
            "t0": float(cfg4["pcm_model"]["t0"]), "cfg4": cfg4, "e3b": e3b}


def where(p: str) -> Path:
    q = Path(p)
    if q.is_absolute():
        return q.resolve()
    return (ROOT / q) if (ROOT / q).exists() or not q.exists() else q.resolve()


def show(res: dict) -> None:
    print(f"{res['part']}: {res['run']}: {'pass' if res['pass'] else 'FAIL'}"
          f"{'' if res['complete'] else ' (incomplete)'}; values compared {res['compared']}, differ {res['differ']}")
    for k, v in res["items"].items():
        print(f"    {k}: {v['compared']} compared, {v['differ']} differ, largest deviation {v['max_dev']:.3g}")
    for m in res["notes"]:
        print(f"    note: {m}")
    for m in res["failures"][:30]:
        print(f"    FAIL {m}")
    if res["n_failures"] > 30:
        print(f"    ... {res['n_failures'] - 30} more")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--space", default=None)
    ap.add_argument("--selection", action="append", default=[])
    ap.add_argument("--out", required=True)
    g = ap.add_argument_group("part A")
    g.add_argument("--rows", type=int, default=2, help="seeded rows per class (old/new, family, node) and corner")
    g.add_argument("--dead", type=int, default=3, help="seeded dropped rows per class and corner")
    g.add_argument("--left", type=int, default=2, help="rows left out by the screen per node and D, nearest first")
    g.add_argument("--rule", choices=("replica", "linear"), default="replica", help="supply rule of my own law (the "
                   "linear rule is only there to show that the comparison sees the difference)")
    g = ap.add_argument_group("part B")
    g.add_argument("--sel-space", default=None, help="space run behind the selections (default: the one named in the "
                   "run, else --space)")
    g.add_argument("--guard-supply", type=float, default=None, help="guard at the supply node (default: from the plan "
                   "of the run: 1.0 for S6d, 0.91 for S5p)")
    g.add_argument("--supply-rule", choices=("replica", "linear"), default=None, help="supply rule of nonlinear reads "
                   "(default: replica for S6d, linear for S5p)")
    g.add_argument("--conditions", type=int, default=16, help="seeded pool conditions per selection; 0 for all")
    g.add_argument("--range-rows", type=int, default=6, help="seeded range records recomputed with own sweeps")
    g.add_argument("--no-screen", action="store_true", help="take the stored leakage model weights instead of own "
                   "nominal ones (faster)")
    args = ap.parse_args()
    if not args.space and not args.selection:
        ap.error("nothing to check: give --space or --selection")
    t0 = time.time()
    cfg = json.loads((ROOT / "experiments" / "S6d_config.json").read_text(encoding="utf-8"))
    plan = json.loads((ROOT / "experiments" / "S6d_selection.json").read_text(encoding="utf-8"))
    consts = constants()
    out = {"check": "S6d R3d (independent check)", "parts": [], "not_read": list(FORBIDDEN)}
    if args.space:
        import space_part
        run = where(args.space)
        if not run.is_dir():
            r = {"part": "A (spaces)", "run": run.name, "complete": False, "pass": False, "compared": 0, "differ": 0,
                 "items": {}, "failures": ["the folder is not there"], "n_failures": 1, "notes": [], "info": {}}
        else:
            r = space_part.SpaceCheck(ROOT, run, cfg, consts, args).run_all()
        out["parts"].append(r)
        show(r)
    if args.selection:
        import selection_part
        for r in selection_part.run_all(ROOT, [where(s) for s in args.selection], cfg, plan, consts, args):
            out["parts"].append(r)
            show(r)
    loaded = sorted(m for m in sys.modules if any(m.split(".")[-1] == f for f in FORBIDDEN))
    if loaded:
        out["parts"].append({"part": "modules", "pass": False, "failures": [f"loaded: {loaded}"]})
    out["pass"] = bool(out["parts"]) and all(p["pass"] for p in out["parts"])
    out["values_compared"] = sum(p.get("compared", 0) for p in out["parts"])
    out["values_differ"] = sum(p.get("differ", 0) for p in out["parts"])
    out["elapsed_s"] = round(time.time() - t0, 1)
    p = Path(args.out)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(clean(out), indent=1) + "\n", encoding="utf-8")
    print(f"values compared {out['values_compared']}, values that differ {out['values_differ']}; "
          f"{'pass' if out['pass'] else 'FAIL'} ({out['elapsed_s']} s)")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
