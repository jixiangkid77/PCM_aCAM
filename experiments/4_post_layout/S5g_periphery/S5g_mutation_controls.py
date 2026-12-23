"""S5g: mutation controls of the gate-level simulation (R1g).

For each table netlist, 150 instances are drawn at random and one mutation is applied to each in turn: two inputs
swapped (storage cells, multiplexers, clock gates), one input of an and cell replaced by another of its inputs, or
the input of an inverter tied to the write enable. The R1g simulation must fail on every mutated netlist.
Writes mutation_controls.json into the run folder (about 25 minutes).

    python experiments/S5g_mutation_controls.py --run results/S5g_<stamp>
"""
import argparse
import json
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
ap = argparse.ArgumentParser()
ap.add_argument("--run", required=True)
ARGS = ap.parse_args()
sys.argv = sys.argv[:1]

import S5g_periphery as P  # noqa: E402

rnd = random.Random(7)
out = {}
for name in ("T_lo", "T_hi"):
    spec = P.CFG["netlists"][name]
    a_bits, w_bits = P.CFG["table"]["entries_bits"], P.CFG["table"]["word_bits"]
    seed, rew = P.CFG["simulation"]["seed"], P.CFG["simulation"]["rewrites"]
    base = P.Table(a_bits, w_bits, spec["storage"], spec["clock_gate"])
    clean = P.simulate(base, seed, rew)
    det = tot = 0
    kinds, missed = {}, []
    for i in rnd.sample(range(len(base.inst)), 150):
        t = P.Table(a_bits, w_bits, spec["storage"], spec["clock_gate"])
        c, n, p = t.inst[i]
        q = dict(p)
        ins = [k for k in q if k not in ("Y", "X", "Q", "GCLK")]
        if len(ins) >= 2:
            a, b = rnd.sample(ins, 2)
            if q[a] == q[b]:
                continue
            if c in ("and3_1", "and4_1"):
                q[a] = q[b]
            else:
                q[a], q[b] = q[b], q[a]
        else:
            q[ins[0]] = "we"
        t.inst[i] = (c, n, q)
        tot += 1
        ok = P.simulate(t, seed, rew)["pass"]
        det += not ok
        k = kinds.setdefault(c, [0, 0])
        k[0] += not ok
        k[1] += 1
        if ok:
            missed.append([c, n, {k_: [p[k_], q[k_]] for k_ in p if p[k_] != q[k_]}])
    out[name] = {"clean_pass": clean["pass"], "mutations": tot, "detected": det, "detected_of_by_cell": kinds,
                 "missed": missed}
    print(name, det, tot, kinds, flush=True)
out["pass"] = all(v["clean_pass"] and v["detected"] == v["mutations"] for v in out.values())
(ROOT / ARGS.run / "mutation_controls.json").write_text(json.dumps(out, indent=1) + "\n")
