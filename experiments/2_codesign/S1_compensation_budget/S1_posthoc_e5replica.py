"""S1 post hoc (after the decisions; not part of the frozen plan): the replica law with the E5 draws themselves.

    python experiments/S1_posthoc_e5replica.py --run results/S1_<stamp>

R1s compared the replica law, evaluated with the converged q(N) of the AIHWKit model, with the E5 added rms, which
E5 computed from one draw of a_hat per array (300 arrays; 5 datasets x 3 splits x 20 seeds) and averaged over the forest
bounds, so the arrays of the large forests weigh most. Here I regenerate the E5 replica draws exactly
(E5_reliability_cost.replica_draws: default_rng([base_seed, ds_idx, split, seed, 60, N]), the E4 estimator at 1 y, and
a_inf from the 1e6-replica draw of the same array), weight each array by its own bound counts per level and type
(S4k occupancy_splits.json, per split and summed over the 20 seeds), and evaluate the same law with these realized
factors instead of q(N). If the law is right, this must reproduce the E5 added rms for every N, including N = 256.

Writes results/S1_posthoc_e5replica_<stamp>/{e5replica.csv, summary.json, run.log}.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import E5_reliability_cost as E5  # noqa: E402
from pcm_acam.acam import replica_factor  # noqa: E402
from pcm_acam.io_utils import make_logger, make_run_dir, write_json  # noqa: E402

TYPES = ("L6T", "UINV")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    out = make_run_dir(ROOT / "results", "S1_posthoc_e5replica", False)
    log = make_logger(out / "run.log")
    cfg4 = json.loads((ROOT / "experiments" / "E4_config.json").read_text())
    cfg5 = json.loads((ROOT / "experiments" / "E5_config.json").read_text())
    rep = json.loads((run / "replica.json").read_text())
    m2 = np.asarray(rep["m2_all_us2"], float)
    dg = cfg4["circuit"]["g_hi_us"] - cfg4["circuit"]["g_lo_us"]
    occ = json.loads((ROOT / "results" / "S4k_20261129_1702" / "occupancy_splits.json").read_text())["per_split"]
    p, sch = E5.pcm_setup(cfg4)
    names = list(cfg4["datasets"])
    times = cfg4["times_inference_s"]
    t_idx, t_inf = list(times).index("1y"), float(times["1y"])
    counts = cfg5["e52"]["replica_counts"]
    acc = {(t, n): [0.0, 0.0] for t in TYPES for n in counts}
    dev = {n: [] for n in counts}
    for ds in names:
        for split in cfg5["full_set"]["split_seeds"]:
            h = {t: np.asarray(occ[f"{ds}|{split}"][t], float) / cfg5["full_set"]["device_seeds"] for t in TYPES}
            for seed in range(cfg5["full_set"]["device_seeds"]):
                big = E5.replica_draws(cfg4, cfg5, names.index(ds), split, seed, cfg5["e52"]["n_limit"])
                a_inf = replica_factor(sch, big, "all", t_idx, t_inf, p)
                for n in counts:
                    a_n = replica_factor(sch, E5.replica_draws(cfg4, cfg5, names.index(ds), split, seed, n), "all",
                                         t_idx, t_inf, p)
                    dev[n].append(a_n / a_inf - 1)
                    f2 = (a_inf / a_n - 1) ** 2
                    for t in TYPES:
                        acc[(t, n)][0] += f2 * float(np.sum(h[t] * m2))
                        acc[(t, n)][1] += float(np.sum(h[t]))
            log(f"{ds} split {split} done")
    e5 = {}
    for r in csv.DictReader(open(ROOT / "results" / "E5_20261024_0210" / "e52_added.csv", encoding="utf-8")):
        if r["variant"] == "d" and r["condition"] == "all" and r["time"] == "1y" and r["cell_set"] == "6T2M" \
                and r["node"] in ("dac_remap", "supply"):
            e5[(r["design"], r["type"], r["node"], int(float(r["param"])))] = float(r["added_rms_lsb"])
    ahat = {int(float(r["param"])): float(r["rms_rel_to_limit"])
            for r in csv.DictReader(open(ROOT / "results" / "E5_20261024_0210" / "e52_ahat.csv", encoding="utf-8"))
            if r["time"] == "1y" and r["variant"] == "d"}
    rows = []
    for (des, t, node, n), v in sorted(e5.items()):
        pred = 15.0 * np.sqrt(acc[(t, n)][0] / acc[(t, n)][1]) / dg
        rows.append({"design": des, "type": t, "node": node, "N": n, "pred_realized_lsb": pred, "e5_lsb": v,
                     "ratio": pred / v})
    with open(out / "e5replica.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    summ = {"ratio_min": min(x["ratio"] for x in rows), "ratio_max": max(x["ratio"] for x in rows),
            "ahat_dev_rms_regenerated": {n: float(np.sqrt(np.mean(np.square(dev[n])))) for n in counts},
            "ahat_dev_rms_e5": ahat}
    write_json(out / "summary.json", summ, indent=1)
    log(json.dumps(summ))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
