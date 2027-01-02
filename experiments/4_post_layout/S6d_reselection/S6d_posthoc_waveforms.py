"""S6d post hoc: transient waveforms of a typical final pair of S6d, re-simulated with the S5a netlists and settings.

The pair is the one chosen in 10 of 12 groups in C at 0.2 LSB and in G at 0.3 LSB with uniform baselines
(results/S6d_posthoc_pairs_*): U|dac_remap|0.3|48|INV_Sn2|2.9098|1.0392 (the baseline of S5a_posthoc_waveforms, extracted
as c41 in results/S5a_20261209_0021) and M|dac_remap|0.3|4|INV_S|0.84|1.4 (extracted as f164 in the selections of S6d).
The step is that of S5a_posthoc_waveforms.py with its code: the settling transient at ss 27 > -40 C, 1.62 V, after one
year (input stepping from x = 1; the level that sets the stored settling time of each cell, 14 for U and 13 for M), and the match-line discharge of
the sense-time pass at ff 27 > 85 C, 1.98 V. The times computed from the saved waveforms equal the stored ones within 1 %.

    python experiments/S6d_posthoc_waveforms.py

Writes results/S6d_posthoc_waveforms_<YYYYMMDD_HHMM>/waveforms.npz and waveforms.json.
"""
from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
import S5a_posthoc_waveforms as W  # noqa: E402

CELLS = {
    "U": dict(W.CELLS["U"], level=14),
    "M": {"key": "M|dac_remap|0.3|4|INV_S|0.84|1.4", "run": ROOT / "results" / "S6d_uniform_each_20261230_0305" / "sel" / "s5a",
          "t_stop": 1.2e-06, "t_max_step": 1e-10, "level": 13},
}


def main() -> int:
    cfg = W.S5A.load_cfg()
    conds = {c["name"]: c for c in cfg["conditions"]}
    a1y = W.S5A.a_1y(cfg)
    arrays, out = {}, {"cells": {}, "settle_condition": W.COND_SETTLE, "sense_condition": W.COND_SENSE, "x_prev": W.X_PREV, "a": a1y}
    for fam, c in CELLS.items():
        W.LEVEL = c["level"]
        cell = W.cell_of(c["run"], c["key"])
        rec = W.stored(c["run"], cell["name"], W.COND_SETTLE, "cell", "a1y")
        rows = rec["rows"]
        row = next(r for r in rows if r["level"] == c["level"] and r["x_prev"] == W.X_PREV)
        assert max(max(r["settle_up_s"], r["settle_lo_s"]) for r in rows) == max(row["settle_up_s"], row["settle_lo_s"]), "not the worst case"
        s = W.settle_case(cfg, cell, conds[W.COND_SETTLE], a1y, c["t_stop"], c["t_max_step"])
        ml = W.stored(c["run"], cell["name"], W.COND_SENSE, "ml")
        q = W.sense_case(cfg, cell, conds[W.COND_SENSE], ml["t_s_coarse_s"])
        chk = {"settle_up_s": (s["settle_up_s"], row["settle_up_s"]), "settle_lo_s": (s["settle_lo_s"], row["settle_lo_s"]), "t_s_s": (q["t_s_s"], ml["t_s_s"])}
        for k, (new, old) in chk.items():
            assert abs(new - old) <= 1e-2 * abs(old), (fam, k, new, old)
        out["cells"][fam] = {"key": c["key"], "level": c["level"], "cell": cell["name"], "run": str(c["run"].relative_to(ROOT)), "check_new_vs_stored": chk,
                             "slope_up_v_per_lsb": s["slope_up_v_per_lsb"], "final_up_v": s["final_up_v"], "slope_lo_v_per_lsb": s["slope_lo_v_per_lsb"],
                             "final_lo_v": s["final_lo_v"], "vdd_sense": conds[W.COND_SENSE]["vdd"]}
        arrays.update({f"{fam}_settle_{k}": s[k] for k in ("t", "x", "z", "dl")} | {f"{fam}_sense_t": q["t"], f"{fam}_sense_ml": q["ml"]})
        print(fam, cell["name"], {k: f"{v[0]:.6g} (stored {v[1]:.6g})" for k, v in chk.items()})
    od = ROOT / "results" / f"S6d_posthoc_waveforms_{dt.datetime.now(dt.timezone(dt.timedelta(hours=9))).strftime('%Y%m%d_%H%M')}"
    od.mkdir(parents=True, exist_ok=False)
    np.savez_compressed(od / "waveforms.npz", **arrays)
    (od / "waveforms.json").write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", od.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
