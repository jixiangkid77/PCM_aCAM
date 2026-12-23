"""S4c post hoc (not part of the frozen S4c decision): how well each design-time error model predicts the system.

For every S4b and S4c cell found in the S4c cell space (input remap node), the system bound error (all bounds,
uniform drift, 1 y, worse of the two types) is compared with three design-time predictions stored in
cell_space_c.csv: the re-exposure laws with the shared-data-line residual (e_cell), the static-mismatch proxy of
S4b calibrated once on P1 (e_b4), and that proxy with the residual (e_b4c). Stored outputs only.

    python experiments/S4c_posthoc_predictor_accuracy.py --s4b results/S4b_<stamp> --s4c results/S4c_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--s4b", required=True)
    ap.add_argument("--s4c", required=True)
    a = ap.parse_args()
    runs = [ROOT / a.s4b, ROOT / a.s4c]
    out = make_run_dir(ROOT / "results", "S4c_posthoc_predictor", False)
    curves = {}
    for run in runs:
        for r in csv.DictReader(open(run / "system" / "e54_curves_all.csv", encoding="utf-8")):
            curves[(r["design"], r["type"], r["condition"], r["node"], r["time"])] = float(r["rms_noext_lsb"])
    space = {}
    for x in csv.DictReader(open(runs[1] / "cell_space_c.csv", encoding="utf-8")):
        if x["node"] != "dac_remap":
            continue
        key = (float(x["d_v"]), float(x["k"]), x["inv"], float(x["lower_w"]), float(x["lower_l"]),
               float(x["upper_w"]), float(x["upper_l"]))
        space[key] = x
    rows = []
    for run in runs:
        for c in json.loads((run / "cells.json").read_text())["cells"]:
            key = (float(c["d_v"]), float(c["k"]), c["inv"], *map(float, c["lower"]), *map(float, c["upper"]))
            x = space.get(key)
            if x is None:
                continue
            meas = max(curves[(c["id"], t, "unif", "dac_remap", "1y")] for t in ("L6T", "UINV"))
            row = {"cell": c["id"], "run": run.name, "equal_dividers": list(c["lower"]) == list(c["upper"]),
                   "measured_lsb": meas}
            for q, lab in (("e_cell", "laws"), ("e_b4", "proxy"), ("e_b4c", "proxy_residual")):
                v = float(x[q])
                row[f"{lab}_lsb"] = v
                row[f"{lab}_rel"] = v / meas - 1
            rows.append(row)
    with open(out / "predictor_accuracy.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    eq = [r for r in rows if r["equal_dividers"] and r["cell"] != "P1"]
    summ = {lab: {"equal_dividers_excl_P1_max_abs_rel": max(abs(r[f"{lab}_rel"]) for r in eq),
                  "equal_dividers_excl_P1_mean_rel": sum(r[f"{lab}_rel"] for r in eq) / len(eq),
                  "all_max_abs_rel": max(abs(r[f"{lab}_rel"]) for r in rows)}
            for lab in ("laws", "proxy", "proxy_residual")}
    write_json(out / "summary.json", {"s4b": a.s4b, "s4c": a.s4c, "n_cells": len(rows), "summary": summ,
                                      "note": "P1 is the proxy calibration cell and is excluded from the equal-divider "
                                              "summary; the U cells are not in the cell space and are not compared",
                                      "script_sha256": sha256_file(Path(__file__).resolve()),
                                      "end_jst": now_jst().isoformat(timespec="seconds")})
    for r in rows:
        print(f"{r['cell']:9s} equal {str(r['equal_dividers']):5s} measured {r['measured_lsb']:.3f} | laws "
              f"{r['laws_rel']:+.0%} | proxy {r['proxy_rel']:+.0%} | proxy + residual {r['proxy_residual_rel']:+.0%}")
    print(json.dumps(summ, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
