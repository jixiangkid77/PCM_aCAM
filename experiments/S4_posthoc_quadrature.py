"""S4 post hoc (not part of the frozen S4 decision): do the re-exposed mismatch and the PCM noise add in quadrature
in the system, so that the time to an error budget follows from the PCM-noise floor and the deterministic bound error?

From the stored S4 outputs only (nothing is simulated again):
  floor(t)  = rms with PCM noise at the ideal node (condition all)
  det(t)    = rms without PCM noise at the node (condition unif, all bounds), i.e. the re-exposed mismatch
  total(t)  = rms with PCM noise at the node (condition all)
  quadrature prediction: sqrt(floor^2 + det^2), compared with total; the excess sqrt(total^2 - floor^2) is
  compared with det. The time to the budgets 1.25/1.5/1.75 LSB is computed with E5.time_to_budget from the
  predicted and from the stored curves. The slope of total(t) per e-fold of time near 1-3 y tells how strongly a
  small rms difference moves the time to a budget.

    python experiments/S4_posthoc_quadrature.py --run results/S4_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

_spec = importlib.util.spec_from_file_location("e5_reliability_cost", ROOT / "experiments" / "E5_reliability_cost.py")
E5 = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = E5
_spec.loader.exec_module(E5)

CELLS = ("M_r010", "M_r020", "U_r020", "U_r030", "P1", "P3")      # M_r030 is the same cell as M_r020
TYPES = ("L6T", "UINV")
NODES = ("dac_remap", "supply")
BUDGETS = (1.25, 1.5, 1.75)
YEAR = 31536000.0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = Path(a.run) if Path(a.run).is_absolute() else ROOT / a.run
    src = run / "system" / "e54_curves_all.csv"
    rows = list(csv.DictReader(open(src, encoding="utf-8")))
    cur = {}
    for r in rows:
        if r["cell_set"] != "6T2M":
            continue
        cur[(r["design"], r["type"], r["condition"], r["node"], r["time"])] = (float(r["t_s"]), float(r["rms_noext_lsb"]))
    times = sorted({(v[0], k[4]) for k, v in cur.items() if k[4] != "t0"})
    out = make_run_dir(ROOT / "results", "S4_posthoc_quad", False)

    quad, tb = [], []
    for cid in CELLS:
        for typ in TYPES:
            for node in NODES:
                pred_series, total_series = [], []
                for ts, lab in times:
                    floor = cur[(cid, typ, "all", "ideal", lab)][1]
                    det = cur[(cid, typ, "unif", node, lab)][1]
                    total = cur[(cid, typ, "all", node, lab)][1]
                    pred = math.sqrt(floor ** 2 + det ** 2)
                    excess = math.sqrt(max(total ** 2 - floor ** 2, 0.0))
                    pred_series.append(pred)
                    total_series.append(total)
                    quad.append({"cell": cid, "type": typ, "node": node, "time": lab, "t_s": ts, "floor_lsb": floor,
                                 "det_lsb": det, "total_lsb": total, "quad_pred_lsb": pred,
                                 "pred_rel_err": pred / total - 1, "excess_lsb": excess,
                                 "excess_over_det": excess / det if det > 0 else ""})
                t_s = [t for t, _ in times]
                v0 = cur[(cid, typ, "all", "t0", "t0")][1]      # E5 stores t0 under node "t0"
                for b in BUDGETS:
                    st_s, t_sim = E5.time_to_budget(t_s, total_series, v0, b)
                    st_p, t_pred = E5.time_to_budget(t_s, pred_series, v0, b)
                    tb.append({"cell": cid, "type": typ, "node": node, "budget_lsb": b, "status_sim": st_s,
                               "t_sim_y": t_sim / YEAR, "status_pred": st_p, "t_pred_y": t_pred / YEAR,
                               "ratio_pred_sim": (t_pred / t_sim) if (math.isfinite(t_sim) and t_sim > 0
                                                                      and math.isfinite(t_pred)) else ""})
    # slope of the stored total rms per e-fold of time between 1 y and 3 y (input remap)
    slopes = []
    for cid in CELLS:
        for typ in TYPES:
            (t1, v1), (t3, v3) = cur[(cid, typ, "all", "dac_remap", "1y")], cur[(cid, typ, "all", "dac_remap", "3y")]
            slopes.append({"cell": cid, "type": typ, "rms_1y": v1, "rms_3y": v3,
                           "slope_lsb_per_efold": (v3 - v1) / math.log(t3 / t1)})

    def wcsv(name, rr):
        with open(out / name, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rr[0].keys()))
            w.writeheader()
            w.writerows(rr)

    wcsv("quadrature.csv", quad)
    wcsv("time_to_budget.csv", tb)
    wcsv("slopes.csv", slopes)
    late = [q for q in quad if q["t_s"] >= 86400]
    fin = [r for r in tb if r["ratio_pred_sim"] != ""]
    summary = {
        "note": "post hoc; not part of the frozen S4 criteria",
        "source": str(src.relative_to(ROOT)), "source_sha256": sha256_file(src),
        "script_sha256": sha256_file(Path(__file__).resolve()), "date_jst": now_jst().isoformat(timespec="seconds"),
        "quad_pred_max_abs_rel_err_all_times": max(abs(q["pred_rel_err"]) for q in quad),
        "quad_pred_max_abs_rel_err_from_1d": max(abs(q["pred_rel_err"]) for q in late),
        "time_to_budget_pred_over_sim_range": [min(r["ratio_pred_sim"] for r in fin),
                                               max(r["ratio_pred_sim"] for r in fin)] if fin else None,
        "n_time_to_budget_finite": len(fin),
        "slope_lsb_per_efold_range": [min(s["slope_lsb_per_efold"] for s in slopes),
                                      max(s["slope_lsb_per_efold"] for s in slopes)],
    }
    write_json(out / "summary.json", summary)
    print(out.relative_to(ROOT))
    for k, v in summary.items():
        print(k, v)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
