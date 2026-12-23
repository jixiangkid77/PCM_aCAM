"""S4c post hoc (not part of the frozen S4c decision): why cells with different lower and upper dividers have a
larger upper-bound error with PCM noise.

With the input map taken from the lower nominal curve, the upper divider of a mixed cell carries a different nominal
current at the target voltage, I_up,0(V_t) = G D exp(off). Threshold verify then programs the upper PCM at
G exp(off) instead of G. Two candidate mechanisms are compared against the system values (stored outputs only):

1. map gain: the ratio of the logarithmic slopes of the lower and upper nominal curves at V_t, which scales an
   input-referred conductance error;
2. conductance scaling: the upper PCM is programmed at G exp(off); with programming and read noise that do not scale
   in proportion to G, the relative noise, and with it the input-referred error, grows as G falls.

For every S4b and S4c cell (anchors excluded) the script writes off and the slope ratio per level (from the stored
instrument pools) and the upper-bound rms with PCM noise at t0 and at 1 y (ideal compensation) relative to the
equal-divider cells.

    python experiments/S4c_posthoc_noise_offset.py --s4b results/S4b_<stamp> --s4c results/S4c_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

G_LO, G_HI = 2.5e-6, 22.5e-6
THETA = np.arange(16) / 15.0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--s4b", required=True)
    ap.add_argument("--s4c", required=True)
    a = ap.parse_args()
    runs = [ROOT / a.s4b, ROOT / a.s4c]
    out = make_run_dir(ROOT / "results", "S4c_posthoc_noise", False)
    cells, curves = {}, {}
    for run in runs:
        for c in json.loads((run / "cells.json").read_text())["cells"]:
            if c["role"] != "anchor":
                cells[c["id"]] = (run, c)
        for r in csv.DictReader(open(run / "system" / "e54_curves_all.csv", encoding="utf-8")):
            curves[(r["design"], r["type"], r["condition"], r["node"], r["time"])] = float(r["rms_noext_lsb"])
    g = G_LO + THETA * (G_HI - G_LO)
    rows = []
    for cid, (run, c) in sorted(cells.items()):
        z = np.load(run / "instrument" / f"instrument_{c['group']}.npz")

        def pool(t, f):
            return z[f"pool__{cid}__{t}__{f}"]
        d = float(c["d_v"])
        lv, li = pool("L6T", "nom_vg"), np.maximum.accumulate(pool("L6T", "nom_ln_i"))
        uv, ui = pool("UINV", "nom_vg"), np.maximum.accumulate(pool("UINV", "nom_ln_i"))
        vt = np.interp(np.log(g * d), li, lv)
        off = np.interp(vt, uv, ui) - np.log(g * d)
        slope = np.interp(vt, lv, np.gradient(li, lv)) / np.interp(vt, uv, np.gradient(ui, uv))
        hist = np.asarray(json.loads((run / "system" / cid / "unclipped.json").read_text())["hist_all"]["UINV"], float)
        w = hist / hist.sum()
        rows.append({"cell": cid, "run": run.name, "lower": f"{c['lower'][0]:g}/{c['lower'][1]:g}",
                     "upper": f"{c['upper'][0]:g}/{c['upper'][1]:g}", "equal_dividers": c["lower"] == c["upper"],
                     "off_top": float(off[-1]), "off_weighted": float(np.sum(w * off)),
                     "g_scale_weighted": float(np.sum(w * np.exp(off))),
                     "slope_ratio_rms": float(math.sqrt(np.sum(w * slope ** 2))),
                     "UINV_all_t0": curves[(cid, "UINV", "all", "t0", "t0")],
                     "UINV_all_1y_ideal": curves[(cid, "UINV", "all", "ideal", "1y")],
                     "L6T_all_1y_ideal": curves[(cid, "L6T", "all", "ideal", "1y")]})
    eq = [r for r in rows if r["equal_dividers"]]
    ref_t0 = float(np.mean([r["UINV_all_t0"] for r in eq]))
    ref_1y = float(np.mean([r["UINV_all_1y_ideal"] for r in eq]))
    for r in rows:
        r["ratio_t0"] = r["UINV_all_t0"] / ref_t0
        r["ratio_1y_ideal"] = r["UINV_all_1y_ideal"] / ref_1y
    mixed = [r for r in rows if not r["equal_dividers"]]
    x = np.log([r["g_scale_weighted"] for r in mixed])
    y = np.log([r["ratio_1y_ideal"] for r in mixed])
    slope_fit = float(np.sum(x * y) / np.sum(x * x)) if len(mixed) else math.nan
    with open(out / "noise_offset.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    write_json(out / "summary.json", {
        "s4b": a.s4b, "s4c": a.s4c, "equal_divider_reference": {"UINV_all_t0": ref_t0, "UINV_all_1y_ideal": ref_1y},
        "fit_ln_ratio_vs_ln_gscale_through_origin": slope_fit,
        "note": "ratio_1y_ideal ~ g_scale^fit for the mixed cells; a fit near -0.7 means the input-referred PCM error "
                "grows about as G^-0.7 when the upper PCM is programmed at a lower conductance",
        "script_sha256": sha256_file(Path(__file__).resolve()), "end_jst": now_jst().isoformat(timespec="seconds")})
    for r in rows:
        print(f"{r['cell']:9s} {r['lower']:>7s} / {r['upper']:<7s} off {r['off_weighted']:+.2f} G scale "
              f"{r['g_scale_weighted']:.2f} slope ratio {r['slope_ratio_rms']:.2f} | UINV with noise t0 x{r['ratio_t0']:.2f}, "
              f"1 y ideal x{r['ratio_1y_ideal']:.2f}")
    print(f"fit (mixed cells): ratio ~ G scale^{slope_fit:.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
