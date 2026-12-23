"""P0 post hoc: does the static (absorbed) current mismatch of the divider rank the geometries the same way as the
mismatch that the input remap re-exposes after one year?

Static: rms over theta of sqrt(sum_p s_p(I)^2) (relative current mismatch at programming, absorbed by verify).
Re-exposed: predicted remap rms (LSB) from law_predict.predict. Minimum pull-down, D = 0.2 V, tt, 27 C.
Not part of the frozen P0 decision.
"""
import csv, json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.law_predict import divider_sensitivity, predict, pulldown_sensitivity  # noqa: E402
from pcm_acam.spice_iv import MM_KEYS  # noqa: E402
from pcm_acam.io_utils import make_run_dir, write_json  # noqa: E402

cfg = json.loads((ROOT / "experiments/P0_config.json").read_text())
lib = ROOT / cfg["models"]["subset_dir"] / cfg["models"]["lib_pattern"].format(corner="tt")
sw = cfg["sweep"]
a = (cfg["drift"]["t_s"] / cfg["drift"]["t0_s"]) ** (-cfg["drift"]["nu"])
theta = np.arange(16) / 15.0
pd = pulldown_sensitivity(lib, "nfet_01v8_lvt", 0.42, 0.15, 1.8, 100e-9 * 0.42 / 0.15, sw, temp=27)
geoms = [(w, l) for w in (0.42, 0.84, 1.68) for l in (0.15, 0.5, 1.0, 2.0, 4.0, 8.0)]
geoms += [(round(0.42 * np.sqrt(k), 4), round(0.15 * np.sqrt(k), 4)) for k in (2, 4, 8, 16, 32, 64)]
rows = []
for w, l in geoms:
    _, _, curves = divider_sensitivity(lib, "nfet_01v8", w, l, pd["vsw_nom"], sw, temp=27)
    try:
        pr = predict(curves, theta, 2.5, 22.5, 0.2, a, pd["sigma_delta"])
    except Exception:
        continue
    s1 = pr["s_at_I"]
    static = float(np.sqrt(np.mean(sum(np.array(s1[k]) ** 2 for k in MM_KEYS))))
    rows.append({"w_um": w, "l_um": l, "gate_area_um2": w * l, "static_rel_mismatch": static,
                 "reexposed_remap_rms_lsb": pr["rms_lsb"]["pdk|dac_remap"]})
rows = [r for r in rows if np.isfinite(r["static_rel_mismatch"]) and np.isfinite(r["reexposed_remap_rms_lsb"])]
st = np.array([r["static_rel_mismatch"] for r in rows]); re_ = np.array([r["reexposed_remap_rms_lsb"] for r in rows])
rk = lambda x: np.argsort(np.argsort(x))
rho = float(np.corrcoef(rk(st), rk(re_))[0, 1])
ratio = re_ / st
run = make_run_dir(ROOT / "results", "P0_posthoc_static", False)
with open(run / "static_vs_reexposed.csv", "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
write_json(run / "summary.json", {"n": len(rows), "spearman_rank_corr": rho,
                                   "reexposed_per_static_min": float(ratio.min()), "reexposed_per_static_max": float(ratio.max())})
for r in sorted(rows, key=lambda r: r["static_rel_mismatch"]):
    print(f"{r['w_um']:>6}/{r['l_um']:<6} WL {r['gate_area_um2']:.3f} static {100*r['static_rel_mismatch']:.2f}% re-exposed {r['reexposed_remap_rms_lsb']:.3f} LSB")
print("spearman", rho, "ratio range", ratio.min(), ratio.max(), run)
