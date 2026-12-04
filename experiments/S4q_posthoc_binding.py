"""S4q after the run: which limit sizes the selected cells under each sign-off (I45, C, G; 0.2 and 0.3 LSB).

For the selected baseline U of every decided group: the area of the smallest feasible baseline row that meets the error
limit alone (1.10 x target x guard), and of the smallest that meets the model clipping limit alone (top-level clipping at
most 5 %, the Monte Carlo band). A ratio of the first to the selected area near 1 means the error limit sizes the
baseline; a second ratio near or above 1 means clipping does (the selected rows above 5 % passed by Monte Carlo).
For the co-design M: the same with its error limit (1.00 x target x guard) and 4 %, and the smallest row meeting both
(without the energy cap); a selected M larger than that is sized by the energy cap.

Model values from the stored S4q spaces; no simulation. Not part of the frozen decisions.

Usage (from the repository root):
    python3 experiments/S4q_posthoc_binding.py --run results/S4q_20261202_2158 --s4r results/S4r_20261204_1636
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "src"))

import S4r_nlconfirm as R  # noqa: E402


def smallest(sp, mask):
    return float(np.min(sp.area[mask])) if np.any(mask) else None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--s4r", required=True)
    args = ap.parse_args()
    run = ROOT / args.run
    cfg = R.load_cfg()
    qcfg, qplan, sp, store, sel, groups = R.models_and_sel(cfg, ROOT / args.s4r)
    sels = json.loads((run / "selections.json").read_text())["selections"]
    rows, lines = [], []
    for x in sels:
        if x["model_only"] or x["scenario"] not in ("I45", "C", "G") or x["group"].endswith("|0.1"):
            continue
        if x["status"] != "decided":
            continue
        scn, g = x["scenario"], groups[x["group"]]
        em = sel.emax(scn, g["col"])
        cv, _ = sel.cvals(scn, g["enc"])
        cmax = np.max(cv, axis=0)
        feas = sel.feasible(scn)
        rec = {"scenario": scn, "group": x["group"], "ratio": x["ratio_M"]}
        for des, fac, band in (("U", 1.10, 0.05), ("M", 1.0, 0.04)):
            f = feas & (sel.fam == des)
            lim = fac * g["target_lsb"] * sel.node_guard
            a_sel = x[des]["area"]
            a_err = smallest(sp, f & (em <= lim))
            a_clip = smallest(sp, f & (cmax <= band))
            a_both = smallest(sp, f & (em <= lim) & (cmax <= band))
            rec[des] = {"ks": x[des]["ks"], "area": a_sel, "error_only": a_err, "clipping_only": a_clip,
                        "error_and_clipping": a_both,
                        "error_only_over_selected": None if a_err is None else a_err / a_sel,
                        "clipping_only_over_selected": None if a_clip is None else a_clip / a_sel,
                        "error_and_clipping_over_selected": None if a_both is None else a_both / a_sel}
        rows.append(rec)
        u, m = rec["U"], rec["M"]
        lines.append(f"{scn:4s} {x['group']:20s} U {u['area']:7.3f}: error only {u['error_only_over_selected']:.2f}, "
                     f"clipping only {u['clipping_only_over_selected']:.2f} | M {m['area']:7.3f}: error only "
                     f"{m['error_only_over_selected']:.2f}, clipping only {m['clipping_only_over_selected']:.2f}, both "
                     f"{m['error_and_clipping_over_selected']:.2f}")
    summ = {}
    for scn in ("I45", "C", "G"):
        rs = [r_ for r_ in rows if r_["scenario"] == scn]
        e = [r_["U"]["error_only_over_selected"] for r_ in rs]
        summ[scn] = {"groups": len(rs), "U_error_only_over_selected": [min(e), max(e)],
                     "U_error_only_at_least_0.97": sum(v >= 0.97 for v in e)}
    out = {"note": "post hoc, design model; not part of the frozen S4q decisions", "summary": summ, "rows": rows}
    (run / "posthoc_binding.json").write_text(json.dumps(out, indent=1))
    (run / "posthoc_binding.log").write_text("\n".join(lines + [json.dumps(summ)]) + "\n")
    print("\n".join(lines))
    print(json.dumps(summ))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
