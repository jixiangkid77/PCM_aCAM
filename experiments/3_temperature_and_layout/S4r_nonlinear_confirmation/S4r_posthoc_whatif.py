"""S4r after the run: what if the baseline of the failing group had exceeded its limit in the device pools?

The baseline of C, W14|nonlinear|0.2 (remap D 0.15 V k32 INV_Sn2) met its limit at 0.994 of it, with a 95 % interval
of 0.966-1.024. With another set of instances it could have exceeded it. This script applies the frozen follow-up rule
of S4r to that case: the row is excluded from the group's baseline selection and the group is selected again with the
S4q rules (S4r_nlconfirm.SelectorR and resolve). Design model only; the new cells are not evaluated in device pools.

Missing worst-case energies are computed with the S4q energy code and stored in the output folder, together with the
energies of the S4r run (copied at the first start), so a second start reproduces the result without simulation. No
Monte Carlo record is computed (budget 0); a selection that needs one is reported as such.

It also lists, for the same group, every feasible co-design row at the input remap with D = 0.15 V and equal dividers
of length 2 or 4 um up to the area of the selected co-design cell: its largest C error over the limit, its model
clipping and its worst-case energy where stored (the selection computes energies only for rows that meet the error
limit and the clipping cutoff). This shows why the grid offers nothing smaller within the energy cap.

Usage (from the repository root):
    python3 experiments/S4r_posthoc_whatif.py --run results/S4r_20261204_1636 --out results/S4r_20261204_1636/posthoc_whatif
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "src"))

import S4r_nlconfirm as R  # noqa: E402
import S4q_noniso as Q  # noqa: E402

CASES = [("C", "W14|nonlinear|0.2", "U", "U|dac_remap|0.15|32|INV_Sn2|2.3759|0.8485")]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    run, out = ROOT / args.run, ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)
    if not (out / "energy.json").exists() and (run / "energy.json").exists():
        shutil.copy(run / "energy.json", out / "energy.json")
    lines = []

    def log(msg):
        lines.append(str(msg))
        print(msg, flush=True)

    cfg = R.load_cfg()
    qcfg, qplan, sp, store, sel, groups = R.models_and_sel(cfg, out)
    res = {"note": "post hoc, design model; not part of the frozen S4r decisions", "cases": []}
    for scn, gname, des, ks in CASES:
        g = groups[gname]
        sel.excl = {(scn, gname, des): {sp.index[Q.parse_ks(ks)]}}
        x = R.resolve(sel, store, sp, qplan, scn, g, 1, {"max_energy_rows": 300, "max_mc_cellpoints": 0}, log)
        case = {"scenario": scn, "group": gname, "excluded": {des: ks},
                **{k: v for k, v in x.items() if not k.startswith("need_")}}
        res["cases"].append(case)
        log(f"{scn} {gname}, {des} {ks} excluded: status {x['status']}")
        for d in ("U", "M"):
            if x.get(d):
                log(f"  {d} {x[d]['ks']}: area {x[d]['area']:.3f} um^2, E' {x[d]['e2_wc']:.1f} fJ, "
                    f"e / limit {x[d]['e_over_limit']:.4f}, model clipping {x[d]['clip_model_max']:.4f}")
        if x.get("ratio_M") is not None:
            log(f"  ratio M/U {x['ratio_M']:.4f}")
    # co-design rows of the failing group at D = 0.15 V with 2 or 4 um dividers, up to the selected area
    scn, gname = R.FAILING
    g = groups[gname]
    sel.excl = {}
    frozen = sel.select(scn, g)
    em = sel.emax(scn, g["col"])
    cv, _ = sel.cvals(scn, g["enc"])
    cmax = cv.max(axis=0)
    feas = sel.feasible(scn)
    lim = 1.0 * g["target_lsb"] * sel.node_guard
    cap = frozen["U"]["e2_wc"]
    rows = []
    for i, ks in enumerate(sp.keys):
        f = ks.split("|")
        if f[0] != "M" or f[1] != "dac_remap" or f[2] != "0.15" or f[6] not in ("2", "4") or not feas[i]:
            continue
        if sp.area[i] > frozen["M"]["area"] + 1e-9:
            continue
        e2 = None if sel.e2_missing(i, scn) else float(sel.e2_wc(i, scn))
        rows.append({"ks": ks, "area": float(sp.area[i]), "e_over_limit": float(em[i] / lim[i]),
                     "clip_model_max": float(cmax[i]), "e2_wc": e2,
                     "e2_over_cap": None if e2 is None else e2 / cap})
    rows.sort(key=lambda r_: (r_["area"], r_["ks"]))
    res["grid_rows_failing_group"] = {"cap_fJ": cap, "frozen_M": frozen["M"]["ks"], "rows": rows}
    log(f"{scn} {gname}: co-design rows at D 0.15 V with 2 or 4 um dividers up to {frozen['M']['area']:.3f} um^2 "
        f"(cap {cap:.1f} fJ)")
    for r_ in rows:
        e2s = "not computed" if r_["e2_wc"] is None else f"{r_['e2_wc']:.1f} fJ ({r_['e2_over_cap']:.3f} of the cap)"
        log(f"  {r_['area']:7.3f} {r_['ks']}: e / limit {r_['e_over_limit']:.4f}, clipping {r_['clip_model_max']:.4f}, "
            f"E' {e2s}")
    (out / "whatif.json").write_text(json.dumps(res, indent=1, default=float))
    (out / "whatif.log").write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
