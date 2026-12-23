"""S4j post hoc P3 (after P1/P2; not part of the frozen plan). Nothing in the S4j run folder is changed.

    python experiments/S4j_posthoc_p3.py --run results/S4j_<stamp> --p2 results/S4j_posthoc_<stamp>

P2 left the 0.1 LSB selections over 33 points open where the selected design failed at one of the eight new points
(sf, fs x -40, 85 C x 1.62, 1.98 V): the joint U (every grid point) and the main M_wc. P3 completes them: the rows that
are feasible at the 25 points under the selection's columns are evaluated at the eight new points in order of
increasing area until the smallest design feasible at all 33 points is found (U first; then M under the energy cap of
that U, ties and cap with the maximum over the 33 points of E', as the main rules).
Writes results/S4j_posthoc_p3_<stamp>/{p3_selection.json, p3_rows.csv, run.log}.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4j_pvt_extended as j  # noqa: E402
from S4j_posthoc import NEW_TAGS  # noqa: E402
from pcm_acam.io_utils import make_logger, make_run_dir, write_json  # noqa: E402

h, s4 = j.h, j.s4
R = 0.1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--p2", required=True)
    a = ap.parse_args()
    cfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / a.run
    out_dir = make_run_dir(ROOT / "results", "S4j_posthoc_p3", False)
    log = make_logger(out_dir / "run.log")
    log(f"source run {a.run}; P2 {a.p2}; new points {NEW_TAGS}")
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    occ = h.occupancy(gcfg)
    tags = j.all_tags(cfg)
    all_pts = tags + NEW_TAGS
    sp = {tg: j.read_space(run / f"space_{tg}.csv") for tg in tags}
    grid = j.nl_grid(cfg)
    labs = [h.nl_label(*g) for g in grid]
    common = [k_ for k_ in sp[j.TT] if all(k_ in sp[tg] for tg in tags)]
    models, nls, energy = {}, {}, {}
    for tg in NEW_TAGS:
        sp[tg] = {}
    rows_out = []

    def model(tg):
        if tg not in models:
            models[tg] = j.model_at(cfg, cfg4, e3b, p0cfg, log, tg)
            if tg in NEW_TAGS:
                nls[tg] = h.Nonlinear(models[tg], grid)
        return models[tg]

    def ensure_new(k_):
        """Evaluate one row at the eight new points (cached)."""
        if k_ in sp[NEW_TAGS[0]]:
            return
        fam, node, d, kk, inv, w, l = k_
        geo = (w, l)
        for tg in NEW_TAGS:
            m = model(tg)
            ev = m.evaluate(node, d, kk, inv, geo, geo)
            if ev is None:
                sp[tg][k_] = None
                rows_out.append({"pvt": tg, "key": "|".join(map(str, k_)), "feasible": False})
                continue
            p_l = float(m.clip_levels("L6T", geo, inv, kk, d)[-1])
            pc, _ = m.clip_upper_offset(geo, geo, inv, kk, d)
            clip = max(p_l, float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
            lo_p, up_p = h.per_level(m, node, d, kk, inv, geo)
            e_u, e_w = h.errs(lo_p, up_p, occ)
            y = {"family": fam, "node": node, "d_v": d, "k": kk, "inv": inv, "w": w, "l": l,
                 "area_um2": ev["area_um2"], "energy_fJ": ev["energy_fJ"], "e_cell": ev["e_cell"], "e_w": e_w,
                 "p_clip_top_c": clip, "v_sp_UINV": m.ys(inv, kk)["vy_star_nom"]}
            for g in grid:
                if node == "supply":
                    lo_n = np.sqrt(np.maximum(lo_p ** 2 + nls[tg].lower(geo, kk, d)[g], 0.0))
                    up_n = np.sqrt(np.maximum(up_p ** 2 + nls[tg].upper(geo, inv, kk, d)[g], 0.0))
                    ec, ew = h.errs(lo_n, up_n, occ)
                else:
                    ec, ew = ev["e_cell"], e_w
                y[f"e_cell|{h.nl_label(*g)}"] = ec
                y[f"e_w|{h.nl_label(*g)}"] = ew
            sp[tg][k_] = y
            rows_out.append({"pvt": tg, "key": "|".join(map(str, k_)), "feasible": True, "e_cell": y["e_cell"],
                             "clip": clip})

    def e_at(k_, tg):
        if (k_, tg) not in energy:
            y = sp[tg][k_]
            m = model(tg)
            m._ys.setdefault((y["inv"], y["k"]), {"vy_star_nom": y["v_sp_UINV"]})
            energy[(k_, tg)] = y["energy_fJ"] + m.inv_energy(y["inv"], y["k"], (y["w"], y["l"]), y["d_v"], y["node"])
        return energy[(k_, tg)]

    def e33(k_):
        return max(e_at(k_, tg) for tg in all_pts)

    def ok_at(k_, pts, ecol, role):
        lim = (1.10 if role == "U" else 1.0) * guard[k_[1]] * R
        for tg in pts:
            y = sp[tg][k_]
            if y is None or y[ecol] > lim or y["p_clip_top_c"] > j.CLIP_MAX:
                return False
        return True

    def first(fam, ecol, cap):
        """Smallest row of the family feasible at all 33 points (ties and cap by E' over 33 points)."""
        cands = sorted((k_ for k_ in common if k_[0] == fam and ok_at(k_, tags, ecol, fam)),
                       key=lambda k_: sp[j.TT][k_]["area_um2"])
        i, n_eval = 0, 0
        while i < len(cands):
            a0 = sp[j.TT][cands[i]]["area_um2"]
            same = [k_ for k_ in cands[i:] if abs(sp[j.TT][k_]["area_um2"] - a0) <= 1e-12]
            good = []
            for k_ in same:
                ensure_new(k_)
                n_eval += 1
                if ok_at(k_, NEW_TAGS, ecol, fam) and e33(k_) <= cap:
                    good.append(k_)
            if good:
                return min(good, key=e33), n_eval, len(cands)
            i += len(same)
        return None, n_eval, len(cands)

    def brief(k_):
        if k_ is None:
            return None
        x = sp[j.TT][k_]
        ys = [sp[tg][k_] for tg in all_pts]
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": [x["w"], x["l"]],
                "area_um2": x["area_um2"], "energy2_wc33_fJ": e33(k_)}

    t0 = time.time()
    out = []
    for lab, ecol in [("main", "e_cell")] + [(q, f"e_cell|{q}") for q in labs]:
        u, nu, cu = first("U", ecol, math.inf)
        m, nm, cm = first("M", ecol, e33(u) if u else math.inf)
        ratio = sp[j.TT][m]["area_um2"] / sp[j.TT][u]["area_um2"] if (u and m) else None
        res = {"selection": lab, "target_lsb": R, "U_33": brief(u), "M_33": brief(m), "ratio_33": ratio,
               "energy_ok": bool(u and m and e33(m) <= e33(u)), "pass": bool(ratio is not None and ratio <= 0.80),
               "U_rows_evaluated": nu, "U_candidates_25": cu, "M_rows_evaluated": nm, "M_candidates_25": cm}
        out.append(res)
        log(f"P3 {lab}: U {brief(u)}; M {brief(m)}; ratio {ratio} ({time.time() - t0:.0f} s)")
    write_json(out_dir / "p3_selection.json", s4.clean(out), indent=1)
    s4.write_csv(out_dir / "p3_rows.csv", rows_out)
    log(f"done ({time.time() - t0:.0f} s)")
    print(out_dir.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
