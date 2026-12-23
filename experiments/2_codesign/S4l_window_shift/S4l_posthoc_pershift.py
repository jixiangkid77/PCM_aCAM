"""S4l post hoc (after the decisions; not part of the frozen plan): worst-case selections over the 25 PVT points for
one fixed window shift, with the reason each smaller row fails.

    python experiments/S4l_posthoc_pershift.py --run results/S4l_<stamp> --out results/S4l_posthoc_pershift_<stamp> \
        --shift 1.0 --targets 0.2,0.3

The frozen pvt phase computed only the scopes "all shifts" and "shift 0"; every pooled selection used the largest shift
of the grid (2 uS), where the model charges nothing for the shift. This repeats the S4l pvt selection (same rules, same
point order, same Evaluator) with the rows of one shift only, for the linear and the nonlinear (V0_ref 1 V, beta 0)
variants, and records for every row tried the first point and constraint at which it fails (error, clipping, energy
cap). Writes <out>/pershift_s<shift>.json and <out>/pershift_s<shift>.log; each selection is written as soon as it is
done.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4l_window as L  # noqa: E402
from pcm_acam.io_utils import make_logger, write_json  # noqa: E402

j, h, s4 = L.j, L.h, L.s4


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--shift", type=float, required=True)
    ap.add_argument("--targets", default="0.2,0.3")
    a = ap.parse_args()
    cfg = L.load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / a.run
    out = ROOT / a.out
    out.mkdir(parents=True, exist_ok=True)
    s = a.shift
    name = f"pershift_{L.tag_s(s)}"
    log = make_logger(out / f"{name}.log")
    t0 = time.time()
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = j.all_tags(jcfg)
    order = [t for t in L.HARD_FIRST if t in tags] + [t for t in tags if t not in L.HARD_FIRST]
    ev = L.Evaluator(jcfg, cfg4, e3b, p0cfg, log, h.occupancy(gcfg))
    tt = {}
    for r in csv.DictReader(open(run / f"space_tt_{L.tag_s(s)}.csv", encoding="utf-8")):
        key = (r["family"], r["node"], float(r["d_v"]), float(r["k"]), r["inv"], float(r["w"]), float(r["l"]))
        tt[key] = {q: (float(r[q]) if q not in ("family", "node", "inv") else r[q]) for q in r}
        ev.rows[(j.TT, s, key)] = tt[key]

    def e_wc(key):
        return max(ev.e2(tg, s, key) for tg in tags)

    def first_fail(key, lim, col):
        for tg in order:
            y = ev.row(tg, s, key)
            if y is None:
                return tg, "infeasible"
            if float(y[col]) > lim * guard[key[1]]:
                return tg, "error"
            if float(y["p_clip_top_c"]) > L.CLIP_MAX:
                return tg, "clipping"
        return None, None

    def select(fam, lim, col, cap):
        cand = sorted([k_ for k_, y in tt.items() if k_[0] == fam and float(y[col]) <= lim * guard[k_[1]]
                       and float(y["p_clip_top_c"]) <= L.CLIP_MAX], key=lambda q: tt[q]["area_um2"])
        tried = []
        i = 0
        while i < len(cand):
            a0 = tt[cand[i]]["area_um2"]
            same = [q for q in cand[i:] if abs(tt[q]["area_um2"] - a0) <= 1e-12]
            good = []
            for key in same:
                tg, why = first_fail(key, lim, col)
                if why is None and e_wc(key) > cap:
                    why = "energy_cap"
                tried.append({"node": key[1], "d_v": key[2], "k": key[3], "inv": key[4], "div": [key[5], key[6]],
                              "area_um2": tt[key]["area_um2"], "fails_at": tg, "fails_on": why})
                if why is None:
                    good.append(key)
            if good:
                return min(good, key=e_wc), tried
            i += len(same)
        return None, tried

    def brief(key, col, lim_f, r):
        if key is None:
            return None
        ys = [ev.row(tg, s, key) for tg in tags]
        e = [float(y[col]) for y in ys]
        c = [float(y["p_clip_top_c"]) for y in ys]
        return {"shift_us": s, "node": key[1], "d_v": key[2], "k": key[3], "inv": key[4], "div": [key[5], key[6]],
                "area_um2": tt[key]["area_um2"], "energy2_wc_fJ": e_wc(key),
                "e_max_over_limit": max(e) / (lim_f * guard[key[1]] * r), "clip_max": max(c)}

    rows = []
    for r in [float(x) for x in a.targets.split(",")]:
        for variant, col in (("linear", "e_cell"), ("nonlinear", "e_cell_nl")):
            u, tu = select("U", 1.10 * r, col, math.inf)
            cap = e_wc(u) if u else math.inf
            m, tm = select("M", r, col, cap)
            bu, bm = brief(u, col, 1.10, r), brief(m, col, 1.0, r)
            ratio = bm["area_um2"] / bu["area_um2"] if (bu and bm) else None
            e_ok = bool(bu and bm and bm["energy2_wc_fJ"] <= bu["energy2_wc_fJ"])
            rows.append({"variant": variant, "shift_us": s, "target_lsb": r, "U": bu, "M": bm, "area_ratio": ratio,
                         "energy_ok": e_ok, "ratio_le_0.80": bool(ratio is not None and ratio <= 0.80 and e_ok),
                         "U_tried": tu, "M_tried": tm})
            write_json(out / f"{name}.json", s4.clean({"shift_us": s, "rows": rows}), indent=1)
            log(f"{variant} shift {s:g} {r:g}: ratio {ratio}; U {bu}; M {bm}; tried {len(tu)}/{len(tm)} "
                f"({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
