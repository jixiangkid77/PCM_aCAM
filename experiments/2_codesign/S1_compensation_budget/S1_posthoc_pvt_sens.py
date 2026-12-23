"""S1 post hoc (after the decisions; not part of the frozen plan): the 25-point selections with other replica counts.

    python experiments/S1_posthoc_pvt_sens.py --run results/S1_<stamp> --settings N256,N4096

The frozen pvt phase used the reference setting only (1024 replicas). Over the 25 points the equal-divider design at
0.2 LSB keeps only a small margin to its budget (worst point sf85), so the selection may depend on the replica count.
This repeats the S1 pvt procedure (same rules, same Evaluator, same point order) for the named sensitivity settings of
the config, at 0.2 and 0.3 LSB, linear PCM, E4 window. Writes results/S1_posthoc_pvt_sens_<stamp>/{selection.json, run.log}.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S1_budget as S  # noqa: E402
from pcm_acam.io_utils import make_logger, make_run_dir, write_json  # noqa: E402

j, h, s4, L = S.j, S.h, S.s4, S.L


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--settings", default="N256,N4096")
    a = ap.parse_args()
    cfg = S.load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / a.run
    out = make_run_dir(ROOT / "results", "S1_posthoc_pvt_sens", False)
    log = make_logger(out / "run.log")
    t0 = time.time()
    rep = json.loads((run / "replica.json").read_text())
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = j.all_tags(jcfg)
    order = [t for t in L.HARD_FIRST if t in tags] + [t for t in tags if t not in L.HARD_FIRST]
    ev = L.Evaluator(jcfg, cfg4, e3b, p0cfg, log, h.occupancy(gcfg))
    s = 0.0
    tt = {}
    for r in csv.DictReader(open(ROOT / cfg["reuse"]["s4l_run"] / "space_tt_s000.csv", encoding="utf-8")):
        key = (r["family"], r["node"], float(r["d_v"]), float(r["k"]), r["inv"], float(r["w"]), float(r["l"]))
        tt[key] = {q: (float(r[q]) if q not in ("family", "node", "inv") else r[q]) for q in r}
        ev.rows[(j.TT, s, key)] = tt[key]
    tcache = {}

    def add_at(tg, key, st):
        ck = (tg, key, st["name"])
        if ck not in tcache:
            mdl = ev.model(tg, s)
            bud = S.Budget(rep, mdl.a["1y"], mdl.g_lo, mdl.dg)
            tcache[ck] = bud.terms(mdl.lo_curves(key[5], key[6], key[3])[0], key[1], key[2], st)
        return tcache[ck]["add"]

    def ok_at(tg, key, lim, st):
        y = ev.row(tg, s, key)
        return (y is not None and float(y["e_cell"]) <= guard[key[1]] * S.budget_limit(lim, add_at(tg, key, st))
                and float(y["p_clip_top_c"]) <= S.CLIP_MAX)

    def e_wc(key):
        return max(ev.e2(tg, s, key) for tg in tags)

    def select(fam, lim, st, cap):
        cand = sorted([k_ for k_, y in tt.items() if k_[0] == fam and y["p_clip_top_c"] <= S.CLIP_MAX
                       and y["e_cell"] <= guard[k_[1]] * lim], key=lambda q: tt[q]["area_um2"])
        i = 0
        while i < len(cand):
            a0 = tt[cand[i]]["area_um2"]
            same = [q for q in cand[i:] if abs(tt[q]["area_um2"] - a0) <= 1e-12]
            good = [key for key in same if ok_at(j.TT, key, lim, st) and all(ok_at(tg, key, lim, st) for tg in order)
                    and e_wc(key) <= cap]
            if good:
                return min(good, key=e_wc)
            i += len(same)
        return None

    def brief(key, lim, st):
        if key is None:
            return None
        rel = [float(ev.row(tg, s, key)["e_cell"]) / (guard[key[1]] * S.budget_limit(lim, add_at(tg, key, st))) for tg in tags]
        return {"node": key[1], "d_v": key[2], "k": key[3], "inv": key[4], "div": [key[5], key[6]],
                "area_um2": tt[key]["area_um2"], "energy2_wc_fJ": e_wc(key), "e_cell_over_budget_max": max(rel),
                "worst_err": tags[int(np.argmax(rel))], "add_max": max(add_at(tg, key, st) for tg in tags)}

    sets = {x["name"]: x for x in cfg["sensitivity_tt"]}
    rows = []
    for name in a.settings.split(","):
        st = sets[name]
        for r in (0.2, 0.3):
            u = select("U", 1.10 * r, st, math.inf)
            m = select("M", r, st, e_wc(u) if u else math.inf)
            bu, bm = brief(u, 1.10 * r, st), brief(m, r, st)
            ratio = bm["area_um2"] / bu["area_um2"] if (bu and bm) else None
            e_ok = bool(bu and bm and bm["energy2_wc_fJ"] <= bu["energy2_wc_fJ"])
            rows.append({"setting": name, "target_lsb": r, "U": bu, "M": bm, "area_ratio": ratio, "energy_ok": e_ok})
            write_json(out / "selection.json", s4.clean({"rows": rows}), indent=1)
            log(f"{name} {r:g}: ratio {ratio}; U {bu}; M {bm} ({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
