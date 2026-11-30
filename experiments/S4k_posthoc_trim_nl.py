"""S4k post hoc (after the decisions; not part of the frozen plan): the K19 variants with a nonlinear PCM.

    python experiments/S4k_posthoc_trim_nl.py --run results/S4k_<stamp>

K19 removed the baseline's clipping constraint over the 25 S4j points; the trimmed baselines moved to the supply node,
which S4j found to fail for every nonlinear PCM of its grid. This repeats the keep / trim_U / trim_both selections with
the S4j nonlinear columns (e_cell|<grid>) at every point, for the three grid points with beta = 0 (V0_ref 2, 1, 0.6 V).
Writes results/S4k_posthoc_trim_nl_<stamp>/{selection.json, run.log}.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4j_pvt_extended as j  # noqa: E402
import S4k_signoff as k  # noqa: E402
from pcm_acam.io_utils import make_logger, make_run_dir, write_json  # noqa: E402

GRID = ("v2_b+0", "v1_b+0", "v0.6_b+0")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    cfg = k.load_cfg()
    out_dir = make_run_dir(ROOT / "results", "S4k_posthoc_trim_nl", False)
    log = make_logger(out_dir / "run.log")
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    jrun = ROOT / cfg["reuse"]["s4j_run"]
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = j.all_tags(jcfg)
    sp = {tg: j.read_space(jrun / f"space_{tg}.csv") for tg in tags}
    common = [k_ for k_ in sp[j.TT] if all(k_ in sp[tg] for tg in tags)]
    clip = {k_: max(sp[tg][k_]["p_clip_top_c"] for tg in tags) for k_ in common}
    models, energy = {}, {}

    def e_wc(k_):
        for tg in tags:
            if (k_, tg) not in energy:
                y = sp[tg][k_]
                if tg not in models:
                    models[tg] = j.model_at(jcfg, cfg4, e3b, p0cfg, log, tg)
                mm = models[tg]
                mm._ys.setdefault((y["inv"], y["k"]), {"vy_star_nom": y["v_sp_UINV"]})
                energy[(k_, tg)] = y["energy_fJ"] + mm.inv_energy(y["inv"], y["k"], (y["w"], y["l"]), y["d_v"], y["node"])
        return max(energy[(k_, tg)] for tg in tags)

    def smallest(keys, cap):
        c = sorted(keys, key=lambda k_: sp[j.TT][k_]["area_um2"])
        i = 0
        while i < len(c):
            a0 = sp[j.TT][c[i]]["area_um2"]
            same = [k_ for k_ in c[i:] if abs(sp[j.TT][k_]["area_um2"] - a0) <= 1e-12]
            good = [k_ for k_ in same if e_wc(k_) <= cap]
            if good:
                return min(good, key=e_wc)
            i += len(same)
        return None

    def brief(k_):
        if k_ is None:
            return None
        x = sp[j.TT][k_]
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": [x["w"], x["l"]],
                "area_um2": x["area_um2"], "energy2_wc_fJ": e_wc(k_), "clip_max": clip[k_]}

    out = []
    for lab in GRID:
        col = f"e_cell|{lab}"
        emax = {k_: max(sp[tg][k_][col] for tg in tags) for k_ in common}
        for r in (0.1, 0.2, 0.3):
            for vname, cu, cm in (("keep", True, True), ("trim_U", False, True), ("trim_both", False, False)):
                us = [k_ for k_ in common if k_[0] == "U" and emax[k_] <= 1.10 * guard[k_[1]] * r
                      and (not cu or clip[k_] <= k.CLIP_MAX)]
                u = smallest(us, math.inf)
                ms = [k_ for k_ in common if k_[0] == "M" and emax[k_] <= guard[k_[1]] * r
                      and (not cm or clip[k_] <= k.CLIP_MAX)]
                m = smallest(ms, e_wc(u) if u else math.inf)
                bu, bm = brief(u), brief(m)
                ratio = bm["area_um2"] / bu["area_um2"] if (bu and bm) else None
                out.append({"grid": lab, "target_lsb": r, "variant": vname, "U": bu, "M": bm, "area_ratio": ratio})
                log(f"{lab} {r:g} {vname}: ratio {ratio}; U {bu}; M {bm}")
    write_json(out_dir / "selection.json", k.s4.clean(out), indent=1)
    print(out_dir.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
