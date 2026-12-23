"""S4h post hoc (after the decision): worst-case PVT designs restricted to the input-remap node.

Part B of S4h showed that a supply-node cell misses 1.10 r* once the PCM is even mildly nonlinear (V0_ref <= 2 V),
while the input remap does not depend on the nonlinearity. Part A (worst case over 9 PVT points) assumed a linear
PCM, and its U_wc at 0.1 LSB uses the supply node. This script repeats the worst-case selection of S4h with both
designs restricted to the input remap, i.e. the combination of both parts, from the stored space files. Not part of
the frozen plan.

    python experiments/S4h_posthoc_remap.py --run results/S4h_20261128_1154
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import S4h_pvt_pcm as h  # noqa: E402
from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    cfg, cfg4, e3b, p0cfg, gcfg = h.load_cfgs()
    out = make_run_dir(ROOT / "results", "S4h_posthoc_remap", False)
    log = make_logger(out / "run.log")
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = [h.pvt_tag(c, t) for c in cfg["pvt"]["corners"] for t in cfg["pvt"]["temps_c"]]
    num = ("d_v", "k", "w", "l", "area_um2", "energy_fJ", "e_cell", "e_w", "p_clip_top_c")

    def key(x):
        return (x["family"], x["node"], round(float(x["d_v"]), 6), round(float(x["k"]), 6), x["inv"],
                round(float(x["w"]), 6), round(float(x["l"]), 6))

    spaces = {}
    for tg in tags:
        rows = list(csv.DictReader(open(run / f"space_{tg}.csv", encoding="utf-8")))
        for x in rows:
            for q in num:
                x[q] = float(x[q])
        spaces[tg] = {key(x): x for x in rows}
    m = h.CellModelPVT(cfg4, e3b, p0cfg, log, h.lib_of(cfg, "tt"), 27)

    def energy2(x):
        if "energy2_fJ" not in x:
            x["energy2_fJ"] = x["energy_fJ"] + m.inv_energy(x["inv"], x["k"], (x["w"], x["l"]), x["d_v"], x["node"])
        return x["energy2_fJ"]

    def smallest(rows, ok, cap=math.inf):
        c = sorted([x for x in rows if ok(x)], key=lambda x: x["area_um2"])
        i = 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = [x for x in same if energy2(x) <= cap]
            if good:
                return min(good, key=lambda x: x["energy2_fJ"])
            i += len(same)
        return None

    agg = []
    for k_, x in spaces[h.TT].items():
        ys = [spaces[p].get(k_) for p in tags]
        if any(y is None for y in ys) or x["node"] != "dac_remap":
            continue
        z = dict(x)
        z["e_max"] = max(y["e_cell"] for y in ys)
        z["ew_max"] = max(y["e_w"] for y in ys)
        z["clip_max"] = max(y["p_clip_top_c"] for y in ys)
        agg.append(z)
    u_all = [x for x in agg if x["family"] == "U"]
    m_all = [x for x in agg if x["family"] == "M"]

    def brief(x):
        return None if x is None else {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"],
                                       "div": [x["w"], x["l"]], "area_um2": x["area_um2"],
                                       "energy2_tt_fJ": x.get("energy2_fJ"), "e_max": x["e_max"], "ew_max": x["ew_max"],
                                       "clip_max": x["clip_max"]}

    res = []
    for r in cfg["targets_lsb"]:
        u = smallest(u_all, lambda x: x["e_max"] <= 1.10 * guard["dac_remap"] * r and x["clip_max"] <= h.CLIP_MAX)
        cap = energy2(u) if u else math.inf
        mm = smallest(m_all, lambda x: x["e_max"] <= guard["dac_remap"] * r and x["clip_max"] <= h.CLIP_MAX, cap)
        mw = smallest(m_all, lambda x: x["ew_max"] <= guard["dac_remap"] * r and x["clip_max"] <= h.CLIP_MAX, cap)
        row = {"target_lsb": r, "U_wc_remap": brief(u), "M_wc_remap": brief(mm), "Mw_wc_remap": brief(mw),
               "ratio_M_U": (mm["area_um2"] / u["area_um2"]) if (u and mm) else None,
               "ratio_Mw_U": (mw["area_um2"] / u["area_um2"]) if (u and mw) else None,
               "energy_M_le_U": bool(u and mm and energy2(mm) <= energy2(u))}
        res.append(row)
        log(f"r* {r}: M/U {row['ratio_M_U']}, Mw/U {row['ratio_Mw_U']}; U {brief(u)}; M {brief(mm)}; Mw {brief(mw)}")
    write_json(out / "summary.json", h.s4.clean({"run": a.run, "rows": res,
                                                 "script_sha256": sha256_file(Path(__file__).resolve()),
                                                 "end_jst": now_jst().isoformat(timespec="seconds")}), indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
