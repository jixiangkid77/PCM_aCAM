"""S4g exploration (design model only, before the S4g plan is frozen; no instrument or system result is computed).

Two questions.
1. Recalibrated proxy (designer B'). S4f's proxy designer B* was calibrated once on P1, far from the design region.
   B' is the natural next step of such a designer: it simulates its own B*(r*) selection (the S4f system value is
   used, which is known), rescales the static proxy by one factor s(r*) so that the proxy reproduces that value at
   that cell, and selects again under the same rules (same space, clipping limit and energy cap as M*).
   s multiplies k_b4 for both nodes and both bound types; the residual is not rescaled. B' is reported for D <= 0.3 V.
2. D range. M* and U* with D in {0.15, 0.2, 0.3, 0.4, 0.5} V (supply headroom and bound feasibility checked by the
   S4 model), as the S4f exploration, kept for comparison with the same code path.

Rows of the space are written with the proxy components so that later steps can recompute any proxy selection.

    python experiments/S4g_explore_design.py
"""

from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path

import numpy as np

import S4e_cell_system as s4e  # noqa: E402  (import paths and scaled-inverter resolver)
from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

ROOT = s4e.ROOT
s4c, s4, p0 = s4e.s4c, s4e.s4, s4e.p0
NODES2, CLIP_MAX = s4e.NODES2, s4e.CLIP_MAX
D_SET = (0.15, 0.2, 0.3, 0.4, 0.5)
TARGETS = (0.05, 0.1, 0.2, 0.3)
S4F_RUN = "results/S4f_20261126_2308"


def main() -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, _ = s4e.load_cfgs()
    out = make_run_dir(ROOT / "results", "S4g_explore", False)
    log = make_logger(out / "run.log")
    t0 = time.time()
    m = s4c.CellModelS4c(cfg4, e3b, p0cfg, log)
    k_b4 = json.loads((ROOT / cfg["reuse"]["s4b_cells"]).read_text())["k_b4"]
    m.k_b4 = k_b4
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    cs = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_space"]
    geoms = [(w, l) for w in p0cfg["co_design_space_M"]["w_div_um"] for l in p0cfg["co_design_space_M"]["l_div_um"]]
    ks_u = [float(v) for v in json.loads((ROOT / cfg["reuse"]["s4b_run"] / "config_used.json").read_text())["designs"]["U"]
            .split("k in {")[1].split("}")[0].split(",")]

    def row(node, d, k, inv, geo, fam):
        ev = m.evaluate(node, d, k, inv, geo, geo)
        if ev is None:
            return None
        ev = dict(ev)
        ev["family"] = fam
        ev["p_clip_L6T"] = float(m.clip_levels("L6T", geo, inv, k, d)[-1])
        pc, _ = m.clip_upper_offset(geo, geo, inv, k, d)
        ev["p_clip_top_c"] = max(ev["p_clip_L6T"], float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
        ev["el"] = k_b4[node]["L6T"] * m.proxy("L6T", geo, inv, k, d, node)
        ev["eu"] = k_b4[node]["UINV"] * m.proxy("UINV", geo, inv, k, d, node)
        ev["res_p"] = ev["res_rms"] if node == "dac_remap" else 0.0
        return ev

    def proxy(ev, s=1.0):
        return max(s * ev["el"], math.sqrt((s * ev["eu"]) ** 2 + ev["res_p"] ** 2))

    def energy2(ev):
        if "energy2_fJ" not in ev:
            ev["energy2_fJ"] = ev["energy_fJ"] + m.inv_energy(ev["inv"], ev["k"], tuple(ev["upper"]), ev["d_v"], ev["node"])
        return ev["energy2_fJ"]

    U, M = [], []
    for d in D_SET:
        for k in ks_u:
            geo = p0.pd_size(k)
            for inv in cfg["inverters"]["set_u"]:
                for node in NODES2:
                    ev = row(node, d, k, inv, geo, "U")
                    if ev is not None:
                        U.append(ev)
        for node in NODES2:
            for k in cs["pulldown_area_factor"]:
                for inv in cfg["inverters"]["set_m"]:
                    for geo in geoms:
                        ev = row(node, d, float(k), inv, geo, "M")
                        if ev is not None:
                            M.append(ev)
        log(f"D {d}: U {len(U)}, M {len(M)} rows ({time.time() - t0:.0f} s)")

    def smallest(rows, ok, cap=math.inf):
        c = sorted([x for x in rows if ok(x)], key=lambda x: x["area_um2"])
        i = 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = [x for x in same if energy2(x) <= cap]
            if good:
                return min(good, key=lambda x: energy2(x))
            i += len(same)
        return None

    def brief(x, s=1.0):
        if x is None:
            return None
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": x["lower"],
                "area": round(x["area_um2"], 4), "e_law": round(x["e_cell"], 4), "e_proxy_P1": round(proxy(x), 4),
                "e_proxy_s": round(proxy(x, s), 4), "clip": round(x["p_clip_top_c"], 4),
                "E2": None if "energy2_fJ" not in x else round(x["energy2_fJ"], 1)}

    # system values of the S4f B* cells (the calibration points of B')
    attr = list(csv.DictReader(open(ROOT / S4F_RUN / "attribution.csv", encoding="utf-8")))
    bsys = {float(a["target_lsb"]): (a["cell"], float(a["system_lsb"])) for a in attr if a["role"] == "Bstar"}

    def solve_s(ev, target_val):
        lo, hi = 1e-3, 100.0
        if proxy(ev, hi) < target_val or proxy(ev, lo) > target_val:
            return math.nan
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if proxy(ev, mid) < target_val:
                lo = mid
            else:
                hi = mid
        return math.sqrt(lo * hi)

    res = {"bprime": [], "d_range": []}
    for dmax in (0.3, 0.4, 0.5):
        Ud = [x for x in U if x["d_v"] <= dmax + 1e-9]
        Md = [x for x in M if x["d_v"] <= dmax + 1e-9]
        for r in TARGETS:
            g = lambda x: guard[x["node"]] * r  # noqa: E731
            u = smallest(Ud, lambda x: x["e_cell"] <= 1.10 * g(x) and x["p_clip_top_c"] <= CLIP_MAX)
            cap = energy2(u) if u else math.inf
            mm = smallest(Md, lambda x: x["e_cell"] <= g(x) and x["p_clip_top_c"] <= CLIP_MAX, cap)
            bb = smallest(Md, lambda x: proxy(x) <= g(x) and x["p_clip_top_c"] <= CLIP_MAX, cap)
            rd = {"d_max": dmax, "target": r, "U": brief(u), "M": brief(mm), "B_P1": brief(bb),
                  "ratio_M_U": (mm["area_um2"] / u["area_um2"]) if (mm and u) else None}
            res["d_range"].append(rd)
            log(f"Dmax {dmax} r* {r}: ratio {rd['ratio_M_U']}; U {rd['U']}; M {rd['M']}; B {rd['B_P1']}")
            if dmax == 0.3:
                cid, sysv = bsys[r]
                if not (bb is not None and abs(bb["area_um2"] - next(float(a["area_um2"]) for a in attr
                                                                   if a["cell"] == cid)) <= 1e-6):
                    log(f"r* {r}: B* does not reproduce the S4f B* cell {cid}")
                    rb = {"target": r, "error": "B* not reproduced"}
                    res["bprime"].append(rb)
                    continue
                s = solve_s(bb, sysv)
                bp = smallest(Md, lambda x, s=s: proxy(x, s) <= g(x) and x["p_clip_top_c"] <= CLIP_MAX, cap)
                rb = {"target": r, "calibration_cell": cid, "calibration_system_lsb": sysv, "s": s,
                      "B_prime": brief(bp, s), "M": brief(mm, s), "B_P1": brief(bb, s),
                      "B_prime_same_as_M": bool(bp is not None and mm is not None and s4e.same_design(bp, mm)),
                      "B_prime_law_over_target": None if bp is None else bp["e_cell"] / g(bp),
                      "B_prime_area_over_M": None if (bp is None or mm is None) else bp["area_um2"] / mm["area_um2"]}
                res["bprime"].append(rb)
                log(f"B' r* {r}: s {s:.3f} (cell {cid}, system {sysv:.4f}); B' {rb['B_prime']}; law/target "
                    f"{rb['B_prime_law_over_target']}; area/M {rb['B_prime_area_over_M']}; same as M {rb['B_prime_same_as_M']}")
    # B' with one global factor (the geometric mean of the four calibration factors), reported only
    ss = [x["s"] for x in res["bprime"] if "s" in x]
    sg = float(np.exp(np.mean(np.log(ss)))) if ss else math.nan
    res["bprime_global"] = {"s": sg, "rows": []}
    Md = [x for x in M if x["d_v"] <= 0.3 + 1e-9]
    Ud = [x for x in U if x["d_v"] <= 0.3 + 1e-9]
    for r in TARGETS:
        g = lambda x: guard[x["node"]] * r  # noqa: E731
        u = smallest(Ud, lambda x: x["e_cell"] <= 1.10 * g(x) and x["p_clip_top_c"] <= CLIP_MAX)
        cap = energy2(u) if u else math.inf
        bp = smallest(Md, lambda x: proxy(x, sg) <= g(x) and x["p_clip_top_c"] <= CLIP_MAX, cap)
        res["bprime_global"]["rows"].append({"target": r, "B_prime": brief(bp, sg),
                                             "law_over_target": None if bp is None else bp["e_cell"] / g(bp)})
        log(f"B' global s {sg:.3f} r* {r}: {brief(bp, sg)}")

    keep = ("family", "node", "d_v", "k", "inv", "area_um2", "e_cell", "el", "eu", "res_p", "p_clip_top_c", "energy_fJ",
            "energy2_fJ")
    with open(out / "space_rows.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(list(keep) + ["w", "l"])
        for x in U + M:
            w.writerow([x.get(q, "") for q in keep] + list(x["lower"]))
    write_json(out / "summary.json", s4.clean({**res, "script_sha256": sha256_file(Path(__file__).resolve()),
                                               "end_jst": now_jst().isoformat(timespec="seconds"),
                                               "elapsed_s": round(time.time() - t0, 1)}), indent=1)
    log(f"done ({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
