"""S4j post hoc analyses (after the decisions; not part of the frozen plan). Nothing in the S4j run folder is changed.

    python experiments/S4j_posthoc.py --run results/S4j_<stamp>

P1  Joint selection (J4 rules) with the energy at tt, 27 C (the S4h rule) instead of the maximum over the points.
P2  The eight skew x temperature x VDD combinations that S4j did not simulate (sf, fs x -40, 85 C x 1.62, 1.98 V).
    Every row that could be selected in the main J3 or the J4 selections (rows feasible at the 25 points with an area
    not larger than the selected design of its family) is evaluated at the eight points, and the selections are
    redone over the 33 points. If a selected design fails at a new point and no smaller candidate survives, the
    33-point design is not in the candidate set and is reported as such.
Writes results/S4j_posthoc_<stamp>/{p1_joint_energy_tt.json, p2_rows.csv, p2_selection.json, run.log}.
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
from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, write_json  # noqa: E402

h, s4 = j.h, j.s4
NEW_TAGS = [f"{c}{t}_v{v}" for c in ("sf", "fs") for t in ("m40", "85") for v in (162, 198)]
TARGETS = (0.1, 0.2, 0.3)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    cfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / a.run
    out_dir = make_run_dir(ROOT / "results", "S4j_posthoc", False)
    log = make_logger(out_dir / "run.log")
    log(f"source run {a.run}; new points {NEW_TAGS}")
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    occ = h.occupancy(gcfg)
    tags = j.all_tags(cfg)
    sp = {tg: j.read_space(run / f"space_{tg}.csv") for tg in tags}
    grid = j.nl_grid(cfg)
    labs = [h.nl_label(*g) for g in grid]
    dec = json.loads((run / "decision.json").read_text())
    joint = json.loads((run / "joint_selection.json").read_text())
    models = {}

    def model(tg):
        if tg not in models:
            models[tg] = j.model_at(cfg, cfg4, e3b, p0cfg, log, tg)
        return models[tg]

    energy = {}

    def e_at(k_, tg):
        if (k_, tg) not in energy:
            y = sp[tg][k_]
            m = model(tg)
            m._ys.setdefault((y["inv"], y["k"]), {"vy_star_nom": y["v_sp_UINV"]})
            energy[(k_, tg)] = y["energy_fJ"] + m.inv_energy(y["inv"], y["k"], (y["w"], y["l"]), y["d_v"], y["node"])
        return energy[(k_, tg)]

    def agg(k_, ecol, wcol, pts):
        ys = [sp[tg][k_] for tg in pts]
        return {"e_max": max(y[ecol] for y in ys), "ew_max": max(y[wcol] for y in ys),
                "clip_max": max(y["p_clip_top_c"] for y in ys),
                "worst_pvt": pts[int(np.argmax([y[ecol] for y in ys]))]}

    def ok(fam_rule, k_, z, r):
        node = k_[1]
        if fam_rule == "U":
            return z["e_max"] <= 1.10 * guard[node] * r and z["clip_max"] <= j.CLIP_MAX
        col = "e_max" if fam_rule == "M" else "ew_max"
        return z[col] <= guard[node] * r and z["clip_max"] <= j.CLIP_MAX

    def smallest(keys, cap, efun):
        c = sorted(keys, key=lambda k_: sp[j.TT][k_]["area_um2"])
        i = 0
        while i < len(c):
            a0 = sp[j.TT][c[i]]["area_um2"]
            same = [k_ for k_ in c[i:] if abs(sp[j.TT][k_]["area_um2"] - a0) <= 1e-12]
            good = [k_ for k_ in same if efun(k_) <= cap]
            if good:
                return min(good, key=efun)
            i += len(same)
        return None

    def brief(k_, efun):
        if k_ is None:
            return None
        x = sp[j.TT][k_]
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": [x["w"], x["l"]],
                "area_um2": x["area_um2"], "energy_fJ": efun(k_)}

    common = [k_ for k_ in sp[j.TT] if all(k_ in sp[tg] for tg in tags)]
    scen = [("main", "e_cell", "e_w")] + [(lab, f"e_cell|{lab}", f"e_w|{lab}") for lab in labs]

    # ---------------------------------------------------------------- P1: J4 with the energy at tt
    t0 = time.time()
    e_tt = lambda k_: e_at(k_, j.TT)  # noqa: E731
    p1 = []
    for lab, ecol, wcol in scen[1:]:
        z = {k_: agg(k_, ecol, wcol, tags) for k_ in common}
        for r in TARGETS:
            us = [k_ for k_ in common if k_[0] == "U" and ok("U", k_, z[k_], r)]
            ms = [k_ for k_ in common if k_[0] == "M" and ok("M", k_, z[k_], r)]
            u = smallest(us, math.inf, e_tt)
            m = smallest(ms, e_tt(u) if u else math.inf, e_tt)
            ratio = sp[j.TT][m]["area_um2"] / sp[j.TT][u]["area_um2"] if (u and m) else None
            p1.append({"grid": lab, "target_lsb": r, "U": brief(u, e_tt), "M": brief(m, e_tt), "area_ratio": ratio,
                       "pass": bool(ratio is not None and ratio <= 0.80)})
            log(f"P1 {lab} {r:g}: ratio {ratio}")
    write_json(out_dir / "p1_joint_energy_tt.json", s4.clean(p1), indent=1)
    log(f"P1 done ({time.time() - t0:.0f} s)")

    # ---------------------------------------------------------------- P2: candidates at the eight new points
    sel = {("main", r): next(q for q in dec["J3"] if q["variant"] == "main" and q["target_lsb"] == r) for r in TARGETS}
    for q in joint:
        if q["target_lsb"] in TARGETS:
            sel[(q["grid"], q["target_lsb"])] = q

    def key_from(fam, b):
        return (fam, b["node"], round(float(b["d_v"]), 6), round(float(b["k"]), 6), b["inv"],
                round(float(b["div"][0]), 6), round(float(b["div"][1]), 6))

    cand = set()
    zs = {}
    for lab, ecol, wcol in scen:
        zs[lab] = {k_: agg(k_, ecol, wcol, tags) for k_ in common}
        for r in TARGETS:
            q = sel[(lab, r)]
            for role, fam in (("U", "U"), ("M", "M"), ("Mw", "M")):
                if q[role] is None:
                    continue
                amax = q[role]["area_um2"] + 1e-12
                cand |= {k_ for k_ in common if k_[0] == fam and sp[j.TT][k_]["area_um2"] <= amax
                         and ok(role, k_, zs[lab][k_], r)}
                cand.add(key_from(fam, q[role]))
    cand = sorted(cand)
    log(f"P2: {len(cand)} candidate rows")
    nl_obj = {}
    rows = []
    for tg in NEW_TAGS:
        t1 = time.time()
        m = model(tg)
        nl_obj[tg] = h.Nonlinear(m, grid)
        sp[tg] = {}
        for k_ in cand:
            fam, node, d, kk, inv, w, l = k_
            geo = (w, l)
            ev = m.evaluate(node, d, kk, inv, geo, geo)
            if ev is None:
                sp[tg][k_] = None
                rows.append({"pvt": tg, "key": "|".join(map(str, k_)), "feasible": False})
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
                    lo_n = np.sqrt(np.maximum(lo_p ** 2 + nl_obj[tg].lower(geo, kk, d)[g], 0.0))
                    up_n = np.sqrt(np.maximum(up_p ** 2 + nl_obj[tg].upper(geo, inv, kk, d)[g], 0.0))
                    ec, ew = h.errs(lo_n, up_n, occ)
                else:
                    ec, ew = ev["e_cell"], e_w
                y[f"e_cell|{h.nl_label(*g)}"] = ec
                y[f"e_w|{h.nl_label(*g)}"] = ew
            sp[tg][k_] = y
            rows.append({"pvt": tg, "key": "|".join(map(str, k_)), "feasible": True, "e_cell": y["e_cell"],
                         "e_w": y["e_w"], "clip": clip, "energy2_fJ": e_at(k_, tg)})
        log(f"P2 {tg}: {len(cand)} rows ({time.time() - t1:.0f} s)")
    s4.write_csv(out_dir / "p2_rows.csv", rows)

    all_pts = tags + NEW_TAGS
    e33 = lambda k_: max(e_at(k_, tg) for tg in all_pts)  # noqa: E731
    e25 = lambda k_: max(e_at(k_, tg) for tg in tags)  # noqa: E731
    out = []
    for lab, ecol, wcol in scen:
        for r in TARGETS:
            q = sel[(lab, r)]
            live = [k_ for k_ in cand if all(sp[tg][k_] is not None for tg in NEW_TAGS)]
            z = {k_: agg(k_, ecol, wcol, all_pts) for k_ in live}
            res = {"selection": lab, "target_lsb": r, "ratio_25": q["area_ratio"]}
            us = [k_ for k_ in live if k_[0] == "U" and ok("U", k_, z[k_], r)]
            u = smallest(us, math.inf, e33)
            sel_u = key_from("U", q["U"]) if q["U"] else None
            res["U_still_ok"] = bool(sel_u in z and ok("U", sel_u, z[sel_u], r)) if sel_u else None
            res["U_33"] = brief(u, e33)
            res["U_33_worst_pvt"] = z[u]["worst_pvt"] if u else None
            cap = e33(u) if u else math.inf
            for role in ("M", "Mw"):
                ms = [k_ for k_ in live if k_[0] == "M" and ok(role, k_, z[k_], r)]
                m = smallest(ms, cap, e33)
                sel_m = key_from("M", q[role]) if q[role] else None
                res[f"{role}_still_ok"] = bool(sel_m in z and ok(role, sel_m, z[sel_m], r)) if sel_m else None
                res[f"{role}_33"] = brief(m, e33)
                res[f"{role}_33_worst_pvt"] = z[m]["worst_pvt"] if m else None
            if q["U"]:
                res["U_energy_25_fJ"] = e25(sel_u)
            if q["M"]:
                res["M_energy_25_fJ"] = e25(key_from("M", q["M"]))
            res["ratio_33"] = (res["M_33"]["area_um2"] / res["U_33"]["area_um2"]) if (res["M_33"] and res["U_33"]) else None
            res["complete"] = bool(res["U_33"] is not None and (q["M"] is None or res["M_33"] is not None))
            out.append(res)
            log(f"P2 {lab} {r:g}: U still ok {res['U_still_ok']}, M still ok {res['M_still_ok']}; "
                f"ratio 25 {q['area_ratio']} -> 33 {res['ratio_33']}; complete {res['complete']}")
    write_json(out_dir / "p2_selection.json", s4.clean(out), indent=1)
    log(f"done ({time.time() - t0:.0f} s); inverter runs {sum(m.n_inv_runs for m in models.values())}")
    print(out_dir.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
