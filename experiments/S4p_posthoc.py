"""S4p, after the run: reported items of the protocol that the decide phase did not compute, and the checks of the
reviews.

Written after the S4p main run (not part of the freeze). It reads the stored files of an S4p run and of the S4n run it
reuses (records and device pools) and writes posthoc.json into the S4p run folder; no stored result or decision is
changed.

  - the isothermal design model against the system at the points built by S4p (programming and read on the same pool);
  - top-level clipping when programming at 27 C: pool, design model, and the isothermal worst clipping point
    (design model, and the S4n pool where S4n evaluated it);
  - aging sensitivity per level (largest level), the shift that reaches the limit in quadrature with the isothermal
    error at 27 C, and the sensitivity on the read pools against the 27 C pools;
  - P1 counted with the corners named per cell-node (tt and the cell-node's own worst-error corner), and the tracked
    error without the per-level mean errors (the part a perfect nominal tracking of both branches would remove);
  - the two references at read kept at 27 C one at a time (V_SL only, map only) and together, with and without the
    15 LSB cut of the cell statistics.

    python experiments/S4p_posthoc.py results/S4p_20261202_1738
"""

from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4n_system_pvt as N  # noqa: E402
import S4p_nonisothermal as P  # noqa: E402

TYPES = ("L6T", "UINV")
TEMPS_READ = ("m40", "85")


def rms(x) -> float:
    x = np.asarray(x, float)
    return float(np.sqrt(np.mean(x * x)))


def within(model: float, sim: float, tol: dict) -> bool:
    return bool(abs(model - sim) <= max(tol["rel"] * sim, tol["abs_lsb"]))


def levels_refs(inst_p, inst_r, cfg_c: dict, node: str, n: int, a: float, keep: str) -> dict:
    """Programming on inst_p, read on inst_r; the references at read are those of the read pool except the ones named
    by keep ('vsl', 'map' or 'both'), which stay at their values of the programming pool (S4p cell_levels_2 with
    'untracked' is keep='both')."""
    cm_p = N.E4.CellModel(inst_p, cfg_c, N.DESIGN, "6T2M")
    cm_r = N.E4.CellModel(inst_r, cfg_c, N.DESIGN, "6T2M")
    if keep in ("vsl", "both"):
        cm_r.v_sp_nom = dict(cm_p.v_sp_nom)
    if keep in ("map", "both"):
        cm_r.map_curve = cm_p.map_curve
    idx = np.arange(1, n + 1)
    out = {}
    for kd, t in enumerate(TYPES):
        e = np.empty((16, n))
        cl = np.empty((16, n), dtype=bool)
        kind = np.full(n, kd)
        for lev in range(16):
            theta = np.full(n, lev / 15.0)
            g_t, c_ = cm_p.targets(theta, kind, idx)
            e[lev] = N.LSB * (cm_r.theta_eff(a * g_t, kind, idx, node, a) - theta)
            cl[lev] = c_
        out[t] = (e, cl)
    return out


def e_sys_of(lv: dict, top: int, cut: bool) -> tuple:
    """Maximum over the types of the rms over the encoded levels; unclipped instances, with or without the 15 LSB cut
    of the cell statistics. Returns (e_sys, number of instance-levels beyond 15 LSB)."""
    enc, ext = [], 0
    for t in TYPES:
        e, cl = lv[t]
        big = ~cl & (np.abs(e) > N.LSB)
        ok = ~cl & ~big if cut else ~cl
        r = np.sqrt(np.where(ok, e * e, 0.0).sum(axis=1)[:top + 1] / ok.sum(axis=1)[:top + 1])
        enc.append(rms(r))
        ext += int(big[:top + 1].sum())
    return max(enc), ext


def pool_record(run: Path, plan: dict, name: str) -> dict:
    """Stored build record of a pool: the S4p record for built pools, the S4n record for reused ones."""
    v = plan["instruments"][name]
    if v["source"] == "built":
        return json.loads((run / "instruments" / f"{name}.json").read_text())
    return json.loads((ROOT / v["path"]).with_suffix(".json").read_text())


def main() -> int:
    run = ROOT / sys.argv[1]
    plan = json.loads((run / "plan.json").read_text())
    dec = json.loads((run / "decision.json").read_text())
    s4n_run = ROOT / plan["s4n_run"]
    tol = json.loads((s4n_run / "config_used.json").read_text())["tolerance"]
    n_inst = plan["n_instances"]
    cns, hws = plan["cell_nodes"], plan["hardware"]
    sysdir = run / "system"

    def sysfile(nm: str, corner: str, t: str) -> dict:
        return json.loads((sysdir / f"{nm}@{corner}27-{corner}{t}.json").read_text())

    hw_of = {nm: hn for hn, e in hws.items() for nm in e["cell_nodes"]}
    out = {"run": sys.argv[1], "tolerance": tol}

    # 1. isothermal model against the system at the points built here (rms over the encoded levels per branch)
    rows = []
    for name, v in plan["instruments"].items():
        if v["source"] != "built":
            continue
        b = pool_record(run, plan, name)
        tg = v["tag"]
        corner, t = tg[:2], tg[2:]
        for nm, mv in b["model"].items():
            if not mv.get("feasible", True):
                continue
            p = sysdir / f"{nm}@{corner}27-{tg}.json"
            if not p.exists():
                continue
            r = json.loads(p.read_text())
            top = r["top"]
            for ty in TYPES:
                ml = np.asarray(mv["per_level"][ty], float)[:top + 1]
                sl = np.asarray(r["iso_read"]["levels"][ty]["rms"], float)[:top + 1]
                mod, sim = rms(ml), r["iso_read"]["enc"][ty]
                dev = np.abs(ml / sl - 1)
                i_max = int(np.nanargmax(dev))
                rows.append({"cell_node": nm, "point": tg, "type": ty, "model_lsb": mod, "system_lsb": sim,
                             "model_over_system": mod / sim,
                             "share_of_tolerance": abs(mod - sim) / max(tol["rel"] * sim, tol["abs_lsb"]),
                             "max_level_rel": float(dev[i_max]), "max_level": i_max,
                             "max_level_rel_below_top2": float(np.nanmax(dev[:top - 1])),
                             "pass": within(mod, sim, tol)})
    ratios = [x["model_over_system"] for x in rows]
    worst = max(rows, key=lambda x: x["max_level_rel"])
    out["model_at_new_points"] = {
        "rows": rows, "n": len(rows), "n_pass": sum(x["pass"] for x in rows),
        "n_cell_node_points": len({(x["cell_node"], x["point"]) for x in rows}),
        "model_over_system_range": [min(ratios), max(ratios)],
        "largest_share_of_tolerance": max(x["share_of_tolerance"] for x in rows),
        "largest_level_deviation": {k: worst[k] for k in ("cell_node", "point", "type", "max_level", "max_level_rel")},
        "largest_level_deviation_below_top2": max(x["max_level_rel_below_top2"] for x in rows),
        "mean_model_over_system_by_family_type": {
            f"{fam}|{ty}": float(np.mean([x["model_over_system"] for x in rows
                                          if cns[x["cell_node"]]["family"] == fam and x["type"] == ty]))
            for fam in ("U", "M") for ty in TYPES}}

    # 2. top-level clipping when programming at 27 C
    clip = []
    for nm, cn in cns.items():
        hn = hw_of[nm]
        for corner in hws[hn]["corners"]:
            r = sysfile(nm, corner, "27")
            top = r["top"]
            pool = {ty: r["tracked"]["levels"][ty]["n_clipped"][top] / n_inst for ty in TYPES}
            rec = pool_record(run, plan, f"{hn}@{corner}27")
            mv = rec["model"][nm]
            model = {ty: float(mv["clip_level"][ty][top]) for ty in TYPES}
            wc = cn["worst_clip"]
            p_ = s4n_run / "system" / f"{nm}@{wc['point']}.json"
            s4n_pool = None
            if p_.exists():
                lv = json.loads(p_.read_text())["cell"]["levels"]
                s4n_pool = {ty: lv[ty]["n_clipped"][top] / n_inst for ty in TYPES}
            clip.append({"cell_node": nm, "corner": corner, "pool_27": pool, "pool_27_max": max(pool.values()),
                         "model_27": model, "model_27_max": max(model.values()),
                         "worst_point": wc["point"], "worst_point_model": wc["c_top"],
                         "worst_point_s4n_pool": s4n_pool,
                         "worst_point_s4n_pool_max": max(s4n_pool.values()) if s4n_pool else None})
    out["clipping_at_programming"] = {
        "rows": clip,
        "pool_27_max_range": [min(x["pool_27_max"] for x in clip), max(x["pool_27_max"] for x in clip)],
        "model_27_max_range": [min(x["model_27_max"] for x in clip), max(x["model_27_max"] for x in clip)],
        "worst_point_model_range": [min(x["worst_point_model"] for x in clip), max(x["worst_point_model"] for x in clip)],
        "worst_point_s4n_pool_max_range": [min(x["worst_point_s4n_pool_max"] for x in clip if x["worst_point_s4n_pool"]),
                                           max(x["worst_point_s4n_pool_max"] for x in clip if x["worst_point_s4n_pool"])]}

    # 3. aging: largest per-level sensitivity and the shift that reaches the limit (quadrature with the 27 C error)
    by_key = {(x["cell_node"], x["corner"], x["t_read"]): x for x in dec["rows"]}
    aging = []
    for nm, cn in cns.items():
        for corner in hws[hw_of[nm]]["corners"]:
            r = sysfile(nm, corner, "27")
            top = r["top"]
            dv = np.asarray(r["aging"]["divider_lsb_per_mV"], float)[:top + 1]
            sp = np.asarray(r["aging"]["switching_point_lsb_per_mV"], float)[:top + 1]
            row = by_key[(nm, corner, "27")]
            lim, e27 = row["limit"], row["e_iso_prog_over_limit"] * row["limit"]
            room = math.sqrt(max(lim * lim - e27 * e27, 0.0))
            aging.append({"cell_node": nm, "corner": corner,
                          "divider_rms_enc": row["aging_divider_lsb_per_mV"],
                          "switching_point_rms_enc": row["aging_switching_point_lsb_per_mV"],
                          "divider_level_max": float(np.max(dv)), "divider_level_argmax": int(np.argmax(dv)),
                          "switching_point_level_max": float(np.max(sp)),
                          "switching_point_level_argmax": int(np.argmax(sp)),
                          "e27_over_limit": row["e_iso_prog_over_limit"],
                          "divider_mV_to_limit": room / row["aging_divider_lsb_per_mV"],
                          "switching_point_mV_to_limit": room / row["aging_switching_point_lsb_per_mV"],
                          "divider_mV_to_0p2_lsb_alone": 0.2 / row["aging_divider_lsb_per_mV"]})
    out["aging"] = {"rows": aging,
                    "divider_level_max": max(x["divider_level_max"] for x in aging),
                    "switching_point_level_max": max(x["switching_point_level_max"] for x in aging),
                    "divider_mV_to_limit_range": [min(x["divider_mV_to_limit"] for x in aging),
                                                  max(x["divider_mV_to_limit"] for x in aging)],
                    "divider_mV_to_0p2_lsb_alone_range": [min(x["divider_mV_to_0p2_lsb_alone"] for x in aging),
                                                          max(x["divider_mV_to_0p2_lsb_alone"] for x in aging)]}

    # 4. P1 with the corners named per cell-node, and the tracked error without the per-level mean errors
    p1 = []
    for x in dec["rows"]:
        if x["t_read"] == "27":
            continue
        nm, corner = x["cell_node"], x["corner"]
        own = corner == "tt" or corner == cns[nm]["worst_error"]["point"][:2]
        r = sysfile(nm, corner, x["t_read"])
        top = r["top"]
        enc0 = []
        for ty in TYPES:
            lv = r["tracked"]["levels"][ty]
            rr = np.asarray(lv["rms"], float)[:top + 1]
            mm = np.asarray(lv["mean"], float)[:top + 1]
            enc0.append(rms(np.sqrt(np.maximum(rr * rr - mm * mm, 0.0))))
            if ty == "UINV":
                mean_uinv = rms(mm)
        p1.append({"cell_node": nm, "corner": corner, "t_read": x["t_read"], "own_corner": own,
                   "e_tracked_over_limit": x["e_tracked_over_limit"],
                   "e_tracked_without_level_means_over_limit": max(enc0) / x["limit"],
                   "rms_of_uinv_level_means_lsb": mean_uinv})
    fails = [x for x in p1 if x["e_tracked_over_limit"] > 1]
    own = [x for x in p1 if x["own_corner"]]
    out["p1_counts"] = {
        "rows": p1, "exceed_as_run": [len(fails), len(p1)],
        "exceed_own_corners": [sum(x["e_tracked_over_limit"] > 1 for x in own), len(own)],
        "exceed_without_level_means": sum(x["e_tracked_without_level_means_over_limit"] > 1 for x in fails),
        "lowest_failing_without_level_means": min(x["e_tracked_without_level_means_over_limit"] for x in fails),
        "rms_of_uinv_level_means_range": [min(x["rms_of_uinv_level_means_lsb"] for x in p1),
                                          max(x["rms_of_uinv_level_means_lsb"] for x in p1)]}

    # 5. and 6. model runs on the stored pools: references kept at 27 C one at a time, aging on the read pools
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg = N.load_all()
    a1y = N.E4.a_uniform(float(cfg4["times_inference_s"]["1y"]), cfg4["pcm_model"]["t0"])
    split, aging_t = [], []
    for nm, cn in cns.items():
        hn = hw_of[nm]
        cfg_c = N.cell_cfg_of(cfg4, e3b, tuple(cn["key"]), n_inst)
        top = N.TOP[cn["enc"]]
        lim = cn["limit_min"]
        for corner in hws[hn]["corners"]:
            ip = N.load_pools(ROOT / plan["instruments"][f"{hn}@{corner}27"]["path"])
            s27 = P.aging_sensitivity(ip, cfg_c, cn["node"], a1y, top)
            for t in TEMPS_READ:
                ir = N.load_pools(ROOT / plan["instruments"][f"{hn}@{corner}{t}"]["path"])
                row = {"cell_node": nm, "corner": corner, "t_read": t}
                for keep in ("vsl", "map", "both"):
                    lv = levels_refs(ip, ir, cfg_c, cn["node"], n_inst, a1y, keep)
                    e_cut, ext = e_sys_of(lv, top, True)
                    e_all, _ = e_sys_of(lv, top, False)
                    row[keep] = {"over_limit_cut": e_cut / lim, "over_limit_no_cut": e_all / lim, "n_beyond_15": ext}
                row["both_equals_stored"] = abs(row["both"]["over_limit_cut"]
                                                - by_key[(nm, corner, t)]["e_untracked_over_limit"]) < 1e-12
                split.append(row)
                st = P.aging_sensitivity(ir, cfg_c, cn["node"], a1y, top)
                aging_t.append({"cell_node": nm, "corner": corner, "t_read": t,
                                "divider_ratio": st["divider_rms_enc"] / s27["divider_rms_enc"],
                                "switching_point_ratio": st["switching_point_rms_enc"] / s27["switching_point_rms_enc"]})
    out["references_kept_at_27C"] = {
        "rows": split,
        **{f"{k}_over_limit_no_cut_range": [min(x[k]["over_limit_no_cut"] for x in split),
                                            max(x[k]["over_limit_no_cut"] for x in split)] for k in ("vsl", "map", "both")},
        "map_most_beyond_15": max(x["map"]["n_beyond_15"] for x in split),
        "combined_below_vsl_only": sorted({x["cell_node"] for x in split
                                           if x["both"]["over_limit_no_cut"] < x["vsl"]["over_limit_no_cut"]}),
        "both_equals_stored_untracked": all(x["both_equals_stored"] for x in split)}
    out["aging_on_read_pools"] = {
        "rows": aging_t,
        **{f"divider_ratio_{t}": [min(x["divider_ratio"] for x in aging_t if x["t_read"] == t),
                                  max(x["divider_ratio"] for x in aging_t if x["t_read"] == t)] for t in TEMPS_READ},
        "switching_point_ratio": [min(x["switching_point_ratio"] for x in aging_t),
                                  max(x["switching_point_ratio"] for x in aging_t)]}

    (run / "posthoc.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    m, c, a = out["model_at_new_points"], out["clipping_at_programming"], out["aging"]
    print(f"model at new points: {m['n_pass']}/{m['n']} ({m['n_cell_node_points']} cell-node-points), model/system "
          f"{m['model_over_system_range'][0]:.4f}-{m['model_over_system_range'][1]:.4f}, largest share of tolerance "
          f"{m['largest_share_of_tolerance']:.3f}, largest level deviation {m['largest_level_deviation']}, below the "
          f"top two levels {m['largest_level_deviation_below_top2']:.3f}")
    print("  mean model/system by family and type:",
          {k: round(v, 4) for k, v in m["mean_model_over_system_by_family_type"].items()})
    print(f"clipping at 27 C programming (larger branch): pool {c['pool_27_max_range'][0]:.4f}-"
          f"{c['pool_27_max_range'][1]:.4f}, model {c['model_27_max_range'][0]:.4f}-{c['model_27_max_range'][1]:.4f}; "
          f"worst clipping point: model {c['worst_point_model_range'][0]:.4f}-{c['worst_point_model_range'][1]:.4f}, "
          f"S4n pool {c['worst_point_s4n_pool_max_range'][0]:.4f}-{c['worst_point_s4n_pool_max_range'][1]:.4f}")
    for x in clip:
        print(f"  {x['cell_node'][:48]:48s} {x['corner']}27 pool {x['pool_27_max']:.4f} model {x['model_27_max']:.4f} | "
              f"{x['worst_point']} model {x['worst_point_model']:.4f} S4n pool "
              f"{x['worst_point_s4n_pool_max'] if x['worst_point_s4n_pool_max'] is None else round(x['worst_point_s4n_pool_max'], 4)}")
    print(f"aging: per-level max divider {a['divider_level_max']:.3f}, switching point {a['switching_point_level_max']:.3f} "
          f"LSB/mV; divider shift to the limit (quadrature with the 27 C error) {a['divider_mV_to_limit_range'][0]:.2f}-"
          f"{a['divider_mV_to_limit_range'][1]:.2f} mV; to 0.2 LSB alone {a['divider_mV_to_0p2_lsb_alone_range'][0]:.2f}-"
          f"{a['divider_mV_to_0p2_lsb_alone_range'][1]:.2f} mV")
    for x in aging:
        print(f"  {x['cell_node'][:48]:48s} {x['corner']}: e27/limit {x['e27_over_limit']:.3f} divider "
              f"{x['divider_mV_to_limit']:.2f} mV, switching point {x['switching_point_mV_to_limit']:.2f} mV")
    q = out["p1_counts"]
    print(f"P1: {q['exceed_as_run'][0]} of {q['exceed_as_run'][1]} as run; {q['exceed_own_corners'][0]} of "
          f"{q['exceed_own_corners'][1]} with the corners named per cell-node; without the per-level mean errors "
          f"{q['exceed_without_level_means']} of {q['exceed_as_run'][0]} failing rows still exceed (lowest "
          f"{q['lowest_failing_without_level_means']:.3f}); rms of the UINV level means "
          f"{q['rms_of_uinv_level_means_range'][0]:.4f}-{q['rms_of_uinv_level_means_range'][1]:.4f} LSB")
    s_ = out["references_kept_at_27C"]
    print(f"references kept at 27 C (times the limit, no 15 LSB cut): V_SL only {s_['vsl_over_limit_no_cut_range'][0]:.2f}-"
          f"{s_['vsl_over_limit_no_cut_range'][1]:.2f}, map only {s_['map_over_limit_no_cut_range'][0]:.2f}-"
          f"{s_['map_over_limit_no_cut_range'][1]:.2f} (most instance-levels beyond 15 LSB {s_['map_most_beyond_15']}), "
          f"both {s_['both_over_limit_no_cut_range'][0]:.2f}-{s_['both_over_limit_no_cut_range'][1]:.2f}; both equals the "
          f"stored untracked value: {s_['both_equals_stored_untracked']}; combined below V_SL only: "
          f"{s_['combined_below_vsl_only']}")
    g_ = out["aging_on_read_pools"]
    print(f"aging on the read pools / 27 C: divider {g_['divider_ratio_m40'][0]:.3f}-{g_['divider_ratio_m40'][1]:.3f} "
          f"at -40 C, {g_['divider_ratio_85'][0]:.3f}-{g_['divider_ratio_85'][1]:.3f} at 85 C; switching point "
          f"{g_['switching_point_ratio'][0]:.4f}-{g_['switching_point_ratio'][1]:.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
