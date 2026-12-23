"""S4i: occupancy-weighted sign-off per workload and across workloads.

Phases:
    python experiments/S4i_workload.py design
    python experiments/S4i_workload.py instrument --run results/S4i_<stamp> [--smoke]
    python experiments/S4i_workload.py system --run results/S4i_<stamp> [--smoke]
    python experiments/S4i_workload.py decide --run results/S4i_<stamp>

The design phase rebuilds the S4g space (D <= 0.3 V, tt, 27 C) with the per-level law arrays, selects M* (uniform),
Mw with each dataset's own occupancy and Mw with the pooled occupancy of the other four datasets, and describes the
cells not simulated in S4b-S4g. The instrument and system phases are those of experiments/S4g_cell_system.py, run
unchanged on those cells. The decide phase computes per-dataset system errors from the per-unit accumulators.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4g_cell_system as s4g  # noqa: E402  (instrument and system phases, unchanged)
import S4h_pvt_pcm as h  # noqa: E402  (cost model with explicit library and temperature)
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

s4, s4b, s4c, E5 = h.s4, h.s4b, h.s4c, h.s4e.E5
LSB, THETA, NODES2, TYPES2, CLIP_MAX = h.LSB, h.THETA, h.NODES2, h.TYPES2, h.CLIP_MAX
CFG_PATH = ROOT / "experiments" / "S4i_config.json"
ABBR = {"iris": "ir", "wine": "wi", "breast_cancer": "bc", "digits": "di", "synthetic": "sy"}
OLD_RUNS = ("s4b_run", "s4c_run", "s4d_run", "s4e_run", "s4f_run", "s4g_run")


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), ROOT / "experiments" / "S4i_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k != "note" and not k.endswith("_run")]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "row_model",
                                                       "acam", "pcm_model", "trees")]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def dataset_hists(cfg4: dict, cfg5: dict, names: List[str]) -> Dict[str, Dict[str, np.ndarray]]:
    out = {}
    n_seed = cfg5["full_set"]["device_seeds"]
    for ds in names:
        hh = {t: np.zeros(16, dtype=np.int64) for t in TYPES2}
        for sp_ in cfg5["full_set"]["split_seeds"]:
            th, kind = E5.forest_bounds(ds, sp_, cfg4["bits"])
            for kd, t in enumerate(TYPES2):
                hh[t] += n_seed * np.bincount(np.round(th[kind == kd] * 15).astype(int), minlength=16)
        out[ds] = hh
    return out


def norm(hh: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    return {t: np.asarray(hh[t], float) / float(np.sum(hh[t])) for t in TYPES2}


def e_w_of(lo_p, up_p, occ) -> float:
    return max(math.sqrt(float(np.sum(occ["L6T"] * lo_p ** 2))), math.sqrt(float(np.sum(occ["UINV"] * up_p ** 2))))


# --------------------------------------------------------------------------------------------- design
def phase_design(args) -> int:
    cfg = load_cfg()
    _, cfg4, e3b, p0cfg, gcfg = h.load_cfgs()
    cfg5 = json.loads((ROOT / cfg["reuse"]["e5_config"]).read_text())
    hcfg = json.loads((ROOT / cfg["reuse"]["s4h_config"]).read_text())
    rz = cfg["reuse"]
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    info = {"experiment": "S4i", "phase": "design", "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(), "sha256": hashes(cfg)}
    write_json(run / "run_info_design.json", info)
    write_json(run / "config_used.json", cfg)
    t0 = time.time()
    names = cfg["datasets"]

    # occupancy per dataset; R1i (a)
    hd = dataset_hists(cfg4, cfg5, names)
    tot = {t: sum(hd[d][t] for d in names) for t in TYPES2}
    r1a = {"pass": all(tot[t].tolist() == gcfg["occupancy"]["hist_all"][t] for t in TYPES2)}
    occ = {"pool": norm(tot)}
    for d in names:
        occ[f"own_{d}"] = norm(hd[d])
        occ[f"loo_{d}"] = norm({t: tot[t] - hd[d][t] for t in TYPES2})
    write_json(run / "occupancy.json", {"per_dataset": {d: {t: hd[d][t].tolist() for t in TYPES2} for d in names},
                                        "R1i_a": r1a}, indent=1)
    log(f"R1i (a): {r1a}")

    # space at tt, 27 C with the per-level arrays
    m = h.CellModelPVT(cfg4, e3b, p0cfg, log, h.lib_of(hcfg, "tt"), 27)
    m.k_b4 = json.loads((ROOT / rz["s4b_cells"]).read_text())["k_b4"]
    guard = json.loads((ROOT / rz["s4_config"]).read_text())["cell_model"]["guards"]
    s4cfg = json.loads((ROOT / rz["s4_config"]).read_text())
    cs = s4cfg["cell_space"]
    geoms = [(w, l) for w in p0cfg["co_design_space_M"]["w_div_um"] for l in p0cfg["co_design_space_M"]["l_div_um"]]
    ks_u = [float(v) for v in json.loads((ROOT / rz["s4b_run"] / "config_used.json").read_text())["designs"]["U"]
            .split("k in {")[1].split("}")[0].split(",")]
    rows: List[dict] = []

    def add(fam, node, d, k, inv, geo):
        ev = m.evaluate(node, d, k, inv, geo, geo)
        if ev is None:
            return
        ev = dict(ev)
        p_l = float(m.clip_levels("L6T", geo, inv, k, d)[-1])
        pc, _ = m.clip_upper_offset(geo, geo, inv, k, d)
        ev["p_clip_L6T"], ev["p_clip_UINV_c"] = p_l, float(pc[-1])
        ev["p_clip_top_c"] = max(p_l, float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
        lo_p, up_p = h.per_level(m, node, d, k, inv, geo)
        ev["lo_p"], ev["up_p"] = lo_p, up_p
        ev["e_unif_levels"] = max(math.sqrt(float(np.mean(lo_p ** 2))), math.sqrt(float(np.mean(up_p ** 2))))
        for key_, o in occ.items():
            ev[f"e_w|{key_}"] = e_w_of(lo_p, up_p, o)
        ev["family"] = fam
        rows.append(ev)

    for d in hcfg["space"]["d_v"]:
        for k in ks_u:
            geo = h.p0.pd_size(k)
            for inv in hcfg["inverters"]["set_u"]:
                for node in NODES2:
                    add("U", node, d, k, inv, geo)
        for node in NODES2:
            for k in [float(x) for x in cs["pulldown_area_factor"]]:
                for inv in hcfg["inverters"]["set_m"]:
                    for geo in geoms:
                        add("M", node, d, k, inv, geo)
        log(f"D {d}: {len(rows)} rows ({time.time() - t0:.0f} s)")

    # R1i (b): against the S4g space
    def key(fam, node, d, k, inv, w, l):
        return (fam, node, round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6))

    mine = {key(x["family"], x["node"], x["d_v"], x["k"], x["inv"], *x["lower"]): x for x in rows}
    worst = {"e_cell": 0.0, "e_w": 0.0}
    unmatched = 0
    for fam, f in (("U", "s4g_ustar_space"), ("M", "s4g_mstar_space")):
        for r in csv.DictReader(open(ROOT / rz[f], encoding="utf-8")):
            if float(r["d_v"]) > 0.3 + 1e-9:
                continue
            x = mine.get(key(fam, r["node"], r["d_v"], r["k"], r["inv"], r["w"], r["l"]))
            if x is None:
                unmatched += 1
                continue
            worst["e_cell"] = max(worst["e_cell"], abs(x["e_cell"] - float(r["e_cell"])))
            worst["e_w"] = max(worst["e_w"], abs(x["e_w|pool"] - float(r["e_w"])))
    lev = max(abs(x["e_unif_levels"] - x["e_cell"]) for x in rows)
    r1b = {"rows": len(rows), "unmatched_s4g_rows": unmatched, "max_diff": worst, "levels_vs_e_cell": lev,
           "pass": bool(unmatched == 0 and len(rows) == len(mine) and max(worst.values()) <= 1e-9 and lev <= 1e-9)}
    log(f"R1i (b): {r1b}")

    def energy2(x):
        if "energy2_fJ" not in x:
            x["e_inv_fJ"] = m.inv_energy(x["inv"], x["k"], tuple(x["upper"]), x["d_v"], x["node"])
            x["energy2_fJ"] = x["energy_fJ"] + x["e_inv_fJ"]
        return x["energy2_fJ"]

    def smallest(cand, ok, cap=math.inf):
        c = sorted([x for x in cand if ok(x)], key=lambda x: x["area_um2"])
        i = 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = [x for x in same if energy2(x) <= cap]
            if good:
                return min(good, key=lambda x: x["energy2_fJ"])
            i += len(same)
        return None

    u_rows = [x for x in rows if x["family"] == "U"]
    m_rows = [x for x in rows if x["family"] == "M"]
    old = []
    for src in OLD_RUNS:
        tag = "S" + src[1:3]
        for c in json.loads((ROOT / rz[src] / "cells.json").read_text())["cells"]:
            if c.get("role") != "anchor":
                old.append((tag, c))
    gsel = json.loads((ROOT / rz["s4g_cells"]).read_text())["design_values"]
    sel: Dict[str, Dict[str, Optional[str]]] = {}
    design_values: Dict[str, dict] = {}
    new_cells: List[dict] = []
    reused: Dict[str, str] = {}
    r1c = []
    for r in cfg["targets_lsb"]:
        tg = s4b.tag_of(r)
        sel[tg] = {}
        g_ok = lambda x: x["p_clip_top_c"] <= CLIP_MAX  # noqa: E731
        u = smallest(u_rows, lambda x, r=r: x["e_cell"] <= 1.10 * guard[x["node"]] * r and g_ok(x))
        cap = energy2(u) if u else math.inf
        picks = {"Ustar": u,
                 "Mstar": smallest(m_rows, lambda x, r=r: x["e_cell"] <= guard[x["node"]] * r and g_ok(x), cap),
                 "Mw_pool": smallest(m_rows, lambda x, r=r: x["e_w|pool"] <= guard[x["node"]] * r and g_ok(x), cap)}
        for d in names:
            for kind_ in ("own", "loo"):
                picks[f"Mw_{kind_}_{d}"] = smallest(
                    m_rows, lambda x, r=r, q=f"e_w|{kind_}_{d}": x[q] <= guard[x["node"]] * r and g_ok(x), cap)
        for role, ref_role in (("Ustar", "Ustar"), ("Mstar", "Mstar"), ("Mw_pool", "Mstarw")):
            x, ref = picks[role], gsel.get(f"{tg}|{ref_role}")
            ok = (x is None and ref is None) or (x is not None and ref is not None
                                                  and abs(x["area_um2"] - ref["area_um2"]) <= 1e-9
                                                  and abs(x["e_cell"] - ref["e_cell"]) <= 1e-9)
            r1c.append({"target": r, "role": role, "s4g": None if ref is None else ref["cell"], "pass": bool(ok)})
        for role, ev in picks.items():
            if ev is None:
                sel[tg][role] = None
                continue
            hit = next(((src, c) for src, c in old if s4b.same_design(c, ev)), None)
            if hit is not None:
                cid = hit[1]["id"]
                reused[cid] = hit[0]
            else:
                dup = next((c for c in new_cells if s4b.same_design(c, ev)), None)
                if dup is None:
                    parts = role.split("_")
                    cid = f"Mw{parts[1][0]}{ABBR[parts[2]]}_{tg}" if len(parts) == 3 else f"{role}i_{tg}"
                    energy2(ev)
                    new_cells.append({"id": cid, "role": role, "target_lsb": r,
                                      **{q: ev[q] for q in ("node", "d_v", "k", "inv", "lower", "upper")},
                                      "energy2_fJ": ev["energy2_fJ"], "e_inv_fJ": ev["e_inv_fJ"],
                                      "p_clip_L6T": ev["p_clip_L6T"], "p_clip_UINV_c": ev["p_clip_UINV_c"],
                                      "e_cell_design": ev["e_cell"], "e_proxy_design": math.nan,
                                      "area_design": ev["area_um2"]})
                else:
                    cid = dup["id"]
            sel[tg][role] = cid
            design_values[f"{tg}|{role}"] = {"cell": cid, "area_um2": ev["area_um2"], "e_cell": ev["e_cell"],
                                             **{f"e_w|{q}": ev[f"e_w|{q}"] for q in occ},
                                             "energy2_fJ": energy2(ev), "p_clip_top_c": ev["p_clip_top_c"]}
        log(f"r* {r}: " + "; ".join(f"{k_} {v}" for k_, v in sel[tg].items()))
    r1 = {"a": r1a, "b": r1b, "c": r1c, "pass": bool(r1a["pass"] and r1b["pass"] and all(x["pass"] for x in r1c))}
    log(f"R1i: {r1['pass']}")

    described = []
    for c in new_cells:
        dsc = m.describe(c)
        for k_ in ("energy2_fJ", "e_inv_fJ", "p_clip_L6T", "p_clip_UINV_c", "e_cell_design", "e_proxy_design",
                   "area_design"):
            dsc[k_] = c[k_]
        pc, off = m.clip_upper_offset(c["lower"], c["upper"], c["inv"], c["k"], c["d_v"])
        lo = m.clip_levels("L6T", c["lower"], c["inv"], c["k"], c["d_v"]).tolist()
        dsc["clip_levels"] = {"L6T": lo, "UINV": m.clip_levels("UINV", c["upper"], c["inv"], c["k"], c["d_v"]).tolist()}
        dsc["clip_levels_c"] = {"L6T": lo, "UINV": pc.tolist()}
        dsc["offset_levels"] = off.tolist()
        dsc["energy2_by_node"] = {}
        for n_ in NODES2:
            ev = m.evaluate(n_, c["d_v"], c["k"], c["inv"], tuple(c["lower"]), tuple(c["upper"]))
            dsc["energy2_by_node"][n_] = (ev["energy_fJ"] + m.inv_energy(c["inv"], c["k"], tuple(c["upper"]), c["d_v"], n_)
                                          if ev else None)
        dsc["e_b4"] = None
        described.append(dsc)
    write_json(run / "cells.json", s4.clean({
        "cells": described, "reused": reused, "selection": sel, "design_values": design_values, "R1i": r1, "a": m.a,
        "pd_sensitivity": {str(k_): v for k_, v in m._pd.items()},
        "vy_sensitivity": {f"{k_[0]}|{k_[1]:g}": v for k_, v in m._ys.items()}}), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "cells_json_sha256": sha256_file(run / "cells.json")})
    write_json(run / "run_info_design.json", info)
    log(f"design done: new cells {[c['id'] for c in described]}; reused {sorted(reused)}; R1i {r1['pass']}")
    print(run.relative_to(ROOT))
    return 0


# --------------------------------------------------------------------------------------------- decide
def phase_decide(args) -> int:
    cfg = load_cfg()
    _, cfg4, e3b, p0cfg, gcfg = h.load_cfgs()
    rz = cfg["reuse"]
    run = ROOT / args.run
    log = make_logger(run / "decide.log")
    info = {"experiment": "S4i", "phase": "decide", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg), "cells_json_sha256": sha256_file(run / "cells.json")}
    cj = json.loads((run / "cells.json").read_text())
    names = cfg["datasets"]
    occj = json.loads((run / "occupancy.json").read_text())["per_dataset"]
    units = json.loads((ROOT / rz["s4b_units"]).read_text())["units"]
    ds_of_unit = np.array([u[0] for u in units])

    # every cell with system data: S4b-S4g (equal dividers, not anchors) and the new cells of this run
    src_dir: Dict[str, Path] = {}
    cells: Dict[str, dict] = {}
    for src in OLD_RUNS:
        for c in json.loads((ROOT / rz[src] / "cells.json").read_text())["cells"]:
            if c.get("role") == "anchor" or list(c["lower"]) != list(c["upper"]):
                continue
            cells.setdefault(c["id"], c)
            src_dir.setdefault(c["id"], ROOT / rz[src] / "system")
    new_ids = [c["id"] for c in cj["cells"]]
    for c in cj["cells"]:
        cells[c["id"]] = c
        src_dir[c["id"]] = run / "system"

    curves = {}
    for d_ in sorted({str(v) for v in src_dir.values()}):
        p = Path(d_) / "e54_curves_all.csv"
        if p.exists():
            for r in csv.DictReader(open(p, encoding="utf-8")):
                curves[(r["design"], r["type"], r["condition"], r["node"], r["time"])] = r

    def per_dataset(cid: str, typ: str, node: str):
        z = np.load(src_dir[cid] / cid / "per_unit.npz")
        keys = [str(k_) for k_ in z["keys"]]
        j = keys.index(f"{cid}|6T2M|{typ}|unif|1y|{node}")
        acc = z["acc"][:, j, :]
        order = z["units"]
        dsu = ds_of_unit[order]
        out = {d: math.sqrt(acc[dsu == d, 2].sum() / acc[dsu == d, 3].sum()) for d in names}
        pooled = math.sqrt(acc[:, 2].sum() / acc[:, 3].sum())
        return out, pooled

    r1d_worst = 0.0
    sysd: Dict[str, Dict[str, float]] = {}
    pred: Dict[str, Dict[str, float]] = {}
    k14_rows = []
    for cid, c in cells.items():
        node = c["node"] or "dac_remap"
        s_t, p_t = {}, {}
        for typ in TYPES2:
            if c["pred"][typ][node] is None:
                break
            s_t[typ], pooled = per_dataset(cid, typ, node)
            ref = curves.get((cid, typ, "unif", node, "1y"))
            if ref is not None:
                r1d_worst = max(r1d_worst, abs(pooled / float(ref["rms_noext_lsb"]) - 1))
            p_t[typ] = {d: s4.weighted_prediction(c, typ, node, occj[d][typ]) for d in names}
        if len(s_t) < 2:
            continue
        sysd[cid] = {d: max(s_t[t][d] for t in TYPES2) for d in names}
        pred[cid] = {d: max(p_t[t][d] for t in TYPES2) for d in names}
        for d in names:
            rel = sysd[cid][d] / pred[cid][d] - 1
            k14_rows.append({"cell": cid, "node": node, "dataset": d, "system_lsb": sysd[cid][d], "e_w_own_lsb": pred[cid][d],
                             "rel": rel, "pass": bool(abs(rel) <= 0.10),
                             **{f"{t}_system": s_t[t][d] for t in TYPES2}, **{f"{t}_pred": p_t[t][d] for t in TYPES2}})
    s4.write_csv(run / "k14_per_dataset.csv", k14_rows)
    k14 = {"pairs": len(k14_rows), "fails": [x for x in k14_rows if not x["pass"]],
           "max_abs_rel": max(abs(x["rel"]) for x in k14_rows), "pass": all(x["pass"] for x in k14_rows)}
    r1d = {"max_rel": r1d_worst, "pass": bool(r1d_worst <= 1e-12)}
    log(f"K14: {len(k14['fails'])} of {k14['pairs']} outside 10 %, max |rel| {k14['max_abs_rel']:.4f}; R1i (d) {r1d}")

    # K15, K13 and the reported M* / pooled Mw*
    sel = cj["selection"]
    k15, k13, rep = [], [], []
    for r in cfg["targets_lsb"]:
        tg = s4b.tag_of(r)
        dv = cj["design_values"]
        for d in names:
            for kind_, store in (("own", k15), ("loo", k13)):
                cid = sel[tg].get(f"Mw_{kind_}_{d}")
                if cid is None:
                    continue
                v = sysd[cid][d]
                store.append({"target_lsb": r, "dataset": d, "cell": cid, "system_lsb": v, "over_target": v / r,
                              "e_w_signoff": dv[f"{tg}|Mw_{kind_}_{d}"][f"e_w|{kind_}_{d}"],
                              "area_over_Mstar": (dv[f"{tg}|Mw_{kind_}_{d}"]["area_um2"] / dv[f"{tg}|Mstar"]["area_um2"])
                              if sel[tg].get("Mstar") else None,
                              "pass": bool(v <= 1.10 * r)})
            for role in ("Mstar", "Mw_pool", "Ustar"):
                cid = sel[tg].get(role)
                if cid is None:
                    continue
                v = sysd[cid][d]
                rep.append({"target_lsb": r, "dataset": d, "role": role, "cell": cid, "system_lsb": v, "over_target": v / r,
                            "meets_1.10": bool(v <= 1.10 * r)})
    s4.write_csv(run / "k15_own.csv", k15)
    s4.write_csv(run / "k13_loo.csv", k13)
    s4.write_csv(run / "reported_per_dataset.csv", rep)

    # checks of the new cells (as S4g)
    if new_ids:
        inst_st = json.loads((run / "instrument" / "status.json").read_text())
        sys_chk = json.loads((run / "system" / "checks.json").read_text())
        units_d = json.loads((run / "system" / "units.json").read_text())["units"]
        k1 = []
        for cid in new_ids:
            c = cells[cid]
            unc = json.loads((run / "system" / cid / "unclipped.json").read_text())
            for typ in TYPES2:
                node = c["node"]
                sim = unc["rms"][f"{typ}|1y|{node}"]["rms_lsb"]
                pv = s4.weighted_prediction(c, typ, node, unc["hist"][typ])
                k1.append({"cell": cid, "type": typ, "pred_lsb": pv, "sim_lsb": sim, "pass": bool(abs(sim - pv) <= max(0.15 * pv, 0.02))})
        checks = {"R0g": all(v["pass"] for v in inst_st.get("R0g", {}).values()), "instrument_checks": inst_st["all_pass"],
                  "E5_C5": sys_chk["all_pass"], "units": units_d == units, "K1": all(x["pass"] for x in k1)}
    else:
        k1, checks = [], {}
    checks["R1i"] = bool(cj["R1i"]["pass"] and r1d["pass"])
    gate = all(checks.values())
    f15 = [x for x in k15 if not x["pass"]]
    f13 = [x for x in k13 if not x["pass"]]
    dec = {"checks": checks, "R1i_d": r1d, "K1_new": k1, "K14": k14, "K15": k15, "K13": k13,
           "decision_accuracy": ("PER_WORKLOAD_ACCURACY_HOLDS" if k14["pass"] else "PER_WORKLOAD_ACCURACY_FAILS") if gate else "CHECKS_FAILED",
           "decision_own": ("PER_WORKLOAD_SIGNOFF_HOLDS" if not f15 else "PER_WORKLOAD_SIGNOFF_FAILS") if gate else "CHECKS_FAILED",
           "decision_transfer": ("WEIGHTED_SIGNOFF_TRANSFERS" if not f13 else "WEIGHTED_SIGNOFF_DOES_NOT_TRANSFER") if gate else "CHECKS_FAILED",
           "failures_own": [(x["target_lsb"], x["dataset"], x["cell"], round(x["over_target"], 3)) for x in f15],
           "failures_transfer": [(x["target_lsb"], x["dataset"], x["cell"], round(x["over_target"], 3)) for x in f13]}
    write_json(run / "decision.json", s4.clean(dec), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "run_info_decide.json", info)
    log(f"decision: {dec['decision_accuracy']}, {dec['decision_own']}, {dec['decision_transfer']}; checks {checks}; "
        f"own failures {dec['failures_own']}; transfer failures {dec['failures_transfer']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    sub.add_parser("design")
    for name in ("instrument", "system"):
        p = sub.add_parser(name)
        p.add_argument("--run", required=True)
        p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    if args.phase == "instrument":
        return s4g.phase_instrument(args)
    if args.phase == "system":
        return s4g.phase_system(args)
    return {"design": phase_design, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
