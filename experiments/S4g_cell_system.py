"""S4g: two follow-ups of S4f, evaluated with the E4/E5 machinery.
(1) Recalibrated proxy designer B': the S4f proxy designer, after simulating its own S4f selection, rescales its
    static proxy by one factor so that it reproduces the measured error there, and selects again (D <= 0.3 V space,
    same rules as M* and B*).
(2) D range: the uniform-upsizing baseline U5* and the equal-divider co-design M5* with D up to 0.5 V.
Plan: experiments/S4g_config.json; protocol: experiments/S4g_protocol.md. Derived from experiments/S4f_cell_system.py.

    python experiments/S4g_cell_system.py --phase design                       # creates results/S4g_<stamp>/
    python experiments/S4g_cell_system.py --phase instrument --run results/S4g_<stamp> [--smoke]
    python experiments/S4g_cell_system.py --phase system --run results/S4g_<stamp> [--smoke]
    python experiments/S4g_cell_system.py --phase decide --run results/S4g_<stamp>
"""

from __future__ import annotations

import argparse
import copy
import csv
import functools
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

import S4c_cell_system as s4c  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

s4b, s4, E4, E5, p0 = s4c.s4b, s4c.s4, s4c.E4, s4c.E5, s4c.p0
LSB, THETA, NODES2, TYPES2 = s4b.LSB, s4b.THETA, s4b.NODES2, s4b.TYPES2
CLIP_MAX = s4b.CLIP_MAX
tag_of, same_design, wilson_lower = s4b.tag_of, s4b.same_design, s4c.wilson_lower
SCALES = (2, 4, 8, 12)


# --------------------------------------------------------------------------------------------- inverters
def scaled_inverter(base: dict, m: float) -> dict:
    s = math.sqrt(m)
    out = dict(base)
    out.update({"wn": round(base["wn"] * s, 4), "ln": round(base["ln"] * s, 4),
                "wp": round(base["wp"] * s, 4), "lp": round(base["lp"] * s, 4)})
    out["note"] = f"INV_S scaled by sqrt({m:g}) in W and L"
    return out


def nmos_scaled_inverter(base: dict, m: float) -> dict:
    s = math.sqrt(m)
    out = dict(base)
    out.update({"wn": round(base["wn"] * s, 4), "ln": round(base["ln"] * s, 4)})
    out["note"] = f"INV_S with the nMOS scaled by sqrt({m:g}) in W and L"
    return out


def add_inverters(e3b: dict) -> dict:
    inv = e3b["circuit"]["inverters"]
    for m in SCALES:
        inv.setdefault(f"INV_Sx{m}", scaled_inverter(inv["INV_S"], m))
        inv.setdefault(f"INV_Sn{m}", nmos_scaled_inverter(inv["INV_S"], m))
    return e3b


_inv_dict_orig = s4.inv_dict


def _inv_dict(e3b: dict, name: str) -> dict:
    if name not in e3b["circuit"]["inverters"] and name.startswith(("INV_Sx", "INV_Sn")):
        e3b = add_inverters(copy.deepcopy(e3b))
    return _inv_dict_orig(e3b, name)


s4.inv_dict = _inv_dict      # scaled inverters resolved by name in every phase (also in forked workers)


# --------------------------------------------------------------------------------------------- configuration
def load_cfgs():
    cfg_path = ROOT / "experiments" / "S4g_config.json"
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    r = cfg["reuse"]
    cfg4 = json.loads((ROOT / r["e4_config"]).read_text(encoding="utf-8"))
    cfg5 = json.loads((ROOT / r["e5_config"]).read_text(encoding="utf-8"))
    e3b = add_inverters(json.loads((ROOT / r["e3b_config"]).read_text(encoding="utf-8")))
    p0cfg = json.loads((ROOT / r["p0_config"]).read_text(encoding="utf-8"))
    return cfg, cfg4, cfg5, e3b, p0cfg, cfg_path


def hashes(cfg: dict, cfg_path: Path) -> Dict[str, str]:
    files = [cfg_path, Path(__file__).resolve(), ROOT / "experiments" / "S4g_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k not in ("s4f_run", "s4e_run", "s4d_run", "s4c_run", "s4b_run", "note")]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "row_model", "spice_iv",
                                                       "acam", "pcm_model", "trees")]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def fnum(r: dict, q: str) -> float:
    v = r.get(q, "")
    return float(v) if v not in ("", None) else math.nan


# --------------------------------------------------------------------------------------------- design phase
def phase_design(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    rz = cfg["reuse"]
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    info = {"experiment": "S4g", "phase": "design", "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(), "sha256": hashes(cfg, cfg_path),
            "inverters": {k: v for k, v in e3b["circuit"]["inverters"].items()}}
    write_json(run / "run_info_design.json", info)
    write_json(run / "config_used.json", cfg)
    t0 = time.time()
    m = s4c.CellModelS4c(cfg4, e3b, p0cfg, log)
    m.k_b4 = json.loads((ROOT / rz["s4b_cells"]).read_text())["k_b4"]      # static proxy of designer B*
    guard = json.loads((ROOT / rz["s4_config"]).read_text())["cell_model"]["guards"]
    s4cfg = json.loads((ROOT / rz["s4_config"]).read_text())
    cs = s4cfg["cell_space"]
    geoms = [(w, l) for w in p0cfg["co_design_space_M"]["w_div_um"] for l in p0cfg["co_design_space_M"]["l_div_um"]]
    inv_set = cfg["inverters"]["set_m"]
    ks_u = [float(v) for v in json.loads((ROOT / rz["s4b_run"] / "config_used.json").read_text())["designs"]["U"]
            .split("k in {")[1].split("}")[0].split(",")]

    occ = {t: np.asarray(cfg["occupancy"]["hist_all"][t], float) / float(np.sum(cfg["occupancy"]["hist_all"][t]))
           for t in TYPES2}

    def row(node, d, k, inv, lo_g, up_g, extra=None):
        ev = m.evaluate(node, d, k, inv, lo_g, up_g)
        if ev is None:
            return None
        ev = dict(ev)
        ev["p_clip_L6T"] = float(m.clip_levels("L6T", lo_g, inv, k, d)[-1])
        pc, off = m.clip_upper_offset(lo_g, up_g, inv, k, d)
        ev["p_clip_UINV_c"] = float(pc[-1])
        ev["off_top"] = float(off[-1])
        ev["p_clip_top_c"] = max(ev["p_clip_L6T"], ev["p_clip_UINV_c"]) if np.isfinite(pc[-1]) else math.inf
        ev["el"] = m.k_b4[node]["L6T"] * m.proxy("L6T", tuple(lo_g), inv, k, d, node)
        ev["eu"] = m.k_b4[node]["UINV"] * m.proxy("UINV", tuple(up_g), inv, k, d, node)
        ev["res_p"] = ev["res_rms"] if node == "dac_remap" else 0.0
        ev["e_proxy"] = proxy_s(ev, 1.0)
        # occupancy-weighted laws (designer Mw*): the same per-level laws weighted by the workload's threshold-level
        # occupancy instead of uniformly; the uniform weighting of the same arrays is kept for check R1g (d)
        lo_p = np.asarray(m.lower(lo_g[0], lo_g[1], k, d)[node]["per_level"], float)
        up_p = np.asarray(m.upper(up_g[0], up_g[1], inv, k, d)[node]["per_level"], float)
        if node == "dac_remap":
            up_p = np.sqrt(up_p ** 2 + np.asarray(m.residual(tuple(lo_g), tuple(up_g), inv, k, d, m.a["1y"]), float) ** 2)
        ev["e_w"] = max(math.sqrt(float(np.sum(occ["L6T"] * lo_p ** 2))), math.sqrt(float(np.sum(occ["UINV"] * up_p ** 2))))
        ev["e_unif_levels"] = max(math.sqrt(float(np.mean(lo_p ** 2))), math.sqrt(float(np.mean(up_p ** 2))))
        if extra:
            ev.update(extra)
        return ev

    def proxy_s(ev, s_):
        """residual-aware static proxy with the static part scaled by s_ (s_ = 1: calibrated on P1)"""
        return max(s_ * ev["el"], math.sqrt((s_ * ev["eu"]) ** 2 + ev["res_p"] ** 2))

    def energy2(ev):
        if "energy2_fJ" not in ev:
            ev["e_inv_fJ"] = m.inv_energy(ev["inv"], ev["k"], tuple(ev["upper"]), ev["d_v"], ev["node"])
            ev["energy2_fJ"] = ev["energy_fJ"] + ev["e_inv_fJ"]
        return ev["energy2_fJ"]

    # R1d, part 1: the S4b U sweep (D 0.2 V, INV_S, both nodes) and the S4c corrected clipping of those rows
    usw_b = [r for r in csv.DictReader(open(ROOT / rz["s4b_u_sweep"], encoding="utf-8")) if r["feasible"] == "True"]
    w_u = 0.0
    for r in usw_b:
        k = float(r["k"])
        geo = p0.pd_size(k)
        ev = row(r["node"], 0.2, k, "INV_S", geo, geo)
        energy2(ev)
        for q in ("e_cell", "area_um2", "energy2_fJ", "p_clip_L6T"):
            w_u = max(w_u, abs(ev[q] / float(r[q]) - 1) if float(r[q]) else abs(ev[q]))
    # R1d, part 2: 30 equal-divider rows of the S4c cell space
    sp_c = [r for r in csv.DictReader(open(ROOT / rz["s4c_cell_space"], encoding="utf-8"))
            if r["lower_w"] == r["upper_w"] and r["lower_l"] == r["upper_l"]]
    pick_idx = np.random.default_rng(cfg["bootstrap"]["seed"]).choice(len(sp_c), size=30, replace=False)
    w_c = 0.0
    for i in sorted(pick_idx.tolist()):
        r = sp_c[i]
        geo = (float(r["lower_w"]), float(r["lower_l"]))
        ev = row(r["node"], float(r["d_v"]), float(r["k"]), r["inv"], geo, geo)
        energy2(ev)
        for q in ("e_cell", "area_um2", "energy2_fJ", "p_clip_L6T", "p_clip_UINV_c"):
            a_, b_ = ev[q], float(r[q])
            w_c = max(w_c, abs(a_ / b_ - 1) if b_ else abs(a_))
    r1d = {"u_sweep_rows": len(usw_b), "u_sweep_max_rel": w_u, "s4c_rows": 30, "s4c_max_rel": w_c,
           "pass": bool(w_u <= 1e-9 and w_c <= 1e-9)}
    log(f"R1d: {r1d} ({time.time() - t0:.0f} s)")

    # U*: uniform upsizing with inverter scale, D and node free
    ustar_rows = []
    for k in ks_u:
        geo = p0.pd_size(k)
        for inv in cfg["inverters"]["set_u"]:
            for d in cfg["d_v_ext"]:
                for node in NODES2:
                    ev = row(node, d, k, inv, geo, geo)
                    if ev is not None:
                        ustar_rows.append(ev)
        log(f"U* k {k:g}: {len(ustar_rows)} rows ({time.time() - t0:.0f} s)")
    # M* space: equal dividers, inverter set, both nodes
    mstar_rows = []
    for node in cs["node"]:
        for d in cfg["d_v_ext"]:
            for k in cs["pulldown_area_factor"]:
                for inv in inv_set:
                    for geo in geoms:
                        ev = row(node, d, float(k), inv, geo, geo)
                        if ev is not None:
                            mstar_rows.append(ev)
            log(f"M* space {node} D {d}: {len(mstar_rows)} rows ({time.time() - t0:.0f} s)")

    def smallest(rows, ok, cap=math.inf):
        c = sorted([x for x in rows if ok(x)], key=lambda x: x["area_um2"])
        i = 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = [x for x in same if energy2(x) <= cap]
            if good:
                return min(good, key=lambda x: x["energy2_fJ"]), sum(1 for x in c if x["area_um2"] <= a0)
            i += len(same)
        return None, len(c)

    def err_ok(x, r, slack=1.0):
        return x["e_cell"] <= slack * guard[x["node"]] * r

    u_slack = 1.10

    # sub-spaces: D <= d_main (the S4e/S4f space) and D <= d_ext
    d_main = max(cfg["d_v_main"])
    u_main = [x for x in ustar_rows if x["d_v"] <= d_main + 1e-9]
    m_main = [x for x in mstar_rows if x["d_v"] <= d_main + 1e-9]

    # calibration of B': system error (worse type, unif, 1 y, at the cell's node) of the S4f B* selection
    f_cells = json.loads((ROOT / rz["s4f_cells"]).read_text())
    f_sel = f_cells["selection"]
    f_attr = {(float(a_["target_lsb"]), a_["role"]): a_ for a_ in csv.DictReader(open(ROOT / rz["s4f_attribution"],
                                                                                   encoding="utf-8"))}

    def solve_s(ev, val):
        lo, hi = 1e-3, 100.0
        if not (proxy_s(ev, lo) <= val <= proxy_s(ev, hi)):
            return math.nan
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if proxy_s(ev, mid) < val:
                lo = mid
            else:
                hi = mid
        return math.sqrt(lo * hi)

    all_old = {}
    for key_ in ("s4b_cells", "s4c_cells", "s4d_cells", "s4e_cells", "s4f_cells"):
        for c in json.loads((ROOT / rz[key_]).read_text())["cells"]:
            all_old.setdefault(c["id"], c)
    expl = json.loads((ROOT / rz["exploration"]).read_text())
    ex_b = {x["target"]: x for x in expl["bprime"]}
    ex_d = {x["target"]: x for x in expl["d_range"] if x["d_max"] == max(cfg["d_v_ext"])}
    r1g_b: List[dict] = []
    r1g_c: List[dict] = []
    b_cells = json.loads((ROOT / rz["s4b_cells"]).read_text())["cells"]
    c_cells = json.loads((ROOT / rz["s4c_cells"]).read_text())["cells"]
    d_cells = json.loads((ROOT / rz["s4d_cells"]).read_text())
    e_cells = json.loads((ROOT / rz["s4e_cells"]).read_text())
    old = ([("S4b", c) for c in b_cells if c["role"] != "anchor"] + [("S4c", c) for c in c_cells]
           + [("S4d", c) for c in d_cells["cells"]] + [("S4e", c) for c in e_cells["cells"]]
           + [("S4f", c) for c in f_cells["cells"]])
    sel: Dict[str, Dict[str, Optional[str]]] = {}
    design_values: Dict[str, dict] = {}
    new_cells: List[dict] = []
    reused: Dict[str, str] = {}
    counts = {}
    calib = {}
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        sel[tg] = {}
        g_ok = lambda x, r=r: x["p_clip_top_c"] <= CLIP_MAX  # noqa: E731
        # D <= d_main: U*, M*, B* (S4f rules) and B'
        u, _ = smallest(u_main, lambda x, r=r: err_ok(x, r, u_slack) and g_ok(x))
        cap = energy2(u) if u else math.inf
        mm, _ = smallest(m_main, lambda x, r=r: err_ok(x, r) and g_ok(x), cap)
        mw, _ = smallest(m_main, lambda x, r=r: x["e_w"] <= guard[x["node"]] * r and g_ok(x), cap)
        bb, _ = smallest(m_main, lambda x, r=r: proxy_s(x, 1.0) <= guard[x["node"]] * r and g_ok(x), cap)
        for role, ev in (("Ustar", u), ("Mstar", mm), ("Bstar", bb)):
            ref_id = f_sel[tg].get(role)
            r1g_b.append({"target": r, "role": role, "s4f_cell": ref_id,
                          "pass": bool((ev is None and ref_id is None) or (ev is not None and ref_id is not None
                                                                          and same_design(ev, all_old[ref_id])))})
        fa = f_attr[(r, "Bstar")]
        s_r = solve_s(bb, float(fa["system_lsb"])) if bb is not None else math.nan
        calib[tg] = {"calibration_cell": fa["cell"], "system_lsb": float(fa["system_lsb"]), "s": s_r}
        bp, _ = smallest(m_main, lambda x, r=r, s_r=s_r: proxy_s(x, s_r) <= guard[x["node"]] * r and g_ok(x), cap)
        # D <= d_ext: U5*, M5*
        u5, _ = smallest(ustar_rows, lambda x, r=r: err_ok(x, r, u_slack) and g_ok(x))
        cap5 = energy2(u5) if u5 else math.inf
        m5, _ = smallest(mstar_rows, lambda x, r=r: err_ok(x, r) and g_ok(x), cap5)
        exb, exd = ex_b.get(r, {}), ex_d.get(r, {})

        def area_eq(ev, ref):
            return bool((ev is None and ref is None) or (ev is not None and ref is not None
                                                          and abs(ev["area_um2"] / ref["area"] - 1) <= 1e-4))
        r1g_c.append({"target": r, "pass": bool(area_eq(bp, exb.get("B_prime")) and abs(s_r / exb.get("s", math.nan) - 1)
                                                <= 1e-6 and area_eq(u5, exd.get("U")) and area_eq(m5, exd.get("M")))})
        counts[tg] = {"M_star_candidates_error_clip": sum(1 for x in m_main if err_ok(x, r) and g_ok(x)),
                      "B_prime_candidates_proxy_clip": sum(1 for x in m_main
                                                           if proxy_s(x, s_r) <= guard[x["node"]] * r and g_ok(x)),
                      "M5_star_candidates_error_clip": sum(1 for x in mstar_rows if err_ok(x, r) and g_ok(x)),
                      "Mw_star_candidates_error_clip": sum(1 for x in m_main
                                                           if x["e_w"] <= guard[x["node"]] * r and g_ok(x))}
        for role, ev in (("Ustar", u), ("Mstar", mm), ("Mstarw", mw), ("Bstar", bb), ("Bprime", bp), ("Ustar5", u5),
                         ("Mstar5", m5)):
            if ev is None:
                sel[tg][role] = None
                log(f"r* {r}: no {role}")
                continue
            hit = next(((src, c) for src, c in old if same_design(c, ev)), None)
            if hit is not None:
                cid = hit[1]["id"]
                reused[cid] = hit[0]
            else:
                dup = next((c for c in new_cells if same_design(c, ev)), None)
                if dup is None:
                    cid = f"{role}g_{tg}"     # g: S4g cell
                    new_cells.append({"id": cid, "role": role, "target_lsb": r,
                                      **{q: ev[q] for q in ("node", "d_v", "k", "inv", "lower", "upper")},
                                      "energy2_fJ": ev["energy2_fJ"], "e_inv_fJ": ev["e_inv_fJ"],
                                      "p_clip_L6T": ev["p_clip_L6T"], "p_clip_UINV_c": ev["p_clip_UINV_c"],
                                      "e_cell_design": ev["e_cell"], "e_proxy_design": ev["e_proxy"],
                                      "area_design": ev["area_um2"]})
                else:
                    cid = dup["id"]
            sel[tg][role] = cid
            design_values[f"{tg}|{role}"] = {"cell": cid, "e_cell": ev["e_cell"], "e_w": ev["e_w"], "e_proxy_P1": ev["e_proxy"],
                                             "e_proxy_s": proxy_s(ev, s_r) if np.isfinite(s_r) else None,
                                             "area_um2": ev["area_um2"], "energy2_fJ": ev["energy2_fJ"],
                                             "p_clip_top_c": ev["p_clip_top_c"]}
            log(f"r* {r} {role} -> {cid}: {ev['node']} D {ev['d_v']} pd x{ev['k']:g} {ev['inv']} dividers {ev['lower']}: "
                f"error {ev['e_cell']:.3f} (weighted {ev['e_w']:.3f}, proxy P1 {ev['e_proxy']:.3f}, proxy s {proxy_s(ev, s_r):.3f}) LSB, "
                f"{ev['area_um2']:.2f} um2, {ev['energy2_fJ']:.1f} fJ, clip {ev['p_clip_L6T']:.3f}/{ev['p_clip_UINV_c']:.3f}")
        log(f"r* {r}: B' calibration {calib[tg]}")
    # R1g (d): the per-level arrays used for e_w reproduce the uniform design error when weighted uniformly
    w_d = max(abs(x["e_unif_levels"] - x["e_cell"]) for x in ustar_rows + mstar_rows)
    r1g_d = {"rows": len(ustar_rows) + len(mstar_rows), "max_abs_lsb": w_d, "pass": bool(w_d <= 1e-9)}
    r1e = {"a": r1d, "b_s4f_selections": r1g_b, "c_exploration": r1g_c, "d_levels": r1g_d,
           "pass": bool(r1d["pass"] and all(x["pass"] for x in r1g_b) and all(x["pass"] for x in r1g_c)
                        and r1g_d["pass"])}
    log(f"R1g: {r1e}")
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
        dsc["e_b4"] = max(m.k_b4[c["node"]]["L6T"] * m.proxy("L6T", tuple(c["lower"]), c["inv"], c["k"], c["d_v"], c["node"]),
                          m.k_b4[c["node"]]["UINV"] * m.proxy("UINV", tuple(c["upper"]), c["inv"], c["k"], c["d_v"], c["node"])
                          ) if m.k_b4 else None
        described.append(dsc)
    keep = ("node", "d_v", "k", "inv", "e_lo", "e_up", "res_rms", "e_cell", "area_um2", "energy_fJ", "p_clip_L6T",
            "p_clip_UINV_c", "off_top", "p_clip_top_c", "el", "eu", "res_p", "e_proxy", "e_w")
    s4.write_csv(run / "ustar_space.csv", [{**{q: x[q] for q in keep}, "w": x["lower"][0], "l": x["lower"][1],
                                            "energy2_fJ": x.get("energy2_fJ")} for x in ustar_rows])
    s4.write_csv(run / "mstar_space.csv", [{**{q: x[q] for q in keep}, "w": x["lower"][0], "l": x["lower"][1],
                                            "energy2_fJ": x.get("energy2_fJ")} for x in mstar_rows])
    write_json(run / "cells.json", s4.clean({
        "cells": described, "reused": reused, "selection": sel, "design_values": design_values, "calibration_Bprime": calib,
        "R1g": r1e, "counts": counts, "a": m.a,
        "pd_sensitivity": {str(k_): v for k_, v in m._pd.items()},
        "vy_sensitivity": {f"{k_[0]}|{k_[1]:g}": v for k_, v in m._ys.items()}}), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    info["elapsed_s"] = round(time.time() - t0, 1)
    info["cells_json_sha256"] = sha256_file(run / "cells.json")
    write_json(run / "run_info_design.json", info)
    log(f"design phase done: new cells {[c['id'] for c in described]}; reused {reused}; R1g {r1e['pass']}; "
        f"{info['elapsed_s']} s")
    return 0


# --------------------------------------------------------------------------------------------- instrument phase
def phase_instrument(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    out_dir = run / ("instrument_smoke" if args.smoke else "instrument")
    out_dir.mkdir(exist_ok=False)
    log = make_logger(out_dir / "run.log")
    info = {"experiment": "S4g", "phase": "instrument", "smoke": args.smoke,
            "start_jst": now_jst().isoformat(timespec="seconds"), "environment": environment_info(),
            "ngspice": ngspice_version(), "sha256": hashes(cfg, cfg_path), "cells_json_sha256": sha256_file(run / "cells.json")}
    write_json(out_dir / "run_info.json", info)
    cj = json.loads((run / "cells.json").read_text())
    cells = cj["cells"]
    if not cells:
        write_json(out_dir / "status.json", {"groups": {}, "R0g": {}, "failed": [], "all_pass": True})
        log("no new cells")
        return 0
    n = cfg["smoke"]["n_instances"] if args.smoke else cfg4["pools"]["n_instances"]
    pdsens = {float(k_): v for k_, v in cj["pd_sensitivity"].items()}
    s4.ANCHOR_GROUP = "none"
    jobs = []
    for gid, g in s4.groups_of(cells).items():
        sig = {"L6T": pdsens[float(g["k"])]["sigma_delta"] * 1e3,
               "UINV": cj["vy_sensitivity"][f"{g['inv']}|{g['k']:g}"]["sigma_delta"] * 1e3}
        jobs.append((gid, g, n, out_dir, sig))
    log(f"instrument phase: {len(jobs)} groups, {n} instances: " + "; ".join(
        f"{j[0]} ({len(j[1]['geoms'])} geometries, cells {[c['id'] for c in j[1]['cells']]})" for j in jobs))
    t0 = time.time()
    import multiprocessing as mp
    results = []
    with mp.get_context("fork").Pool(min(cfg["system"]["workers"], len(jobs))) as pool:
        for r in pool.imap_unordered(s4.build_group, jobs):
            results.append(r)
            log(f"group {r['group']} done ({time.time() - t0:.0f} s)")
    failed = [f for r in results for f in s4.instrument_pass(r, args.smoke)]
    r0f = {}
    if not args.smoke:
        for r in results:
            for src in ("s4f_run", "s4e_run", "s4d_run", "s4c_run", "s4b_run"):
                old = ROOT / cfg["reuse"][src] / "instrument" / f"instrument_{r['group']}.npz"
                if old.exists():
                    key_ = f"{r['group']}|{src}"
                    r0f[key_] = s4c.r0c_compare(out_dir / r["instrument"], old)
                    log(f"R0g {key_}: {r0f[key_]}")
                    if not r0f[key_]["pass"]:
                        failed.append(f"{r['group']} R0g {src}")
    status = {"groups": {r["group"]: {"instrument": r["instrument"], "sha256": r["instrument_sha256"], "cells": r["cells"]}
                         for r in results}, "R0g": r0f, "failed": failed, "all_pass": not failed}
    write_json(out_dir / "status.json", s4.clean(status), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "status": "complete" if not failed else "checks_failed"})
    write_json(out_dir / "run_info.json", info)
    log(f"instrument phase {'complete' if not failed else 'CHECK FAILURE: ' + '; '.join(failed)} ({info['elapsed_s']} s)")
    return 0 if not failed else 2


# --------------------------------------------------------------------------------------------- system phase
def phase_system(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    inst_dir = run / ("instrument_smoke" if args.smoke else "instrument")
    out_dir = run / ("system_smoke" if args.smoke else "system")
    out_dir.mkdir(exist_ok=False)
    log = make_logger(out_dir / "run.log")
    st = json.loads((inst_dir / "status.json").read_text())
    info = {"experiment": "S4g", "phase": "system", "smoke": args.smoke, "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "sha256": hashes(cfg, cfg_path),
            "cells_json_sha256": sha256_file(run / "cells.json"),
            "instruments": {g: v["sha256"] for g, v in st["groups"].items()}, "workers": cfg["system"]["workers"]}
    write_json(out_dir / "run_info.json", info)
    if not st["all_pass"]:
        log(f"instrument checks failed ({st['failed']}); stop")
        return 2
    for g, v in st["groups"].items():
        if sha256_file(inst_dir / v["instrument"]) != v["sha256"]:
            log(f"instrument {v['instrument']} changed since the instrument phase; stop")
            return 2
    E5.forest_bounds = functools.lru_cache(maxsize=None)(E5.forest_bounds)
    cells = json.loads((run / "cells.json").read_text())["cells"]
    n = cfg["smoke"]["n_instances"] if args.smoke else cfg4["pools"]["n_instances"]
    names = list(cfg4["datasets"])
    if args.smoke:
        datasets, splits, n_seed = cfg["smoke"]["datasets"], cfg["smoke"]["split_seeds"], cfg["smoke"]["device_seeds"]
    else:
        s_ = cfg5["full_set"]
        datasets, splits, n_seed = names, s_["split_seeds"], s_["device_seeds"]
    size = {"synthetic": 0, "digits": 1, "breast_cancer": 2, "wine": 3, "iris": 4}
    units = [(ds, sp_, sd) for ds in datasets for sp_ in splits for sd in range(n_seed)]
    seed_jobs = sorted([(i, ds, names.index(ds), sp_, [sd]) for i, (ds, sp_, sd) in enumerate(units)],
                       key=lambda j: (size.get(j[1], 9), j[0]))
    lvl_jobs = sorted([(i, ds, names.index(ds), sp_, list(range(n_seed)))
                       for i, (ds, sp_) in enumerate((ds, sp_) for ds in datasets for sp_ in splits)],
                      key=lambda j: size.get(j[1], 9))
    write_json(out_dir / "units.json", {"units": [list(u) for u in units]})
    import multiprocessing as mp
    inst_cache: Dict[str, object] = {}
    c5_all = {}
    t_all = time.time()
    for cell in sorted(cells, key=lambda c: c["group"]):
        cid, gid = cell["id"], cell["group"]
        if gid not in inst_cache:
            inst_cache.clear()
            inst_cache[gid] = E4.Instrument.load(inst_dir / st["groups"][gid]["instrument"])
        inst = inst_cache[gid]
        cfg4_d = s4.cell_cfg(cfg4, e3b, cell, n)
        cfg5_d = copy.deepcopy(cfg5)
        cfg5_d["designs"], cfg5_d["cell_sets"] = [cid], ["6T2M"]
        E5.G.clear()
        E5.G.update({"cfg4": cfg4_d, "cfg5": cfg5_d, "inst": inst})
        s4b.S.clear()
        s4b.S.update({"cfg4": cfg4_d, "cell": cell, "inst": inst})
        t0 = time.time()
        with mp.get_context("fork").Pool(cfg["system"]["workers"]) as pool:
            res = list(pool.imap_unordered(E5.job_e54, seed_jobs, chunksize=4))
            lv = list(pool.imap_unordered(s4b.job_levels, lvl_jobs))
        res.sort(key=lambda r: r["order"])
        lv.sort(key=lambda u: u["order"])
        sub = out_dir / cid
        sub.mkdir()
        c5_all[cid] = E5.post_e54(res, sub, args.smoke, log)["C5"]
        keys = sorted({k_ for r in res for k_ in r["acc"]})
        arr = np.zeros((len(res), len(keys), 4))
        for i, r in enumerate(res):
            for j, k_ in enumerate(keys):
                v = r["acc"].get(k_)
                if v is not None:
                    arr[i, j] = v[:4]
        np.savez_compressed(sub / "per_unit.npz", acc=arr, keys=np.array(["|".join(k_) for k_ in keys]),
                            units=np.array([r["order"] for r in res]))
        acc: Dict[str, list] = {}
        tot = {nm: {0: np.zeros(16, dtype=np.int64), 1: np.zeros(16, dtype=np.int64)} for nm in ("hist", "h_all", "h_clip")}
        counts = {0: [0, 0], 1: [0, 0]}
        for u in lv:
            for key, v in u["acc"].items():
                a_ = acc.setdefault(key, [0, 0, 0.0, 0.0])
                a_[0] += v[0]
                a_[1] += v[1]
                a_[2] += v[2]
                a_[3] = max(a_[3], v[3])
            for nm in tot:
                for kd in (0, 1):
                    tot[nm][kd] += np.asarray(u[nm][kd])
            for kd in (0, 1):
                counts[kd][0] += u["counts"][kd][0]
                counts[kd][1] += u["counts"][kd][1]
        types = {0: "L6T", 1: "UINV"}
        unc_out = {"rms": {}, "hist": {types[kd]: tot["hist"][kd].tolist() for kd in (0, 1)},
                   "hist_all": {types[kd]: tot["h_all"][kd].tolist() for kd in (0, 1)},
                   "hist_clipped": {types[kd]: tot["h_clip"][kd].tolist() for kd in (0, 1)},
                   "clipped_fraction": {types[kd]: counts[kd][1] / counts[kd][0] for kd in (0, 1)},
                   "n_bounds": {types[kd]: counts[kd][0] for kd in (0, 1)}}
        for key, v in acc.items():
            kd, tlab, node = key.split("|")
            unc_out["rms"][f"{types[int(kd)]}|{tlab}|{node}"] = {"n": v[0], "n_extreme": v[1],
                                                                 "rms_lsb": math.sqrt(v[2] / v[0]) if v[0] else math.nan,
                                                                 "max_abs_lsb": v[3]}
        write_json(sub / "unclipped.json", s4.clean(unc_out), indent=1)
        log(f"{cid}: E5.4 ({len(seed_jobs)} units) and level statistics done ({time.time() - t0:.0f} s); "
            f"C5 {c5_all[cid]}; clipped {unc_out['clipped_fraction']}")
    rows = []
    for c in cells:
        rows += list(csv.DictReader(open(out_dir / c["id"] / "e54_curves.csv", encoding="utf-8")))
    s4.write_csv(out_dir / "e54_curves_all.csv", rows)
    failed = [cid for cid, v in c5_all.items() if v.get("pass") is False]
    write_json(out_dir / "checks.json", s4.clean({"C5": c5_all, "failed": failed, "all_pass": not failed}), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t_all, 1),
                 "status": "complete" if not failed else "checks_failed"})
    write_json(out_dir / "run_info.json", info)
    log(f"system phase {'complete' if not failed else 'C5 FAILURE: ' + ', '.join(failed)} ({info['elapsed_s']} s)")
    return 0 if not failed else 2


# --------------------------------------------------------------------------------------------- decide phase
def phase_decide(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    log = make_logger(run / "decide.log")
    write_json(run / "run_info_decide.json", {"experiment": "S4g", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg, cfg_path),
                                              "cells_json_sha256": sha256_file(run / "cells.json")})
    cj = json.loads((run / "cells.json").read_text())
    dirs = {"S4b": ROOT / cfg["reuse"]["s4b_run"], "S4c": ROOT / cfg["reuse"]["s4c_run"],
            "S4d": ROOT / cfg["reuse"]["s4d_run"], "S4e": ROOT / cfg["reuse"]["s4e_run"],
            "S4f": ROOT / cfg["reuse"]["s4f_run"]}
    new_ids = {c["id"] for c in cj["cells"]}
    cells = {c["id"]: c for c in cj["cells"]}
    src_of = {cid: "S4g" for cid in new_ids}
    for cid, src in cj["reused"].items():
        cells[cid] = next(c for c in json.loads((dirs[src] / "cells.json").read_text())["cells"] if c["id"] == cid)
        src_of[cid] = src
    sys_dir = {cid: (run / "system" if src_of[cid] == "S4g" else dirs[src_of[cid]] / "system") for cid in cells}
    sel = cj["selection"]
    inst_st = (json.loads((run / "instrument" / "status.json").read_text()) if new_ids
               else {"failed": [], "all_pass": True, "R0g": {}, "groups": {}})
    sys_chk = json.loads((run / "system" / "checks.json").read_text()) if new_ids else {"failed": [], "all_pass": True}
    curves = []
    for d_ in {sys_dir[c] for c in cells}:
        curves += list(csv.DictReader(open(d_ / "e54_curves_all.csv", encoding="utf-8")))
    cur = {(r["design"], r["type"], r["condition"], r["node"], r["time"]): r for r in curves}
    unc = {cid: json.loads((sys_dir[cid] / cid / "unclipped.json").read_text()) for cid in cells}
    out: Dict[str, object] = {"R1g": cj["R1g"]}
    out["R0g"] = {"groups": inst_st.get("R0g", {}), "pass": all(v["pass"] for v in inst_st.get("R0g", {}).values())}
    out["instrument_checks"] = {"failed": inst_st["failed"], "pass": inst_st["all_pass"]}
    out["E5_C5"] = {"failed": sys_chk["failed"], "pass": sys_chk["all_pass"]}
    units_b = json.loads((ROOT / cfg["reuse"]["s4b_units"]).read_text())["units"]
    units_d = json.loads((run / "system" / "units.json").read_text())["units"] if new_ids else None
    out["units"] = {"pass": bool(units_d is None or units_d == units_b)}
    r2 = []
    for gid in inst_st["groups"]:
        gsum = json.loads((run / "instrument" / f"group_{gid}.json").read_text())
        for key, v in gsum["checks"]["C2"].items():
            if not key.endswith("/UINV"):
                continue
            cid = key.split("/")[0]
            levels = np.asarray([cells[cid]["residual_levels"][lab] for lab in ("1d", "30d", "1y")], float)
            if not np.all(np.isfinite(levels)):
                r2.append({"cell": cid, "note": "input remap not feasible; not compared"})
                continue
            mine = float(np.max(np.abs(levels)))
            e4v = v["shared_dl_residual_dac_remap_max_lsb"]
            r2.append({"cell": cid, "design_phase_max_lsb": mine, "e4_c2_max_lsb": e4v, "diff": abs(mine - e4v),
                       "pass": bool(abs(mine - e4v) <= 0.002)})
    out["R2"] = {"cells": r2, "pass": all(x.get("pass", True) for x in r2)}

    def node_of(cid):
        return cells[cid]["node"] or "dac_remap"

    def allb(cid, typ, cond="unif", node=None, t="1y"):
        return float(cur[(cid, typ, cond, node or node_of(cid), t)]["rms_noext_lsb"])

    def area(cid):
        return cells[cid][f"eval_{node_of(cid)}"]["area_um2"]

    def energy(cid):
        return cells[cid]["energy2_by_node"][node_of(cid)]

    # K1 (new cells)
    k1, ideal_worst = [], 0.0
    for cid in sorted(new_ids):
        c = cells[cid]
        for typ in TYPES2:
            ideal_worst = max(ideal_worst, unc[cid]["rms"][f"{typ}|1y|ideal"]["max_abs_lsb"])
            for node in NODES2:
                if c["pred"][typ][node] is None:
                    continue
                sim = unc[cid]["rms"][f"{typ}|1y|{node}"]["rms_lsb"]
                pred = s4.weighted_prediction(c, typ, node, unc[cid]["hist"][typ])
                k1.append({"cell": cid, "role": c["role"], "type": typ, "node": node, "chosen": node == c["node"],
                           "pred_lsb": pred, "sim_lsb": sim, "rel_diff": (sim - pred) / pred if pred > 0 else math.nan,
                           "pass": bool(abs(sim - pred) <= max(0.15 * pred, 0.02))})
    frac = float(np.mean([x["pass"] for x in k1])) if k1 else 1.0
    out["K1"] = {"rows": k1, "pass_fraction": frac, "ideal_max_abs_lsb": ideal_worst,
                 "pass": bool(frac >= 0.9 and all(x["pass"] for x in k1 if x["chosen"]) and ideal_worst <= 1e-9)}

    # K7 (corrected model on new cells)
    k7 = []
    for cid in sorted(new_ids):
        c = cells[cid]
        for typ in TYPES2:
            ha, hc = np.asarray(unc[cid]["hist_all"][typ], float), np.asarray(unc[cid]["hist_clipped"][typ], float)
            for lev in (13, 14, 15):
                mv = hc[lev] / ha[lev] if ha[lev] else math.nan
                pv = c["clip_levels_c"][typ][lev]
                k7.append({"cell": cid, "role": c["role"], "type": typ, "level": lev, "predicted_c": pv, "measured": mv,
                           "n_bounds": int(ha[lev]), "pass": bool(abs(pv - mv) <= max(0.03, 0.25 * mv))})
    f7 = float(np.mean([x["pass"] for x in k7])) if k7 else 1.0
    out["K7"] = {"rows": k7, "pass_fraction": f7,
                 "pass": bool(f7 >= 0.9 and all(x["pass"] for x in k7 if x["level"] == 15))}

    # per target: K2, K5, K3
    bt = s4b.Boot(units_b, cfg["bootstrap"]["replicates"], cfg["bootstrap"]["seed"])
    per = {cid: s4b.Boot.load(sys_dir[cid], cid) for cid in cells}

    def key(cid, typ, cond, t, node):
        return f"{cid}|6T2M|{typ}|{cond}|{t}|{node}"

    targets = {}
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        mc, uc = sel[tg]["Mstar5"], sel[tg]["Ustar5"]      # D range: M5* against U5*
        row: Dict[str, object] = {"target_lsb": r, "Mstar5": mc, "Ustar5": uc}
        if not (mc and uc):
            row.update({"K2": False, "K5": False, "K3": False, "note": "M5* or U5* missing"})
            targets[tg] = row
            continue
        k2 = {f"{who}_{typ}": allb(c_, typ) for who, c_ in (("M", mc), ("U", uc)) for typ in TYPES2}
        row["K2_values"] = k2
        row["K2"] = bool(all(v <= 1.10 * r for v in k2.values()))
        k5 = {}
        for who, c_ in (("M", mc), ("U", uc)):
            for typ in TYPES2:
                n_all = int(unc[c_]["hist_all"][typ][15])
                n_clip = int(unc[c_]["hist_clipped"][typ][15])
                k5[f"{who}_{typ}"] = {"clipped": n_clip, "n": n_all, "share": n_clip / n_all if n_all else math.nan,
                                      "wilson_lower95": wilson_lower(n_clip, n_all)}
        row["K5_values"] = k5
        row["K5"] = bool(all(v["n"] > 0 and v["wilson_lower95"] <= CLIP_MAX for v in k5.values()))
        row.update({"area_M": area(mc), "area_U": area(uc), "area_ratio": area(mc) / area(uc),
                    "energy2_M": energy(mc), "energy2_U": energy(uc)})
        ok = row["area_ratio"] <= 0.80 and energy(mc) <= energy(uc) + 1e-9
        for typ in TYPES2:
            for cond in ("all", "unif"):
                d_ = bt.rms(per[mc][key(mc, typ, cond, "1y", node_of(mc))]) - bt.rms(per[uc][key(uc, typ, cond, "1y",
                                                                                                    node_of(uc))])
                ci = [float(np.percentile(d_, 2.5)), float(np.percentile(d_, 97.5))]
                row[f"diff_{cond}_{typ}"] = {"M": allb(mc, typ, cond), "U": allb(uc, typ, cond), "ci95": ci}
                if cond == "all":
                    ok &= ci[1] <= 0.02
        row["K3"] = bool(ok)
        targets[tg] = row
    out["targets"] = targets
    pairs: Dict[tuple, list] = {}
    for tg, v in targets.items():
        pairs.setdefault((v.get("Mstar5"), v.get("Ustar5")), []).append(tg)
    out["not_independent"] = [tgs for tgs in pairs.values() if len(tgs) > 1]

    # report: predictions against the system, clipping per level, intervals
    pred_rows = []
    for cid in sorted(cells):
        c = cells[cid]
        if cid not in new_ids:
            continue
        meas = max(allb(cid, t) for t in TYPES2)
        pred_rows.append({"cell": cid, "measured_lsb": meas, "laws_lsb": c[f"eval_{node_of(cid)}"]["e_cell"],
                          "static_proxy_P1_no_residual_lsb": c.get("e_b4")})
    s4.write_csv(run / "predictions.csv", pred_rows)
    clip_rows = []
    for cid, c in cells.items():
        for typ in TYPES2:
            ha, hc = np.asarray(unc[cid]["hist_all"][typ], float), np.asarray(unc[cid]["hist_clipped"][typ], float)
            for lev in (12, 13, 14, 15):
                clip_rows.append({"cell": cid, "source": src_of[cid], "type": typ, "level": lev,
                                  "predicted_c": c.get("clip_levels_c", {}).get(typ, [None] * 16)[lev],
                                  "measured": hc[lev] / ha[lev] if ha[lev] else math.nan, "n_bounds": int(ha[lev])})
    s4.write_csv(run / "clip_levels.csv", clip_rows)
    t_lab = list(cfg5["e54"]["times_s"].items())
    t_s = [float(v) for _, v in t_lab]
    iv_rows = []
    for cid, c in cells.items():
        for node in (node_of(cid), "ideal"):
            for b in (1.25, 1.5, 1.75):
                per_type = {}
                for typ in TYPES2:
                    v0 = float(cur[(cid, typ, "all", "t0", "t0")]["rms_noext_lsb"])
                    vals = [float(cur[(cid, typ, "all", node, lab)]["rms_noext_lsb"]) for lab, _ in t_lab]
                    status, tb = E5.time_to_budget(t_s, vals, v0, b)
                    per_type[typ] = tb if status == "interpolated" else (0.0 if status.startswith(("exceeded", "<"))
                                                                         else math.inf)
                row = {"cell": cid, "source": src_of[cid], "node": node, "budget_lsb": b, "area_um2": area(cid),
                       "array_t_s": min(per_type.values())}
                if b == 1.5:
                    sims = []
                    v0b = {typ: bt.rms(per[cid][key(cid, typ, "all", "t0", "t0")]) for typ in TYPES2}
                    vb = {typ: np.stack([bt.rms(per[cid][key(cid, typ, "all", lab, node)]) for lab, _ in t_lab], axis=1)
                          for typ in TYPES2}
                    for bi in range(vb["L6T"].shape[0]):
                        tt = []
                        for typ in TYPES2:
                            stt, tb = E5.time_to_budget(t_s, vb[typ][bi].tolist(), float(v0b[typ][bi]), b)
                            tt.append(tb if stt == "interpolated" else (0.0 if stt.startswith(("exceeded", "<")) else math.inf))
                        sims.append(min(tt))
                    row["array_ci95_s"] = [float(np.percentile(sims, 2.5)), float(np.percentile(sims, 97.5))]
                iv_rows.append(row)
    s4.write_csv(run / "intervals.csv", iv_rows)
    s4.write_csv(run / "K1_rows.csv", k1)
    s4.write_csv(run / "K7_rows.csv", k7)

    # B': recalibrated proxy designer against the law-based M* (D <= 0.3 V)
    dv = cj["design_values"]
    brows = []
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        bc, mc = sel[tg].get("Bprime"), sel[tg].get("Mstar")
        if not bc:
            brows.append({"target_lsb": r, "Bprime": None, "note": "no B' cell"})
            continue
        sb = max(allb(bc, t) for t in TYPES2)
        sm = max(allb(mc, t) for t in TYPES2) if mc else math.nan
        d_b, d_m = dv[f"{tg}|Bprime"], (dv[f"{tg}|Mstar"] if mc else {})
        brows.append({"target_lsb": r, "s": cj["calibration_Bprime"][tg]["s"],
                      "calibration_cell": cj["calibration_Bprime"][tg]["calibration_cell"],
                      "Bprime": bc, "Bprime_source": src_of[bc], "Bprime_same_as_M": bc == mc,
                      "system_B": sb, "law_B": d_b["e_cell"], "proxy_s_B": d_b["e_proxy_s"], "area_B": d_b["area_um2"],
                      "Mstar": mc, "system_M": sm, "area_M": d_m.get("area_um2", math.nan),
                      "B_over_target": sb / r, "M_over_target": sm / r,
                      "area_B_over_M": d_b["area_um2"] / d_m["area_um2"] if mc else math.nan,
                      "sys_over_law_B": sb / d_b["e_cell"], "sys_over_proxy_s_B": sb / d_b["e_proxy_s"],
                      "under": bool(sb > 1.10 * r),
                      "over": bool(mc and d_b["area_um2"] > 1.10 * d_m["area_um2"] and sm <= 1.10 * r)})
    s4.write_csv(run / "bprime.csv", brows)
    k11_rows = [x for x in brows if x.get("Bprime") and x["Bprime_source"] == "S4g"]
    out["K11"] = {"counted": [x["target_lsb"] for x in k11_rows],
                  "known_before": [x["target_lsb"] for x in brows if x.get("Bprime") and x["Bprime_source"] != "S4g"],
                  "under": [x["target_lsb"] for x in k11_rows if x["under"]],
                  "over": [x["target_lsb"] for x in k11_rows if x["over"]]}
    out["K11"]["pass"] = bool(out["K11"]["under"] or out["K11"]["over"])
    # sign-off accuracy of the laws on the new cells (reported)
    out["laws_new_cells"] = [{"cell": cid, "role": cells[cid]["role"], "d_v": cells[cid]["d_v"],
                              "system_lsb": max(allb(cid, t) for t in TYPES2),
                              "law_lsb": cells[cid][f"eval_{node_of(cid)}"]["e_cell"],
                              "sys_over_law": max(allb(cid, t) for t in TYPES2)
                              / cells[cid][f"eval_{node_of(cid)}"]["e_cell"]} for cid in sorted(new_ids)]
    # Mw*: occupancy-weighted law sign-off (D <= 0.3 V)
    wrows = []
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        wc, mc = sel[tg].get("Mstarw"), sel[tg].get("Mstar")
        if not wc:
            wrows.append({"target_lsb": r, "Mstarw": None, "note": "no Mw* cell"})
            continue
        sw = max(allb(wc, t) for t in TYPES2)
        d_w = dv[f"{tg}|Mstarw"]
        uc = sel[tg].get("Ustar")
        wrows.append({"target_lsb": r, "Mstarw": wc, "source": src_of[wc], "system_lsb": sw, "e_w_design": d_w["e_w"],
                      "e_cell_design": d_w["e_cell"], "sys_over_e_w": sw / d_w["e_w"], "sys_over_target": sw / r,
                      "area": d_w["area_um2"], "Mstar": mc,
                      "area_over_M": d_w["area_um2"] / dv[f"{tg}|Mstar"]["area_um2"] if mc else math.nan,
                      "area_over_U": d_w["area_um2"] / dv[f"{tg}|Ustar"]["area_um2"] if uc else math.nan,
                      "area_over_Bprime": (d_w["area_um2"] / dv[f"{tg}|Bprime"]["area_um2"]
                                           if sel[tg].get("Bprime") else math.nan)})
    s4.write_csv(run / "weighted.csv", wrows)
    k12_rows = [x for x in wrows if x.get("Mstarw") and x["source"] == "S4g"]
    out["K12"] = {"counted": [x["target_lsb"] for x in k12_rows],
                  "known_before": [x["target_lsb"] for x in wrows if x.get("Mstarw") and x["source"] != "S4g"],
                  "accuracy": {f"{x['target_lsb']:g}": abs(x["sys_over_e_w"] - 1) <= 0.10 for x in k12_rows},
                  "meets": {f"{x['target_lsb']:g}": x["system_lsb"] <= 1.10 * x["target_lsb"] for x in k12_rows}}
    out["K12"]["pass"] = bool(k12_rows and all(out["K12"]["accuracy"].values()) and all(out["K12"]["meets"].values()))
    gate = {k_: out[k_]["pass"] for k_ in ("R1g", "R0g", "R2", "units", "instrument_checks", "E5_C5", "K1", "K7")}
    confirmed = [r for r in cfg["targets_lsb"] if all(gate.values())
                 and all(targets[tag_of(r)].get(q) for q in ("K2", "K5", "K3"))]
    out["gate"] = gate
    out["decision_Bprime"] = ("PROXY_INSUFFICIENT" if all(gate.values()) and out["K11"]["pass"]
                              else "PROXY_SUFFICIENT_AFTER_RECALIBRATION" if all(gate.values())
                              else "CHECKS_FAILED")
    out["decision_weighted"] = ("WEIGHTED_SIGNOFF_HOLDS" if all(gate.values()) and out["K12"]["pass"]
                                else "WEIGHTED_SIGNOFF_NOT_CONFIRMED" if all(gate.values()) else "CHECKS_FAILED")
    out["decision_D_range"] = ("D_RANGE_" + "_".join(f"{r:g}" for r in confirmed)) if confirmed else "D_RANGE_NONE"
    write_json(run / "decision.json", s4.clean(out), indent=1)
    log(f"decision B': {out['decision_Bprime']}; K11 {out['K11']}; weighted: {out['decision_weighted']}; K12 "
        f"{out['K12']}; D range: {out['decision_D_range']}; gate {gate}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--phase", choices=("design", "instrument", "system", "decide"), required=True)
    ap.add_argument("--run")
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    if args.phase != "design" and not args.run:
        sys.exit("--run is required")
    return {"design": phase_design, "instrument": phase_instrument, "system": phase_system,
            "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
