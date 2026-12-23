"""S4k: sign-off rules that do not rely on the evaluated workload or on the baseline's clipping.

Phases:
    python experiments/S4k_signoff.py design
    python experiments/S4k_signoff.py instrument --run results/S4k_<stamp> [--smoke]
    python experiments/S4k_signoff.py system --run results/S4k_<stamp> [--smoke]
    python experiments/S4k_signoff.py pvt --run results/S4k_<stamp>
    python experiments/S4k_signoff.py decide --run results/S4k_<stamp>

design: tt, 27 C space (D <= 0.3 V) with per-level laws as S4i; selects U*, M*, the largest-per-level-error designs
Umax and Mmax, and the held-out-split sign-offs Mw_ho_<d>_<s>. instrument/system: experiments/S4g_cell_system.py,
unchanged, on the new cells. pvt: the S4j worst-case selection over 25 points with the baseline's clipping
constraint removed (ideal clipping remedy). decide: per-dataset and per-split system errors, the clipping term of the
laws, and the decisions K16-K19.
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
import S4h_pvt_pcm as h  # noqa: E402
import S4i_workload as wi  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.law_predict import eps_sensitivities  # noqa: E402
from pcm_acam.spice_iv import MM_KEYS, ngspice_version  # noqa: E402

s4, s4b = h.s4, h.s4b
LSB, THETA, NODES2, TYPES2, CLIP_MAX = h.LSB, h.THETA, h.NODES2, h.TYPES2, h.CLIP_MAX
G_MAX = s4b.G_MAX
CFG_PATH = ROOT / "experiments" / "S4k_config.json"
ABBR = wi.ABBR
OLD_RUNS = ("s4b_run", "s4c_run", "s4d_run", "s4e_run", "s4f_run", "s4g_run", "s4i_run")


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), ROOT / "experiments" / "S4k_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k != "note" and not k.endswith("_run") and (ROOT / v).is_file()]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "row_model",
                                                       "acam", "pcm_model", "trees", "sky130_models")]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def split_hists(cfg4: dict, cfg5: dict, names: List[str], splits: List[int]):
    n_seed = cfg5["full_set"]["device_seeds"]
    out = {}
    for ds in names:
        for sp_ in splits:
            th, kind = wi.E5.forest_bounds(ds, sp_, cfg4["bits"])
            out[(ds, sp_)] = {t: n_seed * np.bincount(np.round(th[kind == kd] * 15).astype(int), minlength=16)
                              for kd, t in enumerate(TYPES2)}
    return out


# --------------------------------------------------------------------------------------------- design
def phase_design(args) -> int:
    cfg = load_cfg()
    _, cfg4, e3b, p0cfg, gcfg = h.load_cfgs()
    cfg5 = json.loads((ROOT / cfg["reuse"]["e5_config"]).read_text())
    hcfg = json.loads((ROOT / cfg["reuse"]["s4h_config"]).read_text())
    rz = cfg["reuse"]
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    info = {"experiment": "S4k", "phase": "design", "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(), "sha256": hashes(cfg)}
    write_json(run / "run_info_design.json", info)
    write_json(run / "config_used.json", cfg)
    t0 = time.time()
    names, splits = cfg["datasets"], cfg["splits"]

    hs = split_hists(cfg4, cfg5, names, splits)
    s4i_occ = json.loads((ROOT / rz["s4i_run"] / "occupancy.json").read_text())["per_dataset"]
    r1a = {"pass": all(sum(hs[(d, s_)][t] for s_ in splits).tolist() == s4i_occ[d][t] for d in names for t in TYPES2)}
    occ = {}
    for d in names:
        for s_ in splits:
            occ[f"ho_{d}_{s_}"] = wi.norm({t: sum(hs[(d, q)][t] for q in splits if q != s_) for t in TYPES2})
    write_json(run / "occupancy_splits.json", {"per_split": {f"{d}|{s_}": {t: hs[(d, s_)][t].tolist() for t in TYPES2}
                                                             for d in names for s_ in splits}, "R1k_a": r1a}, indent=1)
    log(f"R1k (a): {r1a}")

    m = h.CellModelPVT(cfg4, e3b, p0cfg, log, h.lib_of(hcfg, "tt"), 27)
    m.k_b4 = json.loads((ROOT / rz["s4b_cells"]).read_text())["k_b4"]
    guard = json.loads((ROOT / rz["s4_config"]).read_text())["cell_model"]["guards"]
    cs = json.loads((ROOT / rz["s4_config"]).read_text())["cell_space"]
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
        ev["e_max_level"] = float(max(np.max(lo_p), np.max(up_p)))
        for key_, o in occ.items():
            ev[f"e_w|{key_}"] = wi.e_w_of(lo_p, up_p, o)
        ev["e_w|pool"] = wi.e_w_of(lo_p, up_p, h.occupancy(gcfg))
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

    def key(fam, node, d, k, inv, w, l):
        return (fam, node, round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6))

    mine = {key(x["family"], x["node"], x["d_v"], x["k"], x["inv"], *x["lower"]): x for x in rows}
    worst, unmatched = {"e_cell": 0.0, "e_w": 0.0}, 0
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
    isel = json.loads((ROOT / rz["s4i_run"] / "cells.json").read_text())["design_values"]
    g_ok = lambda x: x["p_clip_top_c"] <= CLIP_MAX  # noqa: E731
    sel: Dict[str, Dict[str, Optional[str]]] = {}
    design_values: Dict[str, dict] = {}
    new_cells: List[dict] = []
    reused: Dict[str, str] = {}
    r1b_sel = []
    for r in cfg["targets_lsb"]:
        tg = s4b.tag_of(r)
        sel[tg] = {}
        u = smallest(u_rows, lambda x, r=r: x["e_cell"] <= 1.10 * guard[x["node"]] * r and g_ok(x))
        cap = energy2(u) if u else math.inf
        umax = smallest(u_rows, lambda x, r=r: x["e_max_level"] <= 1.10 * guard[x["node"]] * r and g_ok(x))
        cap_max = energy2(umax) if umax else math.inf
        picks = {"Ustar": u,
                 "Mstar": smallest(m_rows, lambda x, r=r: x["e_cell"] <= guard[x["node"]] * r and g_ok(x), cap),
                 "Umax": umax,
                 "Mmax": smallest(m_rows, lambda x, r=r: x["e_max_level"] <= guard[x["node"]] * r and g_ok(x), cap_max)}
        for d in names:
            for s_ in splits:
                q = f"e_w|ho_{d}_{s_}"
                picks[f"Mw_ho_{d}_{s_}"] = smallest(m_rows, lambda x, r=r, q=q: x[q] <= guard[x["node"]] * r and g_ok(x), cap)
        for role in ("Ustar", "Mstar"):
            x, ref = picks[role], isel.get(f"{tg}|{role}")
            ok = (x is None and ref is None) or (x is not None and ref is not None
                                                  and abs(x["area_um2"] - ref["area_um2"]) <= 1e-9
                                                  and abs(x["e_cell"] - ref["e_cell"]) <= 1e-9)
            r1b_sel.append({"target": r, "role": role, "pass": bool(ok)})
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
                    if role.startswith("Mw_ho_"):
                        parts = role.split("_")
                        ds_, sp_ = "_".join(parts[2:-1]), parts[-1]
                        cid = f"Mwh{ABBR[ds_]}{sp_}_{tg}"
                    else:
                        cid = f"{role}k_{tg}"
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
                                             "e_max_level": ev["e_max_level"],
                                             **{f"e_w|{q}": ev[f"e_w|{q}"] for q in occ},
                                             "energy2_fJ": energy2(ev), "p_clip_top_c": ev["p_clip_top_c"]}
        log(f"r* {r}: " + "; ".join(f"{k_} {v}" for k_, v in sel[tg].items()))
    r1b = {"rows": len(rows), "unmatched_s4g_rows": unmatched, "max_diff": worst, "selections": r1b_sel,
           "pass": bool(unmatched == 0 and len(rows) == len(mine) and max(worst.values()) <= 1e-9
                        and all(x["pass"] for x in r1b_sel))}
    log(f"R1k (b): {r1b}")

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
        "cells": described, "reused": reused, "selection": sel, "design_values": design_values,
        "R1k": {"a": r1a, "b": r1b, "pass": bool(r1a["pass"] and r1b["pass"])}, "a": m.a,
        "pd_sensitivity": {str(k_): v for k_, v in m._pd.items()},
        "vy_sensitivity": {f"{k_[0]}|{k_[1]:g}": v for k_, v in m._ys.items()}}), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "cells_json_sha256": sha256_file(run / "cells.json")})
    write_json(run / "run_info_design.json", info)
    log(f"design done: new cells {[c['id'] for c in described]}; reused {sorted(reused)}")
    print(run.relative_to(ROOT))
    return 0


# --------------------------------------------------------------------------------------------- clipping term
def clip_q(m, side: str, lo_g, up_g, inv: str, k: float, d: float):
    """Per-level mean-square bound error (LSB^2) added by clipped bounds, E[(15 g (1 - exp(arg - eps)) / dg)^2; eps > arg],
    and the clipped fraction from the same integration (to be compared with the S4b/S4c clipping model)."""
    g = m.g_lo + THETA * m.dg
    if side == "L6T":
        curves, sig = m.lo_curves(lo_g[0], lo_g[1], k), m.pd(k)["sigma_delta"]
        s = eps_sensitivities(curves, g * 1e-6 * d)
        off = np.zeros(THETA.size)
    else:
        lo = m.lo_curves(lo_g[0], lo_g[1], k)[0]
        curves = m.up_curves(up_g[0], up_g[1], inv, k)
        sig = m.ys(inv, k)["sigma_delta"]
        with np.errstate(invalid="ignore", divide="ignore"):
            i_act = curves[0].i_at(lo.v_at(g * 1e-6 * d))
        off = np.log(i_act / (g * 1e-6 * d))
        s = eps_sensitivities(curves, i_act)
    sd = np.sqrt(sum(np.asarray(s[p]) ** 2 for p in MM_KEYS))
    lam = np.asarray(s["lambda"])
    delta = np.linspace(-6.0 * sig, 6.0 * sig, 801)
    w = np.exp(-0.5 * (delta / sig) ** 2)
    w /= w.sum()
    u = np.linspace(-8.0, 8.0, 801)
    phi = np.exp(-0.5 * u ** 2) / math.sqrt(2 * math.pi)
    out, pfr = np.empty(THETA.size), np.empty(THETA.size)
    for i in range(THETA.size):
        if not np.isfinite(off[i]):
            out[i] = pfr[i] = math.nan
            continue
        scale = (15.0 * g[i] / m.dg) ** 2
        c = math.log(G_MAX / g[i]) - off[i]
        val = np.full(delta.size, scale)          # delta >= D: the bound cannot be programmed (full shift)
        pc = np.ones(delta.size)
        ok = delta < d
        arg = c + lam[i] * delta[ok] + np.log(1.0 - delta[ok] / d)
        if sd[i] > 1e-12:
            eps = sd[i] * u
            ind = eps[None, :] > arg[:, None]
            z = (1.0 - np.exp(np.minimum(arg[:, None] - eps[None, :], 0.0))) ** 2 * ind
            val[ok] = scale * np.trapezoid(z * phi[None, :], u, axis=1)
            pc[ok] = np.trapezoid(ind * phi[None, :], u, axis=1)
        else:
            val[ok] = scale * np.where(arg < 0, (1.0 - np.exp(np.minimum(arg, 0.0))) ** 2, 0.0)
            pc[ok] = (arg < 0).astype(float)
        out[i] = float(np.sum(w * val))
        pfr[i] = float(np.sum(w * pc))
    return out, pfr


# --------------------------------------------------------------------------------------------- PVT (S4j spaces)
def phase_pvt(args) -> int:
    import S4j_pvt_extended as j
    cfg = load_cfg()
    run = ROOT / args.run
    log = make_logger(run / "pvt.log")
    info = {"experiment": "S4k", "phase": "pvt", "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    jrun = ROOT / cfg["reuse"]["s4j_run"]
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = j.all_tags(jcfg)
    sp = {tg: j.read_space(jrun / f"space_{tg}.csv") for tg in tags}
    common = [k_ for k_ in sp[j.TT] if all(k_ in sp[tg] for tg in tags)]
    z = {}
    for k_ in common:
        ys = [sp[tg][k_] for tg in tags]
        z[k_] = {"e_max": max(y["e_cell"] for y in ys), "clip_max": max(y["p_clip_top_c"] for y in ys),
                 "worst_err": tags[int(np.argmax([y["e_cell"] for y in ys]))],
                 "worst_clip": tags[int(np.argmax([y["p_clip_top_c"] for y in ys]))]}
    models, energy = {}, {}

    def e_at(k_, tg):
        if (k_, tg) not in energy:
            y = sp[tg][k_]
            if tg not in models:
                models[tg] = j.model_at(jcfg, cfg4, e3b, p0cfg, log, tg)
            mm = models[tg]
            mm._ys.setdefault((y["inv"], y["k"]), {"vy_star_nom": y["v_sp_UINV"]})
            energy[(k_, tg)] = y["energy_fJ"] + mm.inv_energy(y["inv"], y["k"], (y["w"], y["l"]), y["d_v"], y["node"])
        return energy[(k_, tg)]

    def e_wc(k_):
        return max(e_at(k_, tg) for tg in tags)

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
                "area_um2": x["area_um2"], "energy2_wc_fJ": e_wc(k_), "e_max_over_limit": None,
                "clip_max": z[k_]["clip_max"], "worst_err": z[k_]["worst_err"], "worst_clip": z[k_]["worst_clip"]}

    jdec = json.loads((jrun / "decision.json").read_text())
    rows, r1d = [], []
    for r in cfg["pvt"]["targets_lsb"]:
        for vname, clip_u, clip_m in (("keep", True, True), ("trim_U", False, True), ("trim_both", False, False)):
            us = [k_ for k_ in common if k_[0] == "U" and z[k_]["e_max"] <= 1.10 * guard[k_[1]] * r
                  and (not clip_u or z[k_]["clip_max"] <= CLIP_MAX)]
            u = smallest(us, math.inf)
            cap = e_wc(u) if u else math.inf
            ms = [k_ for k_ in common if k_[0] == "M" and z[k_]["e_max"] <= guard[k_[1]] * r
                  and (not clip_m or z[k_]["clip_max"] <= CLIP_MAX)]
            mm_ = smallest(ms, cap)
            bu, bm = brief(u), brief(mm_)
            for b_, k_, lim in ((bu, u, 1.10), (bm, mm_, 1.0)):
                if b_ is not None:
                    b_["e_max_over_limit"] = z[k_]["e_max"] / (lim * guard[k_[1]] * r)
            ratio = bm["area_um2"] / bu["area_um2"] if (bu and bm) else None
            e_ok = bool(bu and bm and bm["energy2_wc_fJ"] <= bu["energy2_wc_fJ"])
            rows.append({"target_lsb": r, "variant": vname, "U": bu, "M": bm, "area_ratio": ratio, "energy_ok": e_ok,
                         "pass": bool(ratio is not None and ratio <= 0.80 and e_ok)})
            log(f"{vname} {r:g}: U {bu}; M {bm}; ratio {ratio}")
            if vname == "keep":
                ref = next(q for q in jdec["J3"] if q["variant"] == "main" and q["target_lsb"] == r)
                ok = all((x is None and y is None) or (x is not None and y is not None
                                                       and abs(x["area_um2"] - y["area_um2"]) <= 1e-9)
                         for x, y in ((bu, ref["U"]), (bm, ref["M"])))
                r1d.append({"target": r, "pass": bool(ok)})
    k19 = [x for x in rows if x["variant"] == "trim_U" and x["target_lsb"] in (0.2, 0.3)]
    out = {"rows": rows, "R1k_d": {"rows": r1d, "pass": all(x["pass"] for x in r1d)},
           "K19": {"rows": [(x["target_lsb"], x["area_ratio"], x["energy_ok"]) for x in k19],
                   "pass": bool(k19 and all(x["pass"] for x in k19))}}
    write_json(run / "pvt_selection.json", s4.clean(out), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"),
                 "inverter_runs": sum(mm.n_inv_runs for mm in models.values())})
    write_json(run / "run_info_pvt.json", info)
    log(f"R1k (d) {out['R1k_d']['pass']}; K19 {out['K19']}")
    return 0


# --------------------------------------------------------------------------------------------- decide
def phase_decide(args) -> int:
    cfg = load_cfg()
    _, cfg4, e3b, p0cfg, gcfg = h.load_cfgs()
    hcfg = json.loads((ROOT / cfg["reuse"]["s4h_config"]).read_text())
    rz = cfg["reuse"]
    run = ROOT / args.run
    log = make_logger(run / "decide.log")
    info = {"experiment": "S4k", "phase": "decide", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg), "cells_json_sha256": sha256_file(run / "cells.json")}
    cj = json.loads((run / "cells.json").read_text())
    names, splits = cfg["datasets"], cfg["splits"]
    s4i_occ = json.loads((ROOT / rz["s4i_run"] / "occupancy.json").read_text())["per_dataset"]
    occ_sp = json.loads((run / "occupancy_splits.json").read_text())["per_split"]
    units = json.loads((ROOT / rz["s4b_units"]).read_text())["units"]
    ds_u = np.array([u[0] for u in units])
    sp_u = np.array([int(u[1]) for u in units])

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

    def system_of(cid: str, typ: str, node: str):
        zf = np.load(src_dir[cid] / cid / "per_unit.npz")
        keys = [str(k_) for k_ in zf["keys"]]
        jj = keys.index(f"{cid}|6T2M|{typ}|unif|1y|{node}")
        acc = zf["acc"][:, jj, :]
        order = zf["units"]
        dsu, spu = ds_u[order], sp_u[order]
        per_d = {d: math.sqrt(acc[dsu == d, 2].sum() / acc[dsu == d, 3].sum()) for d in names}
        per_s = {(d, s_): math.sqrt(acc[(dsu == d) & (spu == s_), 2].sum() / acc[(dsu == d) & (spu == s_), 3].sum())
                 for d in names for s_ in splits}
        return per_d, per_s

    m = h.CellModelPVT(cfg4, e3b, p0cfg, log, h.lib_of(hcfg, "tt"), 27)
    k14_ref = {(x["cell"], x["dataset"]): float(x["system_lsb"])
               for x in csv.DictReader(open(ROOT / rz["s4i_run"] / "k14_per_dataset.csv", encoding="utf-8"))}
    sysd, syss, r1c, r2k, r3k = {}, {}, 0.0, 0.0, 0.0
    k18_rows = []
    t0 = time.time()
    for cid, c in cells.items():
        node = c["node"] or "dac_remap"
        if any(c["pred"][t][node] is None for t in TYPES2):
            continue
        pd_t, ps_t, pr_t, pn_t = {}, {}, {}, {}
        for typ in TYPES2:
            pd_t[typ], ps_t[typ] = system_of(cid, typ, node)
            lo_g, up_g = tuple(c["lower"]), tuple(c["upper"])
            q, pfr = clip_q(m, typ, lo_g, up_g, c["inv"], float(c["k"]), float(c["d_v"]))
            if typ == "L6T":
                pref = m.clip_levels("L6T", lo_g, c["inv"], float(c["k"]), float(c["d_v"]))
            else:
                pref = m.clip_upper_offset(lo_g, up_g, c["inv"], float(c["k"]), float(c["d_v"]))[0]
            fin = np.isfinite(pref) & np.isfinite(pfr)
            r3k = max(r3k, float(np.max(np.abs(pfr[fin] - pref[fin]) / np.maximum(pref[fin], 0.05))) if fin.any() else 0.0)
            per = np.asarray(c["pred"][typ][node]["per_level"], float)
            if typ == "UINV" and node == "dac_remap":
                per = np.sqrt(per ** 2 + np.asarray(c["residual_levels"]["1y"], float) ** 2)
            pr_t[typ], pn_t[typ] = {}, {}
            for d in names:
                hh = np.asarray(s4i_occ[d][typ], float)
                pn_t[typ][d] = float(np.sqrt(np.sum(hh * per ** 2) / hh.sum()))
                r2k = max(r2k, abs(pn_t[typ][d] / s4.weighted_prediction(c, typ, node, s4i_occ[d][typ]) - 1))
                pr_t[typ][d] = float(np.sqrt(np.sum(hh * (per ** 2 + np.nan_to_num(q))) / hh.sum()))
        sysd[cid] = {d: max(pd_t[t][d] for t in TYPES2) for d in names}
        syss[cid] = {ds_s: max(ps_t[t][ds_s] for t in TYPES2) for ds_s in ps_t[TYPES2[0]]}
        for d in names:
            if (cid, d) in k14_ref:
                r1c = max(r1c, abs(sysd[cid][d] / k14_ref[(cid, d)] - 1))
            pc_ = max(pr_t[t][d] for t in TYPES2)
            pn_ = max(pn_t[t][d] for t in TYPES2)
            k18_rows.append({"cell": cid, "node": node, "dataset": d, "system_lsb": sysd[cid][d], "pred_clip_lsb": pc_,
                             "pred_noclip_lsb": pn_, "rel_clip": sysd[cid][d] / pc_ - 1, "rel_noclip": sysd[cid][d] / pn_ - 1,
                             "pass": bool(abs(sysd[cid][d] / pc_ - 1) <= 0.10)})
    log(f"K18 rows {len(k18_rows)} ({time.time() - t0:.0f} s)")
    s4.write_csv(run / "k18_clipping_term.csv", k18_rows)
    k18 = {"pairs": len(k18_rows), "fails": [(x["cell"], x["dataset"], round(x["rel_clip"], 4)) for x in k18_rows if not x["pass"]],
           "max_abs_rel_clip": max(abs(x["rel_clip"]) for x in k18_rows),
           "max_abs_rel_noclip": max(abs(x["rel_noclip"]) for x in k18_rows), "pass": all(x["pass"] for x in k18_rows)}
    log(f"K18: {k18['fails']}; max |rel| with clipping term {k18['max_abs_rel_clip']:.4f}, without {k18['max_abs_rel_noclip']:.4f}")

    sel, dv = cj["selection"], cj["design_values"]
    k16a, k16b, k17, rep = [], [], [], []
    for r in cfg["targets_lsb"]:
        tg = s4b.tag_of(r)
        mx, ux = sel[tg].get("Mmax"), sel[tg].get("Umax")
        if mx is not None:
            for d in names:
                k16a.append({"target_lsb": r, "cell": mx, "scope": d, "system_lsb": sysd[mx][d], "over_target": sysd[mx][d] / r,
                             "pass": bool(sysd[mx][d] <= 1.10 * r)})
                for s_ in splits:
                    v = syss[mx][(d, s_)]
                    k16a.append({"target_lsb": r, "cell": mx, "scope": f"{d}|{s_}", "system_lsb": v, "over_target": v / r,
                                 "pass": bool(v <= 1.10 * r)})
        a = {role: dv[f"{tg}|{role}"]["area_um2"] if sel[tg].get(role) else None for role in ("Ustar", "Mstar", "Umax", "Mmax")}
        e = {role: dv[f"{tg}|{role}"]["energy2_fJ"] if sel[tg].get(role) else None for role in ("Umax", "Mmax")}
        ratio = a["Mmax"] / a["Umax"] if (a["Mmax"] and a["Umax"]) else None
        k16b.append({"target_lsb": r, "Umax": ux, "Mmax": mx, "area_Umax": a["Umax"], "area_Mmax": a["Mmax"],
                     "ratio": ratio, "energy_ok": bool(ratio is not None and e["Mmax"] <= e["Umax"]),
                     "Mmax_over_Mstar": a["Mmax"] / a["Mstar"] if (a["Mmax"] and a["Mstar"]) else None,
                     "Umax_over_Ustar": a["Umax"] / a["Ustar"] if (a["Umax"] and a["Ustar"]) else None,
                     "pass": bool(ratio is not None and ratio <= 0.80 and e["Mmax"] <= e["Umax"])})
        for d in names:
            for s_ in splits:
                cid = sel[tg].get(f"Mw_ho_{d}_{s_}")
                if cid is None:
                    continue
                v = syss[cid][(d, s_)]
                k17.append({"target_lsb": r, "dataset": d, "split": s_, "cell": cid, "system_lsb": v, "over_target": v / r,
                            "e_w_signoff": dv[f"{tg}|Mw_ho_{d}_{s_}"][f"e_w|ho_{d}_{s_}"],
                            "area_over_Mstar": dv[f"{tg}|Mw_ho_{d}_{s_}"]["area_um2"] / a["Mstar"] if a["Mstar"] else None,
                            "pass": bool(v <= 1.10 * r)})
            for role in ("Ustar", "Mstar", "Umax"):
                cid = sel[tg].get(role)
                if cid is None:
                    continue
                for s_ in splits:
                    v = syss[cid][(d, s_)]
                    rep.append({"target_lsb": r, "role": role, "cell": cid, "dataset": d, "split": s_, "system_lsb": v,
                                "over_target": v / r})
    s4.write_csv(run / "k16a_maxlevel_safety.csv", k16a)
    s4.write_csv(run / "k16b_maxlevel_payoff.csv", k16b)
    s4.write_csv(run / "k17_heldout.csv", k17)
    s4.write_csv(run / "reported_per_split.csv", rep)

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
                k1.append({"cell": cid, "type": typ, "pred_lsb": pv, "sim_lsb": sim,
                           "pass": bool(abs(sim - pv) <= max(0.15 * pv, 0.02))})
        checks = {"R0g": all(v["pass"] for v in inst_st.get("R0g", {}).values()), "instrument_checks": inst_st["all_pass"],
                  "E5_C5": sys_chk["all_pass"], "units": units_d == units, "K1": all(x["pass"] for x in k1)}
    else:
        k1, checks = [], {}
    pvt_path = run / "pvt_selection.json"
    pvt = json.loads(pvt_path.read_text()) if pvt_path.exists() else None
    checks["R1k_ab"] = bool(cj["R1k"]["pass"])
    checks["R1k_c"] = bool(r1c <= 1e-12)
    checks["R1k_d"] = bool(pvt is not None and pvt["R1k_d"]["pass"])
    checks["R2k"] = bool(r2k <= 1e-12)
    checks["R3k"] = bool(r3k <= 0.02)
    gate = all(checks.values())
    pass_b = [x["target_lsb"] for x in k16b if x["pass"]]
    dec = {"checks": checks, "R1k_c_max_rel": r1c, "R2k_max_rel": r2k, "R3k_max_dev": r3k, "K1_new": k1, "K16b": k16b, "K18": k18,
           "K16a_failures": [(x["target_lsb"], x["scope"], round(x["over_target"], 3)) for x in k16a if not x["pass"]],
           "K17_failures": [(x["target_lsb"], x["dataset"], x["split"], x["cell"], round(x["over_target"], 3))
                            for x in k17 if not x["pass"]],
           "K19": pvt["K19"] if pvt else None}
    if gate:
        dec["decision_maxlevel_safe"] = "MAXLEVEL_SIGNOFF_SAFE" if not dec["K16a_failures"] else "MAXLEVEL_SIGNOFF_UNSAFE"
        dec["decision_maxlevel_payoff"] = ("MAXLEVEL_ADVANTAGE_" + "_".join(f"{x:g}" for x in pass_b)) if pass_b \
            else "MAXLEVEL_ADVANTAGE_NONE"
        dec["decision_heldout"] = "HELDOUT_SIGNOFF_HOLDS" if not dec["K17_failures"] else "HELDOUT_SIGNOFF_FAILS"
        dec["decision_clipping"] = "CLIPPED_LAW_HOLDS" if k18["pass"] else "CLIPPED_LAW_FAILS"
        dec["decision_trim"] = "ADVANTAGE_SURVIVES_BASELINE_TRIM" if pvt["K19"]["pass"] else "ADVANTAGE_NEEDS_BASELINE_CLIPPING"
    else:
        for k_ in ("maxlevel_safe", "maxlevel_payoff", "heldout", "clipping", "trim"):
            dec[f"decision_{k_}"] = "CHECKS_FAILED"
    write_json(run / "decision.json", s4.clean(dec), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "run_info_decide.json", info)
    log("decision: " + ", ".join(dec[f"decision_{k_}"] for k_ in ("maxlevel_safe", "maxlevel_payoff", "heldout",
                                                                  "clipping", "trim")) + f"; checks {checks}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    sub.add_parser("design")
    for name in ("instrument", "system"):
        p = sub.add_parser(name)
        p.add_argument("--run", required=True)
        p.add_argument("--smoke", action="store_true")
    for name in ("pvt", "decide"):
        p = sub.add_parser(name)
        p.add_argument("--run", required=True)
    args = ap.parse_args()
    if args.phase == "instrument":
        return s4g.phase_instrument(args)
    if args.phase == "system":
        return s4g.phase_system(args)
    return {"design": phase_design, "pvt": phase_pvt, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
