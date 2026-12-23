"""S4j: extended PVT sign-off of the equal-divider cell design. Skewed corners (sf, fs), supply voltage +-10 %,
energy at every point, PCM nonlinearity at every point (joint PVT x nonlinearity), and a Monte Carlo check of the
laws of both branches at the points that decide the worst-case designs.

Phases:
    python experiments/S4j_pvt_extended.py init
    python experiments/S4j_pvt_extended.py space --run results/S4j_<stamp> --points tt27,sf85,tt27_v162,...
    python experiments/S4j_pvt_extended.py decide --run results/S4j_<stamp>
    python experiments/S4j_pvt_extended.py mc --run results/S4j_<stamp>

The cost model, spaces (D <= 0.3 V) and rules are those of S4h; this code adds the supply voltage to the model
(nominal 1.8 V; the supply-headroom and bound limits scale as VDD - 0.05 V, i.e. 1.75 V at nominal) and evaluates the
E3a nonlinear correction at every point.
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

import S4h_pvt_pcm as h  # noqa: E402
from E3b_upper_branch import I_FLOOR, LSB_PER_X  # noqa: E402
from pcm_acam.branch_post import IVCurve, bound, g_of_x, switching_voltage  # noqa: E402
from pcm_acam.inverter import input_at_output, transfer  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import MM_KEYS, iv_sweep, ngspice_version  # noqa: E402

s4, s4b, s4c, p0 = h.s4, h.s4b, h.s4c, h.p0
LSB, THETA, NODES2, TYPES2, CLIP_MAX = h.LSB, h.THETA, h.NODES2, h.TYPES2, h.CLIP_MAX
CFG_PATH = ROOT / "experiments" / "S4j_config.json"
TT = "tt27"
V_MARGIN = 0.05


def parse_tag(tag: str):
    base, _, v = tag.partition("_v")
    corner, rest = base[:2], base[2:]
    temp = -int(rest[1:]) if rest.startswith("m") else int(rest)
    return corner, temp, (int(v) / 100.0 if v else None)


def all_tags(cfg: dict) -> List[str]:
    p = cfg["pvt"]
    out = [h.pvt_tag(c, t) for c in p["corners_correlated"] for t in p["temps_c"]]
    out += [h.pvt_tag(c, t) for c in p["corners_skewed"] for t in p["temps_c"]]
    out += [f"{b}_v{round(100 * v)}" for b in p["vdd_points"] for v in p["vdd_v"]]
    return out


def load_cfgs():
    cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
    _, cfg4, e3b, p0cfg, gcfg = h.load_cfgs()
    hcfg = json.loads((ROOT / cfg["reuse"]["s4h_config"]).read_text(encoding="utf-8"))
    return cfg, cfg4, e3b, p0cfg, gcfg, hcfg


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), ROOT / "experiments" / "S4j_protocol.md",
             ROOT / "experiments" / "S4j_build_models.py"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k != "note" and (ROOT / v).is_file()]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "pcm_iv",
                                                       "sky130_models", "io_utils")]
    sub = ROOT / cfg["models"]["subset_dir"]
    files += sorted(p for p in sub.iterdir() if p.is_file())
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def lib_of(cfg: dict, corner: str) -> Path:
    return ROOT / cfg["models"]["subset_dir"] / cfg["models"]["lib_pattern"].format(corner=corner)


class CellModelJ(h.CellModelPVT):
    """S4h model with an explicit supply voltage. At 1.8 V it is identical to S4h."""

    def __init__(self, cfg4, e3b, p0cfg, log, lib: Path, temp: float, vdd: Optional[float]):
        super().__init__(cfg4, e3b, p0cfg, log, lib, temp)
        if vdd is not None:
            self.vdd = float(vdd)
            self.sw = dict(self.sw, vg_stop=max(float(self.sw["vg_stop"]), self.vdd))
        self.head = self.vdd - V_MARGIN

    def lower(self, w, l, k, d):
        key = (w, l, k, d)
        if key in self._lower:
            return self._lower[key]
        pds = self.pd(k)
        vsw, sig = pds["vsw_nom"], pds["sigma_delta"]
        curves = self.lo_curves(w, l, k)
        nom = curves[0]
        b30 = float(bound(nom, np.array([30.0]), vsw + d, vsw)[0])
        m0 = bound(nom, g_of_x(self.xg, self.g_lo, self.g_hi), vsw + d, vsw)
        ok = bool(np.isfinite(b30) and b30 <= self.head and np.all(np.isfinite(m0[self.xg <= 1.0])))
        out = {"feasible": ok, "v_sp": vsw, "sigma_mV": 1e3 * sig, "bound_30uS_V": b30 if np.isfinite(b30) else None,
               "supply_headroom": bool(vsw + d / self.a["1y"] <= self.head)}
        if ok:
            pr = s4.predict(curves, THETA, self.g_lo, self.g_hi, d, self.a["1y"], sig)
            for node in NODES2:
                ms = np.asarray(pr["per_theta_ms_x"][f"pdk|{node}"])
                out[node] = {"rms": pr["rms_lsb"][f"pdk|{node}"], "per_level": (LSB * np.sqrt(ms)).tolist()}
        self._lower[key] = out
        return out

    def upper(self, w, l, inv, k, d):
        key = (w, l, inv, k, d)
        if key in self._upper:
            return self._upper[key]
        ys = self.ys(inv, k)
        vy, sig = ys["vy_star_nom"], ys["sigma_delta"]
        curves = self.up_curves(w, l, inv, k)
        b30 = float(bound(curves[0], np.array([30.0]), vy + d, vy)[0])
        ok = bool(np.isfinite(b30) and b30 <= self.head)
        out = {"feasible": ok, "v_sp": vy, "sigma_mV": 1e3 * sig, "bound_30uS_V": b30 if np.isfinite(b30) else None,
               "supply_headroom": bool(vy + d / self.a["1y"] <= self.head)}
        if ok:
            pr = s4.predict_upper(curves, THETA, self.g_lo, self.g_hi, d, self.a["1y"], sig)
            for node in NODES2:
                per = [s4.predict_upper(curves, THETA[i:i + 1], self.g_lo, self.g_hi, d, self.a["1y"], sig)[f"pdk|{node}"]
                       for i in range(THETA.size)]
                out[node] = {"rms": pr[f"pdk|{node}"], "per_level": per}
        self._upper[key] = out
        return out


def model_at(cfg, cfg4, e3b, p0cfg, log, tag: str) -> CellModelJ:
    corner, temp, vdd = parse_tag(tag)
    return CellModelJ(cfg4, e3b, p0cfg, log, lib_of(cfg, corner), temp, vdd)


def nl_grid(cfg: dict) -> List[tuple]:
    g = cfg["pcm_nonlinearity"]["grid"]
    return [(float(v), float(b)) for v in g["v0_ref_v"] for b in g["beta"]]


# --------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg, *_ = load_cfgs()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    log = make_logger(run / "run.log")
    write_json(run / "run_info_init.json", {"experiment": "S4j", "phase": "init", "smoke": args.smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg), "points": all_tags(cfg)})
    write_json(run / "config_used.json", cfg)
    new, old = ROOT / cfg["models"]["subset_dir"], ROOT / cfg["reuse"]["models_s4h"]
    rows = [{"file": p.name, "same": bool((new / p.name).exists() and (new / p.name).read_bytes() == p.read_bytes())}
            for p in sorted(old.iterdir()) if p.name != "MANIFEST.json"]
    r0 = {"files": rows, "pass": all(r["same"] for r in rows)}
    write_json(run / "R0j.json", r0, indent=1)
    log(f"R0j: {sum(r['same'] for r in rows)}/{len(rows)} identical -> {r0['pass']}; {len(all_tags(cfg))} points")
    print(run.relative_to(ROOT))
    return 0 if r0["pass"] else 1


def phase_space(args) -> int:
    cfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_cfgs()
    run = ROOT / args.run
    occ = h.occupancy(gcfg)
    cs = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_space"]
    geoms = [(w, l) for w in p0cfg["co_design_space_M"]["w_div_um"] for l in p0cfg["co_design_space_M"]["l_div_um"]]
    ks_u = [float(v) for v in json.loads((ROOT / cfg["reuse"]["s4b_run"] / "config_used.json").read_text())["designs"]["U"]
            .split("k in {")[1].split("}")[0].split(",")]
    dset, set_u, set_m = hcfg["space"]["d_v"], hcfg["inverters"]["set_u"], hcfg["inverters"]["set_m"]
    ks_m = [float(k) for k in cs["pulldown_area_factor"]]
    if args.smoke:
        ks_u, set_u, set_m, ks_m, geoms, dset = ks_u[:2], set_u[:2], set_m[:2], ks_m[:1], geoms[:2], dset[-1:]
    grid = nl_grid(cfg)
    for tag in args.points.split(","):
        log = make_logger(run / f"space_{tag}.log")
        info = {"experiment": "S4j", "phase": "space", "point": tag, "smoke": args.smoke,
                "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
        t0 = time.time()
        m = model_at(cfg, cfg4, e3b, p0cfg, log, tag)
        nl = h.Nonlinear(m, grid)
        out: List[dict] = []

        def add(fam, node, d, k, inv, geo):
            ev = m.evaluate(node, d, k, inv, geo, geo)
            if ev is None:
                return
            p_l = float(m.clip_levels("L6T", geo, inv, k, d)[-1])
            pc, _ = m.clip_upper_offset(geo, geo, inv, k, d)
            clip = max(p_l, float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
            lo_p, up_p = h.per_level(m, node, d, k, inv, geo)
            e_u, e_w = h.errs(lo_p, up_p, occ)
            r = {"family": fam, "node": node, "d_v": d, "k": k, "inv": inv, "w": geo[0], "l": geo[1],
                 "area_um2": ev["area_um2"], "energy_fJ": ev["energy_fJ"], "e_cell": ev["e_cell"],
                 "e_unif_levels": e_u, "e_w": e_w, "p_clip_top_c": clip,
                 "v_sp_L6T": m.pd(k)["vsw_nom"], "v_sp_UINV": m.ys(inv, k)["vy_star_nom"]}
            for g in grid:
                if node == "supply":
                    lo_n = np.sqrt(np.maximum(lo_p ** 2 + nl.lower(geo, k, d)[g], 0.0))
                    up_n = np.sqrt(np.maximum(up_p ** 2 + nl.upper(geo, inv, k, d)[g], 0.0))
                    ec, ew = h.errs(lo_n, up_n, occ)
                else:
                    ec, ew = ev["e_cell"], e_w
                r[f"e_cell|{h.nl_label(*g)}"] = ec
                r[f"e_w|{h.nl_label(*g)}"] = ew
            out.append(r)

        for d in dset:
            for k in ks_u:
                geo = p0.pd_size(k)
                for inv in set_u:
                    for node in NODES2:
                        add("U", node, d, k, inv, geo)
            for node in NODES2:
                for k in ks_m:
                    for inv in set_m:
                        for geo in geoms:
                            add("M", node, d, k, inv, geo)
            log(f"{tag}: D {d}: {len(out)} rows ({time.time() - t0:.0f} s)")
        s4.write_csv(run / f"space_{tag}.csv", out)
        info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                     "rows": len(out), "sweeps": m.n_sweeps, "vdd": m.vdd, "temp_c": m.temp,
                     "lib": str(m.lib.relative_to(ROOT))})
        write_json(run / f"run_info_space_{tag}.json", info)
        log(f"{tag}: done, {len(out)} rows ({time.time() - t0:.0f} s)")
    return 0


# --------------------------------------------------------------------------------------------- decide
NUM = ("d_v", "k", "w", "l", "area_um2", "energy_fJ", "e_cell", "e_unif_levels", "e_w", "p_clip_top_c",
       "v_sp_L6T", "v_sp_UINV")


def key_of(x) -> tuple:
    return (x["family"], x["node"], round(float(x["d_v"]), 6), round(float(x["k"]), 6), x["inv"],
            round(float(x["w"]), 6), round(float(x["l"]), 6))


def read_space(p: Path) -> Dict[tuple, dict]:
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    for x in rows:
        for q in list(x):
            if q in NUM or q.startswith(("e_cell|", "e_w|")):
                x[q] = float(x[q])
    return {key_of(x): x for x in rows}


def phase_decide(args) -> int:
    cfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / "decide.log")
    info = {"experiment": "S4j", "phase": "decide", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg)}
    t0 = time.time()
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = all_tags(cfg)
    sp = {tg: read_space(run / f"space_{tg}.csv") for tg in tags}
    tt = sp[TT]
    grid = nl_grid(cfg)
    labs = [h.nl_label(*g) for g in grid]

    # R1j: the 9 correlated points against S4h; nonlinear columns at tt27 against S4h
    hrun = ROOT / cfg["reuse"]["s4h_run"]
    worst, unmatched = 0.0, 0
    for tg in [h.pvt_tag(c, t) for c in cfg["pvt"]["corners_correlated"] for t in cfg["pvt"]["temps_c"]]:
        old = read_space(hrun / f"space_{tg}.csv")
        unmatched += len(set(old) ^ set(sp[tg]))
        cols = ["area_um2", "energy_fJ", "e_cell", "e_w", "p_clip_top_c", "v_sp_L6T", "v_sp_UINV"]
        if tg == TT:
            cols += [f"e_cell|{q}" for q in labs] + [f"e_w|{q}" for q in labs]
        for k_, x in old.items():
            y = sp[tg].get(k_)
            if y is None:
                continue
            for q in cols:
                a_, b_ = x[q], y[q]
                if not (math.isinf(a_) and math.isinf(b_)):
                    worst = max(worst, abs(a_ - b_))
    r1j = {"unmatched": unmatched, "max_abs_diff": worst, "pass": bool(unmatched == 0 and worst <= 1e-12)}
    log(f"R1j: {r1j}")

    # energy at every point (inverter energy at the point, V_Y* from the stored space row)
    models: Dict[str, CellModelJ] = {}

    def e_at(x, tg) -> float:
        y = sp[tg][key_of(x)]
        if "energy2_fJ" not in y:
            if tg not in models:
                models[tg] = model_at(cfg, cfg4, e3b, p0cfg, log, tg)
            m = models[tg]
            m._ys.setdefault((y["inv"], y["k"]), {"vy_star_nom": y["v_sp_UINV"]})
            y["energy2_fJ"] = y["energy_fJ"] + m.inv_energy(y["inv"], y["k"], (y["w"], y["l"]), y["d_v"], y["node"])
        return y["energy2_fJ"]

    def e_wc(x) -> float:
        if "e2_wc" not in x:
            x["e2_wc"] = max(e_at(x, tg) for tg in tags)
        return x["e2_wc"]

    def e_tt(x) -> float:
        return e_at(x, TT)

    def smallest(rows, ok, cap=math.inf, efun=e_wc):
        c = sorted([x for x in rows if ok(x)], key=lambda x: x["area_um2"])
        i = 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = [x for x in same if efun(x) <= cap]
            if good:
                return min(good, key=efun)
            i += len(same)
        return None

    def brief(x):
        if x is None:
            return None
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": [x["w"], x["l"]],
                "area_um2": x["area_um2"], "e_max_over_target": x.get("_eot"), "worst_pvt": x.get("worst_pvt"),
                "energy2_tt_fJ": sp[TT][key_of(x)].get("energy2_fJ"), "energy2_wc_fJ": x.get("e2_wc")}

    # tt designs (S4g rules, energy at tt) and their errors over the 25 points (J2)
    u_tt = [x for x in tt.values() if x["family"] == "U"]
    m_tt = [x for x in tt.values() if x["family"] == "M"]
    tt_sel = {}
    for r in cfg["targets_lsb"]:
        u = smallest(u_tt, lambda x, r=r: x["e_cell"] <= 1.10 * guard[x["node"]] * r and x["p_clip_top_c"] <= CLIP_MAX,
                     efun=e_tt)
        cap = e_tt(u) if u else math.inf
        mm = smallest(m_tt, lambda x, r=r: x["e_cell"] <= guard[x["node"]] * r and x["p_clip_top_c"] <= CLIP_MAX, cap,
                      efun=e_tt)
        tt_sel[r] = {"Ustar": u, "Mstar": mm}
    s4h_dec = json.loads((hrun / "decision.json").read_text())["tt_selection"]
    r1j_tt = all((tt_sel[r][role] is None) == (s4h_dec[s4b.tag_of(r)][role] is None)
                 and (tt_sel[r][role] is None or abs(tt_sel[r][role]["area_um2"] - s4h_dec[s4b.tag_of(r)][role]["area_um2"]) < 1e-9)
                 for r in cfg["targets_lsb"] for role in ("Ustar", "Mstar"))
    j2_rows, j2_fail = [], []
    for r in cfg["targets_lsb"]:
        for role, x in tt_sel[r].items():
            if x is None:
                continue
            for tg in tags:
                y = sp[tg].get(key_of(x))
                row = {"target_lsb": r, "role": role, "pvt": tg, "feasible": y is not None}
                if y is not None:
                    row.update({"e_over_target": y["e_cell"] / (guard[y["node"]] * r), "clip": y["p_clip_top_c"]})
                j2_rows.append(row)
                if y is None or y["e_cell"] > 1.10 * guard[y["node"]] * r or y["p_clip_top_c"] > CLIP_MAX:
                    j2_fail.append((r, role, tg))
    s4.write_csv(run / "tt_designs_pvt.csv", j2_rows)

    # worst case over the 25 points
    def aggregate(ecol: str, wcol: str, point_set: List[str]):
        agg = []
        for k_, x in tt.items():
            ys = [sp[tg].get(k_) for tg in point_set]
            if any(y is None for y in ys):
                continue
            z = dict(x)
            z["e_max"] = max(y[ecol] for y in ys)
            z["ew_max"] = max(y[wcol] for y in ys)
            z["clip_max"] = max(y["p_clip_top_c"] for y in ys)
            z["worst_pvt"] = point_set[int(np.argmax([y[ecol] for y in ys]))]
            agg.append(z)
        return agg

    def select_wc(agg, r, efun, weighted_u=False):
        uu = [x for x in agg if x["family"] == "U"]
        mm_ = [x for x in agg if x["family"] == "M"]
        ue = "ew_max" if weighted_u else "e_max"
        u = smallest(uu, lambda x: x[ue] <= 1.10 * guard[x["node"]] * r and x["clip_max"] <= CLIP_MAX, efun=efun)
        cap = efun(u) if u else math.inf
        m = smallest(mm_, lambda x: x["e_max"] <= guard[x["node"]] * r and x["clip_max"] <= CLIP_MAX, cap, efun=efun)
        mw = smallest(mm_, lambda x: x["ew_max"] <= guard[x["node"]] * r and x["clip_max"] <= CLIP_MAX, cap, efun=efun)
        for x in (u, m, mw):
            if x is not None:
                x["_eot"] = x["e_max"] / (guard[x["node"]] * r)
        return u, m, mw

    def judge(u, m, efun):
        ratio = m["area_um2"] / u["area_um2"] if (u and m) else None
        e_ok = bool(u and m and efun(m) <= efun(u))
        return ratio, e_ok, bool(ratio is not None and ratio <= 0.80 and e_ok)

    agg_lin = aggregate("e_cell", "e_w", tags)
    log(f"feasible at all 25 points: U {sum(x['family'] == 'U' for x in agg_lin)}, M {sum(x['family'] == 'M' for x in agg_lin)}")
    j3_rows, j3_pass = [], []
    variants = {"main": (tags, e_wc, False), "energy_tt": (tags, e_tt, False), "weighted_both": (tags, e_wc, True)}
    agg_cache = {"main": agg_lin, "energy_tt": agg_lin, "weighted_both": agg_lin}
    for r in cfg["targets_lsb"]:
        for vname, (pts, efun, wu) in variants.items():
            u, m, mw = select_wc(agg_cache[vname], r, efun, wu)
            mm_ = mw if vname == "weighted_both" else m
            ratio, e_ok, ok = judge(u, mm_, efun)
            j3_rows.append({"target_lsb": r, "variant": vname, "U": brief(u), "M": brief(mm_), "Mw": brief(mw),
                            "area_ratio": ratio, "energy_ok": e_ok, "pass": ok})
            if vname == "main" and r >= 0.1 - 1e-9 and ok:
                j3_pass.append(r)
            log(f"J3 {vname} r* {r}: ratio {ratio}, energy ok {e_ok}; U {brief(u)}; M {brief(mm_)}")
    write_json(run / "wc_selection.json", s4.clean(j3_rows), indent=1)

    # J4: joint PVT x PCM nonlinearity
    j4_rows, j4_fail = [], []
    for g in grid:
        lab = h.nl_label(*g)
        agg = aggregate(f"e_cell|{lab}", f"e_w|{lab}", tags)
        for r in cfg["targets_lsb"]:
            u, m, mw = select_wc(agg, r, e_wc)
            ratio, e_ok, ok = judge(u, m, e_wc)
            j4_rows.append({"grid": lab, "target_lsb": r, "U": brief(u), "M": brief(m), "Mw": brief(mw),
                            "area_ratio": ratio, "energy_ok": e_ok, "pass": ok})
            if r >= 0.1 - 1e-9 and not ok:
                j4_fail.append({"grid": lab, "target": r, "ratio": ratio, "energy_ok": e_ok})
        log(f"J4 {lab}: " + "; ".join(f"{x['target_lsb']:g}: {x['area_ratio']}" for x in j4_rows[-len(cfg['targets_lsb']):]))
    write_json(run / "joint_selection.json", s4.clean(j4_rows), indent=1)

    checks = {"R0j": json.loads((run / "R0j.json").read_text())["pass"], "R1j": r1j["pass"], "R1j_tt_designs": bool(r1j_tt)}
    gate = all(checks.values())
    dec = {"checks": checks, "R1j": r1j, "J2_failures": j2_fail, "J3": j3_rows, "J4_failures": j4_fail,
           "tt_selection": {f"{r:g}": {k_: brief(v) for k_, v in d_.items()} for r, d_ in tt_sel.items()},
           "decision_tt_signoff": ("TT_SIGNOFF_ROBUST" if not j2_fail else "TT_SIGNOFF_NOT_ROBUST") if gate else "CHECKS_FAILED",
           "decision_pvt": ("EXT_PVT_ADVANTAGE_" + "_".join(f"{x:g}" for x in j3_pass) if j3_pass else "EXT_PVT_ADVANTAGE_NONE")
           if gate else "CHECKS_FAILED",
           "decision_joint": ("JOINT_ADVANTAGE_HOLDS" if not j4_fail else "JOINT_ADVANTAGE_FAILS") if gate else "CHECKS_FAILED"}
    write_json(run / "decision_design.json", s4.clean(dec), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "inverter_runs": sum(m.n_inv_runs for m in models.values())})
    write_json(run / "run_info_decide.json", info)
    log(f"decision: {dec['decision_tt_signoff']}, {dec['decision_pvt']}, {dec['decision_joint']}; checks {checks}")
    return 0


# --------------------------------------------------------------------------------------------- Monte Carlo
def mc_branch(m: CellModelJ, branch: str, x: dict, n: int, seed: list) -> dict:
    """Monte Carlo of one branch of an equal-divider cell at the model's corner, temperature and VDD (E3b procedure,
    setting pdk: divider, pull-down and inverter mismatched). Returns the rms bound error over instances and levels
    (1 y, at the cell's node) and the law value of the same branch (no shared-data-line residual)."""
    rng = np.random.default_rng(seed)
    draws = {k_: rng.standard_normal((n, 4)) for k_ in ("div", "pd", "invn", "invp")}
    mm = {k_: [{q: float(v) for q, v in zip(MM_KEYS, r)} for r in z] for k_, z in draws.items()}
    sw = m.sw
    pdd = s4.pd_dict(x["k"])
    i_sw = 100e-9 * pdd["w_um"] / pdd["l_um"]
    vg, cur = iv_sweep(m.lib, pdd["device"], pdd["w_um"], pdd["l_um"], [m.vdd] * (n + 1), [None] + mm["pd"],
                       sw["vg_start"], sw["vg_stop"], sw["vg_step"], temp=m.temp)
    vsw = np.array([switching_voltage(vg, cur[k_], i_sw) for k_ in range(n + 1)])
    if branch == "lower":
        vsp = vsw
        law = m.lower(x["w"], x["l"], x["k"], x["d_v"])[x["node"]]["per_level"]
        nom_check = abs(vsp[0] - m.pd(x["k"])["vsw_nom"])
    else:
        inv = s4.inv_dict(m.e3b, x["inv"])
        y, z = transfer(m.lib, inv, [None] + mm["invn"], [None] + mm["invp"], m.vdd, sw, temp=m.temp)
        vsp = np.array([input_at_output(y, z[k_], vsw[k_]) for k_ in range(n + 1)])
        law = m.upper(x["w"], x["l"], x["inv"], x["k"], x["d_v"])[x["node"]]["per_level"]
        nom_check = abs(vsp[0] - m.ys(x["inv"], x["k"])["vy_star_nom"])
    vg_d, cur_d = iv_sweep(m.lib, "nfet_01v8", x["w"], x["l"], list(vsp), [None] + mm["div"],
                           sw["vg_start"], sw["vg_stop"], sw["vg_step"], temp=m.temp)
    cv = [IVCurve.from_arrays(vg_d, cur_d[k_], I_FLOOR) for k_ in range(n + 1)]
    nom = cv[0]
    d, a = x["d_v"], m.a["1y"]
    g_t = g_of_x(THETA, m.g_lo, m.g_hi)
    v_sl = vsp[0] + d
    b_target = bound(nom, g_t, v_sl, vsp[0])
    i_prog = np.vstack([cv[k_].i_at(b_target) for k_ in range(1, n + 1)])
    vs = vsp[1:]
    if x["node"] == "dac_remap":
        cn, a_map = a * i_prog, a
    else:
        cn, a_map = a * i_prog * ((vsp[0] + d / a - vs) / (v_sl - vs))[:, None], 1.0
    b = np.vstack([cv[k_ + 1].v_at(cn[k_]) for k_ in range(n)])
    e = LSB_PER_X * ((nom.i_at(b) / (a_map * d) * 1e6 - m.g_lo) / m.dg - THETA[None, :])
    valid = np.isfinite(e)
    sim = float(np.sqrt(np.mean(e[valid] ** 2)))
    pred = float(np.sqrt(np.mean(np.asarray(law) ** 2)))
    return {"branch": branch, "sim_rms_lsb": sim, "pred_rms_lsb": pred, "rel": pred / sim - 1,
            "invalid_frac": 1 - float(np.mean(valid)), "nominal_vsp_diff_V": float(nom_check),
            "pass": bool(abs(pred - sim) <= max(0.15 * sim, 0.02))}


def phase_mc(args) -> int:
    cfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / "mc.log")
    info = {"experiment": "S4j", "phase": "mc", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg)}
    dec = json.loads((run / "decision_design.json").read_text())
    mcfg = cfg["monte_carlo"]
    cells = {}
    for row in dec["J3"]:
        if row["variant"] != "main":
            continue
        for role in ("U", "M"):
            b_ = row[role]
            if b_ is None:
                continue
            k_ = (b_["node"], b_["d_v"], b_["k"], b_["inv"], tuple(b_["div"]))
            cells.setdefault(k_, {"pvt": {TT, b_["worst_pvt"]}, "roles": []})
            cells[k_]["pvt"].add(b_["worst_pvt"])
            cells[k_]["roles"].append(f"{role}_wc({row['target_lsb']:g})")
    out, fails = [], []
    for i, (k_, c) in enumerate(sorted(cells.items(), key=lambda kv: str(kv[0]))):
        node, d, kk, inv, div = k_
        x = {"node": node, "d_v": d, "k": kk, "inv": inv, "w": div[0], "l": div[1]}
        for tg in sorted(c["pvt"]):
            m = model_at(cfg, cfg4, e3b, p0cfg, log, tg)
            for j, branch in enumerate(("lower", "upper")):
                t0 = time.time()
                n = mcfg["smoke_n"] if args.smoke else mcfg["n_instances"]
                r = mc_branch(m, branch, x, n, [mcfg["base_seed"], i, j, all_tags(cfg).index(tg)])
                r.update({"cell": f"{node}|D{d:g}|k{kk:g}|{inv}|{div[0]:g}/{div[1]:g}", "roles": c["roles"], "pvt": tg,
                          "n": n, "elapsed_s": round(time.time() - t0, 1)})
                out.append(r)
                ok = r["pass"] and r["invalid_frac"] <= 0.01 and r["nominal_vsp_diff_V"] <= 1e-6
                if not ok:
                    fails.append((r["cell"], tg, branch))
                log(f"{r['cell']} {tg} {branch}: sim {r['sim_rms_lsb']:.4f} pred {r['pred_rms_lsb']:.4f} "
                    f"({100 * r['rel']:+.1f} %), invalid {r['invalid_frac']:.3f}, nominal {r['nominal_vsp_diff_V']:.1e} V "
                    f"({r['elapsed_s']} s)")
    s4.write_csv(run / ("mc_smoke.csv" if args.smoke else "mc.csv"), out)
    if not args.smoke:
        dec["J1"] = {"rows": len(out), "failures": fails, "pass": not fails}
        dec["decision_laws_pvt"] = ("LAWS_HOLD_AT_PVT" if not fails else "LAWS_FAIL_AT_PVT") if all(dec["checks"].values()) \
            else "CHECKS_FAILED"
        write_json(run / "decision.json", dec, indent=1)
        log(f"J1: {len(out) - len(fails)} of {len(out)} pass -> {dec['decision_laws_pvt']}")
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / ("run_info_mc_smoke.json" if args.smoke else "run_info_mc.json"), info)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    b = sub.add_parser("space")
    b.add_argument("--run", required=True)
    b.add_argument("--points", required=True)
    b.add_argument("--smoke", action="store_true")
    c = sub.add_parser("decide")
    c.add_argument("--run", required=True)
    e = sub.add_parser("mc")
    e.add_argument("--run", required=True)
    e.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    return {"init": phase_init, "space": phase_space, "decide": phase_decide, "mc": phase_mc}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
