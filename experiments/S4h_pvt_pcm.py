"""S4h: robustness of the equal-divider cell design over process corners and temperature (both branches) and
against the PCM read nonlinearity at the supply node. Design model only (laws, residual, clipping with the
shared-data-line offset, inverter static energy), the S4g cost model and spaces for D <= 0.3 V.

Phases:
    python experiments/S4h_pvt_pcm.py init
    python experiments/S4h_pvt_pcm.py space --run results/S4h_<stamp> --points tt27,ssm40,...
    python experiments/S4h_pvt_pcm.py decide --run results/S4h_<stamp>

The 9 PVT spaces are independent; two `space` processes can run side by side on different points.
At tt, 27 C the space phase also evaluates the nonlinear PCM grid (E3a model) at the supply node.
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

import S4e_cell_system as s4e  # noqa: E402  (scaled-inverter resolver)
from E3b_upper_branch import e_rm1_sq  # noqa: E402
from pcm_acam.inverter import vy_star_sensitivity  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.law_predict import divider_sensitivity, pulldown_sensitivity  # noqa: E402
from pcm_acam.pcm_iv import predict_supply, v0_of_g  # noqa: E402
from pcm_acam.spice_iv import ngspice_version, run_netlist  # noqa: E402

s4c, s4b, s4, p0 = s4e.s4c, s4e.s4b, s4e.s4, s4e.p0
LSB, THETA, NODES2, TYPES2, CLIP_MAX = s4b.LSB, s4b.THETA, s4b.NODES2, s4b.TYPES2, s4b.CLIP_MAX
X_GRID = s4b.X_GRID
CFG_PATH = ROOT / "experiments" / "S4h_config.json"
TT = "tt27"
G_REF_US = 12.5


def pvt_tag(corner: str, temp: int) -> str:
    return f"{corner}{'m' if temp < 0 else ''}{abs(temp)}"


def parse_tag(tag: str):
    corner, rest = tag[:2], tag[2:]
    return corner, (-int(rest[1:]) if rest.startswith("m") else int(rest))


def nl_label(v0: float, beta: float) -> str:
    return f"v{v0:g}_b{beta:+g}"


# --------------------------------------------------------------------------------------------- configuration
def load_cfgs():
    cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
    r = cfg["reuse"]
    cfg4 = json.loads((ROOT / r["e4_config"]).read_text(encoding="utf-8"))
    e3b = s4e.add_inverters(json.loads((ROOT / r["e3b_config"]).read_text(encoding="utf-8")))
    p0cfg = json.loads((ROOT / r["p0_config"]).read_text(encoding="utf-8"))
    gcfg = json.loads((ROOT / r["s4g_config"]).read_text(encoding="utf-8"))
    return cfg, cfg4, e3b, p0cfg, gcfg


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), ROOT / "experiments" / "S4h_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k not in ("note", "s4g_run", "s4b_run", "models_tt")]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "pcm_iv",
                                                       "sky130_models")]
    sub = ROOT / cfg["models"]["subset_dir"]
    files += sorted(p for p in sub.iterdir() if p.is_file())
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def lib_of(cfg: dict, corner: str) -> Path:
    return ROOT / cfg["models"]["subset_dir"] / cfg["models"]["lib_pattern"].format(corner=corner)


# --------------------------------------------------------------------------------------------- cost model
class CellModelPVT(s4c.CellModelS4c):
    """S4g cost model with every SPICE simulation at one process corner and temperature."""

    def __init__(self, cfg4, e3b, p0cfg, log, lib: Path, temp: float):
        super().__init__(cfg4, e3b, p0cfg, log)
        self.lib = lib
        self.temp = float(temp)

    def pd(self, k: float) -> dict:
        if k not in self._pd:
            d = s4.pd_dict(k)
            self._pd[k] = pulldown_sensitivity(self.lib, d["device"], d["w_um"], d["l_um"], self.vdd,
                                               100e-9 * d["w_um"] / d["l_um"], self.sw, temp=self.temp)
            self.n_sweeps += 9
        return self._pd[k]

    def ys(self, inv: str, k: float) -> dict:
        if (inv, k) not in self._ys:
            d = s4.pd_dict(k)
            self._ys[(inv, k)] = vy_star_sensitivity(self.lib, s4.inv_dict(self.e3b, inv), d, self.vdd,
                                                     100e-9 * d["w_um"] / d["l_um"], self.sw, temp=self.temp)
            self.n_sweeps += 33
        return self._ys[(inv, k)]

    def lo_curves(self, w: float, l: float, k: float):
        key = (w, l, k)
        if key not in self._lo:
            _, _, self._lo[key] = divider_sensitivity(self.lib, "nfet_01v8", w, l, self.pd(k)["vsw_nom"], self.sw,
                                                      temp=self.temp, i_floor=1e-9)
            self.n_sweeps += 11
        return self._lo[key]

    def up_curves(self, w: float, l: float, inv: str, k: float):
        key = (w, l, inv, k)
        if key not in self._up:
            _, _, self._up[key] = divider_sensitivity(self.lib, "nfet_01v8", w, l, self.ys(inv, k)["vy_star_nom"],
                                                      self.sw, temp=self.temp, i_floor=1e-9)
            self.n_sweeps += 11
        return self._up[key]

    def inv_energy(self, inv: str, k: float, up_geom, d: float, node: str) -> float:
        """As S4b, with the netlist at this model's temperature."""
        key = (inv, k, tuple(up_geom), d, node)
        if key in self._einv:
            return self._einv[key]
        iv = self.e3b["circuit"]["inverters"][inv] if inv in self.e3b["circuit"]["inverters"] else s4.inv_dict(self.e3b, inv)
        vy = self.ys(inv, k)["vy_star_nom"]
        a = self.a["1y"]
        vsl = vy + (d if node == "dac_remap" else d / a)
        g = (self.g_lo + THETA * self.dg) * a
        w, l = up_geom
        lines = ["* upper branches with inverters", f'.include "{self.lib.resolve()}"', f"vdd vdd 0 {self.vdd:.9g}",
                 f"vsl sl 0 {vsl:.9g}", "vdl dl 0 0", f"vpr pr 0 {vy:.9g}",
                 f"xq pr dl 0 0 sky130_fd_pr__nfet_01v8 w={w:.6g} l={l:.6g}"]
        for i, gi in enumerate(g):
            lines += [f"r{i} sl y{i} {1e6 / gi:.9g}",
                      f"xd{i} y{i} dl 0 0 sky130_fd_pr__nfet_01v8 w={w:.6g} l={l:.6g}",
                      f"xp{i} z{i} y{i} vdd vdd sky130_fd_pr__{iv['p_dev']} w={iv['wp']:.6g} l={iv['lp']:.6g}",
                      f"xn{i} z{i} y{i} 0 0 sky130_fd_pr__{iv['n_dev']} w={iv['wn']:.6g} l={iv['ln']:.6g}"]
        lines += [f".temp {self.temp:.6g}", ".dc vdl 0 1.8 0.005", ".end"]
        vec = run_netlist("\n".join(lines) + "\n")
        self.n_inv_runs += 1
        vdl = vec["v(dl)"]
        i_pr = np.maximum.accumulate(np.abs(vec["i(vpr)"]))
        i_inv = -vec["i(vdd)"] / THETA.size
        gx = (self.g_lo + X_GRID * self.dg) * 1e-6 * d * (a if node == "dac_remap" else 1.0)
        v_x = np.interp(gx, i_pr + 1e-18 * np.arange(i_pr.size), vdl)
        e = float(np.mean(np.interp(v_x, vdl, i_inv))) * self.vdd * p0.T_SENSE_S * 1e15
        self._einv[key] = e
        return e


def occupancy(gcfg: dict) -> Dict[str, np.ndarray]:
    return {t: np.asarray(gcfg["occupancy"]["hist_all"][t], float) / float(np.sum(gcfg["occupancy"]["hist_all"][t]))
            for t in TYPES2}


def per_level(m: CellModelPVT, node: str, d: float, k: float, inv: str, geo) -> tuple:
    lo_p = np.asarray(m.lower(geo[0], geo[1], k, d)[node]["per_level"], float)
    up_p = np.asarray(m.upper(geo[0], geo[1], inv, k, d)[node]["per_level"], float)
    if node == "dac_remap":
        up_p = np.sqrt(up_p ** 2 + np.asarray(m.residual(tuple(geo), tuple(geo), inv, k, d, m.a["1y"]), float) ** 2)
    return lo_p, up_p


def errs(lo_p: np.ndarray, up_p: np.ndarray, occ) -> tuple:
    e_u = max(math.sqrt(float(np.mean(lo_p ** 2))), math.sqrt(float(np.mean(up_p ** 2))))
    e_w = max(math.sqrt(float(np.sum(occ["L6T"] * lo_p ** 2))), math.sqrt(float(np.sum(occ["UINV"] * up_p ** 2))))
    return e_u, e_w


# --------------------------------------------------------------------------------------------- nonlinear PCM
class Nonlinear:
    """Supply-node correction of the per-level mean square for a nonlinear PCM (E3a law, linear V_SL rule)."""

    def __init__(self, m: CellModelPVT, grid: List[tuple]):
        self.m, self.grid = m, grid
        self.g_us = m.g_lo + THETA * m.dg
        self._c: Dict[tuple, Dict[tuple, np.ndarray]] = {}

    def _delta(self, curves, sig: float, d: float) -> Dict[tuple, np.ndarray]:
        m, a = self.m, self.m.a["1y"]
        vt = d / a
        lin = np.asarray(predict_supply(curves, THETA, m.g_lo, m.g_hi, d, a, sig, vt,
                                        np.full(THETA.size, np.inf))["ms_x"])
        out = {}
        for v0r, beta in self.grid:
            v0t = v0_of_g(self.g_us, v0r, beta, G_REF_US)
            ms = np.asarray(predict_supply(curves, THETA, m.g_lo, m.g_hi, d, a, sig, vt, v0t)["ms_x"])
            out[(v0r, beta)] = LSB ** 2 * (ms - lin)
        return out

    def lower(self, geo, k: float, d: float):
        key = ("L", tuple(geo), k, d)
        if key not in self._c:
            self._c[key] = self._delta(self.m.lo_curves(geo[0], geo[1], k), self.m.pd(k)["sigma_delta"], d)
        return self._c[key]

    def upper(self, geo, inv: str, k: float, d: float):
        key = ("U", tuple(geo), inv, k, d)
        if key not in self._c:
            self._c[key] = self._delta(self.m.up_curves(geo[0], geo[1], inv, k), self.m.ys(inv, k)["sigma_delta"], d)
        return self._c[key]


# --------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg, *_ = load_cfgs()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    log = make_logger(run / "run.log")
    info = {"experiment": "S4h", "phase": "init", "smoke": args.smoke, "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(), "sha256": hashes(cfg)}
    write_json(run / "run_info_init.json", info)
    write_json(run / "config_used.json", cfg)
    # R0h: files shared with the earlier model subsets are byte-identical
    new = ROOT / cfg["models"]["subset_dir"]
    rows = []
    for old in (ROOT / "third_party/sky130_fd_pr_subset_e3b", ROOT / "third_party/sky130_fd_pr_subset_corners"):
        for p in sorted(old.iterdir()):
            if p.name == "MANIFEST.json" or (p.name.endswith(".lib.spice") and "corners" in str(old)):
                continue
            q = new / p.name
            rows.append({"old": str(p.relative_to(ROOT)), "same": bool(q.exists() and q.read_bytes() == p.read_bytes())})
    r0h = {"files": rows, "pass": all(r["same"] for r in rows)}
    write_json(run / "R0h.json", r0h, indent=1)
    log(f"R0h: {sum(r['same'] for r in rows)}/{len(rows)} identical -> {r0h['pass']}")
    print(run.relative_to(ROOT))
    return 0 if r0h["pass"] else 1


def phase_space(args) -> int:
    cfg, cfg4, e3b, p0cfg, gcfg = load_cfgs()
    run = ROOT / args.run
    occ = occupancy(gcfg)
    s4cfg = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())
    cs = s4cfg["cell_space"]
    geoms = [(w, l) for w in p0cfg["co_design_space_M"]["w_div_um"] for l in p0cfg["co_design_space_M"]["l_div_um"]]
    ks_u = [float(v) for v in json.loads((ROOT / cfg["reuse"]["s4b_run"] / "config_used.json").read_text())["designs"]["U"]
            .split("k in {")[1].split("}")[0].split(",")]
    dset = cfg["space"]["d_v"]
    set_u, set_m, ks_m = cfg["inverters"]["set_u"], cfg["inverters"]["set_m"], [float(k) for k in cs["pulldown_area_factor"]]
    if args.smoke:
        ks_u, set_u, set_m, ks_m, geoms, dset = ks_u[:2], set_u[:2], set_m[:2], ks_m[:1], geoms[:2], dset[-1:]
    grid = [(float(v), float(b)) for v in cfg["pcm_nonlinearity"]["grid"]["v0_ref_v"]
            for b in cfg["pcm_nonlinearity"]["grid"]["beta"]]
    for tag in args.points.split(","):
        corner, temp = parse_tag(tag)
        log = make_logger(run / f"space_{tag}.log")
        info = {"experiment": "S4h", "phase": "space", "point": tag, "smoke": args.smoke,
                "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
        t0 = time.time()
        m = CellModelPVT(cfg4, e3b, p0cfg, log, lib_of(cfg, corner), temp)
        nl = Nonlinear(m, grid) if tag == TT else None
        out: List[dict] = []

        def add(fam, node, d, k, inv, geo):
            ev = m.evaluate(node, d, k, inv, geo, geo)
            if ev is None:
                return
            p_l = float(m.clip_levels("L6T", geo, inv, k, d)[-1])
            pc, _ = m.clip_upper_offset(geo, geo, inv, k, d)
            clip = max(p_l, float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
            lo_p, up_p = per_level(m, node, d, k, inv, geo)
            e_u, e_w = errs(lo_p, up_p, occ)
            r = {"family": fam, "node": node, "d_v": d, "k": k, "inv": inv, "w": geo[0], "l": geo[1],
                 "area_um2": ev["area_um2"], "energy_fJ": ev["energy_fJ"], "e_cell": ev["e_cell"],
                 "e_unif_levels": e_u, "e_w": e_w, "p_clip_top_c": clip,
                 "v_sp_L6T": m.pd(k)["vsw_nom"], "v_sp_UINV": m.ys(inv, k)["vy_star_nom"]}
            if nl is not None:
                for g in grid:
                    if node == "supply":
                        lo_n = np.sqrt(np.maximum(lo_p ** 2 + nl.lower(geo, k, d)[g], 0.0))
                        up_n = np.sqrt(np.maximum(up_p ** 2 + nl.upper(geo, inv, k, d)[g], 0.0))
                        ec, ew = errs(lo_n, up_n, occ)
                    else:
                        ec, ew = ev["e_cell"], e_w
                    r[f"e_cell|{nl_label(*g)}"] = ec
                    r[f"e_w|{nl_label(*g)}"] = ew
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
            log(f"{tag}: D {d}: {len(out)} rows, {m.n_sweeps} sweeps ({time.time() - t0:.0f} s)")
        s4.write_csv(run / f"space_{tag}.csv", out)
        if nl is not None:
            # R2h: zero correction for the linear PCM; predict_supply (linear) equals the E3b upper supply law
            worst = 0.0
            n = 0
            for x in out:
                if x["node"] != "supply" or n >= 40:
                    continue
                n += 1
                geo, k, inv, d = (x["w"], x["l"]), x["k"], x["inv"], x["d_v"]
                a = m.a["1y"]
                sig = m.ys(inv, k)["sigma_delta"]
                lin = np.asarray(predict_supply(m.up_curves(geo[0], geo[1], inv, k), THETA, m.g_lo, m.g_hi, d, a, sig,
                                                d / a, np.full(THETA.size, np.inf))["ms_x"])
                ref = (m.g_lo / m.dg + THETA) ** 2 * e_rm1_sq(d, a, sig)
                worst = max(worst, float(np.max(np.abs(lin / ref - 1))))
            nl_inf = Nonlinear(m, [(math.inf, 0.0)])
            zero = max(float(np.max(np.abs(nl_inf.upper((x["w"], x["l"]), x["inv"], x["k"], x["d_v"])[(math.inf, 0.0)])))
                       for x in out[:40])
            r2h = {"rows": n, "max_rel_vs_e3b": worst, "max_abs_correction_linear": zero,
                   "pass": bool(worst <= 1e-9 and zero == 0.0)}
            write_json(run / "R2h.json", r2h, indent=1)
            log(f"R2h: {r2h}")
        info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                     "rows": len(out), "sweeps": m.n_sweeps, "lib": str(lib_of(cfg, corner).relative_to(ROOT)),
                     "temp_c": temp})
        write_json(run / f"run_info_space_{tag}.json", info)
        log(f"{tag}: done, {len(out)} rows ({time.time() - t0:.0f} s)")
    return 0


# --------------------------------------------------------------------------------------------- decide
def phase_decide(args) -> int:
    cfg, cfg4, e3b, p0cfg, gcfg = load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / "decide.log")
    info = {"experiment": "S4h", "phase": "decide", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg)}
    t0 = time.time()
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = [pvt_tag(c, t) for c in cfg["pvt"]["corners"] for t in cfg["pvt"]["temps_c"]]
    num = ("d_v", "k", "w", "l", "area_um2", "energy_fJ", "e_cell", "e_unif_levels", "e_w", "p_clip_top_c")

    def key(x) -> tuple:
        return (x["family"], x["node"], round(float(x["d_v"]), 6), round(float(x["k"]), 6), x["inv"],
                round(float(x["w"]), 6), round(float(x["l"]), 6))

    spaces: Dict[str, Dict[tuple, dict]] = {}
    for tg in tags:
        rows = list(csv.DictReader(open(run / f"space_{tg}.csv", encoding="utf-8")))
        for x in rows:
            for q in x:
                if q in num or q.startswith(("e_cell|", "e_w|")):
                    x[q] = float(x[q])
        spaces[tg] = {key(x): x for x in rows}
        log(f"{tg}: {len(rows)} rows")
    tt = spaces[TT]
    m = CellModelPVT(cfg4, e3b, p0cfg, log, lib_of(cfg, "tt"), 27)

    def energy2(x) -> float:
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

    def brief(x):
        if x is None:
            return None
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": [x["w"], x["l"]],
                "area_um2": x["area_um2"], "energy2_tt_fJ": x.get("energy2_fJ")}

    u_tt = [x for x in tt.values() if x["family"] == "U"]
    m_tt = [x for x in tt.values() if x["family"] == "M"]

    # R1h (a): the tt, 27 C space against S4g (D <= 0.3 V)
    g_rows = {}
    for fam, f in (("U", "s4g_ustar_space"), ("M", "s4g_mstar_space")):
        for r in csv.DictReader(open(ROOT / cfg["reuse"][f], encoding="utf-8")):
            if float(r["d_v"]) <= 0.3 + 1e-9:
                x = {"family": fam, "node": r["node"], "d_v": r["d_v"], "k": r["k"], "inv": r["inv"], "w": r["w"],
                     "l": r["l"]}
                g_rows[key(x)] = r
    worst = {"e_cell": 0.0, "e_w": 0.0, "p_clip_top_c": 0.0, "energy2_fJ": 0.0}
    missing = [k_ for k_ in g_rows if k_ not in tt] + [k_ for k_ in tt if k_ not in g_rows]
    n_e = 0
    for k_, r in g_rows.items():
        x = tt.get(k_)
        if x is None:
            continue
        for q in ("e_cell", "e_w", "p_clip_top_c"):
            a_, b_ = x[q], float(r[q])
            if not (math.isinf(a_) and math.isinf(b_)):
                worst[q] = max(worst[q], abs(a_ - b_))
        if r.get("energy2_fJ") not in ("", None):
            n_e += 1
            worst["energy2_fJ"] = max(worst["energy2_fJ"], abs(energy2(x) / float(r["energy2_fJ"]) - 1))
    r1h_a = {"rows_s4g": len(g_rows), "rows_tt": len(tt), "unmatched": len(missing), "energy_rows": n_e,
             "max_diff": worst, "pass": bool(not missing and max(worst.values()) <= 1e-9)}
    log(f"R1h (a): {r1h_a}")

    # tt designs (S4g rules, D <= 0.3 V)
    def select(u_rows, m_rows, e_key: str, w_key: str, r: float):
        g_ok = lambda x: x["p_clip_top_c"] <= CLIP_MAX  # noqa: E731
        u = smallest(u_rows, lambda x: x[e_key] <= 1.10 * guard[x["node"]] * r and g_ok(x))
        cap = energy2(u) if u else math.inf
        mm = smallest(m_rows, lambda x: x[e_key] <= guard[x["node"]] * r and g_ok(x), cap)
        mw = smallest(m_rows, lambda x: x[w_key] <= guard[x["node"]] * r and g_ok(x), cap)
        return u, mm, mw

    gsel = json.loads((ROOT / cfg["reuse"]["s4g_cells"]).read_text())["design_values"]
    tt_sel, r1h_b = {}, []
    for r in cfg["targets_lsb"]:
        tg = s4b.tag_of(r)
        u, mm, mw = select(u_tt, m_tt, "e_cell", "e_w", r)
        tt_sel[tg] = {"Ustar": u, "Mstar": mm, "Mstarw": mw}
        for role, x in tt_sel[tg].items():
            ref = gsel.get(f"{tg}|{role}")
            ok = (x is None and ref is None) or (x is not None and ref is not None
                                                  and abs(x["area_um2"] - ref["area_um2"]) <= 1e-9
                                                  and abs(x["e_cell"] - ref["e_cell"]) <= 1e-9)
            r1h_b.append({"target": r, "role": role, "s4g_cell": None if ref is None else ref["cell"], "pass": bool(ok)})
    r1h = {"a": r1h_a, "b": r1h_b, "pass": bool(r1h_a["pass"] and all(x["pass"] for x in r1h_b))}
    r2h = json.loads((run / "R2h.json").read_text())
    r0h = json.loads((run / "R0h.json").read_text())
    log(f"R1h (b): {[x['pass'] for x in r1h_b]}")

    # H1: tt designs over PVT
    pvt_rows, h1_fail = [], []
    for r in cfg["targets_lsb"]:
        tg = s4b.tag_of(r)
        for role in ("Ustar", "Mstar", "Mstarw"):
            x = tt_sel[tg][role]
            if x is None:
                continue
            slack = 1.10
            for p in tags:
                y = spaces[p].get(key(x))
                row = {"target_lsb": r, "role": role, "pvt": p, "feasible": y is not None}
                if y is not None:
                    row.update({"e_over_target": y["e_cell"] / (guard[y["node"]] * r),
                                "ew_over_target": y["e_w"] / (guard[y["node"]] * r), "clip": y["p_clip_top_c"]})
                pvt_rows.append(row)
                if role in ("Ustar", "Mstar") and (y is None or y["e_cell"] > slack * guard[y["node"]] * r
                                                   or y["p_clip_top_c"] > CLIP_MAX):
                    h1_fail.append({"target": r, "role": role, "pvt": p, **({k_: row[k_] for k_ in ("e_over_target", "clip")}
                                                                          if y is not None else {"infeasible": True})})
    s4.write_csv(run / "tt_designs_pvt.csv", pvt_rows)
    h1 = {"failures": h1_fail, "pass": not h1_fail}
    log(f"H1: {len(h1_fail)} failures")

    # worst-case aggregation over the 9 points
    agg = []
    for k_, x in tt.items():
        ys = [spaces[p].get(k_) for p in tags]
        if any(y is None for y in ys):
            continue
        z = dict(x)
        z["e_max"] = max(y["e_cell"] for y in ys)
        z["ew_max"] = max(y["e_w"] for y in ys)
        z["clip_max"] = max(y["p_clip_top_c"] for y in ys)
        z["worst_pvt"] = tags[int(np.argmax([y["e_cell"] for y in ys]))]
        agg.append(z)
    u_all = [x for x in agg if x["family"] == "U"]
    m_all = [x for x in agg if x["family"] == "M"]
    log(f"feasible at all points: U {len(u_all)}/{len(u_tt)}, M {len(m_all)}/{len(m_tt)}")

    def select_wc(r: float):
        u = smallest(u_all, lambda x: x["e_max"] <= 1.10 * guard[x["node"]] * r and x["clip_max"] <= CLIP_MAX)
        cap = energy2(u) if u else math.inf
        mm = smallest(m_all, lambda x: x["e_max"] <= guard[x["node"]] * r and x["clip_max"] <= CLIP_MAX, cap)
        mw = smallest(m_all, lambda x: x["ew_max"] <= guard[x["node"]] * r and x["clip_max"] <= CLIP_MAX, cap)
        return u, mm, mw

    wc_rows, h2_pass = [], []
    for r in cfg["targets_lsb"]:
        tg = s4b.tag_of(r)
        u, mm, mw = select_wc(r)
        ratio = mm["area_um2"] / u["area_um2"] if (u and mm) else None
        e_ok = bool(u and mm and energy2(mm) <= energy2(u))
        ok = bool(ratio is not None and ratio <= 0.80 and e_ok)
        if r >= 0.1 - 1e-9 and ok:
            h2_pass.append(r)
        row = {"target_lsb": r, "U_wc": brief(u), "M_wc": brief(mm), "Mw_wc": brief(mw), "area_ratio": ratio,
               "energy_ok": e_ok, "pass": ok,
               "U_wc_worst_pvt": u["worst_pvt"] if u else None, "M_wc_worst_pvt": mm["worst_pvt"] if mm else None,
               "U_wc_over_tt": (u["area_um2"] / tt_sel[tg]["Ustar"]["area_um2"]) if (u and tt_sel[tg]["Ustar"]) else None,
               "M_wc_over_tt": (mm["area_um2"] / tt_sel[tg]["Mstar"]["area_um2"]) if (mm and tt_sel[tg]["Mstar"]) else None,
               "Mw_wc_over_M_wc": (mw["area_um2"] / mm["area_um2"]) if (mw and mm) else None}
        wc_rows.append(row)
        log(f"wc r* {r}: ratio {ratio}, energy ok {e_ok}; U {brief(u)}; M {brief(mm)}; Mw {brief(mw)}")
    write_json(run / "wc_selection.json", s4.clean(wc_rows), indent=1)
    d_h2 = "PVT_ADVANTAGE_" + "_".join(f"{x:g}" for x in h2_pass) if h2_pass else "PVT_ADVANTAGE_NONE"

    # H3: nonlinear PCM at tt, 27 C
    grid = [(float(v), float(b)) for v in cfg["pcm_nonlinearity"]["grid"]["v0_ref_v"]
            for b in cfg["pcm_nonlinearity"]["grid"]["beta"]]
    nl_rows, h3_fail = [], []
    for g in grid:
        lab = nl_label(*g)
        for r in cfg["targets_lsb"]:
            u, mm, mw = select(u_tt, m_tt, f"e_cell|{lab}", f"e_w|{lab}", r)
            ratio = mm["area_um2"] / u["area_um2"] if (u and mm) else None
            e_ok = bool(u and mm and energy2(mm) <= energy2(u))
            ok = bool(ratio is not None and ratio <= 0.80 and e_ok)
            if r >= 0.1 - 1e-9 and not ok:
                h3_fail.append({"grid": lab, "target": r, "ratio": ratio, "energy_ok": e_ok})
            ustt = tt_sel[s4b.tag_of(r)]["Ustar"]
            nl_rows.append({"grid": lab, "v0_ref": g[0], "beta": g[1], "target_lsb": r, "U_nl": brief(u), "M_nl": brief(mm),
                            "Mw_nl": brief(mw), "area_ratio": ratio, "energy_ok": e_ok, "pass": ok,
                            "tt_Ustar_node": ustt["node"] if ustt else None,
                            "tt_Ustar_e_over_target": (ustt[f"e_cell|{lab}"] / (guard[ustt["node"]] * r)) if ustt else None})
        log(f"NL {lab}: " + "; ".join(f"{x['target_lsb']:g}: {x['area_ratio']}" for x in nl_rows[-4:]))
    write_json(run / "nl_selection.json", s4.clean(nl_rows), indent=1)
    miss = {}
    for x in nl_rows:
        if x["tt_Ustar_node"] == "supply" and x["tt_Ustar_e_over_target"] is not None and x["tt_Ustar_e_over_target"] > 1.10:
            miss.setdefault(x["target_lsb"], []).append(x["v0_ref"])
    h3 = {"failures": h3_fail, "pass": not h3_fail,
          "tt_Ustar_supply_misses_at_v0_ref_up_to": {f"{k_:g}": max(v) for k_, v in miss.items()}}
    d_h3 = "NL_ADVANTAGE_HOLDS" if not h3_fail else "NL_ADVANTAGE_FAILS"

    checks = {"R0h": r0h["pass"], "R1h": r1h["pass"], "R2h": r2h["pass"]}
    gate = all(checks.values())
    dec = {"checks": checks, "R1h": r1h, "R2h": r2h, "H1": h1, "H2_rows": wc_rows, "H3": h3,
           "tt_selection": {tg: {k_: brief(v) for k_, v in d_.items()} for tg, d_ in tt_sel.items()},
           "feasible_all_pvt": {"U": len(u_all), "U_tt": len(u_tt), "M": len(m_all), "M_tt": len(m_tt)},
           "decision_tt_signoff": ("TT_SIGNOFF_ROBUST" if h1["pass"] else "TT_SIGNOFF_NOT_ROBUST") if gate else "CHECKS_FAILED",
           "decision_pvt": d_h2 if gate else "CHECKS_FAILED",
           "decision_nonlinearity": d_h3 if gate else "CHECKS_FAILED"}
    write_json(run / "decision.json", s4.clean(dec), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "inverter_runs_tt": m.n_inv_runs})
    write_json(run / "run_info_decide.json", info)
    log(f"decision: {dec['decision_tt_signoff']}, {dec['decision_pvt']}, {dec['decision_nonlinearity']}; checks {checks}")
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
    args = ap.parse_args()
    return {"init": phase_init, "space": phase_space, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
