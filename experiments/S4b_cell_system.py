"""S4b: cell-level co-design of the 6T2M cell with a completed cost model, stronger baselines and paired confidence
bounds, evaluated with the E4/E5 machinery. Plan: experiments/S4b_config.json; protocol: experiments/S4b_protocol.md.

    python experiments/S4b_cell_system.py --phase design                       # creates results/S4b_<stamp>/
    python experiments/S4b_cell_system.py --phase instrument --run results/S4b_<stamp> [--smoke]
    python experiments/S4b_cell_system.py --phase system --run results/S4b_<stamp> [--smoke]
    python experiments/S4b_cell_system.py --phase decide --run results/S4b_<stamp>

The S4 cost model, instrument builder and checks are imported from experiments/S4_cell_system.py unchanged. Added
here: the static energy of the upper-branch inverter (one ngspice DC run per inverter, pull-down, upper divider, D
and node), the programmability (clipping) model, the B4 proxy designer, single-seed system jobs with stored
accumulators for the paired bootstrap, and per-level clipping counts.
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
from statistics import NormalDist
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4_cell_system as s4  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.law_predict import eps_sensitivities  # noqa: E402
from pcm_acam.spice_iv import MM_KEYS, ngspice_version, run_netlist  # noqa: E402

E4, E5, p0 = s4.E4, s4.E5, s4.p0
LSB, THETA, NODES2, TYPES2 = s4.LSB, s4.THETA, s4.NODES2, s4.TYPES2
PHI = NormalDist().cdf
G_MAX = 25.0
CLIP_MAX = 0.05
X_GRID = np.linspace(0.0, 1.0, 101)
S: Dict[str, object] = {}


# --------------------------------------------------------------------------------------------- configuration
def load_cfgs():
    cfg_path = ROOT / "experiments" / "S4b_config.json"
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    r = cfg["reuse"]
    cfg4 = json.loads((ROOT / r["e4_config"]).read_text(encoding="utf-8"))
    cfg5 = json.loads((ROOT / r["e5_config"]).read_text(encoding="utf-8"))
    e3b = json.loads((ROOT / r["e3b_config"]).read_text(encoding="utf-8"))
    p0cfg = json.loads((ROOT / r["p0_config"]).read_text(encoding="utf-8"))
    return cfg, cfg4, cfg5, e3b, p0cfg, cfg_path


def hashes(cfg: dict, cfg_path: Path) -> Dict[str, str]:
    files = [cfg_path, Path(__file__).resolve(), ROOT / "experiments" / "S4b_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k not in ("s4_run", "note")]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "row_model", "spice_iv",
                                                       "acam", "pcm_model", "trees")]
    files += [ROOT / "experiments" / "E3b_upper_branch.py"]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def tag_of(r: float) -> str:
    return f"r{int(round(r * 100)):03d}"


# --------------------------------------------------------------------------------------------- cost model
class CellModelS4b(s4.CellModelLaws):
    """S4 cost model plus the inverter static energy, the programmability model and the B4 proxy."""

    def __init__(self, cfg4, e3b, p0cfg, log):
        super().__init__(cfg4, e3b, p0cfg, log)
        self._einv: Dict[tuple, float] = {}
        self._clip: Dict[tuple, np.ndarray] = {}
        self._proxy: Dict[tuple, float] = {}
        self.n_inv_runs = 0
        self.k_b4: Dict[str, Dict[str, float]] = {}

    # ---- programmability
    def clip_levels(self, side: str, geom, inv: str, k: float, d: float) -> np.ndarray:
        """P_clip per threshold level for one branch (side L6T or UINV)."""
        key = (side, tuple(geom), inv if side == "UINV" else None, k, d)
        if key in self._clip:
            return self._clip[key]
        if side == "L6T":
            curves, sig = self.lo_curves(geom[0], geom[1], k), self.pd(k)["sigma_delta"]
        else:
            curves, sig = self.up_curves(geom[0], geom[1], inv, k), self.ys(inv, k)["sigma_delta"]
        g = self.g_lo + THETA * self.dg
        s = eps_sensitivities(curves, g * 1e-6 * d)
        sd = np.sqrt(sum(np.asarray(s[p]) ** 2 for p in MM_KEYS))
        lam = np.asarray(s["lambda"])
        delta = np.linspace(-6.0 * sig, 6.0 * sig, 2001)
        w = np.exp(-0.5 * (delta / sig) ** 2)
        w /= w.sum()
        out = np.empty(THETA.size)
        for i in range(THETA.size):
            c = math.log(G_MAX / g[i])
            p = np.ones_like(delta)
            ok = delta < d
            arg = c + lam[i] * delta[ok] + np.log(1.0 - delta[ok] / d)
            if sd[i] > 1e-12:
                p[ok] = 1.0 - ndtr(arg / sd[i])
            else:
                p[ok] = (arg < 0).astype(float)
            out[i] = float(np.sum(w * p))
        self._clip[key] = out
        return out

    # ---- inverter static energy
    def inv_energy(self, inv: str, k: float, up_geom, d: float, node: str) -> float:
        key = (inv, k, tuple(up_geom), d, node)
        if key in self._einv:
            return self._einv[key]
        iv = self.e3b["circuit"]["inverters"][inv]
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
        lines += [".dc vdl 0 1.8 0.005", ".end"]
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

    # ---- B4 proxy
    def proxy(self, side: str, geom, inv: str, k: float, d: float, node: str) -> float:
        key = (side, tuple(geom), inv if side == "UINV" else None, k, d, node)
        if key in self._proxy:
            return self._proxy[key]
        if node == "supply":
            sig = self.pd(k)["sigma_delta"] if side == "L6T" else self.ys(inv, k)["sigma_delta"]
            v = sig / d
        else:
            curves = self.lo_curves(geom[0], geom[1], k) if side == "L6T" else self.up_curves(geom[0], geom[1], inv, k)
            g = self.g_lo + THETA * self.dg
            s = eps_sensitivities(curves, g * 1e-6 * d)
            ms = (g / self.dg) ** 2 * sum(np.asarray(s[p]) ** 2 for p in MM_KEYS)
            v = float(LSB * np.sqrt(np.mean(ms)))
        self._proxy[key] = v
        return v

    def evaluate2(self, node, d, k, inv, lo_g, up_g, with_inv: bool = True) -> Optional[dict]:
        ev = self.evaluate(node, d, k, inv, lo_g, up_g)
        if ev is None:
            return None
        ev = dict(ev)
        cl, cu = self.clip_levels("L6T", lo_g, inv, k, d), self.clip_levels("UINV", up_g, inv, k, d)
        ev["p_clip_L6T"], ev["p_clip_UINV"] = float(cl[-1]), float(cu[-1])
        ev["p_clip_top"] = max(ev["p_clip_L6T"], ev["p_clip_UINV"])
        ev["e_inv_fJ"] = self.inv_energy(inv, k, up_g, d, node) if with_inv else math.nan
        ev["energy2_fJ"] = ev["energy_fJ"] + ev["e_inv_fJ"]
        if self.k_b4:
            ev["e_b4"] = max(self.k_b4[node]["L6T"] * self.proxy("L6T", lo_g, inv, k, d, node),
                             self.k_b4[node]["UINV"] * self.proxy("UINV", up_g, inv, k, d, node))
        return ev


def pick2(rows: List[dict], ok) -> Optional[dict]:
    c = [x for x in rows if ok(x)]
    return min(c, key=lambda x: (x["area_um2"], x["energy2_fJ"])) if c else None


def same_design(a: dict, b: dict) -> bool:
    return all(a[q] == b[q] for q in ("node", "d_v", "k", "inv", "lower", "upper"))


# --------------------------------------------------------------------------------------------- design phase
def phase_design(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    info = {"experiment": "S4b", "phase": "design", "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(), "sha256": hashes(cfg, cfg_path)}
    write_json(run / "run_info_design.json", info)
    write_json(run / "config_used.json", cfg)
    m = CellModelS4b(cfg4, e3b, p0cfg, log)
    s4cfg = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text(encoding="utf-8"))
    guard = s4cfg["cell_model"]["guards"]
    sp = p0cfg["co_design_space_M"]
    geoms = [(w, l) for w in sp["w_div_um"] for l in sp["l_div_um"]]
    cs = s4cfg["cell_space"]
    t0 = time.time()

    # R1, part 1: the P0 points (as S4)
    p0rows = list(csv.DictReader(open(ROOT / cfg["reuse"]["p0_design_table"], encoding="utf-8")))
    r1_p0 = []
    for (w, l, k, d) in ((0.84, 2.0, 1, 0.3), (0.84, 1.0, 1, 0.15), (0.42, 1.0, 1, 0.3)):
        ref = next(float(x["rms_lsb_1y"]) for x in p0rows if x["family"] == "M" and float(x["w_div_um"]) == w
                   and float(x["l_div_um"]) == l and float(x["pd_k"]) == k and float(x["d_v"]) == d
                   and x["node"] == "dac_remap")
        val = m.lower(w, l, k, d)["dac_remap"]["rms"]
        r1_p0.append({"point": f"{w}/{l} x{k} D{d}", "p0": ref, "s4b": val, "pass": bool(abs(val / ref - 1) <= 1e-4)})

    # B4 calibration on P1 from its S4 system values
    s4p1 = json.loads((ROOT / cfg["reuse"]["s4_p1_unclipped"]).read_text())
    p1g = (0.42, 0.15)
    for node in NODES2:
        m.k_b4[node] = {}
        for typ in TYPES2:
            sim = s4p1["rms"][f"{typ}|1y|{node}"]["rms_lsb"]
            m.k_b4[node][typ] = sim / m.proxy(typ, p1g, "INV_S", 1.0, 0.2, node)
    log(f"B4 calibration on P1: {m.k_b4}")

    # cell space
    rows: List[dict] = []
    n_total = 0
    for node in cs["node"]:
        for d in cs["d_v"]:
            for k in cs["pulldown_area_factor"]:
                for inv in cs["inverter"]:
                    for lo_g in geoms:
                        for up_g in geoms:
                            n_total += 1
                            ev = m.evaluate2(node, d, float(k), inv, lo_g, up_g)
                            if ev is not None:
                                rows.append(ev)
            log(f"cell space, node {node}, D {d}: {len(rows)} feasible so far ({time.time() - t0:.0f} s, "
                f"{m.n_inv_runs} inverter runs)")
    s4b_csv = [{**{k_: v for k_, v in r.items() if k_ not in ("lower", "upper")}, "lower_w": r["lower"][0],
                "lower_l": r["lower"][1], "upper_w": r["upper"][0], "upper_l": r["upper"][1]} for r in rows]
    s4.write_csv(run / "cell_space.csv", s4b_csv)

    # R1, part 2: the S4 cell space, U sweep and selections
    def rkey(r):
        return (r["node"], float(r["d_v"]), float(r["k"]), r["inv"], float(r["lower_w"]), float(r["lower_l"]),
                float(r["upper_w"]), float(r["upper_l"]))
    mine = {rkey(r): r for r in s4b_csv}
    worst, missing, n_cmp = 0.0, 0, 0
    for r in csv.DictReader(open(ROOT / cfg["reuse"]["s4_cell_space"], encoding="utf-8")):
        x = mine.get(rkey(r))
        n_cmp += 1
        if x is None:
            missing += 1
            continue
        for q in ("e_lo", "e_up", "res_rms", "e_up_tot", "e_cell", "e_naive", "area_um2", "energy_fJ"):
            a_, b_ = float(r[q]), float(x[q])
            worst = max(worst, abs(a_ - b_) / max(abs(a_), 1e-300))
    r1_space = {"compared": n_cmp, "missing": missing, "extra": len(mine) - (n_cmp - missing), "max_rel": worst,
                "pass": bool(missing == 0 and len(mine) == n_cmp and worst <= 1e-9)}
    log(f"R1 cell space: {r1_space}")

    # U sweep (fine grid)
    ks = [float(v) for v in cfg["designs"]["U"].split("k in {")[1].split("}")[0].split(",")]
    usweep = []
    for k in ks:
        geo = p0.pd_size(k)
        for node in NODES2:
            ev = m.evaluate2(node, 0.2, k, "INV_S", geo, geo)
            usweep.append({"k": k, "node": node, "feasible": ev is not None,
                           **({} if ev is None else {q: ev[q] for q in ("e_lo", "e_up", "res_rms", "e_up_tot", "e_cell",
                                                                         "area_um2", "energy_fJ", "e_inv_fJ",
                                                                         "energy2_fJ", "p_clip_L6T", "p_clip_UINV")}),
                           "_ev": ev})
        log(f"U sweep k {k:g} done")
    s4.write_csv(run / "u_sweep.csv", [{q: v for q, v in r.items() if q != "_ev"} for r in usweep])
    s4u = {(float(r["k"]), r["node"]): r for r in csv.DictReader(open(ROOT / cfg["reuse"]["s4_u_sweep"], encoding="utf-8"))}
    uw, umiss = 0.0, 0
    for (k, node), r in s4u.items():
        x = next((u for u in usweep if u["k"] == k and u["node"] == node), None)
        if x is None or x["feasible"] != (r["feasible"] == "True"):
            umiss += 1
            continue
        if x["feasible"]:
            for q in ("e_cell", "area_um2", "energy_fJ"):
                uw = max(uw, abs(float(r[q]) - x[q]) / abs(float(r[q])))
    r1_u = {"compared": len(s4u), "mismatch": umiss, "max_rel": uw, "pass": bool(umiss == 0 and uw <= 1e-9)}

    def select_u(r, grid):
        for k in sorted({x["k"] for x in grid}):
            ok = [x["_ev"] for x in grid if x["k"] == k and x["feasible"] and x["_ev"]["e_cell"] <= guard[x["node"]] * r]
            if ok:
                return min(ok, key=lambda e: e["e_cell"])
        return None

    # S4 selections under the S4 rules (coarse U grid, S4 energy, no programmability)
    s4cells = {c["id"]: c for c in json.loads((ROOT / cfg["reuse"]["s4_cells"]).read_text())["cells"]}
    s4grid = [u for u in usweep if (u["k"], u["node"]) in s4u]
    r1_sel = []
    for r in cfg["targets_lsb"]:
        u = select_u(r, s4grid)
        cap = u["energy_fJ"] if u else math.inf
        mm = s4.pick(rows, lambda x, r=r: x["e_cell"] <= guard[x["node"]] * r and x["energy_fJ"] <= cap)
        nn = s4.pick(rows, lambda x, r=r: x["e_naive"] <= guard[x["node"]] * r and x["energy_fJ"] <= cap)
        tg = tag_of(r)
        for role, ev in (("U", u), ("M", mm), ("N", nn)):
            ref = s4cells.get(f"{role}_{tg}") or (s4cells.get(f"M_{tg}") if role == "N" else None)
            ok = (ev is None and ref is None) or (ev is not None and ref is not None and same_design(ev, ref))
            r1_sel.append({"target": r, "role": role, "pass": bool(ok)})
    r1 = {"P0_points": r1_p0, "cell_space": r1_space, "u_sweep": r1_u, "selections": r1_sel,
          "pass": bool(all(x["pass"] for x in r1_p0) and r1_space["pass"] and r1_u["pass"]
                       and all(x["pass"] for x in r1_sel))}
    log(f"R1: {'pass' if r1['pass'] else 'FAIL'} (u {r1_u}; selections {[x['pass'] for x in r1_sel]})")

    # C_clip: the programmability model against the clipping measured in S4
    s4run = ROOT / cfg["reuse"]["s4_run"]
    distinct = ["M_r010", "M_r020", "U_r020", "U_r030", "P1", "P3"]
    hist = {cid: json.loads((s4run / "system" / cid / "unclipped.json").read_text())["hist"] for cid in distinct}
    cc = []
    for typ in TYPES2:
        top = np.max(np.asarray([hist[c][typ] for c in distinct], float), axis=0)
        for cid in distinct:
            c = s4cells[cid]
            geo = c["lower"] if typ == "L6T" else c["upper"]
            pred = m.clip_levels(typ, geo, c["inv"], float(c["k"]), float(c["d_v"]))
            for lev in (13, 14, 15):
                meas = 1.0 - hist[cid][typ][lev] / top[lev]
                ok = abs(pred[lev] - meas) <= max(0.03, 0.25 * meas)
                cc.append({"cell": cid, "type": typ, "level": lev, "predicted": float(pred[lev]), "measured_lb": meas,
                           "pass": bool(ok)})
    c_clip = {"rows": cc, "pass_fraction": float(np.mean([x["pass"] for x in cc])),
              "pass": bool(np.mean([x["pass"] for x in cc]) >= 0.8)}
    s4.write_csv(run / "clip_check_s4.csv", cc)
    log(f"C_clip: {c_clip['pass_fraction']:.3f} of {len(cc)} comparisons pass -> {'pass' if c_clip['pass'] else 'FAIL'}")

    # selections
    sel = {}
    cells: List[dict] = []
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        u = select_u(r, usweep)
        cap = u["energy2_fJ"] if u else math.inf
        base = lambda x: x["p_clip_top"] <= CLIP_MAX and x["energy2_fJ"] <= cap  # noqa: E731
        mm = pick2(rows, lambda x, r=r: x["e_cell"] <= guard[x["node"]] * r and base(x))
        nn = pick2(rows, lambda x, r=r: x["e_naive"] <= guard[x["node"]] * r and base(x))
        bb = pick2(rows, lambda x, r=r: x["e_b4"] <= guard[x["node"]] * r and base(x))
        sel[tg] = {}
        for role, ev in (("U", u), ("M", mm), ("N", nn), ("B4", bb)):
            if ev is None:
                log(f"r* {r}: no {role} design")
                sel[tg][role] = None
                continue
            dup = next((c for c in cells if same_design(c, ev)), None)
            if dup is None:
                cid = f"{role}_{tg}"
                cells.append({"id": cid, "role": role, "target_lsb": r, "node": ev["node"], "d_v": ev["d_v"],
                              "k": ev["k"], "inv": ev["inv"], "lower": ev["lower"], "upper": ev["upper"],
                              "energy2_fJ": ev["energy2_fJ"], "e_inv_fJ": ev["e_inv_fJ"],
                              "p_clip_L6T": ev["p_clip_L6T"], "p_clip_UINV": ev["p_clip_UINV"],
                              "e_b4": ev.get("e_b4")})
            else:
                cid = dup["id"]
            sel[tg][role] = cid
            log(f"r* {r} {role} -> {cid}: {ev['node']} D {ev['d_v']} pd x{ev['k']:g} {ev['inv']} lower {ev['lower']} "
                f"upper {ev['upper']}: error {ev['e_cell']:.3f} LSB (B4 proxy {ev.get('e_b4', math.nan):.3f}), "
                f"{ev['area_um2']:.2f} um2, {ev['energy2_fJ']:.0f} fJ (inverter {ev['e_inv_fJ']:.0f}), clip "
                f"{ev['p_clip_L6T']:.3f}/{ev['p_clip_UINV']:.3f}")
    for cid, geo in (("P1", (0.42, 0.15)), ("P3", (0.42, 4.0))):
        ev = m.evaluate2("dac_remap", 0.2, 1.0, "INV_S", geo, geo)
        cells.append({"id": cid, "role": "anchor", "target_lsb": None, "node": None, "d_v": 0.2, "k": 1.0,
                      "inv": "INV_S", "lower": list(geo), "upper": list(geo), "energy2_fJ": ev["energy2_fJ"],
                      "e_inv_fJ": ev["e_inv_fJ"], "p_clip_L6T": ev["p_clip_L6T"], "p_clip_UINV": ev["p_clip_UINV"]})
    described = []
    for c in cells:
        dsc = m.describe(c)
        for k_ in ("energy2_fJ", "e_inv_fJ", "p_clip_L6T", "p_clip_UINV", "e_b4"):
            if k_ in c:
                dsc[k_] = c[k_]
        dsc["clip_levels"] = {"L6T": m.clip_levels("L6T", c["lower"], c["inv"], c["k"], c["d_v"]).tolist(),
                              "UINV": m.clip_levels("UINV", c["upper"], c["inv"], c["k"], c["d_v"]).tolist()}
        dsc["energy2_by_node"] = {n: (m.evaluate2(n, c["d_v"], c["k"], c["inv"], tuple(c["lower"]), tuple(c["upper"])) or {})
                                  .get("energy2_fJ") for n in NODES2}
        described.append(dsc)
    write_json(run / "cells.json", s4.clean({
        "cells": described, "selection": sel, "R1": r1, "C_clip": c_clip, "k_b4": m.k_b4, "a": m.a,
        "n_cells_total": n_total, "n_cells_feasible": len(rows),
        "pd_sensitivity": {str(k_): v for k_, v in m._pd.items()},
        "vy_sensitivity": {f"{k_[0]}|{k_[1]:g}": v for k_, v in m._ys.items()}}), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    info["elapsed_s"] = round(time.time() - t0, 1)
    info["cells_json_sha256"] = sha256_file(run / "cells.json")
    write_json(run / "run_info_design.json", info)
    log(f"design phase done: {len(rows)} of {n_total} feasible; {len(cells)} cells; R1 {r1['pass']}; C_clip "
        f"{c_clip['pass']}; {info['elapsed_s']} s")
    return 0


# --------------------------------------------------------------------------------------------- instrument phase
def phase_instrument(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    out_dir = run / ("instrument_smoke" if args.smoke else "instrument")
    out_dir.mkdir(exist_ok=False)
    log = make_logger(out_dir / "run.log")
    info = {"experiment": "S4b", "phase": "instrument", "smoke": args.smoke,
            "start_jst": now_jst().isoformat(timespec="seconds"), "environment": environment_info(),
            "ngspice": ngspice_version(), "sha256": hashes(cfg, cfg_path), "cells_json_sha256": sha256_file(run / "cells.json")}
    write_json(out_dir / "run_info.json", info)
    cj = json.loads((run / "cells.json").read_text())
    cells = cj["cells"]
    n = cfg["smoke"]["n_instances"] if args.smoke else cfg4["pools"]["n_instances"]
    pdsens = {float(k_): v for k_, v in cj["pd_sensitivity"].items()}
    jobs = []
    for gid, g in s4.groups_of(cells).items():
        sig = {"L6T": pdsens[float(g["k"])]["sigma_delta"] * 1e3,
               "UINV": cj["vy_sensitivity"][f"{g['inv']}|{g['k']:g}"]["sigma_delta"] * 1e3}
        jobs.append((gid, g, n, out_dir, sig))
    jobs.sort(key=lambda j: (j[0] != s4.ANCHOR_GROUP, -len(j[1]["geoms"])))
    log(f"instrument phase: {len(jobs)} groups, {n} instances: " + "; ".join(
        f"{j[0]} ({len(j[1]['geoms'])} geometries, cells {[c['id'] for c in j[1]['cells']]})" for j in jobs))
    t0 = time.time()
    import multiprocessing as mp
    results = []
    with mp.get_context("fork").Pool(cfg["system"]["workers"]) as pool:
        for r in pool.imap_unordered(s4.build_group, jobs):
            results.append(r)
            log(f"group {r['group']} done ({time.time() - t0:.0f} s)")
    failed = [f for r in results for f in s4.instrument_pass(r, args.smoke)]
    status = {"groups": {r["group"]: {"instrument": r["instrument"], "sha256": r["instrument_sha256"], "cells": r["cells"],
                                      "R0": r["R0"]} for r in results}, "failed": failed, "all_pass": not failed}
    write_json(out_dir / "status.json", s4.clean(status), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "status": "complete" if not failed else "checks_failed"})
    write_json(out_dir / "run_info.json", info)
    log(f"instrument phase {'complete' if not failed else 'CHECK FAILURE: ' + '; '.join(failed)} ({info['elapsed_s']} s)")
    return 0 if not failed else 2


# --------------------------------------------------------------------------------------------- system phase
def job_levels(job) -> dict:
    """S4 unclipped statistics plus per-level counts of all bounds and of clipped bounds (condition unif)."""
    order, ds, ds_idx, split, seeds = job
    cfg4_d, cell, inst = S["cfg4"], S["cell"], S["inst"]
    theta, kind = E5.forest_bounds(ds, split, cfg4_d["bits"])
    n_pool = cfg4_d["pools"]["n_instances"]
    t0 = cfg4_d["pcm_model"]["t0"]
    acc: Dict[str, list] = {}
    hist = {kd: np.zeros(16, dtype=np.int64) for kd in (0, 1)}
    h_all = {kd: np.zeros(16, dtype=np.int64) for kd in (0, 1)}
    h_clip = {kd: np.zeros(16, dtype=np.int64) for kd in (0, 1)}
    counts = {kd: [0, 0] for kd in (0, 1)}
    lev = np.round(theta * 15).astype(int)
    for seed in seeds:
        _, idx = E4.forest_state(cfg4_d, ds_idx, split, seed, theta.size, n_pool)
        cm = E4.CellModel(inst, cfg4_d, cell["id"], "6T2M")
        g_t, clipped = cm.targets(theta, kind, idx)
        for kd in (0, 1):
            sel = kind == kd
            counts[kd][0] += int(sel.sum())
            counts[kd][1] += int((sel & clipped).sum())
            hist[kd] += np.bincount(lev[sel & ~clipped], minlength=16)
            h_all[kd] += np.bincount(lev[sel], minlength=16)
            h_clip[kd] += np.bincount(lev[sel & clipped], minlength=16)
        for tlab in ("1d", "30d", "1y"):
            a = E4.a_uniform(float(cfg4_d["times_inference_s"][tlab]), t0)
            for node in ("dac_remap", "supply", "ideal"):
                e = LSB * (cm.theta_eff(a * g_t, kind, idx, node, a) - theta)
                for kd in (0, 1):
                    ek = e[(kind == kd) & ~clipped]
                    big = np.abs(ek) > 15.0
                    a_ = acc.setdefault(f"{kd}|{tlab}|{node}", [0, 0, 0.0, 0.0])
                    a_[0] += int((~big).sum())
                    a_[1] += int(big.sum())
                    a_[2] += float(np.sum(ek[~big] ** 2))
                    a_[3] = max(a_[3], float(np.max(np.abs(ek[~big]))) if (~big).any() else 0.0)
    return {"order": order, "acc": acc, "hist": {kd: h.tolist() for kd, h in hist.items()},
            "h_all": {kd: h.tolist() for kd, h in h_all.items()}, "h_clip": {kd: h.tolist() for kd, h in h_clip.items()},
            "counts": counts}


def phase_system(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    inst_dir = run / ("instrument_smoke" if args.smoke else "instrument")
    out_dir = run / ("system_smoke" if args.smoke else "system")
    out_dir.mkdir(exist_ok=False)
    log = make_logger(out_dir / "run.log")
    st = json.loads((inst_dir / "status.json").read_text())
    info = {"experiment": "S4b", "phase": "system", "smoke": args.smoke, "start_jst": now_jst().isoformat(timespec="seconds"),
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
    # deterministic forest bounds, memoized so that single-seed jobs do not retrain the forests
    E5.forest_bounds = functools.lru_cache(maxsize=None)(E5.forest_bounds)
    cells = json.loads((run / "cells.json").read_text())["cells"]
    order_ids = ["P1", "P3"] + [c["id"] for c in cells if c["role"] not in ("anchor",)]
    by_id = {c["id"]: c for c in cells}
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
    for cid in order_ids:
        cell = by_id[cid]
        gid = cell["group"]
        if gid not in inst_cache:
            inst_cache.clear()
            inst_cache[gid] = E4.Instrument.load(inst_dir / st["groups"][gid]["instrument"])
        inst = inst_cache[gid]
        cfg4_d = s4.cell_cfg(cfg4, e3b, cell, n)
        cfg5_d = copy.deepcopy(cfg5)
        cfg5_d["designs"], cfg5_d["cell_sets"] = [cid], ["6T2M"]
        E5.G.clear()
        E5.G.update({"cfg4": cfg4_d, "cfg5": cfg5_d, "inst": inst})
        S.clear()
        S.update({"cfg4": cfg4_d, "cell": cell, "inst": inst})
        t0 = time.time()
        with mp.get_context("fork").Pool(cfg["system"]["workers"]) as pool:
            res = list(pool.imap_unordered(E5.job_e54, seed_jobs, chunksize=4))
            lv = list(pool.imap_unordered(job_levels, lvl_jobs))
        res.sort(key=lambda r: r["order"])
        sub = out_dir / cid
        sub.mkdir()
        c5_all[cid] = E5.post_e54(res, sub, args.smoke, log)["C5"]
        # per-unit accumulators [n, n_extreme, sum of squares without failures, n without failures]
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
    for cid in order_ids:
        rows += list(csv.DictReader(open(out_dir / cid / "e54_curves.csv", encoding="utf-8")))
    s4.write_csv(out_dir / "e54_curves_all.csv", rows)
    failed = [cid for cid, v in c5_all.items() if v.get("pass") is False]
    write_json(out_dir / "checks.json", s4.clean({"C5": c5_all, "failed": failed, "all_pass": not failed}), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t_all, 1),
                 "status": "complete" if not failed else "checks_failed"})
    write_json(out_dir / "run_info.json", info)
    log(f"system phase {'complete' if not failed else 'C5 FAILURE: ' + ', '.join(failed)} ({info['elapsed_s']} s)")
    return 0 if not failed else 2


# --------------------------------------------------------------------------------------------- decide phase
class Boot:
    """Paired stratified bootstrap over device seeds (same resampling weights for every cell)."""

    def __init__(self, units: List[list], reps: int, seed: int):
        strata: Dict[tuple, List[int]] = {}
        for i, (ds, sp_, sd) in enumerate(units):
            strata.setdefault((ds, sp_), []).append(i)
        rng = np.random.default_rng(seed)
        self.w = np.zeros((reps, len(units)))
        for idx in strata.values():
            draw = rng.integers(0, len(idx), size=(reps, len(idx)))
            for b in range(reps):
                np.add.at(self.w[b], np.asarray(idx)[draw[b]], 1.0)

    @staticmethod
    def load(sys_dir: Path, cid: str):
        z = np.load(sys_dir / cid / "per_unit.npz")
        order = z["units"]
        perm = np.argsort(order)
        return {k_: z["acc"][perm, j, :] for j, k_ in enumerate(z["keys"].tolist())}

    def rms(self, a: np.ndarray) -> np.ndarray:
        return np.sqrt((self.w @ a[:, 2]) / (self.w @ a[:, 3]))


def phase_decide(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    log = make_logger(run / "decide.log")
    cj = json.loads((run / "cells.json").read_text())
    cells = {c["id"]: c for c in cj["cells"]}
    sel = cj["selection"]
    inst_st = json.loads((run / "instrument" / "status.json").read_text())
    sys_dir = run / "system"
    sys_chk = json.loads((sys_dir / "checks.json").read_text())
    curves = list(csv.DictReader(open(sys_dir / "e54_curves_all.csv", encoding="utf-8")))
    cur = {(r["design"], r["type"], r["condition"], r["node"], r["time"]): r for r in curves}
    unc = {cid: json.loads((sys_dir / cid / "unclipped.json").read_text()) for cid in cells}
    out: Dict[str, object] = {}

    stored = list(csv.DictReader(open(ROOT / cfg["reuse"]["stored_e5_curves"], encoding="utf-8")))
    worst, n_cmp, n_mis = 0.0, 0, 0
    for r in stored:
        if r["design"] not in ("P1", "P3") or r["cell_set"] != "6T2M":
            continue
        x = cur.get((r["design"], r["type"], r["condition"], r["node"], r["time"]))
        n_cmp += 1
        if x is None or x["n"] != r["n"] or x["n_extreme"] != r["n_extreme"]:
            n_mis += 1
            continue
        worst = max(worst, abs(float(x["rms_noext_lsb"]) / float(r["rms_noext_lsb"]) - 1))
    out["R0b"] = {"compared": n_cmp, "count_mismatches": n_mis, "max_rel_rms_diff": worst,
                  "pass": bool(n_cmp > 0 and n_mis == 0 and worst <= 1e-6)}
    out["R0"] = inst_st["groups"][s4.ANCHOR_GROUP]["R0"]
    out["R1"] = {"pass": cj["R1"]["pass"]}
    out["C_clip"] = {"pass_fraction": cj["C_clip"]["pass_fraction"], "pass": cj["C_clip"]["pass"]}
    r2 = []
    for gid in inst_st["groups"]:
        gsum = json.loads((run / "instrument" / f"group_{gid}.json").read_text())
        for key, v in gsum["checks"]["C2"].items():
            if not key.endswith("/UINV"):
                continue
            cid = key.split("/")[0]
            levels = np.asarray([cells[cid]["residual_levels"][lab] for lab in ("1d", "30d", "1y")], float)
            e4v = v["shared_dl_residual_dac_remap_max_lsb"]
            if not np.all(np.isfinite(levels)):
                r2.append({"cell": cid, "e4_c2_max_lsb": e4v, "note": "input remap not feasible; not compared"})
                continue
            mine = float(np.max(np.abs(levels)))
            r2.append({"cell": cid, "design_phase_max_lsb": mine, "e4_c2_max_lsb": e4v, "diff": abs(mine - e4v),
                       "pass": bool(abs(mine - e4v) <= 0.002)})
    cmp_ = [x for x in r2 if "pass" in x]
    out["R2"] = {"cells": r2, "pass": bool(cmp_) and all(x["pass"] for x in cmp_)}
    out["instrument_checks"] = {"failed": inst_st["failed"], "pass": inst_st["all_pass"]}
    out["E5_C5"] = {"failed": sys_chk["failed"], "pass": sys_chk["all_pass"]}

    def node_of(cid):
        return cells[cid]["node"] or "dac_remap"

    def allb(cid, typ, cond="unif", node=None, t="1y"):
        return float(cur[(cid, typ, cond, node or node_of(cid), t)]["rms_noext_lsb"])

    # K1
    k1, ideal_worst = [], 0.0
    m_ids = {sel[t]["M"] for t in sel if sel[t]["M"]}
    for cid, c in cells.items():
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
    frac = float(np.mean([x["pass"] for x in k1]))
    m_ok = all(x["pass"] for x in k1 if x["cell"] in m_ids and x["chosen"])
    out["K1"] = {"rows": k1, "pass_fraction": frac, "M_chosen_all_pass": m_ok, "ideal_max_abs_lsb": ideal_worst,
                 "pass": bool(frac >= 0.9 and m_ok and ideal_worst <= 1e-9)}

    # K2
    k2 = []
    for r in cfg["targets_lsb"]:
        cid = sel[tag_of(r)]["M"]
        for typ in TYPES2:
            v = allb(cid, typ) if cid else math.nan
            k2.append({"target_lsb": r, "cell": cid, "type": typ, "all_bounds_lsb": v,
                       "unclipped_lsb": unc[cid]["rms"][f"{typ}|1y|{node_of(cid)}"]["rms_lsb"] if cid else math.nan,
                       "pass": bool(cid and v <= 1.10 * r)})
    out["K2"] = {"rows": k2, "pass": all(x["pass"] for x in k2)}

    # K3 with the paired bootstrap
    units = json.loads((sys_dir / "units.json").read_text())["units"]
    bt = Boot(units, cfg["bootstrap"]["replicates"], cfg["bootstrap"]["seed"])
    per = {cid: Boot.load(sys_dir, cid) for cid in cells}

    def key(cid, typ, cond, t, node):
        return f"{cid}|6T2M|{typ}|{cond}|{t}|{node}"

    k3 = []
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        mc, uc = sel[tg]["M"], sel[tg]["U"]
        if not (mc and uc):
            k3.append({"target_lsb": r, "M": mc, "U": uc, "pass": False, "note": "M or U missing"})
            continue
        em, eu = cells[mc][f"eval_{node_of(mc)}"], cells[uc][f"eval_{node_of(uc)}"]
        e2m, e2u = cells[mc]["energy2_by_node"][node_of(mc)], cells[uc]["energy2_by_node"][node_of(uc)]
        row = {"target_lsb": r, "M": mc, "U": uc, "area_M": em["area_um2"], "area_U": eu["area_um2"],
               "area_ratio": em["area_um2"] / eu["area_um2"], "energy2_M": e2m, "energy2_U": e2u}
        ok = row["area_ratio"] <= 0.80 and e2m <= e2u + 1e-9
        for typ in TYPES2:
            dm = bt.rms(per[mc][key(mc, typ, "all", "1y", node_of(mc))])
            du = bt.rms(per[uc][key(uc, typ, "all", "1y", node_of(uc))])
            diff = dm - du
            row[f"all_1y_{typ}_M"], row[f"all_1y_{typ}_U"] = allb(mc, typ, "all"), allb(uc, typ, "all")
            row[f"diff_{typ}_mean"] = row[f"all_1y_{typ}_M"] - row[f"all_1y_{typ}_U"]
            row[f"diff_{typ}_ci95"] = [float(np.percentile(diff, 2.5)), float(np.percentile(diff, 97.5))]
            ok &= row[f"diff_{typ}_ci95"][1] <= 0.02
        row["pass"] = bool(ok)
        k3.append(row)
    out["K3"] = {"rows": k3, "pass": all(x["pass"] for x in k3)}

    # K4 against B4
    k4 = []
    worse, better = False, False
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        mc, bc = sel[tg]["M"], sel[tg]["B4"]
        if not (mc and bc):
            k4.append({"target_lsb": r, "M": mc, "B4": bc, "note": "M or B4 missing"})
            continue
        am, ab = cells[mc][f"eval_{node_of(mc)}"]["area_um2"], cells[bc][f"eval_{node_of(bc)}"]["area_um2"]
        vb = {typ: allb(bc, typ) for typ in TYPES2}
        miss = any(v > 1.10 * r for v in vb.values())
        row = {"target_lsb": r, "M": mc, "B4": bc, "area_M": am, "area_B4": ab, "B4_all_bounds": vb, "B4_misses": miss,
               "B4_area_ge_1p2": ab >= 1.2 * am}
        worse |= miss or ab >= 1.2 * am
        better |= (not miss) and ab <= 0.9 * am
        k4.append(row)
    out["K4"] = {"rows": k4, "pass": bool(worse and not better)}

    # report: clipping per level (predicted vs measured), intervals with bootstrap intervals at 1.5 LSB
    clip_rows = []
    for cid, c in cells.items():
        for typ in TYPES2:
            ha, hc = np.asarray(unc[cid]["hist_all"][typ], float), np.asarray(unc[cid]["hist_clipped"][typ], float)
            for lev in (12, 13, 14, 15):
                clip_rows.append({"cell": cid, "type": typ, "level": lev, "predicted": c["clip_levels"][typ][lev],
                                  "measured": hc[lev] / ha[lev] if ha[lev] else math.nan, "n_bounds": int(ha[lev])})
    s4.write_csv(run / "clip_levels.csv", clip_rows)
    t_lab = list(cfg5["e54"]["times_s"].items())
    t_s = [float(v) for _, v in t_lab]
    iv_rows = []
    for cid, c in cells.items():
        for node in ("dac_remap", "supply", "ideal"):
            for b in (1.25, 1.5, 1.75):
                per_type = {}
                for typ in TYPES2:
                    v0 = float(cur[(cid, typ, "all", "t0", "t0")]["rms_noext_lsb"])
                    vals = [float(cur[(cid, typ, "all", node, lab)]["rms_noext_lsb"]) for lab, _ in t_lab]
                    status, tb = E5.time_to_budget(t_s, vals, v0, b)
                    per_type[typ] = (status, tb if status == "interpolated" else
                                     (0.0 if status.startswith(("exceeded", "<")) else math.inf))
                arr = min(t for _, t in per_type.values())
                row = {"cell": cid, "role": c["role"], "node": node, "chosen": node == node_of(cid), "budget_lsb": b,
                       "area_um2": s4.cell_area(c), "L6T_t_s": per_type["L6T"][1], "UINV_t_s": per_type["UINV"][1],
                       "array_t_s": arr}
                if b == 1.5 and node in (node_of(cid), "ideal"):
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
    passed = {k_: out[k_]["pass"] for k_ in ("R0b", "R1", "R2", "C_clip", "instrument_checks", "E5_C5", "K1", "K2",
                                             "K3", "K4")}
    passed["R0"] = bool(out["R0"] and out["R0"]["pass"])
    k3_by = {x["target_lsb"]: x["pass"] for x in k3}
    out["summary"] = passed
    if all(passed.values()):
        decision = "CONFIRMED"
    elif all(v for k_, v in passed.items() if k_ != "K3") and k3_by.get(0.1) and k3_by.get(0.2) and not k3_by.get(0.3):
        decision = "CONFIRMED_TIGHT"
    else:
        decision = "NOT CONFIRMED"
    out["decision"] = decision
    write_json(run / "decision.json", s4.clean(out), indent=1)
    log(f"decision: {decision}; {passed}; K3 by target {k3_by}")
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
