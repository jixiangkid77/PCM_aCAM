"""S4: cell-level re-exposure-aware co-design of the 6T2M cell (shared data line) and its system-level evaluation.

Frozen plan: experiments/S4_config.json (written description: experiments/S4_protocol.md).

    python experiments/S4_cell_system.py --phase design
    python experiments/S4_cell_system.py --phase instrument --run results/S4_<stamp> [--smoke]
    python experiments/S4_cell_system.py --phase system --run results/S4_<stamp> [--smoke]
    python experiments/S4_cell_system.py --phase decide --run results/S4_<stamp>

The design phase writes results/S4_<stamp>/ (cells.json, cell_space.csv, u_sweep.csv); the instrument phase writes
instrument[_smoke]/ inside it, the system phase system[_smoke]/, the decide phase decision.json and tables.md.
E4 (instrument, checks, cell model) and E5.4 (bound errors versus time) are imported unchanged; this script only
supplies per-cell copies of the E4 configuration and composes cells from divider pools.
"""

from __future__ import annotations

import argparse
import copy
import csv
import importlib.util
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

from pcm_acam.branch_post import bound, g_of_x  # noqa: E402
from pcm_acam.inverter import vy_star_sensitivity  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.law_predict import divider_sensitivity, predict, pulldown_sensitivity  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402
import P0_codesign_probe as p0  # noqa: E402
from E3b_upper_branch import predict_upper  # noqa: E402

_spec = importlib.util.spec_from_file_location("e5_reliability_cost", ROOT / "experiments" / "E5_reliability_cost.py")
E5 = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = E5    # so that the worker processes can unpickle job_e54 by reference
_spec.loader.exec_module(E5)
E4 = E5.E4                      # the E4 module object that E5.4 itself uses

LSB = 15.0
THETA = np.arange(16) / 15.0
NODES2 = ("dac_remap", "supply")
TYPES2 = ("L6T", "UINV")
ANCHOR_GROUP = "k1_INV_S"
YEAR_S = 31536000.0
S: Dict[str, object] = {}       # state for the worker processes of the added unclipped job (set before forking)


# --------------------------------------------------------------------------------------------- configuration
def load_cfgs() -> Tuple[dict, dict, dict, dict, dict, Path]:
    cfg_path = ROOT / "experiments" / "S4_config.json"
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    r = cfg["reuse"]
    cfg4 = json.loads((ROOT / r["e4_config"]).read_text(encoding="utf-8"))
    cfg5 = json.loads((ROOT / r["e5_config"]).read_text(encoding="utf-8"))
    e3b = json.loads((ROOT / r["e3b_config"]).read_text(encoding="utf-8"))
    p0cfg = json.loads((ROOT / r["p0_config"]).read_text(encoding="utf-8"))
    return cfg, cfg4, cfg5, e3b, p0cfg, cfg_path


def hashes(cfg: dict, cfg_path: Path) -> Dict[str, str]:
    files = [cfg_path, Path(__file__).resolve(), ROOT / "experiments" / "S4_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k.endswith(("config", "script", "curves", "table"))
              or k == "stored_e4_instrument"]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "row_model", "spice_iv",
                                                       "acam", "pcm_model", "trees")]
    files += [ROOT / "experiments" / "E3b_upper_branch.py"]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def gkey(w: float, l: float) -> str:
    return f"W{w:g}_L{l:g}".replace(".", "p")


def group_of(k: float, inv: str) -> str:
    return f"k{k:g}_{inv}"


def pd_dict(k: float) -> dict:
    w, l = p0.pd_size(k)
    return {"device": "nfet_01v8_lvt", "w_um": w, "l_um": l}


def inv_dict(e3b: dict, name: str) -> dict:
    d = {"name": name}
    d.update({k: v for k, v in e3b["circuit"]["inverters"][name].items() if k != "note"})
    return d


def cell_cfg(cfg4: dict, e3b: dict, cell: dict, n_inst: int) -> dict:
    """E4 configuration of one cell: its pull-down, inverter and D; cell set 6T2M only; pool size of the instrument."""
    c = copy.deepcopy(cfg4)
    c["circuit"]["pulldown"] = pd_dict(cell["k"])
    c["circuit"]["inverter"] = inv_dict(e3b, cell["inv"])
    c["circuit"]["d_v"] = cell["d_v"]
    c["cell_sets"] = {"6T2M": cfg4["cell_sets"]["6T2M"]}
    c["designs"] = [{"id": cell["id"], "w_div_um": cell["lower"][0], "l_div_um": cell["lower"][1]}]
    c["pools"]["n_instances"] = n_inst
    return c


def clean(obj):
    """Python types for JSON (numpy scalars and arrays, tuple keys excluded)."""
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return clean(obj.tolist())
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    return obj


def write_csv(path: Path, rows: List[dict]) -> None:
    keys: List[str] = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


# --------------------------------------------------------------------------------------------- design phase
class CellModelLaws:
    """Design-time cost model of a 6T2M cell: P0 lower-branch laws, E3b upper-branch laws, shared-data-line residual."""

    def __init__(self, cfg4: dict, e3b: dict, p0cfg: dict, log):
        self.lib = ROOT / cfg4["models"]["lib"]
        c = cfg4["circuit"]
        self.vdd, self.g_lo, self.g_hi = c["vdd"], c["g_lo_us"], c["g_hi_us"]
        self.dg = self.g_hi - self.g_lo
        self.sw = p0cfg["sweep"]
        t0 = cfg4["pcm_model"]["t0"]
        self.a = {lab: E4.a_uniform(float(cfg4["times_inference_s"][lab]), t0) for lab in ("1d", "30d", "1y")}
        self.e3b = e3b
        self.xg = np.arange(p0cfg["x_grid"][0], p0cfg["x_grid"][1] + 1e-12, p0cfg["x_grid"][2])
        self.log = log
        self._pd, self._lo, self._ys, self._up, self._lower, self._upper = {}, {}, {}, {}, {}, {}
        self.n_sweeps = 0

    def pd(self, k: float) -> dict:
        if k not in self._pd:
            d = pd_dict(k)
            self._pd[k] = pulldown_sensitivity(self.lib, d["device"], d["w_um"], d["l_um"], self.vdd,
                                               100e-9 * d["w_um"] / d["l_um"], self.sw)
            self.n_sweeps += 9
        return self._pd[k]

    def ys(self, inv: str, k: float) -> dict:
        if (inv, k) not in self._ys:
            d = pd_dict(k)
            self._ys[(inv, k)] = vy_star_sensitivity(self.lib, inv_dict(self.e3b, inv), d, self.vdd,
                                                     100e-9 * d["w_um"] / d["l_um"], self.sw)
            self.n_sweeps += 33
        return self._ys[(inv, k)]

    def lo_curves(self, w: float, l: float, k: float):
        key = (w, l, k)
        if key not in self._lo:
            _, _, self._lo[key] = divider_sensitivity(self.lib, "nfet_01v8", w, l, self.pd(k)["vsw_nom"], self.sw,
                                                      i_floor=1e-9)
            self.n_sweeps += 11
        return self._lo[key]

    def up_curves(self, w: float, l: float, inv: str, k: float):
        key = (w, l, inv, k)
        if key not in self._up:
            _, _, self._up[key] = divider_sensitivity(self.lib, "nfet_01v8", w, l, self.ys(inv, k)["vy_star_nom"],
                                                      self.sw, i_floor=1e-9)
            self.n_sweeps += 11
        return self._up[key]

    def lower(self, w: float, l: float, k: float, d: float) -> dict:
        key = (w, l, k, d)
        if key in self._lower:
            return self._lower[key]
        pds = self.pd(k)
        vsw, sig = pds["vsw_nom"], pds["sigma_delta"]
        curves = self.lo_curves(w, l, k)
        nom = curves[0]
        b30 = float(bound(nom, np.array([30.0]), vsw + d, vsw)[0])
        m0 = bound(nom, g_of_x(self.xg, self.g_lo, self.g_hi), vsw + d, vsw)
        ok = bool(np.isfinite(b30) and b30 <= 1.75 and np.all(np.isfinite(m0[self.xg <= 1.0])))
        out = {"feasible": ok, "v_sp": vsw, "sigma_mV": 1e3 * sig, "bound_30uS_V": b30 if np.isfinite(b30) else None,
               "supply_headroom": bool(vsw + d / self.a["1y"] <= 1.75)}
        if ok:
            pr = predict(curves, THETA, self.g_lo, self.g_hi, d, self.a["1y"], sig)
            for node in NODES2:
                ms = np.asarray(pr["per_theta_ms_x"][f"pdk|{node}"])
                out[node] = {"rms": pr["rms_lsb"][f"pdk|{node}"], "per_level": (LSB * np.sqrt(ms)).tolist()}
        self._lower[key] = out
        return out

    def upper(self, w: float, l: float, inv: str, k: float, d: float) -> dict:
        key = (w, l, inv, k, d)
        if key in self._upper:
            return self._upper[key]
        ys = self.ys(inv, k)
        vy, sig = ys["vy_star_nom"], ys["sigma_delta"]
        curves = self.up_curves(w, l, inv, k)
        b30 = float(bound(curves[0], np.array([30.0]), vy + d, vy)[0])
        ok = bool(np.isfinite(b30) and b30 <= 1.75)
        out = {"feasible": ok, "v_sp": vy, "sigma_mV": 1e3 * sig, "bound_30uS_V": b30 if np.isfinite(b30) else None,
               "supply_headroom": bool(vy + d / self.a["1y"] <= 1.75)}
        if ok:
            pr = predict_upper(curves, THETA, self.g_lo, self.g_hi, d, self.a["1y"], sig)
            for node in NODES2:
                per = [predict_upper(curves, THETA[i:i + 1], self.g_lo, self.g_hi, d, self.a["1y"], sig)[f"pdk|{node}"]
                       for i in range(THETA.size)]
                out[node] = {"rms": pr[f"pdk|{node}"], "per_level": per}
        self._upper[key] = out
        return out

    def residual(self, lo_geom: Tuple[float, float], up_geom: Tuple[float, float], inv: str, k: float, d: float,
                 a: float) -> np.ndarray:
        """Shared-data-line residual (LSB) of the upper bound with the input remap, on the 16 threshold levels."""
        lo = self.lo_curves(lo_geom[0], lo_geom[1], k)[0]
        up = self.up_curves(up_geom[0], up_geom[1], inv, k)[0]
        g = self.g_lo + THETA * self.dg
        with np.errstate(invalid="ignore", divide="ignore"):
            m0 = lo.v_at(g * 1e-6 * d)
            v_star = up.v_at(a * up.i_at(m0))
            gx = lo.i_at(v_star) / (a * d) * 1e6
        return LSB * ((gx - self.g_lo) / self.dg - THETA)

    def area(self, lo_geom, up_geom, inv: str, k: float) -> float:
        iv = self.e3b["circuit"]["inverters"][inv]
        wp, lp = p0.pd_size(k)
        return (p0.footprint(*lo_geom) + p0.footprint(*up_geom) + 2 * p0.footprint(wp, lp)
                + p0.footprint(iv["wn"], iv["ln"]) + p0.footprint(iv["wp"], iv["lp"]))

    def energy(self, lo_geom, up_geom, inv: str, k: float, d: float, node: str) -> float:
        a = self.a["1y"]
        g_mean = float(np.mean(self.g_lo + THETA * self.dg)) * 1e-6
        e = 0.0
        for v_sp in (self.pd(k)["vsw_nom"], self.ys(inv, k)["vy_star_nom"]):
            if node == "dac_remap":
                e += a * g_mean * d * (v_sp + d) * p0.T_SENSE_S * 1e15
            else:
                e += g_mean * d * (v_sp + d / a) * p0.T_SENSE_S * 1e15
        return e + p0.C_OX_FF_PER_UM2 * (lo_geom[0] * lo_geom[1] + up_geom[0] * up_geom[1])

    def evaluate(self, node: str, d: float, k: float, inv: str, lo_geom, up_geom, with_residual: bool = True
                 ) -> Optional[dict]:
        lo = self.lower(lo_geom[0], lo_geom[1], k, d)
        up = self.upper(up_geom[0], up_geom[1], inv, k, d)
        if not (lo["feasible"] and up["feasible"]):
            return None
        if node == "supply" and not (lo["supply_headroom"] and up["supply_headroom"]):
            return None
        res_rms = 0.0
        if node == "dac_remap":
            res = self.residual(lo_geom, up_geom, inv, k, d, self.a["1y"])
            if not np.all(np.isfinite(res)):
                return None
            res_rms = float(np.sqrt(np.mean(res ** 2)))
        e_lo, e_up = lo[node]["rms"], up[node]["rms"]
        e_up_tot = math.sqrt(e_up ** 2 + res_rms ** 2)
        return {"node": node, "d_v": d, "k": k, "inv": inv, "lower": list(lo_geom), "upper": list(up_geom),
                "e_lo": e_lo, "e_up": e_up, "res_rms": res_rms, "e_up_tot": e_up_tot,
                "e_cell": max(e_lo, e_up_tot), "e_naive": max(e_lo, e_up),
                "area_um2": self.area(lo_geom, up_geom, inv, k), "energy_fJ": self.energy(lo_geom, up_geom, inv, k, d, node)}

    def describe(self, cell: dict) -> dict:
        """Everything the later phases need about a selected cell (both nodes, per-level predictions, residuals)."""
        lo_g, up_g, k, inv, d = tuple(cell["lower"]), tuple(cell["upper"]), cell["k"], cell["inv"], cell["d_v"]
        lo, up = self.lower(*lo_g, k, d), self.upper(*up_g, inv, k, d)
        res = {lab: self.residual(lo_g, up_g, inv, k, d, a).tolist() for lab, a in self.a.items()}
        out = dict(cell)
        out.update({"pred": {"L6T": {n: lo.get(n) for n in NODES2}, "UINV": {n: up.get(n) for n in NODES2}},
                    "residual_levels": res, "v_sp": {"L6T": lo["v_sp"], "UINV": up["v_sp"]},
                    "sigma_mV": {"L6T": lo["sigma_mV"], "UINV": up["sigma_mV"]},
                    "feasible": {"L6T": lo["feasible"], "UINV": up["feasible"]},
                    "group": group_of(k, inv)})
        for node in NODES2:
            ev = self.evaluate(node, d, k, inv, lo_g, up_g)
            out[f"eval_{node}"] = ev
        return out


def pick(rows: List[dict], ok) -> Optional[dict]:
    c = [x for x in rows if ok(x)]
    return min(c, key=lambda x: (x["area_um2"], x["energy_fJ"])) if c else None


def phase_design(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    info = {"experiment": "S4", "phase": "design", "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(), "sha256": hashes(cfg, cfg_path)}
    write_json(run / "run_info_design.json", info)
    write_json(run / "config_used.json", cfg)
    m = CellModelLaws(cfg4, e3b, p0cfg, log)
    sp = p0cfg["co_design_space_M"]
    geoms = [(w, l) for w in sp["w_div_um"] for l in sp["l_div_um"]]
    cs = cfg["cell_space"]
    guard = cfg["cell_model"]["guards"]
    t0 = time.time()

    # R1: lower-branch predictions of the three P0 co-design points
    p0rows = list(csv.DictReader(open(ROOT / cfg["reuse"]["p0_design_table"], encoding="utf-8")))
    r1 = []
    for (w, l, k, d) in ((0.84, 2.0, 1, 0.3), (0.84, 1.0, 1, 0.15), (0.42, 1.0, 1, 0.3)):
        ref = next(float(x["rms_lsb_1y"]) for x in p0rows if x["family"] == "M" and float(x["w_div_um"]) == w
                   and float(x["l_div_um"]) == l and float(x["pd_k"]) == k and float(x["d_v"]) == d
                   and x["node"] == "dac_remap")
        val = m.lower(w, l, k, d)["dac_remap"]["rms"]
        r1.append({"point": f"{w}/{l} x{k} D{d}", "p0": ref, "s4": val, "rel": abs(val / ref - 1),
                   "pass": bool(abs(val / ref - 1) <= 1e-4)})
        log(f"R1 {w}/{l} x{k} D{d}: P0 {ref:.6f}, S4 {val:.6f} LSB")

    # the cell space
    rows: List[dict] = []
    n_total = 0
    for node in cs["node"]:
        for d in cs["d_v"]:
            for k in cs["pulldown_area_factor"]:
                for inv in cs["inverter"]:
                    for lo_g in geoms:
                        for up_g in geoms:
                            n_total += 1
                            ev = m.evaluate(node, d, float(k), inv, lo_g, up_g)
                            if ev is not None:
                                rows.append(ev)
        log(f"cell space, node {node}: {len(rows)} feasible so far ({time.time() - t0:.0f} s, {m.n_sweeps} sweeps)")
    write_csv(run / "cell_space.csv", [{**{k_: v for k_, v in r.items() if k_ not in ("lower", "upper")},
                                        "lower_w": r["lower"][0], "lower_l": r["lower"][1],
                                        "upper_w": r["upper"][0], "upper_l": r["upper"][1]} for r in rows])

    # U: uniform upsizing of the E4 cell
    usweep = []
    for k in cfg["designs"]["U"].split("k in {")[1].split("}")[0].split(","):
        k = float(k)
        geo = p0.pd_size(k)
        for node in NODES2:
            ev = m.evaluate(node, 0.2, k, "INV_S", geo, geo)
            usweep.append({"k": k, "node": node, **({} if ev is None else {kk: ev[kk] for kk in
                           ("e_lo", "e_up", "res_rms", "e_up_tot", "e_cell", "area_um2", "energy_fJ")}),
                           "feasible": ev is not None, "_ev": ev})
    write_csv(run / "u_sweep.csv", [{k_: v for k_, v in r.items() if k_ != "_ev"} for r in usweep])

    cells: List[dict] = []
    sel_log = {}
    for r in cfg["targets_lsb"]:
        u = None
        for k in sorted({x["k"] for x in usweep}):
            ok = [x["_ev"] for x in usweep if x["k"] == k and x["feasible"] and x["_ev"]["e_cell"] <= guard[x["node"]] * r]
            if ok:
                u = min(ok, key=lambda e: e["e_cell"])
                break
        cap = u["energy_fJ"] if u else math.inf
        mm = pick(rows, lambda x, r=r: x["e_cell"] <= guard[x["node"]] * r and x["energy_fJ"] <= cap)
        nn = pick(rows, lambda x, r=r: x["e_naive"] <= guard[x["node"]] * r and x["energy_fJ"] <= cap)
        tag = f"r{int(round(r * 100)):03d}"
        sel_log[str(r)] = {"U": u, "M": mm, "N": nn}
        for role, ev in (("U", u), ("M", mm), ("N", nn)):
            if ev is None:
                log(f"r* {r}: no {role} design")
                continue
            same_as_m = role == "N" and mm is not None and all(ev[q] == mm[q] for q in ("node", "d_v", "k", "inv", "lower", "upper"))
            log(f"r* {r} {role}: {ev['node']} D {ev['d_v']} pd x{ev['k']:g} {ev['inv']} lower {ev['lower']} upper {ev['upper']}: "
                f"lower {ev['e_lo']:.3f}, upper {ev['e_up']:.3f} (+res {ev['res_rms']:.3f} -> {ev['e_up_tot']:.3f}) LSB, "
                f"{ev['area_um2']:.2f} um2, {ev['energy_fJ']:.0f} fJ" + ("  [same as M]" if same_as_m else ""))
            if same_as_m:
                continue
            cells.append({"id": f"{role}_{tag}", "role": role, "target_lsb": r, "node": ev["node"], "d_v": ev["d_v"],
                          "k": ev["k"], "inv": ev["inv"], "lower": ev["lower"], "upper": ev["upper"]})
    for cid, geo in (("P1", (0.42, 0.15)), ("P3", (0.42, 4.0))):
        cells.append({"id": cid, "role": "anchor", "target_lsb": None, "node": None, "d_v": 0.2, "k": 1.0,
                      "inv": "INV_S", "lower": list(geo), "upper": list(geo)})
    described = [m.describe(c) for c in cells]
    write_json(run / "cells.json", clean({"cells": described, "R1": r1, "a": m.a, "n_cells_total": n_total,
                                     "n_cells_feasible": len(rows), "selection": {
                                         k_: {kk: vv for kk, vv in v.items()} for k_, v in sel_log.items()},
                                     "pd_sensitivity": {str(k_): v for k_, v in m._pd.items()},
                                     "vy_sensitivity": {f"{k_[0]}|{k_[1]:g}": v for k_, v in m._ys.items()}}), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    info["elapsed_s"] = round(time.time() - t0, 1)
    info["cells_json_sha256"] = sha256_file(run / "cells.json")
    write_json(run / "run_info_design.json", info)
    log(f"design phase done: {len(rows)} of {n_total} cells feasible; {len(cells)} cells selected; R1 "
        f"{'pass' if all(x['pass'] for x in r1) else 'FAIL'}; {info['elapsed_s']} s")
    return 0


# --------------------------------------------------------------------------------------------- instrument phase
def groups_of(cells: List[dict]) -> Dict[str, dict]:
    out: Dict[str, dict] = {}
    for c in cells:
        g = out.setdefault(c["group"], {"k": c["k"], "inv": c["inv"], "cells": [], "geoms": {}})
        g["cells"].append(c)
        for side in ("lower", "upper"):
            geo = tuple(c[side])
            if geo not in g["geoms"]:
                g["geoms"][geo] = {"id": gkey(*geo), "w": geo[0], "l": geo[1], "d_v": set()}
            g["geoms"][geo]["d_v"].add(c["d_v"])
    for g in out.values():          # the anchors keep their E4 ids so that R0 compares like with like
        for c in g["cells"]:
            if c["id"] in ("P1", "P3"):
                g["geoms"][tuple(c["lower"])]["id"] = c["id"]
    return out


def build_group(job) -> dict:
    gid, g, n, out_dir, sigma_ref = job
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    log = make_logger(out_dir / f"group_{gid}.log")
    lib = ROOT / cfg4["models"]["lib"]
    t0 = time.time()
    cfg_g = copy.deepcopy(cfg4)
    cfg_g["circuit"]["pulldown"] = pd_dict(g["k"])
    cfg_g["circuit"]["inverter"] = inv_dict(e3b, g["inv"])
    order = sorted(g["geoms"].values(), key=lambda x: (x["id"] not in ("P1", "P3"), x["id"]))
    geoms = [{"id": x["id"], "w_div_um": x["w"], "l_div_um": x["l"]} for x in order]
    log(f"group {gid}: pull-down {cfg_g['circuit']['pulldown']}, inverter {cfg_g['circuit']['inverter']}, "
        f"{n} instances, geometries {[x['id'] for x in geoms]}")
    inst, raw = E4.build_instrument(cfg_g, lib, n, geoms, log)
    checks: Dict[str, dict] = {"C1": {}, "C3": {}, "C6": {}, "C2": {}, "C4": {}}
    for d in sorted({d_ for x in order for d_ in x["d_v"]}):
        cfg_d = copy.deepcopy(cfg_g)
        cfg_d["circuit"]["d_v"] = d
        used = [gg for gg, x in zip(geoms, order) if d in x["d_v"]]
        c1, c3 = E4.check_c1_c3(cfg_d, lib, inst, used)
        c6 = E4.check_c6(cfg_d, inst, raw, used)
        for name, res in (("C1", c1), ("C3", c3), ("C6", c6)):
            for key, v in res.items():
                checks[name][f"D{d:g}/{key}"] = v
    for t in TYPES2:
        sd = float(np.std(raw["v_sp"][t][1:], ddof=1))
        ref = sigma_ref[t] * 1e-3
        tol = max(0.15, 3.0 / np.sqrt(2.0 * (n - 1)))
        checks["C4"][t] = {"sigma_mV": 1e3 * sd, "predicted_mV": 1e3 * ref, "tolerance": tol,
                           "pass": bool(abs(sd / ref - 1) <= tol)}
    for t in ("LBUF",):
        checks["C4"][t] = {"sigma_mV": 1e3 * float(np.std(raw["v_sp"][t][1:], ddof=1)), "note": "not used; reported only"}
    ids = {geo: x["id"] for geo, x in g["geoms"].items()}
    for c in g["cells"]:
        if c["id"] in ("P1", "P3"):
            continue
        lo_id, up_id = ids[tuple(c["lower"])], ids[tuple(c["upper"])]
        for t in E4.TYPES:
            inst.pools[(c["id"], t)] = inst.pools[(up_id if t == "UINV" else lo_id, t)]
        inst.surfaces[c["id"]] = inst.surfaces[lo_id]
    for c in g["cells"]:
        out = E4.check_c2(cell_cfg(cfg4, e3b, c, n), inst, [{"id": c["id"]}])
        checks["C2"].update(out)
    r0 = None
    if gid == ANCHOR_GROUP and n == cfg4["pools"]["n_instances"]:
        ref = E4.Instrument.load(ROOT / cfg["reuse"]["stored_e4_instrument"])
        r0 = {"vsw_nom_abs_diff": abs(ref.vsw_nom - inst.vsw_nom)}
        worst = {"v_sp": 0.0, "vg_c": 0.0, "nominal": 0.0, "dln": 0.0}
        for did in ("P1", "P3"):
            for t in E4.TYPES:
                a_, b_ = ref.pools[(did, t)], inst.pools[(did, t)]
                worst["v_sp"] = max(worst["v_sp"], float(np.max(np.abs(a_.v_sp - b_.v_sp))))
                same_grid = a_.vg_c.shape == b_.vg_c.shape
                worst["vg_c"] = max(worst["vg_c"], float(np.max(np.abs(a_.vg_c - b_.vg_c))) if same_grid else math.inf)
                worst["nominal"] = max(worst["nominal"], float(np.max(np.abs(a_.nominal.ln_i - b_.nominal.ln_i)))
                                       if a_.nominal.ln_i.shape == b_.nominal.ln_i.shape else math.inf)
                worst["dln"] = max(worst["dln"], float(np.max(np.abs(a_.dln.astype(float) - b_.dln.astype(float))))
                                   if a_.dln.shape == b_.dln.shape else math.inf)
        r0.update(worst)
        r0["pass"] = bool(r0["vsw_nom_abs_diff"] <= 1e-9 and worst["v_sp"] <= 1e-9 and worst["vg_c"] <= 1e-9
                          and worst["nominal"] <= 1e-9 and worst["dln"] <= 1e-6)
        log(f"R0: {r0}")
    path = out_dir / f"instrument_{gid}.npz"
    inst.save(path)
    summary = {"group": gid, "n": n, "geometries": [x["id"] for x in geoms], "cells": [c["id"] for c in g["cells"]],
               "checks": checks, "R0": r0, "instrument": path.name, "instrument_sha256": sha256_file(path),
               "elapsed_s": round(time.time() - t0, 1)}
    write_json(out_dir / f"group_{gid}.json", clean(summary), indent=1)
    log(f"group {gid} done ({summary['elapsed_s']} s)")
    return summary


def instrument_pass(summary: dict, smoke: bool) -> List[str]:
    failed = []
    ch = summary["checks"]
    for name in ("C1", "C3", "C6"):
        for key, v in ch[name].items():
            if key.endswith("LBUF"):
                continue
            if not v["pass"]:
                failed.append(f"{summary['group']} {name} {key}")
    for key, v in ch["C2"].items():
        if not v["pass"]:
            failed.append(f"{summary['group']} C2 {key}")
    if not smoke:
        for t in TYPES2:
            if not ch["C4"][t]["pass"]:
                failed.append(f"{summary['group']} C4 {t}")
    if summary["R0"] is not None and not summary["R0"]["pass"]:
        failed.append(f"{summary['group']} R0")
    return failed


def phase_instrument(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    out_dir = run / ("instrument_smoke" if args.smoke else "instrument")
    out_dir.mkdir(exist_ok=False)
    log = make_logger(out_dir / "run.log")
    info = {"experiment": "S4", "phase": "instrument", "smoke": args.smoke, "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(), "sha256": hashes(cfg, cfg_path),
            "cells_json_sha256": sha256_file(run / "cells.json")}
    write_json(out_dir / "run_info.json", info)
    cells = json.loads((run / "cells.json").read_text())["cells"]
    sens = json.loads((run / "cells.json").read_text())
    n = cfg["smoke"]["n_instances"] if args.smoke else cfg4["pools"]["n_instances"]
    groups = groups_of(cells)
    jobs = []
    for gid, g in groups.items():
        pdsens = {float(k_): v for k_, v in sens["pd_sensitivity"].items()}
        sig = {"L6T": pdsens[float(g["k"])]["sigma_delta"] * 1e3,
               "UINV": sens["vy_sensitivity"][f"{g['inv']}|{g['k']:g}"]["sigma_delta"] * 1e3}
        jobs.append((gid, g, n, out_dir, sig))
    jobs.sort(key=lambda j: (j[0] != ANCHOR_GROUP, -len(j[1]["geoms"])))
    log(f"instrument phase: {len(jobs)} groups, {n} instances: " + "; ".join(
        f"{j[0]} ({len(j[1]['geoms'])} geometries, cells {[c['id'] for c in j[1]['cells']]})" for j in jobs))
    t0 = time.time()
    import multiprocessing as mp
    results = []
    with mp.get_context("fork").Pool(cfg["system"]["workers"]) as pool:
        for r in pool.imap_unordered(build_group, jobs):
            results.append(r)
            log(f"group {r['group']} done ({time.time() - t0:.0f} s)")
    failed = [f for r in results for f in instrument_pass(r, args.smoke)]
    status = {"groups": {r["group"]: {"instrument": r["instrument"], "sha256": r["instrument_sha256"], "cells": r["cells"],
                                      "R0": r["R0"]} for r in results},
              "failed": failed, "all_pass": not failed}
    write_json(out_dir / "status.json", clean(status), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    info["elapsed_s"] = round(time.time() - t0, 1)
    info["status"] = "complete" if not failed else "checks_failed"
    write_json(out_dir / "run_info.json", info)
    log(f"instrument phase {'complete' if not failed else 'CHECK FAILURE: ' + '; '.join(failed)} ({info['elapsed_s']} s)")
    return 0 if not failed else 2


# --------------------------------------------------------------------------------------------- system phase
def job_unclipped(job) -> dict:
    order, ds, ds_idx, split, seeds = job
    cfg4_d, cell, inst = S["cfg4"], S["cell"], S["inst"]
    theta, kind = E5.forest_bounds(ds, split, cfg4_d["bits"])
    n_pool = cfg4_d["pools"]["n_instances"]
    t0 = cfg4_d["pcm_model"]["t0"]
    acc: Dict[str, list] = {}
    hist = {kd: np.zeros(16, dtype=np.int64) for kd in (0, 1)}
    counts = {kd: [0, 0] for kd in (0, 1)}
    for seed in seeds:
        _, idx = E4.forest_state(cfg4_d, ds_idx, split, seed, theta.size, n_pool)
        cm = E4.CellModel(inst, cfg4_d, cell["id"], "6T2M")
        g_t, clipped = cm.targets(theta, kind, idx)
        for kd in (0, 1):
            sel = kind == kd
            counts[kd][0] += int(sel.sum())
            counts[kd][1] += int((sel & clipped).sum())
            hist[kd] += np.bincount(np.round(theta[sel & ~clipped] * 15).astype(int), minlength=16)
        for tlab in ("1d", "30d", "1y"):
            a = E4.a_uniform(float(cfg4_d["times_inference_s"][tlab]), t0)
            for node in ("dac_remap", "supply", "ideal"):
                e = LSB * (cm.theta_eff(a * g_t, kind, idx, node, a) - theta)
                for kd in (0, 1):
                    sel = (kind == kd) & ~clipped
                    ek = e[sel]
                    big = np.abs(ek) > 15.0
                    key = f"{kd}|{tlab}|{node}"
                    a_ = acc.setdefault(key, [0, 0, 0.0, 0.0])
                    a_[0] += int((~big).sum())
                    a_[1] += int(big.sum())
                    a_[2] += float(np.sum(ek[~big] ** 2))
                    a_[3] = max(a_[3], float(np.max(np.abs(ek[~big]))) if (~big).any() else 0.0)
    return {"order": order, "acc": acc, "hist": {kd: h.tolist() for kd, h in hist.items()}, "counts": counts}


def phase_system(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    inst_dir = run / ("instrument_smoke" if args.smoke else "instrument")
    out_dir = run / ("system_smoke" if args.smoke else "system")
    out_dir.mkdir(exist_ok=False)
    log = make_logger(out_dir / "run.log")
    st = json.loads((inst_dir / "status.json").read_text())
    info = {"experiment": "S4", "phase": "system", "smoke": args.smoke, "start_jst": now_jst().isoformat(timespec="seconds"),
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
    cells = json.loads((run / "cells.json").read_text())["cells"]
    order_ids = ["P1", "P3"] + [c["id"] for c in cells if c["role"] == "M"] + [c["id"] for c in cells if c["role"] == "U"] \
        + [c["id"] for c in cells if c["role"] == "N"]
    by_id = {c["id"]: c for c in cells}
    n = cfg["smoke"]["n_instances"] if args.smoke else cfg4["pools"]["n_instances"]
    names = list(cfg4["datasets"])
    if args.smoke:
        datasets, splits, n_seed = cfg["smoke"]["datasets"], cfg["smoke"]["split_seeds"], cfg["smoke"]["device_seeds"]
    else:
        s = cfg5["full_set"]
        datasets, splits, n_seed = names, s["split_seeds"], s["device_seeds"]
    jobs = [(i, ds, names.index(ds), sp_, list(range(n_seed)))
            for i, (ds, sp_) in enumerate((ds, sp_) for ds in datasets for sp_ in splits)]
    size = {"synthetic": 0, "digits": 1, "breast_cancer": 2, "wine": 3, "iris": 4}
    run_order = sorted(jobs, key=lambda j: size.get(j[1], 9))
    import multiprocessing as mp
    inst_cache: Dict[str, object] = {}
    c5_all, unclipped = {}, {}
    t_all = time.time()
    for cid in order_ids:
        cell = by_id[cid]
        gid = cell["group"]
        if gid not in inst_cache:
            inst_cache.clear()
            inst_cache[gid] = E4.Instrument.load(inst_dir / st["groups"][gid]["instrument"])
        inst = inst_cache[gid]
        cfg4_d = cell_cfg(cfg4, e3b, cell, n)
        cfg5_d = copy.deepcopy(cfg5)
        cfg5_d["designs"], cfg5_d["cell_sets"] = [cid], ["6T2M"]
        E5.G.clear()
        E5.G.update({"cfg4": cfg4_d, "cfg5": cfg5_d, "inst": inst})
        S.clear()
        S.update({"cfg4": cfg4_d, "cell": cell, "inst": inst})
        t0 = time.time()
        with mp.get_context("fork").Pool(cfg["system"]["workers"]) as pool:
            res = list(pool.imap_unordered(E5.job_e54, run_order))
            unc = list(pool.imap_unordered(job_unclipped, run_order))
        res.sort(key=lambda r: r["order"])
        sub = out_dir / cid
        sub.mkdir()
        c5_all[cid] = E5.post_e54(res, sub, args.smoke, log)["C5"]
        acc: Dict[str, list] = {}
        hist = {0: np.zeros(16, dtype=np.int64), 1: np.zeros(16, dtype=np.int64)}
        counts = {0: [0, 0], 1: [0, 0]}
        for u in unc:
            for key, v in u["acc"].items():
                a_ = acc.setdefault(key, [0, 0, 0.0, 0.0])
                a_[0] += v[0]
                a_[1] += v[1]
                a_[2] += v[2]
                a_[3] = max(a_[3], v[3])
            for kd in (0, 1):
                hist[kd] += np.asarray(u["hist"][kd] if kd in u["hist"] else u["hist"][str(kd)])
                counts[kd][0] += u["counts"][kd][0]
                counts[kd][1] += u["counts"][kd][1]
        types = {0: "L6T", 1: "UINV"}
        unc_out = {"rms": {}, "hist": {types[kd]: hist[kd].tolist() for kd in (0, 1)},
                   "clipped_fraction": {types[kd]: counts[kd][1] / counts[kd][0] for kd in (0, 1)},
                   "n_bounds": {types[kd]: counts[kd][0] for kd in (0, 1)}}
        for key, v in acc.items():
            kd, tlab, node = key.split("|")
            unc_out["rms"][f"{types[int(kd)]}|{tlab}|{node}"] = {"n": v[0], "n_extreme": v[1],
                                                                 "rms_lsb": math.sqrt(v[2] / v[0]) if v[0] else math.nan,
                                                                 "max_abs_lsb": v[3]}
        write_json(sub / "unclipped.json", clean(unc_out), indent=1)
        unclipped[cid] = unc_out
        log(f"{cid}: E5.4 and unclipped statistics done ({time.time() - t0:.0f} s); C5 {c5_all[cid]}; clipped "
            f"{unc_out['clipped_fraction']}")
    rows = []
    for cid in order_ids:
        rows += list(csv.DictReader(open(out_dir / cid / "e54_curves.csv", encoding="utf-8")))
    write_csv(out_dir / "e54_curves_all.csv", rows)
    failed = [cid for cid, v in c5_all.items() if v.get("pass") is False]
    write_json(out_dir / "checks.json", clean({"C5": c5_all, "failed": failed, "all_pass": not failed}), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    info["elapsed_s"] = round(time.time() - t_all, 1)
    info["status"] = "complete" if not failed else "checks_failed"
    write_json(out_dir / "run_info.json", info)
    log(f"system phase {'complete' if not failed else 'C5 FAILURE: ' + ', '.join(failed)} ({info['elapsed_s']} s)")
    return 0 if not failed else 2


# --------------------------------------------------------------------------------------------- decide phase
def weighted_prediction(cell: dict, typ: str, node: str, hist: List[int]) -> float:
    per = np.asarray(cell["pred"][typ][node]["per_level"], float)
    if typ == "UINV" and node == "dac_remap":
        res = np.asarray(cell["residual_levels"]["1y"], float)
        per = np.sqrt(per ** 2 + res ** 2)
    h = np.asarray(hist, float)
    return float(np.sqrt(np.sum(h * per ** 2) / np.sum(h)))


def cell_area(c: dict) -> float:
    for node in NODES2:
        if c.get(f"eval_{node}"):
            return c[f"eval_{node}"]["area_um2"]
    return math.nan


def phase_decide(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    log = make_logger(run / "decide.log")
    cj = json.loads((run / "cells.json").read_text())
    cells = {c["id"]: c for c in cj["cells"]}
    inst_st = json.loads((run / "instrument" / "status.json").read_text())
    sys_dir = run / "system"
    sys_chk = json.loads((sys_dir / "checks.json").read_text())
    curves = list(csv.DictReader(open(sys_dir / "e54_curves_all.csv", encoding="utf-8")))
    cur = {(r["design"], r["type"], r["condition"], r["node"], r["time"]): r for r in curves}
    out: Dict[str, object] = {}

    # R0b: P1 and P3 against the stored E5.4 curves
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
    out["R0"] = inst_st["groups"][ANCHOR_GROUP]["R0"]
    out["R1"] = {"points": cj["R1"], "pass": all(x["pass"] for x in cj["R1"])}

    # R2: design-phase residual versus E4 C2 of every cell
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
                r2.append({"cell": cid, "e4_c2_max_lsb": e4v, "note": "input remap not feasible for this cell; not compared"})
                continue
            mine = float(np.max(np.abs(levels)))
            r2.append({"cell": cid, "design_phase_max_lsb": mine, "e4_c2_max_lsb": e4v, "diff": abs(mine - e4v),
                       "pass": bool(abs(mine - e4v) <= 0.002)})
    cmp_ = [x for x in r2 if "pass" in x]
    out["R2"] = {"cells": r2, "pass": bool(cmp_) and all(x["pass"] for x in cmp_)}
    out["instrument_checks"] = {"failed": inst_st["failed"], "pass": inst_st["all_pass"]}
    out["E5_C5"] = {"failed": sys_chk["failed"], "pass": sys_chk["all_pass"]}

    # K1: laws (plus residual) in the system, unclipped bounds, uniform drift, 1 y
    k1 = []
    ideal_worst = 0.0
    for cid, c in cells.items():
        unc = json.loads((sys_dir / cid / "unclipped.json").read_text())
        for typ in TYPES2:
            ideal_worst = max(ideal_worst, unc["rms"][f"{typ}|1y|ideal"]["max_abs_lsb"])
            for node in NODES2:
                if c["pred"][typ][node] is None:
                    continue
                sim = unc["rms"][f"{typ}|1y|{node}"]["rms_lsb"]
                pred = weighted_prediction(c, typ, node, unc["hist"][typ])
                tol = max(0.15 * sim, 0.02)
                k1.append({"cell": cid, "role": c["role"], "type": typ, "node": node, "chosen": node == c["node"],
                           "pred_lsb": pred, "sim_lsb": sim, "rel_diff": (pred - sim) / sim if sim > 0 else math.nan,
                           "pass": bool(abs(pred - sim) <= tol),
                           "n_extreme": unc["rms"][f"{typ}|1y|{node}"]["n_extreme"]})
    frac = float(np.mean([x["pass"] for x in k1])) if k1 else 0.0
    m_ok = all(x["pass"] for x in k1 if x["role"] == "M" and x["chosen"])
    out["K1"] = {"rows": k1, "pass_fraction": frac, "M_chosen_all_pass": m_ok, "ideal_max_abs_lsb": ideal_worst,
                 "pass": bool(frac >= 0.9 and m_ok and ideal_worst <= 1e-9)}

    # K2: targets in the system
    k2 = []
    for cid, c in cells.items():
        if c["role"] != "M":
            continue
        unc = json.loads((sys_dir / cid / "unclipped.json").read_text())
        for typ in TYPES2:
            sim = unc["rms"][f"{typ}|1y|{c['node']}"]["rms_lsb"]
            k2.append({"cell": cid, "type": typ, "target_lsb": c["target_lsb"], "sim_lsb": sim,
                       "pass": bool(sim <= 1.10 * c["target_lsb"])})
    out["K2"] = {"rows": k2, "pass": bool(k2) and all(x["pass"] for x in k2) and len(k2) == 2 * len(cfg["targets_lsb"])}

    # K3: payoff against uniform upsizing
    k3 = []
    for r in cfg["targets_lsb"]:
        tag = f"r{int(round(r * 100)):03d}"
        mc, uc = cells.get(f"M_{tag}"), cells.get(f"U_{tag}")
        if mc is None or uc is None:
            k3.append({"target_lsb": r, "pass": False, "note": "M or U missing"})
            continue
        em, eu = mc[f"eval_{mc['node']}"], uc[f"eval_{uc['node']}"]
        row = {"target_lsb": r, "area_M": em["area_um2"], "area_U": eu["area_um2"],
               "area_ratio": em["area_um2"] / eu["area_um2"], "energy_M": em["energy_fJ"], "energy_U": eu["energy_fJ"]}
        ok = row["area_ratio"] <= 0.80 and em["energy_fJ"] <= eu["energy_fJ"] + 1e-9
        for typ in TYPES2:
            vm = float(cur[(mc["id"], typ, "all", mc["node"], "1y")]["rms_noext_lsb"])
            vu = float(cur[(uc["id"], typ, "all", uc["node"], "1y")]["rms_noext_lsb"])
            row[f"all_1y_{typ}_M"], row[f"all_1y_{typ}_U"] = vm, vu
            ok &= vm <= vu + 0.02
        row["pass"] = bool(ok)
        k3.append(row)
    out["K3"] = {"rows": k3, "pass": bool(k3) and all(x["pass"] for x in k3)}

    # report: intervals (array = earlier branch type), budgets 1.00-2.00 LSB
    t_lab = list(cfg5["e54"]["times_s"].items())
    t_s = [float(v) for _, v in t_lab]
    budgets = np.round(np.arange(1.0, 2.0 + 1e-9, 0.05), 2)
    iv_rows = []
    for cid, c in cells.items():
        for node in ("dac_remap", "supply", "ideal", "none"):
            for b in budgets:
                per_type = {}
                for typ in TYPES2:
                    v0 = float(cur[(cid, typ, "all", "t0", "t0")]["rms_noext_lsb"])
                    vals = [float(cur[(cid, typ, "all", node, lab)]["rms_noext_lsb"]) for lab, _ in t_lab]
                    status, tb = E5.time_to_budget(t_s, vals, v0, float(b))
                    tt = tb if status == "interpolated" else (0.0 if status in ("exceeded at t0",) or status.startswith("<")
                                                              else math.inf)
                    per_type[typ] = (status, tt)
                arr = min(per_type.values(), key=lambda x: x[1])
                iv_rows.append({"cell": cid, "role": c["role"], "node": node, "budget_lsb": float(b),
                                "chosen": node == c["node"], "area_um2": cell_area(c),
                                "L6T_status": per_type["L6T"][0], "L6T_t_s": per_type["L6T"][1],
                                "UINV_status": per_type["UINV"][0], "UINV_t_s": per_type["UINV"][1],
                                "array_t_s": arr[1], "array_t": E5.fmt_duration(arr[1]) if np.isfinite(arr[1]) and arr[1] > 0
                                else arr[0]})
    write_csv(run / "intervals.csv", iv_rows)
    write_csv(run / "K1_rows.csv", k1)
    passed = {k: out[k]["pass"] for k in ("R0b", "R1", "R2", "instrument_checks", "E5_C5", "K1", "K2", "K3")}
    passed["R0"] = bool(out["R0"] and out["R0"]["pass"])
    out["summary"] = passed
    out["decision"] = "CONFIRMED" if all(passed.values()) else "NOT CONFIRMED"
    write_json(run / "decision.json", clean(out), indent=1)
    log(f"decision: {out['decision']}; {passed}")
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
