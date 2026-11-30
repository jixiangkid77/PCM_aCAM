"""S4c: cell-level co-design of the 6T2M cell with the shared-data-line offset in the programmability model.
Plan: experiments/S4c_config.json; protocol: experiments/S4c_protocol.md.

    python experiments/S4c_cell_system.py --phase design                       # creates results/S4c_<stamp>/
    python experiments/S4c_cell_system.py --phase instrument --run results/S4c_<stamp> [--smoke]
    python experiments/S4c_cell_system.py --phase system --run results/S4c_<stamp> [--smoke]
    python experiments/S4c_cell_system.py --phase decide --run results/S4c_<stamp>

The S4b cell space and U sweep are used as stored; this script adds the upper-branch clipping with the
shared-data-line offset and the residual-aware B4 error, selects M, N and B4, and evaluates only the designs that
S4b did not evaluate. The instrument builder and checks (S4), the system procedure and the bootstrap (S4b) are used
unchanged; cells already evaluated in S4b use their S4b results.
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
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4b_cell_system as s4b  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

s4, E4, E5, p0 = s4b.s4, s4b.E4, s4b.E5, s4b.p0
LSB, THETA, NODES2, TYPES2 = s4b.LSB, s4b.THETA, s4b.NODES2, s4b.TYPES2
G_MAX, CLIP_MAX = s4b.G_MAX, s4b.CLIP_MAX
tag_of, same_design = s4b.tag_of, s4b.same_design


# --------------------------------------------------------------------------------------------- configuration
def load_cfgs():
    cfg_path = ROOT / "experiments" / "S4c_config.json"
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    r = cfg["reuse"]
    cfg4 = json.loads((ROOT / r["e4_config"]).read_text(encoding="utf-8"))
    cfg5 = json.loads((ROOT / r["e5_config"]).read_text(encoding="utf-8"))
    e3b = json.loads((ROOT / r["e3b_config"]).read_text(encoding="utf-8"))
    p0cfg = json.loads((ROOT / r["p0_config"]).read_text(encoding="utf-8"))
    return cfg, cfg4, cfg5, e3b, p0cfg, cfg_path


def hashes(cfg: dict, cfg_path: Path) -> Dict[str, str]:
    files = [cfg_path, Path(__file__).resolve(), ROOT / "experiments" / "S4c_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k not in ("s4b_run", "note")]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "row_model", "spice_iv",
                                                       "acam", "pcm_model", "trees")]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def fnum(r: dict, q: str) -> float:
    v = r.get(q, "")
    return float(v) if v not in ("", None) else math.nan


def wilson_lower(k: int, n: int, z: float = 1.959963984540054) -> float:
    if n == 0:
        return math.nan
    p = k / n
    den = 1 + z * z / n
    centre = p + z * z / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (centre - half) / den


# --------------------------------------------------------------------------------------------- cost model
class CellModelS4c(s4b.CellModelS4b):
    """S4b cost model plus the upper-branch clipping with the shared-data-line offset."""

    def __init__(self, *a):
        super().__init__(*a)
        self._clip_off: Dict[tuple, tuple] = {}

    def clip_upper_offset(self, lo_g, up_g, inv: str, k: float, d: float):
        """Upper-branch P_clip per level with the shared-data-line offset; returns (p_clip, off)."""
        key = (tuple(lo_g), tuple(up_g), inv, k, d)
        if key in self._clip_off:
            return self._clip_off[key]
        lo = self.lo_curves(lo_g[0], lo_g[1], k)[0]
        curves = self.up_curves(up_g[0], up_g[1], inv, k)
        sig = self.ys(inv, k)["sigma_delta"]
        g = self.g_lo + THETA * self.dg
        with np.errstate(invalid="ignore", divide="ignore"):
            i_act = curves[0].i_at(lo.v_at(g * 1e-6 * d))
        off = np.log(i_act / (g * 1e-6 * d))
        s = s4b.eps_sensitivities(curves, i_act)
        sd = np.sqrt(sum(np.asarray(s[p]) ** 2 for p in s4b.MM_KEYS))
        lam = np.asarray(s["lambda"])
        delta = np.linspace(-6.0 * sig, 6.0 * sig, 2001)
        w = np.exp(-0.5 * (delta / sig) ** 2)
        w /= w.sum()
        out = np.empty(THETA.size)
        for i in range(THETA.size):
            if not np.isfinite(off[i]):
                out[i] = math.nan
                continue
            c = math.log(G_MAX / g[i]) - off[i]
            p = np.ones_like(delta)
            ok = delta < d
            arg = c + lam[i] * delta[ok] + np.log(1.0 - delta[ok] / d)
            p[ok] = 1.0 - ndtr(arg / sd[i]) if sd[i] > 1e-12 else (arg < 0).astype(float)
            out[i] = float(np.sum(w * p))
        self._clip_off[key] = (out, off)
        return out, off


def row_design(r: dict) -> dict:
    return {"node": r["node"], "d_v": float(r["d_v"]), "k": float(r["k"]), "inv": r["inv"],
            "lower": [float(r["lower_w"]), float(r["lower_l"])], "upper": [float(r["upper_w"]), float(r["upper_l"])]}


# --------------------------------------------------------------------------------------------- design phase
def phase_design(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    rz = cfg["reuse"]
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    info = {"experiment": "S4c", "phase": "design", "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(), "sha256": hashes(cfg, cfg_path)}
    write_json(run / "run_info_design.json", info)
    write_json(run / "config_used.json", cfg)
    t0 = time.time()
    m = CellModelS4c(cfg4, e3b, p0cfg, log)
    b_cells = json.loads((ROOT / rz["s4b_cells"]).read_text())
    m.k_b4 = b_cells["k_b4"]
    guard = json.loads((ROOT / rz["s4_config"]).read_text())["cell_model"]["guards"]
    s4b_ids = {c["id"]: c for c in b_cells["cells"]}

    # cell space: corrected upper clipping and residual-aware B4 error
    space = list(csv.DictReader(open(ROOT / rz["s4b_cell_space"], encoding="utf-8")))
    b4_worst = 0.0
    for i, r in enumerate(space):
        dz = row_design(r)
        k, d, inv, node = dz["k"], dz["d_v"], dz["inv"], dz["node"]
        pc, off = m.clip_upper_offset(dz["lower"], dz["upper"], inv, k, d)
        r["p_clip_UINV_c"] = float(pc[-1])
        r["off_top"] = float(off[-1])
        r["p_clip_top_c"] = max(fnum(r, "p_clip_L6T"), r["p_clip_UINV_c"])
        el = m.k_b4[node]["L6T"] * m.proxy("L6T", tuple(dz["lower"]), inv, k, d, node)
        eu = m.k_b4[node]["UINV"] * m.proxy("UINV", tuple(dz["upper"]), inv, k, d, node)
        b4_worst = max(b4_worst, abs(max(el, eu) / fnum(r, "e_b4") - 1))
        res = fnum(r, "res_rms") if node == "dac_remap" else 0.0
        r["e_b4c"] = max(el, math.sqrt(eu ** 2 + res ** 2))
        if i % 3000 == 0:
            log(f"cell space {i}/{len(space)} ({time.time() - t0:.0f} s)")
    s4.write_csv(run / "cell_space_c.csv", [{q: r[q] for q in ("node", "d_v", "k", "inv", "lower_w", "lower_l", "upper_w",
                                                               "upper_l", "e_cell", "e_naive", "e_b4", "e_b4c", "res_rms",
                                                               "area_um2", "energy2_fJ", "p_clip_L6T", "p_clip_UINV",
                                                               "p_clip_UINV_c", "off_top", "p_clip_top_c")}
                                            for r in space])

    # U: S4b rule on the stored sweep; corrected clipping reported; smallest U meeting the limit
    usw = [r for r in csv.DictReader(open(ROOT / rz["s4b_u_sweep"], encoding="utf-8")) if r["feasible"] == "True"]
    for r in usw:
        geo = p0.pd_size(float(r["k"]))
        pc, _ = m.clip_upper_offset(geo, geo, "INV_S", float(r["k"]), 0.2)
        r["p_clip_UINV_c"] = float(pc[-1])
        r["p_clip_top_c"] = max(fnum(r, "p_clip_L6T"), r["p_clip_UINV_c"])

    def select_u(r, limit=None):
        for k in sorted({float(x["k"]) for x in usw}):
            ok = [x for x in usw if float(x["k"]) == k and fnum(x, "e_cell") <= guard[x["node"]] * r
                  and (limit is None or x["p_clip_top_c"] <= limit)]
            if ok:
                return min(ok, key=lambda x: fnum(x, "e_cell"))
        return None

    def pick(ok) -> Optional[dict]:
        c = [x for x in space if ok(x)]
        return min(c, key=lambda x: (fnum(x, "area_um2"), fnum(x, "energy2_fJ"))) if c else None

    # R1c: post hoc reproduction
    ph = list(csv.DictReader(open(ROOT / rz["posthoc_upper_clip"], encoding="utf-8")))
    w_clip = 0.0
    for x in ph:
        c = s4b_ids[x["cell"]]
        pc, _ = m.clip_upper_offset(c["lower"], c["upper"], c["inv"], float(c["k"]), float(c["d_v"]))
        w_clip = max(w_clip, abs(pc[int(x["level"])] - float(x["corrected_model"])))
    phs = {(float(x["target_lsb"]), x["role"]): x for x in csv.DictReader(open(ROOT / rz["posthoc_selections"],
                                                                               encoding="utf-8"))}
    sel_ok = []
    sel: Dict[str, Dict[str, Optional[str]]] = {}
    chosen: Dict[str, Dict[str, Optional[dict]]] = {}
    u_report = {}
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        u = select_u(r)
        cap = fnum(u, "energy2_fJ") if u else math.inf
        base = lambda x, cap=cap: x["p_clip_top_c"] <= CLIP_MAX and fnum(x, "energy2_fJ") <= cap  # noqa: E731
        mm = pick(lambda x, r=r: fnum(x, "e_cell") <= guard[x["node"]] * r and base(x))
        nn = pick(lambda x, r=r: fnum(x, "e_naive") <= guard[x["node"]] * r and base(x))
        bb = pick(lambda x, r=r: x["e_b4c"] <= guard[x["node"]] * r and base(x))
        ref = phs[(r, "M (corrected clipping)")]
        ok = (mm is not None and ref["found"] == "True" and abs(fnum(mm, "area_um2") - float(ref["area_um2"])) < 1e-9
              and fnum(mm, "k") == float(ref["k"]) and fnum(mm, "d_v") == float(ref["d_v"]) and mm["inv"] == ref["inv"])
        sel_ok.append({"target": r, "pass": bool(ok)})
        ul = select_u(r, CLIP_MAX)
        u_report[tg] = {"U_k": fnum(u, "k") if u else None, "U_p_clip_UINV_c": u["p_clip_UINV_c"] if u else None,
                        "U_p_clip_L6T": fnum(u, "p_clip_L6T") if u else None,
                        "U_with_limit_k": fnum(ul, "k") if ul else None}
        chosen[tg] = {"U": u, "M": mm, "N": nn, "B4": bb}
    r1c = {"clip_max_abs_diff": w_clip, "b4_max_rel_diff": b4_worst, "selections": sel_ok,
           "pass": bool(w_clip <= 1e-9 and b4_worst <= 1e-9 and all(x["pass"] for x in sel_ok))}
    log(f"R1c: {r1c}")

    # C_clip_c: the corrected model against the S4b measured clipping (consistency check)
    meas = list(csv.DictReader(open(ROOT / rz["s4b_clip_levels"], encoding="utf-8")))
    cc = []
    for x in meas:
        lev = int(x["level"])
        if lev < 13:
            continue
        c = s4b_ids[x["cell"]]
        if x["type"] == "L6T":
            pred = float(c["clip_levels"]["L6T"][lev])
        else:
            pred = float(m.clip_upper_offset(c["lower"], c["upper"], c["inv"], float(c["k"]), float(c["d_v"]))[0][lev])
        mv = float(x["measured"])
        cc.append({"cell": x["cell"], "type": x["type"], "level": lev, "predicted_c": pred, "measured": mv,
                   "n_bounds": int(x["n_bounds"]), "pass": bool(abs(pred - mv) <= max(0.03, 0.25 * mv))})
    f_all = float(np.mean([x["pass"] for x in cc]))
    f_15 = float(np.mean([x["pass"] for x in cc if x["level"] == 15]))
    c_clip = {"n": len(cc), "pass_fraction": f_all, "level15_pass_fraction": f_15,
              "pass": bool(f_all >= 0.9 and f_15 >= 0.9)}
    s4.write_csv(run / "clip_check_s4b.csv", cc)
    log(f"C_clip_c: {c_clip}")

    # cells: reuse S4b cells where the design is the same, otherwise new cells
    new_cells: List[dict] = []
    reused: Dict[str, str] = {}
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        sel[tg] = {}
        for role in ("U", "M", "N", "B4"):
            x = chosen[tg][role]
            if x is None:
                sel[tg][role] = None
                log(f"r* {r}: no {role} design")
                continue
            dz = row_design(x) if "lower_w" in x else None
            if role == "U":
                cid = next(c["id"] for c in b_cells["cells"] if c["role"] == "U" and c["k"] == float(x["k"])
                           and c["node"] == x["node"])
                reused[cid] = "S4b"
                sel[tg][role] = cid
                continue
            hit = next((c for c in b_cells["cells"] if c["role"] != "anchor" and same_design(c, dz)), None)
            if hit is not None:
                reused[hit["id"]] = "S4b"
                sel[tg][role] = hit["id"]
            else:
                dup = next((c for c in new_cells if same_design(c, dz)), None)
                if dup is None:
                    cid = f"{role}c_{tg}"
                    new_cells.append({"id": cid, "role": role, "target_lsb": r, **dz,
                                      "energy2_fJ": fnum(x, "energy2_fJ"), "p_clip_L6T": fnum(x, "p_clip_L6T"),
                                      "p_clip_UINV": fnum(x, "p_clip_UINV"), "p_clip_UINV_c": x["p_clip_UINV_c"],
                                      "e_b4c": x["e_b4c"]})
                else:
                    cid = dup["id"]
                sel[tg][role] = cid
            log(f"r* {r} {role} -> {sel[tg][role]}: {x['node']} D {x['d_v']} pd x{fnum(x, 'k'):g} {x['inv']} lower "
                f"{x['lower_w']}/{x['lower_l']} upper {x['upper_w']}/{x['upper_l']}: error {fnum(x, 'e_cell'):.3f} "
                f"(naive {fnum(x, 'e_naive'):.3f}, B4c {x['e_b4c']:.3f}) LSB, {fnum(x, 'area_um2'):.2f} um2, "
                f"{fnum(x, 'energy2_fJ'):.1f} fJ, clip {fnum(x, 'p_clip_L6T'):.3f}/{x['p_clip_UINV_c']:.3f}")
    described = []
    for c in new_cells:
        dsc = m.describe(c)
        for k_ in ("energy2_fJ", "p_clip_L6T", "p_clip_UINV", "p_clip_UINV_c", "e_b4c"):
            dsc[k_] = c[k_]
        pc, off = m.clip_upper_offset(c["lower"], c["upper"], c["inv"], c["k"], c["d_v"])
        dsc["clip_levels"] = {"L6T": m.clip_levels("L6T", c["lower"], c["inv"], c["k"], c["d_v"]).tolist(),
                              "UINV": m.clip_levels("UINV", c["upper"], c["inv"], c["k"], c["d_v"]).tolist()}
        dsc["clip_levels_c"] = {"L6T": dsc["clip_levels"]["L6T"], "UINV": pc.tolist()}
        dsc["offset_levels"] = off.tolist()
        dsc["energy2_by_node"] = {n: (m.evaluate2(n, c["d_v"], c["k"], c["inv"], tuple(c["lower"]), tuple(c["upper"]))
                                      or {}).get("energy2_fJ") for n in NODES2}
        described.append(dsc)
    write_json(run / "cells.json", s4.clean({
        "cells": described, "reused": reused, "selection": sel, "R1c": r1c, "C_clip_c": c_clip, "U_report": u_report,
        "k_b4": m.k_b4, "a": m.a, "pd_sensitivity": {str(k_): v for k_, v in m._pd.items()},
        "vy_sensitivity": {f"{k_[0]}|{k_[1]:g}": v for k_, v in m._ys.items()}}), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    info["elapsed_s"] = round(time.time() - t0, 1)
    info["cells_json_sha256"] = sha256_file(run / "cells.json")
    write_json(run / "run_info_design.json", info)
    log(f"design phase done: {len(described)} new cells {[c['id'] for c in described]}; reused {sorted(reused)}; "
        f"R1c {r1c['pass']}; C_clip_c {c_clip['pass']}; {info['elapsed_s']} s")
    return 0


# --------------------------------------------------------------------------------------------- instrument phase
def r0c_compare(new_path: Path, old_path: Path) -> dict:
    """Pools and chains of the geometries in both instruments (cell-id aliases excluded)."""
    a, b = np.load(new_path), np.load(old_path)
    worst, worst_dln, n = 0.0, 0.0, 0
    for key in sorted(set(a.files) & set(b.files)):
        parts = key.split("__")
        if parts[0] == "pool" and not parts[1].startswith("W"):
            continue
        if parts[0] not in ("pool", "chain"):
            continue
        x, y = np.asarray(a[key], float), np.asarray(b[key], float)
        if x.shape != y.shape:
            return {"compared": n, "shape_mismatch": key, "pass": False}
        dv = float(np.max(np.abs(x - y))) if x.size else 0.0
        if parts[-1] == "dln" or parts[-1] == "pd_dln":
            worst_dln = max(worst_dln, dv)
        else:
            worst = max(worst, dv)
        n += 1
    return {"compared": n, "max_abs": worst, "max_abs_dln": worst_dln,
            "pass": bool(n > 0 and worst <= 1e-9 and worst_dln <= 1e-6)}


def phase_instrument(args) -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, cfg_path = load_cfgs()
    run = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    out_dir = run / ("instrument_smoke" if args.smoke else "instrument")
    out_dir.mkdir(exist_ok=False)
    log = make_logger(out_dir / "run.log")
    info = {"experiment": "S4c", "phase": "instrument", "smoke": args.smoke,
            "start_jst": now_jst().isoformat(timespec="seconds"), "environment": environment_info(),
            "ngspice": ngspice_version(), "sha256": hashes(cfg, cfg_path), "cells_json_sha256": sha256_file(run / "cells.json")}
    write_json(out_dir / "run_info.json", info)
    cj = json.loads((run / "cells.json").read_text())
    cells = cj["cells"]
    n = cfg["smoke"]["n_instances"] if args.smoke else cfg4["pools"]["n_instances"]
    pdsens = {float(k_): v for k_, v in cj["pd_sensitivity"].items()}
    s4.ANCHOR_GROUP = "none"     # R0 against the stored E4 instrument belongs to S4/S4b; S4c checks R0c instead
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
    with mp.get_context("fork").Pool(min(cfg["system"]["workers"], max(1, len(jobs)))) as pool:
        for r in pool.imap_unordered(s4.build_group, jobs):
            results.append(r)
            log(f"group {r['group']} done ({time.time() - t0:.0f} s)")
    failed = [f for r in results for f in s4.instrument_pass(r, args.smoke)]
    r0c = {}
    if not args.smoke:
        old_dir = ROOT / cfg["reuse"]["s4b_run"] / "instrument"
        for r in results:
            old = old_dir / f"instrument_{r['group']}.npz"
            if old.exists():
                r0c[r["group"]] = r0c_compare(out_dir / r["instrument"], old)
                log(f"R0c {r['group']}: {r0c[r['group']]}")
                if not r0c[r["group"]]["pass"]:
                    failed.append(f"{r['group']} R0c")
    status = {"groups": {r["group"]: {"instrument": r["instrument"], "sha256": r["instrument_sha256"], "cells": r["cells"]}
                         for r in results}, "R0c": r0c, "failed": failed, "all_pass": not failed}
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
    info = {"experiment": "S4c", "phase": "system", "smoke": args.smoke, "start_jst": now_jst().isoformat(timespec="seconds"),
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
    write_json(run / "run_info_decide.json", {"experiment": "S4c", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg, cfg_path),
                                              "cells_json_sha256": sha256_file(run / "cells.json")})
    cj = json.loads((run / "cells.json").read_text())
    b_dir = ROOT / cfg["reuse"]["s4b_run"]
    b_cj = json.loads((b_dir / "cells.json").read_text())
    new_ids = {c["id"] for c in cj["cells"]}
    cells = {c["id"]: c for c in cj["cells"]}
    for cid in cj["reused"]:
        cells[cid] = next(c for c in b_cj["cells"] if c["id"] == cid)
    sel = cj["selection"]
    sys_dir = {cid: (run / "system" if cid in new_ids else b_dir / "system") for cid in cells}
    inst_st = json.loads((run / "instrument" / "status.json").read_text()) if new_ids else {"failed": [], "all_pass": True,
                                                                                            "R0c": {}, "groups": {}}
    sys_chk = json.loads((run / "system" / "checks.json").read_text()) if new_ids else {"failed": [], "all_pass": True}
    curves = list(csv.DictReader(open(b_dir / "system" / "e54_curves_all.csv", encoding="utf-8")))
    if new_ids:
        curves += list(csv.DictReader(open(run / "system" / "e54_curves_all.csv", encoding="utf-8")))
    cur = {(r["design"], r["type"], r["condition"], r["node"], r["time"]): r for r in curves}
    unc = {cid: json.loads((sys_dir[cid] / cid / "unclipped.json").read_text()) for cid in cells}
    out: Dict[str, object] = {"R1c": cj["R1c"], "C_clip_c": cj["C_clip_c"]}
    out["R0c"] = {"groups": inst_st.get("R0c", {}),
                  "pass": all(v["pass"] for v in inst_st.get("R0c", {}).values())}
    out["instrument_checks"] = {"failed": inst_st["failed"], "pass": inst_st["all_pass"]}
    out["E5_C5"] = {"failed": sys_chk["failed"], "pass": sys_chk["all_pass"]}
    units_c = json.loads((run / "system" / "units.json").read_text())["units"] if new_ids else None
    units_b = json.loads((b_dir / "system" / "units.json").read_text())["units"]
    out["units"] = {"pass": bool(units_c is None or units_c == units_b)}

    r2 = []
    for gid in inst_st["groups"]:
        gsum = json.loads((run / "instrument" / f"group_{gid}.json").read_text())
        for key, v in gsum["checks"]["C2"].items():
            if not key.endswith("/UINV"):
                continue
            cid = key.split("/")[0]
            levels = np.asarray([cells[cid]["residual_levels"][lab] for lab in ("1d", "30d", "1y")], float)
            e4v = v["shared_dl_residual_dac_remap_max_lsb"]
            mine = float(np.max(np.abs(levels)))
            r2.append({"cell": cid, "design_phase_max_lsb": mine, "e4_c2_max_lsb": e4v, "diff": abs(mine - e4v),
                       "pass": bool(abs(mine - e4v) <= 0.002)})
    out["R2"] = {"cells": r2, "pass": all(x["pass"] for x in r2)}

    def node_of(cid):
        return cells[cid]["node"] or "dac_remap"

    def allb(cid, typ, cond="unif", node=None, t="1y"):
        return float(cur[(cid, typ, cond, node or node_of(cid), t)]["rms_noext_lsb"])

    def area(cid):
        return cells[cid][f"eval_{node_of(cid)}"]["area_um2"]

    def energy(cid):
        return cells[cid]["energy2_by_node"][node_of(cid)]

    # K1 on the new cells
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
    chosen_ok = all(x["pass"] for x in k1 if x["chosen"])
    out["K1"] = {"rows": k1, "pass_fraction": frac, "chosen_all_pass": chosen_ok, "ideal_max_abs_lsb": ideal_worst,
                 "pass": bool(frac >= 0.9 and chosen_ok and ideal_worst <= 1e-9)}

    # K2 (every M), K5 (measured programmability of every M)
    k2, k5 = [], []
    for r in cfg["targets_lsb"]:
        cid = sel[tag_of(r)]["M"]
        for typ in TYPES2:
            v = allb(cid, typ) if cid else math.nan
            k2.append({"target_lsb": r, "cell": cid, "type": typ, "all_bounds_lsb": v, "pass": bool(cid and v <= 1.10 * r)})
            if cid:
                n_all = int(unc[cid]["hist_all"][typ][15])
                n_clip = int(unc[cid]["hist_clipped"][typ][15])
                lb = wilson_lower(n_clip, n_all)
                k5.append({"target_lsb": r, "cell": cid, "type": typ, "clipped": n_clip, "n": n_all,
                           "share": n_clip / n_all if n_all else math.nan, "wilson_lower95": lb,
                           "pass": bool(n_all > 0 and lb <= CLIP_MAX)})
            else:
                k5.append({"target_lsb": r, "cell": None, "type": typ, "pass": False})
    out["K2"] = {"rows": k2, "pass": all(x["pass"] for x in k2 if x["target_lsb"] in (0.1, 0.2)),
                 "pass_0p3_report": all(x["pass"] for x in k2 if x["target_lsb"] == 0.3)}
    k5_by = {r: all(x["pass"] for x in k5 if x["target_lsb"] == r) for r in (0.1, 0.2, 0.3)}
    out["K5"] = {"rows": k5, "by_target": k5_by, "pass": bool(k5_by[0.1] and k5_by[0.2])}

    # K6: corrected model on the new cells
    k6 = []
    for cid in sorted(new_ids):
        c = cells[cid]
        for typ in TYPES2:
            ha, hc = np.asarray(unc[cid]["hist_all"][typ], float), np.asarray(unc[cid]["hist_clipped"][typ], float)
            for lev in (13, 14, 15):
                mv = hc[lev] / ha[lev] if ha[lev] else math.nan
                pv = c["clip_levels_c"][typ][lev]
                k6.append({"cell": cid, "role": c["role"], "type": typ, "level": lev, "predicted_c": pv,
                           "predicted_s4b": c["clip_levels"][typ][lev], "measured": mv, "n_bounds": int(ha[lev]),
                           "pass": bool(abs(pv - mv) <= max(0.03, 0.25 * mv))})
    f6 = float(np.mean([x["pass"] for x in k6])) if k6 else 1.0
    m15 = all(x["pass"] for x in k6 if x["level"] == 15 and x["role"] == "M")
    out["K6"] = {"rows": k6, "pass_fraction": f6, "M_level15_all_pass": m15, "pass": bool(f6 >= 0.9 and m15)}

    # K3 with the paired bootstrap (S4b and S4c cells, the same weights)
    bt = s4b.Boot(units_b, cfg["bootstrap"]["replicates"], cfg["bootstrap"]["seed"])
    per = {cid: s4b.Boot.load(sys_dir[cid], cid) for cid in cells}

    def key(cid, typ, cond, t, node):
        return f"{cid}|6T2M|{typ}|{cond}|{t}|{node}"

    k3, unif_cmp = [], []
    for r in cfg["targets_lsb"]:
        tg = tag_of(r)
        mc, uc = sel[tg]["M"], sel[tg]["U"]
        if not (mc and uc):
            k3.append({"target_lsb": r, "M": mc, "U": uc, "pass": False, "note": "M or U missing"})
            continue
        row = {"target_lsb": r, "M": mc, "U": uc, "area_M": area(mc), "area_U": area(uc),
               "area_ratio": area(mc) / area(uc), "energy2_M": energy(mc), "energy2_U": energy(uc)}
        ok = row["area_ratio"] <= 0.80 and energy(mc) <= energy(uc) + 1e-9
        for typ in TYPES2:
            for cond, store in (("all", row), ("unif", None)):
                dm = bt.rms(per[mc][key(mc, typ, cond, "1y", node_of(mc))])
                du = bt.rms(per[uc][key(uc, typ, cond, "1y", node_of(uc))])
                ci = [float(np.percentile(dm - du, 2.5)), float(np.percentile(dm - du, 97.5))]
                if store is not None:
                    row[f"all_1y_{typ}_M"], row[f"all_1y_{typ}_U"] = allb(mc, typ, "all"), allb(uc, typ, "all")
                    row[f"diff_{typ}_ci95"] = ci
                    ok &= ci[1] <= 0.02
                else:
                    unif_cmp.append({"target_lsb": r, "M": mc, "U": uc, "type": typ, "M_lsb": allb(mc, typ),
                                     "U_lsb": allb(uc, typ), "diff_ci95": ci})
        row["pass"] = bool(ok)
        k3.append(row)
    k3_by = {x["target_lsb"]: x["pass"] for x in k3}
    out["K3"] = {"rows": k3, "unif_comparison_report": unif_cmp, "pass": bool(k3_by.get(0.1) and k3_by.get(0.2))}

    # K4 against the residual-aware B4 (0.1 and 0.2 LSB)
    k4, worse, better, k4_01 = [], False, False, False
    for r in (0.1, 0.2, 0.3):
        tg = tag_of(r)
        mc, bc = sel[tg]["M"], sel[tg]["B4"]
        if not (mc and bc):
            k4.append({"target_lsb": r, "M": mc, "B4": bc, "note": "M or B4 missing"})
            continue
        vb = {typ: allb(bc, typ) for typ in TYPES2}
        miss = any(v > 1.10 * r for v in vb.values())
        row = {"target_lsb": r, "M": mc, "B4": bc, "area_M": area(mc), "area_B4": area(bc), "B4_all_bounds": vb,
               "B4_misses": miss, "B4_area_ge_1p2": area(bc) >= 1.2 * area(mc), "counted": r in (0.1, 0.2)}
        if r in (0.1, 0.2):
            worse |= miss or area(bc) >= 1.2 * area(mc)
            better |= (not miss) and area(bc) <= 0.9 * area(mc)
        if r == 0.1:
            k4_01 = bool(miss or area(bc) >= 1.2 * area(mc))
        k4.append(row)
    out["K4"] = {"rows": k4, "pass": bool(worse and not better), "pass_0p1": k4_01}

    # report: clipping per level, intervals
    clip_rows = []
    for cid, c in cells.items():
        for typ in TYPES2:
            ha, hc = np.asarray(unc[cid]["hist_all"][typ], float), np.asarray(unc[cid]["hist_clipped"][typ], float)
            for lev in (12, 13, 14, 15):
                corr = (c["clip_levels_c"][typ][lev] if "clip_levels_c" in c else None)
                clip_rows.append({"cell": cid, "source": "S4c" if cid in new_ids else "S4b", "type": typ, "level": lev,
                                  "predicted_s4b": c["clip_levels"][typ][lev], "predicted_c": corr,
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
                    per_type[typ] = (status, tb if status == "interpolated" else
                                     (0.0 if status.startswith(("exceeded", "<")) else math.inf))
                row = {"cell": cid, "role": c["role"], "node": node, "budget_lsb": b, "area_um2": area(cid),
                       "L6T_t_s": per_type["L6T"][1], "UINV_t_s": per_type["UINV"][1],
                       "array_t_s": min(t for _, t in per_type.values())}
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
    s4.write_csv(run / "K6_rows.csv", k6)

    gate = {k_: out[k_]["pass"] for k_ in ("R1c", "R0c", "R2", "units", "C_clip_c", "instrument_checks", "E5_C5",
                                            "K1", "K2", "K3", "K4", "K5", "K6")}
    out["summary"] = gate
    k2_by = {r: all(x["pass"] for x in k2 if x["target_lsb"] == r) for r in (0.1, 0.2, 0.3)}
    checks_ok = all(gate[k_] for k_ in ("R1c", "R0c", "R2", "units", "C_clip_c", "instrument_checks", "E5_C5"))
    if all(gate.values()):
        decision = "CONFIRMED"
    elif checks_ok and k2_by[0.1] and k3_by.get(0.1) and k5_by[0.1] and k4_01:
        decision = "CONFIRMED_0.1"
    else:
        decision = "NOT CONFIRMED"
    out["decision"] = decision
    write_json(run / "decision.json", s4.clean(out), indent=1)
    log(f"decision: {decision}; {gate}; K2 {k2_by}; K3 {k3_by}; K5 {k5_by}; K4 at 0.1 {k4_01}")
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
