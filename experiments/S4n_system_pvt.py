"""S4n: forest-system confirmation of the Monte-Carlo-signed-off selections at their worst PVT points.

S4md (level 15 not programmed, W14) and S4me (all 16 levels programmed, W15) selected the cells of the 25-point
comparison with the design model and a Monte Carlo sign-off of the top-level clipping. The forest system (E4 pools of
both branch types, E5.4 bound errors) had confirmed the design model at tt only. For every selected cell, this script
builds the E4 pools at tt27 and at the cell's worst error and clipping points (SPICE at the point's corner,
temperature and VDD; the same mismatch instances at every point) and evaluates there
  - the cell: every instance at every level (threshold-verify programming at the point, uniform drift to 1 year,
    compensation at the cell's node), rms per level and over the encoded levels against the design model and the
    selection limit;
  - the forest system: the E5.4 set of 300 forests with the W14 or W15 encoding, uniform drift and AIHWKit PCM noise
    at 1 year, against the occupancy-weighted model, and the accuracy loss from bound violations.

    python experiments/S4n_system_pvt.py init [--smoke]
    python experiments/S4n_system_pvt.py build --run results/S4n_<stamp> [--workers 2]
    python experiments/S4n_system_pvt.py system --run results/S4n_<stamp> [--workers 2]
    python experiments/S4n_system_pvt.py decide --run results/S4n_<stamp>

Plan: experiments/S4n_config.json; written description: experiments/S4n_protocol.md.
A build or system job whose output exists is skipped, so a phase can be resumed.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4mc_check as C  # noqa: E402  (S4m evaluator, S4j model, helpers)
from pcm_acam.acam import cam_predict  # noqa: E402
from pcm_acam.branch_post import switching_voltage  # noqa: E402
from pcm_acam.inverter import input_at_output, transfer  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.row_model import Curve1D, Pool, compress_curves, violation_match, vote  # noqa: E402
from pcm_acam.spice_iv import iv_sweep, ngspice_version  # noqa: E402
from pcm_acam.trees import dataset_bundle, quantize, traverse_quantized  # noqa: E402

M, j, h, s4 = C.M, C.j, C.h, C.s4
E5 = s4.E5
E4 = s4.E4
CFG_PATH = ROOT / "experiments" / "S4n_config.json"
PROTOCOL = ROOT / "experiments" / "S4n_protocol.md"
LSB = 15.0
TYPES = ("L6T", "UINV")
BRANCH = {"L6T": "lower", "UINV": "upper"}
TOP = {"W14": 14, "W15": 15}
DESIGN = "cell"          # design id of the pools in an S4n instrument
X_DIGITAL = 10.0         # threshold of a digital (W14 level-15) constraint in the CAM
TT = j.TT


# --------------------------------------------------------------------------------------------- configuration
def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def load_all():
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    return cfg, jcfg, cfg4, e3b, p0cfg, gcfg


def hashes(cfg: dict, jcfg: dict, tags: List[str]) -> Dict[str, str]:
    r = cfg["reuse"]
    files = [CFG_PATH, Path(__file__).resolve(), PROTOCOL]
    files += [ROOT / v for k, v in r.items() if k != "note" and (ROOT / v).is_file()]
    files += [ROOT / "experiments" / f for f in ("S4l_window.py", "S4h_pvt_pcm.py", "S4e_cell_system.py",
                                                 "S4c_cell_system.py", "S4b_cell_system.py", "P0_codesign_probe.py",
                                                 "E3b_upper_branch.py", "S4m_config.json", "S4h_config.json",
                                                 "S4g_config.json", "P0_config.json", "E3b_config.json")]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("row_model", "spice_iv", "branch_post", "inverter", "acam",
                                                       "pcm_model", "trees", "law_predict", "pcm_iv", "io_utils",
                                                       "sky130_models")]
    files += [ROOT / r["s4md_run"] / f for f in ("decision.json", "eval_new.json", "mc.json")]
    files += [ROOT / r["s4me_run"] / f for f in ("decision.json", "mc.json")]
    files += [ROOT / r["s4mc_run"] / f for f in ("mc_selected.json", "mc_rejected.json")]
    files += [ROOT / r["s4mc_run"] / f"eval_{tg}.csv" for tg in tags]
    files += [ROOT / r["s4j_run"] / f"space_{tg}.csv" for tg in tags]
    for ref in cfg["stored_reference"]["instruments"]:
        files.append(ROOT / ref["run"] / ref["file"])
    for ref in cfg["stored_reference"]["system"]:
        files += [ROOT / ref["run"] / "cells.json", ROOT / ref["run"] / "system" / ref["cell"] / "unclipped.json"]
    sub = ROOT / jcfg["models"]["subset_dir"]
    files += sorted(p for p in sub.iterdir() if p.is_file())
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in dict.fromkeys(files) if p.is_file()}


def guard_of(cfg: dict) -> dict:
    return json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]


# --------------------------------------------------------------------------------------------- keys
def norm(key) -> tuple:
    fam, node, d, k, inv, w, l = key
    return (fam, node, round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6))


def parse_ks(ks: str) -> tuple:
    return norm(ks.split("|"))


def hw_of(key: tuple) -> tuple:
    return (key[3], key[4], key[5], key[6])


def hw_name(hw) -> str:
    k, inv, w, l = hw
    return f"k{k:g}_{inv}_{w:g}x{l:g}"


def cn_name(enc: str, key: tuple) -> str:
    fam, node, d, k, inv, w, l = key
    return f"{enc}_{fam}_{node}_D{d:g}_k{k:g}_{inv}_{w:g}x{l:g}"


def rms(x) -> float:
    x = np.asarray(x, float)
    return math.sqrt(float(np.mean(x ** 2)))


# --------------------------------------------------------------------------------------------- stored model values
def stored_model(cfg: dict, tags: List[str]) -> Tuple[dict, dict]:
    """W14 rows (S4mc eval files, then rows only in S4md eval_new.json) and W15 rows (S4j spaces): {(tag, key): row}."""
    q14 = ("e_cell", "e14", "e14_nl", "c14", "c15")
    w14: Dict[tuple, dict] = {}
    for tg in tags:
        for x in csv.DictReader(open(ROOT / cfg["reuse"]["s4mc_run"] / f"eval_{tg}.csv", encoding="utf-8")):
            if x["feasible"] == "True":
                w14[(tg, norm(C.key_of(x)))] = {q: float(x[q]) for q in q14}
    new = json.loads((ROOT / cfg["reuse"]["s4md_run"] / "eval_new.json").read_text())
    for recs in new.values():
        for tg, x in zip(tags, recs):
            if x and x.get("feasible", True):
                w14.setdefault((tg, norm(C.key_of(x))), {q: float(x[q]) for q in q14})
    w15: Dict[tuple, dict] = {}
    for tg in tags:
        for key, x in j.read_space(ROOT / cfg["reuse"]["s4j_run"] / f"space_{tg}.csv").items():
            w15[(tg, norm(key))] = x
    return w14, w15


def stored_value(w14: dict, w15: dict, enc: str, tg: str, key: tuple, col: str) -> float:
    if enc == "W14":
        x = w14.get((tg, key))
        return float(x[col]) if x is not None else math.nan
    x = w15.get((tg, key))
    if x is None:
        return math.nan
    return float(x["p_clip_top_c"] if col == "c15" else x[col])


def collect(cfg: dict, guard: dict, tags: List[str], w14: dict, w15: dict) -> Dict[str, dict]:
    """Cell-nodes of the S4md and S4me selections with their roles (group, target, limit, error column)."""
    cns: Dict[str, dict] = {}

    def add(enc, key, role):
        name = cn_name(enc, key)
        c = cns.setdefault(name, {"name": name, "enc": enc, "key": list(key), "family": key[0], "node": key[1],
                                  "hw": list(hw_of(key)), "roles": []})
        c["roles"].append(role)

    for g in json.loads((ROOT / cfg["reuse"]["s4md_run"] / "decision.json").read_text())["selections"]:
        variant, r = g["group"].split("|")
        r = float(r)
        for fam in ("U", "M"):
            key = parse_ks(g[fam]["ks"])
            lim = (1.10 if fam == "U" else 1.0) * r * guard[key[1]]
            add("W14", key, {"source": "S4md", "group": g["group"], "target_lsb": r, "family": fam,
                             "ecol": "e14" if variant == "linear" else "e14_nl", "limit": lim})
    for g in json.loads((ROOT / cfg["reuse"]["s4me_run"] / "decision.json").read_text())["selections"]:
        r = float(g["target_lsb"])
        ecol = "e_cell" if g["kind"] == "linear" else f"e_cell|{g['group'].split('|')[0]}"
        for fam in ("U", "M"):
            key = parse_ks(g[fam]["ks"])
            lim = (1.10 if fam == "U" else 1.0) * r * guard[key[1]]
            add("W15", key, {"source": "S4me", "group": g["group"], "target_lsb": r, "family": fam, "ecol": ecol,
                             "limit": lim})
    for c in cns.values():
        key = tuple(c["key"])
        ccol = "c14" if c["enc"] == "W14" else "c15"
        ratio = [max(stored_value(w14, w15, c["enc"], tg, key, ro["ecol"]) / ro["limit"] for ro in c["roles"])
                 for tg in tags]
        clip = [stored_value(w14, w15, c["enc"], tg, key, ccol) for tg in tags]
        if not (np.all(np.isfinite(ratio)) and np.all(np.isfinite(clip))):
            raise RuntimeError(f"{c['name']}: stored model values missing at some point")
        c["limit_min"] = min(ro["limit"] for ro in c["roles"])
        c["worst_error"] = {"point": tags[int(np.argmax(ratio))], "ratio": float(max(ratio))}
        c["worst_clip"] = {"point": tags[int(np.argmax(clip))], "c_top": float(max(clip))}
        c["stored"] = {tg: {"ratio": ratio[i], "c_top": clip[i]} for i, tg in enumerate(tags)}
        pts = [TT, c["worst_error"]["point"], c["worst_clip"]["point"]]
        c["own_points"] = list(dict.fromkeys(pts))
    return cns


# --------------------------------------------------------------------------------------------- pools
def build_pools(cfg4: dict, lib: Path, temp: float, vdd: float, k: float, inv: dict, w: float, l: float, n: int,
                log) -> Dict[str, Pool]:
    """E4 build_instrument restricted to the 6T2M branch types (L6T, UINV) at a corner library, temperature and VDD.
    Same draws, sweeps and compression as E4; gate sweeps run to max(1.8 V, VDD) as in S4j."""
    c, pc = cfg4["circuit"], cfg4["pools"]
    sw = pc["sweep"]
    vg_stop = max(float(sw["vg_stop"]), float(vdd))
    pd = s4.pd_dict(k)
    i_sw = 100e-9 * pd["w_um"] / pd["l_um"]
    z = E4.pool_draws(cfg4, n)                    # cfg4 of E4: full 2000-instance draws, first n used
    mm = {key: [None] + E4.mm_rows(v) for key, v in z.items()}
    t0 = time.time()
    vsw = {}
    for side in ("lo", "hi"):
        vg, cur = iv_sweep(lib, pd["device"], pd["w_um"], pd["l_um"], [vdd] * (n + 1), mm[f"pd_{side}"],
                           sw["vg_start"], vg_stop, 0.0005, temp=temp)
        vsw[side] = np.array([switching_voltage(vg, cur[i], i_sw) for i in range(n + 1)])
    isw = {"vg_start": 0.0, "vg_stop": vdd, "vg_step": sw["inverter_step"]}
    y, zu = transfer(lib, inv, mm["un"], mm["up"], vdd, isw, temp=temp)
    v_y = np.array([input_at_output(y, zu[i], vsw["hi"][i]) for i in range(n + 1)])
    v_sp = {"L6T": vsw["lo"], "UINV": v_y}
    log(f"pull-downs and inverter: V_sw,nom {vsw['lo'][0]:.6f} V, V_Y*,nom {v_y[0]:.6f} V ({time.time() - t0:.0f} s)")
    div_mm = {"L6T": mm["div_lo"], "UINV": mm["div_hi"]}
    pools = {}
    for t in TYPES:
        t1 = time.time()
        vg, cur = iv_sweep(lib, c["divider_device"], w, l, list(v_sp[t]), div_mm[t], sw["vg_start"], vg_stop,
                           sw["vg_step"], temp=temp)
        nom = Curve1D(vg, np.log(np.maximum(cur[0], 1e-30)))
        lo_v = max(0.0, float(nom.v_at(np.array([1e-10]))[0]) - 0.1)
        hi_v = nom.v_at(np.array([5e-5]))[0]
        hi_v = vdd if not np.isfinite(hi_v) else min(vdd, float(hi_v) + 0.1)
        lo_v = np.floor(lo_v / pc["coarse_step"]) * pc["coarse_step"]
        nominal, vg_c, dln = compress_curves(vg, cur, (lo_v, hi_v), pc["coarse_step"])
        pools[t] = Pool(v_sp=v_sp[t], vg_c=vg_c, dln=dln, nominal=nominal)
        log(f"{t}: {n} instances, window {lo_v:.3f}-{hi_v:.3f} V ({time.time() - t1:.0f} s)")
    return pools


def save_pools(pools: Dict[str, Pool], path: Path) -> None:
    """E4 instrument format (pools only), written to a temporary file and renamed."""
    arr = {"vsw_nom": np.array([pools["L6T"].v_sp[0]])}
    for t, p in pools.items():
        pre = f"pool__{DESIGN}__{t}__"
        arr[pre + "v_sp"], arr[pre + "vg_c"], arr[pre + "dln"] = p.v_sp, p.vg_c, p.dln
        arr[pre + "nom_vg"], arr[pre + "nom_ln_i"] = p.nominal.vg, p.nominal.ln_i
    tmp = path.with_name(path.stem + ".tmp.npz")
    np.savez_compressed(tmp, **arr)
    os.replace(tmp, path)


def load_pools(path: Path):
    inst = E4.Instrument.load(path)
    for t in TYPES:                       # the bound errors use the pools only
        inst.chains.setdefault(t, None)
    inst.surfaces.setdefault(DESIGN, None)
    return inst


def compare_pools(ref: Pool, new: Pool, n: int) -> dict:
    """Max differences over the first n + 1 instances (S4 R0 quantities)."""
    out = {"v_sp": float(np.max(np.abs(ref.v_sp[:n + 1] - new.v_sp[:n + 1])))}
    same = ref.vg_c.shape == new.vg_c.shape
    out["vg_c"] = float(np.max(np.abs(ref.vg_c - new.vg_c))) if same else math.inf
    same_n = ref.nominal.ln_i.shape == new.nominal.ln_i.shape
    out["nominal"] = float(max(np.max(np.abs(ref.nominal.ln_i - new.nominal.ln_i)),
                               np.max(np.abs(ref.nominal.vg - new.nominal.vg)))) if same_n else math.inf
    out["dln"] = float(np.max(np.abs(ref.dln[:n + 1].astype(float) - new.dln[:n + 1].astype(float)))) \
        if ref.dln.shape[1] == new.dln.shape[1] else math.inf
    out["pass"] = bool(out["v_sp"] <= 1e-9 and out["vg_c"] <= 1e-9 and out["nominal"] <= 1e-9 and out["dln"] <= 1e-6)
    return out


# --------------------------------------------------------------------------------------------- model values
def model_values(ev, m, jcfg: dict, occ: dict, tg: str, cn: dict) -> dict:
    """Design model of one cell-node at one point: per-level errors and clipping of both branches, e14, e_cell and the
    error columns of its roles (S4m evaluator at window shift 0, i.e. the S4j model)."""
    key = tuple(cn["key"])
    fam, node, d, k, inv, w, l = key
    geo = (w, l)
    row = ev.row(tg, 0.0, key)
    if row is None:
        return {"feasible": False}
    lo_p, up_p = h.per_level(m, node, d, k, inv, geo)
    cl = np.asarray(m.clip_levels("L6T", geo, inv, k, d), float)
    pc = np.asarray(m.clip_upper_offset(geo, geo, inv, k, d)[0], float)
    out = {"feasible": True, "per_level": {"L6T": lo_p.tolist(), "UINV": up_p.tolist()},
           "clip_level": {"L6T": cl.tolist(), "UINV": pc.tolist()},
           "e_cell": row["e_cell"], "e14": row["e14"], "e14_nl": row["e14_nl"], "c14": row["c14"],
           "c15": row["p_clip_top_c"], "e16_check": max(rms(lo_p), rms(up_p)), "cols": {}}
    for ro in cn["roles"]:
        col = ro["ecol"]
        if col in ("e14", "e14_nl", "e_cell"):
            out["cols"][col] = row[col]
        elif node == "dac_remap":                           # S4j: the remap node is unchanged by the nonlinearity
            out["cols"][col] = row["e_cell"]
        else:
            lab = col.split("|", 1)[1]
            g = next(g_ for g_ in j.nl_grid(jcfg) if h.nl_label(*g_) == lab)
            nl = h.Nonlinear(m, [g])
            lo_n = np.sqrt(np.maximum(lo_p ** 2 + nl.lower(geo, k, d)[g], 0.0))
            up_n = np.sqrt(np.maximum(up_p ** 2 + nl.upper(geo, inv, k, d)[g], 0.0))
            out["cols"][col] = h.errs(lo_n, up_n, occ)[0]
    return out


# --------------------------------------------------------------------------------------------- phases: init
def phase_init(args) -> int:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg = load_all()
    tags = j.all_tags(jcfg)
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    log = make_logger(run / "run.log")
    guard = guard_of(cfg)
    w14, w15 = stored_model(cfg, tags)
    cns = collect(cfg, guard, tags, w14, w15)
    if args.smoke:
        keep = {norm(parse_ks(s)) for s in cfg["smoke"]["cells"]}
        cns = {nm: c for nm, c in cns.items() if tuple(c["key"]) in keep}
    hws: Dict[str, dict] = {}
    for c in cns.values():
        e = hws.setdefault(hw_name(c["hw"]), {"name": hw_name(c["hw"]), "hw": c["hw"], "cell_nodes": [], "points": []})
        e["cell_nodes"].append(c["name"])
        e["points"] += c["own_points"]
    for e in hws.values():
        pts = [tg for tg in tags if tg in set(e["points"])]
        pts = [TT] + [tg for tg in pts if tg != TT]
        if args.smoke:
            pts = pts[:cfg["smoke"]["max_points_per_hardware"]]
        e["points"] = pts
    n = cfg["smoke"]["n_instances"] if args.smoke else cfg["pools"]["n_instances"]
    plan = {"tags": tags, "n_instances": n, "smoke": bool(args.smoke), "cell_nodes": cns, "hardware": hws}
    write_json(run / "plan.json", plan, indent=1)
    write_json(run / "config_used.json", cfg)
    write_json(run / "run_info_init.json", {"experiment": "S4n", "phase": "init", "smoke": bool(args.smoke),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg, jcfg, tags)})
    for c in cns.values():
        log(f"{c['name']}: roles {[ro['group'] for ro in c['roles']]}, limit {c['limit_min']:.4f}, worst error "
            f"{c['worst_error']['point']} ({c['worst_error']['ratio']:.3f}), worst clipping {c['worst_clip']['point']} "
            f"({c['worst_clip']['c_top']:.4f})")
    for e in hws.values():
        log(f"{e['name']}: points {e['points']}, cell-nodes {e['cell_nodes']}")
    log(f"{len(cns)} cell-nodes, {len(hws)} hardware cells, {sum(len(e['points']) for e in hws.values())} instruments, "
        f"{n} instances")
    print(run.relative_to(ROOT))
    return 0


# --------------------------------------------------------------------------------------------- phases: build
def build_job(job: dict) -> dict:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg = load_all()
    run, tg, n = Path(job["run"]), job["tag"], job["n"]
    hw = tuple(job["hw"])
    k, inv, w, l = hw
    out = run / "instruments" / f"{hw_name(hw)}@{tg}.npz"
    summ = out.with_suffix(".json")
    if summ.exists():
        return json.loads(summ.read_text())
    log = make_logger(out.with_suffix(".log"), echo=False)
    t0 = time.time()
    occ = h.occupancy(gcfg)
    ev = M.Evaluator(jcfg, cfg4, e3b, p0cfg, lambda *a, **kw: None, occ)
    m = ev.model(tg, 0.0)
    corner, temp, _ = j.parse_tag(tg)
    lib = j.lib_of(jcfg, corner)
    log(f"{hw_name(hw)} at {tg}: lib {lib.relative_to(ROOT)}, {temp} C, VDD {m.vdd} V, {n} instances")
    pools = build_pools(cfg4, lib, temp, m.vdd, k, s4.inv_dict(m.e3b, inv), w, l, n, log)
    save_pools(pools, out)
    t_build = time.time() - t0
    a_e4 = E4.a_uniform(float(cfg4["times_inference_s"]["1y"]), cfg4["pcm_model"]["t0"])
    nominal = {"L6T": float(pools["L6T"].v_sp[0]), "UINV": float(pools["UINV"].v_sp[0]),
               "model_L6T": float(m.pd(k)["vsw_nom"]), "model_UINV": float(m.ys(inv, k)["vy_star_nom"])}
    r1 = {"L6T": abs(nominal["L6T"] - nominal["model_L6T"]), "UINV": abs(nominal["UINV"] - nominal["model_UINV"]),
          "a_1y": abs(float(m.a["1y"]) - a_e4)}
    r1["pass"] = bool(r1["L6T"] <= 1e-6 and r1["UINV"] <= 1e-6 and r1["a_1y"] <= 1e-12)
    model = {cn["name"]: model_values(ev, m, jcfg, occ, tg, cn) for cn in job["cell_nodes"]}
    r0 = None
    if tg == TT:
        for ref in cfg["stored_reference"]["instruments"]:
            if (ref["k"], ref["inv"], ref["w"], ref["l"]) == hw:
                st = E4.Instrument.load(ROOT / ref["run"] / ref["file"])
                r0 = {"reference": f"{ref['run']}/{ref['file']}", "design": ref["design"]}
                for t in TYPES:
                    r0[t] = compare_pools(st.pools[(ref["design"], t)], pools[t], n)
                r0["pass"] = bool(all(r0[t]["pass"] for t in TYPES))
    res = {"hw": list(hw), "tag": tg, "n": n, "lib": str(lib.relative_to(ROOT)), "temp_c": temp, "vdd": m.vdd,
           "instrument": out.name, "sha256": sha256_file(out), "nominal": nominal, "R1n": r1, "R0n": r0,
           "model": model, "a_1y": float(m.a["1y"]), "elapsed_build_s": round(t_build, 1),
           "elapsed_s": round(time.time() - t0, 1)}
    tmp = summ.with_suffix(".tmp")
    write_json(tmp, s4.clean(res), indent=1)
    os.replace(tmp, summ)
    log(f"done: R1n {r1}, R0n {None if r0 is None else r0['pass']} ({res['elapsed_s']} s)")
    return res


def phase_build(args) -> int:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg = load_all()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    log = make_logger(run / "run.log")
    (run / "instruments").mkdir(exist_ok=True)
    info = {"experiment": "S4n", "phase": "build", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg, jcfg, plan["tags"]), "workers": args.workers}
    write_json(run / "run_info_build.json", info)
    jobs = []
    for e in plan["hardware"].values():
        cns = [plan["cell_nodes"][nm] for nm in e["cell_nodes"]]
        for tg in e["points"]:
            jobs.append({"run": str(run), "hw": e["hw"], "tag": tg, "n": plan["n_instances"], "cell_nodes": cns})
    log(f"build: {len(jobs)} instruments on {args.workers} processes")
    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(build_job, jb): jb for jb in jobs}
        for f in as_completed(futs):
            r = f.result()
            results.append(r)
            log(f"{hw_name(r['hw'])}@{r['tag']}: built in {r['elapsed_build_s']} s, total {r['elapsed_s']} s; "
                f"R1n {r['R1n']['pass']}; R0n {None if r['R0n'] is None else r['R0n']['pass']} "
                f"({time.time() - t0:.0f} s)")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "instruments": {f"{hw_name(r['hw'])}@{r['tag']}": r["sha256"] for r in results}})
    write_json(run / "run_info_build.json", info)
    log(f"build phase done ({info['elapsed_s']} s)")
    return 0


# --------------------------------------------------------------------------------------------- system pieces
_BUNDLES: Dict[tuple, dict] = {}


def bundle(ds: str, split: int, bits: int) -> dict:
    """Forest of one dataset and split (E4/E5 procedure), cached per process."""
    if (ds, split) not in _BUNDLES:
        b = dataset_bundle(ds, split)
        rows = b["rows"]
        _BUNDLES[(ds, split)] = {"rows": rows, "theta": quantize(rows.cons_thr, bits), "kind": rows.cons_kind,
                                 "x": b["x_te"], "y": b["y_te"], "classes": b["rf"].classes_, "rf": b["rf"]}
    return _BUNDLES[(ds, split)]


def cell_cfg_of(cfg4: dict, e3b: dict, key: tuple, n: int) -> dict:
    fam, node, d, k, inv, w, l = key
    return s4.cell_cfg(cfg4, e3b, {"id": DESIGN, "k": k, "inv": inv, "d_v": d, "lower": [w, l]}, n)


def cell_levels(inst, cfg_c: dict, node: str, n: int, a: float) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """Every pool instance at every level: error (LSB) and clipping, uniform drift a with a_hat = a."""
    cm = E4.CellModel(inst, cfg_c, DESIGN, "6T2M")
    idx = np.arange(1, n + 1)
    out = {}
    for kd, t in enumerate(TYPES):
        e = np.empty((16, n))
        cl = np.empty((16, n), dtype=bool)
        kind = np.full(n, kd)
        for lev in range(16):
            theta = np.full(n, lev / 15.0)
            g_t, c_ = cm.targets(theta, kind, idx)
            e[lev] = LSB * (cm.theta_eff(a * g_t, kind, idx, node, a) - theta)
            cl[lev] = c_
        out[t] = (e, cl)
    return out


def level_stats(e: np.ndarray, cl: np.ndarray) -> dict:
    ok = ~cl & (np.abs(e) <= LSB)
    n_ok = ok.sum(axis=1)
    s2 = np.where(ok, e ** 2, 0.0).sum(axis=1)
    s1 = np.where(ok, e, 0.0).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        r_ = np.sqrt(s2 / n_ok)
        mean = s1 / n_ok
    return {"rms": r_.tolist(), "mean": mean.tolist(), "n_ok": n_ok.tolist(), "n_clipped": cl.sum(axis=1).tolist(),
            "n_extreme": (~cl & (np.abs(e) > LSB)).sum(axis=1).tolist()}


def boot_enc(levels: Dict[str, Tuple[np.ndarray, np.ndarray]], top: int, reps: int, seed: list) -> dict:
    """Percentile 95 % intervals of the rms over the encoded levels per type and of their maximum; instances are
    resampled with replacement, one draw for all levels of a type."""
    rng = np.random.default_rng(seed)
    vals = {}
    for t in TYPES:
        e, cl = levels[t]
        ok = (~cl & (np.abs(e) <= LSB))[:top + 1]
        e2 = np.where(ok, e[:top + 1] ** 2, 0.0)
        n = e.shape[1]
        v = np.empty(reps)
        for b0 in range(0, reps, 100):
            nb = min(100, reps - b0)
            wts = np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(nb)]).astype(float)
            ms = (wts @ e2.T) / np.maximum(wts @ ok.T.astype(float), 1.0)
            v[b0:b0 + nb] = np.sqrt(ms.mean(axis=1))
        vals[t] = v
    vals["e_sys"] = np.maximum(vals["L6T"], vals["UINV"])
    return {q: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for q, v in vals.items()}


def forest_units(cfg4: dict, cfg5: dict, smoke_cfg: dict = None) -> List[tuple]:
    names = list(cfg4["datasets"])
    if smoke_cfg:
        return [(ds, sp, sd) for ds in smoke_cfg["datasets"] for sp in smoke_cfg["split_seeds"]
                for sd in range(smoke_cfg["device_seeds"])]
    s_ = cfg5["full_set"]
    return [(ds, sp, sd) for ds in names for sp in s_["split_seeds"] for sd in range(s_["device_seeds"])]


def forest_stats(job: dict, inst, cfg4: dict, e3b: dict, log) -> dict:
    """The forest set for one cell at one point: bound statistics (unif, all) at 1 year and the accuracy loss."""
    key = tuple(job["key"])
    n, top, nodes = job["n"], job["top"], job["nodes"]
    cfg_c = cell_cfg_of(cfg4, e3b, key, n)
    p, rep = E5.pcm_setup(cfg4)
    times = cfg4["times_inference_s"]
    t_idx, t_inf = list(times).index("1y"), float(times["1y"])
    a = E4.a_uniform(t_inf, cfg4["pcm_model"]["t0"])
    names = list(cfg4["datasets"])
    thr = (0.5, 1.0, 2.0)
    acc_u: Dict[str, list] = {}
    acc_a: Dict[str, list] = {}
    hists = {nm: {t: np.zeros(16, dtype=np.int64) for t in TYPES} for nm in ("unclipped", "analog", "clipped")}
    acc_rows = []
    ideal_cache: Dict[tuple, float] = {}
    t0 = time.time()
    for ds, split, seed in job["units"]:
        b = bundle(ds, split, cfg4["bits"])
        theta, kind = b["theta"], b["kind"]
        lev = np.round(theta * 15).astype(int)
        analog = lev <= top
        draws, idx = E4.forest_state(cfg4, names.index(ds), split, seed, theta.size, n)
        cm = E4.CellModel(inst, cfg_c, DESIGN, "6T2M")
        g_t, clipped = cm.targets(theta, kind, idx)
        for kd, t in enumerate(TYPES):
            sel = (kind == kd) & analog
            hists["analog"][t] += np.bincount(lev[sel], minlength=16)
            hists["clipped"][t] += np.bincount(lev[sel & clipped], minlength=16)
            hists["unclipped"][t] += np.bincount(lev[sel & ~clipped], minlength=16)
        if job["accuracy"]:
            ck = (ds, split)
            if ck not in ideal_cache:
                ideal_cache[ck] = accuracy(b, theta, analog)
        g_all, a_hat = (E4.pcm_states(g_t, draws, "all", t_idx, t_inf, p, rep) if "all" in job["conditions"]
                        else (None, None))
        for node in nodes:
            th_u = cm.theta_eff(a * g_t, kind, idx, node, a)
            e_u = LSB * (th_u - theta)
            for kd, t in enumerate(TYPES):
                ek = e_u[(kind == kd) & analog & ~clipped]
                big = np.abs(ek) > LSB
                v = acc_u.setdefault(f"{t}|{node}", [0, 0, 0.0, 0.0])
                v[0] += int((~big).sum())
                v[1] += int(big.sum())
                v[2] += float(np.sum(ek[~big] ** 2))
                v[3] = max(v[3], float(np.max(np.abs(ek[~big]))) if (~big).any() else 0.0)
            row = {"dataset": ds, "split": split, "seed": seed, "node": node}
            if job["accuracy"]:
                row["acc_ref"] = ideal_cache[(ds, split)]
                row["acc_unif"] = accuracy(b, th_u, analog)
            if g_all is not None:
                th_a = cm.theta_eff(g_all, kind, idx, node, a_hat)
                e_a = LSB * (th_a - theta)
                for kd, t in enumerate(TYPES):
                    ek = e_a[(kind == kd) & analog]
                    ae = np.abs(ek)
                    big = ae > LSB
                    v = acc_a.setdefault(f"{t}|{node}", [0, 0, 0.0, 0] + [0] * len(thr))
                    v[0] += int(ek.size)
                    v[1] += int(big.sum())
                    v[2] += float(np.sum(ek[~big] ** 2))
                    v[3] += int((~big).sum())
                    for i_, q in enumerate(thr):
                        v[4 + i_] += int(np.sum(ae > q))
                if job["accuracy"]:
                    row["acc_all"] = accuracy(b, th_a, analog)
            acc_rows.append(row)
    unif = {kk: {"n": v[0], "n_extreme": v[1], "rms_lsb": math.sqrt(v[2] / v[0]) if v[0] else math.nan,
                 "max_abs_lsb": v[3]} for kk, v in acc_u.items()}
    allc = {kk: {"n": v[0], "n_extreme": v[1], "rms_noext_lsb": math.sqrt(v[2] / v[3]) if v[3] else math.nan,
                 **{f"p_exc_{q:g}": v[4 + i_] / v[0] for i_, q in enumerate(thr)}} for kk, v in acc_a.items()}
    out = {"unif": unif, "all": allc, "hist": {nm: {t: hh.tolist() for t, hh in d_.items()} for nm, d_ in hists.items()},
           "units": len(job["units"]), "elapsed_s": round(time.time() - t0, 1)}
    if job["accuracy"]:
        out["accuracy"] = summarize_accuracy(acc_rows, nodes, "all" in job["conditions"])
        out["accuracy_rows"] = acc_rows
    return out


def accuracy(b: dict, th_eff: np.ndarray, analog: np.ndarray) -> float:
    """Accuracy with bound violations only; digital constraints (W14 level 15) at X_DIGITAL."""
    th = np.where(analog, th_eff, X_DIGITAL)
    pred, _, _ = vote(violation_match(b["x"], b["rows"], th), b["rows"], b["classes"])
    return float(np.mean(pred == b["y"]))


def summarize_accuracy(rows: List[dict], nodes: List[str], with_all: bool) -> dict:
    out = {}
    for node in nodes:
        for cond in (("unif", "all") if with_all else ("unif",)):
            per_ds: Dict[str, list] = {}
            for r in rows:
                if r["node"] == node:
                    per_ds.setdefault(r["dataset"], []).append(100.0 * (r["acc_ref"] - r[f"acc_{cond}"]))
            means = {ds: float(np.mean(v)) for ds, v in per_ds.items()}
            out[f"{node}|{cond}"] = {"mean_loss_pp": float(np.mean(list(means.values()))), "per_dataset_pp": means,
                                     "max_unit_loss_pp": float(max(max(v) for v in per_ds.values()))}
    return out


def system_job(job: dict) -> dict:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg = load_all()
    out_p = Path(job["out"])
    if out_p.exists():
        return json.loads(out_p.read_text())
    log = make_logger(out_p.with_suffix(".log"), echo=False)
    t0 = time.time()
    inst = load_pools(Path(job["instrument"]))
    if sha256_file(Path(job["instrument"])) != job["instrument_sha256"]:
        raise RuntimeError(f"{job['instrument']} changed since the build phase")
    res = {"name": job["name"], "tag": job["tag"], "key": job["key"], "enc": job["enc"], "top": job["top"],
           "nodes": job["nodes"]}
    if job["cell_level"]:
        a = E4.a_uniform(float(cfg4["times_inference_s"]["1y"]), cfg4["pcm_model"]["t0"])
        cfg_c = cell_cfg_of(cfg4, e3b, tuple(job["key"]), job["n"])
        lv = cell_levels(inst, cfg_c, job["nodes"][0], job["n"], a)
        stats = {t: level_stats(*lv[t]) for t in TYPES}
        enc = {t: rms(np.asarray(stats[t]["rms"], float)[:job["top"] + 1]) for t in TYPES}
        res["cell"] = {"levels": stats, "enc": enc, "e_sys": max(enc.values()),
                       "bootstrap95": boot_enc(lv, job["top"], job["boot_reps"], job["boot_seed"])}
        log(f"cell level: {enc} ({time.time() - t0:.0f} s)")
    res["forest"] = forest_stats(job, inst, cfg4, e3b, log)
    res["elapsed_s"] = round(time.time() - t0, 1)
    tmp = out_p.with_suffix(".tmp")
    write_json(tmp, s4.clean(res), indent=1)
    os.replace(tmp, out_p)
    log(f"done ({res['elapsed_s']} s)")
    return res


def check_n5(cfg4: dict, units: List[tuple]) -> dict:
    """W14 encoding: the ideal CAM with level-15 constraints digital equals the quantized tree traversal."""
    rows_out = []
    for ds, split in dict.fromkeys((u[0], u[1]) for u in units):
        b = bundle(ds, split, cfg4["bits"])
        lev = np.round(b["theta"] * 15).astype(int)
        th = np.where(lev <= 14, b["theta"], X_DIGITAL)
        pred, _ = cam_predict(b["x"], b["rows"], th)
        ref = traverse_quantized(b["rf"], b["x"], cfg4["bits"]).argmax(axis=1)
        rows_out.append({"dataset": ds, "split": split, "n_test": int(b["x"].shape[0]),
                         "mismatches": int(np.sum(pred != ref)), "x_min": float(b["x"].min()),
                         "x_max": float(b["x"].max()), "n_level15": int(np.sum(lev == 15)),
                         "n_level15_lower": int(np.sum((lev == 15) & (b["kind"] == 0))),
                         "n_constraints": int(lev.size)})
    ok = all(r["mismatches"] == 0 and r["x_min"] >= 0.0 and r["x_max"] <= 1.0 for r in rows_out)
    return {"rows": rows_out, "pass": bool(ok)}


def phase_system(args) -> int:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg = load_all()
    cfg5 = json.loads((ROOT / cfg["reuse"]["e5_config"]).read_text())
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    log = make_logger(run / "run.log")
    sysdir = run / "system"
    sysdir.mkdir(exist_ok=True)
    info = {"experiment": "S4n", "phase": "system", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg, jcfg, plan["tags"]), "workers": args.workers}
    write_json(run / "run_info_system.json", info)
    smoke = plan["smoke"]
    units = forest_units(cfg4, cfg5, cfg["smoke"] if smoke else None)
    builds = {}
    for e in plan["hardware"].values():
        for tg in e["points"]:
            b = json.loads((run / "instruments" / f"{e['name']}@{tg}.json").read_text())
            builds[(e["name"], tg)] = b
    reps = cfg["smoke"]["bootstrap_replicates"] if smoke else cfg["cell_level"]["bootstrap"]["replicates"]
    jobs = []
    for e in plan["hardware"].values():
        for nm in e["cell_nodes"]:
            cn = plan["cell_nodes"][nm]
            for i_t, tg in enumerate(e["points"]):
                b = builds[(e["name"], tg)]
                jobs.append({"name": nm, "tag": tg, "key": cn["key"], "enc": cn["enc"], "top": TOP[cn["enc"]],
                             "nodes": [cn["node"]], "n": plan["n_instances"], "units": units,
                             "conditions": ["unif", "all"], "accuracy": True, "cell_level": True,
                             "instrument": str(run / "instruments" / b["instrument"]), "instrument_sha256": b["sha256"],
                             "boot_reps": reps,
                             "boot_seed": [cfg["base_seed"], zlib.crc32(nm.encode()), plan["tags"].index(tg)],
                             "out": str(sysdir / f"{nm}@{tg}.json")})
    if not smoke:                                         # R0n: stored S4g / S4e system results at tt
        for ref in cfg["stored_reference"]["system"]:
            cell = next(c for c in json.loads((ROOT / ref["run"] / "cells.json").read_text())["cells"]
                        if c["id"] == ref["cell"])
            key = norm(("ref", "ref", cell["d_v"], cell["k"], cell["inv"], cell["lower"][0], cell["lower"][1]))
            b = builds.get((hw_name(hw_of(key)), TT))
            if b is None:
                raise RuntimeError(f"no tt27 instrument for the stored cell {ref['cell']}")
            jobs.append({"name": f"R0n_{ref['cell']}", "tag": TT, "key": list(key), "enc": "W15", "top": 15,
                         "nodes": ref["nodes"], "n": plan["n_instances"], "units": units, "conditions": ["unif"],
                         "accuracy": False, "cell_level": False,
                         "instrument": str(run / "instruments" / b["instrument"]), "instrument_sha256": b["sha256"],
                         "out": str(sysdir / f"R0n_{ref['cell']}.json")})
    n5 = check_n5(cfg4, units)
    write_json(sysdir / "N5.json", n5, indent=1)
    log(f"N5: {'pass' if n5['pass'] else 'FAIL'} ({sum(r['mismatches'] for r in n5['rows'])} mismatches, "
        f"{len(n5['rows'])} forests)")
    log(f"system: {len(jobs)} jobs, {len(units)} forest units each, on {args.workers} processes")
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(system_job, jb): jb for jb in jobs}
        for f in as_completed(futs):
            r = f.result()
            msg = f"{r['name']}@{r['tag']}: {r['elapsed_s']} s"
            if "cell" in r:
                msg += f"; e_sys {r['cell']['e_sys']:.4f}"
            log(msg + f" ({time.time() - t0:.0f} s)")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "jobs": len(jobs), "units": len(units)})
    write_json(run / "run_info_system.json", info)
    log(f"system phase done ({info['elapsed_s']} s)")
    return 0


# --------------------------------------------------------------------------------------------- phases: decide
def within(model: float, sim: float, tol: dict) -> bool:
    return bool(abs(model - sim) <= max(tol["rel"] * sim, tol["abs_lsb"]))


def two_prop_p(x1: int, n1: int, x2: int, n2: int) -> float:
    if n1 == 0 or n2 == 0:
        return math.nan
    p = (x1 + x2) / (n1 + n2)
    if p in (0.0, 1.0):
        return 1.0
    z = (x1 / n1 - x2 / n2) / math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    return math.erfc(abs(z) / math.sqrt(2.0))


def stored_mc(cfg: dict) -> Dict[tuple, Dict[str, List[int]]]:
    """Stored Monte Carlo records pooled per (D, k, inverter, W, L, point, encoding level set, branch):
    (n_clipped per level, n_valid per level)."""
    r = cfg["reuse"]
    out: Dict[tuple, dict] = {}
    srcs = [(ROOT / r["s4mc_run"] / "mc_selected.json", "W14"), (ROOT / r["s4mc_run"] / "mc_rejected.json", "W14"),
            (ROOT / r["s4md_run"] / "mc.json", "W14"), (ROOT / r["s4me_run"] / "mc.json", "W15")]
    for path, enc in srcs:
        for x in json.loads(path.read_text())["rows"]:
            hw = x["hw"]
            if isinstance(hw[0], str):                     # S4mc: [family, D, k, inverter, W, L]
                hw = hw[1:]
            d, k, inv, w, l = hw
            key = (round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6), x["pvt"], enc,
                   x["branch"])
            v = out.setdefault(key, {"n_clipped": np.zeros(16, dtype=np.int64), "n_valid": np.zeros(16, dtype=np.int64),
                                     "records": 0})
            v["n_clipped"] += np.asarray(x["n_clipped"], dtype=np.int64)
            v["n_valid"] += np.asarray(x["n_valid"], dtype=np.int64)
            v["records"] += 1
    return out


def phase_decide(args) -> int:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg = load_all()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    log = make_logger(run / "decide.log")
    write_json(run / "run_info_decide.json", {"experiment": "S4n", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg, jcfg, plan["tags"])})
    tol = cfg["tolerance"]
    smoke = plan["smoke"]
    sysdir = run / "system"
    cns, hws = plan["cell_nodes"], plan["hardware"]
    builds = {(e["name"], tg): json.loads((run / "instruments" / f"{e['name']}@{tg}.json").read_text())
              for e in hws.values() for tg in e["points"]}
    sysres = {(nm, tg): json.loads((sysdir / f"{nm}@{tg}.json").read_text())
              for e in hws.values() for nm in e["cell_nodes"] for tg in e["points"]}
    w14, w15 = stored_model(cfg, plan["tags"])
    out: Dict[str, object] = {"smoke": smoke}

    # checks
    r0_inst = [{"instrument": f"{nm}@{tg}", **b["R0n"]} for (nm, tg), b in builds.items() if b["R0n"] is not None]
    r0_sys = []
    if not smoke:
        for ref in cfg["stored_reference"]["system"]:
            mine = json.loads((sysdir / f"R0n_{ref['cell']}.json").read_text())["forest"]
            st = json.loads((ROOT / ref["run"] / "system" / ref["cell"] / "unclipped.json").read_text())
            for node in ref["nodes"]:
                for t in TYPES:
                    a_, b_ = mine["unif"][f"{t}|{node}"], st["rms"][f"{t}|1y|{node}"]
                    rel = abs(a_["rms_lsb"] / b_["rms_lsb"] - 1)
                    r0_sys.append({"cell": ref["cell"], "node": node, "type": t, "n": a_["n"], "n_stored": b_["n"],
                                   "n_extreme": a_["n_extreme"], "n_extreme_stored": b_["n_extreme"],
                                   "rms": a_["rms_lsb"], "rms_stored": b_["rms_lsb"], "rel_diff": rel,
                                   "max_abs": a_["max_abs_lsb"], "max_abs_stored": b_["max_abs_lsb"],
                                   "pass": bool(a_["n"] == b_["n"] and a_["n_extreme"] == b_["n_extreme"]
                                                and rel <= 1e-9)})
            for t in TYPES:
                same = mine["hist"]["unclipped"][t] == st["hist"][t]
                r0_sys.append({"cell": ref["cell"], "type": t, "what": "level histogram of unclipped bounds",
                               "pass": bool(same)})
    r0_ok = bool(r0_inst and all(x["pass"] for x in r0_inst) and (smoke or (r0_sys and all(x["pass"] for x in r0_sys))))
    r1 = [{"instrument": f"{nm}@{tg}", **b["R1n"]} for (nm, tg), b in builds.items()]
    r2 = []
    for (hwn, tg), b in builds.items():
        for nm, mv in b["model"].items():
            cn = cns[nm]
            key = tuple(cn["key"])
            ccol = "c14" if cn["enc"] == "W14" else "c15"
            diffs = {col: abs(mv["cols"][col] - stored_value(w14, w15, cn["enc"], tg, key, col)) for col in mv["cols"]}
            diffs[ccol] = abs(mv[ccol] - stored_value(w14, w15, cn["enc"], tg, key, ccol))
            base = "e14" if cn["enc"] == "W14" else "e_cell"
            diffs[base] = abs(mv[base] - stored_value(w14, w15, cn["enc"], tg, key, base))
            r2.append({"cell_node": nm, "point": tg, "max_abs_diff": max(diffs.values()), "diffs": diffs,
                       "pass": bool(all(np.isfinite(v) and v <= 1e-9 for v in diffs.values()))})
    n5 = json.loads((sysdir / "N5.json").read_text())
    checks = {"R0n": {"instruments": r0_inst, "system": r0_sys if not smoke else "not evaluated in a smoke run",
                      "pass": r0_ok},
              "R1n": {"rows": r1, "max_L6T_V": max(x["L6T"] for x in r1), "max_UINV_V": max(x["UINV"] for x in r1),
                      "pass": all(x["pass"] for x in r1)},
              "R2n": {"rows": r2, "max_abs_diff": max(x["max_abs_diff"] for x in r2), "pass": all(x["pass"] for x in r2)},
              "N5": {"pass": n5["pass"], "mismatches": sum(r["mismatches"] for r in n5["rows"])}}
    out["checks"] = {k_: v["pass"] for k_, v in checks.items()}
    out["check_details"] = checks

    # D1, D2: cell level
    d1, d2 = [], []
    for (nm, tg), r in sysres.items():
        cn = cns[nm]
        top = TOP[cn["enc"]]
        hwn = hw_name(cn["hw"])
        mv = builds[(hwn, tg)]["model"][nm]
        for t in TYPES:
            mod = rms(np.asarray(mv["per_level"][t], float)[:top + 1])
            sim = r["cell"]["enc"][t]
            sl = np.asarray(r["cell"]["levels"][t]["rms"], float)
            ml = np.asarray(mv["per_level"][t], float)
            d1.append({"cell_node": nm, "point": tg, "type": t, "model_lsb": mod, "system_lsb": sim,
                       "model_over_system": mod / sim, "boot95": r["cell"]["bootstrap95"][t],
                       "max_level_rel": float(np.nanmax(np.abs(ml[:top + 1] / sl[:top + 1] - 1))),
                       "clipped_top": r["cell"]["levels"][t]["n_clipped"][top],
                       "extreme": int(sum(r["cell"]["levels"][t]["n_extreme"][:top + 1])),
                       "pass": within(mod, sim, tol)})
        e_sys = r["cell"]["e_sys"]
        e_mod = max(rms(np.asarray(mv["per_level"][t], float)[:top + 1]) for t in TYPES)
        lim = cn["limit_min"]
        b95 = r["cell"]["bootstrap95"]["e_sys"]
        d2.append({"cell_node": nm, "point": tg, "enc": cn["enc"], "limit": lim, "e_sys": e_sys, "e_model": e_mod,
                   "e_sys_over_limit": e_sys / lim, "e_model_over_limit": e_mod / lim,
                   "boot95_over_limit": [b95[0] / lim, b95[1] / lim], "pass": bool(e_sys <= lim)})
    n1_fail = [x for x in d1 if not x["pass"]]
    n2_fail = [x for x in d2 if not x["pass"]]
    # D3: forest level
    d3 = []
    for (nm, tg), r in sysres.items():
        cn = cns[nm]
        top = TOP[cn["enc"]]
        mv = builds[(hw_name(cn["hw"]), tg)]["model"][nm]
        fr = r["forest"]
        for t in TYPES:
            hh = np.asarray(fr["hist"]["unclipped"][t], float)[:top + 1]
            per = np.asarray(mv["per_level"][t], float)[:top + 1]
            pred = math.sqrt(float(np.sum(hh * per ** 2) / np.sum(hh)))
            sim = fr["unif"][f"{t}|{cn['node']}"]["rms_lsb"]
            d3.append({"cell_node": nm, "point": tg, "type": t, "weighted_model_lsb": pred, "forest_lsb": sim,
                       "model_over_forest": pred / sim, "n_bounds": fr["unif"][f"{t}|{cn['node']}"]["n"],
                       "n_extreme": fr["unif"][f"{t}|{cn['node']}"]["n_extreme"],
                       "clipped_share": float(np.sum(fr["hist"]["clipped"][t]) / max(np.sum(fr["hist"]["analog"][t]), 1)),
                       "pass": within(pred, sim, tol)})
    n3_fail = [x for x in d3 if not x["pass"]]
    # D4: clipping against the stored Monte Carlo records
    mc = stored_mc(cfg)
    d4, seen = [], set()
    for (nm, tg), r in sysres.items():
        cn = cns[nm]
        fam, node, d, k, inv, w, l = cn["key"]
        top = TOP[cn["enc"]]
        ident = (d, k, inv, w, l, tg, cn["enc"])
        if ident in seen:
            continue
        seen.add(ident)
        for t in TYPES:
            rec = mc.get((d, k, inv, w, l, tg, cn["enc"], BRANCH[t]))
            if rec is None:
                continue
            x1, n1 = int(rec["n_clipped"][top]), int(rec["n_valid"][top])
            x2 = int(r["cell"]["levels"][t]["n_clipped"][top])
            n2 = plan["n_instances"]
            pv = two_prop_p(x1, n1, x2, n2)
            d4.append({"cell": f"D{d:g}|k{k:g}|{inv}|{w:g}/{l:g}", "point": tg, "enc": cn["enc"], "level": top,
                       "branch": BRANCH[t], "stored_clipped": x1, "stored_n": n1, "stored_share": x1 / n1,
                       "stored_records": rec["records"], "pool_clipped": x2, "pool_n": n2, "pool_share": x2 / n2,
                       "model": builds[(hw_name(cn["hw"]), tg)]["model"][nm]["clip_level"][t][top],
                       "p_value": pv, "pass": bool(not (pv < cfg["n4_alpha"]))})
    n4_fail = [x for x in d4 if not x["pass"]]
    gate = all(out["checks"].values())
    if gate:
        out["decision_D1"] = ("MODEL_HOLDS_AT_WORST_POINTS" if not n1_fail
                              else f"MODEL_FAILS_AT_{len(n1_fail)}_OF_{len(d1)}")
        out["decision_D2"] = ("SELECTIONS_HOLD_IN_SYSTEM" if not n2_fail else "SELECTIONS_EXCEED_LIMIT_" + ",".join(
            f"{x['cell_node']}@{x['point']}" for x in n2_fail))
        out["decision_D3"] = ("FOREST_AGREES_WITH_MODEL" if not n3_fail
                              else f"FOREST_DIFFERS_{len(n3_fail)}_OF_{len(d3)}")
        out["decision_D4"] = ("CLIPPING_CONSISTENT_WITH_MC" if not n4_fail else "CLIPPING_INCONSISTENT_" + ",".join(
            f"{x['cell']}@{x['point']}/{x['branch']}" for x in n4_fail))
    else:
        for dk in ("D1", "D2", "D3", "D4"):
            out[f"decision_{dk}"] = "CHECKS_FAILED"
    out["D1"], out["D2"], out["D3"], out["D4"] = d1, d2, d3, d4
    # reported: forest with PCM noise and accuracy
    rep = []
    for (nm, tg), r in sysres.items():
        cn = cns[nm]
        fr = r["forest"]
        row = {"cell_node": nm, "point": tg}
        for t in TYPES:
            v = fr["all"][f"{t}|{cn['node']}"]
            row[f"all_rms_{t}"] = v["rms_noext_lsb"]
            row[f"all_p_exc1_{t}"] = v["p_exc_1"]
            row[f"unif_rms_{t}"] = fr["unif"][f"{t}|{cn['node']}"]["rms_lsb"]
        acc = fr["accuracy"]
        row["loss_unif_pp"] = acc[f"{cn['node']}|unif"]["mean_loss_pp"]
        row["loss_all_pp"] = acc[f"{cn['node']}|all"]["mean_loss_pp"]
        row["max_unit_loss_all_pp"] = acc[f"{cn['node']}|all"]["max_unit_loss_pp"]
        rep.append(row)
    out["reported"] = rep
    write_json(run / "decision.json", s4.clean(out), indent=1)
    lines = ["# S4n tables", "", f"checks: {out['checks']}", "",
             f"D1 {out['decision_D1']}; D2 {out['decision_D2']}; D3 {out['decision_D3']}; D4 {out['decision_D4']}", "",
             "## Cell level (rms over the encoded levels, LSB)", "",
             "| cell-node | point | type | model | system | model/system | boot95 |", "|---|---|---|---|---|---|---|"]
    for x in d1:
        lines.append(f"| {x['cell_node']} | {x['point']} | {x['type']} | {x['model_lsb']:.4f} | {x['system_lsb']:.4f} | "
                     f"{x['model_over_system']:.3f} | {x['boot95'][0]:.4f}-{x['boot95'][1]:.4f} |")
    lines += ["", "## Limits", "", "| cell-node | point | limit | e_sys/limit | e_model/limit | boot95/limit |",
              "|---|---|---|---|---|---|"]
    for x in d2:
        lines.append(f"| {x['cell_node']} | {x['point']} | {x['limit']:.4f} | {x['e_sys_over_limit']:.3f} | "
                     f"{x['e_model_over_limit']:.3f} | {x['boot95_over_limit'][0]:.3f}-{x['boot95_over_limit'][1]:.3f} |")
    lines += ["", "## Forest (unif, unclipped analog bounds)", "", "| cell-node | point | type | weighted model | forest | "
              "ratio | clipped |", "|---|---|---|---|---|---|---|"]
    for x in d3:
        lines.append(f"| {x['cell_node']} | {x['point']} | {x['type']} | {x['weighted_model_lsb']:.4f} | "
                     f"{x['forest_lsb']:.4f} | {x['model_over_forest']:.3f} | {x['clipped_share']:.4f} |")
    lines += ["", "## Clipping against stored Monte Carlo", "", "| cell | point | level | branch | stored | pool | model | p |",
              "|---|---|---|---|---|---|---|---|"]
    for x in d4:
        lines.append(f"| {x['cell']} | {x['point']} | {x['level']} | {x['branch']} | {x['stored_share']:.4f} "
                     f"({x['stored_n']}) | {x['pool_share']:.4f} ({x['pool_n']}) | {x['model']:.4f} | {x['p_value']:.3f} |")
    lines += ["", "## Reported: PCM noise (all) and accuracy loss", "",
              "| cell-node | point | all rms L6T | all rms UINV | P(|e|>1) L6T | P(|e|>1) UINV | loss unif pp | loss all pp |",
              "|---|---|---|---|---|---|---|---|"]
    for x in rep:
        lines.append(f"| {x['cell_node']} | {x['point']} | {x['all_rms_L6T']:.4f} | {x['all_rms_UINV']:.4f} | "
                     f"{x['all_p_exc1_L6T']:.4f} | {x['all_p_exc1_UINV']:.4f} | {x['loss_unif_pp']:.3f} | "
                     f"{x['loss_all_pp']:.3f} |")
    (run / "tables.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    log(f"checks {out['checks']}; D1 {out['decision_D1']}; D2 {out['decision_D2']}; D3 {out['decision_D3']}; "
        f"D4 {out['decision_D4']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    for name in ("build", "system"):
        b = sub.add_parser(name)
        b.add_argument("--run", required=True)
        b.add_argument("--workers", type=int, default=2)
    c = sub.add_parser("decide")
    c.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "build": phase_build, "system": phase_system, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
