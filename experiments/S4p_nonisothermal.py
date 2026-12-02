"""S4p: non-isothermal sign-off - the selected cells programmed at 27 C and read at -40 C and 85 C.

S4j to S4n signed the cells off isothermally (threshold-verify programming and read at the same PVT point). Here every
cell-node of S4n (the S4md and S4me selections) is programmed at 27 C and read at -40 C and 85 C after one year of drift,
at 1.8 V, at tt and at the corners of its worst isothermal error points:
  - the same E4 pool instances (S4n builder) at the programming and at the read temperature; pools of the S4n run are
    reused where the same hardware and point were built there;
  - references at read: tracked (V_SL = V_sp,nom(T) + D_eff and the input map from the nominal lower divider at T) or
    untracked (both at their 27 C values);
  - cell level (every instance and level) and forest level (S4n forest statistics, programming and read on different
    pools); isothermal statistics at the same points for comparison;
  - aging sensitivity: input-referred error per mV of a random threshold shift of the divider and of a switching-point
    shift after programming, per level, from the nominal curves of the 27 C pools.

    python experiments/S4p_nonisothermal.py init [--smoke]
    python experiments/S4p_nonisothermal.py build --run results/S4p_<stamp> [--workers 2]
    python experiments/S4p_nonisothermal.py system --run results/S4p_<stamp> [--workers 2]
    python experiments/S4p_nonisothermal.py decide --run results/S4p_<stamp>

Plan: experiments/S4p_config.json; written description: experiments/S4p_protocol.md.
A build or system job whose output exists is skipped, so a phase can be resumed.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4n_system_pvt as N  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

E4, E5, j, s4 = N.E4, N.E5, N.j, N.s4
CFG_PATH = ROOT / "experiments" / "S4p_config.json"
PROTOCOL = ROOT / "experiments" / "S4p_protocol.md"
LSB, TYPES, TOP, DESIGN, X_DIGITAL = N.LSB, N.TYPES, N.TOP, N.DESIGN, N.X_DIGITAL
TEMPS_READ = ("m40", "85")


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict, plan: dict = None) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), PROTOCOL]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k != "note" and (ROOT / v).is_file()]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("row_model", "spice_iv", "branch_post", "inverter", "acam",
                                                       "pcm_model", "trees", "law_predict", "pcm_iv", "io_utils",
                                                       "sky130_models")]
    files += [ROOT / "experiments" / f for f in ("E4_forest_system.py", "E5_reliability_cost.py", "S4_cell_system.py",
                                                 "S4j_pvt_extended.py", "S4m_level15.py", "S4mc_check.py",
                                                 "S4l_window.py", "S4h_pvt_pcm.py", "S4e_cell_system.py")]
    out = {str(p.relative_to(ROOT)): sha256_file(p) for p in dict.fromkeys(files) if p.is_file()}
    if plan is not None:
        for v in plan["instruments"].values():
            if v["source"] == "reused":
                p = ROOT / v["path"]
                out[str(p.relative_to(ROOT))] = sha256_file(p)
    return out


def tag_of(corner: str, t: str) -> str:
    return f"{corner}{t}"


# --------------------------------------------------------------------------------------------- init
def phase_init(args) -> int:
    cfg = load_cfg()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    log = make_logger(run / "run.log")
    s4n_run = ROOT / cfg["reuse"]["s4n_smoke_run" if args.smoke else "s4n_run"]
    nplan = json.loads((s4n_run / "plan.json").read_text())
    cns = nplan["cell_nodes"]
    if args.smoke:
        keep = {N.norm(N.parse_ks(s)) for s in cfg["smoke"]["cells"]}
        cns = {nm: c for nm, c in cns.items() if tuple(c["key"]) in keep}
    hws: Dict[str, dict] = {}
    for c in cns.values():
        e = hws.setdefault(N.hw_name(c["hw"]), {"name": N.hw_name(c["hw"]), "hw": c["hw"], "cell_nodes": [],
                                               "corners": ["tt"]})
        e["cell_nodes"].append(c["name"])
        corner = c["worst_error"]["point"][:2]
        if corner not in e["corners"]:
            e["corners"].append(corner)
    if args.smoke:
        for e in hws.values():
            e["corners"] = [c for c in cfg["smoke"]["corners"]]
    n = cfg["smoke"]["n_instances"] if args.smoke else nplan["n_instances"]
    instruments = {}
    for e in hws.values():
        for corner in e["corners"]:
            for t in ("27",) + TEMPS_READ:
                tg = tag_of(corner, t)
                src = s4n_run / "instruments" / f"{e['name']}@{tg}.npz"
                rec = s4n_run / "instruments" / f"{e['name']}@{tg}.json"
                if rec.exists():
                    b = json.loads(rec.read_text())
                    if b["n"] != n:
                        raise RuntimeError(f"{src}: {b['n']} instances, {n} needed")
                    instruments[f"{e['name']}@{tg}"] = {"hw": e["hw"], "tag": tg, "source": "reused",
                                                        "path": str(src.relative_to(ROOT)), "sha256_s4n": b["sha256"]}
                else:
                    instruments[f"{e['name']}@{tg}"] = {"hw": e["hw"], "tag": tg, "source": "built",
                                                        "path": str((run / "instruments" / f"{e['name']}@{tg}.npz")
                                                                    .relative_to(ROOT))}
    plan = {"tags": nplan["tags"], "n_instances": n, "smoke": bool(args.smoke), "s4n_run": str(s4n_run.relative_to(ROOT)),
            "cell_nodes": cns, "hardware": hws, "instruments": instruments}
    write_json(run / "plan.json", plan, indent=1)
    write_json(run / "config_used.json", cfg)
    write_json(run / "run_info_init.json", {"experiment": "S4p", "phase": "init", "smoke": bool(args.smoke),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg, plan)})
    for e in hws.values():
        log(f"{e['name']}: corners {e['corners']}, cell-nodes {e['cell_nodes']}")
    nb = sum(1 for v in instruments.values() if v["source"] == "built")
    log(f"{len(cns)} cell-nodes, {len(hws)} hardware cells, {len(instruments)} pools ({nb} to build, "
        f"{len(instruments) - nb} reused from {s4n_run.relative_to(ROOT)}), {n} instances")
    print(run.relative_to(ROOT))
    return 0


# --------------------------------------------------------------------------------------------- build
def phase_build(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    log = make_logger(run / "run.log")
    (run / "instruments").mkdir(exist_ok=True)
    info = {"experiment": "S4p", "phase": "build", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg, plan), "workers": args.workers}
    write_json(run / "run_info_build.json", info)
    jobs = []
    for nm, v in plan["instruments"].items():
        if v["source"] != "built":
            continue
        e = plan["hardware"][N.hw_name(v["hw"])]
        jobs.append({"run": str(run), "hw": v["hw"], "tag": v["tag"], "n": plan["n_instances"],
                     "cell_nodes": [plan["cell_nodes"][c] for c in e["cell_nodes"]]})
    log(f"build: {len(jobs)} pools on {args.workers} processes")
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(N.build_job, jb): jb for jb in jobs}
        for f in as_completed(futs):
            r = f.result()
            log(f"{N.hw_name(r['hw'])}@{r['tag']}: built in {r['elapsed_build_s']} s; R1n {r['R1n']['pass']} "
                f"({time.time() - t0:.0f} s)")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1)})
    write_json(run / "run_info_build.json", info)
    log(f"build phase done ({info['elapsed_s']} s)")
    return 0


# --------------------------------------------------------------------------------------------- evaluation pieces
def cell_levels_2(inst_p, inst_r, cfg_c: dict, node: str, n: int, a: float, refs: str) -> Dict[str, tuple]:
    """Programming on inst_p, read on inst_r; refs 'tracked' (V_SL and map of the read pool) or 'untracked' (V_SL and
    map of the programming pool)."""
    cm_p = E4.CellModel(inst_p, cfg_c, DESIGN, "6T2M")
    cm_r = E4.CellModel(inst_r, cfg_c, DESIGN, "6T2M")
    if refs == "untracked":
        cm_r.v_sp_nom = dict(cm_p.v_sp_nom)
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
            e[lev] = LSB * (cm_r.theta_eff(a * g_t, kind, idx, node, a) - theta)
            cl[lev] = c_
        out[t] = (e, cl)
    return out


def summarize(lv: Dict[str, tuple], top: int, reps: int = 0, seed: list = None) -> dict:
    stats = {t: N.level_stats(*lv[t]) for t in TYPES}
    enc = {t: N.rms(np.asarray(stats[t]["rms"], float)[:top + 1]) for t in TYPES}
    out = {"levels": stats, "enc": enc, "e_sys": max(enc.values())}
    if reps:
        out["bootstrap95"] = N.boot_enc(lv, top, reps, seed)
    return out


def forest_2(job: dict, inst_p, inst_r, cfg4: dict, e3b: dict) -> dict:
    """S4n forest statistics with programming on inst_p and read on inst_r (tracked references)."""
    key = tuple(job["key"])
    n, top, node = job["n"], job["top"], job["node"]
    cfg_c = N.cell_cfg_of(cfg4, e3b, key, n)
    p, rep = E5.pcm_setup(cfg4)
    times = cfg4["times_inference_s"]
    t_idx, t_inf = list(times).index("1y"), float(times["1y"])
    a = E4.a_uniform(t_inf, cfg4["pcm_model"]["t0"])
    names = list(cfg4["datasets"])
    thr = (0.5, 1.0, 2.0)
    acc_u, acc_a = {}, {}
    hists = {nm: {t: np.zeros(16, dtype=np.int64) for t in TYPES} for nm in ("unclipped", "analog", "clipped")}
    rows, ideal = [], {}
    for ds, split, seed in job["units"]:
        b = N.bundle(ds, split, cfg4["bits"])
        theta, kind = b["theta"], b["kind"]
        lev = np.round(theta * 15).astype(int)
        analog = lev <= top
        draws, idx = E4.forest_state(cfg4, names.index(ds), split, seed, theta.size, n)
        cm_p = E4.CellModel(inst_p, cfg_c, DESIGN, "6T2M")
        cm_r = E4.CellModel(inst_r, cfg_c, DESIGN, "6T2M")
        g_t, clipped = cm_p.targets(theta, kind, idx)
        for kd, t in enumerate(TYPES):
            sel = (kind == kd) & analog
            hists["analog"][t] += np.bincount(lev[sel], minlength=16)
            hists["clipped"][t] += np.bincount(lev[sel & clipped], minlength=16)
            hists["unclipped"][t] += np.bincount(lev[sel & ~clipped], minlength=16)
        if (ds, split) not in ideal:
            ideal[(ds, split)] = N.accuracy(b, theta, analog)
        th_u = cm_r.theta_eff(a * g_t, kind, idx, node, a)
        e_u = LSB * (th_u - theta)
        for kd, t in enumerate(TYPES):
            ek = e_u[(kind == kd) & analog & ~clipped]
            big = np.abs(ek) > LSB
            v = acc_u.setdefault(t, [0, 0, 0.0, 0.0])
            v[0] += int((~big).sum())
            v[1] += int(big.sum())
            v[2] += float(np.sum(ek[~big] ** 2))
            v[3] = max(v[3], float(np.max(np.abs(ek[~big]))) if (~big).any() else 0.0)
        g_all, a_hat = E4.pcm_states(g_t, draws, "all", t_idx, t_inf, p, rep)
        th_a = cm_r.theta_eff(g_all, kind, idx, node, a_hat)
        e_a = LSB * (th_a - theta)
        for kd, t in enumerate(TYPES):
            ek = e_a[(kind == kd) & analog]
            ae = np.abs(ek)
            big = ae > LSB
            v = acc_a.setdefault(t, [0, 0, 0.0, 0] + [0] * len(thr))
            v[0] += int(ek.size)
            v[1] += int(big.sum())
            v[2] += float(np.sum(ek[~big] ** 2))
            v[3] += int((~big).sum())
            for i_, q in enumerate(thr):
                v[4 + i_] += int(np.sum(ae > q))
        rows.append({"dataset": ds, "split": split, "seed": seed, "node": node, "acc_ref": ideal[(ds, split)],
                     "acc_unif": N.accuracy(b, th_u, analog), "acc_all": N.accuracy(b, th_a, analog)})
    unif = {t: {"n": v[0], "n_extreme": v[1], "rms_lsb": math.sqrt(v[2] / v[0]) if v[0] else math.nan,
                "max_abs_lsb": v[3]} for t, v in acc_u.items()}
    allc = {t: {"n": v[0], "n_extreme": v[1], "rms_noext_lsb": math.sqrt(v[2] / v[3]) if v[3] else math.nan,
                **{f"p_exc_{q:g}": v[4 + i_] / v[0] for i_, q in enumerate(thr)}} for t, v in acc_a.items()}
    return {"unif": unif, "all": allc, "hist": {nm: {t: hh.tolist() for t, hh in d_.items()} for nm, d_ in hists.items()},
            "accuracy": N.summarize_accuracy(rows, [node], True), "units": len(job["units"])}


def aging_sensitivity(inst_p, cfg_c: dict, node: str, a: float, top: int) -> dict:
    """LSB per mV, per level and type: a random threshold shift dV of the divider after programming moves the bound
    voltage by dV (dx = (G/dG) dlnI0/dV dV at the read bound); a switching-point shift dV changes the bound current by
    -a G dV (dx = -a_m G dV / (D dG), a_m = 1 at the remap node and a at the supply node). Nominal curves; a gate
    shift of the upper divider is referred through the same map."""
    cm = E4.CellModel(inst_p, cfg_c, DESIGN, "6T2M")
    theta = np.arange(16) / 15.0
    g = cm.g_lo + theta * (cm.g_hi - cm.g_lo)
    dg = cm.g_hi - cm.g_lo
    m = a if node == "dac_remap" else 1.0
    v = cm.map_curve.v_at(m * g * 1e-6 * cm.d_v)          # read bound of the nominal cell
    h_ = 1e-4
    dln = (np.log(cm.map_curve.i_at(v + h_)) - np.log(cm.map_curve.i_at(v - h_))) / (2 * h_)
    s_div = LSB * (g / dg) * dln * 1e-3
    a_m = 1.0 if node == "dac_remap" else a
    s_sp = LSB * a_m * g / (cm.d_v * dg) * 1e-3
    return {"divider_lsb_per_mV": s_div.tolist(), "switching_point_lsb_per_mV": s_sp.tolist(),
            "divider_rms_enc": N.rms(s_div[:top + 1]), "switching_point_rms_enc": N.rms(s_sp[:top + 1]),
            "read_bound_V": v.tolist()}


def system_job(job: dict) -> dict:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg = N.load_all()
    out_p = Path(job["out"])
    if out_p.exists():
        return json.loads(out_p.read_text())
    t0 = time.time()
    inst = {}
    for role in ("p", "r"):
        path = ROOT / job[f"inst_{role}"]
        if sha256_file(path) != job[f"sha_{role}"]:
            raise RuntimeError(f"{path} changed")
        inst[role] = N.load_pools(path)
    key = tuple(job["key"])
    cfg_c = N.cell_cfg_of(cfg4, e3b, key, job["n"])
    a = E4.a_uniform(float(cfg4["times_inference_s"]["1y"]), cfg4["pcm_model"]["t0"])
    top, node = job["top"], job["node"]
    res = {"name": job["name"], "corner": job["corner"], "t_read": job["t_read"], "key": job["key"], "top": top,
           "node": node}
    lv_t = cell_levels_2(inst["p"], inst["r"], cfg_c, node, job["n"], a, "tracked")
    res["tracked"] = summarize(lv_t, top, job["boot_reps"], job["boot_seed"])
    res["untracked"] = summarize(cell_levels_2(inst["p"], inst["r"], cfg_c, node, job["n"], a, "untracked"), top)
    res["iso_read"] = summarize(N.cell_levels(inst["r"], cfg_c, node, job["n"], a), top)
    res["iso_prog"] = summarize(N.cell_levels(inst["p"], cfg_c, node, job["n"], a), top)
    res["same_pool_two_path"] = summarize(cell_levels_2(inst["p"], inst["p"], cfg_c, node, job["n"], a, "tracked"), top)
    res["aging"] = aging_sensitivity(inst["p"], cfg_c, node, a, top)
    if job["forest"]:
        res["forest"] = forest_2(job, inst["p"], inst["r"], cfg4, e3b)
    res["elapsed_s"] = round(time.time() - t0, 1)
    tmp = out_p.with_suffix(".tmp")
    write_json(tmp, s4.clean(res), indent=1)
    os.replace(tmp, out_p)
    return res


def inst_record(run: Path, plan: dict, name: str) -> dict:
    v = plan["instruments"][name]
    if v["source"] == "reused":
        return {"path": v["path"], "sha256": v["sha256_s4n"]}
    b = json.loads((run / "instruments" / f"{name}.json").read_text())
    return {"path": v["path"], "sha256": b["sha256"]}


def phase_system(args) -> int:
    cfg = load_cfg()
    n_cfg, jcfg, cfg4, e3b, p0cfg, gcfg = N.load_all()
    cfg5 = json.loads((ROOT / cfg["reuse"]["e5_config"]).read_text())
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    log = make_logger(run / "run.log")
    sysdir = run / "system"
    sysdir.mkdir(exist_ok=True)
    info = {"experiment": "S4p", "phase": "system", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg, plan), "workers": args.workers}
    write_json(run / "run_info_system.json", info)
    smoke = plan["smoke"]
    units = N.forest_units(cfg4, cfg5, cfg["smoke"] if smoke else None)
    reps = cfg["smoke"]["bootstrap_replicates"] if smoke else cfg["bootstrap"]["replicates"]
    jobs = []
    for e in plan["hardware"].values():
        for nm in e["cell_nodes"]:
            cn = plan["cell_nodes"][nm]
            for corner in e["corners"]:
                ip = inst_record(run, plan, f"{e['name']}@{tag_of(corner, '27')}")
                for t in ("27",) + TEMPS_READ:
                    ir = inst_record(run, plan, f"{e['name']}@{tag_of(corner, t)}")
                    jobs.append({"name": nm, "key": cn["key"], "corner": corner, "t_read": t, "top": TOP[cn["enc"]],
                                 "node": cn["node"], "n": plan["n_instances"], "units": units,
                                 "inst_p": ip["path"], "sha_p": ip["sha256"], "inst_r": ir["path"],
                                 "sha_r": ir["sha256"], "forest": t != "27", "boot_reps": reps,
                                 "boot_seed": [cfg["base_seed"], zlib.crc32(nm.encode()),
                                               zlib.crc32(tag_of(corner, t).encode())],
                                 "out": str(sysdir / f"{nm}@{tag_of(corner, '27')}-{tag_of(corner, t)}.json")})
    log(f"system: {len(jobs)} jobs ({sum(j_['forest'] for j_ in jobs)} with the forest set of {len(units)} units) on "
        f"{args.workers} processes")
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(system_job, jb): jb for jb in jobs}
        for f in as_completed(futs):
            r = f.result()
            log(f"{r['name']} {r['corner']}27->{r['corner']}{r['t_read']}: tracked {r['tracked']['e_sys']:.4f}, "
                f"isothermal {r['iso_read']['e_sys']:.4f}, untracked {r['untracked']['e_sys']:.3f} ({r['elapsed_s']} s; "
                f"{time.time() - t0:.0f} s)")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "jobs": len(jobs)})
    write_json(run / "run_info_system.json", info)
    log(f"system phase done ({info['elapsed_s']} s)")
    return 0


# --------------------------------------------------------------------------------------------- decide
def phase_decide(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    log = make_logger(run / "decide.log")
    write_json(run / "run_info_decide.json", {"experiment": "S4p", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg, plan)})
    smoke = plan["smoke"]
    s4n_run = ROOT / plan["s4n_run"]
    sysdir = run / "system"
    cns, hws = plan["cell_nodes"], plan["hardware"]
    res = {}
    for e in hws.values():
        for nm in e["cell_nodes"]:
            for corner in e["corners"]:
                for t in ("27",) + TEMPS_READ:
                    res[(nm, corner, t)] = json.loads((sysdir / f"{nm}@{tag_of(corner, '27')}-"
                                                                f"{tag_of(corner, t)}.json").read_text())
    # R1p
    r1 = []
    for name, v in plan["instruments"].items():
        if v["source"] == "reused":
            r1.append({"pool": name, "source": "reused", "pass": bool(sha256_file(ROOT / v["path"]) == v["sha256_s4n"])})
        else:
            b = json.loads((run / "instruments" / f"{name}.json").read_text())
            r1.append({"pool": name, "source": "built", **b["R1n"]})
    # R2p: isothermal statistics at points also evaluated by S4n
    r2 = []
    for (nm, corner, t), r in res.items():
        tg = tag_of(corner, t)
        p_ = s4n_run / "system" / f"{nm}@{tg}.json"
        if not p_.exists():
            continue
        sn = json.loads(p_.read_text())["cell"]["levels"]
        mine = r["iso_read"]["levels"]
        ok = all(np.allclose(np.asarray(mine[ty]["rms"], float), np.asarray(sn[ty]["rms"], float), rtol=0, atol=1e-12,
                             equal_nan=True) and mine[ty]["n_clipped"] == sn[ty]["n_clipped"] for ty in TYPES)
        r2.append({"cell_node": nm, "point": tg, "pass": bool(ok)})
    # R3p: two-pool code path on the same pool equals the isothermal path
    r3 = []
    for (nm, corner, t), r in res.items():
        a_, b_ = r["same_pool_two_path"]["levels"], r["iso_prog"]["levels"]
        ok = all(np.allclose(np.asarray(a_[ty]["rms"], float), np.asarray(b_[ty]["rms"], float), rtol=0, atol=0,
                             equal_nan=True) and a_[ty]["n_clipped"] == b_[ty]["n_clipped"] for ty in TYPES)
        r3.append({"cell_node": nm, "corner": corner, "t_read": t, "pass": bool(ok)})
    checks = {"R1p": all(x["pass"] for x in r1), "R2p": bool(r2) and all(x["pass"] for x in r2),
              "R3p": all(x["pass"] for x in r3)}
    rows, fails = [], []
    for (nm, corner, t), r in res.items():
        cn = cns[nm]
        lim = cn["limit_min"]
        e_t, e_i = r["tracked"]["e_sys"], r["iso_read"]["e_sys"]
        row = {"cell_node": nm, "enc": cn["enc"], "corner": corner, "t_read": t, "limit": lim,
               "e_tracked": e_t, "e_tracked_over_limit": e_t / lim, "e_iso_read": e_i, "e_iso_read_over_limit": e_i / lim,
               "e_iso_prog_over_limit": r["iso_prog"]["e_sys"] / lim, "tracked_over_iso": e_t / e_i,
               "e_untracked_over_limit": r["untracked"]["e_sys"] / lim,
               "tracked_extreme": int(sum(sum(r["tracked"]["levels"][ty]["n_extreme"][:r["top"] + 1]) for ty in TYPES)),
               "untracked_extreme": int(sum(sum(r["untracked"]["levels"][ty]["n_extreme"][:r["top"] + 1])
                                            for ty in TYPES)),
               "clip_top_prog": {ty: r["tracked"]["levels"][ty]["n_clipped"][r["top"]] / plan["n_instances"]
                                 for ty in TYPES},
               "aging_divider_lsb_per_mV": r["aging"]["divider_rms_enc"],
               "aging_switching_point_lsb_per_mV": r["aging"]["switching_point_rms_enc"]}
        if "bootstrap95" in r["tracked"]:
            row["boot95_over_limit"] = [x / lim for x in r["tracked"]["bootstrap95"]["e_sys"]]
        if "forest" in r:
            fr = r["forest"]
            row.update({f"forest_unif_{ty}": fr["unif"][ty]["rms_lsb"] for ty in TYPES})
            row.update({f"forest_all_{ty}": fr["all"][ty]["rms_noext_lsb"] for ty in TYPES})
            row["loss_unif_pp"] = fr["accuracy"][f"{r['node']}|unif"]["mean_loss_pp"]
            row["loss_all_pp"] = fr["accuracy"][f"{r['node']}|all"]["mean_loss_pp"]
        rows.append(row)
        if t != "27" and e_t > lim:
            fails.append(row)
    out = {"smoke": smoke, "checks": checks, "R1p": r1, "R2p": r2, "R3p": r3, "rows": rows}
    if all(checks.values()):
        out["decision_P1"] = ("NONISOTHERMAL_HOLDS_WITH_TRACKED_REFERENCES" if not fails else
                              "NONISOTHERMAL_EXCEEDS_" + ",".join(f"{x['cell_node']}@{x['corner']}{x['t_read']}"
                                                                  for x in fails))
    else:
        out["decision_P1"] = "CHECKS_FAILED"
    write_json(run / "decision.json", s4.clean(out), indent=1)
    lines = ["# S4p tables", "", f"checks: {checks}", f"P1: {out['decision_P1']}", "",
             "| cell-node | corner | read | e/limit tracked | iso read | iso 27 | tracked/iso | untracked | "
             "aging div LSB/mV | aging V_sp LSB/mV | loss all pp |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for x in rows:
        lines.append(f"| {x['cell_node']} | {x['corner']} | {x['t_read']} | {x['e_tracked_over_limit']:.3f} | "
                     f"{x['e_iso_read_over_limit']:.3f} | {x['e_iso_prog_over_limit']:.3f} | {x['tracked_over_iso']:.3f} | "
                     f"{x['e_untracked_over_limit']:.2f} | {x['aging_divider_lsb_per_mV']:.3f} | "
                     f"{x['aging_switching_point_lsb_per_mV']:.3f} | {x.get('loss_all_pp', float('nan')):.3f} |")
    (run / "tables.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    log(f"checks {checks}; P1 {out['decision_P1']}")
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
