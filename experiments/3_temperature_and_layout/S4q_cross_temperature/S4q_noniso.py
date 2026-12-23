"""S4q: co-design and sign-off with programming and read at different temperatures.

S4p showed that the isothermal selections exceed their limits in 17 of 36 cases when they are programmed at 27 C and
read at -40 C or 85 C, even with references that track the nominal devices. This experiment extends the first-order
laws to programming at one point P and read at another point R (S4q_law.py), checks the extension against the S4p
pools and against new pools, and repeats the worst-case selections of S4md / S4me / S4o on the full grid of 5 corners
x 3 temperatures x 3 supply voltages (45 points) under three operating assumptions:
  - I45: programming and read at the same point (the isothermal sign-off on the 45-point grid);
  - C:   programming at 27 C at the chip's corner and supply, read at -40, 27 and 85 C;
  - G:   programming and read at any of -40, 27 and 85 C (all nine temperature pairs per corner and supply).

Phases:
    python experiments/S4q_noniso.py init [--smoke]
    python experiments/S4q_noniso.py space --run results/S4q_<stamp> [--workers 2]
    python experiments/S4q_noniso.py validate --run results/S4q_<stamp>
    python experiments/S4q_noniso.py select --run results/S4q_<stamp> [--workers 2]
    python experiments/S4q_noniso.py confirm --run results/S4q_<stamp> [--workers 2]
    python experiments/S4q_noniso.py decide --run results/S4q_<stamp>

Plan: experiments/S4q_config.json; written description: experiments/S4q_protocol.md. Every job whose output exists
is skipped, so each phase can be resumed; a space job also resumes from the state it saves while it runs.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import pickle
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4h_pvt_pcm as h  # noqa: E402
import S4j_pvt_extended as J  # noqa: E402
import S4mc_check as C  # noqa: E402
import S4n_system_pvt as N  # noqa: E402
import S4p_nonisothermal as P  # noqa: E402
import S4q_law as Q  # noqa: E402
import P0_codesign_probe as p0  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

s4 = h.s4
CFG_PATH = ROOT / "experiments" / "S4q_config.json"
PROTOCOL = ROOT / "experiments" / "S4q_protocol.md"
LSB, THETA, NODES2, TYPES2 = h.LSB, h.THETA, h.NODES2, h.TYPES2
TEMPS = (-40, 27, 85)
TOP = {"W14": 14, "W15": 15}
BRANCHES = ("lower", "upper")
NL14 = (1.0, 0.0)            # nonlinear read of the W14 groups (S4m, S4l)


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def load_all():
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = J.load_cfgs()
    return cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg


def hashes(cfg: dict) -> Dict[str, str]:
    r = cfg["reuse"]
    files = [CFG_PATH, Path(__file__).resolve(), PROTOCOL, ROOT / "experiments" / "S4q_law.py"]
    files += [ROOT / v for k, v in r.items() if k != "note" and (ROOT / v).is_file()]
    files += [ROOT / "experiments" / f for f in ("S4j_pvt_extended.py", "S4h_pvt_pcm.py", "S4l_window.py",
                                                 "S4m_level15.py", "S4mc_check.py", "S4n_system_pvt.py",
                                                 "S4p_nonisothermal.py", "S4e_cell_system.py", "S4c_cell_system.py",
                                                 "S4b_cell_system.py", "S4_cell_system.py", "P0_codesign_probe.py",
                                                 "E3b_upper_branch.py", "E4_forest_system.py", "S4j_config.json",
                                                 "S4h_config.json", "S4_config.json", "E4_config.json",
                                                 "E3b_config.json", "P0_config.json", "S4g_config.json")]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "pcm_iv",
                                                       "sky130_models", "pcm_model", "row_model", "io_utils")]
    jcfg = json.loads((ROOT / "experiments" / "S4j_config.json").read_text())
    sub = ROOT / jcfg["models"]["subset_dir"]
    files += sorted(p for p in sub.iterdir() if p.is_file())
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in dict.fromkeys(files) if p.is_file()}


# --------------------------------------------------------------------------------------------- grid and rows
def tag_of(corner: str, temp: int, vdd: float) -> str:
    base = h.pvt_tag(corner, temp)
    return base if abs(vdd - 1.8) < 1e-9 else f"{base}_v{round(100 * vdd)}"


def combos(cfg: dict) -> List[Tuple[str, float]]:
    return [(c, float(v)) for c, v in (x.split("@") for x in cfg["grid"]["combo_order"])]


def combo_name(corner: str, vdd: float) -> str:
    return f"{corner}_v{round(100 * vdd)}"


def all_tags(cfg: dict) -> List[str]:
    return [tag_of(c, t, v) for c, v in combos(cfg) for t in TEMPS]


def ks_of(key) -> str:
    return "|".join(f"{v:g}" if isinstance(v, float) else str(v) for v in key)


def norm(key) -> tuple:
    fam, node, d, k, inv, w, l = key
    return (fam, node, round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6))


def parse_ks(ks: str) -> tuple:
    return norm(ks.split("|"))


def hw_of(key) -> tuple:
    fam, node, d, k, inv, w, l = key
    return (round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6))


def cell_name(hw: tuple) -> str:
    d, k, inv, w, l = hw
    return f"D{d:g}|k{k:g}|{inv}|{w:g}/{l:g}"


def row_space(jcfg: dict, p0cfg: dict, hcfg: dict, smoke: Optional[dict]) -> List[tuple]:
    """The rows of the S4j spaces (U: uniform upsizing, M: equal dividers; D <= 0.3 V), in the S4j order."""
    cs = json.loads((ROOT / jcfg["reuse"]["s4_config"]).read_text())["cell_space"]
    geoms = [(w, l) for w in p0cfg["co_design_space_M"]["w_div_um"] for l in p0cfg["co_design_space_M"]["l_div_um"]]
    ks_u = [float(v) for v in json.loads((ROOT / jcfg["reuse"]["s4b_run"] / "config_used.json").read_text())
            ["designs"]["U"].split("k in {")[1].split("}")[0].split(",")]
    dset, set_u, set_m = hcfg["space"]["d_v"], hcfg["inverters"]["set_u"], hcfg["inverters"]["set_m"]
    ks_m = [float(k) for k in cs["pulldown_area_factor"]]
    if smoke:                     # the largest devices, so that some rows pass the program check
        ks_u, set_u, set_m = ks_u[-smoke["n_k_u"]:], set_u[:smoke["n_inv"]], set_m[:smoke["n_inv"]]
        ks_m, geoms, dset = ks_m[-smoke["n_k_m"]:], geoms[-smoke["n_geo"]:], dset[-smoke["n_d"]:]
    out = []
    for d in dset:
        for k in ks_u:
            geo = p0.pd_size(k)
            for inv in set_u:
                for node in NODES2:
                    out.append(("U", node, float(d), float(k), inv, float(geo[0]), float(geo[1])))
        for node in NODES2:
            for k in ks_m:
                for inv in set_m:
                    for geo in geoms:
                        out.append(("M", node, float(d), float(k), inv, float(geo[0]), float(geo[1])))
    return out


def rms(x) -> float:
    x = np.asarray(x, float)
    return float(np.sqrt(np.mean(x * x)))


# --------------------------------------------------------------------------------------------- space phase
def iso_values(m, nl, key: tuple, grid: List[tuple]) -> Optional[dict]:
    """Isothermal values of one row at one point: the S4j space columns and the S4m W14 columns (same code)."""
    fam, node, d, k, inv, w, l = key
    geo = (w, l)
    ev = m.evaluate(node, d, k, inv, geo, geo)
    if ev is None:
        return None
    cl = np.asarray(m.clip_levels("L6T", geo, inv, k, d), float)
    pc, _ = m.clip_upper_offset(geo, geo, inv, k, d)
    pc = np.asarray(pc, float)
    c15 = max(float(cl[-1]), float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
    c14 = max(float(cl[14]), float(pc[14])) if np.isfinite(pc[14]) else math.inf
    lo_p, up_p = h.per_level(m, node, d, k, inv, geo)
    r = {"area_um2": ev["area_um2"], "energy_fJ": ev["energy_fJ"], "e15": ev["e_cell"],
         "e14": max(rms(lo_p[:15]), rms(up_p[:15])), "c15": c15, "c14": c14,
         "e15_L6T": rms(lo_p), "e15_UINV": rms(up_p), "e14_L6T": rms(lo_p[:15]), "e14_UINV": rms(up_p[:15]),
         "v_sp_L6T": m.pd(k)["vsw_nom"], "v_sp_UINV": m.ys(inv, k)["vy_star_nom"]}
    for g in grid:
        lab = h.nl_label(*g)
        if node == "supply":
            lo_n = np.sqrt(np.maximum(lo_p ** 2 + nl.lower(geo, k, d)[g], 0.0))
            up_n = np.sqrt(np.maximum(up_p ** 2 + nl.upper(geo, inv, k, d)[g], 0.0))
            r[f"e15|{lab}"] = max(rms(lo_n), rms(up_n))
            if g == NL14:
                r["e14_nl"] = max(rms(lo_n[:15]), rms(up_n[:15]))
        else:
            r[f"e15|{lab}"] = ev["e_cell"]
            if g == NL14:
                r["e14_nl"] = r["e14"]
    return r, lo_p, up_p


def pair_values(mp, mr, key: tuple, a: float, grid: List[tuple]) -> dict:
    """Two-point values of one row (programmed at mp, read at mr)."""
    fam, node, d, k, inv, w, l = key
    geo = (w, l)
    nl = grid if node == "supply" else None
    bl = Q.branch_levels(mp, mr, "L6T", geo, inv, k, d, node, a, nl)
    bu = Q.branch_levels(mp, mr, "UINV", geo, inv, k, d, node, a, nl)
    lo, up = bl["linear"], bu["linear"]
    r = {"e15": max(rms(lo), rms(up)), "e14": max(rms(lo[:15]), rms(up[:15])),
         "e15_L6T": rms(lo), "e15_UINV": rms(up), "e14_L6T": rms(lo[:15]), "e14_UINV": rms(up[:15])}
    for g in grid:
        lab = h.nl_label(*g)
        if node == "supply":
            lo_n, up_n = bl[g], bu[g]
            r[f"e15|{lab}"] = max(rms(lo_n), rms(up_n))
            if g == NL14:
                r["e14_nl"] = max(rms(lo_n[:15]), rms(up_n[:15]))
        else:
            r[f"e15|{lab}"] = r["e15"]
            if g == NL14:
                r["e14_nl"] = r["e14"]
    return r, lo, up


def _nolog(*a, **k):
    return None


CKPT_EVERY_S = 300.0     # seconds between saved states of a combo


def _save_state(path: Path, state: dict) -> None:
    tmp = path.with_suffix(".tmp")
    with open(tmp, "wb") as f:
        pickle.dump(state, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, path)


def space_job(job: dict) -> dict:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_all()
    run = Path(job["run"])
    corner, vdd = job["corner"], job["vdd"]
    name = combo_name(corner, vdd)
    out = run / "space" / f"{name}.json.gz"
    if out.exists():
        with gzip.open(out, "rt", encoding="utf-8") as f:
            return json.load(f)["summary"]
    log = make_logger(run / "space" / f"{name}.log", echo=False)
    smoke = cfg["smoke"] if job["smoke"] else None
    rows = row_space(jcfg, p0cfg, hcfg, smoke)
    grid = J.nl_grid(jcfg)
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    pr = cfg["prune"]
    tags = {t: tag_of(corner, t, vdd) for t in TEMPS}
    # A combo takes about two hours, longer than one background process may run. Its state, including the
    # models with their DC sweeps, is saved every CKPT_EVERY_S seconds and after each stage, and the job resumes
    # from it. The computation and its order are those of an uninterrupted job.
    ck = run / "space" / f"{name}.state.pkl"
    if ck.exists():
        with open(ck, "rb") as f:
            st = pickle.load(f)
        log(f"{name}: resumed at stage {st['stage']}, row {st['pos']} ({st['elapsed']:.0f} s done before)")
    else:
        models0 = {t: J.model_at(jcfg, cfg4, e3b, p0cfg, _nolog, tags[t]) for t in TEMPS}
        st = {"stage": 0, "pos": 0, "elapsed": 0.0, "models": models0,
              "nls": {t: h.Nonlinear(models0[t], grid) for t in TEMPS},
              "iso": {t: [None] * len(rows) for t in TEMPS}, "keep": [False] * len(rows),
              "prune_reason": [None] * len(rows), "r2q": 0.0, "r2q_rows": 0, "r2q_nan": 0,
              "pairs": {f"{tp}>{tr}": [None] * len(rows) for tp in TEMPS for tr in TEMPS if tp != tr}}
    t0 = time.time() - st["elapsed"]
    t_saved = time.time()
    models, nls = st["models"], st["nls"]
    iso: Dict[int, List[Optional[dict]]] = st["iso"]
    keep, prune_reason, pairs = st["keep"], st["prune_reason"], st["pairs"]
    a = models[27].a["1y"]

    def save(stage: int, pos: int, force: bool = False) -> None:
        nonlocal t_saved
        if force or time.time() - t_saved >= CKPT_EVERY_S:
            st["stage"], st["pos"], st["elapsed"] = stage, pos, time.time() - t0
            _save_state(ck, st)
            t_saved = time.time()

    # stage 0, 27 C first: rows that fail every group at their 27 C programming point need no further work
    if st["stage"] == 0:
        for i in range(st["pos"], len(rows)):
            save(0, i)
            key = rows[i]
            res = iso_values(models[27], nls[27], key, grid)
            if res is None:
                prune_reason[i] = "infeasible_27"
                continue
            v, lo_p, up_p = res
            iso[27][i] = v
            lim = pr["loosest_target_lsb"] * pr["loosest_factor"] * guard[key[1]]
            ccut = pr["cutoff"][key[0]]
            e_min = min([v["e15"], v["e14"], v["e14_nl"]] + [v[f"e15|{h.nl_label(*g)}"] for g in grid])
            if not job["prune"]:
                keep[i] = True
            elif e_min > lim:
                prune_reason[i] = "error_27"
            elif min(v["c14"], v["c15"]) > ccut:
                prune_reason[i] = "clipping_27"
            else:
                keep[i] = True
            # R2q: the two-point law at P = R against the isothermal per-level model, every row at 27 C
            fam, node, d, k, inv, w, l = key
            nlg = grid if node == "supply" else None
            ql = Q.branch_levels(models[27], models[27], "L6T", (w, l), inv, k, d, node, a, nlg)
            qu = Q.branch_levels(models[27], models[27], "UINV", (w, l), inv, k, d, node, a, nlg)
            pairs_cmp = [(ql["linear"], lo_p), (qu["linear"], up_p)]
            if node == "supply":
                for g in grid:
                    lo_n = np.sqrt(np.maximum(lo_p ** 2 + nls[27].lower((w, l), k, d)[g], 0.0))
                    up_n = np.sqrt(np.maximum(up_p ** 2 + nls[27].upper((w, l), inv, k, d)[g], 0.0))
                    pairs_cmp += [(ql[g], lo_n), (qu[g], up_n)]
            for new, ref in pairs_cmp:
                bad = np.isfinite(new) != np.isfinite(ref)
                st["r2q_nan"] += int(np.sum(bad))
                both = np.isfinite(new) & np.isfinite(ref)
                if np.any(both):
                    st["r2q"] = max(st["r2q"], float(np.max(np.abs(new[both] - ref[both])
                                                            / np.maximum(np.abs(ref[both]), 1e-300))))
            st["r2q_rows"] += 1
        log(f"{name}: 27 C done, {sum(keep)} of {len(rows)} rows kept ({time.time() - t0:.0f} s)")
        save(1, 0, True)
    for stage, t in ((1, -40), (2, 85)):
        if st["stage"] != stage:
            continue
        for i in range(st["pos"], len(rows)):
            save(stage, i)
            if not keep[i]:
                continue
            res = iso_values(models[t], nls[t], rows[i], grid)
            iso[t][i] = None if res is None else res[0]
        log(f"{name}: {t} C done ({time.time() - t0:.0f} s)")
        save(stage + 1, 0, True)
    if st["stage"] == 3:
        for i in range(st["pos"], len(rows)):
            save(3, i)
            key = rows[i]
            if not keep[i] or any(iso[t][i] is None for t in TEMPS):
                continue
            for tp in TEMPS:
                for tr in TEMPS:
                    if tp != tr:
                        pairs[f"{tp}>{tr}"][i] = pair_values(models[tp], models[tr], key, a, grid)[0]
        log(f"{name}: pairs done ({time.time() - t0:.0f} s)")
    r2q, r2q_rows, r2q_nan = st["r2q"], st["r2q_rows"], st["r2q_nan"]
    summary = {"combo": name, "corner": corner, "vdd": vdd, "tags": {str(t): tags[t] for t in TEMPS},
               "rows": len(rows), "kept": int(sum(keep)),
               "feasible_all": int(sum(all(iso[t][i] is not None for t in TEMPS) for i in range(len(rows)))),
               "pruned": {r_: int(sum(x == r_ for x in prune_reason)) for r_ in ("infeasible_27", "error_27",
                                                                                  "clipping_27")},
               "R2q_max_rel": r2q, "R2q_rows": r2q_rows, "R2q_nonfinite_mismatches": r2q_nan,
               "sweeps": {str(t): models[t].n_sweeps for t in TEMPS}, "elapsed_s": round(time.time() - t0, 1)}
    data = {"summary": summary, "keys": [ks_of(k) for k in rows], "prune": prune_reason,
            "iso": {str(t): iso[t] for t in TEMPS}, "pairs": pairs}
    tmp = out.with_suffix(".tmp")
    with gzip.open(tmp, "wt", encoding="utf-8") as f:
        json.dump(s4.clean(data), f)
    os.replace(tmp, out)
    if ck.exists():
        ck.unlink()
    log(f"{name}: written ({summary['elapsed_s']} s)")
    return summary


def run_pool(fn, jobs: list, workers: int, on_result) -> None:
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(fn, x) for x in jobs]
        for f in as_completed(futs):
            on_result(f.result())


# --------------------------------------------------------------------------------------------- init and space
def phase_init(args) -> int:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_all()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    log = make_logger(run / "run.log")
    cs = combos(cfg)
    if args.smoke:
        cs = [x for x in cs if combo_name(*x) in cfg["smoke"]["combos"]]
    plan = {"smoke": bool(args.smoke), "combos": [combo_name(*x) for x in cs],
            "tags": [tag_of(c, t, v) for c, v in cs for t in TEMPS], "s4j_tags": J.all_tags(jcfg),
            "rows": len(row_space(jcfg, p0cfg, hcfg, cfg["smoke"] if args.smoke else None))}
    write_json(run / "plan.json", plan, indent=1)
    write_json(run / "config_used.json", cfg)
    write_json(run / "run_info_init.json", {"experiment": "S4q", "phase": "init", "smoke": bool(args.smoke),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg)})
    log(f"init: {len(plan['combos'])} combos, {len(plan['tags'])} points, {plan['rows']} rows")
    print(run.relative_to(ROOT))
    return 0


def phase_space(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    (run / "space").mkdir(exist_ok=True)
    log = make_logger(run / "run.log")
    info = {"experiment": "S4q", "phase": "space", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg), "workers": args.workers}
    write_json(run / f"run_info_space_{now_jst().strftime('%H%M%S')}.json", info)
    jobs = []
    for name in plan["combos"]:
        corner, v = name.split("_v")
        vdd = int(v) / 100.0
        # rows are pruned at a combo only when its 27 C point belongs to the S4j set (keeps the I25 check exact)
        jobs.append({"run": str(run), "corner": corner, "vdd": vdd, "smoke": plan["smoke"],
                     "prune": tag_of(corner, 27, vdd) in plan["s4j_tags"]})
    log(f"space: {len(jobs)} combos on {args.workers} processes")
    t0 = time.time()

    def on_res(s):
        log(f"{s['combo']}: {s['kept']} of {s['rows']} rows kept, {s['feasible_all']} feasible at all three "
            f"temperatures; R2q {s['R2q_max_rel']:.2e}; {s['elapsed_s']} s ({time.time() - t0:.0f} s)")
    run_pool(space_job, jobs, args.workers, on_res)
    log(f"space phase done ({time.time() - t0:.0f} s)")
    return 0


# --------------------------------------------------------------------------------------------- loading the spaces
class Spaces:
    """All combos in arrays: iso[tag][col] and pair[(tagP, tagR)][col] (NaN where not computed)."""

    def __init__(self, run: Path, plan: dict, grid: List[tuple]):
        self.cols = (["e15", "e14", "e14_nl", "e15_L6T", "e15_UINV", "e14_L6T", "e14_UINV"]
                     + [f"e15|{h.nl_label(*g)}" for g in grid])
        self.iso_cols = self.cols + ["c15", "c14", "area_um2", "energy_fJ", "v_sp_L6T", "v_sp_UINV"]
        self.iso: Dict[str, Dict[str, np.ndarray]] = {}
        self.pair: Dict[Tuple[str, str], Dict[str, np.ndarray]] = {}
        self.keys: List[str] = []
        self.prune: Dict[str, List[Optional[str]]] = {}
        self.summary: Dict[str, dict] = {}
        self.combo_of_tag: Dict[str, Tuple[str, int]] = {}
        for name in plan["combos"]:
            with gzip.open(run / "space" / f"{name}.json.gz", "rt", encoding="utf-8") as f:
                d = json.load(f)
            if not self.keys:
                self.keys = d["keys"]
            assert d["keys"] == self.keys, name
            self.summary[name] = d["summary"]
            self.prune[name] = d["prune"]
            tg = {int(t): v for t, v in d["summary"]["tags"].items()}
            for t, v in tg.items():
                self.combo_of_tag[v] = (name, t)
            for t, recs in d["iso"].items():
                self.iso[tg[int(t)]] = {c: np.array([np.nan if r is None else float(r.get(c, np.nan)) for r in recs])
                                        for c in self.iso_cols}
            for pk, recs in d["pairs"].items():
                tp, tr = (int(x) for x in pk.split(">"))
                self.pair[(tg[tp], tg[tr])] = {c: np.array([np.nan if r is None else float(r.get(c, np.nan))
                                                            for r in recs]) for c in self.cols}
        self.n = len(self.keys)
        self.key_t = [parse_ks(k) for k in self.keys]
        self.index = {k: i for i, k in enumerate(self.key_t)}
        self.area = np.full(self.n, np.nan)
        for v in self.iso.values():
            a_ = v["area_um2"]
            self.area = np.where(np.isfinite(a_), a_, self.area)

    def err(self, tp: str, tr: str, col: str) -> np.ndarray:
        if tp == tr:
            return self.iso[tp][col]
        return self.pair[(tp, tr)][col]


def scenario_entries(cfg: dict, plan: dict, scn: str, tags25: List[str]):
    """(error entries [(tagP, tagR)], programming tags, feasibility tags) of one scenario."""
    cs = [tuple(x.split("_v")) for x in plan["combos"]]
    cs = [(c, int(v) / 100.0) for c, v in cs]
    errs, progs, feas = [], [], []
    for c, v in cs:
        tg = {t: tag_of(c, t, v) for t in TEMPS}
        feas += [tg[t] for t in TEMPS]
        if scn in ("I45", "I25"):
            pts = [tg[t] for t in TEMPS if scn == "I45" or tg[t] in tags25]
            errs += [(x, x) for x in pts]
            progs += pts
        elif scn == "C":
            errs += [(tg[27], tg[t]) for t in TEMPS]
            progs.append(tg[27])
        elif scn == "G":
            errs += [(tg[tp], tg[tr]) for tp in TEMPS for tr in TEMPS]
            progs += [tg[t] for t in TEMPS]
    if scn == "I25":
        feas = [x for x in feas if x in tags25]
    return errs, progs, feas


# --------------------------------------------------------------------------------------------- validation (S4p)
def phase_validate(args) -> int:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_all()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    log = make_logger(run / "run.log")
    write_json(run / "run_info_validate.json", {"experiment": "S4q", "phase": "validate",
                                                "start_jst": now_jst().isoformat(timespec="seconds"),
                                                "sha256": hashes(cfg)})
    sp = Spaces(run, plan, J.nl_grid(jcfg))
    s4p = ROOT / cfg["reuse"]["s4p_run"]
    s4p_plan = json.loads((s4p / "plan.json").read_text())
    tol = cfg["validation"]["tolerance"]
    rows = []
    for nm, cn in s4p_plan["cell_nodes"].items():
        key = norm(cn["key"])
        if key not in sp.index:
            log(f"validate: {nm} not in the space")
            continue
        i = sp.index[key]
        top = TOP[cn["enc"]]
        enc = "e14" if top == 14 else "e15"
        hn = next(hh for hh, e in s4p_plan["hardware"].items() if nm in e["cell_nodes"])
        for corner in s4p_plan["hardware"][hn]["corners"]:
            for t in ("27", "m40", "85"):
                f = s4p / "system" / f"{nm}@{corner}27-{corner}{t}.json"
                if not f.exists():
                    continue
                s = json.loads(f.read_text())
                tp, tr = tag_of(corner, 27, 1.8), tag_of(corner, -40 if t == "m40" else int(t), 1.8)
                if tp not in sp.iso or tr not in sp.iso:
                    continue
                var = "tracked"
                for b, side in (("L6T", "lower"), ("UINV", "upper")):
                    sysv = float(s[var]["enc"][b])
                    mod = float(sp.err(tp, tr, f"{enc}_{b}")[i])
                    rows.append({"cell_node": nm, "pair": f"{tp}>{tr}", "branch": b, "model": mod, "system": sysv,
                                 "model_over_system": mod / sysv if sysv > 0 else math.nan,
                                 "pass": bool(abs(mod - sysv) <= max(tol["rel"] * sysv, tol["abs_lsb"])),
                                 "cross": tp != tr})
    cross = [x for x in rows if x["cross"]]
    out = {"rows": rows, "n": len(rows), "n_cross": len(cross), "pass_cross": sum(x["pass"] for x in cross),
           "pass_iso": sum(x["pass"] for x in rows if not x["cross"]),
           "ratio_range_cross": [min(x["model_over_system"] for x in cross), max(x["model_over_system"] for x in cross)]
           if cross else None}
    if not cross:
        out["Q1a"] = "NONISO_MODEL_NOT_TESTED"
    else:
        out["Q1a"] = ("NONISO_MODEL_HOLDS_ON_S4P" if out["pass_cross"] == len(cross) else
                      f"NONISO_MODEL_FAILS_{len(cross) - out['pass_cross']}_OF_{len(cross)}")
    write_json(run / "validate.json", s4.clean(out), indent=1)
    log(f"validate: {out['Q1a']}; cross {out['pass_cross']}/{out['n_cross']}, iso {out['pass_iso']}/"
        f"{len(rows) - len(cross)}; model/system {out['ratio_range_cross']}")
    return 0


# --------------------------------------------------------------------------------------------- energies and MC
class Store:
    """Worst-case energies E' (stored where earlier runs computed them, new where needed) and clipping Monte Carlo
    records (S4mc, S4md, S4me, S4o reused; new S4q records)."""

    def __init__(self, cfg: dict, run: Path, tags25: List[str]):
        self.cfg, self.run = cfg, run
        r = cfg["reuse"]
        self.e2: Dict[Tuple[tuple, str], float] = {}
        self.e2_conflicts: List[str] = []

        def put(key, tg, v, src):
            k_ = (norm(key), tg)
            if k_ in self.e2 and abs(self.e2[k_] - float(v)) > 1e-9:
                self.e2_conflicts.append(f"{ks_of(key)} {tg} {src}")
            self.e2.setdefault(k_, float(v))
        for name in ("s4me_run", "s4o_run"):                    # lists in the order of the S4j points (as S4o)
            p = ROOT / r[name] / "energy.json"
            if p.exists():
                for ks, v in json.loads(p.read_text()).items():
                    assert len(v) == len(tags25)
                    for tg, e in zip(tags25, v):
                        put(ks.split("|"), tg, e, name)
        ev = C.read_eval(ROOT / r["s4mc_run"], tags25)
        for tg in tags25:
            for ks, x in ev[tg].items():
                if x.get("feasible") in (True, "True") and x.get("e2_fJ") not in (None, "", "nan"):
                    put(C.key_of(x), tg, float(x["e2_fJ"]), "s4mc")
        for name in ("s4md_run", "s4o_run"):
            p = ROOT / r[name] / "eval_new.json"
            if p.exists():
                for ks, recs in json.loads(p.read_text()).items():
                    items = recs.items() if isinstance(recs, dict) else zip(tags25, recs)
                    for tg, x in items:
                        if x.get("feasible") and x.get("e2_fJ") is not None:
                            put(C.key_of(x), tg, float(x["e2_fJ"]), name)
        self.e2_path = run / "energy.json"
        self.e2_new: Dict[str, Dict[str, float]] = json.loads(self.e2_path.read_text()) if self.e2_path.exists() \
            else {}
        for ks, d in self.e2_new.items():
            for tg, v in d.items():
                self.e2[(parse_ks(ks), tg)] = float(v)
        self.mc_path = run / "mc.json"
        self.mc_new: List[dict] = json.loads(self.mc_path.read_text())["rows"] if self.mc_path.exists() else []
        self.mc_old: List[dict] = []
        for part in ("selected", "rejected"):
            for x in json.loads((ROOT / r["s4mc_run"] / f"mc_{part}.json").read_text())["rows"]:
                d, k, inv, w, l = x["hw"][1:]
                self.mc_old.append(dict(x, hw=list(hw_of(("_", "_", d, k, inv, w, l))), chunk=0, part=0,
                                        source="S4mc"))
        for name, src in (("s4md_run", "S4md"), ("s4me_run", "S4me"), ("s4o_run", "S4o")):
            p = ROOT / r[name] / "mc.json"
            if p.exists():
                for x in json.loads(p.read_text())["rows"]:
                    d, k, inv, w, l = x["hw"]
                    self.mc_old.append(dict(x, hw=list(hw_of(("_", "_", d, k, inv, w, l))), source=src))
        self.index()

    def index(self) -> None:
        self.mc: Dict[tuple, Dict[str, Dict[int, Dict[int, dict]]]] = {}
        self.duplicates = []
        for x in self.mc_old + self.mc_new:
            hw = tuple(x["hw"])
            slot = self.mc.setdefault((hw, x["pvt"]), {}).setdefault(x["branch"], {}).setdefault(int(x["chunk"]), {})
            p = int(x.get("part", 0))
            if p in slot:
                same = slot[p].get("n_clipped") == x.get("n_clipped")
                self.duplicates.append(f"{cell_name(hw)} {x['pvt']} {x['branch']} chunk {x['chunk']} part {p} "
                                       f"({'identical' if same else 'different'})")
                continue
            slot[p] = x

    def save_e2(self) -> None:
        tmp = self.e2_path.with_suffix(".tmp")
        write_json(tmp, self.e2_new)
        tmp.replace(self.e2_path)

    def add_mc(self, rec: dict) -> None:
        self.mc_new.append(rec)
        tmp = self.mc_path.with_suffix(".tmp")
        write_json(tmp, s4.clean({"rows": self.mc_new}), indent=1)
        tmp.replace(self.mc_path)
        self.index()


def chunk_state(rec_b: dict, chunk: int, n: int, part_size: int, top: int):
    parts = rec_b.get(chunk, {})
    if 0 in parts and len(parts) == 1 and int(parts[0]["n"]) == n:          # a whole chunk in one record (S4mc)
        x = parts[0]
        return True, int(x["n_clipped"][top]), int(x["n_valid"][top]), []
    sizes = [min(part_size, n - i * part_size) for i in range(math.ceil(n / part_size))]
    missing = [(p, s) for p, s in enumerate(sizes) if p not in parts]
    if missing:
        return False, 0, 0, missing
    return (True, sum(int(parts[p]["n_clipped"][top]) for p in range(len(sizes))),
            sum(int(parts[p]["n_valid"][top]) for p in range(len(sizes))), [])


def mc_point(store: Store, hw: tuple, tg: str, top: int, n0: int, n1: int, part_size: int):
    lim = store.cfg["clipping_signoff"]["limit"]
    rec = store.mc.get((hw, tg), {})
    jobs, c0 = [], {}
    for b in BRANCHES:
        done, nc, nv, missing = chunk_state(rec.get(b, {}), 0, n0, part_size, top)
        jobs += [(hw, tg, b, 0, p, s) for p, s in missing]
        c0[b] = (nc, nv)
    if jobs:
        return "pending", jobs, None
    w0 = {b: C.wilson(*c0[b]) for b in BRANCHES}
    if any(w[0] > lim for w in w0.values()):
        return "fail", [], max(c0[b][0] / max(c0[b][1], 1) for b in BRANCHES)
    if all(w[1] < lim for w in w0.values()):
        return "pass", [], max(c0[b][0] / max(c0[b][1], 1) for b in BRANCHES)
    ext = [b for b in BRANCHES if w0[b][0] <= lim <= w0[b][1]]
    shares = []
    for b in BRANCHES:
        nc, nv = c0[b]
        if b in ext:
            done, nc1, nv1, missing = chunk_state(rec[b], 1, n1, part_size, top)
            jobs += [(hw, tg, b, 1, p, s) for p, s in missing]
            nc, nv = nc + nc1, nv + nv1
        shares.append(nc / max(nv, 1))
    if jobs:
        return "pending", jobs, None
    return ("pass" if max(shares) <= lim else "fail"), [], max(shares)


def energy_job(job: dict) -> dict:
    """E' = static analytic energy + inverter static energy at each requested point (S4me / S4b code)."""
    out = {}
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = J.load_cfgs()
    for tg, y in job["recs"].items():
        if tg not in _MODELS:
            _MODELS[tg] = J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, tg)
        m = _MODELS[tg]
        m._ys.setdefault((y["inv"], y["k"]), {"vy_star_nom": y["v_sp_UINV"]})
        out[tg] = y["energy_fJ"] + m.inv_energy(y["inv"], y["k"], (y["w"], y["l"]), y["d_v"], y["node"])
    return {"ks": job["ks"], "e2": out}


_MODELS: Dict[str, object] = {}


def mc_job(job: dict) -> dict:
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = J.load_cfgs()
    key = ("mc", job["pvt"])
    if key not in _MODELS:
        _MODELS[key] = J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, job["pvt"])
    m = _MODELS[key]
    d, k, inv, w, l = job["hw"]
    t0 = time.time()
    r = C.mc_clip(m, job["branch"], {"d_v": d, "k": k, "inv": inv, "w": w, "l": l}, job["n"], job["seed"])
    r.update({"hw": list(job["hw"]), "cell": cell_name(tuple(job["hw"])), "pvt": job["pvt"], "chunk": job["chunk"],
              "part": job["part"], "seed": job["seed"], "source": "S4q", "elapsed_s": round(time.time() - t0, 1)})
    return r


# --------------------------------------------------------------------------------------------- selection
def group_defs(cfg: dict, jcfg: dict) -> List[dict]:
    out = []
    for r in cfg["groups"]["targets_lsb"]:
        out.append({"name": f"W14|linear|{r:g}", "enc": "W14", "col": "e14", "target_lsb": r, "read": "linear"})
        out.append({"name": f"W14|nonlinear|{r:g}", "enc": "W14", "col": "e14_nl", "target_lsb": r,
                    "read": "nonlinear"})
        out.append({"name": f"W15|linear|{r:g}", "enc": "W15", "col": "e15", "target_lsb": r, "read": "linear"})
        for g in J.nl_grid(jcfg):
            lab = h.nl_label(*g)
            out.append({"name": f"W15|{lab}|{r:g}", "enc": "W15", "col": f"e15|{lab}", "target_lsb": r, "read": lab})
    return out


class Selector:
    """Selections of every scenario, group and designer from the spaces, energies and Monte Carlo records."""

    def __init__(self, cfg, plan, sp: Spaces, store: Store, tags25: List[str], guard: dict, smoke: bool):
        self.cfg, self.plan, self.sp, self.store, self.guard = cfg, plan, sp, store, guard
        self.tags25 = tags25
        self.all_tags = plan["tags"]
        self.smoke = smoke
        mc = cfg["monte_carlo"]
        self.n0, self.n1, self.part = ((cfg["smoke"]["n_first"], cfg["smoke"]["n_extension"], cfg["smoke"]["part_size"])
                                       if smoke else (mc["n_first"], mc["n_extension"], mc["part_size"]))
        self.ent = {s: scenario_entries(cfg, plan, s, tags25) for s in cfg["scenarios"]["decided"] +
                    cfg["scenarios"]["checks"]}
        self.fam = np.array([k[0] for k in sp.key_t])
        self.node_guard = np.array([guard[k[1]] for k in sp.key_t])
        self.cache: Dict[tuple, np.ndarray] = {}

    def feasible(self, scn: str) -> np.ndarray:
        ck = ("feas", scn)
        if ck not in self.cache:
            ok = np.ones(self.sp.n, bool)
            for tg in self.ent[scn][2]:
                ok &= np.isfinite(self.sp.iso[tg]["e15"])
            self.cache[ck] = ok
        return self.cache[ck]

    def emax(self, scn: str, col: str) -> np.ndarray:
        ck = ("e", scn, col)
        if ck not in self.cache:
            v = np.full(self.sp.n, -np.inf)
            for tp, tr in self.ent[scn][0]:
                x = self.sp.err(tp, tr, col)
                v = np.maximum(v, np.where(np.isfinite(x), x, np.inf))
            self.cache[ck] = v
        return self.cache[ck]

    def cvals(self, scn: str, enc: str) -> Tuple[np.ndarray, List[str]]:
        ck = ("c", scn, enc)
        if ck not in self.cache:
            col = "c14" if enc == "W14" else "c15"
            progs = self.ent[scn][1]
            self.cache[ck] = np.vstack([self.sp.iso[tg][col] for tg in progs])
        return self.cache[ck], self.ent[scn][1]

    def e2_wc(self, i: int, scn: str) -> Optional[float]:
        key = self.sp.key_t[i]
        vals = []
        for tg in self.ent[scn][2]:
            v = self.store.e2.get((key, tg))
            if v is None:
                return None
            vals.append(v)
        return max(vals)

    def e2_missing(self, i: int, scn: str) -> List[str]:
        key = self.sp.key_t[i]
        return [tg for tg in self.ent[scn][2] if (key, tg) not in self.store.e2]

    def clip(self, i: int, scn: str, enc: str, fam: str, model_only: bool):
        cs = self.cfg["clipping_signoff"]
        cv, progs = self.cvals(scn, enc)
        col = cv[:, i]
        if model_only:
            return ("pass" if np.max(col) <= cs["limit"] else "fail"), [], {}
        if np.max(col) > cs["cutoff"][fam]:
            return "fail", [], {}
        band = sorted(((float(c), tg) for c, tg in zip(col, progs) if c > cs["band"][fam]),
                      key=lambda t: (-t[0], t[1]))
        mc_used = {}
        for c, tg in band:
            st, jobs, share = mc_point(self.store, hw_of(self.sp.key_t[i]), tg, TOP[enc], self.n0, self.n1,
                                       self.part)
            if st == "pending":
                return "pending", jobs, mc_used
            mc_used[tg] = {"model": c, "share": share, "result": st}
            if st == "fail":
                return "fail", [], mc_used
        return "pass", [], mc_used

    def select(self, scn: str, g: dict, model_only: bool = False) -> dict:
        r, col, enc = g["target_lsb"], g["col"], g["enc"]
        cut = self.cfg["clipping_signoff"]["cutoff"]
        feas = self.feasible(scn)
        em = self.emax(scn, col)
        cv, _ = self.cvals(scn, enc)
        cmax = np.max(cv, axis=0)
        need_e2, need_mc = set(), []
        out = {"scenario": scn, "group": g["name"], "status": "pending"}

        def pool(fams, factor):
            lim = factor * r * self.node_guard
            ccut = np.array([self.cfg["clipping_signoff"]["limit"] if model_only else cut[f] for f in self.fam])
            ok = feas & np.isin(self.fam, fams) & (em <= lim) & (cmax <= ccut)
            idx = np.nonzero(ok)[0]
            return sorted(idx, key=lambda i: (self.sp.area[i], self.sp.keys[i])), lim

        def search(fams, factor, cap):
            idx, lim = pool(fams, factor)
            j = 0
            while j < len(idx):
                a0 = self.sp.area[idx[j]]
                level = [i for i in idx[j:] if abs(self.sp.area[i] - a0) <= 1e-12]
                j += len(level)
                miss = {i: self.e2_missing(i, scn) for i in level}
                if any(miss.values()):
                    for i, m_ in miss.items():
                        if m_:
                            need_e2.add((i, tuple(m_)))
                    return "pending"
                passing, pending = [], False
                for i in level:
                    e2 = self.e2_wc(i, scn)
                    if e2 > cap:
                        continue
                    st, jobs, used = self.clip(i, scn, enc, self.fam[i], model_only)
                    if st == "pass":
                        passing.append({"ks": self.sp.keys[i], "family": str(self.fam[i]),
                                        "area": float(self.sp.area[i]), "e2_wc": e2,
                                        "e_over_limit": float(em[i] / lim[i]), "clip_model_max": float(cmax[i]),
                                        "mc": used})
                    elif st == "pending":
                        pending = True
                        need_mc.extend(jobs)
                if pending:
                    return "pending"
                if passing:
                    return min(passing, key=lambda t: t["e2_wc"])
            return "none"

        u = search(["U"], 1.10, math.inf)
        if u == "pending":
            out.update({"need_e2": sorted(need_e2), "need_mc": need_mc})
            return out
        if u == "none":
            out.update({"status": "no_U", "U": None, "M": None, "Mplus": None, "need_e2": [], "need_mc": []})
            return out
        m_ = search(["M"], 1.0, u["e2_wc"])
        mp = search(["M", "U"], 1.0, u["e2_wc"])
        if "pending" in (m_, mp):
            out.update({"need_e2": sorted(need_e2), "need_mc": need_mc})
            return out
        out.update({"status": "decided", "U": u, "M": None if m_ == "none" else m_,
                    "Mplus": None if mp == "none" else mp, "need_e2": [], "need_mc": []})
        out["ratio_M"] = out["M"]["area"] / u["area"] if out["M"] else None
        out["ratio_Mplus"] = out["Mplus"]["area"] / u["area"] if out["Mplus"] else None
        return out


def binding(sel: Selector, scn: str, g: dict, ks: str, factor: float) -> dict:
    """Where a selected row is closest to its error limit and its clipping cutoff."""
    i = sel.sp.keys.index(ks)
    lim = factor * g["target_lsb"] * sel.node_guard[i]
    best = max(((float(sel.sp.err(tp, tr, g["col"])[i]) / lim, tp, tr) for tp, tr in sel.ent[scn][0]),
               key=lambda t: t[0])
    cv, progs = sel.cvals(scn, g["enc"])
    j = int(np.argmax(cv[:, i]))
    return {"e_over_limit": best[0], "pair": [best[1], best[2]], "clip_model_max": float(cv[j, i]),
            "clip_point": progs[j], "limit_lsb": float(lim)}


def phase_select(args) -> int:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_all()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    smoke = plan["smoke"]
    log = make_logger(run / "run.log")
    write_json(run / f"run_info_select_{now_jst().strftime('%H%M%S')}.json",
               {"experiment": "S4q", "phase": "select", "start_jst": now_jst().isoformat(timespec="seconds"),
                "sha256": hashes(cfg), "workers": args.workers})
    tags25 = J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    sp = Spaces(run, plan, J.nl_grid(jcfg))
    store = Store(cfg, run, tags25)
    sel = Selector(cfg, plan, sp, store, tags25, guard, smoke)
    groups = [g for g in group_defs(cfg, jcfg) if not smoke or g["name"] in cfg["smoke"]["groups"]]
    mcfg = cfg["monte_carlo"]
    max_cp = cfg["smoke"]["max_cellpoints"] if smoke else cfg["max_mc_cellpoints"]
    max_e2 = cfg["smoke"]["max_energy_rows"] if smoke else cfg["max_energy_rows"]
    t0 = time.time()
    runs = [(s, False) for s in cfg["scenarios"]["decided"]] + [("I25", True), ("I25", False)]
    status = "decided"
    rounds = 0
    while True:
        res = []
        for scn, mo in runs:
            for g in groups:
                x = sel.select(scn, g, model_only=mo)
                x["model_only"] = mo
                res.append(x)
        need_e2: Dict[int, set] = {}
        need_mc: Dict[tuple, int] = {}
        for x in res:
            for i, tgs in x.get("need_e2", []):
                need_e2.setdefault(i, set()).update(tgs)
            for hw, tg, b, ch, p, n in x.get("need_mc", []):
                need_mc[(tuple(hw), tg, b, ch, p)] = n
        if need_e2:
            if len(store.e2_new) + len(need_e2) > max_e2:
                log(f"budget: {len(store.e2_new) + len(need_e2)} energy rows would exceed {max_e2}; stopping")
                status = "budget_exceeded"
                break
            jobs = []
            for i, tgs in sorted(need_e2.items()):
                key = sp.key_t[i]
                fam, node, d, k, inv, w, l = key
                recs = {tg: {"inv": inv, "k": k, "w": w, "l": l, "d_v": d, "node": node,
                             "energy_fJ": float(sp.iso[tg]["energy_fJ"][i]),
                             "v_sp_UINV": float(sp.iso[tg]["v_sp_UINV"][i])} for tg in sorted(tgs)}
                jobs.append({"ks": sp.keys[i], "recs": recs})
            t1 = time.time()

            def on_e(r_):
                store.e2_new.setdefault(r_["ks"], {}).update(r_["e2"])
                for tg, v in r_["e2"].items():
                    store.e2[(parse_ks(r_["ks"]), tg)] = float(v)
                store.save_e2()
            run_pool(energy_job, jobs, args.workers, on_e)
            log(f"energies of {len(jobs)} rows ({sum(len(j_['recs']) for j_ in jobs)} row-points, "
                f"{time.time() - t1:.0f} s); {len(store.e2_new)} rows with new energies")
            continue
        if not need_mc:
            break
        simulated = {(tuple(x["hw"]), x["pvt"]) for x in store.mc_new} | {(k_[0], k_[1]) for k_ in need_mc}
        if len(simulated) > max_cp:
            log(f"budget: {len(simulated)} simulated cell-points would exceed {max_cp}; stopping")
            status = "budget_exceeded"
            break
        rounds += 1
        jobs = []
        for (hw, tg, b, ch, p), n in sorted(need_mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2],
                                                                             kv[0][3], kv[0][4])):
            seed = [mcfg["base_seed"], zlib.crc32(cell_name(hw).encode()), plan["tags"].index(tg),
                    BRANCHES.index(b), ch, p]
            jobs.append({"hw": list(hw), "pvt": tg, "branch": b, "chunk": ch, "part": p, "n": n, "seed": seed})
        jobs.sort(key=lambda x: (x["branch"] != "upper", -x["n"]))
        log(f"round {rounds}: {len(jobs)} Monte Carlo jobs: " + "; ".join(
            f"{cell_name(tuple(x['hw']))} {x['pvt']} {x['branch']} chunk {x['chunk']} part {x['part']} n {x['n']}"
            for x in jobs))

        def on_mc(r_):
            store.add_mc(r_)
            log(f"{r_['cell']} {r_['pvt']} {r_['branch']} chunk {r_['chunk']} part {r_['part']}: c14 "
                f"{r_['share'][14]:.4f} c15 {r_['share'][15]:.4f} (model {r_['model'][14]:.4f} / "
                f"{r_['model'][15]:.4f}); invalid {r_['invalid_frac']:.4f} ({r_['elapsed_s']} s)")
        run_pool(mc_job, jobs, args.workers, on_mc)
    out = {"status": status, "rounds": rounds, "elapsed_s": round(time.time() - t0, 1),
           "e2_conflicts": store.e2_conflicts, "mc_duplicates": store.duplicates,
           "n_e2_rows_new": len(store.e2_new), "n_mc_new": len(store.mc_new), "selections": []}
    for x in res:
        y = {k_: v for k_, v in x.items() if not k_.startswith("need_")}
        if x.get("status") == "decided":
            g = next(gg for gg in groups if gg["name"] == x["group"])
            for des, fac in (("U", 1.10), ("M", 1.0), ("Mplus", 1.0)):
                if x.get(des):
                    y[des]["binding"] = binding(sel, x["scenario"], g, x[des]["ks"], fac)
        out["selections"].append(y)
    write_json(run / "selections.json", s4.clean(out), indent=1)
    log(f"select: {status}; {sum(x.get('status') == 'decided' for x in res)} of {len(res)} decided "
        f"({out['elapsed_s']} s)")
    return 0


# --------------------------------------------------------------------------------------------- confirmation
def confirm_plan(cfg: dict, run: Path, plan: dict) -> dict:
    """Final cells of C and G at the confirmed targets: the pair where the model is closest to the limit over the
    cell's roles, and the pools needed there."""
    sel = json.loads((run / "selections.json").read_text())["selections"]
    cells: Dict[Tuple[str, str], dict] = {}
    for x in sel:
        if x["model_only"] or x["scenario"] not in cfg["confirmation"]["scenarios"] or x.get("status") != "decided":
            continue
        g = x["group"].split("|")
        if float(g[2]) not in cfg["confirmation"]["targets_lsb"] or g[1] not in ("linear",):
            continue
        for des in ("U", "M", "Mplus"):
            y = x.get(des)
            if not y:
                continue
            ck = (x["scenario"], y["ks"])
            c = cells.setdefault(ck, {"scenario": x["scenario"], "ks": y["ks"], "roles": []})
            c["roles"].append({"group": x["group"], "designer": des, "binding": y["binding"]})
    jobs, pools = [], {}
    for (scn, ks), c in sorted(cells.items()):
        b = max(c["roles"], key=lambda r_: r_["binding"]["e_over_limit"])["binding"]
        tp, tr = b["pair"]
        c["pair"] = [tp, tr]
        fam, node, d, k, inv, w, l = parse_ks(ks)
        hw = (k, inv, w, l)
        for tg in dict.fromkeys([tp, tr]):
            pools[f"{N.hw_name(hw)}@{tg}"] = {"hw": list(hw), "tag": tg}
    return {"cells": list(cells.values()), "pools": pools}


def pool_job(job: dict) -> dict:
    """A 2000-instance E4 pool (S4n builder) at any grid point."""
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_all()
    run, tg, n = Path(job["run"]), job["tag"], job["n"]
    hw = tuple(job["hw"])
    k, inv, w, l = hw
    out = run / "pools" / f"{N.hw_name(hw)}@{tg}.npz"
    summ = out.with_suffix(".json")
    if summ.exists():
        return json.loads(summ.read_text())
    t0 = time.time()
    m = J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k_: None, tg)
    corner, temp, _ = J.parse_tag(tg)
    pools = N.build_pools(cfg4, J.lib_of(jcfg, corner), temp, m.vdd, k, s4.inv_dict(e3b, inv), w, l, n,
                          lambda *a, **k_: None)
    N.save_pools(pools, out)
    nominal = {"L6T": float(pools["L6T"].v_sp[0]), "UINV": float(pools["UINV"].v_sp[0]),
               "model_L6T": float(m.pd(k)["vsw_nom"]), "model_UINV": float(m.ys(inv, k)["vy_star_nom"])}
    r1 = {"L6T": abs(nominal["L6T"] - nominal["model_L6T"]), "UINV": abs(nominal["UINV"] - nominal["model_UINV"])}
    r1["pass"] = bool(r1["L6T"] <= 1e-6 and r1["UINV"] <= 1e-6)
    res = {"hw": list(hw), "tag": tg, "n": n, "sha256": sha256_file(out), "nominal": nominal, "R1q": r1,
           "elapsed_s": round(time.time() - t0, 1)}
    tmp = summ.with_suffix(".tmp")
    write_json(tmp, s4.clean(res), indent=1)
    os.replace(tmp, summ)
    return res


def confirm_job(job: dict) -> dict:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_all()
    run = Path(job["run"])
    out = run / "confirm" / f"{job['scenario']}__{job['ks'].replace('|', '_').replace('/', 'x')}.json"
    if out.exists():
        return json.loads(out.read_text())
    t0 = time.time()
    key = parse_ks(job["ks"])
    fam, node, d, k, inv, w, l = key
    n = job["n"]
    hw = (k, inv, w, l)
    inst = {tg: N.load_pools(run / "pools" / f"{N.hw_name(hw)}@{tg}.npz") for tg in dict.fromkeys(job["pair"])}
    tp, tr = job["pair"]
    cfg_c = N.cell_cfg_of(cfg4, e3b, key, n)
    a = N.E4.a_uniform(float(cfg4["times_inference_s"]["1y"]), cfg4["pcm_model"]["t0"])
    lv = P.cell_levels_2(inst[tp], inst[tr], cfg_c, node, n, a, "tracked")
    res = {"scenario": job["scenario"], "ks": job["ks"], "pair": job["pair"], "n": n, "roles": job["roles"],
           "system": {}}
    for enc, top in TOP.items():
        res["system"][enc] = P.summarize(lv, top, cfg["confirmation"]["bootstrap_replicates"],
                                         [cfg["confirmation"]["base_seed"], zlib.crc32(job["ks"].encode()), top])
    res["elapsed_s"] = round(time.time() - t0, 1)
    tmp = out.with_suffix(".tmp")
    write_json(tmp, s4.clean(res), indent=1)
    os.replace(tmp, out)
    return res


def phase_confirm(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    smoke = plan["smoke"]
    log = make_logger(run / "run.log")
    write_json(run / f"run_info_confirm_{now_jst().strftime('%H%M%S')}.json",
               {"experiment": "S4q", "phase": "confirm", "start_jst": now_jst().isoformat(timespec="seconds"),
                "sha256": hashes(cfg), "workers": args.workers})
    (run / "pools").mkdir(exist_ok=True)
    (run / "confirm").mkdir(exist_ok=True)
    cp = confirm_plan(cfg, run, plan)
    n = cfg["smoke"]["n_instances"] if smoke else cfg["confirmation"]["n_instances"]
    max_pools = cfg["smoke"]["max_pools"] if smoke else cfg["confirmation"]["max_pools"]
    write_json(run / "confirm_plan.json", cp, indent=1)
    if len(cp["pools"]) > max_pools:
        log(f"confirm: {len(cp['pools'])} pools exceed the budget of {max_pools}; the cells are confirmed in the "
            f"order of the plan until the budget is used")
    t0 = time.time()
    order, pools_used = [], set()
    for c in cp["cells"]:
        fam, node, d, k, inv, w, l = parse_ks(c["ks"])
        need = {f"{N.hw_name((k, inv, w, l))}@{tg}" for tg in c["pair"]}
        if len(pools_used | need) > max_pools:
            c["confirmed"] = False
            continue
        pools_used |= need
        c["confirmed"] = True
        order.append(c)
    jobs = [{"run": str(run), "hw": cp["pools"][p]["hw"], "tag": cp["pools"][p]["tag"], "n": n}
            for p in sorted(pools_used)]
    log(f"confirm: {len(order)} cells, {len(jobs)} pools on {args.workers} processes")
    run_pool(pool_job, jobs, args.workers,
             lambda r_: log(f"pool {N.hw_name(tuple(r_['hw']))}@{r_['tag']}: R1q {r_['R1q']['pass']} "
                            f"({r_['elapsed_s']} s; {time.time() - t0:.0f} s)"))
    cj = [{"run": str(run), "scenario": c["scenario"], "ks": c["ks"], "pair": c["pair"], "roles": c["roles"],
           "n": n} for c in order]
    run_pool(confirm_job, cj, args.workers,
             lambda r_: log(f"confirm {r_['scenario']} {r_['ks']} {r_['pair']}: e_sys W14 "
                            f"{r_['system']['W14']['e_sys']:.4f}, W15 {r_['system']['W15']['e_sys']:.4f} "
                            f"({r_['elapsed_s']} s)"))
    write_json(run / "confirm_plan.json", cp, indent=1)
    log(f"confirm phase done ({time.time() - t0:.0f} s)")
    return 0


# --------------------------------------------------------------------------------------------- decide
def phase_decide(args) -> int:
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = load_all()
    run = ROOT / args.run
    plan = json.loads((run / "plan.json").read_text())
    log = make_logger(run / "decide.log")
    write_json(run / "run_info_decide.json", {"experiment": "S4q", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg)})
    grid = J.nl_grid(jcfg)
    tags25 = J.all_tags(jcfg)
    sp = Spaces(run, plan, grid)
    tol = cfg["validation"]["tolerance"]
    # R1q: isothermal W15 values at the S4j points against the S4j spaces (every row computed at the point; rows
    # pruned at the combo's 27 C point are not computed at its -40 C and 85 C points)
    r1 = []
    for tg in tags25:
        if tg not in sp.iso:
            continue
        name, temp = sp.combo_of_tag[tg]
        ref = {norm(k_): x for k_, x in J.read_space(ROOT / cfg["reuse"]["s4j_run"] / f"space_{tg}.csv").items()}
        n_cmp, worst, mism = 0, 0.0, 0
        v = sp.iso[tg]
        for i, key in enumerate(sp.key_t):
            if temp != 27 and sp.prune[name][i] is not None:
                continue
            has, x = bool(np.isfinite(v["e15"][i])), ref.get(key)
            if has != (x is not None):
                mism += 1
                continue
            if not has:
                continue
            for c_new, c_old in (("e15", "e_cell"), ("c15", "p_clip_top_c"), ("area_um2", "area_um2"),
                                 ("energy_fJ", "energy_fJ")) + tuple((f"e15|{h.nl_label(*g)}",
                                                                      f"e_cell|{h.nl_label(*g)}") for g in grid):
                a_, b_ = float(v[c_new][i]), float(x[c_old])
                worst = max(worst, abs(a_ - b_) / max(abs(b_), 1e-300))
            n_cmp += 1
        r1.append({"tag": tg, "rows": n_cmp, "row_set_mismatches": mism, "max_rel": worst,
                   "pass": bool(mism == 0 and worst <= cfg["checks_tolerance"]["R1q"])})
    r2 = {name: {"max_rel": s["R2q_max_rel"], "rows": s["R2q_rows"], "nonfinite": s["R2q_nonfinite_mismatches"]}
          for name, s in sp.summary.items()}
    checks = {"R1q": bool(r1) and all(x["pass"] for x in r1),
              "R2q": all(v["max_rel"] <= cfg["checks_tolerance"]["R2q"] and v["nonfinite"] == 0 for v in r2.values())}
    val = json.loads((run / "validate.json").read_text()) if (run / "validate.json").exists() else None
    selp = run / "selections.json"
    sel = json.loads(selp.read_text()) if selp.exists() else None
    out = {"checks": checks, "R1q": r1, "R2q": r2, "validate": val and {k_: val[k_] for k_ in
                                                                         ("Q1a", "n_cross", "pass_cross",
                                                                          "ratio_range_cross")},
           "select_status": sel and sel["status"]}
    labels: Dict[str, str] = {}
    # R3q: the selection code with the model clipping on the 25 S4j points reproduces S4j / S4m; with the Monte
    # Carlo sign-off it reproduces S4md / S4me / S4o (U, M, Mplus)
    if sel:
        s4o = {x["group"]: x for x in json.loads((ROOT / cfg["reuse"]["s4o_run"] / "decision.json").read_text())
               ["selections"]}
        r3 = []
        for x in sel["selections"]:
            if x["scenario"] != "I25" or x["group"] not in s4o:
                continue
            ref = s4o[x["group"]]["model_only"] if x["model_only"] else s4o[x["group"]]
            for des in ("U", "M", "Mplus"):
                a_ = (x.get(des) or {}).get("ks")
                b_ = (ref.get(des) or {}).get("ks")
                same = (a_ is None and b_ is None) or (a_ is not None and b_ is not None and
                                                       parse_ks(a_) == parse_ks(b_))
                r3.append({"group": x["group"], "model_only": x["model_only"], "designer": des, "S4q": a_,
                           "S4o": b_, "pass": bool(same)})
        out["R3q"] = {"rows": r3, "pass": bool(r3) and all(y["pass"] for y in r3)}
        checks["R3q"] = out["R3q"]["pass"]
        out["R4q"] = {"energy_conflicts": sel["e2_conflicts"], "mc_duplicates": sel["mc_duplicates"]}
        checks["R4q"] = not sel["e2_conflicts"]
        # decisions
        res = {}
        for x in sel["selections"]:
            if x["model_only"] or x["scenario"] not in cfg["scenarios"]["decided"]:
                continue
            res.setdefault(x["scenario"], {})[x["group"]] = x
        for scn in ("C", "G"):
            rows = res.get(scn, {})
            bad, nod, inc = [], [], []
            for gname, x in rows.items():
                if float(gname.split("|")[2]) not in cfg["criteria"]["targets_lsb"]:
                    continue
                if x.get("status") == "pending":         # search stopped by a budget: not decided
                    inc.append(gname)
                elif x.get("status") != "decided" or not x.get("M"):
                    nod.append(gname)
                elif x["ratio_M"] > cfg["criteria"]["ratio_max"]:
                    bad.append(f"{gname}:{x['ratio_M']:.3f}")
            parts = []
            if inc:
                parts.append(f"INCOMPLETE_{scn}_" + ",".join(sorted(inc)))
            if nod:
                parts.append(f"NO_DESIGN_{scn}_" + ",".join(sorted(nod)))
            if bad:
                parts.append(f"ADVANTAGE_FAILS_{scn}_" + ",".join(sorted(bad)))
            labels[scn] = ";".join(parts) if parts else f"CO_DESIGN_ADVANTAGE_HOLDS_{scn}"
    conf = []
    if (run / "confirm_plan.json").exists():
        cp = json.loads((run / "confirm_plan.json").read_text())
        for c in cp["cells"]:
            f = run / "confirm" / f"{c['scenario']}__{c['ks'].replace('|', '_').replace('/', 'x')}.json"
            if not f.exists():
                conf.append({"scenario": c["scenario"], "ks": c["ks"], "confirmed": False})
                continue
            r_ = json.loads(f.read_text())
            i = sp.index[parse_ks(c["ks"])]
            tp, tr = c["pair"]
            for role in c["roles"]:
                enc = role["group"].split("|")[0]
                col = "e14" if enc == "W14" else "e15"
                lim = role["binding"]["limit_lsb"]
                s_ = r_["system"][enc]
                b95 = s_["bootstrap95"]["e_sys"]
                row = {"scenario": c["scenario"], "ks": c["ks"], "pair": c["pair"], "group": role["group"],
                       "designer": role["designer"], "limit": lim, "e_sys": s_["e_sys"],
                       "e_sys_over_limit": s_["e_sys"] / lim, "boot95_over_limit": [b95[0] / lim, b95[1] / lim],
                       "pass_limit": bool(s_["e_sys"] <= lim)}
                for b in TYPES2:
                    mod = float(sp.err(tp, tr, f"{col}_{b}")[i])
                    sysv = float(s_["enc"][b])
                    row[f"model_{b}"], row[f"system_{b}"] = mod, sysv
                    row[f"pass_model_{b}"] = bool(abs(mod - sysv) <= max(tol["rel"] * sysv, tol["abs_lsb"]))
                conf.append(row)
        done = [x for x in conf if "pass_limit" in x]
        out["confirmation"] = conf
        if done:
            fails = [f"{x['scenario']}:{x['group']}:{x['designer']}" for x in done if not x["pass_limit"]]
            mfail = [f"{x['scenario']}:{x['group']}:{x['designer']}" for x in done
                     if not (x["pass_model_L6T"] and x["pass_model_UINV"])]
            labels["Q4"] = ("FINAL_CELLS_HOLD_IN_SYSTEM" if not fails else "FINAL_CELLS_EXCEED_" + ",".join(fails))
            labels["Q1b"] = ("NONISO_MODEL_HOLDS_PROSPECTIVE" if not mfail else
                             f"NONISO_MODEL_FAILS_PROSPECTIVE_{len(mfail)}_OF_{len(done)}")
    if val:
        labels["Q1a"] = val["Q1a"]
    # every decision (Q1a, Q1b, Q2 = C, Q3 = G, Q4) is made only if R1q-R4q pass
    gate_ok = sel is not None and all(checks.values())
    out["decisions"] = labels if gate_ok else {"gate": "CHECKS_FAILED" if sel else "NO_SELECTIONS",
                                               "not_decided": labels}
    write_json(run / "decision.json", s4.clean(out), indent=1)
    log(f"checks {checks}; decisions {out['decisions']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("phase", choices=["init", "space", "validate", "select", "confirm", "decide"])
    ap.add_argument("--run")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    return {"init": phase_init, "space": phase_space, "validate": phase_validate, "select": phase_select,
            "confirm": phase_confirm, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
