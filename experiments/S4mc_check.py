"""S4mc: completion of the S4m checks.

Phases:
    python experiments/S4mc_check.py init
    python experiments/S4mc_check.py eval --run results/S4mc_<stamp> --points 0:13
    python experiments/S4mc_check.py eval --run results/S4mc_<stamp> --points 13:25
    python experiments/S4mc_check.py mc --run results/S4mc_<stamp> --part selected
    python experiments/S4mc_check.py mc --run results/S4mc_<stamp> --part rejected      (after all eval points)
    python experiments/S4mc_check.py decide --run results/S4mc_<stamp>

eval: every candidate row of the S4m selections (tt-feasible under the W14 rule, area not above the selection) at the
25 PVT points without early stop, one CSV per point (a finished point is skipped, so a phase can be resumed).
mc: Monte Carlo of threshold-verify programming at a PVT point (S4j procedure), measured share of clipped bounds per
level for both branches, against the model. decide: selections recomputed from the stored values by a routine of
its own, top-level ordering of the model clipping, Monte Carlo agreement and consistency of the clipping decisions.
Use --smoke for a code check (two rows, one point, 20 instances) in a separate results folder.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4m_level15 as M  # noqa: E402
from S4b_cell_system import G_MAX  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

L, j, h, s4 = M.L, M.j, M.h, M.s4
CFG_PATH = ROOT / "experiments" / "S4mc_config.json"
CLIP_MAX = M.CLIP_MAX
TOP = 14
VARIANTS = {"linear": "e14", "nonlinear": "e14_nl"}
KEYF = ("family", "node", "d_v", "k", "inv", "w", "l")
Z95 = 1.959963984540054


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), ROOT / "experiments" / "S4mc_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k not in ("note", "s4m_run") and (ROOT / v).is_file()]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "pcm_iv",
                                                       "sky130_models", "pcm_model", "io_utils")]
    for f in ("S4_cell_system.py", "S4b_cell_system.py", "S4c_cell_system.py", "S4e_cell_system.py",
              "P0_codesign_probe.py", "E3b_upper_branch.py"):
        files.append(ROOT / "experiments" / f)
    run = ROOT / cfg["reuse"]["s4m_run"]
    files += [run / "space_tt.csv", run / "pvt_linear.json", run / "pvt_nonlinear.json"]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in dict.fromkeys(files)}


def key_of(x: dict) -> tuple:
    return (x["family"], x["node"], float(x["d_v"]), float(x["k"]), x["inv"], float(x["w"]), float(x["l"]))


def key_str(k: tuple) -> str:
    return "|".join(str(v) for v in k)


def wilson(kc: int, n: int):
    if n == 0:
        return math.nan, math.nan
    p = kc / n
    den = 1 + Z95 ** 2 / n
    c = p + Z95 ** 2 / (2 * n)
    half = Z95 * math.sqrt(p * (1 - p) / n + Z95 ** 2 / (4 * n * n))
    return (c - half) / den, (c + half) / den


def s4m_rows(cfg: dict) -> Dict[str, list]:
    run = ROOT / cfg["reuse"]["s4m_run"]
    return {v: json.loads((run / f"pvt_{v}.json").read_text())["rows"] for v in VARIANTS}


def guard_of(cfg: dict) -> dict:
    return json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]


# --------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    guard = guard_of(cfg)
    tt = []
    for x in csv.DictReader(open(ROOT / cfg["reuse"]["s4m_run"] / "space_tt.csv", encoding="utf-8")):
        for q in M.NUMS:
            x[q] = float(x[q])
        tt.append(x)
    member: Dict[str, dict] = {}
    groups = []
    for v, rows in s4m_rows(cfg).items():
        col = VARIANTS[v]
        for r_ in rows:
            r = r_["target_lsb"]
            for fam, lim in (("U", 1.10 * r), ("M", r)):
                sel = r_[fam]
                cand = [x for x in tt if x["family"] == fam and x[col] <= lim * guard[x["node"]]
                        and x["c14"] <= CLIP_MAX and x["area_um2"] <= sel["area_um2"] + 1e-12]
                gname = f"{v}|{r:g}|{fam}"
                groups.append({"group": gname, "variant": v, "target_lsb": r, "family": fam, "n": len(cand),
                               "set": "low" if r < 0.15 else "main"})
                for x in cand:
                    ks = key_str(key_of(x))
                    member.setdefault(ks, {"key": list(key_of(x)), "groups": []})["groups"].append(gname)
    keys = sorted(member.values(), key=lambda e: (e["key"][0], float(next(x["area_um2"] for x in tt
                                                                        if key_str(key_of(x)) == key_str(tuple(e["key"]))))))
    if args.smoke:
        keys = [k for k in keys if any(g.endswith("|0.2|U") for g in k["groups"])][:1] + \
               [k for k in keys if any(g.endswith("|0.2|M") for g in k["groups"])][:1]
    write_json(run / "candidates.json", {"groups": groups, "rows": keys}, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S4mc", "phase": "init", "smoke": bool(args.smoke),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg), "n_rows": len(keys)})
    write_json(run / "config_used.json", cfg)
    print(run.relative_to(ROOT))
    return 0


EVAL_FIELDS = list(KEYF) + ["feasible", "area_um2", "energy_fJ", "e2_fJ", "e_cell", "e14", "e_cell_nl", "e14_nl",
                            "c13", "c14", "c15", "top_level_0_14", "excess_over_c14"]


def phase_eval(args) -> int:
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / f"eval_{args.points.replace(':', '-')}.log")
    info = {"experiment": "S4mc", "phase": f"eval {args.points}", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg)}
    keys = [tuple(e["key"]) for e in json.loads((run / "candidates.json").read_text())["rows"]]
    tags = j.all_tags(jcfg)
    a, b = (int(v) for v in args.points.split(":"))
    pts = [t for t in tags[a:b]] if not args.smoke else [j.TT]
    ev = M.Evaluator(jcfg, cfg4, e3b, p0cfg, log, h.occupancy(gcfg))
    t0 = time.time()
    for tg in pts:
        out_p = run / f"eval_{tg}.csv"
        if out_p.exists():
            log(f"{tg}: exists, skipped")
            continue
        m = ev.model(tg, 0.0)
        out = []
        for key in keys:
            fam, node, d, k, inv, w, l = key
            rec = dict(zip(KEYF, key))
            y = ev.row(tg, 0.0, key)
            if y is None:
                rec["feasible"] = False
                out.append(rec)
                continue
            geo = (w, l)
            cl = np.asarray(m.clip_levels("L6T", geo, inv, k, d), float)
            pc = np.asarray(m.clip_upper_offset(geo, geo, inv, k, d)[0], float)
            clv = np.where(np.isfinite(pc), np.maximum(cl, pc), np.inf)
            rec.update({"feasible": True, "area_um2": y["area_um2"], "energy_fJ": y["energy_fJ"],
                        "e2_fJ": ev.e2(tg, 0.0, key), "e_cell": y["e_cell"], "e14": y["e14"],
                        "e_cell_nl": y["e_cell_nl"], "e14_nl": y["e14_nl"], "c13": float(clv[13]), "c14": y["c14"],
                        "c15": y["p_clip_top_c"], "top_level_0_14": int(np.argmax(clv[:TOP + 1])),
                        "excess_over_c14": float(np.max(clv[:TOP + 1]) - clv[TOP])})
            out.append(rec)
        tmp = out_p.with_suffix(".tmp")
        with open(tmp, "w", newline="", encoding="utf-8") as f:
            wr = csv.DictWriter(f, fieldnames=EVAL_FIELDS)
            wr.writeheader()
            for r in out:
                wr.writerow({q: r.get(q, "") for q in EVAL_FIELDS})
        tmp.replace(out_p)
        log(f"{tg}: {len(out)} rows, {sum(1 for r in out if r['feasible'])} feasible ({time.time() - t0:.0f} s)")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "points": pts})
    write_json(run / f"run_info_eval_{args.points.replace(':', '-')}.json", info)
    return 0


# --------------------------------------------------------------------------------------------- Monte Carlo
def mc_clip(m, branch: str, x: dict, n: int, seed: list) -> dict:
    """Threshold-verify programming of one branch at t0 for n mismatched instances at the model's corner, temperature
    and VDD; returns the measured share of clipped bounds per level and the model's P_clip per level."""
    rng = np.random.default_rng(seed)
    draws = {k_: rng.standard_normal((n, 4)) for k_ in ("div", "pd", "invn", "invp")}
    mm = {k_: [{q: float(v) for q, v in zip(j.MM_KEYS, r)} for r in z] for k_, z in draws.items()}
    sw = m.sw
    pdd = s4.pd_dict(x["k"])
    i_sw = 100e-9 * pdd["w_um"] / pdd["l_um"]
    vg, cur = j.iv_sweep(m.lib, pdd["device"], pdd["w_um"], pdd["l_um"], [m.vdd] * (n + 1), [None] + mm["pd"],
                         sw["vg_start"], sw["vg_stop"], sw["vg_step"], temp=m.temp)
    vsw = np.array([j.switching_voltage(vg, cur[i], i_sw) for i in range(n + 1)])
    geo = (x["w"], x["l"])
    d = x["d_v"]
    # shared data line: the input map follows the nominal lower divider at V_sw,nom
    vg0, cur0 = j.iv_sweep(m.lib, "nfet_01v8", x["w"], x["l"], [vsw[0]], [None], sw["vg_start"], sw["vg_stop"],
                           sw["vg_step"], temp=m.temp)
    nom_lo = j.IVCurve.from_arrays(vg0, cur0[0], j.I_FLOOR)
    g_t = j.g_of_x(j.THETA, m.g_lo, m.g_hi)
    v_dl = j.bound(nom_lo, g_t, vsw[0] + d, vsw[0])
    if branch == "lower":
        vsp = vsw
        model = np.asarray(m.clip_levels("L6T", geo, x["inv"], x["k"], d), float)
        nom_check = abs(vsp[0] - m.pd(x["k"])["vsw_nom"])
    else:
        inv = s4.inv_dict(m.e3b, x["inv"])
        y, z = j.transfer(m.lib, inv, [None] + mm["invn"], [None] + mm["invp"], m.vdd, sw, temp=m.temp)
        vsp = np.array([j.input_at_output(y, z[i], vsw[i]) for i in range(n + 1)])
        model = np.asarray(m.clip_upper_offset(geo, geo, x["inv"], x["k"], d)[0], float)
        nom_check = abs(vsp[0] - m.ys(x["inv"], x["k"])["vy_star_nom"])
    vg_d, cur_d = j.iv_sweep(m.lib, "nfet_01v8", x["w"], x["l"], list(vsp), [None] + mm["div"],
                             sw["vg_start"], sw["vg_stop"], sw["vg_step"], temp=m.temp)
    cv = [j.IVCurve.from_arrays(vg_d, cur_d[i], j.I_FLOOR) for i in range(n + 1)]
    v_sl = vsp[0] + d
    i_prog = np.vstack([cv[i].i_at(v_dl) for i in range(1, n + 1)])
    den = (v_sl - vsp[1:])[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        g_need = np.where(den > 0, i_prog / den * 1e6, np.inf)
    valid = ~np.isnan(g_need) & ~np.isnan(i_prog)
    clipped = valid & (g_need > G_MAX)
    nv = valid.sum(axis=0)
    nc = clipped.sum(axis=0)
    return {"branch": branch, "n": n, "n_valid": nv.tolist(), "n_clipped": nc.tolist(),
            "share": (nc / np.maximum(nv, 1)).tolist(), "model": model.tolist(),
            "invalid_frac": float(1 - valid.mean()), "nominal_vsp_diff_V": float(nom_check)}


def hw_of(key) -> tuple:
    fam, node, d, k, inv, w, l = key
    return (fam, float(d), float(k), inv, float(w), float(l))


def read_eval(run: Path, tags: List[str]) -> Dict[str, Dict[str, dict]]:
    out = {}
    for tg in tags:
        p = run / f"eval_{tg}.csv"
        rows = {}
        for x in csv.DictReader(open(p, encoding="utf-8")):
            x["feasible"] = x["feasible"] == "True"
            for q in EVAL_FIELDS[len(KEYF) + 1:]:
                x[q] = float(x[q]) if x.get(q, "") not in ("", None) else math.nan
            rows[key_str(key_of(x))] = x
        out[tg] = rows
    return out


def recompute(cfg: dict, run: Path, tags: List[str], ev_all, cands: dict) -> Dict[str, dict]:
    """Selections from the stored per-point values: smallest area meeting the rule at all points, ties and the M
    energy cap on the largest E' over the points (S4m rules), written independently of S4m_level15.select."""
    guard = guard_of(cfg)
    by_group: Dict[str, List[str]] = {}
    for e in cands["rows"]:
        for g in e["groups"]:
            by_group.setdefault(g, []).append(key_str(tuple(e["key"])))

    def stats(ks: str, col: str, lim: float):
        recs = [ev_all[tg].get(ks) for tg in tags]
        if any(r_ is None or not r_["feasible"] for r_ in recs):
            return None
        node = recs[0]["node"]
        e = np.array([r_[col] for r_ in recs])
        c = np.array([r_["c14"] for r_ in recs])
        e2 = np.array([r_["e2_fJ"] for r_ in recs])
        return {"ok_err": bool(np.all(e <= lim * guard[node])), "ok_clip": bool(np.all(c <= CLIP_MAX)),
                "e_max_over_limit": float(e.max() / lim / guard[node]), "worst_err": tags[int(np.argmax(e))],
                "clip_max": float(c.max()), "worst_clip": tags[int(np.argmax(c))], "e2_wc": float(e2.max()),
                "area": recs[0]["area_um2"]}

    res = {}
    for v, col in VARIANTS.items():
        for r in sorted({g["target_lsb"] for g in cands["groups"]}):
            sel = {}
            for fam, lf in (("U", 1.10), ("M", 1.0)):
                lim = lf * r
                cap = sel["U"]["e2_wc"] if fam == "M" and sel.get("U") else math.inf
                pool = []
                for ks in by_group.get(f"{v}|{r:g}|{fam}", []):
                    st = stats(ks, col, lim)
                    if st is not None:
                        pool.append((ks, st))
                pool.sort(key=lambda t: t[1]["area"])
                best, i = None, 0
                while i < len(pool):
                    a0 = pool[i][1]["area"]
                    same = [t for t in pool[i:] if abs(t[1]["area"] - a0) <= 1e-12]
                    good = [t for t in same if t[1]["ok_err"] and t[1]["ok_clip"] and t[1]["e2_wc"] <= cap]
                    if good:
                        best = min(good, key=lambda t: t[1]["e2_wc"])
                        break
                    i += len(same)
                sel[fam] = None if best is None else dict(best[1], key=best[0])
                # rejected by clipping only: smaller rows meeting the error rule (and cap) everywhere, c14 > limit
                if best is not None:
                    rej = [t for t in pool if t[1]["area"] < best[1]["area"] - 1e-12 and t[1]["ok_err"]
                           and not t[1]["ok_clip"] and t[1]["e2_wc"] <= cap]
                    if rej:
                        amax = max(t[1]["area"] for t in rej)
                        top = min([t for t in rej if abs(t[1]["area"] - amax) <= 1e-12], key=lambda t: t[1]["e2_wc"])
                        sel[fam + "_rejected_clip"] = dict(top[1], key=top[0])
                    sel[fam + "_n_smaller"] = sum(1 for t in pool if t[1]["area"] < best[1]["area"] - 1e-12)
                    sel[fam + "_n_smaller_fail"] = {
                        "error": sum(1 for t in pool if t[1]["area"] < best[1]["area"] - 1e-12 and not t[1]["ok_err"]),
                        "clip": sum(1 for t in pool if t[1]["area"] < best[1]["area"] - 1e-12 and not t[1]["ok_clip"]),
                        "energy": sum(1 for t in pool if t[1]["area"] < best[1]["area"] - 1e-12 and t[1]["e2_wc"] > cap)}
            u, mm_ = sel.get("U"), sel.get("M")
            sel["area_ratio"] = mm_["area"] / u["area"] if (u and mm_) else None
            res[f"{v}|{r:g}"] = sel
    return res


def phase_mc(args) -> int:
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / f"mc_{args.part}.log")
    info = {"experiment": "S4mc", "phase": f"mc {args.part}", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg)}
    mcfg = cfg["monte_carlo"]
    tags = j.all_tags(jcfg)
    jobs: Dict[tuple, dict] = {}
    if args.part == "selected":
        for v, rows in s4m_rows(cfg).items():
            for r_ in rows:
                if r_["target_lsb"] not in (0.2, 0.3):
                    continue
                for fam in ("U", "M"):
                    b_ = r_[fam]
                    hw = (fam, float(b_["d_v"]), float(b_["k"]), b_["inv"], float(b_["div"][0]), float(b_["div"][1]))
                    for tg in ([j.TT] if args.smoke else [b_["worst_clip"], j.TT]):
                        jobs.setdefault((hw, tg), {"roles": set()})["roles"].add(f"selected {fam} {v} {r_['target_lsb']:g}")
    else:
        cands = json.loads((run / "candidates.json").read_text())
        ev_all = read_eval(run, tags)
        sel = recompute(cfg, run, tags, ev_all, cands)
        for g, s in sel.items():
            if not g.endswith(("|0.2", "|0.3")):
                continue
            for fam in ("U", "M"):
                rj = s.get(fam + "_rejected_clip")
                if rj is None:
                    continue
                key = tuple(ks if i in (0, 1, 4) else float(ks) for i, ks in enumerate(rj["key"].split("|")))
                jobs.setdefault((hw_of(key), rj["worst_clip"]), {"roles": set()})["roles"].add(f"rejected {fam} {g}")
    out_p = run / f"mc_{args.part}.json"
    done = json.loads(out_p.read_text())["rows"] if out_p.exists() else []
    seen = {(r_["cell"], r_["pvt"], r_["branch"]) for r_ in done}
    out = list(done)
    t0 = time.time()
    n = mcfg["smoke_n"] if args.smoke else mcfg["n_instances"]
    for i, ((hw, tg), jb) in enumerate(sorted(jobs.items(), key=lambda kv: (str(kv[0][0]), kv[0][1]))):
        fam, d, k, inv, w, l = hw
        cell = f"{fam}|D{d:g}|k{k:g}|{inv}|{w:g}/{l:g}"
        m = j.model_at(jcfg, cfg4, e3b, p0cfg, log, tg)
        x = {"d_v": d, "k": k, "inv": inv, "w": w, "l": l}
        for jb_, branch in enumerate(("lower", "upper")):
            if (cell, tg, branch) in seen:
                continue
            t1 = time.time()
            r = mc_clip(m, branch, x, n, [mcfg["base_seed"], i, jb_, tags.index(tg), 1 if args.part == "rejected" else 0])
            r.update({"cell": cell, "hw": list(hw), "pvt": tg, "roles": sorted(jb["roles"]),
                      "elapsed_s": round(time.time() - t1, 1)})
            out.append(r)
            write_json(out_p, s4.clean({"rows": out}), indent=1)
            log(f"{cell} {tg} {branch}: c14 MC {r['share'][TOP]:.4f} model {r['model'][TOP]:.4f}; c13 MC "
                f"{r['share'][13]:.4f} model {r['model'][13]:.4f}; c15 MC {r['share'][15]:.4f}; invalid "
                f"{r['invalid_frac']:.4f}; nominal {r['nominal_vsp_diff_V']:.1e} V ({r['elapsed_s']} s)")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "jobs": len(jobs), "elapsed_s": round(time.time() - t0, 1)})
    write_json(run / f"run_info_mc_{args.part}.json", info)
    return 0


def phase_decide(args) -> int:
    cfg = load_cfg()
    jcfg, *_ = j.load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / "decide.log")
    info = {"experiment": "S4mc", "phase": "decide", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg)}
    tags = j.all_tags(jcfg)
    cands = json.loads((run / "candidates.json").read_text())
    ev_all = read_eval(run, tags)
    # R1c
    tt = {key_str(key_of(x)): x for x in csv.DictReader(open(ROOT / cfg["reuse"]["s4m_run"] / "space_tt.csv",
                                                              encoding="utf-8"))}
    pairs = (("area_um2", "area_um2"), ("energy_fJ", "energy_fJ"), ("e_cell", "e_cell"), ("c15", "p_clip_top_c"),
             ("e14", "e14"), ("c14", "c14"), ("e_cell_nl", "e_cell_nl"), ("e14_nl", "e14_nl"))
    worst, nrow = 0.0, 0
    for ks, x in ev_all[j.TT].items():
        y = tt[ks]
        nrow += 1
        for a_, b_ in pairs:
            worst = max(worst, abs(float(x[a_]) - float(y[b_])))
    r1 = {"rows": nrow, "candidates": len(cands["rows"]), "max_diff": worst,
          "pass": bool(nrow == len(cands["rows"]) and worst <= 1e-12)}
    # N1, R3c
    sel = recompute(cfg, run, tags, ev_all, cands)
    ref = s4m_rows(cfg)
    n1, r3, diffs = [], True, []
    for v in VARIANTS:
        for r_ in ref[v]:
            g = f"{v}|{r_['target_lsb']:g}"
            s = sel[g]
            same = {}
            for fam in ("U", "M"):
                b_ = r_[fam]
                ks_ref = key_str((fam, b_["node"], float(b_["d_v"]), float(b_["k"]), b_["inv"], float(b_["div"][0]),
                                  float(b_["div"][1])))
                same[fam] = bool(s[fam] is not None and s[fam]["key"] == ks_ref)
                if same[fam]:
                    for a_, b2 in (("e_max_over_limit", "e_max_over_limit"), ("clip_max", "clip_max"),
                                   ("e2_wc", "energy2_wc_fJ")):
                        dlt = abs(s[fam][a_] - b_[b2])
                        if dlt > 1e-9:
                            r3 = False
                            diffs.append((g, fam, a_, s[fam][a_], b_[b2]))
                    for a_ in ("worst_err", "worst_clip"):
                        if s[fam][a_] != b_[a_]:
                            r3 = False
                            diffs.append((g, fam, a_, s[fam][a_], b_[a_]))
            n1.append({"group": g, "target_lsb": r_["target_lsb"], "same_U": same["U"], "same_M": same["M"],
                       "ratio_s4m": r_["area_ratio"], "ratio_recomputed": s["area_ratio"]})
    main = [x for x in n1 if x["target_lsb"] in (0.2, 0.3)]
    fails = [x["group"].replace("|", "_") for x in main if not (x["same_U"] and x["same_M"])]
    # N2: top-level ordering for the selected rows (and counts over all rows)
    sel_keys = {s[f]["key"] for g, s in sel.items() if g.endswith(("|0.2", "|0.3")) for f in ("U", "M") if s.get(f)}
    n2_bad = [(ks, tg) for tg in tags for ks in sel_keys
              if ev_all[tg][ks]["feasible"] and ev_all[tg][ks]["excess_over_c14"] > 1e-12]
    all_bad = sum(1 for tg in tags for x in ev_all[tg].values() if x["feasible"] and x["excess_over_c14"] > 1e-12)
    all_n = sum(1 for tg in tags for x in ev_all[tg].values() if x["feasible"])
    # N3, N4, R2c
    mc = []
    for part in ("selected", "rejected"):
        p = run / f"mc_{part}.json"
        if p.exists():
            mc += json.loads(p.read_text())["rows"]
    tol = []
    r2 = all(x["nominal_vsp_diff_V"] <= 1e-6 and x["invalid_frac"] <= 0.01 for x in mc) and len(mc) > 0
    cells: Dict[tuple, dict] = {}
    for x in mc:
        sh, mo = x["share"][TOP], x["model"][TOP]
        ok = abs(mo - sh) <= max(0.015, 0.25 * sh)
        tol.append({"cell": x["cell"], "pvt": x["pvt"], "branch": x["branch"], "mc_c14": sh, "model_c14": mo,
                    "mc_c13": x["share"][13], "model_c13": x["model"][13], "mc_c15": x["share"][15],
                    "model_c15": x["model"][15], "pass": bool(ok), "roles": x["roles"]})
        c = cells.setdefault((x["cell"], x["pvt"]), {"roles": x["roles"], "branches": {}})
        c["branches"][x["branch"]] = (x["n_clipped"][TOP], x["n_valid"][TOP], mo)
    n4 = []
    for (cell, tg), c in sorted(cells.items()):
        if len(c["branches"]) < 2:
            continue
        b_ = max(c["branches"].items(), key=lambda kv: kv[1][0] / max(kv[1][1], 1))
        kc, nv, mo = b_[1]
        lo, hi = wilson(kc, nv)
        is_sel = any(r.startswith("selected") for r in c["roles"])
        is_rej = any(r.startswith("rejected") for r in c["roles"])
        consistent = (lo <= CLIP_MAX if is_sel else True) and (hi >= CLIP_MAX if is_rej else True)
        n4.append({"cell": cell, "pvt": tg, "roles": c["roles"], "branch": b_[0], "mc_c14": kc / max(nv, 1),
                   "wilson95": [lo, hi], "model_c14_max_branch": max(v[2] for v in c["branches"].values()),
                   "consistent": bool(consistent)})
    checks = {"R1c": r1["pass"], "R2c": bool(r2), "R3c": bool(r3)}
    dec = {"checks": checks, "R1c": r1, "R3c_diffs": diffs, "N1": n1, "selections": sel,
           "N2": {"selected_rows": len(sel_keys), "violations_selected": n2_bad,
                  "violations_all_rows": all_bad, "feasible_row_points": all_n},
           "N3": tol, "N4": n4}
    if checks["R1c"] and checks["R2c"]:
        dec["decision_minimality"] = ("MINIMALITY_CONFIRMED" if not fails else "MINIMALITY_FAILS_" + "_".join(fails)) \
            if checks["R3c"] or fails else "CHECKS_FAILED"
        dec["decision_top_level"] = "TOP_LEVEL_BINDS" if not n2_bad else "TOP_LEVEL_FAILS"
        nbad = sum(1 for x in tol if not x["pass"])
        dec["decision_clip_model"] = "CLIP_MODEL_HOLDS_AT_PVT" if nbad == 0 else f"CLIP_MODEL_FAILS_AT_PVT_{nbad}"
        inc = [x["cell"] + "@" + x["pvt"] for x in n4 if not x["consistent"]]
        dec["decision_clip_decisions"] = "CLIP_DECISIONS_CONSISTENT" if not inc else \
            "CLIP_DECISIONS_INCONSISTENT_" + "_".join(inc)
    else:
        dec["decision_minimality"] = dec["decision_top_level"] = dec["decision_clip_model"] = \
            dec["decision_clip_decisions"] = "CHECKS_FAILED"
    write_json(run / "decision.json", s4.clean(dec), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "run_info_decide.json", info)
    log(f"checks {checks}; {dec['decision_minimality']}; {dec['decision_top_level']}; {dec['decision_clip_model']}; "
        f"{dec['decision_clip_decisions']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("init")
    p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("eval")
    p.add_argument("--run", required=True)
    p.add_argument("--points", default="0:25")
    p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("mc")
    p.add_argument("--run", required=True)
    p.add_argument("--part", required=True, choices=("selected", "rejected"))
    p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "eval": phase_eval, "mc": phase_mc, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
