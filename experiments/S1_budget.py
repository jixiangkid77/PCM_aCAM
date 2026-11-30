"""S1: the errors of the drift compensation itself as analytic terms of the cell error budget.

Phases:
    python experiments/S1_budget.py init
    python experiments/S1_budget.py laws --run results/S1_<stamp>
    python experiments/S1_budget.py tt --run results/S1_<stamp>
    python experiments/S1_budget.py pvt --run results/S1_<stamp>
    python experiments/S1_budget.py decide --run results/S1_<stamp>

laws: replica-estimate statistics from the AIHWKit model (E4 estimator), and the check of the four analytic terms
(gain, replica, data-line DAC, supply-line DAC) against the E5 run of record for the anchors P1 and P3 (R1s).
tt: S4 sign-off at tt with the compensation terms in the budget (reference setting and sensitivity settings).
pvt: the S4l worst-case procedure over the 25 PVT points at the E4 window with the terms in the budget.
decide: B0-B2.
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

import S4l_window as L  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.pcm_model import (PCMParams, apply_drift_and_read_noise, apply_programming_noise,  # noqa: E402
                                drift_coefficients)
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

j, h, s4 = L.j, L.h, L.s4
THETA, CLIP_MAX = h.THETA, h.CLIP_MAX
CFG_PATH = ROOT / "experiments" / "S1_config.json"
FS_V = 1.8
H_X = 1e-3
TYPES = ("L6T", "UINV")


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), ROOT / "experiments" / "S1_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k != "note" and (ROOT / v).is_file()]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "pcm_iv",
                                                       "sky130_models", "pcm_model", "io_utils", "acam")]
    for f in ("S4_cell_system.py", "S4b_cell_system.py", "S4c_cell_system.py", "S4e_cell_system.py",
              "P0_codesign_probe.py", "P0_config.json", "E3b_config.json", "E3b_upper_branch.py", "E4_forest_system.py"):
        files.append(ROOT / "experiments" / f)
    for p in ("results/S4l_20261129_1833/space_tt_s000.csv", "results/S4l_20261129_1833/tt_selection.json",
              "results/S4l_20261129_1833/pvt_selection.json", "results/E5_20261024_0210/e52_added.csv",
              "results/E5_20261024_0210/e52_ahat.csv", "results/E5_20261024_0210/e53_added.csv"):
        files.append(ROOT / p)
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


# ------------------------------------------------------------------------------------------------- terms
def level_g(g_lo: float, dg: float) -> np.ndarray:
    return g_lo + THETA * dg


def wrms(v: np.ndarray, w: Optional[np.ndarray]) -> float:
    v = np.asarray(v, float)
    if w is None:
        return float(np.sqrt(np.mean(v ** 2)))
    return float(np.sqrt(np.sum(w * v ** 2) / np.sum(w)))


def e_gain(g: float, g_lo: float, dg: float, w=None) -> float:
    return 15.0 * abs(1.0 / (1.0 + g) - 1.0) * wrms(level_g(g_lo, dg) / dg, w)


def e_replica(q: float, m2: np.ndarray, dg: float, w=None) -> float:
    """m2: per-level E[(G_l(t)/a_inf)^2] (uS^2)."""
    return 15.0 * q * wrms(np.sqrt(m2) / dg, w)


def input_map(nom, d: float, node: str, a1y: float, g_lo: float, dg: float):
    """Slope M'(theta_l) (V per unit x) and span M(1) - M(0) of the 1-y input map."""
    mf = a1y if node == "dac_remap" else 1.0

    def v(x):
        return nom.v_at(mf * (g_lo + np.asarray(x, float) * dg) * 1e-6 * d)

    slope = (v(THETA + H_X) - v(THETA - H_X)) / (2 * H_X)
    span = float(v(1.0) - v(0.0))
    return slope, span


def e_dl(slope: np.ndarray, span: float, grid: str, bits: int, w=None) -> float:
    step = (FS_V if grid == "full" else span) / (2 ** bits - 1)
    if not np.all(np.isfinite(slope)) or np.any(slope <= 0):
        return math.inf
    return 15.0 * step / math.sqrt(12.0) * wrms(1.0 / slope, w)


def e_sl(bits: int, d: float, a1y: float, g_lo: float, dg: float, w=None) -> float:
    gamma = (FS_V / (2 ** bits - 1)) * a1y / (2.0 * d)
    return 15.0 * gamma * wrms(level_g(g_lo, dg) / dg, w)


# ---------------------------------------------------------------------------------------------- replica MC
def replica_stats(cfg4: dict, mc: dict, log) -> dict:
    p = PCMParams.from_dict(cfg4["pcm_model"])
    t = float(cfg4["times_inference_s"][mc["time"]])
    g_c = 0.5 * (cfg4["circuit"]["g_lo_us"] + cfg4["circuit"]["g_hi_us"])
    rng = np.random.default_rng([mc["seed"], 1])

    def draw(n):
        gt = np.full(n, g_c)
        gp = apply_programming_noise(gt, rng.standard_normal(n), p)
        nu = drift_coefficients(gt, rng.standard_normal(n), p)
        return gp, apply_drift_and_read_noise(gp, nu, t, rng.standard_normal(n), p)

    s_now = s_prog = 0.0
    left = mc["a_inf_samples"]
    while left > 0:
        n = min(left, 1_000_000)
        gp, gn = draw(n)
        s_now += float(gn.sum())
        s_prog += float(gp.sum())
        left -= n
    a_inf = s_now / s_prog
    out = {"a_inf": a_inf, "g_replica_us": g_c, "per_N": []}
    for n_rep in mc["replica_counts"]:
        ah = []
        left = mc["arrays"]
        per = max(1, 2_000_000 // n_rep)
        while left > 0:
            k = min(left, per)
            gp, gn = draw(k * n_rep)
            ah.append(gn.reshape(k, n_rep).mean(axis=1) / gp.reshape(k, n_rep).mean(axis=1))
            left -= k
        ah = np.concatenate(ah)
        out["per_N"].append({"N": n_rep, "arrays": int(ah.size),
                             "q_rms_ainf_over_ahat_minus_1": float(np.sqrt(np.mean((a_inf / ah - 1) ** 2))),
                             "dev_rms_ahat_over_ainf_minus_1": float(np.sqrt(np.mean((ah / a_inf - 1) ** 2))),
                             "dev_mean": float(np.mean(ah / a_inf - 1))})
        log(f"replica N {n_rep}: {out['per_N'][-1]}")
    g_l = level_g(cfg4["circuit"]["g_lo_us"], cfg4["circuit"]["g_hi_us"] - cfg4["circuit"]["g_lo_us"])
    m2 = []
    for g in g_l:
        n = mc["level_samples"]
        gt = np.full(n, g)
        gp = apply_programming_noise(gt, rng.standard_normal(n), p)
        nu = drift_coefficients(gt, rng.standard_normal(n), p)
        gn = apply_drift_and_read_noise(gp, nu, t, rng.standard_normal(n), p) / a_inf
        gn = gn[gn > 0]
        m2.append(float(np.mean(gn ** 2)))
    out["m2_all_us2"] = m2
    out["m2_unif_us2"] = (g_l ** 2).tolist()
    return out


class Budget:
    """Compensation terms of one design row at one model (point)."""

    def __init__(self, rep: dict, a1y: float, g_lo: float, dg: float):
        self.q = {x["N"]: x["q_rms_ainf_over_ahat_minus_1"] for x in rep["per_N"]}
        self.m2 = np.asarray(rep["m2_all_us2"], float)
        self.a1y, self.g_lo, self.dg = a1y, g_lo, dg

    def terms(self, nom, node: str, d: float, setting: dict) -> dict:
        slope, span = input_map(nom, d, node, self.a1y, self.g_lo, self.dg)
        grid, bits = setting["dl"]
        r = e_replica(self.q[setting["replicas"]], self.m2, self.dg)
        dl = e_dl(slope, span, grid, bits)
        sl = e_sl(setting["sl_bits"], d, self.a1y, self.g_lo, self.dg) if node == "supply" else 0.0
        return {"rep": r, "dl": dl, "sl": sl, "add": math.sqrt(r ** 2 + dl ** 2 + sl ** 2), "span_V": span}


def ref_setting(cfg: dict) -> dict:
    rs = cfg["reference_setting"]
    return {"name": "reference", "replicas": rs["replicas"], "dl": rs["dl"], "sl_bits": rs["sl_bits"]}


ZERO = {"name": "zero"}


def budget_limit(lim: float, add: float) -> float:
    return math.sqrt(lim ** 2 - add ** 2) if add < lim else -math.inf


# --------------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    write_json(run / "run_info_init.json", {"experiment": "S1", "phase": "init",
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg)})
    write_json(run / "config_used.json", cfg)
    print(run.relative_to(ROOT))
    return 0


def tt_model(log):
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    return j.model_at(jcfg, cfg4, e3b, p0cfg, log, j.TT), cfg4, gcfg


def phase_laws(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    log = make_logger(run / "laws.log")
    info = {"experiment": "S1", "phase": "laws", "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
    m, cfg4, gcfg = tt_model(log)
    rep = replica_stats(cfg4, cfg["replica_mc"], log)
    write_json(run / "replica.json", rep, indent=1)
    occ = h.occupancy(gcfg)
    g_lo, dg, a1y = m.g_lo, m.dg, m.a["1y"]
    cells = {c["id"]: c for c in json.loads((ROOT / cfg["reuse"]["s4b_cells"]).read_text())["cells"] if c["id"] in ("P1", "P3")}
    e5 = ROOT / cfg["reuse"]["e5_run"]
    rows = []

    def add(term, design, typ, node, cond, param, pred, meas):
        ok = None
        if 0.01 <= meas <= 0.5:
            ok = bool(abs(pred / meas - 1) <= 0.15)
        rows.append({"term": term, "design": design, "type": typ, "node": node, "condition": cond, "param": param,
                     "pred_lsb": pred, "e5_lsb": meas, "ratio": pred / meas if meas > 0 else None, "compared": ok is not None,
                     "pass": ok})

    m2_all = np.asarray(rep["m2_all_us2"], float)
    q = {x["N"]: x["q_rms_ainf_over_ahat_minus_1"] for x in rep["per_N"]}
    for r in csv.DictReader(open(e5 / "e52_added.csv", encoding="utf-8")):
        if r["cell_set"] != "6T2M" or r["time"] != "1y" or r["node"] not in ("dac_remap", "supply"):
            continue
        w = occ[r["type"]]
        if r["variant"] == "c" and r["condition"] == "unif":
            add("gain", r["design"], r["type"], r["node"], "unif", float(r["param"]),
                e_gain(float(r["param"]), g_lo, dg, w), float(r["added_rms_lsb"]))
        if r["variant"] == "d" and r["condition"] == "all":
            n_rep = int(float(r["param"]))
            add("replica", r["design"], r["type"], r["node"], "all", n_rep, e_replica(q[n_rep], m2_all, dg, w),
                float(r["added_rms_lsb"]))
    dev_rows = []
    for r in csv.DictReader(open(e5 / "e52_ahat.csv", encoding="utf-8")):
        if r["time"] == "1y" and r["variant"] == "d":
            n_rep = int(float(r["param"]))
            mine = next(x["dev_rms_ahat_over_ainf_minus_1"] for x in rep["per_N"] if x["N"] == n_rep)
            meas = float(r["rms_rel_to_limit"])
            dev_rows.append({"N": n_rep, "pred": mine, "e5": meas, "ratio": mine / meas,
                             "pass": bool(abs(mine / meas - 1) <= 0.15)})
    slopes = {}
    for cid, c in cells.items():
        nom = m.lo_curves(c["lower"][0], c["lower"][1], c["k"])[0]
        for node in ("dac_remap", "supply"):
            slopes[(cid, node)] = input_map(nom, c["d_v"], node, a1y, g_lo, dg)
    for r in csv.DictReader(open(e5 / "e53_added.csv", encoding="utf-8")):
        if r["cell_set"] != "6T2M" or r["time"] != "1y" or r["condition"] != "unif":
            continue
        c = cells[r["design"]]
        w = occ[r["type"]]
        b = int(r["bits"])
        if r["quantity"] == "DL":
            sl_, sp_ = slopes[(r["design"], r["node"])]
            add(f"dl_{r['grid']}", r["design"], r["type"], r["node"], "unif", b, e_dl(sl_, sp_, r["grid"], b, w),
                float(r["added_rms_lsb"]))
        elif r["quantity"] == "SL":
            add(f"sl_{r['grid']}", r["design"], r["type"], r["node"], "unif", b,
                e_sl(b, c["d_v"], a1y, g_lo, dg, w), float(r["added_rms_lsb"]))
    s4.write_csv(run / "r1s_laws.csv", rows)
    by = {}
    for x in rows:
        if x["compared"]:
            t = x["term"].split("_")[0]
            by.setdefault(t, []).append(x)
    summ = {t: {"compared": len(v), "passed": sum(1 for x in v if x["pass"]),
                "ratio_min": min(x["ratio"] for x in v), "ratio_max": max(x["ratio"] for x in v)} for t, v in by.items()}
    summ["replica_dev"] = {"rows": dev_rows, "passed": sum(1 for x in dev_rows if x["pass"]), "compared": len(dev_rows)}
    ok_terms = {t: bool(s["passed"] == s["compared"] and s["compared"] > 0) for t, s in summ.items()}
    out = {"summary": summ, "pass_by_term": ok_terms, "pass": all(ok_terms.values()),
           "anchor_spans_V": {f"{k[0]}_{k[1]}": v[1] for k, v in slopes.items()}}
    write_json(run / "r1s.json", s4.clean(out), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "run_info_laws.json", info)
    log(f"R1s {out['pass']}: {json.dumps(s4.clean(summ))[:1500]}")
    return 0


def phase_tt(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    log = make_logger(run / "tt.log")
    info = {"experiment": "S1", "phase": "tt", "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
    t0 = time.time()
    m, cfg4, gcfg = tt_model(log)
    rep = json.loads((run / "replica.json").read_text())
    bud = Budget(rep, m.a["1y"], m.g_lo, m.dg)
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    sp = list(csv.DictReader(open(ROOT / cfg["reuse"]["s4l_run"] / "space_tt_s000.csv", encoding="utf-8")))
    for x in sp:
        for q in ("d_v", "k", "w", "l", "area_um2", "energy_fJ", "e_cell", "p_clip_top_c", "v_sp_UINV"):
            x[q] = float(x[q])
    cache = {}

    def terms(x, st):
        if st is ZERO:
            return {"rep": 0.0, "dl": 0.0, "sl": 0.0, "add": 0.0}
        ck = (j.key_of(x), st["name"])
        if ck not in cache:
            nom = m.lo_curves(x["w"], x["l"], x["k"])[0]
            cache[ck] = bud.terms(nom, x["node"], x["d_v"], st)
        return cache[ck]

    def e2(x):
        if "_e2" not in x:
            m._ys.setdefault((x["inv"], x["k"]), {"vy_star_nom": x["v_sp_UINV"]})
            x["_e2"] = x["energy_fJ"] + m.inv_energy(x["inv"], x["k"], (x["w"], x["l"]), x["d_v"], x["node"])
        return x["_e2"]

    def smallest(fam, lim, st, cap=math.inf):
        c = sorted([x for x in sp if x["family"] == fam and x["e_cell"] <= guard[x["node"]] * lim
                    and x["p_clip_top_c"] <= CLIP_MAX], key=lambda x: x["area_um2"])
        i = 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = [x for x in same if x["e_cell"] <= guard[x["node"]] * budget_limit(lim, terms(x, st)["add"])
                    and e2(x) <= cap]
            if good:
                return min(good, key=e2)
            i += len(same)
        return None

    def brief(x, st):
        if x is None:
            return None
        tm = terms(x, st)
        out = {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": [x["w"], x["l"]],
               "area_um2": x["area_um2"], "energy2_fJ": e2(x), "e_cell": x["e_cell"], "p_clip_top_c": x["p_clip_top_c"],
               **{f"e_{k_}": v for k_, v in tm.items()}, "e_tot": math.sqrt(x["e_cell"] ** 2 + tm["add"] ** 2)}
        nom = m.lo_curves(x["w"], x["l"], x["k"])[0]
        sl_, span = input_map(nom, x["d_v"], x["node"], m.a["1y"], m.g_lo, m.dg)
        out["dl_span_V"] = span
        out["dl_full_bits"] = {f"{r:g}": next((b for b in range(6, 17) if e_dl(sl_, span, "full", b) <= 0.25 * r), None)
                               for r in (0.1, 0.2, 0.3)}
        return out

    settings = [ZERO, ref_setting(cfg)] + cfg["sensitivity_tt"]
    rows = []
    for st in settings:
        for r in (0.1, 0.2, 0.3):
            u = smallest("U", 1.10 * r, st)
            mm = smallest("M", r, st, e2(u) if u else math.inf)
            ratio = mm["area_um2"] / u["area_um2"] if (u and mm) else None
            e_ok = bool(u and mm and e2(mm) <= e2(u))
            rows.append({"setting": st["name"], "target_lsb": r, "U": brief(u, st), "M": brief(mm, st), "area_ratio": ratio,
                         "energy_ok": e_ok, "pass": bool(ratio is not None and ratio <= 0.80 and e_ok)})
            log(f"tt {st['name']} {r:g}: ratio {ratio}; U {rows[-1]['U']}; M {rows[-1]['M']} ({time.time() - t0:.0f} s)")
    ref = json.loads((ROOT / cfg["reuse"]["s4l_run"] / "tt_selection.json").read_text())
    r2 = []
    for r in (0.1, 0.2, 0.3):
        a_ = next(x for x in rows if x["setting"] == "zero" and x["target_lsb"] == r)
        b_ = next(x for x in ref if x["scope"] == "shift_0" and abs(x["target_lsb"] - r) < 1e-9)
        ok = all((p is None and q_ is None) or (p is not None and q_ is not None and abs(p["area_um2"] - q_["area_um2"]) <= 1e-9)
                 for p, q_ in ((a_["U"], b_["U"]), (a_["M"], b_["M"])))
        r2.append({"target": r, "pass": bool(ok)})
    write_json(run / "tt_selection.json", s4.clean({"rows": rows, "R2s_tt": r2}), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1)})
    write_json(run / "run_info_tt.json", info)
    log(f"R2s tt {r2}")
    return 0


def phase_pvt(args) -> int:
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / "pvt.log")
    info = {"experiment": "S1", "phase": "pvt", "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
    t0 = time.time()
    rep = json.loads((run / "replica.json").read_text())
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = j.all_tags(jcfg)
    order = [t for t in L.HARD_FIRST if t in tags] + [t for t in tags if t not in L.HARD_FIRST]
    ev = L.Evaluator(jcfg, cfg4, e3b, p0cfg, log, h.occupancy(gcfg))
    s = 0.0
    tt = {}
    for r in csv.DictReader(open(ROOT / cfg["reuse"]["s4l_run"] / "space_tt_s000.csv", encoding="utf-8")):
        key = (r["family"], r["node"], float(r["d_v"]), float(r["k"]), r["inv"], float(r["w"]), float(r["l"]))
        tt[key] = {q: (float(r[q]) if q not in ("family", "node", "inv") else r[q]) for q in r}
        ev.rows[(j.TT, s, key)] = tt[key]
    tcache = {}

    def add_at(tg, key, st):
        if st is ZERO:
            return 0.0
        ck = (tg, key, st["name"])
        if ck not in tcache:
            mdl = ev.model(tg, s)
            bud = Budget(rep, mdl.a["1y"], mdl.g_lo, mdl.dg)
            nom = mdl.lo_curves(key[5], key[6], key[3])[0]
            tcache[ck] = bud.terms(nom, key[1], key[2], st)
        return tcache[ck]

    def add_v(tg, key, st):
        return 0.0 if st is ZERO else add_at(tg, key, st)["add"]

    def ok_at(tg, key, lim, st):
        y = ev.row(tg, s, key)
        return (y is not None and float(y["e_cell"]) <= guard[key[1]] * budget_limit(lim, add_v(tg, key, st))
                and float(y["p_clip_top_c"]) <= CLIP_MAX)

    def e_wc(key):
        return max(ev.e2(tg, s, key) for tg in tags)

    def select(fam, lim, st, cap):
        cand = sorted([k_ for k_, y in tt.items() if k_[0] == fam and y["p_clip_top_c"] <= CLIP_MAX
                       and y["e_cell"] <= guard[k_[1]] * lim], key=lambda q: tt[q]["area_um2"])
        i, n = 0, 0
        while i < len(cand):
            a0 = tt[cand[i]]["area_um2"]
            same = [q for q in cand[i:] if abs(tt[q]["area_um2"] - a0) <= 1e-12]
            good = []
            for key in same:
                if not ok_at(j.TT, key, lim, st):
                    continue
                n += 1
                if all(ok_at(tg, key, lim, st) for tg in order) and e_wc(key) <= cap:
                    good.append(key)
            if good:
                return min(good, key=e_wc), n
            i += len(same)
        return None, n

    def brief(key, lim, st):
        if key is None:
            return None
        ys = [ev.row(tg, s, key) for tg in tags]
        adds = [add_v(tg, key, st) for tg in tags]
        tot = [math.sqrt(float(y["e_cell"]) ** 2 + a_ ** 2) for y, a_ in zip(ys, adds)]
        rel = [float(y["e_cell"]) / (guard[key[1]] * budget_limit(lim, a_)) for y, a_ in zip(ys, adds)]
        c = [float(y["p_clip_top_c"]) for y in ys]
        out = {"node": key[1], "d_v": key[2], "k": key[3], "inv": key[4], "div": [key[5], key[6]],
               "area_um2": tt[key]["area_um2"], "energy2_wc_fJ": e_wc(key), "e_cell_over_budget_max": max(rel),
               "worst_err": tags[int(np.argmax(rel))], "e_tot_max": max(tot), "clip_max": max(c),
               "worst_clip": tags[int(np.argmax(c))]}
        if st is not ZERO:
            tm = add_at(j.TT, key, st)
            out.update({"tt_terms": tm, "add_max": max(adds)})
        return out

    rows = []
    for st in (ZERO, ref_setting(cfg)):
        for r in (0.2, 0.3):
            u, nu_ = select("U", 1.10 * r, st, math.inf)
            cap = e_wc(u) if u else math.inf
            mm, nm_ = select("M", r, st, cap)
            bu, bm = brief(u, 1.10 * r, st), brief(mm, r, st)
            ratio = bm["area_um2"] / bu["area_um2"] if (bu and bm) else None
            e_ok = bool(bu and bm and bm["energy2_wc_fJ"] <= bu["energy2_wc_fJ"])
            rows.append({"setting": st["name"], "target_lsb": r, "U": bu, "M": bm, "area_ratio": ratio, "energy_ok": e_ok,
                         "pass": bool(ratio is not None and ratio <= 0.80 and e_ok), "rows_tried": [nu_, nm_]})
            write_json(run / "pvt_selection.json", s4.clean({"rows": rows}), indent=1)
            log(f"pvt {st['name']} {r:g}: ratio {ratio}; U {bu}; M {bm} ({time.time() - t0:.0f} s)")
    ref = json.loads((ROOT / cfg["reuse"]["s4l_run"] / "pvt_selection.json").read_text())["rows"]
    r2 = []
    for r in (0.2, 0.3):
        a_ = next(x for x in rows if x["setting"] == "zero" and x["target_lsb"] == r)
        b_ = next(x for x in ref if x["variant"] == "linear" and x["scope"] == "shift_0" and abs(x["target_lsb"] - r) < 1e-9)
        ok = all(p is not None and q_ is not None and abs(p["area_um2"] - q_["area_um2"]) <= 1e-9
                 for p, q_ in ((a_["U"], b_["U"]), (a_["M"], b_["M"])))
        r2.append({"target": r, "pass": bool(ok)})
    write_json(run / "pvt_selection.json", s4.clean({"rows": rows, "R2s_pvt": r2}), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1)})
    write_json(run / "run_info_pvt.json", info)
    log(f"R2s pvt {r2}")
    return 0


def phase_decide(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    log = make_logger(run / "decide.log")
    info = {"experiment": "S1", "phase": "decide", "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
    r1 = json.loads((run / "r1s.json").read_text())
    tt = json.loads((run / "tt_selection.json").read_text())
    pv = json.loads((run / "pvt_selection.json").read_text())
    r2 = all(x["pass"] for x in tt["R2s_tt"]) and all(x["pass"] for x in pv["R2s_pvt"])
    b0 = "COMPENSATION_LAWS_HOLD" if r1["pass"] else \
        "COMPENSATION_LAWS_FAIL_" + "_".join(t for t, ok in r1["pass_by_term"].items() if not ok)
    dec = {"R1s": r1["pass_by_term"], "R2s": r2, "B0": b0}
    b1 = [x for x in tt["rows"] if x["setting"] == "reference" and x["target_lsb"] in (0.2, 0.3)]
    b2 = [x for x in pv["rows"] if x["setting"] == "reference" and x["target_lsb"] in (0.2, 0.3)]
    dec["B1_rows"] = [(x["target_lsb"], x["area_ratio"], x["energy_ok"]) for x in b1]
    dec["B2_rows"] = [(x["target_lsb"], x["area_ratio"], x["energy_ok"]) for x in b2]
    if r1["pass"] and r2:
        p1 = [x["target_lsb"] for x in b1 if x["pass"]]
        p2 = [x["target_lsb"] for x in b2 if x["pass"]]
        dec["B1"] = "BUDGET_TT_ADVANTAGE_" + ("_".join(f"{x:g}" for x in p1) if p1 else "NONE")
        dec["B2"] = "BUDGET_PVT_ADVANTAGE_" + ("_".join(f"{x:g}" for x in p2) if p2 else "NONE")
    else:
        dec["B1"] = dec["B2"] = "GATE_FAILED"
    write_json(run / "decision.json", s4.clean(dec), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "run_info_decide.json", info)
    log(f"decision: {dec}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    sub.add_parser("init")
    for name in ("laws", "tt", "pvt", "decide"):
        p = sub.add_parser(name)
        p.add_argument("--run", required=True)
    a = ap.parse_args()
    return {"init": phase_init, "laws": phase_laws, "tt": phase_tt, "pvt": phase_pvt, "decide": phase_decide}[a.phase](a)


if __name__ == "__main__":
    raise SystemExit(main())
