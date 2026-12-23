"""S4l: shifting the programmed conductance window down as a clipping remedy for both designs.

Phases:
    python experiments/S4l_window.py init
    python experiments/S4l_window.py tt --run results/S4l_<stamp> --shifts 0,0.5,1
    python experiments/S4l_window.py floor --run results/S4l_<stamp>
    python experiments/S4l_window.py pvt --run results/S4l_<stamp>
    python experiments/S4l_window.py decide --run results/S4l_<stamp>

tt: the tt, 27 C space (D <= 0.3 V, the S4j/S4h rows) with the window [g_lo - s, g_hi - s] (width 20 uS kept), with
the nonlinear supply-node error at V0_ref = 1 V, beta = 0. floor: the PCM-noise part of the bound error per shift
(AIHWKit model, ideal node, 1 y). pvt: worst-case selections over the 25 S4j points with the window as a design
parameter, rows evaluated lazily in order of area. decide: L1-L3.
"""

from __future__ import annotations

import argparse
import copy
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

import S4j_pvt_extended as j  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.pcm_model import (PCMParams, apply_drift_and_read_noise, apply_programming_noise,  # noqa: E402
                                drift_coefficients, prog_sigma)
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

h, s4 = j.h, j.s4
LSB, THETA, NODES2, CLIP_MAX = h.LSB, h.THETA, h.NODES2, h.CLIP_MAX
CFG_PATH = ROOT / "experiments" / "S4l_config.json"
NL = (1.0, 0.0)
G_FLOOR_US = 0.1
HARD_FIRST = ["ff85_v198", "sf85", "fs85", "sf27_v198", "ff85", "fs27_v198", "ssm40_v198", "fsm40", "ff85_v162",
              "sfm40", "tt85"]


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), ROOT / "experiments" / "S4l_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k != "note" and (ROOT / v).is_file()]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "pcm_iv",
                                                       "sky130_models", "pcm_model", "io_utils")]
    for f in ("S4_cell_system.py", "S4b_cell_system.py", "S4c_cell_system.py", "S4e_cell_system.py",
              "P0_codesign_probe.py"):
        files.append(ROOT / "experiments" / f)
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def tag_s(s: float) -> str:
    return f"s{round(100 * s):03d}"


class Evaluator:
    """Rows of the S4j space evaluated at one PVT point with a shifted window (cached per point and shift)."""

    def __init__(self, jcfg, cfg4, e3b, p0cfg, log, occ):
        self.args = (jcfg, cfg4, e3b, p0cfg, log)
        self.occ = occ
        self.models, self.nls, self.rows, self.energy = {}, {}, {}, {}

    def model(self, tg: str, s: float):
        """Models of one point share the window-independent transistor data (pull-down, V_Y*, divider curves)."""
        if (tg, s) not in self.models:
            if (tg, 0.0) not in self.models:
                self.models[(tg, 0.0)] = j.model_at(*self.args, tg)
                self.nls[(tg, 0.0)] = h.Nonlinear(self.models[(tg, 0.0)], [NL])
            if s != 0.0:
                m = copy.copy(self.models[(tg, 0.0)])
                m._lower, m._upper, m._einv, m._clip, m._clip_off, m._proxy = {}, {}, {}, {}, {}, {}
                m.g_lo -= s
                m.g_hi -= s
                # input-map grid below level 0: keep the conductance floor of the unshifted grid (0.1 uS at x = -0.12)
                m.xg = m.xg[m.g_lo + m.xg * m.dg >= G_FLOOR_US - 1e-9]
                self.models[(tg, s)] = m
                self.nls[(tg, s)] = h.Nonlinear(m, [NL])
        return self.models[(tg, s)]

    def row(self, tg: str, s: float, key: tuple):
        ck = (tg, s, key)
        if ck in self.rows:
            return self.rows[ck]
        fam, node, d, k, inv, w, l = key
        m = self.model(tg, s)
        geo = (w, l)
        ev = m.evaluate(node, d, k, inv, geo, geo)
        if ev is None:
            self.rows[ck] = None
            return None
        p_l = float(m.clip_levels("L6T", geo, inv, k, d)[-1])
        pc, _ = m.clip_upper_offset(geo, geo, inv, k, d)
        clip = max(p_l, float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
        r = {"family": fam, "node": node, "d_v": d, "k": k, "inv": inv, "w": w, "l": l, "area_um2": ev["area_um2"],
             "energy_fJ": ev["energy_fJ"], "e_cell": ev["e_cell"], "p_clip_top_c": clip,
             "v_sp_UINV": m.ys(inv, k)["vy_star_nom"]}
        if node == "supply":
            lo_p, up_p = h.per_level(m, node, d, k, inv, geo)
            nl = self.nls[(tg, s)]
            lo_n = np.sqrt(np.maximum(lo_p ** 2 + nl.lower(geo, k, d)[NL], 0.0))
            up_n = np.sqrt(np.maximum(up_p ** 2 + nl.upper(geo, inv, k, d)[NL], 0.0))
            r["e_cell_nl"] = h.errs(lo_n, up_n, self.occ)[0]
        else:
            r["e_cell_nl"] = ev["e_cell"]
        self.rows[ck] = r
        return r

    def e2(self, tg: str, s: float, key: tuple) -> float:
        ck = (tg, s, key)
        if ck not in self.energy:
            y = self.row(tg, s, key)
            m = self.model(tg, s)
            self.energy[ck] = y["energy_fJ"] + m.inv_energy(y["inv"], y["k"], (y["w"], y["l"]), y["d_v"], y["node"])
        return self.energy[ck]


def space_keys(jrun: Path) -> List[tuple]:
    rows = list(csv.DictReader(open(jrun / "space_tt27.csv", encoding="utf-8")))
    return [(r["family"], r["node"], float(r["d_v"]), float(r["k"]), r["inv"], float(r["w"]), float(r["l"])) for r in rows]


# --------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    write_json(run / "run_info_init.json", {"experiment": "S4l", "phase": "init",
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg)})
    write_json(run / "config_used.json", cfg)
    print(run.relative_to(ROOT))
    return 0


def phase_tt(args) -> int:
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / args.run
    shifts = [float(v) for v in args.shifts.split(",")]
    log = make_logger(run / f"tt_{'_'.join(tag_s(s) for s in shifts)}.log")
    ev = Evaluator(jcfg, cfg4, e3b, p0cfg, log, h.occupancy(gcfg))
    keys = space_keys(ROOT / cfg["reuse"]["s4j_run"])
    for s in shifts:
        info = {"experiment": "S4l", "phase": "tt", "shift_us": s, "start_jst": now_jst().isoformat(timespec="seconds"),
                "sha256": hashes(cfg)}
        t0 = time.time()
        out = []
        for i, key in enumerate(keys):
            r = ev.row(j.TT, s, key)
            if r is not None:
                out.append(r)
            if (i + 1) % 2000 == 0:
                log(f"shift {s:g}: {i + 1} of {len(keys)} ({time.time() - t0:.0f} s)")
        s4.write_csv(run / f"space_tt_{tag_s(s)}.csv", out)
        info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "rows": len(out),
                     "g_lo": ev.model(j.TT, s).g_lo, "g_hi": ev.model(j.TT, s).g_hi})
        write_json(run / f"run_info_tt_{tag_s(s)}.json", info)
        log(f"shift {s:g} done: {len(out)} rows ({time.time() - t0:.0f} s)")
    return 0


def pcm_floor(cfg4: dict, s: float, n: int, n_rep: int, seed: int) -> dict:
    p = PCMParams.from_dict(cfg4["pcm_model"])
    g_lo, g_hi = cfg4["circuit"]["g_lo_us"] - s, cfg4["circuit"]["g_hi_us"] - s
    dg = g_hi - g_lo
    t = float(cfg4["times_inference_s"]["1y"])
    rng = np.random.default_rng([seed, round(100 * s)])
    rep_t = np.full((n, n_rep), 0.5 * (g_lo + g_hi))
    rp = apply_programming_noise(rep_t, rng.standard_normal(rep_t.shape), p)
    rn = drift_coefficients(rep_t, rng.standard_normal(rep_t.shape), p)
    rg = apply_drift_and_read_noise(rp, rn, t, rng.standard_normal(rep_t.shape), p)
    a_hat = rg.mean(axis=1) / rp.mean(axis=1)
    per = []
    for th in THETA:
        gt = np.full(n, g_lo + th * dg)
        gp = apply_programming_noise(gt, rng.standard_normal(n), p)
        nu = drift_coefficients(gt, rng.standard_normal(n), p)
        g = apply_drift_and_read_noise(gp, nu, t, rng.standard_normal(n), p)
        e = 15.0 * ((g / a_hat - g_lo) / dg - th)
        per.append(float(np.sqrt(np.mean(e ** 2))))
    per = np.asarray(per)
    return {"shift_us": s, "g_lo": g_lo, "g_hi": g_hi, "per_level_lsb": per.tolist(),
            "rms_lsb": float(np.sqrt(np.mean(per ** 2)))}


def phase_floor(args) -> int:
    cfg = load_cfg()
    _, cfg4, e3b, p0cfg, gcfg = h.load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / "floor.log")
    p = PCMParams.from_dict(cfg4["pcm_model"])
    rng = np.random.default_rng(20261129)
    r2 = []
    for g in (2.5, 12.5, 22.5):
        z = rng.standard_normal(400000)
        sim = float(np.std(apply_programming_noise(np.full(z.size, g), z, p)))
        ref = float(prog_sigma(np.array([g]), p)[0])
        r2.append({"g_us": g, "sim": sim, "ref": ref, "pass": bool(abs(sim / ref - 1) <= 0.01)})
    out = {"R2l": {"rows": r2, "pass": all(x["pass"] for x in r2)},
           "floor": [pcm_floor(cfg4, s, 20000, 64, 20261129) for s in cfg["window_shift_us"]]}
    write_json(run / "pcm_floor.json", out, indent=1)
    log("R2l " + str(out["R2l"]["pass"]) + "; " + "; ".join(f"shift {x['shift_us']:g}: {x['rms_lsb']:.4f} LSB" for x in out["floor"]))
    return 0


def phase_pvt(args) -> int:
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / "pvt.log")
    info = {"experiment": "S4l", "phase": "pvt", "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
    t0 = time.time()
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = j.all_tags(jcfg)
    order = [t for t in HARD_FIRST if t in tags] + [t for t in tags if t not in HARD_FIRST]
    jrun = ROOT / cfg["reuse"]["s4j_run"]
    jsp = {tg: j.read_space(jrun / f"space_{tg}.csv") for tg in tags}
    ev = Evaluator(jcfg, cfg4, e3b, p0cfg, log, h.occupancy(gcfg))
    shifts = cfg["window_shift_us"]
    tt = {}
    for s in shifts:
        for r in csv.DictReader(open(run / f"space_tt_{tag_s(s)}.csv", encoding="utf-8")):
            key = (r["family"], r["node"], float(r["d_v"]), float(r["k"]), r["inv"], float(r["w"]), float(r["l"]))
            tt[(s, key)] = {q: (float(r[q]) if q not in ("family", "node", "inv") else r[q]) for q in r}
            ev.rows[(j.TT, s, key)] = tt[(s, key)]
    r1l_b = {"compared": 0, "max_diff": 0.0}

    def check0(tg, s, key, y):
        if s == 0.0 and y is not None:
            ref = jsp[tg].get(j.key_of({"family": key[0], "node": key[1], "d_v": key[2], "k": key[3], "inv": key[4],
                                        "w": key[5], "l": key[6]}))
            if ref is not None:
                r1l_b["compared"] += 1
                for q in ("area_um2", "energy_fJ", "e_cell", "p_clip_top_c"):
                    a_, b_ = float(y[q]), float(ref[q])
                    if not (math.isinf(a_) and math.isinf(b_)):
                        r1l_b["max_diff"] = max(r1l_b["max_diff"], abs(a_ - b_))
                if key[1] == "supply":
                    r1l_b["max_diff"] = max(r1l_b["max_diff"], abs(float(y["e_cell_nl"]) - float(ref["e_cell|v1_b+0"])))

    def ok_at(tg, s, key, lim, col):
        y = ev.row(tg, s, key)
        check0(tg, s, key, y)
        return y is not None and float(y[col]) <= lim * guard[key[1]] and float(y["p_clip_top_c"]) <= CLIP_MAX

    def e_wc(s, key):
        return max(ev.e2(tg, s, key) for tg in tags)

    def select(fam, lim, col, cap):
        cand = sorted([(s, key) for (s, key), y in tt.items() if key[0] == fam and float(y[col]) <= lim * guard[key[1]]
                       and float(y["p_clip_top_c"]) <= CLIP_MAX], key=lambda q: tt[q]["area_um2"])
        i, n = 0, 0
        while i < len(cand):
            a0 = tt[cand[i]]["area_um2"]
            same = [q for q in cand[i:] if abs(tt[q]["area_um2"] - a0) <= 1e-12]
            good = []
            for s, key in same:
                n += 1
                if all(ok_at(tg, s, key, lim, col) for tg in order) and e_wc(s, key) <= cap:
                    good.append((s, key))
            if good:
                return min(good, key=lambda q: e_wc(*q)), n
            i += len(same)
        return None, n

    def brief(q, col, lim_f, r):
        if q is None:
            return None
        s, key = q
        ys = [ev.row(tg, s, key) for tg in tags]
        e = [float(y[col]) for y in ys]
        c = [float(y["p_clip_top_c"]) for y in ys]
        return {"shift_us": s, "node": key[1], "d_v": key[2], "k": key[3], "inv": key[4], "div": [key[5], key[6]],
                "area_um2": tt[q]["area_um2"], "energy2_wc_fJ": e_wc(s, key),
                "e_max_over_limit": max(e) / (lim_f * guard[key[1]] * r), "worst_err": tags[int(np.argmax(e))],
                "clip_max": max(c), "worst_clip": tags[int(np.argmax(c))]}

    rows = []
    for variant, col in (("linear", "e_cell"), ("nonlinear", "e_cell_nl")):
        for r in cfg["targets_lsb"]:
            for scope in ("all_shifts", "shift_0"):
                if scope == "shift_0":
                    keep = {q: v for q, v in tt.items() if q[0] == 0.0}
                    saved = tt.copy()
                    tt.clear()
                    tt.update(keep)
                u, nu_ = select("U", 1.10 * r, col, math.inf)
                cap = e_wc(*u) if u else math.inf
                m, nm_ = select("M", r, col, cap)
                bu, bm = brief(u, col, 1.10, r), brief(m, col, 1.0, r)
                if scope == "shift_0":
                    tt.clear()
                    tt.update(saved)
                ratio = bm["area_um2"] / bu["area_um2"] if (bu and bm) else None
                e_ok = bool(bu and bm and bm["energy2_wc_fJ"] <= bu["energy2_wc_fJ"])
                rows.append({"variant": variant, "scope": scope, "target_lsb": r, "U": bu, "M": bm, "area_ratio": ratio,
                             "energy_ok": e_ok, "pass": bool(ratio is not None and ratio <= 0.80 and e_ok),
                             "rows_tried": [nu_, nm_]})
                log(f"{variant} {scope} {r:g}: ratio {ratio}; U {bu}; M {bm} ({time.time() - t0:.0f} s)")
    jdec = json.loads((jrun / "decision.json").read_text())
    r1l_c = []
    for r in cfg["targets_lsb"]:
        ref = next(q for q in jdec["J3"] if q["variant"] == "main" and q["target_lsb"] == r)
        mine = next(x for x in rows if x["variant"] == "linear" and x["scope"] == "shift_0" and x["target_lsb"] == r)
        ok = all((x is None and y is None) or (x is not None and y is not None and abs(x["area_um2"] - y["area_um2"]) <= 1e-9)
                 for x, y in ((mine["U"], ref["U"]), (mine["M"], ref["M"])))
        r1l_c.append({"target": r, "pass": bool(ok)})
    out = {"rows": rows, "R1l_b": {**r1l_b, "pass": bool(r1l_b["compared"] > 0 and r1l_b["max_diff"] <= 1e-12)},
           "R1l_c": {"rows": r1l_c, "pass": all(x["pass"] for x in r1l_c)}}
    write_json(run / "pvt_selection.json", s4.clean(out), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "rows_evaluated": len(ev.rows), "inverter_runs": sum(m.n_inv_runs for m in ev.models.values())})
    write_json(run / "run_info_pvt.json", info)
    log(f"R1l (b) {out['R1l_b']}; R1l (c) {out['R1l_c']['pass']}")
    return 0


def phase_decide(args) -> int:
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / "decide.log")
    info = {"experiment": "S4l", "phase": "decide", "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    shifts = cfg["window_shift_us"]
    sp = {s: list(csv.DictReader(open(run / f"space_tt_{tag_s(s)}.csv", encoding="utf-8"))) for s in shifts}
    for s in shifts:
        for x in sp[s]:
            for q in ("d_v", "k", "w", "l", "area_um2", "energy_fJ", "e_cell", "e_cell_nl", "p_clip_top_c", "v_sp_UINV"):
                x[q] = float(x[q])
            x["shift_us"] = s
    # R1l (a): shift 0 against the S4j tt27 space
    jtt = j.read_space(ROOT / cfg["reuse"]["s4j_run"] / "space_tt27.csv")
    worst, unmatched = 0.0, 0
    for x in sp[0.0]:
        y = jtt.get(j.key_of(x))
        if y is None:
            unmatched += 1
            continue
        for q in ("area_um2", "energy_fJ", "e_cell", "p_clip_top_c"):
            if not (math.isinf(x[q]) and math.isinf(y[q])):
                worst = max(worst, abs(x[q] - y[q]))
    r1a = {"rows": len(sp[0.0]), "s4j_rows": len(jtt), "unmatched": unmatched, "max_diff": worst,
           "pass": bool(unmatched == 0 and len(sp[0.0]) == len(jtt) and worst <= 1e-12)}
    m_tt = {s: j.model_at(jcfg, cfg4, e3b, p0cfg, log, j.TT) for s in shifts}
    for s in shifts:
        m_tt[s].g_lo -= s
        m_tt[s].g_hi -= s
        m_tt[s].xg = m_tt[s].xg[m_tt[s].g_lo + m_tt[s].xg * m_tt[s].dg >= G_FLOOR_US - 1e-9]

    def e2(x):
        if "_e2" not in x:
            m = m_tt[x["shift_us"]]
            m._ys.setdefault((x["inv"], x["k"]), {"vy_star_nom": x["v_sp_UINV"]})
            x["_e2"] = x["energy_fJ"] + m.inv_energy(x["inv"], x["k"], (x["w"], x["l"]), x["d_v"], x["node"])
        return x["_e2"]

    def smallest(rows, ok, cap=math.inf):
        c = sorted([x for x in rows if ok(x)], key=lambda x: x["area_um2"])
        i = 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = [x for x in same if e2(x) <= cap]
            if good:
                return min(good, key=e2)
            i += len(same)
        return None

    def brief(x):
        return None if x is None else {"shift_us": x["shift_us"], "node": x["node"], "d_v": x["d_v"], "k": x["k"],
                                       "inv": x["inv"], "div": [x["w"], x["l"]], "area_um2": x["area_um2"],
                                       "energy2_fJ": e2(x), "e_cell": x["e_cell"], "p_clip_top_c": x["p_clip_top_c"]}

    tt_rows = []
    for r in cfg["targets_lsb"]:
        for scope, ss in [("all_shifts", shifts)] + [(f"shift_{s:g}", [s]) for s in shifts]:
            rows = [x for s in ss for x in sp[s]]
            u = smallest([x for x in rows if x["family"] == "U"],
                         lambda x, r=r: x["e_cell"] <= 1.10 * guard[x["node"]] * r and x["p_clip_top_c"] <= CLIP_MAX)
            m = smallest([x for x in rows if x["family"] == "M"],
                         lambda x, r=r: x["e_cell"] <= guard[x["node"]] * r and x["p_clip_top_c"] <= CLIP_MAX,
                         e2(u) if u else math.inf)
            ratio = m["area_um2"] / u["area_um2"] if (u and m) else None
            e_ok = bool(u and m and e2(m) <= e2(u))
            tt_rows.append({"target_lsb": r, "scope": scope, "U": brief(u), "M": brief(m), "area_ratio": ratio,
                            "energy_ok": e_ok, "pass": bool(ratio is not None and ratio <= 0.80 and e_ok)})
            log(f"tt {scope} {r:g}: ratio {ratio}; U {brief(u)}; M {brief(m)}")
    write_json(run / "tt_selection.json", s4.clean(tt_rows), indent=1)
    pvt = json.loads((run / "pvt_selection.json").read_text())
    fl = json.loads((run / "pcm_floor.json").read_text())
    checks = {"R1l_a": r1a["pass"], "R1l_b": pvt["R1l_b"]["pass"], "R1l_c": pvt["R1l_c"]["pass"], "R2l": fl["R2l"]["pass"]}
    gate = all(checks.values())
    l1 = [x for x in tt_rows if x["scope"] == "all_shifts" and x["target_lsb"] in (0.2, 0.3)]
    l1_pass = [x["target_lsb"] for x in l1 if x["pass"]]
    l2 = [x for x in pvt["rows"] if x["variant"] == "linear" and x["scope"] == "all_shifts" and x["target_lsb"] in (0.2, 0.3)]
    l3 = [x for x in pvt["rows"] if x["variant"] == "nonlinear" and x["scope"] == "all_shifts" and x["target_lsb"] in (0.2, 0.3)]
    dec = {"checks": checks, "R1l_a": r1a, "L1": [(x["target_lsb"], x["area_ratio"], x["energy_ok"]) for x in l1],
           "L2": [(x["target_lsb"], x["area_ratio"], x["energy_ok"]) for x in l2],
           "L3": [(x["target_lsb"], x["area_ratio"], x["energy_ok"]) for x in l3],
           "pcm_floor_rms_lsb": {f"{x['shift_us']:g}": x["rms_lsb"] for x in fl["floor"]}}
    if gate:
        dec["decision_tt"] = ("TT_ADVANTAGE_WITH_WINDOW_" + "_".join(f"{x:g}" for x in l1_pass)) if l1_pass \
            else "TT_ADVANTAGE_WITH_WINDOW_NONE"
        dec["decision_pvt"] = "ADVANTAGE_SURVIVES_WINDOW_REMEDY" if l2 and all(x["pass"] for x in l2) \
            else "ADVANTAGE_FAILS_WITH_WINDOW_REMEDY"
        dec["decision_pvt_nl"] = "NL_ADVANTAGE_SURVIVES_WINDOW_REMEDY" if l3 and all(x["pass"] for x in l3) \
            else "NL_ADVANTAGE_FAILS_WITH_WINDOW_REMEDY"
    else:
        dec["decision_tt"] = dec["decision_pvt"] = dec["decision_pvt_nl"] = "CHECKS_FAILED"
    write_json(run / "decision.json", s4.clean(dec), indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "run_info_decide.json", info)
    log(f"decision: {dec['decision_tt']}, {dec['decision_pvt']}, {dec['decision_pvt_nl']}; checks {checks}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    sub.add_parser("init")
    p = sub.add_parser("tt")
    p.add_argument("--run", required=True)
    p.add_argument("--shifts", required=True)
    for name in ("floor", "pvt", "decide"):
        p = sub.add_parser(name)
        p.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "tt": phase_tt, "floor": phase_floor, "pvt": phase_pvt, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
