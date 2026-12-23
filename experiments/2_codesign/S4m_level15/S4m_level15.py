"""S4m: sizing for the highest threshold level that carries information (level 14).

Phases:
    python experiments/S4m_level15.py init
    python experiments/S4m_level15.py tt --run results/S4m_<stamp>
    python experiments/S4m_level15.py pvt --run results/S4m_<stamp> --variant linear|nonlinear
    python experiments/S4m_level15.py decide --run results/S4m_<stamp>

With theta_j = j / 15 and inputs clipped to [0, 1], a level-15 upper bound (x <= 1) is a wildcard and a level-15
lower bound (x > 1) never matches. With level 15 not programmed (W14), the design error is the rms over levels 0-14
(e14) and programmability is the clipping probability at level 14 (c14). tt: all rows of the S4j tt space at the E4
window, with e_cell / c15 (as before) and e14 / c14, linear and nonlinear (V0_ref 1 V, beta 0). pvt: the S4j main
worst-case rules over the 25 points with (e14, c14), rows evaluated lazily in order of area (S4l procedure).
decide: M1-M3 and the reported tt sensitivity.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4l_window as L  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

j, h, s4 = L.j, L.h, L.s4
CLIP_MAX = L.CLIP_MAX
CFG_PATH = ROOT / "experiments" / "S4m_config.json"
NL = L.NL
S0 = 0.0
TOP = 14  # highest programmed level under W14


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), ROOT / "experiments" / "S4m_protocol.md"]
    files += [ROOT / v for k, v in cfg["reuse"].items() if k != "note" and (ROOT / v).is_file()]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "pcm_iv",
                                                       "sky130_models", "pcm_model", "io_utils")]
    for f in ("S4_cell_system.py", "S4b_cell_system.py", "S4c_cell_system.py", "S4e_cell_system.py",
              "P0_codesign_probe.py", "S4j_config.json", "S4_config.json"):
        files.append(ROOT / "experiments" / f)
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in dict.fromkeys(files)}


def rms(x: np.ndarray) -> float:
    return math.sqrt(float(np.mean(np.asarray(x, float) ** 2)))


class Evaluator(L.Evaluator):
    """S4l evaluator at shift 0 with per-level errors and per-level clipping kept (levels 0-15)."""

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
        cl = np.asarray(m.clip_levels("L6T", geo, inv, k, d), float)
        pc, _ = m.clip_upper_offset(geo, geo, inv, k, d)
        pc = np.asarray(pc, float)
        assert cl.size == 16 and pc.size == 16
        c15 = max(float(cl[-1]), float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
        c14 = max(float(cl[TOP]), float(pc[TOP])) if np.isfinite(pc[TOP]) else math.inf
        lo_p, up_p = h.per_level(m, node, d, k, inv, geo)
        e16 = max(rms(lo_p), rms(up_p))
        e14 = max(rms(lo_p[:TOP + 1]), rms(up_p[:TOP + 1]))
        r = {"family": fam, "node": node, "d_v": d, "k": k, "inv": inv, "w": w, "l": l, "area_um2": ev["area_um2"],
             "energy_fJ": ev["energy_fJ"], "e_cell": ev["e_cell"], "e16_check": e16, "e14": e14,
             "p_clip_top_c": c15, "c14": c14, "v_sp_UINV": m.ys(inv, k)["vy_star_nom"]}
        if node == "supply":
            nl = self.nls[(tg, s)]
            lo_n = np.sqrt(np.maximum(lo_p ** 2 + nl.lower(geo, k, d)[NL], 0.0))
            up_n = np.sqrt(np.maximum(up_p ** 2 + nl.upper(geo, inv, k, d)[NL], 0.0))
            r["e_cell_nl"] = max(rms(lo_n), rms(up_n))
            r["e14_nl"] = max(rms(lo_n[:TOP + 1]), rms(up_n[:TOP + 1]))
        else:
            r["e_cell_nl"] = ev["e_cell"]
            r["e14_nl"] = e14
        self.rows[ck] = r
        return r


NUMS = ("d_v", "k", "w", "l", "area_um2", "energy_fJ", "e_cell", "e16_check", "e14", "p_clip_top_c", "c14",
        "v_sp_UINV", "e_cell_nl", "e14_nl")


def read_tt(run: Path) -> list:
    out = []
    for x in csv.DictReader(open(run / "space_tt.csv", encoding="utf-8")):
        for q in NUMS:
            x[q] = float(x[q])
        out.append(x)
    return out


def key_of(x) -> tuple:
    return (x["family"], x["node"], float(x["d_v"]), float(x["k"]), x["inv"], float(x["w"]), float(x["l"]))


# --------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    write_json(run / "run_info_init.json", {"experiment": "S4m", "phase": "init",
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
    log = make_logger(run / "tt.log")
    info = {"experiment": "S4m", "phase": "tt", "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
    ev = Evaluator(jcfg, cfg4, e3b, p0cfg, log, h.occupancy(gcfg))
    keys = L.space_keys(ROOT / cfg["reuse"]["s4j_run"])
    t0 = time.time()
    out = []
    for i, key in enumerate(keys):
        r = ev.row(j.TT, S0, key)
        if r is not None:
            out.append(r)
        if (i + 1) % 1000 == 0:
            log(f"{i + 1} of {len(keys)} ({time.time() - t0:.0f} s)")
    s4.write_csv(run / "space_tt.csv", out)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "rows": len(out)})
    write_json(run / "run_info_tt.json", info)
    log(f"tt done: {len(out)} rows ({time.time() - t0:.0f} s)")
    return 0


def phase_pvt(args) -> int:
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / args.run
    variant = args.variant
    col = {"linear": "e14", "nonlinear": "e14_nl"}[variant]
    log = make_logger(run / f"pvt_{variant}.log")
    info = {"experiment": "S4m", "phase": f"pvt_{variant}", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg)}
    t0 = time.time()
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    tags = j.all_tags(jcfg)
    order = [t for t in L.HARD_FIRST if t in tags] + [t for t in tags if t not in L.HARD_FIRST]
    jrun = ROOT / cfg["reuse"]["s4j_run"]
    jsp = {tg: j.read_space(jrun / f"space_{tg}.csv") for tg in tags}
    ev = Evaluator(jcfg, cfg4, e3b, p0cfg, log, h.occupancy(gcfg))
    tt = {}
    for x in read_tt(run):
        tt[key_of(x)] = x
        ev.rows[(j.TT, S0, key_of(x))] = x
    r1b = {"compared": 0, "max_diff": 0.0}

    def check(tg, key, y):
        if y is None or tg == j.TT:
            return
        ref = jsp[tg].get(j.key_of({"family": key[0], "node": key[1], "d_v": key[2], "k": key[3], "inv": key[4],
                                    "w": key[5], "l": key[6]}))
        if ref is None:
            return
        r1b["compared"] += 1
        for q in ("area_um2", "energy_fJ", "e_cell", "p_clip_top_c"):
            a_, b_ = float(y[q]), float(ref[q])
            if not (math.isinf(a_) and math.isinf(b_)):
                r1b["max_diff"] = max(r1b["max_diff"], abs(a_ - b_))
        if key[1] == "supply":
            r1b["max_diff"] = max(r1b["max_diff"], abs(float(y["e_cell_nl"]) - float(ref["e_cell|v1_b+0"])))

    def ok_at(tg, key, lim):
        y = ev.row(tg, S0, key)
        check(tg, key, y)
        return y is not None and float(y[col]) <= lim * guard[key[1]] and float(y["c14"]) <= CLIP_MAX

    def e_wc(key):
        return max(ev.e2(tg, S0, key) for tg in tags)

    def select(fam, lim, cap):
        cand = sorted([k_ for k_, y in tt.items() if k_[0] == fam and float(y[col]) <= lim * guard[k_[1]]
                       and float(y["c14"]) <= CLIP_MAX], key=lambda q: tt[q]["area_um2"])
        i, n = 0, 0
        while i < len(cand):
            a0 = tt[cand[i]]["area_um2"]
            same = [q for q in cand[i:] if abs(tt[q]["area_um2"] - a0) <= 1e-12]
            good = []
            for key in same:
                n += 1
                if all(ok_at(tg, key, lim) for tg in order) and e_wc(key) <= cap:
                    good.append(key)
            if good:
                return min(good, key=e_wc), n
            i += len(same)
        return None, n

    def brief(key, lim_f, r):
        if key is None:
            return None
        ys = [ev.row(tg, S0, key) for tg in tags]
        e = [float(y[col]) for y in ys]
        c = [float(y["c14"]) for y in ys]
        return {"node": key[1], "d_v": key[2], "k": key[3], "inv": key[4], "div": [key[5], key[6]],
                "area_um2": tt[key]["area_um2"], "energy2_wc_fJ": e_wc(key),
                "e_max_over_limit": max(e) / (lim_f * guard[key[1]] * r), "worst_err": tags[int(np.argmax(e))],
                "clip_max": max(c), "worst_clip": tags[int(np.argmax(c))]}

    rows = []
    for r in cfg["targets_lsb"]:
        u, nu_ = select("U", 1.10 * r, math.inf)
        cap = e_wc(u) if u else math.inf
        m, nm_ = select("M", r, cap)
        bu, bm = brief(u, 1.10, r), brief(m, 1.0, r)
        ratio = bm["area_um2"] / bu["area_um2"] if (bu and bm) else None
        e_ok = bool(bu and bm and bm["energy2_wc_fJ"] <= bu["energy2_wc_fJ"])
        rows.append({"variant": variant, "target_lsb": r, "U": bu, "M": bm, "area_ratio": ratio, "energy_ok": e_ok,
                     "pass": bool(ratio is not None and ratio <= 0.80 and e_ok), "rows_tried": [nu_, nm_]})
        out = {"rows": rows, "R1m_b": {**r1b, "pass": bool(r1b["compared"] > 0 and r1b["max_diff"] <= 1e-12)}}
        write_json(run / f"pvt_{variant}.json", s4.clean(out), indent=1)
        log(f"{variant} {r:g}: ratio {ratio}; U {bu}; M {bm} ({time.time() - t0:.0f} s)")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "rows_evaluated": len(ev.rows)})
    write_json(run / f"run_info_pvt_{variant}.json", info)
    log(f"R1m (b) {r1b}")
    return 0


def phase_decide(args) -> int:
    cfg = load_cfg()
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    run = ROOT / args.run
    log = make_logger(run / "decide.log")
    info = {"experiment": "S4m", "phase": "decide", "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg)}
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    sp = read_tt(run)
    # R1m (a)
    lsp = {key_of(x): x for x in csv.DictReader(open(ROOT / cfg["reuse"]["s4l_run"] / "space_tt_s000.csv", encoding="utf-8"))}
    worst, unmatched, worst_e16 = 0.0, 0, 0.0
    for x in sp:
        y = lsp.get(key_of(x))
        if y is None:
            unmatched += 1
            continue
        for q in ("area_um2", "energy_fJ", "e_cell", "p_clip_top_c", "e_cell_nl"):
            a_, b_ = float(x[q]), float(y[q])
            if not (math.isinf(a_) and math.isinf(b_)):
                worst = max(worst, abs(a_ - b_))
        worst_e16 = max(worst_e16, abs(x["e16_check"] - x["e_cell"]))
    r1a = {"rows": len(sp), "s4l_rows": len(lsp), "unmatched": unmatched, "max_diff": worst, "e16_vs_e_cell": worst_e16,
           "pass": bool(unmatched == 0 and len(sp) == len(lsp) and worst <= 1e-12 and worst_e16 <= 1e-12)}
    m_tt = j.model_at(jcfg, cfg4, e3b, p0cfg, log, j.TT)

    def e2(x):
        if "_e2" not in x:
            m_tt._ys.setdefault((x["inv"], x["k"]), {"vy_star_nom": x["v_sp_UINV"]})
            x["_e2"] = x["energy_fJ"] + m_tt.inv_energy(x["inv"], x["k"], (x["w"], x["l"]), x["d_v"], x["node"])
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

    def brief(x, ecol, ccol, lim):
        if x is None:
            return None
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": [x["w"], x["l"]],
                "area_um2": x["area_um2"], "energy2_fJ": e2(x), "e": x[ecol], "e_over_limit": x[ecol] / (lim * guard[x["node"]]),
                "clip": x[ccol]}

    tt_rows = []
    for rule, ecol, ccol in (("c15", "e_cell", "p_clip_top_c"), ("W14", "e14", "c14")):
        for climit in (0.01, 0.05, 0.10):
            for r in cfg["targets_lsb"]:
                u = smallest([x for x in sp if x["family"] == "U"],
                             lambda x, r=r: x[ecol] <= 1.10 * guard[x["node"]] * r and x[ccol] <= climit)
                m = smallest([x for x in sp if x["family"] == "M"],
                             lambda x, r=r: x[ecol] <= guard[x["node"]] * r and x[ccol] <= climit, e2(u) if u else math.inf)
                ratio = m["area_um2"] / u["area_um2"] if (u and m) else None
                e_ok = bool(u and m and e2(m) <= e2(u))
                tt_rows.append({"rule": rule, "clip_limit": climit, "target_lsb": r,
                                "U": brief(u, ecol, ccol, 1.10 * r), "M": brief(m, ecol, ccol, r),
                                "area_ratio": ratio, "energy_ok": e_ok,
                                "pass": bool(ratio is not None and ratio <= 0.80 and e_ok)})
                log(f"tt {rule} clip<={climit:g} {r:g}: ratio {ratio}")
    write_json(run / "tt_selection.json", s4.clean(tt_rows), indent=1)
    l_sel = {x["target_lsb"]: x for x in json.loads((ROOT / cfg["reuse"]["s4l_run"] / "tt_selection.json").read_text())
             if x["scope"] == "shift_0"}
    r1c = []
    for x in tt_rows:
        if x["rule"] == "c15" and x["clip_limit"] == 0.05:
            ref = l_sel[x["target_lsb"]]
            ok = all((a_ is None and b_ is None) or (a_ is not None and b_ is not None and abs(a_["area_um2"] - b_["area_um2"]) <= 1e-9)
                     for a_, b_ in ((x["U"], ref["U"]), (x["M"], ref["M"])))
            r1c.append({"target": x["target_lsb"], "pass": bool(ok)})
    pv = {v: json.loads((run / f"pvt_{v}.json").read_text()) for v in ("linear", "nonlinear")}
    checks = {"R1m_a": r1a["pass"], "R1m_b_linear": pv["linear"]["R1m_b"]["pass"],
              "R1m_b_nonlinear": pv["nonlinear"]["R1m_b"]["pass"], "R1m_c": all(x["pass"] for x in r1c) and len(r1c) == 3}
    gate = all(checks.values())
    m1 = [x for x in tt_rows if x["rule"] == "W14" and x["clip_limit"] == 0.05 and x["target_lsb"] in (0.2, 0.3)]
    m2 = [x for x in pv["linear"]["rows"] if x["target_lsb"] in (0.2, 0.3)]
    m3 = [x for x in pv["nonlinear"]["rows"] if x["target_lsb"] in (0.2, 0.3)]

    def label(prefix, rows):
        p = [f"{x['target_lsb']:g}" for x in rows if x["pass"]]
        return prefix + ("_".join(p) if p else "NONE")

    occ = h.occupancy(gcfg)
    dec = {"checks": checks, "R1m_a": r1a, "R1m_c": r1c,
           "M1": [(x["target_lsb"], x["area_ratio"], x["energy_ok"]) for x in m1],
           "M2": [(x["target_lsb"], x["area_ratio"], x["energy_ok"]) for x in m2],
           "M3": [(x["target_lsb"], x["area_ratio"], x["energy_ok"]) for x in m3],
           "level15_occupancy": {b: float(np.asarray(occ[b])[-1]) for b in ("L6T", "UINV")}}
    if gate:
        dec["decision_tt"] = label("TT_ADVANTAGE_W14_", m1)
        dec["decision_pvt"] = label("PVT_ADVANTAGE_W14_", m2)
        dec["decision_pvt_nl"] = label("NL_ADVANTAGE_W14_", m3)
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
    for name in ("tt", "decide"):
        p = sub.add_parser(name)
        p.add_argument("--run", required=True)
    p = sub.add_parser("pvt")
    p.add_argument("--run", required=True)
    p.add_argument("--variant", required=True, choices=("linear", "nonlinear"))
    args = ap.parse_args()
    return {"init": phase_init, "tt": phase_tt, "pvt": phase_pvt, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
