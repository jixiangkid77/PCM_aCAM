"""P0b: robustness of the re-exposure-aware co-design.

Part A: lower-bound branch over 3 corners x 3 temperatures; worst-case co-design; Monte Carlo with the E2 procedure.
Part B: upper-bound branch with the inverter at tt; co-design and Monte Carlo reference optimum with the E3b procedure.
Frozen plan: experiments/P0b_config.json (written description: experiments/P0b_protocol.md).

    python experiments/P0b_codesign_robustness.py --phase plan
    python experiments/E2_law_validation.py --phase predict --config results/P0b_<stamp>/mcA_config.json
    python experiments/E2_law_validation.py --phase mc --config results/P0b_<stamp>/mcA_config.json \
        --predictions results/P0bA_predict_<stamp>/predictions.json
    python experiments/E3b_upper_branch.py --phase predict --config results/P0b_<stamp>/mcB_config.json
    python experiments/E3b_upper_branch.py --phase mc --config results/P0b_<stamp>/mcB_config.json \
        --predictions results/P0bB_predict_<stamp>/predictions.json
    python experiments/P0b_codesign_robustness.py --phase decide --run results/P0b_<stamp> \
        --mcA results/P0bA_<stamp> --mcB results/P0bB_<stamp>
"""

from __future__ import annotations

import argparse
import copy
import csv
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

from pcm_acam.branch_post import bound  # noqa: E402
from pcm_acam.inverter import vy_star_sensitivity  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.law_predict import divider_sensitivity  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402
import P0_codesign_probe as p0  # noqa: E402
from E3b_upper_branch import predict_upper  # noqa: E402

NODES = ("dac_remap", "supply")
N_MC = 1000
TOL_REL, TOL_ABS, MEETS = 0.10, 0.02, 1.05


def rp(p: str) -> Path:
    return Path(p) if Path(p).is_absolute() else ROOT / p


def caps() -> Dict[float, float]:
    d = json.loads((ROOT / "results/P0_20261125_0024/decision_area.json").read_text())
    return {t["target_lsb"]: t["B2"]["energy_fJ"] for t in d["targets"]}


def pvt_tag(corner: str, temp: int) -> str:
    return f"{corner}{'m' if temp < 0 else ''}{abs(temp)}"


def dkey(x: dict) -> tuple:
    return (x["w_div_um"], x["l_div_um"], x["pd_k"], x["d_v"], x["node"])


def cid_of(x: dict, tag: str) -> str:
    return f"W{x['w_div_um']:g}_L{x['l_div_um']:g}_K{x['pd_k']:g}_D{x['d_v']:g}_{tag}".replace(".", "p")


def ukey(x: dict) -> tuple:
    return (x["inverter"], x["w_div_um"], x["l_div_um"], x["d_v"], x["node"])


def ucid(x: dict) -> str:
    return f"{x['inverter']}_W{x['w_div_um']:g}_L{x['l_div_um']:g}_D{x['d_v']:g}".replace(".", "p")


# ------------------------------------------------------------------ part A tables
def table_A(cfg: dict, log) -> Dict[str, List[dict]]:
    base = json.loads((ROOT / "experiments/P0_config.json").read_text())
    sp = base["co_design_space_M"]
    out = {}
    for corner in cfg["part_A"]["pvt"]["corners"]:
        for temp in cfg["part_A"]["pvt"]["temps_c"]:
            c = copy.deepcopy(base)
            c["models"]["corner"], c["models"]["temp_c"] = corner, temp
            ev = p0.Evaluator(c, log)
            t0 = time.time()
            rows = []
            for w in sp["w_div_um"]:
                for l in sp["l_div_um"]:
                    for k in sp["pulldown_area_factor"]:
                        for d_v in sp["d_v"]:
                            rows += ev.evaluate("M", w, l, k, d_v)
            out[pvt_tag(corner, temp)] = rows
            log(f"part A {corner} {temp} C: {len(rows)} rows, {time.time() - t0:.1f} s")
    return out


def table_B(cfg: dict, log) -> List[dict]:
    e3 = json.loads((ROOT / "experiments/E3b_config.json").read_text())
    p0cfg = json.loads((ROOT / "experiments/P0_config.json").read_text())
    lib = ROOT / e3["models"]["subset_dir"] / e3["models"]["lib"]
    circ, sw = e3["circuit"], e3["sweep"]
    d = e3["drift"]
    a = float((d["times_s"]["1y"] / d["t0_s"]) ** (-d["nu"]))
    pd = circ["pulldown"]
    i_sw = 100e-9 * pd["w_um"] / pd["l_um"]
    theta = np.arange(16) / 15.0
    g_lo, g_hi = circ["g_lo_us"], circ["g_hi_us"]
    g_mean = float(np.mean(g_lo + theta * (g_hi - g_lo))) * 1e-6
    sp = p0cfg["co_design_space_M"]
    rows = []
    for inv_name, inv in circ["inverters"].items():
        ys = vy_star_sensitivity(lib, inv, pd, circ["vdd"], i_sw, sw)
        vy, sig = ys["vy_star_nom"], ys["sigma_delta"]
        a_inv = p0.footprint(inv["wn"], inv["ln"]) + p0.footprint(inv["wp"], inv["lp"]) + p0.footprint(pd["w_um"], pd["l_um"])
        for w in sp["w_div_um"]:
            for l in sp["l_div_um"]:
                _, _, curves = divider_sensitivity(lib, circ["divider_device"], w, l, vy, sw, i_floor=1e-9)
                nom = curves[0]
                for d_v in sp["d_v"]:
                    b30 = float(bound(nom, np.array([30.0]), vy + d_v, vy)[0])
                    base_ok = bool(np.isfinite(b30) and b30 <= 1.75)
                    pr = predict_upper(curves, theta, g_lo, g_hi, d_v, a, sig) if base_ok else None
                    e_dl = p0.C_OX_FF_PER_UM2 * w * l
                    for node in NODES:
                        if node == "dac_remap":
                            i_s, v, ok = a * g_mean * d_v, vy + d_v, base_ok
                        else:
                            i_s, v = g_mean * d_v, vy + d_v / a
                            ok = bool(base_ok and v <= 1.75)
                        rows.append({"inverter": inv_name, "w_div_um": w, "l_div_um": l, "d_v": d_v, "node": node,
                                     "feasible": ok, "rms_lsb_1y": pr[f"pdk|{node}"] if ok else np.nan,
                                     "area_um2": p0.footprint(w, l) + a_inv,
                                     "energy_fJ": i_s * v * p0.T_SENSE_S * 1e15 + e_dl,
                                     "vy_star_V": vy, "sigma_delta_y_mV": 1e3 * sig, "inverter_gain": ys["inverter_gain"],
                                     "bound_30uS_V": b30 if np.isfinite(b30) else np.nan})
        log(f"part B {inv_name}: V_Y* {vy:.4f} V, sigma_dY {1e3 * sig:.2f} mV")
    return rows


def pick(rows: List[dict], ok) -> Optional[dict]:
    c = [x for x in rows if ok(x)]
    return min(c, key=lambda x: (x["area_um2"], x.get("energy_fJ", x.get("energy_tt")))) if c else None


# ------------------------------------------------------------------ plan
def phase_plan(cfg: dict, cfg_path: Path) -> int:
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    files = [cfg_path, Path(__file__), ROOT / "experiments/P0b_protocol.md", ROOT / "experiments/P0_codesign_probe.py",
             ROOT / "experiments/E2_law_validation.py", ROOT / "experiments/E3b_upper_branch.py",
             ROOT / "src/pcm_acam/law_predict.py", ROOT / "src/pcm_acam/inverter.py",
             ROOT / "results/P0_20261125_0024/decision_area.json"]
    info = {"experiment": "P0b", "phase": "plan", "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(),
            "sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in files}}
    write_json(run / "run_info.json", info)
    cap, g = caps(), cfg["guard"]
    targets = cfg["targets_lsb"]

    # part A
    tabs = table_A(cfg, log)
    tags = list(tabs)
    merged: Dict[tuple, dict] = {}
    for tag, rows in tabs.items():
        for x in rows:
            m = merged.setdefault(dkey(x), {**{k: x[k] for k in ("w_div_um", "l_div_um", "pd_k", "d_v", "node",
                                                                   "w_pd_um", "l_pd_um", "area_um2")},
                                            "feasible_all": True, "pred": {}, "energy_tt": None})
            m["pred"][tag] = x["rms_lsb_1y"]
            m["feasible_all"] &= bool(x["feasible"])
            if tag == "tt27":
                m["energy_tt"] = x["energy_fJ"]
                m["feasible_tt"] = bool(x["feasible"])
    rowsA = []
    for m in merged.values():
        m["pred_max"] = max(m["pred"].values()) if m["feasible_all"] else np.nan
        m["worst_pvt"] = max(m["pred"], key=m["pred"].get) if m["feasible_all"] else None
        rowsA.append({**{k: m[k] for k in ("w_div_um", "l_div_um", "pd_k", "d_v", "node", "area_um2", "energy_tt",
                                           "feasible_all", "pred_max", "worst_pvt")},
                      **{f"pred_{t}": m["pred"][t] for t in tags}})
    p0.write_csv(run / "partA_table.csv", rowsA)
    selA = {}
    for r in targets:
        mtt = pick(list(merged.values()), lambda m, r=r: m.get("feasible_tt") and m["pred"]["tt27"] <= g[m["node"]] * r
                   and m["energy_tt"] <= cap[r])
        mwc = pick(list(merged.values()), lambda m, r=r: m["feasible_all"] and m["pred_max"] <= g[m["node"]] * r
                   and m["energy_tt"] <= cap[r])
        selA[r] = {"M_tt": mtt, "M_wc": mwc}
        log(f"A r* {r}: M_tt {fmtA(mtt)} | M_wc {fmtA(mwc)}")
    condsA, pulls = [], {}
    for r, s in selA.items():
        for role in ("M_wc", "M_tt"):
            m = s[role]
            if m is None:
                continue
            if role == "M_tt" and s["M_wc"] is not None and dkey(m) == dkey(s["M_wc"]):
                continue
            if role == "M_tt" and not m["feasible_all"]:
                log(f"A r* {r}: M_tt is not feasible at every PVT point; simulated where feasible at its worst point only")
            pts = tags if role == "M_wc" else [max((t for t in tags if np.isfinite(m["pred"][t])), key=lambda t: m["pred"][t])]
            for t in pts:
                corner, temp = t[:2], (-int(t[3:]) if "m" in t else int(t[2:]))
                pname = "pd_min" if m["pd_k"] == 1 else f"pd_k{m['pd_k']:g}"
                pulls[pname] = {"device": "nfet_01v8_lvt", "w_um": m["w_pd_um"], "l_um": m["l_pd_um"]}
                cid = cid_of(m, t)
                if cid not in {c["id"] for c in condsA}:
                    condsA.append({"id": cid, "set": "p0b", "w_div_um": m["w_div_um"], "l_div_um": m["l_div_um"],
                                   "d_v": m["d_v"], "pulldown": pname, "corner": corner, "temp_c": temp})
    e2 = json.loads((ROOT / "experiments/E2_config.json").read_text())
    e2.update({"experiment": "P0bA", "run_prefix": "P0bA", "title": "P0b part A: worst-case co-design over corners and temperature",
               "conditions": condsA, "condition_note": "designs selected by experiments/P0b_codesign_robustness.py"})
    e2["circuit"]["pulldowns"] = pulls
    e2["mismatch"].update({"n_instances": N_MC, "base_seed": 20261125, "rng_stream": 4})
    e2["smoke"]["conditions"] = [condsA[0]["id"]]
    write_json(run / "mcA_config.json", e2, indent=1)
    log(f"part A Monte Carlo: {len(condsA)} conditions; sha256 {sha256_file(run / 'mcA_config.json')}")

    # part B
    tb = table_B(cfg, log)
    p0.write_csv(run / "partB_table.csv", tb)
    selB, candB = {}, []
    for r in targets:
        mu = pick(tb, lambda x, r=r: x["feasible"] and x["rms_lsb_1y"] <= g[x["node"]] * r and x["energy_fJ"] <= cap[r])
        selB[r] = mu
        log(f"B r* {r}: M_up {fmtB(mu)}")
        if mu is not None:
            candB += [x for x in tb if x["feasible"] and x["area_um2"] < mu["area_um2"] and x["rms_lsb_1y"] <= 1.25 * r
                      and x["energy_fJ"] <= cap[r]]
    condsB, seen = [], set()
    for x in [m for m in selB.values() if m] + candB:
        cid = ucid(x)
        if cid in seen:
            continue
        seen.add(cid)
        condsB.append({"id": cid, "w_div_um": x["w_div_um"], "l_div_um": x["l_div_um"], "d_v": x["d_v"],
                       "inverter": x["inverter"]})
    e3 = json.loads((ROOT / "experiments/E3b_config.json").read_text())
    e3.update({"experiment": "P0bB", "run_prefix": "P0bB", "title": "P0b part B: upper-branch co-design and Monte Carlo reference optimum",
               "conditions": condsB, "condition_note": "designs selected by experiments/P0b_codesign_robustness.py"})
    e3["mismatch"].update({"n_instances": N_MC, "base_seed": 20261125, "rng_stream": 5})
    e3["smoke"]["conditions"] = [condsB[0]["id"]]
    write_json(run / "mcB_config.json", e3, indent=1)
    log(f"part B Monte Carlo: {len(condsB)} conditions ({len(candB)} candidate rows); sha256 {sha256_file(run / 'mcB_config.json')}")
    write_json(run / "selection.json", {"caps": cap, "guard": g, "A": {str(k): v for k, v in selA.items()},
                                        "B": {str(k): v for k, v in selB.items()}}, indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "run_info.json", info)
    return 0


def fmtA(m: Optional[dict]) -> str:
    if m is None:
        return "none"
    return (f"{m['node']} div {m['w_div_um']}/{m['l_div_um']} pd x{m['pd_k']:g} D {m['d_v']} -> tt {m['pred']['tt27']:.3f}, "
            f"max {m['pred_max']:.3f} ({m['worst_pvt']}), {m['area_um2']:.2f} um2, {m['energy_tt']:.0f} fJ")


def fmtB(x: Optional[dict]) -> str:
    if x is None:
        return "none"
    return (f"{x['node']} {x['inverter']} div {x['w_div_um']}/{x['l_div_um']} D {x['d_v']} -> {x['rms_lsb_1y']:.3f} LSB, "
            f"{x['area_um2']:.2f} um2, {x['energy_fJ']:.0f} fJ")


# ------------------------------------------------------------------ decide
def read_compare(mc: Path) -> Dict[tuple, dict]:
    chk = json.loads((mc / "checks.json").read_text())
    out = {}
    for r in csv.DictReader(open(mc / "compare.csv", encoding="utf-8")):
        if r["time"] == "1y" and r["setting"] == "pdk":
            out[(r["condition"], r["node"])] = {"pred": float(r["pred_rms_lsb"]), "mc": float(r["sim_rms_lsb"])}
    return out, chk


def ok_tol(p: float, s: float) -> bool:
    return abs(p - s) <= max(TOL_REL * s, TOL_ABS)


def phase_decide(cfg: dict, run: Path, mcA: Path, mcB: Path) -> int:
    log = make_logger(run / "run.log")
    sel = json.loads((run / "selection.json").read_text())
    cap = {float(k): v for k, v in sel["caps"].items()}
    cA, chkA = read_compare(mcA)
    cB, chkB = read_compare(mcB)
    tags = [pvt_tag(c, t) for c in cfg["part_A"]["pvt"]["corners"] for t in cfg["part_A"]["pvt"]["temps_c"]]
    resA, pairs, a2 = [], [], True
    for r in cfg["targets_lsb"]:
        s = sel["A"][str(r)]
        mwc, mtt = s["M_wc"], s["M_tt"]
        row = {"target_lsb": r, "M_wc": mwc and {k: mwc[k] for k in ("w_div_um", "l_div_um", "pd_k", "d_v", "node", "area_um2", "energy_tt", "pred_max", "worst_pvt")},
               "M_tt": mtt and {k: mtt[k] for k in ("w_div_um", "l_div_um", "pd_k", "d_v", "node", "area_um2", "energy_tt", "pred_max", "worst_pvt")},
               "per_pvt": []}
        if mwc is None:
            a2 = False
        else:
            for t in tags:
                cid = cid_of(mwc, t)
                for node in NODES:
                    v = cA.get((cid, node))
                    if v is None:
                        continue
                    pairs.append(ok_tol(v["pred"], v["mc"]))
                    if node == mwc["node"]:
                        meets = v["mc"] <= MEETS * r
                        a2 &= meets
                        row["per_pvt"].append({"pvt": t, "pred": v["pred"], "mc": v["mc"], "meets": bool(meets),
                                               "within_tol": ok_tol(v["pred"], v["mc"])})
                    else:
                        row["per_pvt"].append({"pvt": t, "other_node": node, "pred": v["pred"], "mc": v["mc"],
                                               "within_tol": ok_tol(v["pred"], v["mc"])})
        if mtt is not None and (mwc is None or tuple(mtt[k] for k in ("w_div_um", "l_div_um", "pd_k", "d_v", "node"))
                                != tuple(mwc[k] for k in ("w_div_um", "l_div_um", "pd_k", "d_v", "node"))):
            wt = max((t for t in tags if mtt["pred"][t] == mtt["pred"][t]), key=lambda t: mtt["pred"][t])
            v = cA.get((cid_of(mtt, wt), mtt["node"]))
            row["M_tt_worst"] = {"pvt": wt, "pred": mtt["pred"][wt], "mc": v and v["mc"],
                                 "misses_pred": bool(mtt["pred"][wt] > r), "misses_mc": bool(v and v["mc"] > MEETS * r)}
            row["area_ratio_wc_over_tt"] = mwc["area_um2"] / mtt["area_um2"] if mwc else None
        else:
            row["M_tt_worst"] = "same design as M_wc"
            row["area_ratio_wc_over_tt"] = 1.0
        resA.append(row)
        log(f"A r* {r}: {json.dumps(row, default=float)[:600]}")
    a1_rate = float(np.mean(pairs)) if pairs else 0.0
    a1 = a1_rate >= 0.9

    resB, b1, b2 = [], True, True
    tb = list(csv.DictReader(open(run / "partB_table.csv", encoding="utf-8")))
    for x in tb:
        for k in ("w_div_um", "l_div_um", "d_v", "rms_lsb_1y", "area_um2", "energy_fJ"):
            x[k] = float(x[k])
        v = cB.get((ucid(x), x["node"]))
        x["mc"] = v["mc"] if v else None
    for r in cfg["targets_lsb"]:
        mu = sel["B"][str(r)]
        if mu is None:
            b1 = b2 = False
            resB.append({"target_lsb": r, "M_up": None})
            continue
        v = cB.get((ucid(mu), mu["node"]))
        meets = bool(v and v["mc"] <= MEETS * r)
        tol = bool(v and ok_tol(v["pred"], v["mc"]))
        b1 &= meets and tol
        o = pick(tb, lambda x, r=r: x["mc"] is not None and x["mc"] <= MEETS * r and x["energy_fJ"] <= cap[r])
        reg = bool(o is not None and mu["area_um2"] <= 1.10 * o["area_um2"])
        b2 &= reg
        resB.append({"target_lsb": r, "M_up": {**{k: mu[k] for k in ("inverter", "w_div_um", "l_div_um", "d_v", "node", "rms_lsb_1y", "area_um2", "energy_fJ")}, "mc": v and v["mc"]},
                     "meets": meets, "within_tol": tol,
                     "O_up": o and {k: o[k] for k in ("inverter", "w_div_um", "l_div_um", "d_v", "node", "rms_lsb_1y", "area_um2", "energy_fJ", "mc")},
                     "regret_ok": reg})
        log(f"B r* {r}: M_up {fmtB(mu)} MC {v and v['mc']}; O_up {fmtB(o)} MC {o and o['mc']}")
    crit = {"A1": {"pass": bool(a1), "rate": a1_rate, "n": len(pairs)}, "A2": bool(a2), "B1": bool(b1), "B2": bool(b2),
            "mc_checks": {"A": chkA.get("all_pass"), "B": chkB.get("all_pass")}}
    verdict = "ROBUST" if (a1 and a2 and b1 and b2 and chkA.get("all_pass") and chkB.get("all_pass")) else "NOT ROBUST"
    write_json(run / "decision.json", {"criteria": crit, "verdict": verdict, "A": resA, "B": resB}, indent=1)
    log(f"criteria {crit} -> {verdict}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("plan", "decide"), required=True)
    ap.add_argument("--config", default=str(ROOT / "experiments" / "P0b_config.json"))
    ap.add_argument("--run")
    ap.add_argument("--mcA")
    ap.add_argument("--mcB")
    a = ap.parse_args()
    cfg_path = Path(a.config).resolve()
    cfg = json.loads(cfg_path.read_text())
    if a.phase == "plan":
        return phase_plan(cfg, cfg_path)
    return phase_decide(cfg, rp(a.run), rp(a.mcA), rp(a.mcB))


if __name__ == "__main__":
    sys.exit(main())
