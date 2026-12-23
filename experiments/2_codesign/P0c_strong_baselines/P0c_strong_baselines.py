"""P0c: the law-based co-design against the strongest baselines available without the re-exposure laws.

Frozen plan: experiments/P0c_config.json (written description: experiments/P0c_protocol.md).

    python experiments/P0c_strong_baselines.py --phase plan1
    python experiments/E2_law_validation.py --phase predict --config results/P0c_<stamp>/mc_stage1_config.json
    python experiments/E2_law_validation.py --phase mc --config results/P0c_<stamp>/mc_stage1_config.json \
        --predictions results/P0c1_predict_<stamp>/predictions.json
    python experiments/P0c_strong_baselines.py --phase plan2 --run results/P0c_<stamp> --mc1 results/P0c1_<stamp>
    (the same two E2 commands with mc_stage2_config.json)
    python experiments/P0c_strong_baselines.py --phase decide --run results/P0c_<stamp> --mc1 results/P0c1_<stamp> \
        --mc2 results/P0c2_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.law_predict import predict  # noqa: E402
from pcm_acam.spice_iv import MM_KEYS, ngspice_version  # noqa: E402
import P0_codesign_probe as p0  # noqa: E402

NODES = ("dac_remap", "supply")


def rp(p: str) -> Path:
    return Path(p) if Path(p).is_absolute() else ROOT / p


def load_table(cfg: dict) -> List[dict]:
    rows = list(csv.DictReader(open(ROOT / cfg["inputs"]["p0_run"] / "design_table.csv", encoding="utf-8")))
    out = []
    for r in rows:
        if r["family"] != "M":
            continue
        x = {k: (float(v) if k not in ("family", "node", "feasible") else v) for k, v in r.items()}
        x["feasible"] = r["feasible"] == "True"
        out.append(x)
    return out


def dkey(x: dict) -> str:
    """Condition id of a design (both nodes are simulated for every condition)."""
    return f"W{x['w_div_um']:g}_L{x['l_div_um']:g}_K{x['pd_k']:g}_D{x['d_v']:g}".replace(".", "p")


def caps(cfg: dict) -> Dict[float, float]:
    dec = json.loads((ROOT / cfg["inputs"]["p0_run"] / "decision_area.json").read_text())
    return {t["target_lsb"]: t["B2"]["energy_fJ"] for t in dec["targets"]}


def smallest(rows: List[dict], ok) -> Optional[dict]:
    c = [x for x in rows if x["feasible"] and ok(x)]
    return min(c, key=lambda x: (x["area_um2"], x["energy_fJ"])) if c else None


def b5_space(rows: List[dict]) -> List[dict]:
    rem = [x for x in rows if x["node"] == "dac_remap" and x["w_div_um"] == 0.42 and x["pd_k"] == 1]
    sup = [x for x in rows if x["node"] == "supply" and x["w_div_um"] == 0.42 and x["l_div_um"] == 0.15]
    return [x for x in rem + sup if x["feasible"]]


def mc_config(cfg: dict, designs: List[dict], prefix: str, title: str) -> dict:
    e2 = json.loads((ROOT / "experiments/E2_config.json").read_text())
    mc = cfg["monte_carlo"]
    conds, pulls, seen = [], {}, set()
    for x in designs:
        cid = dkey(x)
        if cid in seen:
            continue
        seen.add(cid)
        pname = f"pd_k{x['pd_k']:g}"
        pulls[pname] = {"device": "nfet_01v8_lvt", "w_um": x["w_pd_um"], "l_um": x["l_pd_um"]}
        conds.append({"id": cid, "set": "p0c", "w_div_um": x["w_div_um"], "l_div_um": x["l_div_um"], "d_v": x["d_v"],
                      "pulldown": pname, "corner": "tt", "temp_c": 27})
    e2.update({"experiment": prefix, "run_prefix": prefix, "title": title, "conditions": conds,
               "condition_note": "designs selected by experiments/P0c_strong_baselines.py"})
    e2["circuit"]["pulldowns"] = pulls
    e2["mismatch"].update({"n_instances": 300, "base_seed": mc["base_seed"], "rng_stream": mc["rng_stream"]})
    e2["smoke"]["conditions"] = [conds[0]["id"]] if conds else []
    return e2


def read_mc(mc_dirs: List[Path]) -> Dict[tuple, float]:
    sim = {}
    for d in mc_dirs:
        chk = json.loads((d / "checks.json").read_text())
        if not chk.get("all_pass"):
            raise SystemExit(f"Monte Carlo checks failed in {d}: {chk.get('failed')}")
        for r in csv.DictReader(open(d / "compare.csv", encoding="utf-8")):
            if r["time"] == "1y" and r["setting"] == "pdk":
                sim[(r["condition"], r["node"])] = float(r["sim_rms_lsb"])
    return sim


def hashes(cfg_path: Path, cfg: dict) -> Dict[str, str]:
    files = [cfg_path, Path(__file__), ROOT / "experiments/P0c_protocol.md", ROOT / "experiments/P0_codesign_probe.py",
             ROOT / "experiments/E2_law_validation.py", ROOT / "src/pcm_acam/law_predict.py"]
    files += [ROOT / cfg["inputs"]["p0_run"] / f for f in cfg["inputs"]["p0_files"]]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def phase_plan1(cfg: dict, cfg_path: Path) -> int:
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    write_json(run / "run_info.json", {"experiment": "P0c", "phase": "plan1", "start_jst": now_jst().isoformat(timespec="seconds"),
                                       "environment": environment_info(), "ngspice": ngspice_version(),
                                       "sha256": hashes(cfg_path, cfg)})
    rows, cap = load_table(cfg), caps(cfg)
    g = cfg_guard = 0.95
    mg = {r: smallest(rows, lambda x, r=r: x["rms_lsb_1y"] <= g * r and x["energy_fJ"] <= cap[r]) for r in cfg["targets_lsb"]}
    b5 = b5_space(rows)
    for r, x in mg.items():
        log(f"Mg r* {r}: {p0.fmt(x)}")
    log(f"B5 sub-spaces: {len({dkey(x) for x in b5})} conditions (both nodes simulated)")
    write_json(run / "plan1.json", {"guard": cfg_guard, "caps": cap, "Mg": {str(k): v for k, v in mg.items()},
                                    "B5_designs": b5}, indent=1)
    conf = mc_config(cfg, b5 + [x for x in mg.values() if x], "P0c1", "P0c stage 1: B5 sub-spaces and Mg designs")
    write_json(run / "mc_stage1_config.json", conf, indent=1)
    log(f"stage 1 configuration: {len(conf['conditions'])} conditions; sha256 {sha256_file(run / 'mc_stage1_config.json')}")
    return 0


def static_proxy(cfg: dict, rows: List[dict], log) -> Dict[str, float]:
    """Absorbed input-referred divider mismatch at programming (LSB) for every (W, L, pull-down, D)."""
    p0cfg = json.loads((ROOT / "experiments/P0_config.json").read_text())
    ev = p0.Evaluator(p0cfg, log)
    theta = np.arange(16) / 15.0
    g_lo, g_hi = p0cfg["circuit"]["g_lo_us"], p0cfg["circuit"]["g_hi_us"]
    w2 = ((g_lo + theta * (g_hi - g_lo)) / (g_hi - g_lo)) ** 2
    out = {}
    for x in rows:
        k = dkey(x)
        if k in out or not x["feasible"]:
            continue
        curves = ev.divider(x["w_div_um"], x["l_div_um"], x["pd_k"])
        sig = ev.pulldown(x["pd_k"])["sigma_delta"]
        pr = predict(curves, theta, g_lo, g_hi, x["d_v"], ev.a, sig)
        s = pr["s_at_I"]
        out[k] = float(15.0 * np.sqrt(np.mean(w2 * sum(np.array(s[p]) ** 2 for p in MM_KEYS))))
    return out


def phase_plan2(cfg: dict, cfg_path: Path, run: Path, mc1: Path) -> int:
    log = make_logger(run / "run.log")
    rows, cap = load_table(cfg), caps(cfg)
    plan1 = json.loads((run / "plan1.json").read_text())
    sim = read_mc([mc1])
    b1 = {"w_div_um": 0.42, "l_div_um": 0.15, "pd_k": 1.0, "d_v": 0.2}
    b1k = dkey(b1)
    stat = static_proxy(cfg, rows, log)
    b1_sig = next(x["sigma_delta_mV"] for x in rows if dkey(x) == b1k)
    k_r = sim[(b1k, "dac_remap")] / stat[b1k]
    k_s = sim[(b1k, "supply")] / (b1_sig / 0.2)
    for x in rows:
        if x["feasible"]:
            x["proxy_rms"] = k_r * stat[dkey(x)] if x["node"] == "dac_remap" else k_s * x["sigma_delta_mV"] / x["d_v"]
    g = plan1["guard"]
    b4 = {r: smallest(rows, lambda x, r=r: x["proxy_rms"] <= g * r and x["energy_fJ"] <= cap[r]) for r in cfg["targets_lsb"]}
    a_mg = {r: plan1["Mg"][str(r)]["area_um2"] for r in cfg["targets_lsb"]}
    cand = [x for x in rows if x["feasible"] and any(x["area_um2"] < a_mg[r] and x["rms_lsb_1y"] <= 1.25 * r
                                                     and x["energy_fJ"] <= cap[r] for r in cfg["targets_lsb"])]
    done = {c for (c, _) in sim}
    new = [x for x in list(b4.values()) + cand if x and dkey(x) not in done]
    for r, x in b4.items():
        log(f"B4 r* {r}: {p0.fmt(x)}, proxy {x['proxy_rms']:.3f}" if x else f"B4 r* {r}: none")
    log(f"calibration on B1: k_r {k_r:.4f} (MC {sim[(b1k, 'dac_remap')]:.3f} LSB / static {stat[b1k]:.3f} LSB), "
        f"k_s {k_s:.5f} (MC {sim[(b1k, 'supply')]:.3f} LSB / sigma_delta/D {b1_sig / 0.2:.1f} mV/V)")
    log(f"O candidates: {len(cand)} designs; stage 2: {len({dkey(x) for x in new})} new conditions")
    write_json(run / "plan2.json", {"k_r": k_r, "k_s": k_s, "static_lsb": stat, "B4": {str(k): v for k, v in b4.items()},
                                    "O_candidates": [dkey(x) + "|" + x["node"] for x in cand]}, indent=1)
    conf = mc_config(cfg, new, "P0c2", "P0c stage 2: B4 picks and O candidates")
    write_json(run / "mc_stage2_config.json", conf, indent=1)
    log(f"stage 2 configuration: {len(conf['conditions'])} conditions; sha256 {sha256_file(run / 'mc_stage2_config.json')}")
    return 0


def phase_decide(cfg: dict, run: Path, mc1: Path, mc2: Optional[Path]) -> int:
    log = make_logger(run / "run.log")
    rows, cap = load_table(cfg), caps(cfg)
    plan1 = json.loads((run / "plan1.json").read_text())
    plan2 = json.loads((run / "plan2.json").read_text())
    sim = read_mc([mc1] + ([mc2] if mc2 else []))
    for x in rows:
        x["mc_rms"] = sim.get((dkey(x), x["node"]))
    by = {(dkey(x), x["node"]): x for x in rows}
    res, k = [], {"K1": True, "K2": True, "K3": True, "K4": True}
    k3_any_worse = False
    b5_ids = {(dkey(x), x["node"]) for x in (by[(dkey(y), y["node"])] for y in plan1["B5_designs"])}
    for r in cfg["targets_lsb"]:
        mg = by[(dkey(plan1["Mg"][str(r)]), plan1["Mg"][str(r)]["node"])]
        b4 = plan2["B4"][str(r)]
        b4 = by[(dkey(b4), b4["node"])] if b4 else None
        sim_ok = lambda x: x["mc_rms"] is not None and x["mc_rms"] <= r and x["energy_fJ"] <= cap[r]  # noqa: E731
        o = min([x for x in rows if sim_ok(x)], key=lambda x: x["area_um2"], default=None)
        b5 = min([by[i] for i in b5_ids if sim_ok(by[i])], key=lambda x: x["area_um2"], default=None)
        k1 = bool(mg["mc_rms"] is not None and mg["mc_rms"] <= r)
        k2 = bool(o is not None and mg["area_um2"] <= 1.10 * o["area_um2"])
        b4_miss = bool(b4 is not None and b4["mc_rms"] is not None and b4["mc_rms"] > 1.10 * r)
        b4_big = bool(b4 is not None and b4["area_um2"] >= 1.20 * mg["area_um2"])
        b4_better = bool(b4 is not None and b4["mc_rms"] is not None and b4["mc_rms"] <= r
                         and b4["area_um2"] <= 0.90 * mg["area_um2"])
        k3_any_worse |= (b4_miss or b4_big)
        k4 = bool(b5 is None or mg["area_um2"] <= b5["area_um2"])
        k["K1"] &= k1
        k["K2"] &= k2
        k["K3"] &= not b4_better
        k["K4"] &= k4
        pick = lambda x: None if x is None else {kk: x[kk] for kk in ("w_div_um", "l_div_um", "pd_k", "d_v", "node", "rms_lsb_1y", "mc_rms", "area_um2", "energy_fJ")}  # noqa: E731
        res.append({"target_lsb": r, "Mg": pick(mg), "B4": pick(b4), "B5": pick(b5), "O": pick(o),
                    "K1_Mg_meets": k1, "K2_regret_ok": k2, "B4_misses": b4_miss, "B4_bigger": b4_big, "B4_better": b4_better,
                    "K4_not_worse_than_B5": k4,
                    "saving_vs_B5": None if b5 is None else 1 - mg["area_um2"] / b5["area_um2"],
                    "saving_vs_B4": None if b4 is None else 1 - mg["area_um2"] / b4["area_um2"]})
        log(f"r* {r}: Mg {p0.fmt(mg)} MC {mg['mc_rms']}; B4 {p0.fmt(b4)} MC {b4 and b4['mc_rms']}; "
            f"B5 {p0.fmt(b5)} MC {b5 and b5['mc_rms']}; O {p0.fmt(o)} MC {o and o['mc_rms']}")
    k["K3"] = bool(k["K3"] and k3_any_worse)
    n_b5 = len({i[0] for i in b5_ids})
    verdict = "STRONG" if all(k.values()) else ("PARTIAL" if k["K1"] and k["K2"] else "WEAK")
    out = {"criteria": k, "verdict": verdict, "targets": res, "mc_conditions_B5": n_b5, "mc_conditions_Mg": 3,
           "k_r": plan2["k_r"], "k_s": plan2["k_s"]}
    write_json(run / "decision.json", out, indent=1)
    allrows = [{"condition": dkey(x), "node": x["node"], "area_um2": x["area_um2"], "energy_fJ": x["energy_fJ"],
                "pred_rms": x["rms_lsb_1y"], "proxy_rms": x.get("proxy_rms"), "mc_rms": x["mc_rms"]}
               for x in rows if x["mc_rms"] is not None]
    p0.write_csv(run / "simulated_designs.csv", allrows)
    log(f"criteria {k} -> {verdict}; B5 needed {n_b5} Monte Carlo conditions")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("plan1", "plan2", "decide"), required=True)
    ap.add_argument("--config", default=str(ROOT / "experiments" / "P0c_config.json"))
    ap.add_argument("--run")
    ap.add_argument("--mc1")
    ap.add_argument("--mc2")
    a = ap.parse_args()
    cfg_path = Path(a.config).resolve()
    cfg = json.loads(cfg_path.read_text())
    if a.phase == "plan1":
        return phase_plan1(cfg, cfg_path)
    if a.phase == "plan2":
        return phase_plan2(cfg, cfg_path, rp(a.run), rp(a.mc1))
    return phase_decide(cfg, rp(a.run), rp(a.mc1), rp(a.mc2) if a.mc2 else None)


if __name__ == "__main__":
    sys.exit(main())
