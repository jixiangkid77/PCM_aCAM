"""P0: re-exposure-aware co-design of the compensation node and the lower-bound branch.

Frozen plan: experiments/P0_config.json (written description: experiments/P0_protocol.md).

The first-order laws (src/pcm_acam/law_predict.py) are used as the cost model of a design search over the
compensation node, the divider geometry, the pull-down size and the PCM voltage D. For each one-year error
target the smallest design found this way (M) is compared with uniform upsizing of the divider and the
pull-down (B2) at no more search energy. The predict phase writes the design table, the decision on the
area criterion (GO1) and a Monte Carlo configuration for the selected designs; the Monte Carlo check (GO2)
is run with the frozen E2 procedure and evaluated with --phase decide.

    python experiments/P0_codesign_probe.py --phase predict
    python experiments/E2_law_validation.py --phase predict --config results/P0_<stamp>/P0mc_config.json
    python experiments/E2_law_validation.py --phase mc --config results/P0_<stamp>/P0mc_config.json \
        --predictions results/P0mc_predict_<stamp>/predictions.json
    python experiments/P0_codesign_probe.py --phase decide --run results/P0_<stamp> --mc results/P0mc_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pcm_acam.branch_post import bound, g_of_x  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.law_predict import divider_sensitivity, predict, pulldown_sensitivity  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

I_FLOOR = 1e-9
C_OX_FF_PER_UM2 = 8.3
T_SENSE_S = 331.1e-9
DW_UM, DL_UM = 0.26, 0.58
NODES = ("dac_remap", "supply")


def pd_size(k: float):
    return float(round(0.42 * np.sqrt(k), 4)), float(round(0.15 * np.sqrt(k), 4))


def footprint(w: float, l: float) -> float:
    return (l + DL_UM) * (w + DW_UM)


def write_csv(path: Path, rows: List[dict]) -> None:
    if rows:
        with open(path, "w", newline="", encoding="utf-8") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            wr.writeheader()
            wr.writerows(rows)


class Evaluator:
    """Caches the single-device sensitivity simulations and evaluates one design point."""

    def __init__(self, cfg: dict, log):
        self.cfg = cfg
        self.log = log
        m = cfg["models"]
        self.lib = ROOT / m["subset_dir"] / m["lib_pattern"].format(corner=m["corner"])
        self.temp = m["temp_c"]
        self.circ = cfg["circuit"]
        self.sweep = cfg["sweep"]
        d = cfg["drift"]
        self.a = float((d["t_s"] / d["t0_s"]) ** (-d["nu"]))
        self.theta = np.arange(16) / 15.0
        self.xg = np.arange(cfg["x_grid"][0], cfg["x_grid"][1] + 1e-12, cfg["x_grid"][2])
        self.pd_cache: Dict[float, dict] = {}
        self.div_cache: Dict[tuple, list] = {}
        self.n_sweeps = 0

    def pulldown(self, k: float) -> dict:
        if k not in self.pd_cache:
            w, l = pd_size(k)
            self.pd_cache[k] = pulldown_sensitivity(self.lib, self.circ["pulldown_device"], w, l, self.circ["vdd"],
                                                    100e-9 * w / l, self.sweep, temp=self.temp)
            self.n_sweeps += 9
        return self.pd_cache[k]

    def divider(self, w: float, l: float, k_pd: float):
        key = (w, l, k_pd)
        if key not in self.div_cache:
            vsw = self.pulldown(k_pd)["vsw_nom"]
            _, _, curves = divider_sensitivity(self.lib, self.circ["divider_device"], w, l, vsw, self.sweep,
                                               temp=self.temp, i_floor=I_FLOOR)
            self.div_cache[key] = curves
            self.n_sweeps += 11
        return self.div_cache[key]

    def evaluate(self, family: str, w: float, l: float, k_pd: float, d_v: float) -> List[dict]:
        pds = self.pulldown(k_pd)
        vsw, sig = pds["vsw_nom"], pds["sigma_delta"]
        curves = self.divider(w, l, k_pd)
        nom = curves[0]
        g_lo, g_hi, a = self.circ["g_lo_us"], self.circ["g_hi_us"], self.a
        v_sl = vsw + d_v
        b30 = float(bound(nom, np.array([30.0]), v_sl, vsw)[0])
        m0 = bound(nom, g_of_x(self.xg, g_lo, g_hi), v_sl, vsw)
        base_ok = bool(np.isfinite(b30) and b30 <= 1.75 and np.all(np.isfinite(m0[self.xg <= 1.0])))
        pr = predict(curves, self.theta, g_lo, g_hi, d_v, a, sig) if base_ok else None
        g_mean = float(np.mean(g_lo + self.theta * (g_hi - g_lo))) * 1e-6
        wp, lp = pd_size(k_pd)
        area = footprint(w, l) + footprint(wp, lp)
        gate = w * l + wp * lp
        e_dl = C_OX_FF_PER_UM2 * w * l * 1.0
        rows = []
        for node in NODES:
            if node == "dac_remap":
                i_s, v = a * g_mean * d_v, vsw + d_v
                v_pcm = d_v
                ok = base_ok
            else:
                i_s, v = g_mean * d_v, vsw + d_v / a
                v_pcm = d_v / a
                ok = bool(base_ok and v <= 1.75)
            e_s = i_s * v * T_SENSE_S * 1e15
            rows.append({"family": family, "w_div_um": w, "l_div_um": l, "pd_k": k_pd, "w_pd_um": wp, "l_pd_um": lp,
                         "d_v": d_v, "node": node, "feasible": ok,
                         "rms_lsb_1y": pr["rms_lsb"][f"pdk|{node}"] if ok else np.nan,
                         "area_um2": area, "gate_area_um2": gate, "energy_fJ": e_s + e_dl, "e_static_fJ": e_s,
                         "e_dl_fJ": e_dl, "c_x_pd_fF": C_OX_FF_PER_UM2 * wp * lp, "v_pcm_max_V": v_pcm,
                         "vsw_nom_V": vsw, "sigma_delta_mV": 1e3 * sig,
                         "bound_30uS_V": b30 if np.isfinite(b30) else np.nan})
        return rows


def smallest(rows: List[dict], r: float, e_cap: Optional[float] = None, exclude: tuple = ()) -> Optional[dict]:
    ok = [x for x in rows if x["feasible"] and x["rms_lsb_1y"] <= r and (e_cap is None or x["energy_fJ"] <= e_cap)
          and design_key(x) not in exclude]
    return min(ok, key=lambda x: (x["area_um2"], x["energy_fJ"])) if ok else None


def design_key(x: dict) -> tuple:
    return (x["w_div_um"], x["l_div_um"], x["pd_k"], x["d_v"], x["node"])


def phase_predict(cfg: dict, cfg_path: Path) -> int:
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    files = [cfg_path, Path(__file__), ROOT / "src/pcm_acam/law_predict.py", ROOT / "src/pcm_acam/spice_iv.py",
             ROOT / "src/pcm_acam/branch_post.py", ROOT / "experiments/E2_law_validation.py",
             ROOT / "experiments/E2_config.json"]
    info = {"experiment": "P0", "phase": "predict", "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "ngspice": ngspice_version(),
            "sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in files}}
    write_json(run / "run_info.json", info)
    write_json(run / "config_used.json", cfg)
    ev = Evaluator(cfg, log)
    t0 = time.time()
    sp, bl = cfg["co_design_space_M"], cfg["baselines"]
    table: List[dict] = []
    for w in sp["w_div_um"]:
        for l in sp["l_div_um"]:
            for k in sp["pulldown_area_factor"]:
                for d_v in sp["d_v"]:
                    table += ev.evaluate("M", w, l, k, d_v)
        log(f"M grid: W {w} um done ({time.time() - t0:.1f} s)")
    for k in bl["uniform_k"]:
        w, l = pd_size(k)
        for d_v in sp["d_v"]:
            fam = "B2" if abs(d_v - 0.2) < 1e-12 else "B2D"
            table += ev.evaluate(fam, w, l, k, d_v)
    log(f"uniform scaling done ({time.time() - t0:.1f} s, {ev.n_sweeps} device sweeps)")
    t_search = time.time() - t0
    write_csv(run / "design_table.csv", table)

    M = [x for x in table if x["family"] == "M"]
    B2 = [x for x in table if x["family"] == "B2"]
    B2D = B2 + [x for x in table if x["family"] == "B2D"]
    B1 = [x for x in B2 if x["pd_k"] == 1]
    B3 = [x for x in B2D if x["pd_k"] == 1]
    targets = cfg["targets_lsb"]
    res, chosen = [], []
    for r in targets:
        b2 = smallest(B2, r)
        e_cap = b2["energy_fJ"] if b2 else None
        m = smallest(M, r, e_cap)
        while m is not None and design_key(m) in chosen:
            m = smallest(M, r, e_cap, exclude=tuple(chosen))
        m_free = smallest(M, r)
        b2d = smallest(B2D, r)
        b3 = smallest(B3, r)
        if m is not None:
            chosen.append(design_key(m))
        if b2 is not None and m is not None:
            saving = 1.0 - m["area_um2"] / b2["area_um2"]
            win = bool(saving >= 0.30)
        else:
            saving = None
            win = bool(b2 is None and m is not None)
        res.append({"target_lsb": r, "B2": b2, "M": m, "M_without_energy_cap": m_free, "B2D_ablation": b2d,
                    "B3_ablation": b3, "saving_primary": saving,
                    "saving_gate_area": (1.0 - m["gate_area_um2"] / b2["gate_area_um2"]) if (b2 and m) else None,
                    "saving_overhead_1um2": (1.0 - (m["area_um2"] + 1) / (b2["area_um2"] + 1)) if (b2 and m) else None,
                    "saving_overhead_3um2": (1.0 - (m["area_um2"] + 3) / (b2["area_um2"] + 3)) if (b2 and m) else None,
                    "meets_30pct": win})
        log(f"r* {r}: B2 {fmt(b2)} | M {fmt(m)} | saving {saving if saving is None else f'{100 * saving:.1f} %'}")
    go1 = bool(all(x["meets_30pct"] for x in res))
    out = {"a_1y": ev.a, "search_time_s": t_search, "device_sweeps": ev.n_sweeps, "n_designs_M": len(M) // 2,
           "B1": B1, "targets": res, "GO1": go1}
    write_json(run / "decision_area.json", out, indent=1)
    log(f"GO1 (>= 30 % less area at all targets, no extra energy): {go1}")

    # Monte Carlo configuration for the selected designs (frozen E2 procedure)
    e2 = json.loads((ROOT / "experiments/E2_config.json").read_text())
    mc = cfg["monte_carlo"]
    conds, pulls = [], {}
    sel = [(f"P0M{i + 1}", x["M"]) for i, x in enumerate(res) if x["M"] is not None]
    b2_02 = next((x["B2"] for x in res if abs(x["target_lsb"] - 0.2) < 1e-12), None)
    if b2_02 is not None:
        sel.append(("P0B2", b2_02))
    for cid, x in sel:
        pname = f"pd_k{x['pd_k']:g}"
        pulls[pname] = {"device": cfg["circuit"]["pulldown_device"], "w_um": x["w_pd_um"], "l_um": x["l_pd_um"]}
        conds.append({"id": cid, "set": "codesign" if cid.startswith("P0M") else "baseline", "w_div_um": x["w_div_um"],
                      "l_div_um": x["l_div_um"], "d_v": x["d_v"], "pulldown": pname, "corner": cfg["models"]["corner"],
                      "temp_c": cfg["models"]["temp_c"], "chosen_node": x["node"]})
    e2["experiment"] = "P0mc"
    e2["run_prefix"] = mc["run_prefix"]
    e2["title"] = "P0 Monte Carlo check of the co-design points (frozen E2 procedure)"
    e2["circuit"]["pulldowns"] = pulls
    e2["conditions"] = conds
    e2["condition_note"] = "designs selected by the P0 predict phase (decision_area.json)"
    e2["mismatch"]["n_instances"] = mc["n_instances"]
    e2["mismatch"]["base_seed"] = mc["base_seed"]
    e2["mismatch"]["rng_stream"] = mc["rng_stream"]
    e2["smoke"]["conditions"] = [conds[0]["id"]] if conds else []
    write_json(run / "P0mc_config.json", e2, indent=1)
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    info["decision_area_sha256"] = sha256_file(run / "decision_area.json")
    info["P0mc_config_sha256"] = sha256_file(run / "P0mc_config.json")
    write_json(run / "run_info.json", info)
    log(f"Monte Carlo configuration written ({len(conds)} conditions); sha256 {info['P0mc_config_sha256']}")
    return 0


def fmt(x: Optional[dict]) -> str:
    if x is None:
        return "none"
    return (f"{x['node']} div {x['w_div_um']}/{x['l_div_um']} pd x{x['pd_k']:g} D {x['d_v']} -> {x['rms_lsb_1y']:.3f} LSB, "
            f"{x['area_um2']:.2f} um2, {x['energy_fJ']:.0f} fJ")


def phase_decide(cfg: dict, run: Path, mc_run: Path) -> int:
    log = make_logger(run / "decide.log")
    area = json.loads((run / "decision_area.json").read_text())
    mcc = json.loads((run / "P0mc_config.json").read_text())
    rows = list(csv.DictReader(open(mc_run / "compare.csv", encoding="utf-8")))
    checks = json.loads((mc_run / "checks.json").read_text())
    out = []
    for c in mcc["conditions"]:
        for node in NODES:
            r = next(x for x in rows if x["condition"] == c["id"] and x["time"] == "1y" and x["setting"] == "pdk"
                     and x["node"] == node)
            out.append({"condition": c["id"], "node": node, "chosen": node == c["chosen_node"],
                        "pred_rms_lsb": float(r["pred_rms_lsb"]), "sim_rms_lsb": float(r["sim_rms_lsb"]),
                        "rel_diff": float(r["rel_diff"]), "pass": r["pass"] == "True"})
    go2 = all(x["pass"] for x in out if x["chosen"] and x["condition"].startswith("P0M")) and checks.get("all_pass", False)
    dec = {"GO1": area["GO1"], "GO2": bool(go2), "GO": bool(area["GO1"] and go2), "mc_checks_all_pass": checks.get("all_pass"),
           "rows": out, "mc_run": str(mc_run.relative_to(ROOT)), "compare_sha256": sha256_file(mc_run / "compare.csv")}
    write_json(run / "decision.json", dec, indent=1)
    write_csv(run / "mc_compare_selected.csv", out)
    for x in out:
        log(f"{x['condition']} {x['node']}{' (chosen)' if x['chosen'] else ''}: predicted {x['pred_rms_lsb']:.3f}, "
            f"Monte Carlo {x['sim_rms_lsb']:.3f} LSB ({100 * x['rel_diff']:+.1f} %), {'pass' if x['pass'] else 'FAIL'}")
    log(f"GO1 {area['GO1']}, GO2 {go2} -> {'GO' if dec['GO'] else 'NO-GO'}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("predict", "decide"), required=True)
    ap.add_argument("--config", default=str(ROOT / "experiments" / "P0_config.json"))
    ap.add_argument("--run")
    ap.add_argument("--mc")
    args = ap.parse_args()
    cfg_path = Path(args.config).resolve()
    cfg = json.loads(cfg_path.read_text())
    if args.phase == "predict":
        return phase_predict(cfg, cfg_path)
    if not (args.run and args.mc):
        sys.exit("--run and --mc are required for the decide phase")
    rp = lambda p: Path(p) if Path(p).is_absolute() else ROOT / p  # noqa: E731
    return phase_decide(cfg, rp(args.run), rp(args.mc))


if __name__ == "__main__":
    sys.exit(main())
