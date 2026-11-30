"""P0d: bias of the re-exposure laws against a 2000-instance Monte Carlo sample, and the resulting guard band.

Frozen plan: experiments/P0d_config.json (written description: experiments/P0d_protocol.md).

    python experiments/P0d_predictor_bias.py --phase plan
    python experiments/E2_law_validation.py --phase predict --config results/P0d_<stamp>/mc_config.json
    python experiments/E2_law_validation.py --phase mc --config results/P0d_<stamp>/mc_config.json \
        --predictions results/P0dmc_predict_<stamp>/predictions.json
    python experiments/P0d_predictor_bias.py --phase analyze --run results/P0d_<stamp> --mc results/P0dmc_<stamp> \
        --p0c results/P0c_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402
import P0_codesign_probe as p0  # noqa: E402
import P0c_strong_baselines as p0c  # noqa: E402

NODES = ("dac_remap", "supply")
N_BOOT = 2000


def rp(p: str) -> Path:
    return Path(p) if Path(p).is_absolute() else ROOT / p


def phase_plan(cfg: dict, cfg_path: Path) -> int:
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], False)
    log = make_logger(run / "run.log")
    files = [cfg_path, Path(__file__), ROOT / "experiments/P0d_protocol.md", ROOT / "experiments/E2_law_validation.py",
             ROOT / "src/pcm_acam/law_predict.py"]
    write_json(run / "run_info.json", {"experiment": "P0d", "phase": "plan", "start_jst": now_jst().isoformat(timespec="seconds"),
                                       "environment": environment_info(), "ngspice": ngspice_version(),
                                       "sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in files}})
    e2 = json.loads((ROOT / "experiments/E2_config.json").read_text())
    conds, pulls = [], {}
    for c in cfg["conditions"]:
        w, l = p0.pd_size(c["pd_k"])
        pulls[f"pd_k{c['pd_k']:g}"] = {"device": "nfet_01v8_lvt", "w_um": w, "l_um": l}
        conds.append({"id": c["id"], "set": "p0d", "w_div_um": c["w_div_um"], "l_div_um": c["l_div_um"], "d_v": c["d_v"],
                      "pulldown": f"pd_k{c['pd_k']:g}", "corner": "tt", "temp_c": 27})
    mc = cfg["monte_carlo"]
    e2.update({"experiment": "P0dmc", "run_prefix": "P0dmc", "title": cfg["title"], "conditions": conds,
               "condition_note": "designs listed in experiments/P0d_config.json"})
    e2["circuit"]["pulldowns"] = pulls
    e2["mismatch"].update({"n_instances": mc["n_instances"], "base_seed": mc["base_seed"], "rng_stream": mc["rng_stream"]})
    e2["smoke"]["conditions"] = ["D6"]
    write_json(run / "mc_config.json", e2, indent=1)
    log(f"configuration with {len(conds)} conditions, {mc['n_instances']} instances; sha256 {sha256_file(run / 'mc_config.json')}")
    return 0


def phase_analyze(cfg: dict, run: Path, mc: Path, p0c_run: Path) -> int:
    log = make_logger(run / "run.log")
    chk = json.loads((mc / "checks.json").read_text())
    if not chk.get("all_pass"):
        raise SystemExit(f"Monte Carlo checks failed: {chk.get('failed')}")
    pred = {(r["condition"], r["node"]): float(r["pred_rms_lsb"]) for r in csv.DictReader(open(mc / "compare.csv"))
            if r["time"] == "1y" and r["setting"] == "pdk"}
    err = {}
    for c in cfg["conditions"]:
        z = np.load(mc / f"arrays_{c['id']}.npz")
        for node in NODES:
            e = z[f"err_pdk_{node}_1y"].astype(float)
            err[(c["id"], node)] = np.where(np.isfinite(e), e, np.nan)
    n = next(iter(err.values())).shape[0]
    rng = np.random.default_rng(20261125)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    rms = lambda e: float(np.sqrt(np.nanmean(e ** 2)))  # noqa: E731
    rows, boot_b = [], {node: np.zeros(N_BOOT) for node in NODES}
    for (cid, node), e in err.items():
        sim = rms(e)
        bs = np.array([rms(e[i]) for i in idx])
        p = pred[(cid, node)]
        boot_b[node] += (p / bs - 1) / len(cfg["conditions"])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        rows.append({"condition": cid, "node": node, "pred_rms": p, "mc_rms": sim, "mc_lo95": float(lo), "mc_hi95": float(hi),
                     "bias": p / sim - 1, "bias_lo95": float(p / hi - 1), "bias_hi95": float(p / lo - 1)})
        log(f"{cid} {node}: pred {p:.4f}, MC {sim:.4f} [{lo:.4f}, {hi:.4f}] LSB, bias {100 * (p / sim - 1):+.1f} %")
    pooled = {}
    for node in NODES:
        b = np.mean([r["bias"] for r in rows if r["node"] == node])
        lo, hi = np.percentile(boot_b[node], [2.5, 97.5])
        pooled[node] = {"bias": float(b), "lo95": float(lo), "hi95": float(hi)}
        log(f"pooled bias {node}: {100 * b:+.2f} % [{100 * lo:+.2f}, {100 * hi:+.2f}]")
    rb = pooled["dac_remap"]
    guard = 1.0 if rb["hi95"] >= -0.03 else 1.0 + rb["lo95"]
    log(f"guard band from the rule: {guard:.3f}")
    # second evaluation of the P0c decision with this guard
    p0ccfg = json.loads((ROOT / "experiments/P0c_config.json").read_text())
    table, cap = p0c.load_table(p0ccfg), p0c.caps(p0ccfg)
    dec = json.loads((p0c_run / "decision.json").read_text())
    second = []
    for t in dec["targets"]:
        r = t["target_lsb"]
        m = p0c.smallest(table, lambda x, r=r: x["rms_lsb_1y"] <= guard * r and x["energy_fJ"] <= cap[r])
        o = t["O"]
        second.append({"target_lsb": r, "M_guarded": {k: m[k] for k in ("w_div_um", "l_div_um", "pd_k", "d_v", "node", "rms_lsb_1y", "area_um2", "energy_fJ")},
                       "O": o, "area_ratio_M_over_O": m["area_um2"] / o["area_um2"] if o else None,
                       "same_as_O": bool(o and all(abs(m[k] - o[k]) < 1e-9 for k in ("w_div_um", "l_div_um", "pd_k", "d_v")) and m["node"] == o["node"])})
        log(f"second evaluation r* {r}: M {p0.fmt(m)}; O area {o['area_um2']:.2f}; ratio {m['area_um2'] / o['area_um2']:.3f}")
    out = {"n_instances": n, "pooled_bias": pooled, "guard": guard, "rows": rows, "second_evaluation_P0c": second,
           "frozen_P0c_verdict": dec["verdict"]}
    write_json(run / "analysis.json", out, indent=1)
    p0.write_csv(run / "bias_table.csv", rows)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("plan", "analyze"), required=True)
    ap.add_argument("--config", default=str(ROOT / "experiments" / "P0d_config.json"))
    ap.add_argument("--run")
    ap.add_argument("--mc")
    ap.add_argument("--p0c")
    a = ap.parse_args()
    cfg_path = Path(a.config).resolve()
    cfg = json.loads(cfg_path.read_text())
    if a.phase == "plan":
        return phase_plan(cfg, cfg_path)
    return phase_analyze(cfg, rp(a.run), rp(a.mc), rp(a.p0c))


if __name__ == "__main__":
    sys.exit(main())
