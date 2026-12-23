"""S4 post hoc (not part of the frozen S4 decision): the co-design selection with two cost terms that the frozen
S4 model left out, both found after the run.

1. Inverter static current. The upper-branch inverter draws current from 1.8 V while its input Y sits between
   the rails (results/S4_posthoc_inv_*): per search E_inv = I_DD(Y) x 1.8 V x 331.1 ns, bracketed by Y = V_SL_hi
   (input far inside the bound; optimistic) and Y = V_Y* (switching point; pessimistic). V_SL_hi = V_Y* + D for the
   input remap and V_Y* + D/a(1 y) for the supply node.
2. Programmability. Threshold verify programs G = I_div / (V_SL - V_sp), so a switching-point offset delta raises
   the required conductance by D / (D - delta); the top threshold level (G = 22.5 uS) is clipped at g_max = 25 uS
   when delta > 0.1 D. The probability Phi(-0.1 D / sigma) is computed for both branches (sigma_delta of the
   pull-down for L6T, sigma_delta_Y for UINV) and checked against the clipping the system measured per level.

The same constraints are applied to U (with the post hoc U extension to k = 256). Selections are design-time only;
none of the new cells has been evaluated in the system.

    python experiments/S4_posthoc_corrected_cost.py --run results/S4_<stamp> --inv results/S4_posthoc_inv_<stamp>
        --uext results/S4_posthoc_uext_<stamp> [--clip-max 0.05]
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np

import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

GUARD = {"dac_remap": 1.0, "supply": 0.91}
TARGETS = (0.1, 0.2, 0.3)
PHI = NormalDist().cdf


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--inv", required=True)
    ap.add_argument("--uext", required=True)
    ap.add_argument("--clip-max", type=float, default=0.05)
    a = ap.parse_args()
    run, invd, uextd = (Path(p) if Path(p).is_absolute() else ROOT / p for p in (a.run, a.inv, a.uext))
    cj = json.loads((run / "cells.json").read_text())
    a1y = cj["a"]["1y"]
    pd = {float(k): v for k, v in cj["pd_sensitivity"].items()}
    vy = {(k.split("|")[0], float(k.split("|")[1])): v for k, v in cj["vy_sensitivity"].items()}
    cur = list(csv.DictReader(open(invd / "idd_curves.csv", encoding="utf-8")))
    yv = np.array([float(r["y_v"]) for r in cur])
    idd = {n: np.array([float(r[f"idd_{n}_uA"]) for r in cur]) * 1e-6 for n in ("INV_S", "INV_M")}

    def e_inv(inv, y):
        return float(np.interp(y, yv, idd[inv])) * 1.8 * 331.1e-9 * 1e15

    def extra(node, d, k, inv, sig_k=None):
        s_lo = pd[sig_k or k]["sigma_delta"]
        v = vy[(inv, sig_k or k)]
        p_clip = max(1 - PHI(0.1 * d / s_lo), 1 - PHI(0.1 * d / v["sigma_delta"]))
        vsl = v["vy_star_nom"] + (d if node == "dac_remap" else d / a1y)
        return p_clip, e_inv(inv, vsl), e_inv(inv, v["vy_star_nom"])

    rows = list(csv.DictReader(open(run / "cell_space.csv", encoding="utf-8")))
    for r in rows:
        for q in ("e_cell", "area_um2", "energy_fJ", "d_v", "k"):
            r[q] = float(r[q])
        r["p_clip"], r["e_inv_lo"], r["e_inv_hi"] = extra(r["node"], r["d_v"], r["k"], r["inv"])
    us = []
    for r in csv.DictReader(open(run / "u_sweep.csv", encoding="utf-8")):
        if r["feasible"] != "True":
            continue
        r = {q: (float(v) if q not in ("node", "feasible") else v) for q, v in r.items()}
        r["p_clip"], r["e_inv_lo"], r["e_inv_hi"] = extra(r["node"], 0.2, r["k"], "INV_S")
        us.append(r)
    for r in csv.DictReader(open(uextd / "u_extension.csv", encoding="utf-8")):
        if r["feasible"] != "True" or float(r["k"]) <= 64:
            continue
        r = {q: (float(v) if q in ("k", "e_cell", "area_um2", "energy_fJ") else v) for q, v in r.items()}
        # sigma tables stop at k = 64; larger pull-downs have smaller sigma, so this overstates their clipping
        r["p_clip"], r["e_inv_lo"], r["e_inv_hi"] = extra(r["node"], 0.2, r["k"], "INV_S", sig_k=64.0)
        us.append(r)

    out = make_run_dir(ROOT / "results", "S4_posthoc_cost", False)
    sel = []
    for case in ("lo", "hi"):
        ek = f"e_inv_{case}"
        for rs in TARGETS:
            ok_u = sorted([x for x in us if x["e_cell"] <= GUARD[x["node"]] * rs and x["p_clip"] <= a.clip_max],
                          key=lambda x: (x["k"], x["e_cell"]))
            u = ok_u[0] if ok_u else None
            cap = (u["energy_fJ"] + u[ek]) if u else math.inf
            cand = [x for x in rows if x["e_cell"] <= GUARD[x["node"]] * rs and x["p_clip"] <= a.clip_max
                    and x["energy_fJ"] + x[ek] <= cap]
            m = min(cand, key=lambda x: (x["area_um2"], x["energy_fJ"] + x[ek])) if cand else None
            row = {"inverter_case": "Y = V_SL_hi" if case == "lo" else "Y = V_Y*", "target_lsb": rs,
                   "clip_max": a.clip_max}
            if u:
                row.update({"U_k": u["k"], "U_node": u["node"], "U_area_um2": u["area_um2"],
                            "U_energy_fJ": u["energy_fJ"] + u[ek], "U_e_cell": u["e_cell"], "U_p_clip": u["p_clip"]})
            if m:
                row.update({"M_node": m["node"], "M_d_v": m["d_v"], "M_k": m["k"], "M_inv": m["inv"],
                            "M_lower": f"{m['lower_w']}/{m['lower_l']}", "M_upper": f"{m['upper_w']}/{m['upper_l']}",
                            "M_area_um2": m["area_um2"], "M_energy_fJ": m["energy_fJ"] + m[ek],
                            "M_e_cell": m["e_cell"], "M_p_clip": m["p_clip"]})
            if u and m:
                row["area_ratio"] = m["area_um2"] / u["area_um2"]
                row["energy_ratio"] = (m["energy_fJ"] + m[ek]) / (u["energy_fJ"] + u[ek])
            sel.append(row)
    keys = []
    for r in sel:
        keys += [k for k in r if k not in keys]
    with open(out / "selection.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(sel)

    # the frozen S4 cells under the two added terms
    frozen = []
    for c in cj["cells"]:
        if c["id"] == "M_r030":
            continue
        node = c["node"] or "dac_remap"
        ev = c[f"eval_{node}"]
        p_clip, lo, hi = extra(node, c["d_v"], c["k"], c["inv"])
        frozen.append({"cell": c["id"], "node": node, "inverter": c["inv"], "d_v": c["d_v"], "k": c["k"],
                       "p_clip_top": p_clip, "energy_frozen_fJ": ev["energy_fJ"],
                       "energy_with_inverter_fJ": [ev["energy_fJ"] + lo, ev["energy_fJ"] + hi]})

    # check of the clipping estimate: per-level clipped share in the system (lower bound from the histograms)
    hist = {}
    for c in cj["cells"]:
        u = json.loads((run / "system" / c["id"] / "unclipped.json").read_text())
        hist[c["id"]] = u["hist"]
    clip_check = []
    for typ in ("L6T", "UINV"):
        tot = None
        for cid, h in hist.items():
            v = h[typ]
            v = [v[k] for k in sorted(v, key=int)] if isinstance(v, dict) else v
            tot = v if tot is None else [max(p, q) for p, q in zip(tot, v)]
        for c in cj["cells"]:
            if c["id"] == "M_r030":
                continue
            v = hist[c["id"]][typ]
            v = [v[k] for k in sorted(v, key=int)] if isinstance(v, dict) else v
            s = pd[c["k"]]["sigma_delta"] if typ == "L6T" else vy[(c["inv"], c["k"])]["sigma_delta"]
            for lev in (13, 14, 15):
                g = 2.5 + 20.0 * lev / 15.0
                pred = 1 - PHI(c["d_v"] * (1 - g / 25.0) / s)
                meas = (tot[lev] - v[lev]) / tot[lev] if tot[lev] else float("nan")
                clip_check.append({"cell": c["id"], "type": typ, "level": lev, "sigma_mV": s * 1e3,
                                   "predicted_share": pred, "measured_share_lower_bound": meas})
    with open(out / "clip_check.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(clip_check[0].keys()))
        w.writeheader()
        w.writerows(clip_check)
    write_json(out / "summary.json", {
        "note": "post hoc, design-time only; the added terms were not part of the frozen S4 model and no new cell "
                "was evaluated in the system", "clip_max_top_level": a.clip_max, "selection": sel, "frozen_cells": frozen,
        "inputs": {p.name: sha256_file(p / f) for p, f in ((run, "cells.json"), (invd, "idd_curves.csv"),
                                                          (uextd, "u_extension.csv"))},
        "script_sha256": sha256_file(Path(__file__).resolve()), "date_jst": now_jst().isoformat(timespec="seconds")})
    print(out.relative_to(ROOT))
    for r in sel:
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
    for r in frozen:
        print(r)
    for r in clip_check:
        if r["cell"] in ("M_r020", "M_r010", "P1", "U_r020") and r["level"] in (14, 15):
            print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
