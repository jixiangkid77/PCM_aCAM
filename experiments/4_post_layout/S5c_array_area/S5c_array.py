"""S5c: array-level area ratio of the final C and G groups with the periphery that does not scale with the cell.

    python3 experiments/S5c_array.py --out results/S5c_<YYYYMMDD_HHMM>

Plan: experiments/S5c_config.json; written description: experiments/S5c_protocol.md. Arithmetic on stored records only.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.io_utils import environment_info, now_jst, sha256_file, write_json  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S5c_config.json"
CFG = json.loads(CFG_PATH.read_text())
LIM = 0.80


def norm(key: str) -> tuple:
    out = []
    for x in key.split("|"):
        try:
            out.append(round(float(x), 9))
        except ValueError:
            out.append(x)
    return tuple(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = ROOT / a.out
    if out.exists():
        print(f"{out} exists; refusing to overwrite")
        return 2
    out.mkdir(parents=True)
    inp = {k: ROOT / v for k, v in CFG["inputs"].items()}
    files = [inp["s4x_run"] / "groups.json", inp["s4x_run"] / "cells.json", inp["s4s_run"] / "cells.json",
             inp["e6_run"] / "overhead.csv", CFG_PATH, ROOT / "experiments" / "S5c_protocol.md", Path(__file__)]
    write_json(out / "run_info.json", {"experiment": "S5c", "start_jst": now_jst().isoformat(timespec="seconds"),
                                       "environment": environment_info(),
                                       "sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in files}})
    cells = {}
    for run in ("s4s_run", "s4x_run"):
        for c in json.loads((inp[run] / "cells.json").read_text())["cells"]:
            if c["clean"]:
                cells.setdefault(norm(c["cell"]), c)
    ov = list(csv.DictReader(open(inp["e6_run"] / "overhead.csv", encoding="utf-8")))
    datasets = [{"dataset": r["dataset"], "cells": float(r["cells"]), "features": int(r["features"])}
                for r in ov if r["dataset"]]
    luts = [float(r["lut_area_um2_ff"]) for r in ov if r["design"]]
    lut_lo, lut_hi = min(luts), max(luts)
    groups = [g for g in json.loads((inp["s4x_run"] / "groups.json").read_text())["groups"]
              if g["set"] in CFG["sets"] and float(g["group"].split("|")[-1]) in CFG["targets_lsb"]]
    rows, r1 = [], []
    for g in groups:
        cu, cm = cells[norm(g["U"])], cells[norm(g["M"])]
        au, am = cu["area_um2"], cm["area_um2"]
        r = am / au
        r1.append(abs(r - g["layout_ratio"]))
        node_u, node_m = g["U"].split("|")[1], g["M"].split("|")[1]
        f_star = (LIM - r) / (1 - LIM)
        row = {"set": g["set"], "group": g["group"], "U": g["U"], "M": g["M"], "node_U": node_u, "node_M": node_m,
               "A_U_um2": au, "A_M_um2": am, "r": r, "r_taps": cm["area_with_taps_um2"] / cu["area_with_taps_um2"],
               "f_star": f_star, "arrays": []}
        if node_u == node_m == "dac_remap" and f_star > 0:
            row["N_star_lut_lo"] = lut_lo / (f_star * au)
            row["N_star_lut_hi"] = lut_hi / (f_star * au)
        for d in datasets:
            for bound, copies in (("shared", 1), ("per_feature_column", d["features"])):
                for lname, lut in (("lut_lo", lut_lo), ("lut_hi", lut_hi)):
                    pu = copies * lut if node_u == "dac_remap" else 0.0
                    pm = copies * lut if node_m == "dac_remap" else 0.0
                    reff = (d["cells"] * am + pm) / (d["cells"] * au + pu)
                    row["arrays"].append({"dataset": d["dataset"], "cells": d["cells"], "lut_copies": bound,
                                          "lut": lname, "P_U_um2": pu, "P_M_um2": pm, "r_eff": reff,
                                          "lut_share_of_U_array": pu / (d["cells"] * au + pu)})
        rows.append(row)
    r1_ok = max(r1) <= 1e-9
    r2_ok = len(datasets) == 5 and len(luts) == 2
    q1 = {}
    for s in CFG["sets"]:
        for bound in ("shared", "per_feature_column"):
            for lname in ("lut_lo", "lut_hi"):
                for d in datasets:
                    n = sum(1 for x in rows if x["set"] == s for y in x["arrays"]
                            if y["dataset"] == d["dataset"] and y["lut_copies"] == bound and y["lut"] == lname
                            and y["r_eff"] <= LIM)
                    q1[f"{s}|{bound}|{lname}|{d['dataset']}"] = f"{n}/{sum(1 for x in rows if x['set'] == s)}"
    q2 = {}
    for s in CFG["sets"]:
        fs = [x["f_star"] for x in rows if x["set"] == s and x["r"] <= LIM]
        q2[s] = f"ARRAY_ADVANTAGE_UP_TO_f_{min(fs):.3f}" if fs else "NONE"
    write_json(out / "array.json", {"lut_area_um2": [lut_lo, lut_hi], "datasets": datasets, "groups": rows})
    write_json(out / "decision.json", {"R1c": {"pass": r1_ok, "max_dev": max(r1)}, "R2c": {"pass": r2_ok},
                                       "Q1c": q1 if r1_ok and r2_ok else "NOT_DECIDED",
                                       "Q2c": q2 if r1_ok and r2_ok else "NOT_DECIDED",
                                       "end_jst": now_jst().isoformat(timespec="seconds")})
    print(json.dumps({"R1c": r1_ok, "R2c": r2_ok, "Q2c": q2}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
