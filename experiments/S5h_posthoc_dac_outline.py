"""S5h post hoc: the classes with the other published outline of the 8-bit DAC.

S5g pinned the LEF of efabless/sky130_ef_ip__rdac3v_8bit (84.615 x 156.255 um). The author's repository
RTimothyEdwards/sky130_ef_ip__rdac3v_8bit holds a LEF of the same macro name with 129.695 x 121.595 um. This script
repeats the S5h classes over the full box with S_hi from that outline (2 supplies x 4 x outline) and lists the cases
whose class changes. No other input changes; writes results/S5h_20261211_0037/posthoc_dac_outline.json.

    python experiments/S5h_posthoc_dac_outline.py
"""
import csv
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.argv = sys.argv[:1]

import S5h_robust as H  # noqa: E402

RUN = ROOT / "results" / "S5h_20261211_0037"
LEF = ROOT / "third_party" / "sky130_ef_ip_rdac3v_8bit_lef_rte" / "sky130_ef_ip__rdac3v_8bit.lef"

m = re.search(r"SIZE\s+([\d.]+)\s+BY\s+([\d.]+)", LEF.read_text())
w, h = float(m.group(1)), float(m.group(2))
s_hi = 2 * 4 * w * h
dec = json.loads((RUN / "decision.json").read_text())
full = [tuple(v) for v in dec["boxes_um2"]["full"]]
box = [full[0], full[1], (0.0, s_hi)]
area, _ = H.layout_areas()
sel = json.loads((ROOT / H.CFG["s5f_run"] / "selections.json").read_text())["selections"]
with open(ROOT / H.CFG["e6_overhead"], encoding="utf-8") as fh:
    ds = [{"dataset": r["dataset"], "cells": float(r["cells"]), "features": int(r["features"])}
          for r in csv.DictReader(fh) if r["dataset"]]
old = {(r["scenario"], r["group"], r["dataset"], r["bound"]): r["full"] for r in dec["rows"]}
rows, changed, repro = [], [], 0
for x in sel:
    for d in ds:
        for bname, copies in (("shared", 1), ("per_feature_column", d["features"])):
            c = H.Case(x, d, copies, area)
            key = (x["scenario"], x["group"], d["dataset"], bname)
            same = c.analyse(full)
            repro += (same["robust"], same["possible"]) == (old[key]["robust"], old[key]["possible"])
            a = c.analyse(box)
            rows.append({"case": list(key), "robust": a["robust"], "possible": a["possible"]})
            if (a["robust"], a["possible"]) != (old[key]["robust"], old[key]["possible"]):
                changed.append({"case": list(key), "s5h": [old[key]["robust"], old[key]["possible"]],
                                "here": [a["robust"], a["possible"]]})
counts = {}
for r in rows:
    k = "|".join((r["case"][0], r["case"][3], r["case"][2]))
    counts.setdefault(k, [0, 0])
    counts[k][0] += r["robust"]
    counts[k][1] += r["possible"]
out = {"what": __doc__.split("\n\n")[0], "outline_um": [w, h], "outline_um2": w * h, "S_hi_um2": s_hi,
       "S_hi_s5g_um2": full[2][1], "cases": len(rows), "s5h_classes_reproduced": repro, "changed": changed,
       "robust_possible_counts": counts}
(RUN / "posthoc_dac_outline.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps({k: v for k, v in out.items() if k != "robust_possible_counts"}, indent=1))
