"""Selection of the failing S4q group (C, W14|nonlinear|0.2) with the explored finer co-design rows (post hoc, design
model; the frozen U and its energy cap unchanged).

Reads the exploration records (S4q_explore_grid.py: pass1_w*.json; S4q_explore_energy.py: energies.json,
energies_first_point.json) and the S4q selections, and writes <explore_dir>/select.json: every explored row that meets
the C error limit of the co-design (0.2 LSB, input remap) and the clipping cutoff, with its worst-case energy over the
cap E'(U), and the smallest rows that meet the cap with the clipping signed off by the model (top-level clipping at
most 4 %) or needing Monte Carlo (4-6 %).

Usage (from the repository root):
    python3 experiments/S4q_explore_select.py --explore results/S4q_grid_<stamp> --run results/S4q_<stamp>
"""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIMIT, BAND, CUT = 0.2, 0.04, 0.06


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--explore", required=True)
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    d = ROOT / args.explore
    fz = next(x for x in json.loads((ROOT / args.run / "selections.json").read_text())["selections"]
              if not x["model_only"] and x["scenario"] == "C" and x["group"] == "W14|nonlinear|0.2")
    rec = {}
    for p in sorted(d.glob("pass1_w*.json")):
        rec.update(json.loads(p.read_text())["rec"])
    en = json.loads((d / "energies.json").read_text())
    first = json.loads((d / "energies_first_point.json").read_text())
    u_area, u_e2 = fz["U"]["area"], fz["U"]["e2_wc"]
    rows = []
    for ks, r in rec.items():
        if r["dropped"] is not None or len(r["iso"]) != 45:
            continue
        iso27 = [v for t, v in r["iso"].items() if t.split("_")[0].endswith("27")]
        e_c = max([v["e14"] for v in r["pairs"].values()] + [v["e14"] for v in iso27])
        clip = max(v["c14"] for v in iso27)
        area = next(iter(r["iso"].values()))["area_um2"]
        e2 = max(en[ks].values()) if ks in en else None
        f1 = first.get(ks, {}).get("ff85_v198")
        worst = max(((v["e14"] / LIMIT, k) for k, v in r["pairs"].items()))
        rows.append({"ks": ks, "area": area, "ratio": area / u_area, "e_over_limit": e_c / LIMIT,
                     "worst_pair": worst[1], "clip_model_max": clip, "e2_wc": e2,
                     "e2_over_cap": None if e2 is None else e2 / u_e2,
                     "ff85_v198_over_cap": None if f1 is None else f1 / u_e2,
                     "clip_signoff": "model" if clip <= BAND else ("Monte Carlo" if clip <= CUT else "cutoff")})
    rows.sort(key=lambda x: (x["area"], x["ks"]))
    ok = [x for x in rows if x["e_over_limit"] <= 1.0 and x["e2_wc"] is not None and x["e2_over_cap"] <= 1.0
          and x["clip_signoff"] != "cutoff"]
    out = {"note": "post hoc, design model; not part of the frozen S4q decisions",
           "U": fz["U"], "frozen_M": fz["M"], "frozen_ratio": fz["ratio_M"], "cap_fJ": u_e2,
           "rows_meeting_limit_and_cutoff": len(rows),
           "smallest_with_model_signoff": next((x for x in ok if x["clip_signoff"] == "model"), None),
           "smallest_if_monte_carlo_passes": ok[0] if ok else None,
           "meeting_limit_and_cap": ok, "all_rows": rows}
    (d / "select.json").write_text(json.dumps(out, indent=1))
    for k in ("smallest_with_model_signoff", "smallest_if_monte_carlo_passes"):
        x = out[k]
        print(k, None if x is None else (x["ks"], round(x["area"], 3), round(x["ratio"], 3),
                                          round(x["e_over_limit"], 4), round(x["e2_over_cap"], 4),
                                          round(x["clip_model_max"], 4)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
