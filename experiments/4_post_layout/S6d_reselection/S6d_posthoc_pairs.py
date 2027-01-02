"""S6d post hoc: post-layout figures of the final pairs of the selections of S6d, and of a typical pair per class.

I read only stored records; nothing is simulated.
- Pairs: those of the array choice (decision_s5p.json, part_b) and the chosen slots (slots.rows) of each selection.
- Post-layout metrics of every cell: the records of S5a and of the runs of S5e to S6d in the format of S5a. A cell that
  several runs hold has the same values in all of them (I check this; the charge on the data line within 1 %, because a
  rerun can have another stop time).
- Typical pair of a scenario and target: the (U, M) pair chosen in the most slots; ties go to the pair whose layout-area
  ratio is closest to the median of the chosen slots (rule of S5p_posthoc_pairs.py).
- Ratios M over U per pair: settling time, search time and energy per search at the worst condition of the ratio; layout
  area; leakage weight; largest charge per input step on the data line, per condition.

    python experiments/S6d_posthoc_pairs.py --selection results/S6d_<baseline>_<form>_<stamp> [--selection ...]

Writes results/S6d_posthoc_pairs_<YYYYMMDD_HHMM>/pairs.json and pairs.md.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
RUNS = ("S5a_20261209_0021", "S5e_20261209_1410/s5a", "S5f_20261210_1835/s5a", "S5i_20261211_0436/sel/s5a", "S5n_20261213_1926/sel/s5a",
        "S5p_each_20261216_1142/sel/s5a")
CONDS, DRIFT = ("tt27", "ss27_m40_v162", "ff27_85_v198"), ("a1", "a1y")
METRICS = ("settle_max_s", "t_s_s", "t_search_s", "e_search_j", "leak_weight")


def norm(ks: str) -> str:
    """Cell keys carry integer or float sizes in different runs; I compare them as floats."""
    p = ks.split("|")
    return "|".join(repr(float(q)) if i in (2, 3, 5, 6) else q for i, q in enumerate(p))


def collect(selections) -> tuple:
    """Metrics per cell and point (delay records) and the largest data-line charge per cell and condition."""
    met, src, charge = {}, {}, {}

    def put(key, point, m, where):
        m = {k: float(m[k]) for k in METRICS}
        old = met.setdefault(norm(key), {}).setdefault(point, m)
        src.setdefault(norm(key), where)
        for k in METRICS:
            assert abs(old[k] - m[k]) <= 1e-9 * max(abs(m[k]), 1e-30), (key, point, k, where)

    for r in json.loads((RES / RUNS[0] / "decision.json").read_text())["per_cell"]:
        put(r["key"], f"{r['cond']}|{r['a_name']}", r, RUNS[0])
    s6d = sorted(p for p in RES.glob("S6d_*_2*") if (p / "sel" / "delay.json").exists() and not p.name.endswith("_smoke"))
    for f in [RES / r.replace("/s5a", "") / "delay.json" for r in RUNS[1:]] + [p / "sel" / "delay.json" for p in s6d]:
        for key, rec in json.loads(f.read_text()).items():
            for point, m in rec["metrics"].items():
                put(key, point, m, str(f.relative_to(RES).parent))
    for f in [RES / r / "results.jsonl" for r in RUNS] + [p / "sel" / "s5a" / "results.jsonl" for p in s6d]:
        if not f.exists():
            continue
        for line in f.read_text().splitlines():
            r = json.loads(line) if line.strip() else {"kind": ""}
            if r["kind"] == "cell":
                q = max(row["dl_charge_c"] for row in r["rows"])
                charge.setdefault((norm(r["key"]), r["cond"], r.get("a_name")), []).append(q)
    largest = {}
    for (key, cond, _), v in charge.items():
        assert max(v) <= 1.01 * min(v), (key, cond, v)
        largest[(key, cond)] = max(largest.get((key, cond), 0.0), max(v))
    return met, src, largest


def quart(v) -> dict:
    v = sorted(v)
    q = statistics.quantiles(v, n=4, method="inclusive") if len(v) > 1 else [v[0]] * 3
    return {"n": len(v), "min": v[0], "q1": q[0], "median": q[1], "q3": q[2], "max": v[-1]}


def ratios(met, charge, u, m) -> dict:
    a, b = met[norm(u)], met[norm(m)]
    out = {k: max(b[f"{c}|{d}"][k] / a[f"{c}|{d}"][k] for c in CONDS for d in DRIFT) for k in METRICS}
    out["dl_charge"] = {c: charge[(norm(m), c)] / charge[(norm(u), c)] for c in CONDS}
    return out


def cell(met, ks: str) -> dict:
    fam, node, d, k, inv, w, l_ = ks.split("|")
    out = {"key": ks, "node": node, "D_V": float(d), "pull_down": float(k), "inverter": inv, "divider_W_um": float(w), "divider_L_um": float(l_)}
    for q in METRICS:
        v, at = max((met[norm(ks)][f"{c}|{x}"][q], f"{c}|{x}") for c in CONDS for x in DRIFT)
        out[f"worst_{q}"], out[f"worst_{q}_at"] = v, at
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selection", action="append", required=True)
    args = ap.parse_args()
    met, src, charge = collect(args.selection)
    out, md = {"conditions": CONDS, "selections": {}}, []
    for rel in args.selection:
        dec = json.loads((ROOT / rel / "decision_s5p.json").read_text())
        slots = [r for r in dec["slots"]["rows"] if r["status"] == "chosen"]
        pairs = dec["part_b"]["s5p"]["pairs"]
        ratio_area = {(r["U"], r["M"]): r["r_slot"] for r in slots}
        distinct = sorted({(p["U"], p["M"]) for p in pairs})
        rows = [{"U": u, "M": m, "times_chosen": sum((p["U"], p["M"]) == (u, m) for p in pairs), "area": next(p["r_cell"] for p in pairs if (p["U"], p["M"]) == (u, m)),
                 **ratios(met, charge, u, m)} for u, m in distinct]
        per = {k: quart([r[k] for r in rows]) for k in ("area", "settle_max_s", "t_search_s", "e_search_j", "leak_weight")}
        per["dl_charge"] = {c: quart([r["dl_charge"][c] for r in rows]) for c in CONDS}
        above = {"above_1_at_every_corner": sum(min(r["dl_charge"].values()) > 1 for r in rows),
                 "below_1_at_every_corner": sum(max(r["dl_charge"].values()) < 1 for r in rows)}
        typical = []
        for sc in "CG":
            for tgt in ("0.2", "0.3"):
                rs = [r for r in slots if r["scenario"] == sc and r["group"].endswith("|" + tgt)]
                med = statistics.median(r["r_slot"] for r in rs)
                cnt = collections.Counter((r["U"], r["M"]) for r in rs)
                u, m = sorted(cnt, key=lambda p: (-cnt[p], abs(ratio_area[p] - med), p))[0]
                r0 = next(r for r in rs if (r["U"], r["M"]) == (u, m))
                typical.append({"scenario": sc, "target_lsb": float(tgt), "chosen_slots": len(rs), "slots_with_this_pair": cnt[(u, m)],
                                "groups": len({r["group"] for r in rs}), "groups_with_this_pair": len({r["group"] for r in rs if (r["U"], r["M"]) == (u, m)}),
                                "median_r_slot": med, "r_slot": r0["r_slot"], "area_U_um2": r0["area_U"], "area_M_um2": r0["area_M"], "leak": r0["leak"],
                                "cells": {"U": cell(met, u), "M": cell(met, m)}, "ratios": ratios(met, charge, u, m)})
        out["selections"][rel] = {"pairs": len(pairs), "distinct_pairs": rows, "over_the_distinct_pairs": per, "dl_charge_counts": above, "typical": typical}
        md += [f"## {Path(rel).name}", "", "| scenario, target | groups with this pair | cell | node | D (V) | pull-down, inverter, divider W/L (um) | layout area (um2) | "
               "settling, worst (us) | sense time, worst (ns) | energy per search, worst (pJ) | leakage weight, worst |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        for e in typical:
            for fam in "UM":
                c = e["cells"][fam]
                md.append(f"| {e['scenario']}, {e['target_lsb']:g} | {e['groups_with_this_pair']} of {e['groups']} | {fam} | {c['node']} | {c['D_V']:g} | {c['pull_down']:g}, "
                          f"{c['inverter']}, {c['divider_W_um']:g}/{c['divider_L_um']:g} | {e[f'area_{fam}_um2']:.2f} | {c['worst_settle_max_s'] * 1e6:.3f} | "
                          f"{c['worst_t_s_s'] * 1e9:.1f} | {c['worst_e_search_j'] * 1e12:.2f} | {c['worst_leak_weight']:.3f} |")
            r = e["ratios"]
            md.append(f"|  |  | M/U |  |  |  | {e['r_slot']:.3f} | {r['settle_max_s']:.3f} | {r['t_s_s']:.3f} | {r['e_search_j']:.3f} | {r['leak_weight']:.3f} |")
        md += ["", "| ratio M/U over the distinct pairs | " + " | ".join(("min", "q1", "median", "q3", "max")) + " |", "|---|---|---|---|---|---|"]
        for k, v in [(k, v) for k, v in per.items() if k != "dl_charge"] + [(f"data-line charge, {c}", v) for c, v in per["dl_charge"].items()]:
            md.append(f"| {k} ({v['n']}) | " + " | ".join(f"{v[q]:.3f}" for q in ("min", "q1", "median", "q3", "max")) + " |")
        md += ["", f"Data-line charge above one at every corner in {above['above_1_at_every_corner']} of {len(rows)} distinct pairs, below one in {above['below_1_at_every_corner']}.", ""]
    stamp = dt.datetime.now(dt.timezone(dt.timedelta(hours=9))).strftime("%Y%m%d_%H%M")
    od = RES / f"S6d_posthoc_pairs_{stamp}"
    od.mkdir(parents=True, exist_ok=False)
    (od / "pairs.json").write_text(json.dumps(out, indent=1) + "\n")
    (od / "pairs.md").write_text("\n".join(md) + "\n")
    print("wrote", od.relative_to(ROOT))
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
