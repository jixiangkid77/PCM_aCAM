"""S5p post hoc: post-layout figures of a typical final pair per scenario and target (form `each`).

I read only stored records; nothing is simulated.
- Final slots: results/S5p_each_20261216_1142/decision_s5p.json (chosen slots, layout areas, leakage ratios).
- Post-layout metrics of every final cell: the S5a per-cell records and the delay records of S5e, S5f, S5i, S5n and
  S5p (the same cell gives the same values in every run that holds it; I check this).
- Typical pair of a scenario and target: the chosen (U, M) pair that is chosen in the most groups; ties go to the pair
  whose layout-area ratio is closest to the median of the chosen slots of that scenario and target.

    python experiments/S5p_posthoc_pairs.py

Writes results/S5p_posthoc_pairs_<YYYYMMDD_HHMM>/pairs.json and pairs.md.
"""

from __future__ import annotations

import collections
import datetime as dt
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
S5P = RES / "S5p_each_20261216_1142"
S5A = RES / "S5a_20261209_0021"
DELAY = [RES / "S5e_20261209_1410" / "delay.json", RES / "S5f_20261210_1835" / "delay.json",
         RES / "S5i_20261211_0436" / "sel" / "delay.json", RES / "S5n_20261213_1926" / "sel" / "delay.json",
         S5P / "sel" / "delay.json"]
CONDS = ("tt27", "ss27_m40_v162", "ff27_85_v198")
DRIFT = ("a1", "a1y")
METRICS = ("settle_max_s", "t_s_s", "t_search_s", "e_search_j", "leak_weight")


def norm(ks: str) -> str:
    """Cell keys are written with integer or float sizes in different runs; I compare them as floats."""
    p = ks.split("|")
    return "|".join(repr(float(q)) if i in (2, 3, 5, 6) else q for i, q in enumerate(p))


def metrics() -> dict:
    out = {}

    def put(key, point, rec, src):
        m = {k: float(rec[k]) for k in METRICS}
        old = out.setdefault(norm(key), {}).get(point)
        if old is not None:
            for k in METRICS:
                assert abs(old[0][k] - m[k]) <= 1e-9 * max(abs(m[k]), 1e-30), (key, point, k, src, old[1])
        else:
            out[norm(key)][point] = (m, src)

    for r in json.loads((S5A / "decision.json").read_text())["per_cell"]:
        put(r["key"], f"{r['cond']}|{r['a_name']}", r, "S5a")
    for f in DELAY:
        for key, rec in json.loads(f.read_text()).items():
            for point, m in rec["metrics"].items():
                put(key, point, m, f.relative_to(RES).parts[0])
    return out


def sizes(ks: str) -> dict:
    fam, node, d, pd, inv, w, l_ = ks.split("|")
    return {"family": fam, "node": node, "D_V": float(d), "pull_down": float(pd), "inverter": inv,
            "divider_W_um": float(w), "divider_L_um": float(l_)}


def worst(m: dict, key: str, k: str) -> tuple:
    vals = [(m[norm(key)][f"{c}|{a}"][0][k], f"{c}|{a}") for c in CONDS for a in DRIFT]
    return max(vals)


def main() -> int:
    dec = json.loads((S5P / "decision_s5p.json").read_text())
    assert dec["slots"]["form"] == "each"
    chosen = [r for r in dec["slots"]["rows"] if r["status"] == "chosen"]
    met = metrics()
    for r in chosen:
        for c in (r["U"], r["M"]):
            assert all(f"{cc}|{a}" in met[norm(c)] for cc in CONDS for a in DRIFT), c
    out = {"source": str(S5P.relative_to(ROOT)), "rule": __doc__.split("- Typical pair")[1].split("\n\n")[0].strip(),
           "pairs": []}
    for sc in ("C", "G"):
        for tgt in ("0.2", "0.3"):
            rows = [r for r in chosen if r["scenario"] == sc and r["group"].endswith("|" + tgt)]
            med = statistics.median(r["r_slot"] for r in rows)
            cnt = collections.Counter((r["U"], r["M"]) for r in rows)
            ratio = {(r["U"], r["M"]): r["r_slot"] for r in rows}
            best = sorted(cnt, key=lambda p: (-cnt[p], abs(ratio[p] - med), p))[0]
            r0 = next(r for r in rows if (r["U"], r["M"]) == best)
            groups_all = {r["group"] for r in rows}
            groups_pair = {r["group"] for r in rows if (r["U"], r["M"]) == best}
            assert len(groups_pair) == cnt[best]
            entry = {"scenario": sc, "target_lsb": float(tgt), "slots": len(rows), "groups": len(groups_all),
                     "groups_with_this_pair": len(groups_pair),
                     "median_r_slot": med, "r_slot": r0["r_slot"], "area_U_um2": r0["area_U"],
                     "area_M_um2": r0["area_M"], "leak_ratio_each": r0["leak"]["each"], "cells": {}}
            for fam, ks in (("U", best[0]), ("M", best[1])):
                cell = {"key": ks, **sizes(ks)}
                for k in METRICS:
                    v, at = worst(met, ks, k)
                    cell[f"worst_{k}"] = v
                    cell[f"worst_{k}_at"] = at
                entry["cells"][fam] = cell
            # M/U ratio of settling, search time and energy at each condition and drift end, largest over all
            rat = []
            for k in ("settle_max_s", "t_search_s", "e_search_j"):
                for c in CONDS:
                    for a in DRIFT:
                        p = f"{c}|{a}"
                        rat.append((met[norm(best[1])][p][0][k] / met[norm(best[0])][p][0][k], k, p))
            entry["largest_M_over_U"] = {"value": max(rat)[0], "metric": max(rat)[1], "at": max(rat)[2]}
            out["pairs"].append(entry)
    stamp = dt.datetime.now(dt.timezone(dt.timedelta(hours=9))).strftime("%Y%m%d_%H%M")
    od = RES / f"S5p_posthoc_pairs_{stamp}"
    od.mkdir(parents=True, exist_ok=False)
    (od / "pairs.json").write_text(json.dumps(out, indent=1) + "\n")
    lines = ["| scenario, target | groups with this pair | cell | node | D (V) | pull-down, inverter, divider W/L (um) | layout area (um2) |"
             " settling, worst (us) | sense time, worst (ns) | energy per search, worst (pJ) | leakage weight, worst |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for e in out["pairs"]:
        for fam in ("U", "M"):
            c = e["cells"][fam]
            area = e["area_U_um2"] if fam == "U" else e["area_M_um2"]
            lines.append(f"| {e['scenario']}, {e['target_lsb']:g} | {e['groups_with_this_pair']} of {e['groups']} | {fam} | "
                         f"{c['node']} | {c['D_V']:g} | {c['pull_down']:g}, {c['inverter']}, {c['divider_W_um']:g}/"
                         f"{c['divider_L_um']:g} | {area:.2f} | {c['worst_settle_max_s'] * 1e6:.3f} | "
                         f"{c['worst_t_s_s'] * 1e9:.1f} | {c['worst_e_search_j'] * 1e12:.2f} | {c['worst_leak_weight']:.3f} |")
        lines.append(f"|  |  | M/U | | | | {e['r_slot']:.3f} | | | | leakage ratio {e['leak_ratio_each']:.3f}; largest "
                     f"settling/search/energy ratio {e['largest_M_over_U']['value']:.3f} ({e['largest_M_over_U']['metric']}, "
                     f"{e['largest_M_over_U']['at']}) |")
    (od / "pairs.md").write_text("\n".join(lines) + "\n")
    print("wrote", od.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
