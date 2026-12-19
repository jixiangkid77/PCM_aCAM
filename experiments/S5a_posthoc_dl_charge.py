"""S5a post hoc: data-line charge of the co-design cell against its baseline, for the 19 S5a pairs and the final pairs.

I read only stored records; nothing is simulated. For every cell, condition and drift end, the post-layout runs stored
the charge the data-line driver delivers in each input step of its settling transients (`dl_charge_c`, positive while
the line rises). Per cell and condition I take the largest charge over the steps, both drift ends and every stored
record of the cell (reruns with another stop time differ by less than 0.1 %), and per pair and condition the ratio M/U
of these largest charges.
- The 19 pairs of results/S5a_20261209_0021 (pairs.json).
- The final pairs: the distinct (U, M) pairs of the chosen slots of results/S5p_each_20261216_1142
  (decision_s5p.json, form `each`), with the records of S5a and of the S5a-format runs of S5e, S5f, S5i, S5n and S5p.

    python experiments/S5a_posthoc_dl_charge.py

Writes results/S5a_posthoc_dl_charge_<YYYYMMDD_HHMM>/dl_charge.json.
"""

from __future__ import annotations

import datetime as dt
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
S5A = RES / "S5a_20261209_0021"
S5P = RES / "S5p_each_20261216_1142"
RECORDS = [S5A / "results.jsonl", RES / "S5e_20261209_1410" / "s5a" / "results.jsonl",
           RES / "S5f_20261210_1835" / "s5a" / "results.jsonl", RES / "S5i_20261211_0436" / "sel" / "s5a" / "results.jsonl",
           RES / "S5n_20261213_1926" / "sel" / "s5a" / "results.jsonl", S5P / "sel" / "s5a" / "results.jsonl"]
CONDS = ("tt27", "ss27_m40_v162", "ff27_85_v198")


def norm(ks: str) -> str:
    """Cell keys are written with integer or float sizes in different runs; I compare them as floats."""
    p = ks.split("|")
    return "|".join(repr(float(q)) if i in (2, 3, 5, 6) else q for i, q in enumerate(p))


def largest_charges(files) -> dict:
    out = {}
    for f in files:
        for line in f.read_text().splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            if r["kind"] != "cell":
                continue
            k = (norm(r["key"]), r["cond"])
            out[k] = max(out.get(k, 0.0), max(row["dl_charge_c"] for row in r["rows"]))
    return out


def compare(pairs, q) -> dict:
    rows, per_pair = [], {}
    for name, u_key, m_key in pairs:
        for c in CONDS:
            u, m = q[(norm(u_key), c)], q[(norm(m_key), c)]
            assert u > 0 and m > 0
            rows.append({"pair": name, "U": u_key, "M": m_key, "cond": c, "q_U_C": u, "q_M_C": m, "ratio_M_over_U": m / u})
            per_pair[name] = max(per_pair.get(name, 0.0), m / u)
    rat = [r["ratio_M_over_U"] for r in rows]
    return {"pairs": len(pairs), "rows": rows, "ratio_min": min(rat), "ratio_median": statistics.median(rat),
            "ratio_max": max(rat), "pairs_with_ratio_above_1": sum(v > 1.0 for v in per_pair.values()),
            "largest_ratio_per_pair": dict(sorted(per_pair.items()))}


def main() -> int:
    s5a_pairs = [(p["pair"], p["U"], p["M"]) for p in json.loads((S5A / "pairs.json").read_text())]
    a = compare(s5a_pairs, largest_charges([S5A / "results.jsonl"]))
    dec = json.loads((S5P / "decision_s5p.json").read_text())
    assert dec["slots"]["form"] == "each"
    final = sorted({(r["U"], r["M"]) for r in dec["slots"]["rows"] if r["status"] == "chosen"})
    f = compare([(f"f{i:02d}", u, m) for i, (u, m) in enumerate(final)], largest_charges(RECORDS))
    out = {"s5a_pairs": dict(a, run=str(S5A.relative_to(ROOT))),
           "final_pairs": dict(f, run=str(S5P.relative_to(ROOT)), records=[str(x.relative_to(ROOT)) for x in RECORDS])}
    stamp = dt.datetime.now(dt.timezone(dt.timedelta(hours=9))).strftime("%Y%m%d_%H%M")
    od = RES / f"S5a_posthoc_dl_charge_{stamp}"
    od.mkdir(parents=True, exist_ok=False)
    (od / "dl_charge.json").write_text(json.dumps(out, indent=1) + "\n")
    for name, x in (("S5a pairs", a), ("final pairs", f)):
        print(name, x["pairs"], "ratio", round(x["ratio_min"], 3), round(x["ratio_median"], 3), round(x["ratio_max"], 3),
              "pairs above 1:", x["pairs_with_ratio_above_1"])
    print("wrote", od.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
