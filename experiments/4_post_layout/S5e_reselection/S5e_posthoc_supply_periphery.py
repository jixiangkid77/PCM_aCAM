"""S5e post hoc: how much periphery of its own may the supply node have?

The S5e array cost counts the look-up table of the input remap and 0 for the supply node, whose adjustable
divider supplies (V_SL = V_sw + D / a_hat on both branch types) are not sized. This script charges every
supply-node design an area P_s per array (one set of adjustable supplies serves the whole array, also when the
input remap would need one table per feature column), repeats the S5e array choice otherwise unchanged
(U* = cheapest baseline, M* = cheapest co-design against U*), and reports:
  - the number of groups with r_eff <= 0.80 per scenario, table bound and dataset on a grid of P_s;
  - for every choice with r_eff <= 0.80 and both U* and M* at the supply node at P_s = 0, the P_s at which that
    pair itself reaches 0.80, P* = 5 N (0.8 A_U - A_M) (the choice may move to the input remap before that).
Step 0 repeats the stored choices of decision.json at P_s = 0 and stops on any difference.
No new evaluation; writes results/S5e_20261209_1410/posthoc_supply_periphery.json.

    python experiments/S5e_posthoc_supply_periphery.py
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.argv = sys.argv[:1]

import S5e_reselect as R  # noqa: E402

from pcm_acam.io_utils import now_jst, write_json  # noqa: E402

RUN = ROOT / "results" / "S5e_20261209_1410"
GRID = [0.0, 500.0, 1000.0, 2000.0, 5000.0, 10000.0, 15000.0, 20000.0, 30000.0, 40000.0, R.LUT_UM2, 75000.0,
        100000.0]


def main() -> int:
    sel = json.loads((RUN / "selections.json").read_text())
    dec = json.loads((RUN / "decision.json").read_text())
    area = {ks: c["area_um2"] for ks, c in R.Layouts(RUN).idx.items()}
    ds = R.datasets()
    stored = {(g["scenario"], g["group"], c["dataset"], c["bound"]): c for g in dec["groups"] for c in g["choices"]}

    def choose(x, d, copies, p_s):
        us = {n: u for n, u in x["U"].items() if R.is_rec(u) and u.get("status") != "unbuildable"}

        def cost(ks):
            return d["cells"] * area[ks] + (copies * R.LUT_UM2 if ks.split("|")[1] == "dac_remap" else p_s)
        if not us:
            return None
        un = min(us, key=lambda n: (cost(us[n]["ks"]), n))
        u = us[un]
        ms = {n: x["M"].get(f"{un}>{n}") for n in R.CFG["nodes"]}
        ms = {n: m for n, m in ms.items() if R.is_rec(m)}
        if not ms:
            return None
        mn = min(ms, key=lambda n: (cost(ms[n]["ks"]), n))
        m = ms[mn]
        return {"U": u["ks"], "U_node": un, "M": m["ks"], "M_node": mn,
                "r_eff": cost(m["ks"]) / cost(u["ks"]), "r_cell": area[m["ks"]] / area[u["ks"]]}

    bounds = lambda d: (("shared", 1), ("per_feature_column", d["features"]))
    n, dev = 0, 0.0
    for x in sel["selections"]:
        for d in ds:
            for b, copies in bounds(d):
                c = choose(x, d, copies, 0.0)
                s = stored[(x["scenario"], x["group"], d["dataset"], b)]
                if (c["U"], c["M"], c["U_node"], c["M_node"]) != (s["U"], s["M"], s["U_node"], s["M_node"]):
                    raise SystemExit(f"step 0: choice differs from decision.json: {x['scenario']} {x['group']} "
                                     f"{d['dataset']} {b}")
                dev = max(dev, abs(c["r_eff"] - s["r_eff"]))
                n += 1
    counts = {}
    for sc in ("C", "G"):
        for b in ("shared", "per_feature_column"):
            counts[f"{sc}|{b}"] = [
                {"p_s_um2": p, **{d["dataset"]: sum(
                    1 for x in sel["selections"] if x["scenario"] == sc
                    for c in [choose(x, d, 1 if b == "shared" else d["features"], p)] if c and c["r_eff"] <= 0.80)
                    for d in ds}} for p in GRID]
    pairs = []
    for x in sel["selections"]:
        for d in ds:
            for b, copies in bounds(d):
                c = choose(x, d, copies, 0.0)
                if c and c["U_node"] == "supply" and c["M_node"] == "supply" and c["r_eff"] <= 0.80:
                    pairs.append({"scenario": x["scenario"], "group": x["group"], "dataset": d["dataset"], "bound": b,
                                  "N": d["cells"], "U": c["U"], "M": c["M"], "A_U_um2": area[c["U"]],
                                  "A_M_um2": area[c["M"]], "r_cell": c["r_cell"],
                                  "p_star_um2": 5.0 * d["cells"] * (0.8 * area[c["U"]] - area[c["M"]])})
    out = {"what": __doc__.split("\n\n")[0], "run": str(RUN.relative_to(ROOT)), "date": now_jst().isoformat(timespec="seconds"),
           "step0": {"choices": n, "max_abs_r_eff_dev": dev}, "grid_um2": GRID,
           "datasets": ds, "counts_r_eff_le_0.80": counts, "supply_pairs_p_star": pairs,
           "notes": ["P_s is one copy per array for both table bounds.",
                     "The counts need not fall monotonically with P_s: a larger P_s can move U* to the input remap, "
                     "and M* is then chosen among the co-designs against that baseline."]}
    write_json(RUN / "posthoc_supply_periphery.json", out, indent=1)
    print(f"step 0: {n} choices repeated, max |r_eff dev| {dev:.1e}")
    for k, rows in counts.items():
        print(k, [(int(r['p_s_um2']), [r[d['dataset']] for d in ds]) for r in rows])
    return 0


if __name__ == "__main__":
    sys.exit(main())
