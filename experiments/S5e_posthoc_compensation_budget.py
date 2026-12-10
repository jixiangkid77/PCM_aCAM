"""S5e post hoc: the chosen cells against the S1 compensation budget (a lower bound).

S1 (results/S1_20261129_2215) defined the errors of the drift compensation itself: the replica estimate of the
drift factor (e_rep), the data-line DAC (e_DL) and, at the supply node only, the supply-line DAC (e_SL), with the
design rule e_cell <= g * sqrt(L^2 - e_add^2), e_add = sqrt(e_rep^2 + e_DL^2 + e_SL^2), L = (1.10) r*, g the node
guard. The S4q, S4v and S5e sign-offs use e_cell only. This script applies the S1 rule, with the S1 reference
setting (1024 replicas, supply-line DAC 10 bits full scale 1.8 V) and e_DL set to 0, to every cell record that the
S5e array choice uses. With e_DL = 0 and the stored range values at only two drift factors, the count of records
that exceed is a lower bound:
  - at a(1y): the stored error of the binding pair at a(1y), with e_rep(1 y) and e_SL(a(1y));
  - at the drift factor of the range maximum: the stored maximum, with e_add = 0 if that factor is 1 (programming
    is a grid point of the supply DAC and the replica error is 0) and the a(1y) terms if it is a(1y).
No new evaluation; writes results/S5e_20261209_1410/posthoc_compensation_budget.json.

    python experiments/S5e_posthoc_compensation_budget.py
"""
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.argv = sys.argv[:1]

import S1_budget as B  # noqa: E402

from pcm_acam.io_utils import now_jst, write_json  # noqa: E402

RUN = ROOT / "results" / "S5e_20261209_1410"
S1_RUN = ROOT / "results" / "S1_20261129_2215"
RANGE_RUNS = (ROOT / "results" / "S4v_20261208_1431", ROOT / "results" / "S4w_20261208_1921", RUN)


def col_of(group: str) -> str:
    enc, read, _ = group.split("|")
    if enc == "W14":
        return "e14" if read == "linear" else "e14_nl"
    return "e15" if read == "linear" else f"e15|{read}"


def main() -> int:
    s1cfg = json.loads((ROOT / "experiments" / "S1_config.json").read_text())
    ref = s1cfg["reference_setting"]
    guard = json.loads((ROOT / "experiments" / "S4_config.json").read_text())["cell_model"]["guards"]
    m, _, _ = B.tt_model(lambda *a, **k: None)
    rep = json.loads((S1_RUN / "replica.json").read_text())
    q = {x["N"]: x["q_rms_ainf_over_ahat_minus_1"] for x in rep["per_N"]}
    e_rep = B.e_replica(q[ref["replicas"]], np.asarray(rep["m2_all_us2"], float), m.dg)
    a1y = m.a["1y"]

    vals, conflicts = {}, []
    for r in RANGE_RUNS:
        for ks, d in json.loads((r / "range.json").read_text())["vals"].items():
            for pr, cols in d.items():
                old = vals.setdefault(ks, {}).get(pr)
                if old is not None and old != cols:
                    conflicts.append(f"{ks} {pr} {r.name}")
                vals[ks].setdefault(pr, cols)

    dec = json.loads((RUN / "decision.json").read_text())
    recs = {}
    for g in dec["groups"]:
        for c in g["choices"]:
            for role in ("U", "M"):
                node = c[f"{role}_node"]
                rec = g["U"][node] if role == "U" else g["M"][f"{c['U_node']}>{node}"]
                recs[(g["scenario"], g["group"], role, rec["ks"])] = rec
    rows = []
    for (scn, grp, role, ks), rec in sorted(recs.items()):
        node, d_v = ks.split("|")[1], float(ks.split("|")[2])
        gd = guard[node]
        lim0 = rec["limit_lsb"] / gd
        pr = f"{rec['range_pair'][0]}>{rec['range_pair'][1]}"
        stored = vals[ks][pr][col_of(grp)]
        e_max, a_max, e_1y = rec["range_over_limit"] * rec["limit_lsb"], rec["range_a"], stored[3]
        if abs(stored[0] - e_max) > 1e-12 * max(1.0, e_max) or abs(stored[1] - a_max) > 1e-12:
            raise SystemExit(f"stored range value differs from the record: {scn} {grp} {role} {ks}")
        e_sl = B.e_sl(ref["sl_bits"], d_v, a1y, m.g_lo, m.dg) if node == "supply" else 0.0

        def ratio(e, add):
            return e / (gd * B.budget_limit(lim0, add)) if add < lim0 else math.inf
        add_1y = math.hypot(e_rep, e_sl)
        pts = {"a1y": ratio(e_1y, add_1y)}
        if abs(a_max - 1.0) < 1e-12:
            pts["a_max=1"] = ratio(e_max, 0.0)
        elif abs(a_max - a1y) < 1e-12:
            pts["a_max=a1y"] = ratio(e_max, add_1y)
        else:
            pts["a_max"] = ratio(e_max, 0.0)
        rows.append({"scenario": scn, "group": grp, "role": role, "ks": ks, "node": node, "limit_lsb": rec["limit_lsb"],
                     "guard": gd, "range_over_limit": rec["range_over_limit"], "range_a": a_max, "pair": pr,
                     "e_1y_pair": e_1y, "e_rep": e_rep, "e_sl": e_sl, "ratio_points": pts,
                     "ratio_lower_bound": max(pts.values()),
                     "ratio_sl_only": max(ratio(e_1y, e_sl), ratio(e_max, e_sl if abs(a_max - a1y) < 1e-12 else 0.0))})
    over = [r for r in rows if r["ratio_lower_bound"] > 1.0]
    over_sl = [r for r in rows if r["ratio_sl_only"] > 1.0]
    summary = {"records": len(rows), "by_role_node": dict(Counter(f"{r['role']}|{r['node']}" for r in rows)),
               "exceed_lower_bound": len(over), "exceed_by_role_node": dict(Counter(f"{r['role']}|{r['node']}" for r in over)),
               "exceed_with_e_sl_only": len(over_sl),
               "groups_with_an_exceeding_record": sorted({f"{r['scenario']} {r['group']}" for r in over}),
               "e_rep_1y_lsb": e_rep, "e_sl_values_lsb": sorted({round(r["e_sl"], 6) for r in rows if r["e_sl"] > 0}),
               "range_conflicts": conflicts}
    out = {"what": __doc__.split("\n\n")[0], "date": now_jst().isoformat(timespec="seconds"),
           "setting": {"replicas": ref["replicas"], "sl_bits": ref["sl_bits"], "e_dl": 0.0, "a1y": a1y,
                       "g_lo_us": m.g_lo, "dg_us": m.dg},
           "summary": summary, "records": rows}
    write_json(RUN / "posthoc_compensation_budget.json", out, indent=1)
    print(json.dumps(summary, indent=1)[:3000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
