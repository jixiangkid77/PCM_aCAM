"""S4w post hoc: the S4u Part B lower bounds of the pending groups over the drift range.

S4u Part B left 28 of the 48 groups at 0.2-0.3 LSB pending; for each, the co-design cell that S4t selected
(S4t post hoc, posthoc_isoarea.json, M_best) gave a lower bound of the tolerated sigma_max within U0's area.
This script recomputes sigma_max of M_best and of U_star (or U0) with the range error of S4v instead of the error at
a(1y), from the stored range values of S4v and S4w (no new evaluation; a row without stored values is reported),
and writes results/S4w_20261208_1921/posthoc_s4u_bounds.json.

    python experiments/S4w_posthoc_s4u_bounds.py
"""
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402
import S4t_pcm_temperature as T  # noqa: E402

from pcm_acam.io_utils import now_jst, write_json  # noqa: E402

V_RUN = ROOT / "results" / "S4v_20261208_1431"
W_RUN = ROOT / "results" / "S4w_20261208_1921"


def sigma_max(vals, ks, ent, col, lim, unit, idx):
    v = vals.get(ks)
    if v is None:
        return None
    s = math.inf
    for tp, tr in ent:
        r = v.get(f"{tp}>{tr}")
        if r is None:
            return None
        e = r[col][idx]
        t = unit.term(tp, tr, col)
        if t == 0.0:
            s_ = math.inf if e <= lim * (1 + 1e-12) else -math.inf
        else:
            s_ = math.sqrt(max(lim * lim - e * e, 0.0)) / t if e < lim else 0.0
        s = min(s, s_)
    return s


def main() -> int:
    cfg_q, jcfg, *_ = S.load_all()
    q_run = ROOT / "results" / "S4q_20261202_2158"
    plan = json.loads((q_run / "plan.json").read_text())
    tags25 = S.J.all_tags(jcfg)
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    pt = json.loads((ROOT / "experiments" / "S4t_config.json").read_text())["pcm_temperature"]
    unit = T.PCMSpaces(base, 1.0, pt)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    groups = {g["name"]: g for g in S.group_defs(cfg_q, jcfg)}
    vals = {}
    for p in (V_RUN, W_RUN):
        for ks, v in json.loads((p / "range.json").read_text())["vals"].items():
            vals.setdefault(ks, {}).update(v)
    iso = {f"{r['scenario']}|{r['group']}": r for r in
           json.loads((ROOT / "results" / "S4t_20261207_0611" / "posthoc_isoarea.json").read_text())["rows"]}
    pb = json.loads((ROOT / "results" / "S4u_20261207_1911" / "part_b.json").read_text())["results"]
    rows, missing = [], []
    for k_, r in pb.items():
        tg = r["group"].split("|")[-1]
        if tg not in ("0.2", "0.3") or isinstance(r.get("M_star"), dict):
            continue
        g = groups[r["group"]]
        ent = S.scenario_entries(cfg_q, plan, r["scenario"], tags25)[0]
        m = iso[k_]["M_best"]
        u = r["U_star"] if isinstance(r.get("U_star"), dict) else {"ks": r["U0"] if isinstance(r["U0"], str)
                                                                    else r["U0"]["ks"]}
        out = {"scenario": r["scenario"], "group": r["group"], "M_best": m["ks"], "U_star": u["ks"]}
        for name, ks, fac in (("M", m["ks"], 1.0), ("U", u["ks"], 1.10)):
            i = base.keys.index(ks)
            lim = fac * g["target_lsb"] * guard[base.key_t[i][1]]
            s_rng = sigma_max(vals, ks, ent, g["col"], lim, unit, 0)
            s_1y = sigma_max(vals, ks, ent, g["col"], lim, unit, 3)
            if s_rng is None:
                missing.append(f"{k_} {name} {ks}")
            out[f"{name}_sigma_max_range_meV"] = s_rng
            out[f"{name}_sigma_max_1y_meV"] = s_1y
        if out["M_sigma_max_range_meV"] is not None and out["U_sigma_max_range_meV"]:
            out["ratio_range"] = out["M_sigma_max_range_meV"] / out["U_sigma_max_range_meV"]
        rows.append(out)
    ratios = [r["ratio_range"] for r in rows if r.get("ratio_range") is not None]
    res = {"start_jst": now_jst().isoformat(timespec="seconds"), "groups": len(rows), "missing": missing,
           "ratio_range_min": min(ratios) if ratios else None, "ratio_range_max": max(ratios) if ratios else None,
           "groups_M_above_U": sum(1 for x in ratios if x > 1.0), "rows": rows}
    write_json(W_RUN / "posthoc_s4u_bounds.json", S.s4.clean(res), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
