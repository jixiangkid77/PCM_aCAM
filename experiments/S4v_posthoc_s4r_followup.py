"""S4v post hoc: the S4r follow-up cells of G W14|nonlinear|0.2 over the drift range.

S4r replaced the S4q selection of G W14|nonlinear|0.2 (its U exceeded the limit in device pools) by a follow-up U and M;
S4s laid out those cells. S4v Part A covered the S4q selections only. This script evaluates the two follow-up cells
with the S4v range job (same grid, all 15 combos, all nine G pairs) and writes
results/S4v_20261208_1431/posthoc_s4r_followup.json.

    python experiments/S4v_posthoc_s4r_followup.py
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402
import S4v_drift_range as V  # noqa: E402

from pcm_acam.io_utils import now_jst, write_json  # noqa: E402

RUN = ROOT / "results" / "S4v_20261208_1431"
CELLS = {"U": ("U|dac_remap|0.15|80|INV_Sn8|3.7566|1.3416", 1.10), "M": ("M|dac_remap|0.15|4|INV_Sn2|0.84|4", 1.0)}
GROUP = "W14|nonlinear|0.2"


def main() -> int:
    cfg_q, jcfg, *_ = S.load_all()
    q_run = ROOT / "results" / "S4q_20261202_2158"
    plan = json.loads((q_run / "plan.json").read_text())
    tags25 = S.J.all_tags(jcfg)
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    ent = S.scenario_entries(cfg_q, plan, "G", tags25)[0]
    g = next(x for x in S.group_defs(cfg_q, jcfg) if x["name"] == GROUP)
    rng = V.Range(RUN / "posthoc_s4r_followup", base, cfg_q, plan)
    need = {ks: set(ent) for ks, _ in CELLS.values()}
    jobs = rng.jobs_for(need)
    with ProcessPoolExecutor(max_workers=2) as ex:
        for r_ in ex.map(V.range_job, jobs):
            rng.add(r_)
    out = {"start_jst": now_jst().isoformat(timespec="seconds"), "group": f"G|{GROUP}", "col": g["col"], "cells": {}}
    worst_1y = 0.0
    for des, (ks, fac) in CELLS.items():
        i = base.keys.index(ks)
        lim = fac * g["target_lsb"] * float(guard_of(base, i, cfg_q, guard))
        m, pr, a_ = rng.role_max(ks, ent, g["col"], 0)
        e1 = rng.role_max(ks, ent, g["col"], 2)[0]
        e1y = rng.role_max(ks, ent, g["col"], 3)[0]
        # R1v-like check: at a(1y) the stored S4q space values
        for tp, tr in ent:
            s = float(base.err(tp, tr, g["col"])[i])
            worst_1y = max(worst_1y, abs(rng.vals[ks][f"{tp}>{tr}"][g["col"]][3] - s) / max(abs(s), 1e-300))
        out["cells"][des] = {"ks": ks, "limit_lsb": lim, "range_over_limit": m / lim, "pair": list(pr), "a": a_,
                             "a1_over_limit": e1 / lim, "a1y_over_limit": e1y / lim}
    out["a1y_reproduces_s4q_rel"] = worst_1y
    write_json(RUN / "posthoc_s4r_followup.json", S.s4.clean(out), indent=1)
    print(json.dumps(out, indent=1))
    return 0


def guard_of(base, i, cfg_q, guard):
    node = base.key_t[i][1]
    return guard[node]


if __name__ == "__main__":
    sys.exit(main())
