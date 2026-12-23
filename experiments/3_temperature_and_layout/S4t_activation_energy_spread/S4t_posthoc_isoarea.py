"""S4t, post hoc (not part of the plan): tolerance to the PCM activation-energy spread at equal area.

For every C and G group, the baseline of record U0 (S4t at sigma 0, equal to S4q) sets an area A_U0 and an energy
E'_U0. Among the co-design cells that S4t selected at any sigma (all with the S4q clipping rule, Monte Carlo where
needed) and that fit in A_U0 and E'_U0, the one that tolerates the largest spread is taken. The tolerance of a
cell is continuous:
    sigma_max = min over the scenario's error pairs of sqrt(limit^2 - e_p^2) / t_p,
with e_p the stored CMOS error at pair p and t_p the PCM term per meV (zero at equal temperatures, where e_p must
meet the limit). U0 is evaluated the same way at its own limit (1.10 g r*) and at the co-design limit (g r*).
The spread is converted to the largest difference between programming and read temperature around 27 C at the
literature spread of 15 meV; the CMOS errors are kept at the grid's temperatures (larger than at a small span),
so these spans are lower bounds.

    python experiments/S4t_posthoc_isoarea.py --run results/S4t_20261207_0611

Writes posthoc_isoarea.json into the run folder.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402
import S4t_pcm_temperature as T  # noqa: E402

from pcm_acam.io_utils import write_json  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    cfg = T.load_cfg()
    cfg_q, jcfg, *_ = S.load_all()
    q_run = ROOT / cfg["reuse"]["s4q_run"]
    plan = json.loads((q_run / "plan.json").read_text())
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    store = T.Store(cfg_q, run, tags25, q_run)
    pt = cfg["pcm_temperature"]
    unit = T.PCMSpaces(base, 1.0, pt)                      # PCM term per meV
    sel = S.Selector(cfg_q, plan, base, store, tags25, guard, False)
    groups = {g["name"]: g for g in S.group_defs(cfg_q, jcfg)}
    sels = json.loads((run / "selections.json").read_text())["sigmas"]
    k, off = pt["k_eV_per_K"], pt["kelvin_offset"]

    def sig_max(i: int, scn: str, col: str, lim: float):
        worst, arg = math.inf, None
        for tp, tr in sel.ent[scn][0]:
            e = float(base.err(tp, tr, col)[i])
            t = unit.term(tp, tr, col)
            if t == 0.0:
                if e > lim * (1 + 1e-12):
                    return 0.0, [tp, tr]
                continue
            s = math.sqrt(max(lim * lim - e * e, 0.0)) / t
            if s < worst:
                worst, arg = s, [tp, tr]
        return worst, arg

    def span_K(scn: str, sigma_meV: float, pair):
        tp_c, tr_c = unit.temp(pair[0]), unit.temp(pair[1])
        d = abs(1 / (tr_c + off) - 1 / (tp_c + off)) * sigma_meV / 15.0
        t0 = 27 + off
        return {"cold": round(t0 - 1 / (1 / t0 + d), 2), "hot": round(1 / (1 / t0 - d) - t0, 2)}

    rows = []
    for scn in ("C", "G"):
        for gname, g in groups.items():
            r0 = [x for s in sels if s["sigma_Ea_meV"] == 0 for x in s["selections"]
                  if x["scenario"] == scn and x["group"] == gname and not x.get("model_only")]
            if not r0 or not (r0[0].get("U") and r0[0].get("M")):
                continue
            u0 = r0[0]["U"]["ks"]
            iu = base.keys.index(u0)
            a_u0 = float(base.area[iu])
            e_u0 = sel.e2_wc(iu, scn)
            cands = set()
            for s in sels:
                for x in s["selections"]:
                    if x["scenario"] == scn and x["group"] == gname and not x.get("model_only"):
                        for des in ("M", "Mplus"):
                            if x.get(des):
                                cands.add(x[des]["ks"])
            best, missing_e = None, []
            for ks in sorted(cands):
                i = base.keys.index(ks)
                if base.area[i] > a_u0 + 1e-12:
                    continue
                e_i = sel.e2_wc(i, scn)
                if e_i is None:
                    missing_e.append(ks)
                    continue
                if e_u0 is not None and e_i > e_u0 * (1 + 1e-12):
                    continue
                lim = g["target_lsb"] * sel.node_guard[i]
                sm, pr = sig_max(i, scn, g["col"], lim)
                if best is None or sm > best["sigma_max_meV"]:
                    best = {"ks": ks, "area": float(base.area[i]), "E2_fJ": e_i, "sigma_max_meV": sm, "pair": pr}
            lim_u = g["target_lsb"] * sel.node_guard[iu]
            su_own, pu_own = sig_max(iu, scn, g["col"], 1.10 * lim_u)
            su_m, pu_m = sig_max(iu, scn, g["col"], lim_u)
            row = {"scenario": scn, "group": gname, "U0": u0, "A_U0": a_u0, "E2_U0_fJ": e_u0,
                   "U0_sigma_max_own_limit_meV": su_own, "U0_pair": pu_own,
                   "U0_sigma_max_codesign_limit_meV": su_m, "M_best": best, "M_missing_energy": missing_e}
            if best:
                row["ratio_sigma"] = best["sigma_max_meV"] / su_own if su_own > 0 else None
                row["span_K_at_15meV_M"] = span_K(scn, best["sigma_max_meV"], best["pair"])
                row["span_K_at_15meV_U0"] = span_K(scn, su_own, pu_own) if pu_own else None
            rows.append(row)
            print(f"{scn} {gname}: U0 {a_u0:.2f} um2 sigma {su_own:.3f} meV (at g r*: {su_m:.3f}); "
                  + (f"M {best['area']:.2f} um2 sigma {best['sigma_max_meV']:.3f} meV" if best else "no M"))
    write_json(run / "posthoc_isoarea.json", S.s4.clean({"note": "post hoc, not part of the S4t plan", "rows": rows}),
               indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
