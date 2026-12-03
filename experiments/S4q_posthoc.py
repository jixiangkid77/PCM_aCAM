"""S4q, items computed after the run (not part of the frozen decisions).

Reads the stored S4q run and writes <run>/posthoc.json:
1. area_vs_I45: U and M areas of C and G against I45 per group at 0.2 and 0.3 LSB.
2. energy_cap: C, W14 nonlinear read, 0.2 LSB: the M candidates without the cap E'(M) <= E'(U), and the M
   selection with the cap scaled by 1.05 and 1.10.
3. remap_nonlinear: the remap rows' nonlinear columns at P != R use the linear-PCM coefficient of
   (delta_R - delta_P) (review A: up to 0.51 % of the encoded rms over six rows at tt and sf). The C and G
   selections of the nonlinear groups at 0.2 and 0.3 LSB are repeated with those errors scaled by 1 -/+ 0.0051.
   Worst-case energies that a new candidate needs are computed with the S4q energy code and stored in the output
   (not in energy.json); a Monte Carlo record that does not exist is replaced by the model (pass if the model minus
   0.8 pp for U, 0 for M, is at most 5 %) and listed. For each changed role, the unscaled error over limit of the
   new row shows how close the change is.

Usage (from the repository root): python3 experiments/S4q_posthoc.py --run results/S4q_<stamp>
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import S4q_noniso as M  # noqa: E402

SCALE = 0.0051
OFFSET = {"M": 0.0, "U": 0.008}


class Scaled(M.Selector):
    """Selector with the remap rows' nonlinear errors at P != R scaled by a factor."""

    def __init__(self, *a, factor: float = 1.0, **k):
        super().__init__(*a, **k)
        self.factor = factor
        self.stand_in: set = set()

    def emax(self, scn, col):
        ck = ("e", scn, col, self.factor)
        if ck not in self.cache:
            v = np.full(self.sp.n, -np.inf)
            remap = np.array([k[1] == "dac_remap" for k in self.sp.key_t])
            for tp, tr in self.ent[scn][0]:
                x = self.sp.err(tp, tr, col).copy()
                if tp != tr and (col == "e14_nl" or col.startswith("e15|")):
                    x = np.where(remap, x * self.factor, x)
                v = np.maximum(v, np.where(np.isfinite(x), x, np.inf))
            self.cache[ck] = v
        return self.cache[ck]

    def clip(self, i, scn, enc, fam, model_only):
        cs = self.cfg["clipping_signoff"]
        cv, progs = self.cvals(scn, enc)
        col = cv[:, i]
        if np.max(col) > cs["cutoff"][fam]:
            return "fail", [], {}
        band = sorted(((float(c), tg) for c, tg in zip(col, progs) if c > cs["band"][fam]),
                      key=lambda t: (-t[0], t[1]))
        used = {}
        hw = M.hw_of(self.sp.key_t[i])
        for c, tg in band:
            st, jobs, share = M.mc_point(self.store, hw, tg, M.TOP[enc], self.n0, self.n1, self.part)
            if st == "pending":
                self.stand_in.add((M.cell_name(hw), tg, round(c, 4)))
                st = "pass" if c - OFFSET[fam] <= cs["limit"] else "fail"
            used[tg] = {"model": c, "share": share, "result": st}
            if st == "fail":
                return "fail", [], used
        return "pass", [], used


def add_energies(sp, store, need, computed):
    """Worst-case energies of new candidates (S4q energy code), kept in the store and in `computed`."""
    for i, tgs in need:
        key = sp.key_t[i]
        fam, node, d, k, inv, w, l = key
        recs = {tg: {"inv": inv, "k": k, "w": w, "l": l, "d_v": d, "node": node,
                     "energy_fJ": float(sp.iso[tg]["energy_fJ"][i]),
                     "v_sp_UINV": float(sp.iso[tg]["v_sp_UINV"][i])} for tg in tgs}
        r = M.energy_job({"ks": sp.keys[i], "recs": recs})
        for tg, v in r["e2"].items():
            store.e2[(key, tg)] = float(v)
            computed.setdefault(sp.keys[i], {})[tg] = float(v)


def select_full(sel, sp, store, scn, g, computed):
    for _ in range(50):
        x = sel.select(scn, g)
        if x["status"] != "pending" or not x.get("need_e2"):
            return x
        add_energies(sp, store, x["need_e2"], computed)
    return x


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = M.ROOT / args.run
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = M.load_all()
    plan = json.loads((run / "plan.json").read_text())
    tags25 = M.J.all_tags(jcfg)
    guard = json.loads((M.ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    sp = M.Spaces(run, plan, M.J.nl_grid(jcfg))
    groups = {g["name"]: g for g in M.group_defs(cfg, jcfg)}
    sel_frozen = {(x["scenario"], x["group"]): x for x in json.loads((run / "selections.json").read_text())
                  ["selections"] if not x["model_only"]}
    out = {"note": "computed after the run; not part of the frozen decisions", "sha256": M.hashes(cfg)}

    # 1. areas of C and G against I45
    rows = []
    for gname, g in groups.items():
        if g["target_lsb"] == 0.1:
            continue
        i45 = sel_frozen[("I45", gname)]
        for scn in ("C", "G"):
            x = sel_frozen[(scn, gname)]
            rows.append({"scenario": scn, "group": gname, "U_over_I45": x["U"]["area"] / i45["U"]["area"],
                         "M_over_I45": x["M"]["area"] / i45["M"]["area"], "ratio": x["ratio_M"],
                         "ratio_I45": i45["ratio_M"]})
    summ = {}
    for scn in ("C", "G"):
        r = [x for x in rows if x["scenario"] == scn]
        summ[scn] = {"U_over_I45": [min(x["U_over_I45"] for x in r), max(x["U_over_I45"] for x in r)],
                     "M_over_I45": [min(x["M_over_I45"] for x in r), max(x["M_over_I45"] for x in r)],
                     "groups_ratio_above_I45": sum(x["ratio"] > x["ratio_I45"] + 1e-12 for x in r),
                     "groups": len(r)}
    out["area_vs_I45"] = {"rows": rows, "summary": summ}
    print("area_vs_I45", json.dumps(summ), flush=True)

    # 2. energy cap of C, W14 nonlinear, 0.2 LSB
    store = M.Store(cfg, run, tags25)
    sel = M.Selector(cfg, plan, sp, store, tags25, guard, False)
    g = groups["W14|nonlinear|0.2"]
    x = sel_frozen[("C", g["name"])]
    u_e2 = x["U"]["e2_wc"]
    em = sel.emax("C", g["col"])
    lim = g["target_lsb"] * sel.node_guard
    cv, _ = sel.cvals("C", g["enc"])
    cmax = np.max(cv, axis=0)
    ok = sel.feasible("C") & (sel.fam == "M") & (em <= lim) & (cmax <= cfg["clipping_signoff"]["cutoff"]["M"])
    cand = sorted(np.nonzero(ok)[0], key=lambda i: (sp.area[i], sp.keys[i]))
    no_cap, capped, pending = [], {}, {}
    for i in cand:
        e2 = sel.e2_wc(i, "C")
        st, jobs, used = sel.clip(i, "C", g["enc"], "M", False)
        rec = {"ks": sp.keys[i], "area": float(sp.area[i]), "e2_wc": e2, "e_over_limit": float(em[i] / lim[i]),
               "clip_signoff": st}
        if len(no_cap) < 8:
            no_cap.append(rec)
        for fac in (1.05, 1.10):
            if fac in capped or e2 is None or e2 > fac * u_e2:
                continue
            if st == "pass":
                capped[fac] = dict(rec, cap=fac * u_e2, ratio=float(sp.area[i]) / x["U"]["area"],
                                   smaller_rows_without_records=pending.get(fac, []))
            elif st == "pending":
                pending.setdefault(fac, []).append(sp.keys[i])
        if len(no_cap) >= 8 and len(capped) == 2:
            break
    out["energy_cap"] = {"group": "C|W14|nonlinear|0.2", "U": x["U"]["ks"], "U_e2": u_e2, "U_area": x["U"]["area"],
                         "M": x["M"]["ks"], "M_area": x["M"]["area"], "M_e2": x["M"]["e2_wc"],
                         "candidates_without_cap": no_cap,
                         "cap_x1.05": capped.get(1.05), "cap_x1.10": capped.get(1.10)}
    print("energy_cap", json.dumps({k: (v["ks"], round(v["ratio"], 3)) for k, v in
                                    (("1.05", capped.get(1.05)), ("1.10", capped.get(1.10))) if v}), flush=True)

    # 3. remap nonlinear coefficient: scaled selections
    res = {}
    nl_groups = [gg for gg in groups.values() if gg["read"] != "linear" and gg["target_lsb"] in (0.2, 0.3)]
    for fac in (1 - SCALE, 1 + SCALE):
        store_f = M.Store(cfg, run, tags25)
        sel_f = Scaled(cfg, plan, sp, store_f, tags25, guard, False, factor=fac)
        computed: dict = {}
        changes = []
        for scn in ("C", "G"):
            for gg in nl_groups:
                y = select_full(sel_f, sp, store_f, scn, gg, computed)
                b = sel_frozen[(scn, gg["name"])]
                if y["status"] != "decided":
                    changes.append({"scenario": scn, "group": gg["name"], "status": y["status"]})
                    continue
                for d in ("U", "M"):
                    if y[d]["ks"] != b[d]["ks"]:
                        i = sp.keys.index(y[d]["ks"])
                        f_lim = (1.10 if d == "U" else 1.0) * gg["target_lsb"] * sel_f.node_guard[i]
                        unscaled = float(M.Selector.emax(sel_f, scn, gg["col"])[i] / f_lim)
                        changes.append({"scenario": scn, "group": gg["name"], "designer": d,
                                        "frozen": b[d]["ks"], "frozen_area": b[d]["area"],
                                        "scaled": y[d]["ks"], "scaled_area": y[d]["area"],
                                        "scaled_row_e_over_limit_unscaled": unscaled,
                                        "ratio_frozen": b["ratio_M"], "ratio_scaled": y["ratio_M"]})
        res[f"{fac:.4f}"] = {"changes": changes, "new_energies": computed,
                             "monte_carlo_replaced_by_model": sorted(sel_f.stand_in)}
        print(f"remap_nonlinear x{fac:.4f}: {len(changes)} changed roles or groups; energies of {len(computed)} new "
              f"rows; model in place of {len(sel_f.stand_in)} Monte Carlo cell-points", flush=True)
    out["remap_nonlinear"] = res
    (run / "posthoc.json").write_text(json.dumps(M.s4.clean(out), indent=1, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
