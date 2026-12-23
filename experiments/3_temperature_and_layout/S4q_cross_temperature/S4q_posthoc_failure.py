"""S4q after the run: what limits the selections, and how the one failing group responds to the comparison rules
and to the accuracy of the model (not part of the frozen decisions).

Reads the stored S4q run and writes <run>/posthoc_failure.json:
1. failing_group: the group C, W14|nonlinear|0.2. For every row up to the area of the selected U and M, the reason
   it was not selected (error limit, clipping cutoff, energy cap, Monte Carlo); the Monte Carlo decisions on the path;
   the rows that miss the error limit by at most 5 %; the smallest M that meets the rules with the energy cap
   scaled by 1.00 ... 1.50; the selected rows' largest errors and clipping.
2. twin: the U candidates of C, W14|linear|0.2 at the input remap and at the supply node (area, energy).
3. limits: for every decided group of I45, C and G, the numbers of smaller U and M rows rejected by each rule, and
   the margins of the selected rows.
4. variants (every group of I45, C and G; the S4q rules otherwise unchanged):
     remap_only_U    the baseline may use only the input remap (the node of every co-design selection);
     U_factor_1.00   the baseline gets the co-design's error limit (no 10 % allowance);
     err_x1.024 / err_x0.989   every error scaled by the range of semi-exact Monte Carlo / law of the S4q review.
   A missing worst-case energy is computed with the S4q energy code and stored in the output (not in energy.json);
   a Monte Carlo record that does not exist is replaced by the model (U: model - 0.8 pp <= 5 %, M: model <= 5 %)
   and listed.
5. split: for the U and M of the level-14 nonlinear groups at 0.2 and 0.3 LSB in C and G (all at the input remap),
   the two-point mean square of each branch at the cell's binding pair and at the read point alone (isothermal),
   split into the divider-curve term and the switching-point term of S4q_law.remap_ms, and the residual.

Usage (from the repository root): python3 experiments/S4q_posthoc_failure.py --run results/S4q_<stamp>
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import S4q_noniso as M  # noqa: E402
import S4q_posthoc as PH  # noqa: E402

OFFSET = {"M": 0.0, "U": 0.008}
FAILING = ("C", "W14|nonlinear|0.2")
TWIN = ("C", "W14|linear|0.2")
CAP_FACTORS = (1.0, 1.01, 1.02, 1.03, 1.05, 1.06, 1.07, 1.08, 1.10, 1.15, 1.20, 1.30, 1.50)


class Variant(M.Selector):
    """S4q selection with a restricted baseline node, another baseline factor or scaled errors."""

    def __init__(self, *a, u_nodes=None, u_factor=1.10, err_scale=1.0, **k):
        super().__init__(*a, **k)
        self.u_nodes, self.u_factor, self.err_scale = u_nodes, u_factor, err_scale
        self.node = np.array([kk[1] for kk in self.sp.key_t])
        self.stand_in: set = set()

    def emax(self, scn, col):
        ck = ("ev", scn, col, self.err_scale)
        if ck not in self.cache:
            self.cache[ck] = M.Selector.emax(self, scn, col) * self.err_scale
        return self.cache[ck]

    def clip(self, i, scn, enc, fam, model_only):
        cs = self.cfg["clipping_signoff"]
        cv, progs = self.cvals(scn, enc)
        col = cv[:, i]
        if np.max(col) > cs["cutoff"][fam]:
            return "fail", [], {}
        band = sorted(((float(c), tg) for c, tg in zip(col, progs) if c > cs["band"][fam]), key=lambda t: (-t[0], t[1]))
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

    def select(self, scn, g, model_only=False):
        r, col, enc = g["target_lsb"], g["col"], g["enc"]
        cut = self.cfg["clipping_signoff"]["cutoff"]
        feas = self.feasible(scn)
        em = self.emax(scn, col)
        cv, _ = self.cvals(scn, enc)
        cmax = np.max(cv, axis=0)
        need_e2 = set()
        out = {"scenario": scn, "group": g["name"], "status": "pending"}

        def pool(fams):
            factor = np.where(self.fam == "U", self.u_factor, 1.0)
            lim = factor * r * self.node_guard
            ccut = np.array([cut[f] for f in self.fam])
            ok = feas & np.isin(self.fam, fams) & (em <= lim) & (cmax <= ccut)
            if self.u_nodes is not None:
                ok &= ~((self.fam == "U") & ~np.isin(self.node, list(self.u_nodes)))
            return sorted(np.nonzero(ok)[0], key=lambda i: (self.sp.area[i], self.sp.keys[i])), lim

        def search(fams, cap):
            idx, lim = pool(fams)
            j = 0
            while j < len(idx):
                a0 = self.sp.area[idx[j]]
                level = [i for i in idx[j:] if abs(self.sp.area[i] - a0) <= 1e-12]
                j += len(level)
                miss = {i: self.e2_missing(i, scn) for i in level}
                if any(miss.values()):
                    for i, m_ in miss.items():
                        if m_:
                            need_e2.add((i, tuple(m_)))
                    return "pending"
                passing = []
                for i in level:
                    e2 = self.e2_wc(i, scn)
                    if e2 > cap:
                        continue
                    st, _, used = self.clip(i, scn, enc, self.fam[i], False)
                    if st == "pass":
                        passing.append({"ks": self.sp.keys[i], "area": float(self.sp.area[i]), "e2_wc": e2,
                                        "e_over_limit": float(em[i] / lim[i]), "clip_model_max": float(cmax[i])})
                if passing:
                    return min(passing, key=lambda t: t["e2_wc"])
            return "none"

        u = search(["U"], math.inf)
        if u == "pending":
            return dict(out, need_e2=sorted(need_e2))
        if u == "none":
            return dict(out, status="no_U", U=None, M=None, need_e2=[])
        m_ = search(["M"], u["e2_wc"])
        if m_ == "pending":
            return dict(out, need_e2=sorted(need_e2))
        out.update({"status": "decided", "U": u, "M": None if m_ == "none" else m_, "need_e2": []})
        out["ratio_M"] = out["M"]["area"] / u["area"] if out["M"] else None
        return out


def mc_detail(sel, sp, store, i, scn, enc, fam, cs):
    cv, progs = sel.cvals(scn, enc)
    col = cv[:, i]
    if np.max(col) > cs["cutoff"][fam]:
        return {"status": "cutoff", "clip_model_max": float(np.max(col))}
    band = sorted(((float(c), tg) for c, tg in zip(col, progs) if c > cs["band"][fam]), key=lambda t: (-t[0], t[1]))
    pts = []
    for c, tg in band:
        st, _, share = M.mc_point(store, M.hw_of(sp.key_t[i]), tg, M.TOP[enc], sel.n0, sel.n1, sel.part)
        pts.append({"point": tg, "model": c, "result": st, "share": share})
        if st != "pass":
            return {"status": "mc_" + st, "clip_model_max": float(np.max(col)), "points": pts}
    return {"status": "pass", "clip_model_max": float(np.max(col)), "points": pts}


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
    frozen = {(x["scenario"], x["group"]): x for x in json.loads((run / "selections.json").read_text())
              ["selections"] if not x["model_only"]}
    cs = cfg["clipping_signoff"]
    store = M.Store(cfg, run, tags25)
    sel = M.Selector(cfg, plan, sp, store, tags25, guard, False)
    out = {"note": "computed after the run; not part of the frozen decisions", "sha256": M.hashes(cfg)}

    # 1. the failing group
    scn, gname = FAILING
    g, fz = groups[gname], frozen[FAILING]
    em = sel.emax(scn, g["col"])
    feas = sel.feasible(scn)
    fg = {"U": fz["U"], "M": fz["M"], "ratio": fz["ratio_M"]}
    for fam, factor, cap in (("U", 1.10, math.inf), ("M", 1.0, fz["U"]["e2_wc"])):
        a_max = fz[fam]["area"]
        idx = sorted(np.nonzero(feas & (sel.fam == fam) & (sp.area <= a_max + 1e-9))[0],
                     key=lambda i: (sp.area[i], sp.keys[i]))
        reasons, near, mc_dec, energy = {}, [], [], []
        for i in idx:
            lim = factor * g["target_lsb"] * sel.node_guard[i]
            e2 = sel.e2_wc(i, scn)
            row = {"ks": sp.keys[i], "area": float(sp.area[i]), "e_over_limit": float(em[i] / lim), "e2_wc": e2}
            if em[i] > lim:
                rs = "error"
                if em[i] / lim <= 1.05:
                    near.append(row)
            else:
                cl = mc_detail(sel, sp, store, i, scn, g["enc"], fam, cs)
                row["clip"] = cl
                if cl["status"] == "cutoff":
                    rs = "clip_cutoff"
                elif e2 is not None and e2 > cap:
                    rs = "energy"
                    energy.append(dict(row, e2_over_cap=e2 / cap))
                elif cl["status"] == "pass":
                    rs = "pass"
                else:
                    rs = cl["status"]
                    mc_dec.append(row)
            reasons[rs] = reasons.get(rs, 0) + 1
        fg[f"{fam}_rows_up_to_selected"] = {"n": len(idx), "reasons": reasons, "error_within_5pct": near,
                                            "mc_decisions": mc_dec,
                                            "energy_rejections": sorted(energy, key=lambda t: t["e2_over_cap"])}
        b = M.binding(sel, scn, g, fz[fam]["ks"], factor)
        i = sp.keys.index(fz[fam]["ks"])
        lim = factor * g["target_lsb"] * sel.node_guard[i]
        fg[f"{fam}_largest_errors"] = sorted(((float(sp.err(tp, tr, g["col"])[i]) / lim, tp, tr)
                                             for tp, tr in sel.ent[scn][0]), reverse=True)[:5]
        fg[f"{fam}_binding"] = b
    cv, _ = sel.cvals(scn, g["enc"])
    cmax = np.max(cv, axis=0)
    lim_m = g["target_lsb"] * sel.node_guard
    ok = feas & (sel.fam == "M") & (em <= lim_m) & (cmax <= cs["cutoff"]["M"])
    cand = sorted(np.nonzero(ok)[0], key=lambda i: (sp.area[i], sp.keys[i]))
    caps = {}
    for f in CAP_FACTORS:
        best = None
        for i in cand:
            e2 = sel.e2_wc(i, scn)
            if e2 is None or e2 > f * fz["U"]["e2_wc"]:
                continue
            st = mc_detail(sel, sp, store, i, scn, g["enc"], "M", cs)["status"]
            if st in ("pass", "mc_pending"):
                best = {"ks": sp.keys[i], "area": float(sp.area[i]), "e2_wc": e2, "ratio": float(sp.area[i]) /
                        fz["U"]["area"], "clip": st}
                break
        caps[f"{f:.2f}"] = best
    fg["smallest_M_vs_cap_factor"] = caps
    out["failing_group"] = fg
    print("failing group:", {k: (v["ks"], round(v["ratio"], 3)) if v else None for k, v in caps.items()}, flush=True)

    # 2. the linear-read twin: remap and supply baselines
    scn, gname = TWIN
    g = groups[gname]
    em = sel.emax(scn, g["col"])
    feas = sel.feasible(scn)
    tw = []
    for i in np.nonzero(feas & (sel.fam == "U"))[0]:
        lim = 1.10 * g["target_lsb"] * sel.node_guard[i]
        if em[i] <= lim and sp.area[i] <= 21.0:
            tw.append({"ks": sp.keys[i], "area": float(sp.area[i]), "e_over_limit": float(em[i] / lim),
                       "e2_wc": sel.e2_wc(i, scn),
                       "clip": mc_detail(sel, sp, store, i, scn, g["enc"], "U", cs)["status"]})
    out["twin"] = {"group": f"{TWIN[0]}|{TWIN[1]}", "U_candidates_up_to_21um2": sorted(tw, key=lambda t: t["area"]),
                   "frozen": {d: frozen[TWIN][d] for d in ("U", "M")}, "ratio": frozen[TWIN]["ratio_M"]}

    # 3. what limits each selection
    lims = []
    for (scn, gname), x in sorted(frozen.items()):
        if scn not in ("I45", "C", "G") or x["status"] != "decided":
            continue
        g = groups[gname]
        em = sel.emax(scn, g["col"])
        cv, _ = sel.cvals(scn, g["enc"])
        cmax = np.max(cv, axis=0)
        feas = sel.feasible(scn)
        rec = {"scenario": scn, "group": gname, "ratio": x["ratio_M"]}
        for fam, factor, cap in (("U", 1.10, math.inf), ("M", 1.0, x["U"]["e2_wc"])):
            y = x[fam]
            idx = np.nonzero(feas & (sel.fam == fam) & (sp.area < y["area"] - 1e-9))[0]
            lim = factor * g["target_lsb"] * sel.node_guard
            n_err = int(np.sum(em[idx] > lim[idx]))
            ok = idx[em[idx] <= lim[idx]]
            n_cut = int(np.sum(cmax[ok] > cs["cutoff"][fam]))
            n_en = n_mc = 0
            for i in ok[cmax[ok] <= cs["cutoff"][fam]]:
                e2 = sel.e2_wc(i, scn)
                if e2 is not None and e2 > cap:
                    n_en += 1
                elif sel.clip(i, scn, g["enc"], fam, False)[0] == "fail":
                    n_mc += 1
            i = sp.keys.index(y["ks"])
            rec[fam] = {"ks": y["ks"], "area": y["area"], "e_over_limit": float(em[i] / lim[i]),
                        "clip_model_max": float(cmax[i]), "e2": y["e2_wc"], "smaller_rows": int(len(idx)),
                        "rejected_error": n_err, "rejected_clip_cutoff": n_cut, "rejected_energy": n_en,
                        "rejected_mc": n_mc}
        lims.append(rec)
    out["limits"] = lims

    # 4. variants
    spec = {"remap_only_U": {"u_nodes": {"dac_remap"}}, "U_factor_1.00": {"u_factor": 1.0},
            "err_x1.024": {"err_scale": 1.024}, "err_x0.989": {"err_scale": 0.989}}
    computed: dict = {}
    var = {}
    for vname, kw in spec.items():
        vs = Variant(cfg, plan, sp, store, tags25, guard, False, **kw)
        rows = []
        for scn in ("I45", "C", "G"):
            for g in groups.values():
                y = PH.select_full(vs, sp, store, scn, g, computed)
                b = frozen[(scn, g["name"])]
                rows.append({"scenario": scn, "group": g["name"], "status": y["status"],
                             "U": (y.get("U") or {}).get("ks"), "U_area": (y.get("U") or {}).get("area"),
                             "U_e2": (y.get("U") or {}).get("e2_wc"), "M": (y.get("M") or {}).get("ks"),
                             "M_area": (y.get("M") or {}).get("area"), "M_e2": (y.get("M") or {}).get("e2_wc"),
                             "ratio": y.get("ratio_M"), "ratio_frozen": b.get("ratio_M")})
        summ = {}
        for scn in ("I45", "C", "G"):
            r23 = [x for x in rows if x["scenario"] == scn and float(x["group"].split("|")[2]) in (0.2, 0.3)]
            summ[scn] = {"groups": len(r23),
                         "ratio_le_0.80": sum(1 for x in r23 if x["ratio"] is not None and x["ratio"] <= 0.80),
                         "above_0.80": [(x["group"], x["ratio"]) for x in r23 if x["ratio"] is None or x["ratio"] > 0.80]}
        var[vname] = {"rows": rows, "summary": summ, "monte_carlo_replaced_by_model": sorted(vs.stand_in)}
        print(vname, json.dumps(summ), flush=True)
    var["new_energies"] = computed
    out["variants"] = var

    # 5. split of the two-point error of the level-14 nonlinear selections
    import S4q_law as L
    from pcm_acam.law_predict import eps_sensitivities
    from pcm_acam.spice_iv import MM_KEYS
    models = {}

    def model(tag):
        if tag not in models:
            models[tag] = M.J.model_at(jcfg, cfg4, e3b, p0cfg, M._nolog, tag)
        return models[tag]

    def split(ks, tp, tr, top):
        fam, node, d, k, inv, w, l = M.parse_ks(ks)
        mp, mr = model(tp), model(tr)
        a = mp.a["1y"]
        res_out = {}
        for side in ("L6T", "UINV"):
            g = mp.g_lo + L.THETA * mp.dg
            if side == "L6T":
                cp, cr = mp.lo_curves(w, l, k), mr.lo_curves(w, l, k)
                dvp, dvr = L.dvec_lower(mp.pd(k)), L.dvec_lower(mr.pd(k))
            else:
                cp, cr = mp.up_curves(w, l, inv, k), mr.up_curves(w, l, inv, k)
                dvp, dvr = L.dvec_upper(mp.ys(inv, k)), L.dvec_upper(mr.ys(inv, k))
            i_t = g * 1e-6 * d
            s_p, s_r = eps_sensitivities(cp, i_t), eps_sensitivities(cr, a * i_t)
            var_div = sum((np.asarray(s_r[kk]) - np.asarray(s_p[kk])) ** 2 for kk in MM_KEYS)
            c = (np.outer(np.asarray(s_r["lambda"]), dvr) - np.outer(np.asarray(s_p["lambda"]), dvp)
                 - ((dvr - dvp) / d)[None, :])
            f = (g / mp.dg) ** 2
            ms_div, ms_sw = f * var_div, f * np.sum(c * c, axis=1)
            res = np.zeros_like(g)
            if side == "UINV":
                res = L.residual_two_point(mp.lo_curves(w, l, k)[0], cp[0], mr.lo_curves(w, l, k)[0], cr[0], g,
                                           mp.g_lo, mp.dg, d, a, node, tp == tr) / L.LSB
            tot = ms_div + ms_sw + res * res
            sl = slice(0, top + 1)
            res_out[side] = {"e_lsb": float(L.LSB * np.sqrt(np.mean(tot[sl]))),
                             "share_divider": float(np.mean(ms_div[sl]) / np.mean(tot[sl])),
                             "share_switching_point": float(np.mean(ms_sw[sl]) / np.mean(tot[sl])),
                             "share_residual": float(np.mean((res * res)[sl]) / np.mean(tot[sl]))}
        return res_out

    sp_rows = []
    for scn in ("C", "G"):
        for gname in ("W14|nonlinear|0.2", "W14|nonlinear|0.3"):
            x = frozen[(scn, gname)]
            for des, fac in (("U", 1.10), ("M", 1.0)):
                b = M.binding(sel, scn, groups[gname], x[des]["ks"], fac)
                tp, tr = b["pair"]
                sp_rows.append({"scenario": scn, "group": gname, "designer": des, "ks": x[des]["ks"],
                                "pair": [tp, tr], "two_point": split(x[des]["ks"], tp, tr, 14),
                                "isothermal_at_read": split(x[des]["ks"], tr, tr, 14)})
                print("split", scn, gname, des, json.dumps({k_: round(v["e_lsb"], 4) for k_, v in
                                                            sp_rows[-1]["two_point"].items()}), flush=True)
    out["split"] = sp_rows
    (run / "posthoc_failure.json").write_text(json.dumps(M.s4.clean(out), indent=1, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
