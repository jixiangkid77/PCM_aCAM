"""S5f post hoc: consistency of S5f with S5e and with the S5e post hoc on the compensation budget.

Part A. S5e post hoc 2 (results/S5e_20261209_1410/posthoc_compensation_budget.json) applied the S1 rule to the 144
cell records of the S5e array choice with the S1 terms over 16 levels, e_DL = 0 and, at a = 1, e_add = 0 (its script
assumes that programming sits on a code of the supply-line DAC). S5f uses the first 15 levels for the e14 columns and
applies e_rep and e_SL at every drift factor. The 144 records are re-evaluated:
  - A1: the S5e post hoc method with the S5f level sets (equal to the published values for 16-level records);
  - A2: the S5f terms at the same two drift factors (e_rep and e_SL also at a = 1), e_DL = 0;
  - A3: the S5f lower bound on the binding pair (the five stored drift factors), with the S5f data-line terms where
    S5f computed them and 0 otherwise.
Part B. The S5f selections against the S5e selections, slot by slot (U_n and M_{u,n} of every group). For a slot
whose key changed, the reason is looked up in the S5f records: the S5e key fails the budget (exact value or lower
bound over the pairs of the scenario), or, for an M slot, it was rejected by the delay condition against a changed
U_u. Checks:
  - every S5e record that exceeds in A2 sits in a changed slot;
  - every changed slot has one of these reasons.
No new evaluation; writes results/S5f_20261210_1835/posthoc_consistency.json.

    python experiments/S5f_posthoc_consistency.py
"""
import json
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
sys.argv = sys.argv[:1]

import S5f_terms as T  # noqa: E402

from pcm_acam.io_utils import now_jst, write_json  # noqa: E402

F_RUN = ROOT / "results" / "S5f_20261210_1835"
E_RUN = ROOT / "results" / "S5e_20261209_1410"
Q_RUN = ROOT / "results" / "S4q_20261202_2158"
RANGE_RUNS = (ROOT / "results" / "S4v_20261208_1431", ROOT / "results" / "S4w_20261208_1921", E_RUN, F_RUN)
TEMPS = (-40, 27, 85)
TOL = 1e-12


def col_of(group: str) -> str:
    enc, read, _ = group.split("|")
    if enc == "W14":
        return "e14" if read == "linear" else "e14_nl"
    return "e15" if read == "linear" else f"e15|{read}"


def fin(x) -> float:
    if x is None or (isinstance(x, str) and x.lower() in ("inf", "infinity")):
        return math.inf
    return float(x)


def scenario_pairs(combos):
    """Error pairs of scenarios C and G (as in S4q scenario_entries)."""
    out = {"C": set(), "G": set()}
    for cv in combos:
        c, v = cv.split("_v")
        sfx = "" if v == "180" else f"_v{v}"
        tg = {t: f"{c}{'m40' if t == -40 else t}{sfx}" for t in TEMPS}
        out["C"] |= {f"{tg[27]}>{tg[t]}" for t in TEMPS}
        out["G"] |= {f"{tg[tp]}>{tg[tr]}" for tp in TEMPS for tr in TEMPS}
    return out


def main() -> int:
    td = json.loads((F_RUN / "terms.json").read_text())
    tm = T.Terms(td["setting"], td["replica"], td["g_lo"], td["dg"])
    grid = td["grid"]
    a1y, a1d, a30d = td["a"]["1y"], td["a"]["1d"], td["a"]["30d"]
    guard = json.loads((ROOT / "experiments" / "S4_config.json").read_text())["cell_model"]["guards"]
    edl = json.loads((F_RUN / "edl.json").read_text())
    bud = json.loads((F_RUN / "budget.json").read_text())
    pairs = scenario_pairs(json.loads((Q_RUN / "plan.json").read_text())["combos"])

    def gi(a: float) -> int:
        for i, x in enumerate(grid):
            if abs(x - a) <= TOL:
                return i
        raise KeyError(a)

    vals, conflicts = {}, []
    for r in RANGE_RUNS:
        for ks, d in json.loads((r / "range.json").read_text())["vals"].items():
            for pr, cols in d.items():
                old = vals.setdefault(ks, {}).get(pr)
                if old is not None and old != cols:
                    conflicts.append(f"{ks} {pr} {r.name}")
                vals[ks].setdefault(pr, cols)

    def add(a, d_v, node, ls, dl):
        x = tm.e_rep(a, ls) ** 2 + tm.e_sl(a, d_v, node, ls) ** 2
        if dl is not None:
            x += dl[gi(a)] ** 2
        return math.sqrt(x)

    def lower(ks, pr, col):
        """S5f lower bound from the five stored drift factors, with the S5f data-line terms if computed."""
        node, d_v = ks.split("|")[1], float(ks.split("|")[2])
        g, ls = guard[node], T.lk(col)
        st = vals.get(ks, {}).get(pr, {}).get(col)
        if st is None:
            return None, False
        dl_all = edl.get(ks, {}).get(pr.split(">")[1])
        dl = dl_all[ls] if dl_all else None
        pts = [(st[0], st[1]), (st[2], 1.0), (st[3], a1y), (st[4], a1d), (st[5], a30d)]
        return max(math.sqrt((fin(e) / g) ** 2 + add(a, d_v, node, ls, dl) ** 2) for e, a in pts), dl is not None

    # ------------------------------------------------------------------ Part A
    ph = json.loads((E_RUN / "posthoc_compensation_budget.json").read_text())
    rows_a, regress = [], []
    for r in ph["records"]:
        col = col_of(r["group"])
        ls = T.lk(col)
        node, d_v, g = r["node"], float(r["ks"].split("|")[2]), r["guard"]
        L = r["limit_lsb"] / g
        e1, emax, am = r["e_1y_pair"], r["range_over_limit"] * r["limit_lsb"], r["range_a"]

        def ratio(e, a_):
            return e / (g * math.sqrt(L * L - a_ * a_)) if a_ < L else math.inf
        add1y = math.hypot(tm.e_rep(a1y, ls), tm.e_sl(a1y, d_v, node, ls))
        a1 = ratio(e1, add1y)
        if abs(am - 1.0) <= TOL:
            a1 = max(a1, ratio(emax, 0.0))
        elif abs(am - a1y) <= TOL:
            a1 = max(a1, ratio(emax, add1y))
        else:
            a1 = max(a1, ratio(emax, 0.0))
        if ls == "l16" and abs(a1 - r["ratio_lower_bound"]) > TOL * max(1.0, a1):
            regress.append(r["ks"])

        def bval(e, a_):
            return math.sqrt((e / g) ** 2 + add(a_, d_v, node, ls, None) ** 2) / L
        a2 = max(bval(e1, a1y), bval(emax, am))
        lo3, has_dl = lower(r["ks"], r["pair"], col)
        rows_a.append({"scenario": r["scenario"], "group": r["group"], "role": r["role"], "ks": r["ks"],
                       "level_set": ls, "published": r["ratio_lower_bound"], "A1": a1, "A2_budget_over_L": a2,
                       "A3_budget_over_L": None if lo3 is None else lo3 / L, "A3_with_e_dl": has_dl})
    step = 1.8 / 1023
    part_a = {
        "records": len(rows_a),
        "exceed": {"published": sum(x["published"] > 1 for x in rows_a), "A1": sum(x["A1"] > 1 for x in rows_a),
                   "A2": sum(x["A2_budget_over_L"] > 1 for x in rows_a),
                   "A3": sum((x["A3_budget_over_L"] or 0) > 1 for x in rows_a)},
        "flips_vs_published": [x for x in rows_a if (x["published"] > 1) != (x["A2_budget_over_L"] > 1)
                               or (x["published"] > 1) != (x["A1"] > 1)],
        "l16_regression_mismatch": regress,
        "groups_exceeding_A2": sorted({f"{x['scenario']} {x['group']}" for x in rows_a
                                       if x["A2_budget_over_L"] > 1}),
        "l15_records": sum(x["level_set"] == "l15" for x in rows_a),
        "l15_max_rel_change_A1_vs_published": max([abs(x["A1"] / x["published"] - 1) for x in rows_a
                                                   if x["level_set"] == "l15"] or [0.0]),
        "supply_dac_codes_of_D": {str(dv): dv / step for dv in (0.15, 0.2, 0.3)},
        "range_conflicts": conflicts}

    # ------------------------------------------------------------------ Part B
    e_sel = json.loads((E_RUN / "selections.json").read_text())
    f_sel = json.loads((F_RUN / "selections.json").read_text())
    out_b = {"status_s5f": f_sel["status"]}
    if f_sel["status"] != "decided":
        out_b["note"] = "S5f selection not decided; Part B not evaluated"
    else:
        f_by = {(x["scenario"], x["group"]): x for x in f_sel["selections"]}

        def key(rec):
            return rec["ks"] if isinstance(rec, dict) and "ks" in rec else (rec or {}).get("status", rec)

        slots, problems = [], []
        for x in e_sel["selections"]:
            scn, grp = x["scenario"], x["group"]
            fx = f_by[(scn, grp)]
            col = col_of(grp)
            for role, tab in (("U", "U"), ("M", "M")):
                for slot, er in x[tab].items():
                    fr = fx[tab].get(slot)
                    ke, kf = key(er), key(fr)
                    s = {"scenario": scn, "group": grp, "role": role, "slot": slot, "s5e": ke, "s5f": kf,
                         "changed": ke != kf}
                    if s["changed"] and isinstance(er, dict) and "ks" in er:
                        ks = er["ks"]
                        node = ks.split("|")[1]
                        L = (1.10 if role == "U" else 1.0) * float(grp.split("|")[2])
                        if abs(er["limit_lsb"] / guard[node] - L) > 1e-9:
                            problems.append(f"limit of {scn} {grp} {slot} differs from the expected L")
                        ex = [(v[col][0], pr) for pr, v in bud.get(ks, {}).items()
                              if pr in pairs[scn] and col in v]
                        lo = [(lower(ks, pr, col), pr) for pr in vals.get(ks, {}) if pr in pairs[scn]]
                        lo = [(v[0], v[1], pr) for v, pr in lo if v[0] is not None]
                        rej = [y for y in (fr or {}).get("rejected_before", []) if y.get("ks") == ks] \
                            if isinstance(fr, dict) else []
                        reason = None
                        u_e = x["U"].get(slot.split(">")[0]) if role == "M" else None
                        u_f = fx["U"].get(slot.split(">")[0]) if role == "M" else None
                        u_changed = role == "M" and key(u_e) != key(u_f)
                        if ex and max(ex)[0] > L:
                            reason = "budget (exact)"
                            s["budget_over_L"], s["pair"] = max(ex)[0] / L, max(ex)[1]
                        elif lo and max(lo)[0] > L:
                            b_, h_, p_ = max(lo)
                            reason = "budget (lower bound" + (", with e_DL)" if h_ else ", without e_DL)")
                            s["budget_over_L"], s["pair"] = b_ / L, p_
                        elif u_changed and isinstance(u_f, dict) and "e2_wc" in u_f \
                                and er["e2_wc"] > u_f["e2_wc"]:
                            # the M search of a node pair uses the energy of U_u as its cap
                            reason = "energy cap of the S5f U_u"
                            s["e2_over_cap"] = er["e2_wc"] / u_f["e2_wc"]
                        elif u_changed and rej:
                            reason = "delay against the S5f U_u"
                        elif u_changed and isinstance(fr, dict) and "ks" in fr \
                                and (fr["area"], fr["ks"]) < (er["area"], ks):
                            # an earlier row of the search order qualifies with the cap and delay reference of the
                            # S5f U_u; it did not with those of the S5e U_u
                            reason = "earlier row qualifies under the S5f U_u"
                            s["earlier_row_e2_over_s5e_cap"] = fr["e2_wc"] / u_e["e2_wc"]
                        elif fr is None and not (isinstance(u_f, dict) and "ks" in u_f
                                                 and u_f.get("status") != "unbuildable"):
                            reason = "no S5f U_u (the slot is not searched)"
                        s["u_changed"] = u_changed
                        s["reason"] = reason
                        if reason is None:
                            problems.append(f"changed slot without a reason: {scn} {grp} {slot} {ks}")
                    elif s["changed"]:
                        # S5e had no record in this slot
                        u_e = x["U"].get(slot.split(">")[0]) if role == "M" else None
                        u_f = fx["U"].get(slot.split(">")[0]) if role == "M" else None
                        s["u_changed"] = role == "M" and key(u_e) != key(u_f)
                        if fr is None and role == "M" and not (isinstance(u_f, dict) and "ks" in u_f):
                            s["reason"] = "no S5f U_u (the slot is not searched)"
                        elif s["u_changed"]:
                            s["reason"] = "S5e had no record; the S5f U_u differs (cap and delay reference)"
                        else:
                            s["reason"] = None
                            problems.append(f"changed slot without a reason: {scn} {grp} {slot} {ke} -> {kf}")
                    slots.append(s)
        exceed_a2 = {(x["scenario"], x["group"], x["role"], x["ks"]) for x in rows_a if x["A2_budget_over_L"] > 1}
        for scn, grp, role, ks in sorted(exceed_a2):
            hit = [s for s in slots if (s["scenario"], s["group"], s["role"], s["s5e"]) == (scn, grp, role, ks)]
            if not hit or any(not s["changed"] for s in hit):
                problems.append(f"S5e record over budget but slot unchanged: {scn} {grp} {role} {ks}")
        e_slots = {(x["scenario"], x["group"], t, k) for x in e_sel["selections"] for t in ("U", "M") for k in x[t]}
        f_only = sorted(f"{x['scenario']} {x['group']} {t} {k}" for x in f_sel["selections"] for t in ("U", "M")
                        for k in x[t] if (x["scenario"], x["group"], t, k) not in e_slots)
        out_b["slots_s5f"] = sum(len(x["U"]) + len(x["M"]) for x in f_sel["selections"])
        out_b["slots_only_in_s5f"] = f_only
        ch = [s for s in slots if s["changed"]]
        out_b.update({
            "slots": len(slots), "changed": len(ch),
            "changed_by_role": dict(Counter(f"{s['role']}|{s['slot']}" for s in ch)),
            "reasons": dict(Counter(str(s.get("reason")) for s in ch)),
            "status_changes": [s for s in ch if not str(s["s5e"]).startswith(("U|", "M|"))
                               or not str(s["s5f"]).startswith(("U|", "M|"))],
            "groups_with_a_change": len({(s["scenario"], s["group"]) for s in ch}),
            "exceed_A2_records_in_changed_slots": len(exceed_a2),
            "problems": problems, "pass": not problems, "rows": slots})
    out = {"what": __doc__.split("\n\n")[0], "date": now_jst().isoformat(timespec="seconds"),
           "part_A": part_a, "part_A_records": rows_a, "part_B": out_b}
    write_json(F_RUN / "posthoc_consistency.json", out, indent=1)
    show = {"part_A": {k: v for k, v in part_a.items() if k != "flips_vs_published"},
            "part_A_flips": len(part_a["flips_vs_published"]),
            "part_B": {k: v for k, v in out_b.items() if k not in ("rows", "status_changes")}}
    print(json.dumps(show, indent=1)[:6000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
