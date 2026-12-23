"""S5f report: the binding term of every chosen cell (protocol, "Reported").

For every U_n and M_{u,n} record of the S5f selections, over the error pairs of the scenario, the budget value at
the five stored drift factors (the lower bound of the protocol, with the S5f terms and the S5f data-line terms of the
read point) is decomposed at its largest point: e/g against e_add = sqrt(e_rep^2 + e_DL^2 + e_SL^2). Where S5f
evaluated the pair exactly, the exact value B is listed alongside (R4f found B equal to this lower bound in every
compared pair). No new evaluation; writes results/S5f_20261210_1835/binding_terms.json.

    python experiments/S5f_report_terms.py
"""
import json
import math
import statistics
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
    vals = {}
    for r in RANGE_RUNS:
        for ks, d in json.loads((r / "range.json").read_text())["vals"].items():
            for pr, cols in d.items():
                vals.setdefault(ks, {}).setdefault(pr, cols)

    def gi(a):
        return next(i for i, x in enumerate(grid) if abs(x - a) <= TOL)

    sel = json.loads((F_RUN / "selections.json").read_text())
    dec = json.loads((F_RUN / "decision.json").read_text())
    arr = set()
    for g_ in dec["groups"]:
        for c in g_["choices"]:
            if c["lut8"].get("status") == "chosen":
                arr.add((g_["scenario"], g_["group"], c["lut8"]["U"]))
                arr.add((g_["scenario"], g_["group"], c["lut8"]["M"]))
    rows, problems = [], []
    for x in sel["selections"]:
        scn, grp = x["scenario"], x["group"]
        col = col_of(grp)
        ls = T.lk(col)
        for tab in ("U", "M"):
            for slot, r in x[tab].items():
                if not (isinstance(r, dict) and "ks" in r and "budget_over_L" in r):
                    continue
                ks = r["ks"]
                node, d_v = ks.split("|")[1], float(ks.split("|")[2])
                g, L = guard[node], r["L_lsb"]
                best = None
                for pr, cols in vals.get(ks, {}).items():
                    if pr not in pairs[scn] or col not in cols:
                        continue
                    st = cols[col]
                    dl_all = edl.get(ks, {}).get(pr.split(">")[1])
                    if dl_all is None:
                        problems.append(f"no data-line term: {scn} {grp} {slot} {ks} {pr}")
                        continue
                    for e, a in ((st[0], st[1]), (st[2], 1.0), (st[3], a1y), (st[4], a1d), (st[5], a30d)):
                        er, ed, es = tm.e_rep(a, ls), dl_all[ls][gi(a)], tm.e_sl(a, d_v, node, ls)
                        b = math.sqrt((fin(e) / g) ** 2 + er ** 2 + ed ** 2 + es ** 2)
                        if best is None or b > best[0]:
                            best = (b, pr, a, fin(e) / g, er, ed, es)
                if best is None:
                    problems.append(f"no stored value: {scn} {grp} {slot} {ks}")
                    continue
                b, pr, a, eg, er, ed, es = best
                ex = bud.get(ks, {}).get(pr, {}).get(col)
                if b / L > r["budget_over_L"] + 1e-12:
                    problems.append(f"lower bound above the recorded value: {scn} {grp} {slot} {ks}")
                if r["budget_exact"] and r["budget_pair"] == pr and abs(b / L - r["budget_over_L"]) > 1e-12:
                    problems.append(f"exact value differs from the lower bound: {scn} {grp} {slot} {ks}")
                add2 = er ** 2 + ed ** 2 + es ** 2
                terms = {"e_rep": er, "e_DL": ed, "e_SL": es}
                rows.append({"scenario": scn, "group": grp, "role": tab, "slot": slot, "ks": ks,
                             "array_choice": (scn, grp, ks) in arr, "L_lsb": L,
                             "recorded_budget_over_L": r["budget_over_L"], "recorded_exact": r["budget_exact"],
                             "lower_over_L": b / L, "pair": pr, "a": a, "e_over_g": eg, **terms,
                             "e_add": math.sqrt(add2), "share_e_add_sq": add2 / b ** 2,
                             "largest_term": max(terms, key=terms.get),
                             "exact_B_over_L_same_pair": None if ex is None else ex[0] / L})

    def summ(rs):
        if not rs:
            return {}
        sh = [r_["share_e_add_sq"] for r_ in rs]
        return {"records": len(rs), "lower_over_L_max": max(r_["lower_over_L"] for r_ in rs),
                "lower_over_L_median": statistics.median(r_["lower_over_L"] for r_ in rs),
                "share_e_add_sq_median": statistics.median(sh), "share_e_add_sq_range": [min(sh), max(sh)],
                "largest_term": dict(Counter(r_["largest_term"] for r_ in rs)),
                "binding_a": dict(Counter("1" if abs(r_["a"] - 1) <= TOL else "a1y" if abs(r_["a"] - a1y) <= TOL
                                          else "other" for r_ in rs)),
                "over_0.95": sum(r_["lower_over_L"] > 0.95 for r_ in rs)}
    summary = {"all": summ(rows)}
    for k in ("U|dac_remap", "U|supply", "M|dac_remap", "M|supply"):
        role, node = k.split("|")
        summary[k] = summ([r_ for r_ in rows if r_["role"] == role and r_["ks"].split("|")[1] == node])
    summary["array_choice_records"] = summ([r_ for r_ in rows if r_["array_choice"]])
    out = {"what": __doc__.split("\n\n")[0], "date": now_jst().isoformat(timespec="seconds"), "summary": summary,
           "problems": problems, "rows": rows}
    write_json(F_RUN / "binding_terms.json", out, indent=1)
    print(json.dumps({"summary": summary, "problems": problems[:20]}, indent=1)[:6000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
