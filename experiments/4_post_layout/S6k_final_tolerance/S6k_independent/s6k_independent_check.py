"""S6k check R4k: independent check of an S6k run.

Written from experiments/S6k_protocol.md and the plans, with the pool evaluation and the read law of the check of S6d
(experiments/S6d_independent: own_law, selection_part.Pools) and the term table of S5f; S6k_tolerance.py and
S5k_sensitivity.py are not read or imported. Inputs, read only: the run; the selections it names (state, confirmation
records, sel/terms.json, terms_s5f.json, edl.json, range.json, pool files); the range records of the earlier runs.

    python experiments/S6k_independent/s6k_independent_check.py --run results/S6k_<stamp> [--sample 40] [--out FILE]

Every condition: parts A and B from the records; the flags, ranges and differences of part C from its stored table.
A seeded sample per selection (--sample; every class of design, node and read law is in it): part C from the pools.
Then every count, quartile, criterion and label of decision_s6k.json from the values of this check.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "experiments"), str(ROOT / "experiments" / "S6d_independent")]
_ARGV, sys.argv = sys.argv, sys.argv[:1]
import own_law as L  # noqa: E402
import s6d_independent_check as C6  # noqa: E402
import S4n_system_pvt as N  # noqa: E402
import S5f_terms as T  # noqa: E402
from pcm_acam import row_model as rm  # noqa: E402
sys.argv = _ARGV

jload = lambda p: json.loads(Path(p).read_text())
PLAN = jload(ROOT / "experiments" / "S5k_config.json")
CFG = jload(ROOT / "experiments" / "S6k_config.json")
S5I = jload(ROOT / "experiments" / "S5i_config.json")
PT, TYPES, SEED = PLAN["pcm_temperature"], ("L6T", "UINV"), 20270102
KB, OFF = PT["k_eV_per_K"], PT["kelvin_offset"]
POINTS = {"1": None, "1d": "1d", "30d": "30d", "1y": "1y"}


class Tally:
    def __init__(self):
        self.q, self.first = {}, []

    def add(self, what, mine, theirs, tol, where):
        e = self.q.setdefault(what, {"compared": 0, "differ": 0, "largest": 0.0})
        e["compared"] += 1
        if isinstance(mine, bool) or isinstance(mine, (str, int)) and not isinstance(mine, float) or mine is None:
            bad = mine != theirs
        else:
            a, b = float(mine), math.inf if theirs is None else float(theirs)
            d = 0.0 if a == b else abs(a - b)
            bad = not d <= tol * max(1.0, abs(a), abs(b))
            e["largest"] = max(e["largest"], d if math.isfinite(d) else 0.0)
        if bad:
            e["differ"] += 1
            if len(self.first) < 30:
                self.first.append([what, where, str(mine)[:80], str(theirs)[:80]])


def tag(t):
    """Temperature (C) and supply (V) of a condition name, e.g. sfm40_v162."""
    base, _, v = t.partition("_v")
    return float(base[2:].replace("m", "-")), (int(v) / 100.0 if v else 1.8)


def star(d, a, v0):
    """a s(V) = s(D) by bisection, for a on both sides of 1."""
    want, lo, hi = float(L.s_read(d, v0)) / a, 0.0, max(d, d / a) + 1e-9
    for _ in range(200):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if float(L.s_read(m, v0)) < want else (lo, m)
    return 0.5 * (lo + hi)


def quart(v):
    v = sorted(x for x in v if x is not None and math.isfinite(x))
    if not v:
        return None
    at = lambda q: (lambda h: v[int(h)] + (h - int(h)) * (v[min(int(h) + 1, len(v) - 1)] - v[int(h)]))(q * (len(v) - 1))
    return {"n": len(v), "min": v[0], "q1": at(0.25), "median": at(0.5), "q3": at(0.75), "max": v[-1]}


class Selection:
    def __init__(self, rel, consts):
        self.dir, self.c, self.cache = ROOT / rel, consts, {}
        st = jload(self.dir / "state.json")
        self.rows = jload(self.dir / f"confirm_r{st['round']}.json")["rows"]
        self.files = {}
        for r in range(st["round"] + 1):
            if (self.dir / f"confirm_r{r}.json").exists():
                self.files.update({k: v["file"] for k, v in jload(self.dir / f"confirm_r{r}.json")["pools"].items()})
        td, t0 = (jload(self.dir / "sel" / f) for f in ("terms.json", "terms_s5f.json"))
        self.terms, self.alone = (T.Terms(x["setting"], x["replica"], x["g_lo"], x["dg"]) for x in (td, t0))
        self.r_run, self.grid = float(td["staleness"]["update_threshold_r"]), td["grid"]
        self.a = {"1": 1.0, **td["a"]}
        self.q = {}
        for r in td["replica"]:
            e = next(x for x in r["raw"]["per_N"] if int(x["N"]) == int(td["setting"]["replicas"]))
            self.q[round(r["a"], 12)] = e.get("q_estimate", e["q_rms_ainf_over_ahat_minus_1"])
        self.edl = jload(self.dir / "sel" / "edl.json")
        self.range = {}
        for rel_ in S5I["range_runs"] + [None]:
            vals = jload((ROOT / rel_ if rel_ else self.dir / "sel") / "range.json")["vals"]
            for ks, d in vals.items():
                if "|supply|" in ks and rel_:
                    continue                                       # supply rows: only the values of the replica rule
                for pr, cols in d.items():
                    self.range.setdefault(ks, {}).setdefault(pr, cols)
        g = np.asarray(consts["g"], float) / (consts["g_hi"] - consts["g_lo"])
        self.g_rms = {"l16": float(np.sqrt(np.mean(g ** 2))), "l15": float(np.sqrt(np.mean(g[:15] ** 2)))}

    def pool(self, f):
        if f not in self.cache:
            if len(self.cache) > 5:
                self.cache.pop(next(iter(self.cache)))
            self.cache[f] = N.load_pools(ROOT / f).pools
        return self.cache[f]


def value(p, r, div=12.0, more=0.0):
    return math.sqrt(p["e"] ** 2 + p["rep"] ** 2 * (1 + r * r / (div * p["q"] ** 2)) + p["dl"] ** 2 + p["sl"] ** 2 + more ** 2)


def threshold(p, lim):
    left = lim ** 2 - p["e"] ** 2 - p["dl"] ** 2 - p["sl"] ** 2 - p["rep"] ** 2
    return math.sqrt(12.0 * left) * p["q"] / p["rep"] if left > 0 else 0.0


def factor(o, tp, tr):
    if "alpha_per_K" in o:                                          # R(T) = R0 (1 + alpha (T - T0)), G = 1 / R
        return (1 + o["alpha_per_K"] * (tp - o["t0_c"])) / (1 + o["alpha_per_K"] * (tr - o["t0_c"]))
    return math.exp(o["ea_eV"] / KB * (1 / (tp + OFF) - 1 / (tr + OFF)))


def from_pools(S, row, a, read, top):
    """Largest error of the two branches over the levels, smallest usable share, line voltage, data-line term."""
    fam, node, d, *_ = L.parse(row["ks"])
    c = S.c
    g_lo, g_hi, g_max = c["g_lo"], c["g_hi"], float(c["cfg4"]["circuit"]["g_max_us"])
    k = row["ks"].split("|")
    f = [S.files[f"k{float(k[3]):g}_{k[4]}_{float(k[5]):g}x{float(k[6]):g}@{t}"] for t in row["pair"].split(">")]
    pp, pr = ({t: S.pool(x)[(N.DESIGN, t)] for t in TYPES} for x in f)
    n = len(pp["L6T"].v_sp) - 1
    idx = np.arange(1, n + 1)
    v_pcm, m = (d, a) if node == "dac_remap" else ((d / a if read is None else star(d, a, read[0])), 1.0)
    lp, lr = pp["L6T"].nominal, pr["L6T"].nominal
    err, share = [], []
    for t in TYPES:
        dp, dr = (q[t].v_sp[idx] - float(q[t].v_sp[0]) for q in (pp, pr))
        ms, used = [], 0
        for lev in range(top + 1):
            th = np.full(n, lev / 15.0)
            g = g_lo + th * (g_hi - g_lo)
            i_v = pp[t].i_at(idx, rm.map_voltage(lp, th, 1.0, d, g_lo, g_hi))
            v0 = math.inf if read is None else read[0] * (g[0] / L.G_REF) ** read[1]
            with np.errstate(all="ignore"):
                chord = i_v / L.s_read(d - dp, v0) * L.s_read(d, v0) / d * 1e6
                bad = ~np.isfinite(chord) | (chord > g_max)
                chord = np.where(bad, g_max, np.maximum(chord, 0.0))
                i_r = a * chord * 1e-6 * d / L.s_read(d, v0) * L.s_read(v_pcm - dr, v0)
                g_eq = i_r / (v_pcm - dr) * 1e6
            e = 15.0 * (rm.effective_x(pr[t], idx, g_eq, float(pr[t].v_sp[0]) + v_pcm, lr, m, d, g_lo, g_hi) - th)
            ok = ~bad & (np.abs(e) <= 15.0)
            used += int(ok.sum())
            ms.append(float(np.mean(e[ok] ** 2)) if ok.any() else math.inf)
        err.append(math.sqrt(float(np.mean(ms))))
        share.append(used / ((top + 1) * n))
    line = float(rm.map_voltage(lr, np.array([1.0]), a, d, g_lo, g_hi)[0]) if node == "dac_remap" \
        else max(float(pr[t].v_sp[0]) for t in TYPES) + v_pcm
    return {"e_sys": max(err), "share_ok": min(share), "line_voltage_v": line, "pcm_voltage_v": v_pcm,
            "curve": S.terms.e_dl(lr, d, node, a)[T.lk(row["col"])]}


def check_condition(S, row, got, A, whole):
    fam, node, d, *_ = L.parse(row["ks"])
    w = f"{row['scenario']} {row['ks']} {row['col']} L {row['L']:g}"
    lim, ls, top = row["L"], ("l15" if row["col"].startswith("e14") else "l16"), (14 if row["col"].startswith("e14") else 15)
    read = None if row["read"] is None else tuple(row["read"])
    for k in ("scenario", "ks", "col", "pair"):
        A.add("conditions of the last round", row[k], got[k], 0, w)
    A.add("conditions of the last round", float(row["L"]), got["L"], 1e-12, w)
    temps = [27] if row["scenario"] == "C" else [-40, 27, 85]
    base = {}
    for p_, cols in S.range[row["ks"]].items():
        a_, b_ = p_.split(">")
        same = a_[:2] == b_[:2] and a_.partition("_v")[2] == b_.partition("_v")[2]
        if row["col"] in cols and same and tag(a_)[0] in temps and S.edl.get(row["ks"], {}).get(b_) is not None:
            st = cols[row["col"]]
            base[p_] = [(st[0], st[1]), (st[2], 1.0), (st[3], S.a["1y"]), (st[4], S.a["1d"]), (st[5], S.a["30d"])]
    near = lambda a: min(range(len(S.grid)), key=lambda i: abs(S.grid[i] - a))
    mk = lambda e, a, dl, pr: {"e": math.inf if e is None or isinstance(e, str) else float(e), "rep": S.alone.e_rep(a, ls),
                               "q": S.q[round(a, 12)], "dl": dl, "sl": S.terms.e_sl(a, d, node, ls), "pair": pr, "a": a}
    model = [mk(e, a, S.edl[row["ks"]][pr.split(">")[1]][ls][near(a)], pr) for pr, v in base.items() for e, a in v]
    pool = [dict(mk(x["e_sys"], x["a"], x["e_DL"], row["pair"]), name=nm) for nm, x in row["points"].items()]
    # A
    u = got["update"]
    for r in PLAN["update_thresholds_r"]:
        for src, pts in (("model", model), ("pool", pool)):
            for suf, div in (("", 12.0), ("_one_sided", 3.0)):
                A.add("A: budget at an update threshold", max(value(p, r, div) for p in pts) / lim, u["per_r"][f"{r:g}"][f"{src}_over_L{suf}"], 1e-9, w)
    tm, tp_ = min(threshold(p, lim) for p in model), min(threshold(p, lim) for p in pool)
    for a_, b_ in ((tm, "r_tolerated_model"), (tp_, "r_tolerated_pool"), (min(tm, tp_), "r_tolerated")):
        A.add("A: tolerated update threshold", a_, u[b_], 1e-9, w)
    # B
    best = span = None
    for p in model + pool:
        t1, t2 = (tag(x)[0] + OFF for x in p["pair"].split(">"))
        per = 15.0 * 1e-3 / KB * abs(1 / t2 - 1 / t1) * S.g_rms[ls]
        if per == 0:
            continue
        s = math.sqrt(max(lim ** 2 - value(p, S.r_run) ** 2, 0.0)) / per
        part = min(s / 15.0, 1.0)
        t_ = 1 / (1 / t1 + part * (1 / t2 - 1 / t1))
        best = s if best is None else min(best, s)
        span = abs(t_ - t1) if span is None else min(span, abs(t_ - t1))
    A.add("B: record", best is not None, got["ea"] is not None, 0, w)
    if best is not None and got["ea"]:
        A.add("B: tolerated spread (meV)", best, got["ea"]["tolerated"]["sigma_meV"], 1e-9, w)
        A.add("B: smallest span (K)", span, got["ea"]["smallest_span"]["span_K"], 1e-9, w)
    # C
    F, pairT = got["factor"], [tag(x) for x in row["pair"].split(">")]
    limit = pairT[1][1] - PT["v_margin"] if node == "dac_remap" else min(pairT[1][1] - PT["v_margin"], PT["sl_full_scale_v"])
    ref = {}

    def at(f, stored, what):
        """Values at a factor: from the pools, or the stored ones of a condition outside the sample."""
        worst, fine, feas, shares = 0.0, True, True, {}
        for p in pool:
            a2 = p["a"] * f
            x = stored["points"][p["name"]] if stored is not None and "points" in stored else None
            if whole:
                y = from_pools(S, row, a2, read, top)
                if p["name"] not in ref:
                    ref[p["name"]] = S.terms.e_dl(S.pool(S.files[name_of(row, 1)])[(N.DESIGN, "L6T")].nominal, d, node, p["a"])[ls]
                dl = p["dl"] * y["curve"] / ref[p["name"]] if ref[p["name"]] > 0 else p["dl"]
                if x is not None:
                    for q, tol in (("e_sys", 1e-9), ("share_ok", 1e-12), ("line_voltage_v", 1e-9), ("pcm_voltage_v", 1e-9)):
                        A.add(f"C: {q} from the pools", y[q], x[q], tol, f"{w} f {f:g} @{p['name']}")
                    A.add("C: data-line term", dl, x["e_DL"], 1e-9, f"{w} f {f:g} @{p['name']}")
            elif x is not None:
                y, dl = x, x["e_DL"]
            else:
                return None
            sl = S.terms.e_sl(a2, d, node, ls)
            b = math.sqrt(y["e_sys"] ** 2 + p["rep"] ** 2 * (1 + S.r_run ** 2 / (12 * p["q"] ** 2)) + dl ** 2 + sl ** 2) / lim
            if x is not None:
                A.add("C: budget at a factor", b, x["budget_over_L"], 1e-9, f"{w} f {f:g} @{p['name']}")
            worst, feas = max(worst, b), feas and y["line_voltage_v"] <= limit
            shares[p["name"]] = y["share_ok"]
        return {"worst": worst, "feasible": feas, "shares": shares}

    table = {t["factor"]: t for t in F["grid"]}
    mine = {f: at(f, t, "grid") for f, t in table.items()}
    base_ = mine[1.0]["shares"]
    ok = lambda m: bool(m["feasible"] and m["worst"] <= 1.0 and all(v >= base_[k] - PT["share_drop_allowed"] for k, v in m["shares"].items()))
    for f, t in table.items():
        A.add("C: within at a factor of the grid", ok(mine[f]), t["within"], 0, f"{w} f {f:g}")
        A.add("C: feasible at a factor of the grid", bool(mine[f]["feasible"]), t["feasible"], 0, f"{w} f {f:g}")
        A.add("C: budget at a factor", mine[f]["worst"], t["worst_budget_over_L"], 1e-9, f"{w} f {f:g}")
    gs = sorted(table)
    lo = hi = None
    if ok(mine[1.0]):
        lo = hi = gs.index(1.0)
        while lo > 0 and ok(mine[gs[lo - 1]]):
            lo -= 1
        while hi < len(gs) - 1 and ok(mine[gs[hi + 1]]):
            hi += 1
    A.add("C: tolerated range", lo is not None, F["tolerated"] is not None, 0, w)
    if lo is not None and F["tolerated"]:
        A.add("C: tolerated range", gs[lo], F["tolerated"]["low"], 0.0, w)
        A.add("C: tolerated range", gs[hi], F["tolerated"]["high"], 0.0, w)
    res = {"opts": {}, "range": None if lo is None else (gs[lo], gs[hi])}
    for nm, o in PT["options"].items():
        f1 = factor(o, pairT[0][0], pairT[1][0])
        st = F["options"][nm]
        A.add("C: factor of an option", f1, st["own_pair"]["factor"], 1e-12, f"{w} {nm}")
        m1 = at(f1, st["own_pair"], nm)
        A.add("C: within at the own pair", ok(m1), st["own_pair"]["within"], 0, f"{w} {nm}")
        fs = sorted({factor(o, x, y) for x in temps for y in (-40, 27, 85)})
        A.add("C: factors of the scenario", len(fs), len(st["scenario_factors"]), 0, f"{w} {nm}")
        every = True
        for f, s in zip(fs, st["scenario_factors"]):
            A.add("C: factors of the scenario", f, s["factor"], 1e-12, f"{w} {nm}")
            if whole:
                m = at(f, None, nm)
                A.add("C: within at a factor of the scenario", ok(m), s["within"], 0, f"{w} {nm} f {f:g}")
                A.add("C: budget at a factor", m["worst"], s["worst_budget_over_L"], 1e-9, f"{w} {nm} f {f:g}")
                every &= ok(m)
            else:
                every &= s["within"]
        A.add("C: within at every factor of the scenario", bool(every), st["all_scenario_factors_within"], 0, f"{w} {nm}")
        room = min(math.sqrt(max(lim ** 2 - value(p, S.r_run) ** 2, 0.0)) for p in pool)
        slope = PT["dlnG_dT_per_K"][nm] if "alpha_per_K" in o else o["ea_eV"] / (KB * (pairT[1][0] + OFF) ** 2)
        diff = room / (15.0 * slope * S.g_rms[ls])
        A.add("C: difference between replicas and array (K)", diff, F["replica_array_difference_K"][nm], 1e-9, f"{w} {nm}")
        res["opts"][nm] = {"own": ok(m1), "every": bool(every), "diff": diff}
    return {"ks": row["ks"], "scn": row["scenario"], "two": pairT[0][0] != pairT[1][0], "linear": read is None, "sigma": best, "span": span,
            "r": min(tm, tp_), "per": {f"{r:g}": [max(max(value(p, r, dv) for p in model), max(value(p, r, dv) for p in pool)) / lim
                                                  for dv in (12.0, 3.0)] for r in PLAN["update_thresholds_r"]}, **res}


def name_of(row, i):
    k = row["ks"].split("|")
    return f"k{float(k[3]):g}_{k[4]}_{float(k[5]):g}x{float(k[6]):g}@{row['pair'].split('>')[i]}"


def check_summary(v, s, A, w):
    A.add("decision: conditions", len(v), s["conditions"], 0, w)
    if not v:
        return
    def q(mine, theirs, what):
        A.add(f"decision: {what}", mine is None, theirs is None, 0, w)
        for k in mine or {}:
            A.add(f"decision: {what}", float(mine[k]), theirs[k], 1e-9, f"{w} {k}")
    for r, e in s["update"].items():
        A.add("decision: counts per update threshold", sum(c["per"][r][0] <= 1 for c in v), e["within"], 0, f"{w} r {r}")
        A.add("decision: counts per update threshold", sum(c["per"][r][1] <= 1 for c in v), e["within_one_sided"], 0, f"{w} r {r}")
        A.add("decision: largest value per update threshold", max(c["per"][r][0] for c in v), e["largest_over_L"], 1e-9, f"{w} r {r}")
    q(quart([c["r"] for c in v]), s["r_tolerated"], "tolerated update threshold")
    e = [c for c in v if c["sigma"] is not None]
    A.add("decision: spread", len(e), s["spread"]["conditions"], 0, w)
    A.add("decision: spread", sum(c["sigma"] >= CFG["criteria"]["ii_spread_meV"] for c in e), s["spread"]["tolerating"], 0, w)
    q(quart([c["sigma"] for c in e]), s["spread"]["sigma_meV"], "spread")
    q(quart([c["span"] for c in e]), s["spread"]["span_K"], "span")
    for nm, o in s["factor"].items():
        two = [c for c in v if c["two"]]
        A.add("decision: own pair", str([sum(c["opts"][nm]["own"] for c in two), len(two)]), str(o["own_pair"]), 0, f"{w} {nm}")
        for lab, part in (("linear", [c for c in v if c["linear"]]), ("nonlinear", [c for c in v if not c["linear"]]), ("both", v)):
            A.add("decision: every factor", str([sum(c["opts"][nm]["every"] for c in part), len(part)]), str(o["every_factor"][lab]), 0, f"{w} {nm} {lab}")
        q(quart([c["opts"][nm]["diff"] for c in v]), o["replica_array_difference_K"], "difference between replicas and array")
    t = [c["range"] for c in v if c["range"]]
    A.add("decision: factor range", len(v) - len(t), s["factor_range"]["none"], 0, w)
    q(quart([x[0] for x in t]), s["factor_range"]["low"], "factor range")
    q(quart([x[1] for x in t]), s["factor_range"]["high"], "factor range")


def against_s5s(per_sel, A):
    """R5k again: the shared conditions at the input remap, the values that the reading uses."""
    old = {(c["scenario"], c["ks"], c["col"], round(c["L"], 12), c["pair"]): c for c in jload(ROOT / CFG["s5s_run"] / "conditions.json")["conditions"]}
    n = 0
    for conds in per_sel.values():
        for c in conds:
            o = old.get((c["scenario"], c["ks"], c["col"], round(c["L"], 12), c["pair"]))
            if o is None or "|supply|" in c["ks"]:
                continue
            n += 1
            w = f"{c['scenario']} {c['ks']} {c['col']}"
            A.add("values of S5s at the input remap", c["update"]["r_tolerated"], o["update"]["r_tolerated"], 1e-9, w)
            for a, b in zip(c["factor"]["grid"], o["factor"]["grid"]):
                A.add("values of S5s at the input remap", a["worst_budget_over_L"], b["worst_budget_over_L"], 1e-9, w)
                A.add("values of S5s at the input remap", a["within"], b["within"], 0, w)
            if c["ea"]:
                A.add("values of S5s at the input remap", c["ea"]["tolerated"]["sigma_meV"], o["ea"]["tolerated"]["sigma_meV"], 1e-9, w)
    return n


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--sample", type=int, default=40)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    run, t0, A, consts = ROOT / args.run, time.time(), Tally(), C6.constants()
    dec, smoke, per_sel, pooled = jload(run / "decision_s6k.json"), jload(run / "run_info.json")["smoke"], {}, 0
    A.add("plan of the run", json.dumps(CFG, sort_keys=True), json.dumps(jload(run / "config_used.json"), sort_keys=True), 0, "config_used.json")
    for rel in CFG["selections"]:
        S, name = Selection(rel, consts), Path(rel).name
        conds = jload(run / f"conditions_{name}.json")["conditions"]
        key = lambda c: (c["scenario"], c["ks"], c["col"], round(c["L"], 12), c["pair"])
        have = {key(c): c for c in conds}
        rows = [r for r in S.rows if key(r) in have] if smoke else S.rows
        A.add("conditions of the last round", len(rows), len(conds), 0, name)
        rng, cls = np.random.default_rng([SEED, len(rows)]), {}
        for i, r in enumerate(rows):
            cls.setdefault((r["ks"][0], r["ks"].split("|")[1], r["read"] is None, r["scenario"]), []).append(i)
        order = [list(rng.permutation(v)) for _, v in sorted(cls.items())]
        pick = set()
        while len(pick) < min(args.sample, len(rows)):
            for v in order:
                if v and len(pick) < args.sample:
                    pick.add(int(v.pop()))
        mine = []
        for i, r in enumerate(rows):
            if key(r) not in have:
                A.add("conditions of the last round", "present", "missing", 0, str(key(r)))
                continue
            mine.append(check_condition(S, r, have[key(r)], A, i in pick))
        pooled += len(pick)
        sel = dec["selections"][rel]
        f_ = lambda c: c["ks"].split("|")
        sets = {"all": mine, **{d: [c for c in mine if c["ks"][0] == d] for d in "UM"},
                **{f"{d} {n}": [c for c in mine if c["ks"][0] == d and f_(c)[1] == n] for d in "UM" for n in ("dac_remap", "supply")},
                **{f"{s} {d}": [c for c in mine if c["ks"][0] == d and c["scn"] == s] for s in "CG" for d in "UM"}}
        A.add("decision: sets", str(sorted(sets)), str(sorted(sel["summary"])), 0, name)
        for k, v in sets.items():
            check_summary(v, sel["summary"][k], A, f"{name} {k}")
        n, cr = len(mine), sel["criteria"]
        w1 = [sum(c["per"][r][0] <= 1 for c in mine) for r in CFG["criteria"]["i_update_thresholds_r"]]
        tol = sum(c["sigma"] is not None and c["sigma"] >= 15 for c in mine)
        ev = {nm: sum(c["opts"][nm]["every"] for c in mine) for nm in PT["options"]}
        for got, want in ((all(x == n for x in w1), cr["i"]["holds"]), (tol == 0, cr["ii"]["holds"]),
                          (ev["arrhenius_0.2eV"] == 0 and 2 * ev["projected_coefficient"] < n, cr["iii"]["holds"])):
            A.add("decision: criteria", bool(got), want, 0, name)
        lin = [c for c in mine if c["linear"]]
        lab = {f"Q1k|r={r}": f"MEET_BUDGET_{sum(c['per'][r][0] <= 1 for c in mine)}/{n}" for r in mine[0]["per"]}
        lab["Q2k"] = f"TOLERATE_15MEV_{tol}/{sum(c['sigma'] is not None for c in mine)}"
        lab["Q3k"] = f"WITHIN_AT_EVERY_FACTOR_{sum(c['opts']['projected_coefficient']['every'] for c in lin)}/{len(lin)} (linear read, -0.3 % per K)"
        for k in lab:
            A.add("decision: labels", lab[k], sel["labels"].get(k), 0, f"{name} {k}")
        per_sel[rel] = conds
        print(f"{name}: {len(rows)} conditions, {len(pick)} from the pools ({time.time() - t0:.0f} s)", flush=True)
    shared = against_s5s(per_sel, A)
    A.add("decision: shared with S5s", shared, dec["gate"]["R5k"]["conditions"], 0, "gate")
    A.add("decision: gate", True, dec["gate"]["pass"], 0, "gate")
    comp, diff = sum(e["compared"] for e in A.q.values()), sum(e["differ"] for e in A.q.values())
    out = {"check": "R4k", "run": run.name, "smoke": smoke, "pass": diff == 0, "values_compared": comp, "values_differ": diff,
           "conditions_from_the_pools": pooled, "shared_with_s5s": shared, "quantities": A.q, "first_differences": A.first,
           "elapsed_s": round(time.time() - t0, 1)}
    Path(args.out or run / "independent_check.json").write_text(json.dumps(out, indent=1))
    for k, e in A.q.items():
        print(f"  {k}: {e['compared']} compared, {e['differ']} differ, largest {e['largest']:.2g}")
    print(f"{comp} values compared, {diff} differ; {out['elapsed_s']} s\n{'PASS' if diff == 0 else 'FAIL'}")
    for x in A.first[:12]:
        print("   ", x)
    return 0 if diff == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
