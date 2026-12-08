"""Independent check of S4v Part B (check R4v of experiments/S4v_protocol.md).

Written from the S4v protocol and plan, the S4q code (reference implementations of pair_values, Spaces, Selector,
Store, scenario_entries, group_defs, mc_point, tag_of, parse_ks), the S4t Store and the S4u independent check. It
does not import or read the S4v code.

For every Part B selection with status "decided" in <run>/part_b.json and every designer U, M, Mplus that is not
null:
  (1) range error recomputed here: drift factors a(1y), a(1d), a(30d) from the S4q model at 27 C of each of the 15
      corner-supply combos; own grid = 101 uniform points on [a(1y), 1] (both ends exact) plus a(1d) and a(30d);
      e_range = max over the grid and the scenario's error pairs (C: 27 C -> T; G: all nine ordered pairs) of
      S4q pair_values(mp, mr, key, a, grid)[0][col]. Required: e_range / limit <= 1 + 1e-9, limit = factor
      * target_lsb * node_guard (factor 1.10 for U, 1.0 for M and Mplus). Compared with the stored
      range_over_limit: within 1e-6 relative where this grid contains the stored range_a, otherwise
      recomputed >= stored - 1e-9. The value at a(1y) is also compared with the stored S4q space value.
  (2) family, area, worst-case energy E' (stored records only: S4q Store with the runs S4q reuses, then S4t, S4u
      and the run's energy.json, first record wins), energy cap (M, Mplus: E' <= E'(U of the same group)),
      feasibility at every point of the scenario, error at a(1y) within the limit at every error pair, model
      clipping within the family cutoff, and the clipping rule "pass" reproduced from stored Monte Carlo records
      with S4q's Selector.clip / mc_point (records of S4q and what S4q reuses, then S4t, S4u, the run; first record
      wins), including the stored per-point Monte Carlo details.
  (3) minimality: no pool row (same pool definition as S4q) of a smaller area level, and no row of the same level
      with a smaller E', meets all conditions (stored energy within the cap, clipping rule passing from stored
      records, range condition). Rows whose energy is not stored, and rows whose Monte Carlo records are not stored
      but whose range passes, are undecidable (counted and reported, not failures). The range is evaluated only for
      rows that pass every other condition from stored records (or whose only open item is missing Monte Carlo
      records: a failing range excludes them, as S4v evaluates the range before new Monte Carlo).
  (4) groups not decided are counted and skipped.

Usage:
    python experiments/S4v_independent/s4v_independent_check.py --run results/S4v_<stamp> [--workers 2]
Writes <run>/independent_check.json; the exit code is 0 even on failure (the JSON carries the verdict).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402

TEMPS = (-40, 27, 85)
U_FACTOR = 1.10
TOL_REL = 1e-9          # recomputed vs stored values (area, energy, model values)
TOL_LIMIT = 1e-9        # e_range / limit <= 1 + TOL_LIMIT
TOL_RANGE_STORED = 1e-6
N_GRID = 101
DESIGNERS = (("U", ("U",), U_FACTOR), ("M", ("M",), 1.0), ("Mplus", ("M", "U"), 1.0))


# --------------------------------------------------------------------------------------------- worker (range)
_CFGS = None
_MODELS: dict = {}


def _model(tag: str):
    global _CFGS
    if _CFGS is None:
        _CFGS = S.load_all()
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = _CFGS
    if tag not in _MODELS:
        _MODELS[tag] = S.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, tag)
    return _MODELS[tag]


def own_grid(m27) -> list:
    a1y, a1d, a30 = float(m27.a["1y"]), float(m27.a["1d"]), float(m27.a["30d"])
    g = [float(x) for x in np.linspace(a1y, 1.0, N_GRID)]
    g[0], g[-1] = a1y, 1.0
    return sorted(set(g) | {a1d, a30})


def range_job(job: dict) -> dict:
    """Largest pair_values column over the own grid, per row, pair and column, at one corner-supply combo."""
    t0 = time.time()
    global _CFGS
    if _CFGS is None:
        _CFGS = S.load_all()
    nlg = S.J.nl_grid(_CFGS[1])
    corner, vdd = job["combo"]
    tags = {t: S.tag_of(corner, t, vdd) for t in TEMPS}
    for k in list(_MODELS):                       # keep only this combo's models in memory
        if k not in tags.values():
            del _MODELS[k]
    m27 = _model(tags[27])
    a1y = float(m27.a["1y"])
    grid = own_grid(m27)
    out = {}
    n_pairs = 0
    for row in job["rows"]:
        key = S.parse_ks(row["ks"])
        cols = row["cols"]
        # only the nonlinear grid points the requested columns need (the linear columns do not depend on the grid,
        # and each nonlinear column depends only on its own grid point)
        sub = [g for g in nlg if f"e15|{S.h.nl_label(*g)}" in cols or (g == S.NL14 and "e14_nl" in cols)]
        res = {}
        for tp_t, tr_t in row["pairs"]:
            mp, mr = _model(tags[tp_t]), _model(tags[tr_t])
            best = {c: [-math.inf, None] for c in cols}
            at1y = {}
            for a in grid:
                v = S.pair_values(mp, mr, key, a, sub)[0]
                for c in cols:
                    x = v.get(c)
                    x = math.inf if (x is None or not math.isfinite(float(x))) else float(x)
                    if x > best[c][0]:
                        best[c] = [x, a]
                    if a == a1y:
                        at1y[c] = x
            res[f"{tags[tp_t]}>{tags[tr_t]}"] = {c: [best[c][0], best[c][1], at1y[c]] for c in cols}
            n_pairs += 1
        out[row["ks"]] = res
    return {"combo": [corner, vdd], "a": {"1y": a1y, "1d": float(m27.a["1d"]), "30d": float(m27.a["30d"]),
                                          "n_grid": len(grid)},
            "grid": grid, "values": out, "n_pairs": n_pairs, "elapsed_s": round(time.time() - t0, 1)}


# --------------------------------------------------------------------------------------------- stored records
class Store(S.Store):
    """S4q Store of the S4q run (energies and Monte Carlo records of S4q and the runs S4q reuses), then S4t, S4u
    and the S4v run; the first record of an energy point or a Monte Carlo slot wins."""

    def __init__(self, cfg_q: dict, q_run: Path, tags25: list, later: list):
        super().__init__(cfg_q, q_run, tags25)
        self.e2_sources = {"S4q+reused": len(self.e2)}
        self.e2_later_conflicts = []
        for name, run in later:
            n = 0
            p = run / "energy.json"
            if p.exists():
                for ks, d in json.loads(p.read_text()).items():
                    for tg, v in d.items():
                        k_ = (S.parse_ks(ks), tg)
                        if k_ in self.e2:
                            if abs(self.e2[k_] - float(v)) > 1e-9 * max(1.0, abs(float(v))):
                                self.e2_later_conflicts.append(f"{ks} {tg} {name}: {self.e2[k_]} vs {v}")
                            continue
                        self.e2[k_] = float(v)
                        n += 1
            self.e2_sources[name] = n
        self.mc_sources = {"S4q+reused": len(self.mc_old) + len(self.mc_new)}
        for name, run in later:
            p = run / "mc.json"
            rows = json.loads(p.read_text())["rows"] if p.exists() else []
            for x in rows:
                d, k, inv, w, l = x["hw"]
                self.mc_new.append(dict(x, hw=list(S.hw_of(("_", "_", d, k, inv, w, l))), source=name))
            self.mc_sources[name] = len(rows)
        self.index()


# --------------------------------------------------------------------------------------------- helpers
def rel(a, b) -> float:
    if a == b:
        return 0.0
    return abs(a - b) / max(abs(b), 1e-300)


def combo_list(plan: dict) -> list:
    out = []
    for x in plan["combos"]:
        c, v = x.split("_v")
        out.append((c, int(v) / 100.0))
    return out


# --------------------------------------------------------------------------------------------- main check
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    t_start = time.time()
    run = Path(args.run)
    if not run.is_absolute():
        run = ROOT / run

    vcfg = json.loads((ROOT / "experiments" / "S4v_config.json").read_text())
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    q_run = ROOT / vcfg["reuse"]["s4q_run"]
    t_run = ROOT / vcfg["reuse"]["s4t_run"]
    u_run = ROOT / vcfg["reuse"]["s4u_run"]
    plan = json.loads((q_run / "plan.json").read_text())
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    sp = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    store = Store(cfg_q, q_run, tags25, [("S4t", t_run), ("S4u", u_run), ("S4v", run)])
    sel = S.Selector(cfg_q, plan, sp, store, tags25, guard, False)
    groups = {g["name"]: g for g in S.group_defs(cfg_q, jcfg)}
    cs = cfg_q["clipping_signoff"]
    t_load = time.time() - t_start
    print(f"loaded spaces ({sp.n} rows), stored records ({t_load:.0f} s)", flush=True)

    pb = json.loads((run / "part_b.json").read_text())
    failures, notes = [], []
    checked = {"selections": 0, "designers": 0, "designers_null": 0, "statuses": {},
               "rows_ahead_examined": 0, "rows_ahead_energy_above_cap": 0, "rows_ahead_mc_fail": 0,
               "rows_ahead_range_evaluated": 0, "rows_ahead_range_fail": 0, "rows_ahead_range_fail_mc_missing": 0,
               "rows_ahead_meeting_all": 0,
               "undecidable_energy": 0, "undecidable_mc": 0, "ties_same_E2": 0}
    undecidable = []
    pending_skipped = 0

    # ---- pass 1: everything from stored records; collect the rows whose range is needed
    need = {}            # ks -> {"scns": set, "cols": set}
    tasks = []           # per designer: info needed after the range pass

    def want(i, scn, col):
        ks = sp.keys[i]
        d = need.setdefault(ks, {"scns": set(), "cols": set()})
        d["scns"].add(scn)
        d["cols"].add(col)

    for x in pb["selections"]:
        st = x.get("status")
        checked["statuses"][st] = checked["statuses"].get(st, 0) + 1
        if st != "decided":
            if st == "pending":
                pending_skipped += 1
            continue
        checked["selections"] += 1
        scn, gname = x["scenario"], x["group"]
        g = groups[gname]
        r, col, enc = g["target_lsb"], g["col"], g["enc"]
        tag = {"scenario": scn, "group": gname}
        feas = sel.feasible(scn)
        em = sel.emax(scn, col)
        cv, _ = sel.cvals(scn, enc)
        cmax = np.max(cv, axis=0)
        e2_u = None
        for des, fams, factor in DESIGNERS:
            rec = x.get(des)
            dtag = {**tag, "designer": des}
            if not rec:
                checked["designers_null"] += 1
                notes.append(f"{scn} {gname} {des}: null (not checked)")
                if des == "U":
                    failures.append({**dtag, "why": "decided selection without U"})
                continue
            checked["designers"] += 1
            key = S.parse_ks(rec["ks"])
            if key not in sp.index:
                failures.append({**dtag, "why": "row not in the S4q spaces", "ks": rec["ks"]})
                continue
            i = sp.index[key]
            lim = factor * r * sel.node_guard
            fam_i = str(sel.fam[i])
            if fam_i not in fams:
                failures.append({**dtag, "why": f"family {fam_i} not in {fams}"})
            if rec.get("family") is not None and rec["family"] != fam_i:
                failures.append({**dtag, "why": "stored family differs", "stored": rec["family"], "row": fam_i})
            area = float(sp.area[i])
            if not math.isfinite(area) or rel(area, float(rec["area"])) > TOL_REL:
                failures.append({**dtag, "why": "area differs", "recomputed": area, "stored": rec["area"]})
            if rec.get("limit_lsb") is not None and rel(float(lim[i]), float(rec["limit_lsb"])) > TOL_REL:
                failures.append({**dtag, "why": "limit differs", "recomputed": float(lim[i]),
                                 "stored": rec["limit_lsb"]})
            if not feas[i]:
                failures.append({**dtag, "why": "not feasible at every point of the scenario"})
            if not em[i] <= lim[i]:
                failures.append({**dtag, "why": "error at a(1y) above the limit", "e_over_limit": float(em[i] / lim[i])})
            if rec.get("e_over_limit") is not None and rel(float(em[i] / lim[i]), float(rec["e_over_limit"])) > TOL_REL:
                failures.append({**dtag, "why": "e_over_limit differs", "recomputed": float(em[i] / lim[i]),
                                 "stored": rec["e_over_limit"]})
            if not cmax[i] <= cs["cutoff"][fam_i]:
                failures.append({**dtag, "why": "model clipping above the family cutoff", "clip_max": float(cmax[i]),
                                 "cutoff": cs["cutoff"][fam_i]})
            if rec.get("clip_model_max") is not None and rel(float(cmax[i]), float(rec["clip_model_max"])) > TOL_REL:
                failures.append({**dtag, "why": "clip_model_max differs", "recomputed": float(cmax[i]),
                                 "stored": rec["clip_model_max"]})
            e2 = sel.e2_wc(i, scn)
            if e2 is None:
                failures.append({**dtag, "why": "energy not stored at every point of the scenario",
                                 "missing": sel.e2_missing(i, scn)[:10]})
                e2 = float(rec["e2_wc"])
            elif rel(e2, float(rec["e2_wc"])) > TOL_REL:
                failures.append({**dtag, "why": "E' differs", "recomputed": e2, "stored": rec["e2_wc"]})
            if des == "U":
                e2_u = e2
                cap = math.inf
            else:
                cap = e2_u if e2_u is not None else math.inf
                if not e2 <= cap * (1 + 1e-12):
                    failures.append({**dtag, "why": "E' above E'(U)", "E2": e2, "E2_U": cap})
            # clipping rule from stored records (S4q Selector.clip, Monte Carlo rule)
            cst, _, used = sel.clip(i, scn, enc, fam_i, False)
            if cst != "pass":
                failures.append({**dtag, "why": f"clipping rule from stored records: {cst}", "mc": used})
            smc = rec.get("mc") or {}
            if set(smc) != set(used):
                failures.append({**dtag, "why": "Monte Carlo points differ", "recomputed": sorted(used),
                                 "stored": sorted(smc)})
            for tg, u in used.items():
                s_ = smc.get(tg)
                if s_ and (s_.get("result") != u["result"] or
                           (u["share"] is not None and abs(float(s_.get("share", -1)) - u["share"]) > 1e-12) or
                           abs(float(s_.get("model", -1)) - u["model"]) > 1e-12):
                    failures.append({**dtag, "why": "Monte Carlo decision differs", "point": tg, "recomputed": u,
                                     "stored": s_})
            want(i, scn, col)

            # minimality: rows ahead in the S4q order that meet all stored-record conditions
            ccut = np.array([cs["cutoff"][f] for f in sel.fam])
            pool = feas & np.isin(sel.fam, list(fams)) & (em <= lim) & (cmax <= ccut)
            ahead_range = []
            for j in np.nonzero(pool)[0]:
                if j == i:
                    continue
                aj = float(sp.area[j])
                smaller = aj < area - 1e-12
                same = abs(aj - area) <= 1e-12
                if not (smaller or same):
                    continue
                e2j = sel.e2_wc(j, scn)
                if same:
                    if e2j is None:
                        pass                     # undecidable below
                    elif abs(e2j - e2) <= 1e-12 * max(1.0, abs(e2)):
                        checked["ties_same_E2"] += 1
                        notes.append(f"{scn} {gname} {des}: {sp.keys[j]} ties in area and E' with the selection")
                        continue
                    elif e2j > e2:
                        continue
                checked["rows_ahead_examined"] += 1
                rtag = {**dtag, "row": sp.keys[j], "area": aj, "level": "smaller area" if smaller else "same area"}
                if e2j is None:
                    checked["undecidable_energy"] += 1
                    undecidable.append({**rtag, "why": "energy not stored", "missing": sel.e2_missing(j, scn)[:5]})
                    continue
                if e2j > cap:
                    checked["rows_ahead_energy_above_cap"] += 1
                    continue
                cj, _, usedj = sel.clip(j, scn, enc, str(sel.fam[j]), False)
                if cj == "fail":
                    checked["rows_ahead_mc_fail"] += 1
                    continue
                # Monte Carlo records missing: the range decides the row if it fails (S4v evaluates the range
                # before any new Monte Carlo); otherwise the row is undecidable from stored records
                ahead_range.append((j, e2j, {**rtag, "mc_missing": cj == "pending"}))
                want(j, scn, col)
            tasks.append({"tag": dtag, "rec": rec, "i": i, "lim": lim, "col": col, "scn": scn,
                          "ahead": ahead_range})

    # ---- pass 2: range of the needed rows, in parallel over the combos
    t_r0 = time.time()
    combo_jobs = []
    for corner, vdd in combo_list(plan):
        rows = []
        for ks, d in sorted(need.items()):
            pairs = [(tp, tr) for tp in TEMPS for tr in TEMPS] if "G" in d["scns"] else [(27, t) for t in TEMPS]
            rows.append({"ks": ks, "cols": sorted(d["cols"]), "pairs": pairs})
        if rows:
            combo_jobs.append({"combo": [corner, vdd], "rows": rows})
    rng = {}            # ks -> {pair tag: {col: [max, a, at1y]}}
    grids = {}
    a_info = {}
    n_pairs = 0
    if combo_jobs:
        print(f"range: {len(need)} rows at {len(combo_jobs)} combos with {args.workers} workers", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(range_job, j) for j in combo_jobs]
            for f in as_completed(futs):
                res = f.result()
                cn = S.combo_name(*res["combo"])
                grids[cn] = res["grid"]
                a_info[cn] = res["a"]
                n_pairs += res["n_pairs"]
                for ks, v in res["values"].items():
                    rng.setdefault(ks, {}).update(v)
                print(f"  range at {cn}: {len(res['values'])} rows, {res['n_pairs']} row-pairs "
                      f"({res['elapsed_s']} s)", flush=True)
    t_range = time.time() - t_r0
    all_grid = sorted({a for g in grids.values() for a in g})

    # value at a(1y) against the stored S4q space value (consistency of this recomputation)
    a1y_dev = 0.0
    for ks, pv in rng.items():
        i = sp.index[S.parse_ks(ks)]
        for pk, cols in pv.items():
            tp, tr = pk.split(">")
            for c, (_, _, v1) in cols.items():
                s_ = float(sp.err(tp, tr, c)[i])
                if not math.isfinite(s_) and not math.isfinite(v1):
                    continue
                d = abs(v1 - s_)
                if d > max(1e-9 * abs(s_), 1e-12):
                    failures.append({"why": "recomputed value at a(1y) differs from the S4q space", "row": ks,
                                     "pair": pk, "col": c, "recomputed": v1, "stored": s_})
                if math.isfinite(s_) and s_ != 0:
                    a1y_dev = max(a1y_dev, d / abs(s_))

    def range_over_limit(i, scn, col, lim_i):
        ks = sp.keys[i]
        best = (-math.inf, None, None)
        for tp, tr in sel.ent[scn][0]:
            v = rng.get(ks, {}).get(f"{tp}>{tr}", {}).get(col)
            if v is None:
                return (math.nan, (tp, tr), None)
            if v[0] / lim_i > best[0]:
                best = (v[0] / lim_i, (tp, tr), v[1])
        return best

    # ---- pass 3: range conditions
    designer_out = []
    max_dev_stored = 0.0
    for t in tasks:
        dtag, rec, i, lim, col, scn = t["tag"], t["rec"], t["i"], t["lim"], t["col"], t["scn"]
        ro, pair, a_at = range_over_limit(i, scn, col, float(lim[i]))
        info = {**dtag, "ks": rec["ks"], "range_over_limit": ro, "pair": list(pair) if pair else None, "a": a_at,
                "stored_range_over_limit": rec.get("range_over_limit"), "stored_range_a": rec.get("range_a"),
                "rows_ahead_range_evaluated": len(t["ahead"])}
        if not math.isfinite(ro):
            failures.append({**dtag, "why": "range not evaluated / non-finite", "value": ro})
        elif not ro <= 1 + TOL_LIMIT:
            failures.append({**dtag, "why": "range error above the limit", "range_over_limit": ro, "pair": pair,
                             "a": a_at})
        sr = rec.get("range_over_limit")
        if sr is None:
            failures.append({**dtag, "why": "stored range_over_limit missing"})
        else:
            sa = rec.get("range_a")
            contained = sa is not None and any(abs(a - float(sa)) <= 1e-12 for a in all_grid)
            d = rel(ro, float(sr))
            info["stored_a_in_grid"] = contained
            info["rel_diff_to_stored"] = d
            if contained:
                max_dev_stored = max(max_dev_stored, d)
                if not d <= TOL_RANGE_STORED:
                    failures.append({**dtag, "why": "range_over_limit differs from stored", "recomputed": ro,
                                     "stored": sr, "stored_a": sa})
            else:
                if not ro >= float(sr) - 1e-9:
                    failures.append({**dtag, "why": "recomputed range below stored (stored a not in own grid)",
                                     "recomputed": ro, "stored": sr, "stored_a": sa})
                notes.append(f"{dtag['scenario']} {dtag['group']} {dtag['designer']}: stored a {sa} not in own grid; "
                             f"recomputed {ro:.9g} vs stored {sr:.9g}")
        n_fail = 0
        for j, e2j, rtag in t["ahead"]:
            checked["rows_ahead_range_evaluated"] += 1
            roj, pj, aj = range_over_limit(j, scn, col, float(lim[j]))
            if not math.isfinite(roj):
                undecidable.append({**rtag, "why": "range not evaluated"})
                continue
            if rtag.get("mc_missing"):
                if roj <= 1 + TOL_LIMIT:
                    checked["undecidable_mc"] += 1
                    undecidable.append({**rtag, "why": "Monte Carlo records not stored (range passes)", "E2": e2j,
                                        "range_over_limit": roj})
                else:
                    checked["rows_ahead_range_fail_mc_missing"] += 1
                continue
            if roj <= 1 + TOL_LIMIT:
                checked["rows_ahead_meeting_all"] += 1
                n_fail += 1
                failures.append({**rtag, "why": "row ahead meets all conditions (area/E' order, cap, clipping rule, "
                                                "range)", "E2": e2j, "range_over_limit": roj, "selected": rec["ks"]})
            else:
                checked["rows_ahead_range_fail"] += 1
        info["rows_ahead_meeting_all"] = n_fail
        designer_out.append(info)

    # ratios
    for x in pb["selections"]:
        if x.get("status") != "decided" or not x.get("U"):
            continue
        for des in ("M", "Mplus"):
            if x.get(des) and x.get(f"ratio_{des}") is not None:
                rr = float(x[des]["area"]) / float(x["U"]["area"])
                if rel(rr, float(x[f"ratio_{des}"])) > TOL_REL:
                    failures.append({"scenario": x["scenario"], "group": x["group"], "designer": des,
                                     "why": "ratio differs", "recomputed": rr, "stored": x[f"ratio_{des}"]})

    if checked["designers"] == 0:
        notes.append("no decided designer to check")
    ok = not failures and checked["designers"] > 0
    elapsed = time.time() - t_start
    checked.update({"range_rows": len(need), "range_row_pairs": n_pairs, "max_rel_dev_a1y_vs_space": a1y_dev,
                    "max_rel_dev_range_vs_stored": max_dev_stored, "grid_points_per_combo": a_info,
                    "undecidable": undecidable[:200], "n_undecidable": len(undecidable),
                    "designers_detail": designer_out, "notes": notes[:200],
                    "energy_records_new_by_source": store.e2_sources,
                    "energy_conflicts_S4q_store": len(store.e2_conflicts),
                    "energy_conflicts_later_sources": store.e2_later_conflicts[:50],
                    "mc_records_by_source": store.mc_sources, "mc_duplicates": len(store.duplicates),
                    "mc_duplicates_different": sum("(different)" in d for d in store.duplicates),
                    "timing_s": {"load": round(t_load, 1), "range": round(t_range, 1), "total": round(elapsed, 1)}})
    out = {"run": run.name, "script": "experiments/S4v_independent/s4v_independent_check.py", "pass": ok,
           "failures": failures, "n_failures": len(failures), "checked": checked, "pending_skipped": pending_skipped}
    (run / "independent_check.json").write_text(json.dumps(out, indent=1, default=float))

    print(f"S4v independent check (R4v) of {run.name}; Part B status {pb.get('status')}")
    print(f"  selections decided {checked['selections']}, pending skipped {pending_skipped}, statuses "
          f"{checked['statuses']}")
    print(f"  designers checked {checked['designers']} (null {checked['designers_null']})")
    for d in designer_out:
        print(f"  {d['scenario']} {d['group']} {d['designer']}: {d['ks']} range/limit {d['range_over_limit']:.9g} "
              f"(stored {d['stored_range_over_limit']}) at {d['pair']} a={d['a']}; rows ahead with range evaluated "
              f"{d['rows_ahead_range_evaluated']}, meeting all {d['rows_ahead_meeting_all']}")
    print(f"  rows ahead examined {checked['rows_ahead_examined']}: energy above cap "
          f"{checked['rows_ahead_energy_above_cap']}, Monte Carlo fail {checked['rows_ahead_mc_fail']}, range fail "
          f"{checked['rows_ahead_range_fail']} (+{checked['rows_ahead_range_fail_mc_missing']} without stored Monte "
          f"Carlo), meeting all {checked['rows_ahead_meeting_all']}; undecidable "
          f"energy {checked['undecidable_energy']}, Monte Carlo {checked['undecidable_mc']}; ties {checked['ties_same_E2']}")
    print(f"  range rows {len(need)}, row-pairs {n_pairs}; max rel. dev. at a(1y) vs space {a1y_dev:.2e}; "
          f"vs stored range {max_dev_stored:.2e}")
    print(f"  energy conflicts (later sources) {len(store.e2_later_conflicts)}; MC duplicates different "
          f"{checked['mc_duplicates_different']}")
    for f in failures[:25]:
        print(f"  FAIL: {f}")
    print(f"R4v: {'PASS' if ok else 'FAIL'} ({len(failures)} failures); {elapsed:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
