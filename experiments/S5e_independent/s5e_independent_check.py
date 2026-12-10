"""S5e check R4e (a): independent recomputation of the S5e search results, delay metrics and array choices.

Written from experiments/S5e_protocol.md and experiments/S5e_config.json (and the S4v / S5a protocols and plans)
without reading the S5e or S4v experiment code. Only stored records are used; nothing is simulated.

    python3 experiments/S5e_independent/s5e_independent_check.py --run results/S5e_<stamp>

Writes <run>/independent_check.json and prints a summary.

Inputs (read only):
  - S4q run: plan.json, spaces, energy.json, mc.json, and the records S4q reuses (via S4q_noniso.Store);
  - energies of S4t, S4u, S4v, S4w and of the run; Monte Carlo records of S4t, S4u and of the run;
  - range values of S4v, S4w and of the run (range.json);
  - layouts of S4s, S4x and of the run (cells.json, clean cells only);
  - S5a records (results/S5a_20261209_0021/results.jsonl) and the run's s5a/results.jsonl;
  - E6 overhead.csv (datasets and look-up-table area) and S5c array.json (comparison columns).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as LIB  # noqa: E402

REL_TOL = 1e-9
AREA_TOL = 1e-12
DELAY_QTY = ("settle_max_s", "t_search_s", "e_search_j")
INTERPRETATION = {
    "area_level": "the S4q model area of a row (Spaces.area, the 'area' stored in selections.json); rows of one level "
                  "have equal area within 1e-12; the layout area is used only for the array cost",
    "search_order": "pool rows sorted by (model area, E' worst case over the scenario's 45 points, key); the chosen "
                    "row must meet all conditions, and every row of a smaller area level and every row of the same "
                    "level with a strictly smaller E' must not",
    "pool": "S4q pool of the scenario: feasible at every point (finite e15 at the 45 iso points), family, error at "
            "a(1y) (S4q space, column of the group) <= factor x target x node guard at every error pair, model "
            "clipping (c14/c15 at the programming points) <= family cutoff; restricted to the node of the search",
    "factors": "U: 1.10 g r*, no energy cap; M: g r*, cap E'(u) = the worst-case E' of the stored baseline u",
    "energy_sources": "first record wins in the order: S4q (with the records S4q reuses), S4t, S4u, S4v, S4w, run; "
                      "differing duplicates are reported as conflicts",
    "monte_carlo": "S4q clipping rule (Selector.clip with the S4q Monte Carlo sizes) on stored records only: S4q (and "
                   "reused), then S4t, S4u, then the run's mc.json; a missing record makes the clipping condition "
                   "undecidable",
    "range": "e_range of a (row, pair, column) is element 0 of the stored list [max over the grid, a at the maximum, "
             "a=1, a(1y), a(1d), a(30d)]; per pair the first source in the order S4v, S4w, run is used; a row meets "
             "the condition only with every error pair of the scenario stored and max e_range <= limit; a stored "
             "pair above the limit proves failure; otherwise undecidable",
    "range_over_limit": "max over the scenario's error pairs of e_range / limit; range_pair is the pair where it is "
                        "largest and range_a element 1 of that pair's list",
    "delay_metrics": "per cell, S5a condition and drift end, from the last non-amendment record of (cell, condition, "
                     "a) with each amendment record (amendment 1) applied to the record before it: for a case "
                     "(level, x_prev) whose settling time of a branch is NaN (unsettled) the amendment supplies that "
                     "branch's settling time; every other value keeps the original record. settle max = max over "
                     "cases and both branches; t_search = settle max + t_s (fine pass of the match-line record of "
                     "the cell and condition); energy = p_static_mean_w x t_search + mean over the cases of e_dl_j "
                     "+ c_ml_cell_f x VDD^2 (VDD of the condition)",
    "delay_condition": "M meets the delay condition if at all three conditions and both drift ends each of settle "
                       "max, search time and energy of M is <= that of u (exact comparison of the recomputed "
                       "values); one stored point where M > u proves failure; missing metrics make it undecidable",
    "layout": "a row has a clean layout if a clean entry of its key (normalised) exists in S4s, S4x or the run's "
              "cells.json; if only an entry of the same hardware at the other node exists, that layout is used "
              "(the layout does not depend on the node) and this is counted; a row with a layout entry that is "
              "not clean and no clean one is unbuildable (fails the delay condition); a row with no entry at all "
              "leaves the delay condition undecidable",
    "delay_budget": "for a chosen co-design, the rows ahead of it in the search order that meet every condition "
                    "except the delay condition (delay fail or unbuildable) must be fewer than 8; for "
                    "none_within_budget, walking the search order, 8 such rows must occur before any row meeting "
                    "all conditions",
    "array_cost": "cost = N x layout area_um2 + copies x 51249.152 um^2 at dac_remap, + 0 at supply; copies = 1 "
                  "(shared) or the dataset's feature count (per_feature_column); U* = cheapest available U_n "
                  "(baseline found and with a clean layout), M* = cheapest decided M_{U*,n}; ties broken by node "
                  "order (dac_remap, supply); r_eff = cost(M*)/cost(U*), r_cell = A(M*)/A(U*)",
    "s5c_column": "r_eff_s5c = S5c array.json r_eff of the same scenario, group, dataset and bound with the larger "
                  "table (lut_hi); changed = (U*, M*) differ from the S5c pair (normalised keys)",
    "counts": "per scenario, bound and dataset: N = groups of the scenario with stored choices (pending groups "
              "included, flagged as provisional); Q1e n = r_eff <= 0.80, S5c count = S5c r_eff <= 0.80 over the "
              "same groups; Q2e n = groups with an M*, DELAY_SAFE = M* meeting the recomputed delay condition; "
              "Q3e n = r_cell <= 0.80",
    "tolerances": "stored numbers compared within 1e-9 relative (no absolute floor; exact zeros must match)",
}


# --------------------------------------------------------------------------------------------- helpers
def jload(p: Path):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def rel_dev(a, b) -> float:
    if a is None or b is None:
        return math.inf if (a is None) != (b is None) else 0.0
    a, b = float(a), float(b)
    if not (math.isfinite(a) and math.isfinite(b)):
        return 0.0 if (a == b or (math.isnan(a) and math.isnan(b))) else math.inf
    d = abs(a - b)
    s = max(abs(a), abs(b))
    return 0.0 if s == 0.0 else d / s


def nkey(ks: str) -> tuple:
    return LIB.parse_ks(ks)


def kstr(t: tuple) -> str:
    return LIB.ks_of(t)


class Report:
    def __init__(self):
        self.failures = []
        self.notes = []
        self.max_dev = {}

    def fail(self, where: str, msg: str):
        self.failures.append(f"{where}: {msg}")

    def dev(self, label: str, a, b, where: str):
        d = rel_dev(a, b)
        self.max_dev[label] = max(self.max_dev.get(label, 0.0), d if math.isfinite(d) else 1e300)
        if d > REL_TOL:
            self.fail(where, f"{label}: recomputed {a} vs stored {b} (rel {d:.3g})")
        return d


# --------------------------------------------------------------------------------------------- stored records
class Records:
    def __init__(self, run: Path, rep: Report):
        t0 = time.time()
        self.rep = rep
        self.run = run
        self.cfg5 = jload(ROOT / "experiments" / "S5e_config.json")
        ru = self.cfg5["reuse"]
        cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = LIB.load_all()
        self.cfg, self.jcfg = cfg, jcfg
        s4q = ROOT / ru["s4q_run"]
        self.plan = jload(s4q / "plan.json")
        self.tags25 = LIB.J.all_tags(jcfg)
        self.guard = jload(ROOT / cfg["reuse"]["s4_config"])["cell_model"]["guards"]
        print("loading S4q spaces ...", flush=True)
        self.sp = LIB.Spaces(s4q, self.plan, LIB.J.nl_grid(jcfg))
        print(f"  {self.sp.n} rows ({time.time() - t0:.0f} s)", flush=True)
        self.store = LIB.Store(cfg, s4q, self.tags25)           # S4q (+ reused) energies and Monte Carlo
        self.e2_conflicts = list(self.store.e2_conflicts)
        self.e2_source_counts = {"S4q": len(self.store.e2)}
        for name, p in (("S4t", ROOT / ru["s4t_run"]), ("S4u", ROOT / ru["s4u_run"]), ("S4v", ROOT / ru["s4v_run"]),
                        ("S4w", ROOT / ru["s4w_run"]), ("run", run)):
            f = p / "energy.json"
            n = 0
            if f.exists():
                for ks, d in jload(f).items():
                    k = nkey(ks)
                    for tg, v in d.items():
                        if (k, tg) in self.store.e2:
                            if abs(self.store.e2[(k, tg)] - float(v)) > 1e-9:
                                self.e2_conflicts.append(f"{ks} {tg} {name}")
                        else:
                            self.store.e2[(k, tg)] = float(v)
                            n += 1
            self.e2_source_counts[name] = n
        n_mc = {}
        for name, p in (("S4t", ROOT / ru["s4t_run"]), ("S4u", ROOT / ru["s4u_run"]), ("run", run)):
            f = p / "mc.json"
            rows = jload(f)["rows"] if f.exists() else []
            for x in rows:
                hw = x["hw"]
                if len(hw) == 7:
                    hw = LIB.hw_of(hw)
                else:
                    hw = LIB.hw_of(("_", "_") + tuple(hw))
                self.store.mc_new.append(dict(x, hw=list(hw)))
            n_mc[name] = len(rows)
        self.store.index()
        self.mc_counts = n_mc
        self.mc_duplicates_different = [d for d in self.store.duplicates if "different" in d]
        self.sel = LIB.Selector(cfg, self.plan, self.sp, self.store, self.tags25, self.guard, False)
        self.groups = {g["name"]: g for g in LIB.group_defs(cfg, jcfg)}
        # range values
        print("loading range values ...", flush=True)
        self.range = {}
        self.range_conflicts = []
        self.range_counts = {}
        for name, p in (("S4v", ROOT / ru["s4v_run"] / "range.json"), ("S4w", ROOT / ru["s4w_run"] / "range.json"),
                        ("run", run / "range.json")):
            n = 0
            if p.exists():
                vals = jload(p)["vals"]
                for ks, pairs in vals.items():
                    slot = self.range.setdefault(nkey(ks), {})
                    for pk, cols in pairs.items():
                        if pk in slot:
                            old = slot[pk][0]
                            for c, v in cols.items():
                                if c in old and rel_dev(old[c][0], v[0]) > 1e-9:
                                    self.range_conflicts.append(f"{ks} {pk} {c} {slot[pk][1]} vs {name}")
                                    break
                            continue
                        slot[pk] = (cols, name)
                        n += 1
                del vals
            self.range_counts[name] = n
        # layouts
        self.layout = {}          # norm key -> (area, source, name)
        self.layout_hw = {}       # hw -> (area, source, name)
        self.layout_unclean = {}
        self.layout_conflicts = []
        for name, p in (("S4s", ROOT / ru["s4s_run"] / "cells.json"), ("S4x", ROOT / ru["s4x_run"] / "cells.json"),
                        ("run", run / "cells.json")):
            if not p.exists():
                continue
            for c in jload(p)["cells"]:
                k = nkey(c["cell"])
                if not c.get("clean"):
                    self.layout_unclean.setdefault(k, []).append((name, c.get("name")))
                    continue
                ent = (float(c["area_um2"]), name, c.get("name"))
                if k in self.layout:
                    if abs(self.layout[k][0] - ent[0]) > 1e-9:
                        self.layout_conflicts.append(f"{c['cell']}: {self.layout[k]} vs {ent}")
                    continue
                self.layout[k] = ent
                hw = LIB.hw_of(k)
                if hw in self.layout_hw and abs(self.layout_hw[hw][0] - ent[0]) > 1e-9:
                    self.layout_conflicts.append(f"hw {hw}: {self.layout_hw[hw]} vs {ent} (other node)")
                self.layout_hw.setdefault(hw, ent)
        self.layout_by_other_node = set()
        # delay metrics
        self.s5a_cfg = jload(ROOT / ru["s5a_config"])
        self.vdd = {c["name"]: float(c["vdd"]) for c in self.s5a_cfg["conditions"]}
        self.points = [f"{c['name']}|{a}" for c in self.s5a_cfg["conditions"] for a in ("a1", "a1y")]
        self.metrics = {}         # norm key -> {point: {...}}
        self.metric_src = {}
        self.metric_issues = []
        for name, p in (("S5a", ROOT / ru["s5a_run"] / "results.jsonl"), ("run", run / "s5a" / "results.jsonl")):
            if p.exists():
                self._load_s5a(p, name)
        print(f"records loaded ({time.time() - t0:.0f} s)", flush=True)

    # ------------------------------------------------------------------ S5a metrics
    def _load_s5a(self, path: Path, src: str):
        recs = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
        ml = {}
        seq = {}
        keys = {}
        for r in recs:
            if r.get("kind") == "ml":
                ml[(r["cell"], r["cond"])] = r
            elif r.get("kind") == "cell":
                keys[r["cell"]] = r["key"]
                lst = seq.setdefault((r["cell"], r["cond"], r["a_name"]), [])
                if r.get("amendment"):
                    lst.append(r)
                else:
                    lst[:] = [r]          # a later full record (rerun) replaces the earlier one
        for (cell, cond, an), lst in seq.items():
            base = lst[0]
            rows = [dict(x) for x in base["rows"]]
            for am in lst[1:]:
                idx = {(int(x["level"]), float(x["x_prev"])): x for x in am["rows"]}
                for j, row in enumerate(rows):
                    for b in ("settle_lo_s", "settle_up_s"):
                        v = row[b]
                        if v is None or not math.isfinite(float(v)):
                            n = idx.get((int(row["level"]), float(row["x_prev"])))
                            if n is not None:
                                rows[j][b] = n[b]
            settled = all(r_[b] is not None and math.isfinite(float(r_[b])) for r_ in rows
                          for b in ("settle_lo_s", "settle_up_s"))
            k = nkey(keys[cell])
            m = ml.get((cell, cond))
            pt = f"{cond}|{an}"
            if m is None:
                self.metric_issues.append(f"{src} {cell} {cond}: no match-line record")
                continue
            s = max(max(float(r_["settle_lo_s"]), float(r_["settle_up_s"])) for r_ in rows) if settled else math.nan
            ts = float(m["t_s_s"])
            t = s + ts
            e_dl = sum(float(r_["e_dl_j"]) for r_ in rows) / len(rows)
            c_ml = float(m["c_ml_cell_f"])
            e = float(base["p_static_mean_w"]) * t + e_dl + c_ml * self.vdd[cond] ** 2
            slot = self.metrics.setdefault(k, {})
            if pt in slot and self.metric_src[k][0] != src:
                self.metric_issues.append(f"{kstr(k)} {pt}: records in {self.metric_src[k][0]} and {src}; first used")
                continue
            self.metric_src[k] = (src, cell)
            slot[pt] = {"settle_max_s": s, "t_s_s": ts, "t_search_s": t, "e_search_j": e, "c_ml_cell_f": c_ml,
                        "e_dl_j": e_dl, "settled": settled}

    # ------------------------------------------------------------------ per-row quantities
    def layout_of(self, k: tuple):
        if k in self.layout:
            return "clean", self.layout[k]
        hw = LIB.hw_of(k)
        if hw in self.layout_hw:
            self.layout_by_other_node.add(kstr(k))
            return "clean", self.layout_hw[hw]
        if k in self.layout_unclean:
            return "unclean", None
        return "missing", None


# --------------------------------------------------------------------------------------------- conditions
class Checker:
    def __init__(self, R: Records, rep: Report):
        self.R, self.rep = R, rep
        self.sp, self.sel = R.sp, R.sel
        self.cut = R.cfg["clipping_signoff"]["cutoff"]
        self.node = np.array([k[1] for k in self.sp.key_t])
        self.e2cache = {}

    def e2(self, i: int, scn: str):
        ck = (i, scn)
        if ck not in self.e2cache:
            self.e2cache[ck] = self.sel.e2_wc(i, scn)
        return self.e2cache[ck]

    def limit(self, i: int, g: dict, factor: float) -> float:
        return factor * g["target_lsb"] * self.R.guard[self.sp.key_t[i][1]]

    def pool(self, scn: str, g: dict, fam: str, factor: float, node: str):
        feas = self.sel.feasible(scn)
        em = self.sel.emax(scn, g["col"])
        cv, _ = self.sel.cvals(scn, g["enc"])
        cmax = np.max(cv, axis=0)
        lim = factor * g["target_lsb"] * self.sel.node_guard
        ok = feas & (self.sel.fam == fam) & (em <= lim) & (cmax <= self.cut[fam]) & (self.node == node)
        idx = list(np.nonzero(ok)[0])
        e2 = {i: self.e2(i, scn) for i in idx}
        idx.sort(key=lambda i: (self.sp.area[i], math.inf if e2[i] is None else e2[i], self.sp.keys[i]))
        return idx, em, cmax, lim

    def range_cond(self, i: int, scn: str, g: dict, lim: float):
        stored = self.R.range.get(self.sp.key_t[i], {})
        best, best_pair, best_a, missing = -math.inf, None, None, 0
        for tp, tr in self.sel.ent[scn][0]:
            ent = stored.get(f"{tp}>{tr}")
            if ent is None or g["col"] not in ent[0]:
                missing += 1
                continue
            v = ent[0][g["col"]]
            x = float(v[0]) if v[0] is not None else math.inf
            if not math.isfinite(x):
                x = math.inf
            if x / lim > best:
                best, best_pair, best_a = x / lim, [tp, tr], (float(v[1]) if v[1] is not None else None)
        if best > 1.0:
            st = "fail"
        elif missing:
            st = "undecidable"
        else:
            st = "pass"
        return st, {"range_over_limit": best if best_pair else None, "range_pair": best_pair, "range_a": best_a,
                    "pairs_missing": missing}

    def delay_cond(self, k: tuple, u: tuple):
        lay, ent = self.R.layout_of(k)
        if lay == "unclean":
            return "fail", {"unbuildable": True, "failing": ["unbuildable"]}
        mk, mu = self.R.metrics.get(k, {}), self.R.metrics.get(u, {})
        worst = {q: -math.inf for q in DELAY_QTY}
        failing, missing = [], 0
        for pt in self.R.points:
            a, b = mk.get(pt), mu.get(pt)
            if a is None or b is None or not a["settled"] or not b["settled"]:
                missing += 1
                continue
            for q in DELAY_QTY:
                r = a[q] / b[q]
                worst[q] = max(worst[q], r)
                if a[q] > b[q]:
                    failing.append(f"{q}@{pt}")
        info = {"worst": {q: (v if math.isfinite(v) else None) for q, v in worst.items()}, "failing": failing,
                "points_missing": missing, "layout": lay}
        if failing:
            return "fail", info
        if missing or lay == "missing":
            return "undecidable", info
        return "pass", info

    def evaluate(self, i: int, scn: str, g: dict, factor: float, cap: float, u_key):
        """Status of every condition for one pool row: pass / fail / undecidable."""
        lim = self.limit(i, g, factor)
        conds, info = {}, {}
        e2 = self.e2(i, scn)
        if e2 is None:
            conds["energy"] = "undecidable"
            conds["cap"] = "undecidable"
        else:
            conds["energy"] = "pass"
            conds["cap"] = "pass" if e2 <= cap else "fail"
        fam = str(self.sel.fam[i])
        st, _, used = self.sel.clip(i, scn, g["enc"], fam, False)
        conds["clipping"] = {"pass": "pass", "fail": "fail"}.get(st, "undecidable")
        info["mc"] = used
        st, rinfo = self.range_cond(i, scn, g, lim)
        conds["range"] = st
        info.update(rinfo)
        if u_key is not None:
            st, dinfo = self.delay_cond(self.sp.key_t[i], u_key)
            conds["delay"] = st
            info["delay"] = dinfo
        vals = list(conds.values())
        overall = "fail" if "fail" in vals else ("undecidable" if "undecidable" in vals else "meets")
        non_delay = [v for c, v in conds.items() if c != "delay"]
        delay_rejected = (u_key is not None and conds["delay"] == "fail" and all(v == "pass" for v in non_delay))
        return {"overall": overall, "conds": conds, "info": info, "e2": e2, "lim": lim,
                "delay_rejected": delay_rejected}


# --------------------------------------------------------------------------------------------- searches
def check_search(C: Checker, scn: str, g: dict, label: str, fam: str, node: str, cap: float, u_key, stored: dict,
                 rep: Report) -> dict:
    where = f"{scn}|{g['name']}|{label}"
    factor = 1.10 if fam == "U" else 1.0
    out = {"search": label, "scenario": scn, "group": g["name"]}
    status = stored.get("status") if "ks" not in stored else "chosen"
    out["stored_status"] = status
    if status in (None, "pending"):
        out["result"] = "pending (not checked)"
        return out
    idx, em, cmax, lim_arr = C.pool(scn, g, fam, factor, node)
    out["pool_size"] = len(idx)
    counts = {"meets": 0, "proved_failing": 0, "undecidable": 0}
    by_reason = {}
    undecidable_rows = []
    violations = []

    def tally(i, ev):
        if ev["overall"] == "meets":
            counts["meets"] += 1
            violations.append(C.sp.keys[i])
        elif ev["overall"] == "fail":
            counts["proved_failing"] += 1
            first = next(c for c, v in ev["conds"].items() if v == "fail")
            by_reason[first] = by_reason.get(first, 0) + 1
        else:
            counts["undecidable"] += 1
            undecidable_rows.append({"ks": C.sp.keys[i],
                                     "undecidable": [c for c, v in ev["conds"].items() if v == "undecidable"]})

    delay_rejected = []
    if status == "chosen":
        k = nkey(stored["ks"])
        i = C.sp.index.get(k)
        if i is None:
            rep.fail(where, f"chosen row {stored['ks']} not in the S4q space")
            out["result"] = "fail"
            return out
        if i not in set(idx):
            rep.fail(where, f"chosen row {stored['ks']} not in the pool")
        ev = C.evaluate(i, scn, g, factor, cap, u_key)
        out["chosen"] = {"ks": stored["ks"], "conds": ev["conds"]}
        if ev["overall"] != "meets":
            rep.fail(where, f"chosen row does not meet all conditions: {ev['conds']}")
        rep.dev("area", float(C.sp.area[i]), stored.get("area"), where)
        rep.dev("e2_wc", ev["e2"], stored.get("e2_wc"), where)
        rep.dev("limit_lsb", ev["lim"], stored.get("limit_lsb"), where)
        rep.dev("e_over_limit", float(em[i] / lim_arr[i]), stored.get("e_over_limit"), where)
        rep.dev("clip_model_max", float(cmax[i]), stored.get("clip_model_max"), where)
        rep.dev("range_over_limit", ev["info"]["range_over_limit"], stored.get("range_over_limit"), where)
        if "range_pair" in stored and stored["range_pair"] != ev["info"]["range_pair"]:
            # equal values at two pairs would make the pair ambiguous: accept if the stored pair has the same value
            sp_ = stored["range_pair"]
            ent = C.R.range.get(k, {}).get(f"{sp_[0]}>{sp_[1]}")
            if ent is None or rel_dev(float(ent[0][g["col"]][0]) / ev["lim"], ev["info"]["range_over_limit"]) > REL_TOL:
                rep.fail(where, f"range_pair {sp_} vs recomputed {ev['info']['range_pair']}")
        if "range_a" in stored:
            rep.dev("range_a", ev["info"]["range_a"], stored.get("range_a"), where)
        smc = stored.get("mc", {})
        if set(smc) != set(ev["info"]["mc"]):
            rep.fail(where, f"Monte Carlo points {sorted(smc)} vs recomputed {sorted(ev['info']['mc'])}")
        for tg, x in smc.items():
            y = ev["info"]["mc"].get(tg)
            if y:
                rep.dev("mc_model", y["model"], x.get("model"), where + " " + tg)
                rep.dev("mc_share", y["share"], x.get("share"), where + " " + tg)
                if y["result"] != x.get("result"):
                    rep.fail(where, f"Monte Carlo {tg}: {x.get('result')} vs recomputed {y['result']}")
        if u_key is not None:
            d = ev["info"]["delay"]
            sd = stored.get("delay", {})
            out["chosen"]["delay"] = d
            if sd.get("pass") is not True:
                rep.fail(where, "stored delay.pass is not true for the chosen row")
            for q in DELAY_QTY:
                rep.dev(f"delay_ratio_{q}", d["worst"][q], sd.get("worst", {}).get(q), where)
        a0, e0 = float(C.sp.area[i]), ev["e2"]
        ahead = [j for j in idx if (C.sp.area[j] < a0 - AREA_TOL) or
                 (abs(C.sp.area[j] - a0) <= AREA_TOL and j != i and C.e2(j, scn) is not None and C.e2(j, scn) < e0)]
        ties = [C.sp.keys[j] for j in idx if j != i and abs(C.sp.area[j] - a0) <= AREA_TOL and
                C.e2(j, scn) is not None and e0 is not None and C.e2(j, scn) == e0]
        none_e2_level = [j for j in idx if abs(C.sp.area[j] - a0) <= AREA_TOL and j != i and C.e2(j, scn) is None]
        for j in none_e2_level:                     # same level, E' unknown: could be smaller
            ahead.append(j)
        for j in ahead:
            ev2 = C.evaluate(j, scn, g, factor, cap, u_key)
            tally(j, ev2)
            if ev2["delay_rejected"]:
                delay_rejected.append({"ks": C.sp.keys[j], "failing": ev2["info"]["delay"]["failing"]})
        if ties:
            for t in ties:
                ev2 = C.evaluate(C.sp.index[nkey(t)], scn, g, factor, cap, u_key)
                if ev2["overall"] == "meets":
                    rep.notes.append(f"{where}: row {t} has the same area and E' as the chosen row and also meets "
                                     f"all conditions (tie)")
        out["rows_ahead"] = len(ahead)
        if u_key is not None and len(delay_rejected) >= C.R.cfg5["rule"]["delay_budget_per_search"]:
            rep.fail(where, f"{len(delay_rejected)} rows ahead rejected by delay: the search should have stopped")
    else:  # none / none_within_budget
        budget = C.R.cfg5["rule"]["delay_budget_per_search"]
        n_rej, stop_at = 0, None
        for pos, j in enumerate(idx):
            ev2 = C.evaluate(j, scn, g, factor, cap, u_key)
            if status == "none_within_budget" and stop_at is None:
                if ev2["overall"] == "meets":
                    tally(j, ev2)
                    continue
                if ev2["delay_rejected"]:
                    n_rej += 1
                    delay_rejected.append({"ks": C.sp.keys[j], "failing": ev2["info"]["delay"]["failing"]})
                    if n_rej == budget:
                        stop_at = pos
                tally(j, ev2)
                continue
            if status == "none_within_budget":
                continue                                    # rows after the stop are not part of the claim
            tally(j, ev2)
            if ev2["delay_rejected"]:
                delay_rejected.append({"ks": C.sp.keys[j], "failing": ev2["info"]["delay"]["failing"]})
        if status == "none_within_budget":
            out["delay_rejections_before_stop"] = n_rej
            if stop_at is None:
                rep.fail(where, f"none_within_budget but only {n_rej} rows rejected by delay in the pool")
        elif status != "none":
            rep.fail(where, f"unknown stored status {status}")
    out["counts"] = counts
    out["proved_failing_by_first_condition"] = by_reason
    out["undecidable_rows"] = undecidable_rows
    out["delay_rejected_ahead"] = delay_rejected
    if violations:
        rep.fail(where, f"rows ahead meeting all conditions: {violations[:5]}")
    if undecidable_rows:
        rep.notes.append(f"{where}: {len(undecidable_rows)} undecidable rows ahead")
    # stored list of rejected rows (by delay / unbuildable)
    srej = stored.get("rejected_before", stored.get("rejected"))
    if isinstance(srej, list):
        sk = set()
        for x in srej:
            ks = x.get("ks") if isinstance(x, dict) else x
            if ks:
                sk.add(kstr(nkey(ks)))
        mine = {kstr(nkey(x["ks"])) for x in delay_rejected}
        out["stored_rejected"] = sorted(sk)
        if sk != mine:
            rep.fail(where, f"stored rejected rows {sorted(sk)} vs recomputed delay rejections {sorted(mine)}")
    out["result"] = "pass" if not violations and counts["undecidable"] == 0 else (
        "fail" if violations else "undecidable rows")
    return out


# --------------------------------------------------------------------------------------------- delay metrics
def check_delay(R: Records, run: Path, rep: Report) -> dict:
    out = {"compared": 0, "keys": 0, "issues": list(R.metric_issues)}
    p = run / "delay.json"
    stored = jload(p) if p.exists() else {}
    for ks, ent in stored.items():
        k = nkey(ks)
        out["keys"] += 1
        mine = R.metrics.get(k)
        if mine is None:
            rep.fail(f"delay {ks}", "no S5a-format records for this key")
            continue
        for pt, m in ent.get("metrics", {}).items():
            x = mine.get(pt)
            if x is None:
                rep.fail(f"delay {ks}", f"point {pt} missing in records")
                continue
            for q in ("settle_max_s", "t_s_s", "t_search_s", "e_search_j", "c_ml_cell_f"):
                if q in m:
                    rep.dev(f"delay_{q}", x[q], m[q], f"delay {ks} {pt}")
                    out["compared"] += 1
            if "settled" in m and bool(m["settled"]) != bool(x["settled"]):
                rep.fail(f"delay {ks} {pt}", "settled flag differs")
        missing = [pt for pt in R.points if pt not in ent.get("metrics", {})]
        if missing:
            out["issues"].append(f"{ks}: delay.json lacks {missing}")
    # S5a cells: recomputed against the S5a per-cell table
    s5a_dec = ROOT / R.cfg5["reuse"]["s5a_run"] / "decision.json"
    n = 0
    if s5a_dec.exists():
        for pc in jload(s5a_dec)["per_cell"]:
            x = R.metrics.get(nkey(pc["key"]), {}).get(f"{pc['cond']}|{pc['a_name']}")
            if x is None:
                rep.fail("delay S5a", f"{pc['cell']} {pc['cond']} {pc['a_name']} not recomputed")
                continue
            for q in ("settle_max_s", "t_search_s", "e_search_j", "c_ml_cell_f", "t_s_s"):
                rep.dev(f"s5a_{q}", x[q], pc[q], f"S5a per_cell {pc['cell']} {pc['cond']} {pc['a_name']}")
                n += 1
    out["s5a_per_cell_compared"] = n
    out["cells_recomputed"] = len(R.metrics)
    out["unsettled_after_amendments"] = sorted(kstr(k) for k, d in R.metrics.items()
                                               if any(not v["settled"] for v in d.values()))
    return out


# --------------------------------------------------------------------------------------------- array choices
def check_arrays(C: Checker, R: Records, run: Path, sels: list, rep: Report) -> dict:
    out = {"choices_compared": 0, "groups": [], "counts": {}}
    ru = R.cfg5["reuse"]
    ds = []
    lut = []
    with open(ROOT / ru["e6_run"] / "overhead.csv", newline="") as f:
        for row in csv.DictReader(f):
            if row["dataset"]:
                ds.append({"dataset": row["dataset"], "cells": float(row["cells"]), "features": int(row["features"])})
            if row.get("lut_area_um2_ff"):
                lut.append(float(row["lut_area_um2_ff"]))
    lut_area = max(lut)
    if abs(lut_area - 51249.152) > 1e-6:
        rep.fail("arrays", f"larger E6 table {lut_area} != 51249.152")
    out["lut_area_um2"] = lut_area
    out["datasets"] = ds
    s5c = jload(ROOT / ru["s5c_run"] / "array.json")
    s5c_g = {(x["set"], x["group"]): x for x in s5c["groups"]}
    dec_p = run / "decision.json"
    dec = jload(dec_p) if dec_p.exists() else {}
    dec_groups = {(x["scenario"], x["group"]): x for x in dec.get("groups", [])}
    bounds = (("shared", lambda d: 1), ("per_feature_column", lambda d: d["features"]))
    tally = {}
    for s in sels:
        scn, gname = s["scenario"], s["group"]
        where = f"arrays {scn}|{gname}"
        provisional = s.get("status") != "decided"
        U = {}
        for n, x in (s.get("U") or {}).items():
            if isinstance(x, dict) and "ks" in x:
                lay, ent = R.layout_of(nkey(x["ks"]))
                if lay == "clean":
                    U[n] = (x["ks"], ent[0])
        nodes = list(R.cfg5["nodes"])
        mine = {}
        for d in ds:
            for b, cp in bounds:
                P = {"dac_remap": cp(d) * lut_area, "supply": 0.0}
                res = {"dataset": d["dataset"], "bound": b}
                cu = [(d["cells"] * U[n][1] + P[n], nodes.index(n), n) for n in U]
                if not cu:
                    res["status"] = "no_U"
                    mine[(d["dataset"], b)] = res
                    continue
                cost_u, _, un = min(cu)
                res.update({"U": U[un][0], "U_node": un, "cost_U": cost_u})
                cm = []
                pending_m = False
                for n in nodes:
                    x = (s.get("M") or {}).get(f"{un}>{n}")
                    if x is None or (isinstance(x, dict) and x.get("status") == "pending"):
                        pending_m = True
                        continue
                    if "ks" in x:
                        lay, ent = R.layout_of(nkey(x["ks"]))
                        if lay != "clean":
                            rep.fail(where, f"M {x['ks']} chosen without a clean layout")
                            continue
                        cm.append((d["cells"] * ent[0] + P[n], nodes.index(n), n, x["ks"], ent[0]))
                res["pending_M_search"] = pending_m
                if not cm:
                    res["status"] = "no_M"
                else:
                    cost_m, _, mn, mks, ma = min(cm)
                    dst, dinfo = C.delay_cond(nkey(mks), nkey(U[un][0]))
                    res.update({"status": "chosen", "M": mks, "M_node": mn, "cost_M": cost_m,
                                "r_eff": cost_m / cost_u, "r_cell": ma / U[un][1], "delay_pass": dst == "pass",
                                "delay_worst": dinfo.get("worst")})
                sg = s5c_g.get((scn, gname))
                if sg:
                    arr = next((a for a in sg["arrays"] if a["dataset"] == d["dataset"] and a["lut_copies"] == b
                                and a["lut"] == "lut_hi"), None)
                    res["r_eff_s5c"] = arr["r_eff"] if arr else None
                    if res.get("status") == "chosen":
                        res["changed"] = (kstr(nkey(sg["U"])), kstr(nkey(sg["M"]))) != \
                            (kstr(nkey(res["U"])), kstr(nkey(res["M"])))
                mine[(d["dataset"], b)] = res
                key_t = (scn, b, d["dataset"])
                t = tally.setdefault(key_t, {"N": 0, "q1": 0, "q1_s5c": 0, "co": 0, "safe": 0, "q3": 0,
                                             "provisional": 0})
                t["N"] += 1
                t["provisional"] += int(provisional or pending_m)
                if res.get("r_eff_s5c") is not None and res["r_eff_s5c"] <= 0.80:
                    t["q1_s5c"] += 1
                if res.get("status") == "chosen":
                    t["co"] += 1
                    t["safe"] += int(res["delay_pass"])
                    t["q1"] += int(res["r_eff"] <= 0.80)
                    t["q3"] += int(res["r_cell"] <= 0.80)
        # compare with the stored choices
        dg = dec_groups.get((scn, gname))
        if dg is None:
            out["groups"].append({"scenario": scn, "group": gname, "stored": False, "provisional": provisional})
            continue
        for c in dg.get("choices", []):
            r = mine.get((c["dataset"], c["bound"]))
            w = f"{where} {c['dataset']} {c['bound']}"
            if r is None:
                rep.fail(w, "stored choice for an unknown dataset/bound")
                continue
            out["choices_compared"] += 1
            if c.get("status") != r.get("status"):
                rep.fail(w, f"status {c.get('status')} vs recomputed {r.get('status')}")
                continue
            for f_ in ("U", "M"):
                if f_ in c and c[f_] is not None and r.get(f_) is not None and nkey(c[f_]) != nkey(r[f_]):
                    rep.fail(w, f"{f_} {c[f_]} vs recomputed {r[f_]}")
            for f_ in ("U_node", "M_node"):
                if f_ in c and c[f_] != r.get(f_):
                    rep.fail(w, f"{f_} {c[f_]} vs recomputed {r.get(f_)}")
            for f_ in ("cost_U", "cost_M", "r_eff", "r_cell", "r_eff_s5c"):
                if f_ in c:
                    rep.dev(f"array_{f_}", r.get(f_), c[f_], w)
            if "changed" in c and r.get("changed") is not None and bool(c["changed"]) != bool(r["changed"]):
                rep.fail(w, f"changed {c['changed']} vs recomputed {r['changed']}")
            if "delay" in c and r.get("status") == "chosen":
                if bool(c["delay"].get("pass")) != bool(r["delay_pass"]):
                    rep.fail(w, f"delay pass {c['delay'].get('pass')} vs recomputed {r['delay_pass']}")
                for q in DELAY_QTY:
                    if q in c["delay"].get("worst", {}):
                        rep.dev(f"array_delay_{q}", r["delay_worst"][q], c["delay"]["worst"][q], w)
        missing = set(mine) - {(c["dataset"], c["bound"]) for c in dg.get("choices", [])}
        if missing:
            rep.fail(where, f"choices not stored for {sorted(missing)}")
        out["groups"].append({"scenario": scn, "group": gname, "stored": True, "provisional": provisional,
                              "choices": list(mine.values())})
    # labels
    labels = dict(dec.get("labels_if_gate_passed", {}))
    labels.update(dec.get("labels", {}) or {})
    for (scn, b, dn), t in tally.items():
        q1 = f"ARRAY_ADVANTAGE_{t['q1']}/{t['N']} (S5c {t['q1_s5c']}/{t['N']})"
        q2 = f"CO_DESIGN_EXISTS_{t['co']}/{t['N']}; DELAY_SAFE_{t['safe']}/{t['co']}"
        q3 = f"CELL_ADVANTAGE_{t['q3']}/{t['N']}"
        out["counts"][f"{scn}|{b}|{dn}"] = {"Q1e": q1, "Q2e": q2, "Q3e": q3, "provisional_groups": t["provisional"]}
        for q, v in (("Q1e", q1), ("Q2e", q2), ("Q3e", q3)):
            sk = f"{q}|{scn}|{b}|{dn}"
            if sk in labels:
                if labels[sk] != v:
                    rep.fail("labels", f"{sk}: stored '{labels[sk]}' vs recomputed '{v}'")
            elif labels:
                rep.notes.append(f"labels: {sk} not stored")
    out["labels_compared"] = len(labels)
    return out


# --------------------------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = Path(args.run)
    if not run.is_absolute():
        run = (Path.cwd() / run) if (Path.cwd() / run).exists() else ROOT / run
    t0 = time.time()
    rep = Report()
    sel_p = run / "selections.json"
    if not sel_p.exists():
        print(f"{sel_p} does not exist yet")
        return 2
    sj = jload(sel_p)
    R = Records(run, rep)
    C = Checker(R, rep)
    searches = []
    nodes = list(R.cfg5["nodes"])
    for s in sj["selections"]:
        scn, gname = s["scenario"], s["group"]
        g = R.groups[gname]
        Us = s.get("U") or {}
        for n in nodes:
            x = Us.get(n)
            if x is None:
                searches.append({"search": f"U {n}", "scenario": scn, "group": gname, "result": "pending (absent)"})
                continue
            print(f"{scn} {gname} U {n} ...", flush=True)
            searches.append(check_search(C, scn, g, f"U {n}", "U", n, math.inf, None, x, rep))
        Ms = s.get("M") or {}
        for u in nodes:
            ux = Us.get(u)
            avail = isinstance(ux, dict) and "ks" in ux and R.layout_of(nkey(ux["ks"]))[0] == "clean"
            for n in nodes:
                lab = f"{u}>{n}"
                x = Ms.get(lab)
                if not avail:
                    if x is not None and (isinstance(x, dict) and ("ks" in x or x.get("status") in
                                                                    ("none", "none_within_budget"))):
                        rep.fail(f"{scn}|{gname}|M {lab}", "co-design search stored for a baseline that is not "
                                                            "available")
                    continue
                if x is None:
                    searches.append({"search": f"M {lab}", "scenario": scn, "group": gname,
                                     "result": "pending (absent)"})
                    continue
                cap = C.e2(C.sp.index[nkey(ux["ks"])], scn)
                print(f"{scn} {gname} M {lab} ...", flush=True)
                searches.append(check_search(C, scn, g, f"M {lab}", "M", n, cap, nkey(ux["ks"]), x, rep))
    delay = check_delay(R, run, rep)
    arrays = check_arrays(C, R, run, sj["selections"], rep)
    checked = [x for x in searches if not str(x.get("result", "")).startswith("pending")]
    totals = {"searches": len(searches), "checked": len(checked),
              "pending": len(searches) - len(checked),
              "rows_proved_failing": sum(x.get("counts", {}).get("proved_failing", 0) for x in checked),
              "rows_undecidable": sum(x.get("counts", {}).get("undecidable", 0) for x in checked),
              "rows_meeting_all_ahead": sum(x.get("counts", {}).get("meets", 0) for x in checked),
              "rows_delay_rejected": sum(len(x.get("delay_rejected_ahead", [])) for x in checked)}
    passed = not rep.failures and totals["rows_undecidable"] == 0
    out = {"check": "S5e R4e (a)", "run": str(run), "pass": passed,
           "complete": totals["pending"] == 0 and sj.get("status") == "decided",
           "run_status": sj.get("status"),
           "totals": totals, "failures": rep.failures, "notes": rep.notes,
           "max_rel_dev": rep.max_dev,
           "records": {"energy_rows_added": R.e2_source_counts, "energy_conflicts": R.e2_conflicts,
                       "mc_rows_added": R.mc_counts, "mc_duplicates_different": R.mc_duplicates_different,
                       "range_pairs": R.range_counts, "range_conflicts": R.range_conflicts[:50],
                       "n_range_conflicts": len(R.range_conflicts),
                       "layout_conflicts": R.layout_conflicts,
                       "layouts_from_other_node": sorted(R.layout_by_other_node)},
           "searches": searches, "delay": delay, "arrays": arrays,
           "interpretation": INTERPRETATION, "elapsed_s": round(time.time() - t0, 1)}
    (run / "independent_check.json").write_text(json.dumps(out, indent=1, default=float, allow_nan=True) + "\n",
                                                 encoding="utf-8")
    print(f"\nS5e R4e (a) on {run.name}: {'PASS' if passed else 'FAIL'} (run status {sj.get('status')}, "
          f"complete {out['complete']})")
    print(f"  searches {totals['searches']} (checked {totals['checked']}, pending {totals['pending']}); rows ahead: "
          f"proved failing {totals['rows_proved_failing']}, undecidable {totals['rows_undecidable']}, meeting all "
          f"{totals['rows_meeting_all_ahead']}; delay rejections {totals['rows_delay_rejected']}")
    for x in searches:
        c = x.get("counts", {})
        print(f"  {x['scenario']} {x['group']} {x['search']}: {x.get('stored_status', '')} -> {x['result']}"
              + (f" (pool {x.get('pool_size')}, ahead {x.get('rows_ahead', '-')}, fail {c.get('proved_failing')}, "
                 f"undecidable {c.get('undecidable')}, by {x.get('proved_failing_by_first_condition')})" if c else ""))
    print(f"  delay: {delay['keys']} keys, {delay['compared']} values vs delay.json; "
          f"{delay['s5a_per_cell_compared']} vs S5a per_cell; issues {len(delay['issues'])}")
    print(f"  arrays: {arrays['choices_compared']} choices compared, {arrays['labels_compared']} labels")
    print(f"  max rel dev: " + ", ".join(f"{k} {v:.2g}" for k, v in sorted(rep.max_dev.items())))
    for f_ in rep.failures[:40]:
        print("  FAIL", f_)
    for n_ in rep.notes[:20]:
        print("  note", n_)
    print(f"  elapsed {out['elapsed_s']} s")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
