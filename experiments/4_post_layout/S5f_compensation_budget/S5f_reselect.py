"""S5f: the S5e selections with the error budget of the compensation itself at every point of the drift range.

    python3 experiments/S5f_reselect.py init [--smoke]                 # prints results/S5f_<stamp>
    python3 experiments/S5f_reselect.py run --run results/S5f_<stamp> [--budget-min 80]
    python3 experiments/S5f_reselect.py decide --run results/S5f_<stamp>

Plan: experiments/S5f_config.json; written description: experiments/S5f_protocol.md. The rule is that of S5e
(experiments/S5e_reselect.py) with the drift-range condition replaced by the S1 budget condition; the terms are in
experiments/S5f_terms.py.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import tempfile
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402
import S4s_layout as LAY  # noqa: E402
import S4v_drift_range as V  # noqa: E402
import S4w_pcm_range as W  # noqa: E402
import S5e_reselect as E  # noqa: E402
import S5f_terms as T  # noqa: E402
from pcm_acam.io_utils import environment_info, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S5f_config.json"
PROTOCOL = ROOT / "experiments" / "S5f_protocol.md"
CODE = Path(__file__).resolve()
CFG = json.loads(CFG_PATH.read_text())
ECFG = E.CFG
E_RUN = ROOT / CFG["reuse"]["s5e_run"]
S1CFG = json.loads((ROOT / CFG["reuse"]["s1_config"]).read_text())
FF_UM2 = 20.0192
LUT8_UM2 = 2 ** 8 * 8 * FF_UM2
LUT10_UM2 = E.LUT_UM2
PREFETCH = CFG["prefetch_rows"]
COMBO_ORDER: List[str] = []
TOL = 1e-12


def hashes(cfg_q: dict) -> Dict[str, str]:
    files = [CFG_PATH, PROTOCOL, CODE, ROOT / "experiments" / "S5f_terms.py", ROOT / "experiments" / "S1_budget.py",
             ROOT / CFG["reuse"]["s1_config"], ROOT / CFG["reuse"]["s1_run"] / "replica.json"]
    out = {str(p.relative_to(ROOT)): sha256_file(p) for p in files}
    out.update(E.hashes(cfg_q))
    return out


# ----------------------------------------------------------------------------------------------- records
class Layouts(E.Layouts):
    """Clean layouts of S4s, S4x and S5e, and this run's new ones (names f000, f001, ...)."""

    def __init__(self, run: Path):
        super().__init__(run)
        for c in json.loads((E_RUN / "cells.json").read_text())["cells"]:
            if c.get("clean"):
                self.idx.setdefault(c["cell"], dict(c, mag=str((E_RUN / "cells" / c["name"] / f"{c['name']}.mag")
                                                             .relative_to(ROOT)), src="S5e"))
            else:
                self.failed.add(c["cell"])
        for c in self.new:
            if c.get("clean"):
                self.idx[c["cell"]]["src"] = "S5f"

    def make(self, ks: str, log) -> bool:
        inv = LAY.AREA.inverters()
        name = f"f{len(self.new):03d}"
        work = Path(tempfile.mkdtemp(prefix="S5f_lay_"))
        rec, res = LAY.cell_job((name, ks, LAY.sizes_nm(ks, inv), str(work / name)))
        if res is not None:
            d = self.run / "cells" / name
            d.mkdir(parents=True)
            LAY.gds_and_plot(name, Path(rec["dir"]), d, res,
                             f"{name} {ks}  {rec['w_nm'] / 1000:.2f} x {rec['h_nm'] / 1000:.2f} um")
            rec["files"] = sorted(p.name for p in d.iterdir() if p.is_file())
        rec["footprint_um2"] = LAY.AREA.area(LAY.AREA.devices(ks, inv))
        rec.pop("dir", None)
        if rec.get("S2"):
            rec["S2"].pop("dir", None)
        self.new.append(rec)
        write_json(self.path, {"cells": self.new})
        if rec.get("clean"):
            self.idx[ks] = dict(rec, mag=str((self.run / "cells" / name / f"{name}.mag").relative_to(ROOT)), src="S5f")
        else:
            self.failed.add(ks)
        log(f"layout {name} {ks}: clean={rec.get('clean')} area={rec.get('area_um2')} ({rec['seconds']} s)")
        return bool(rec.get("clean"))


class Delay(E.Delay):
    """Delay metrics: S5a records, the S5e records, then this run's evaluations (delay.json)."""

    def __init__(self, run: Path):
        super().__init__(run)
        self.base = dict(self.base, **json.loads((E_RUN / "delay.json").read_text()))


# ----------------------------------------------------------------------------------------------- terms
def tt_model():
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.J.load_cfgs()
    return S.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, "tt27"), cfg4


def build_terms(run: Path, log) -> dict:
    """terms.json: the drift grid, the replica Monte Carlo at every grid point, R2f and R3f."""
    path = run / "terms.json"
    if path.exists():
        return json.loads(path.read_text())
    m, cfg4 = tt_model()
    a1y, a1d, a30d = m.a["1y"], m.a["1d"], m.a["30d"]
    grid = V.a_grid(a1y, a1d, a30d)
    t1 = time.time()
    rep = T.replica_table(cfg4, S1CFG["replica_mc"], grid, {"1y": a1y, "1d": a1d, "30d": a30d}, lambda *a, **k: None)
    log(f"terms: replica Monte Carlo at {len(grid)} drift factors ({time.time() - t1:.0f} s)")
    s1rep = json.loads((ROOT / CFG["reuse"]["s1_run"] / "replica.json").read_text())
    r1y = next(r for r in rep if abs(r["a"] - a1y) <= TOL)
    r2 = {"pass": r1y["raw"] == s1rep, "time_key": r1y["time_key"]}
    terms = T.Terms(CFG["rule"]["setting"], rep, m.g_lo, m.dg)
    rows, worst = [], 0.0
    for r in json.loads((ROOT / CFG["reuse"]["s1_run"] / "tt_selection.json").read_text())["rows"]:
        if r["setting"] != "reference":
            continue
        for role in ("U", "M"):
            x = r.get(role)
            if not x:
                continue
            nom = m.lo_curves(x["div"][0], x["div"][1], x["k"])[0]
            mine = {"e_rep": terms.e_rep(a1y, "l16"), "e_dl": terms.e_dl(nom, x["d_v"], x["node"], a1y)["l16"],
                    "e_sl": terms.e_sl(a1y, x["d_v"], x["node"], "l16") if x["node"] == "supply" else 0.0}
            for k_, v in mine.items():
                d_ = abs(v - x[k_]) / abs(x[k_]) if x[k_] else abs(v)
                worst = max(worst, d_)
                rows.append({"target": r["target_lsb"], "role": role, "term": k_, "s5f": v, "s1": x[k_]})
    r3 = {"pass": bool(rows) and worst <= 1e-9, "compared": len(rows), "worst_rel_dev": worst}
    out = {"grid": grid, "a": {"1y": a1y, "1d": a1d, "30d": a30d}, "g_lo": m.g_lo, "dg": m.dg,
           "setting": CFG["rule"]["setting"], "replica": rep, "R2f": r2, "R3f": {**r3, "rows": rows},
           "e_rep": [{"a": a_, **v} for a_, v in terms.rep]}
    write_json(path, out, indent=1)
    log(f"R2f: {'pass' if r2['pass'] else 'FAIL'}; R3f: {'pass' if r3['pass'] else 'FAIL'} ({len(rows)} terms)")
    return out


def terms_of(td: dict) -> T.Terms:
    return T.Terms(td["setting"], td["replica"], td["g_lo"], td["dg"])


# ----------------------------------------------------------------------------------------------- worker jobs
def _job_setup(combo):
    if V._CFGS is None:
        V._model(S.tag_of(combo[0], 27, combo[1]))
    corner, vdd = combo
    tags = {t: S.tag_of(corner, t, vdd) for t in V.TEMPS}
    m27 = V._model(tags[27])
    a1y, a1d, a30d = m27.a["1y"], m27.a["1d"], m27.a["30d"]
    return tags, (a1y, a1d, a30d), V.a_grid(a1y, a1d, a30d)


def _check_grid(ag, grid):
    if len(ag) != len(grid) or any(abs(x - y) > TOL for x, y in zip(ag, grid)):
        raise RuntimeError("drift grid of the combo differs from terms.json")


def _dl_curves(terms, mr, key, ag):
    fam, node, d, k, inv, w, l = key
    nom = mr.lo_curves(w, l, k)[0]
    v = [terms.e_dl(nom, d, node, a) for a in ag]
    return {"l16": [x["l16"] for x in v], "l15": [x["l15"] for x in v]}


def edl_job(job: dict) -> dict:
    """Data-line terms of rows at read points of one combo, over the drift grid."""
    t0 = time.time()
    tags, _, ag = _job_setup(job["combo"])
    _check_grid(ag, job["terms"]["grid"])
    terms = terms_of(job["terms"])
    out = {}
    for row in job["rows"]:
        key = S.parse_ks(row["ks"])
        out[row["ks"]] = {tg: _dl_curves(terms, V._model(tg), key, ag) for tg in row["tags"]}
    return {"edl": out, "elapsed_s": round(time.time() - t0, 1)}


def _fin(x: float) -> float:
    return x if math.isfinite(x) else math.inf


def exact_job(job: dict) -> dict:
    """The S4v range job of one combo (same values and record), plus the budget value of every column and the
    data-line terms of the read points."""
    t0 = time.time()
    tags, (a1y, a1d, a30d), ag = _job_setup(job["combo"])
    grid_nl = S.J.nl_grid(V._CFGS[1])
    _check_grid(ag, job["terms"]["grid"])
    terms = terms_of(job["terms"])
    guard = job["guard"]
    out, bud, edl = {}, {}, {}
    for row in job["rows"]:
        key = S.parse_ks(row["ks"])
        fam, node, d, k, inv, w, l = key
        g = guard[node]
        res, bres, dls = {}, {}, {}
        for tp, tr in row["pairs"]:
            mp, mr = V._model(tags[tp]), V._model(tags[tr])
            if tags[tr] not in dls:
                dls[tags[tr]] = _dl_curves(terms, mr, key, ag)
            dl = dls[tags[tr]]
            vals = [S.pair_values(mp, mr, key, a, grid_nl)[0] for a in ag]
            rec, brec = {}, {}
            for c in vals[0].keys():
                xs = [v[c] for v in vals]
                j = int(np.argmax(xs))
                rec[c] = [float(xs[j]), float(ag[j]), float(xs[0]), float(xs[ag.index(a1y)]),
                          float(xs[ag.index(a1d)]), float(xs[ag.index(a30d)])]
                ls = T.lk(c)
                bs = [math.sqrt((_fin(float(x)) / g) ** 2 + terms.e_add(a, d, node, ls, dl[ls][i]) ** 2)
                      for i, (x, a) in enumerate(zip(xs, ag))]
                jb = int(np.argmax(bs))
                brec[c] = [float(bs[jb]), float(ag[jb])]
            res[f"{tags[tp]}>{tags[tr]}"] = rec
            bres[f"{tags[tp]}>{tags[tr]}"] = brec
        out[row["ks"]] = res
        bud[row["ks"]] = bres
        edl[row["ks"]] = dls
    return {"combo": list(job["combo"]), "a": {"1y": a1y, "1d": a1d, "30d": a30d, "n_grid": len(ag)}, "rows": out,
            "budget": bud, "edl": edl, "elapsed_s": round(time.time() - t0, 1)}


# ----------------------------------------------------------------------------------------------- budget store
class Budget:
    """Exact budget values (budget.json: ks -> pair -> col -> [B, a]) and data-line terms (edl.json: ks -> read
    tag -> level set -> values over the grid); decisions of the budget condition."""

    def __init__(self, run: Path, td: dict, guard: dict):
        self.run = run
        self.td = td
        self.terms = terms_of(td)
        self.grid = td["grid"]
        self.a1y, self.a1d, self.a30d = td["a"]["1y"], td["a"]["1d"], td["a"]["30d"]
        self.guard = guard
        self.bpath, self.epath = run / "budget.json", run / "edl.json"
        self.bud: Dict[str, dict] = json.loads(self.bpath.read_text()) if self.bpath.exists() else {}
        self.edl: Dict[str, dict] = json.loads(self.epath.read_text()) if self.epath.exists() else {}
        self.r4 = json.loads((run / "r4f.json").read_text()) if (run / "r4f.json").exists() else {"rows": []}
        self._rep = {ls: [self.terms.e_rep(a, ls) for a in self.grid] for ls in ("l16", "l15")}

    def idx(self, a: float) -> int:
        for i, x in enumerate(self.grid):
            if abs(x - a) <= TOL:
                return i
        raise KeyError(a)

    def save(self) -> None:
        for p, obj in ((self.bpath, self.bud), (self.epath, self.edl), (self.run / "r4f.json", self.r4)):
            tmp = p.with_suffix(".tmp")
            write_json(tmp, S.s4.clean(obj))
            tmp.replace(p)

    def add_curve(self, i: int, d_v: float, node: str, ls: str, dl: Optional[List[float]]) -> float:
        a = self.grid[i]
        x = self._rep[ls][i] ** 2 + self.terms.e_sl(a, d_v, node, ls) ** 2
        if dl is not None:
            x += dl[i] ** 2
        return math.sqrt(x)

    def bounds(self, ks: str, pair: str, col: str, std: dict, g: float, d_v: float, node: str):
        """(lower, upper or None, has_dl) of the budget value from the stored S4v-format values."""
        r = std[col]
        ls = T.lk(col)
        dl_all = self.edl.get(ks, {}).get(pair.split(">")[1])
        dl = dl_all[ls] if dl_all else None
        pts = [(r[0], r[1]), (r[2], 1.0), (r[3], self.a1y), (r[4], self.a1d), (r[5], self.a30d)]
        lo = max(math.sqrt((_fin(e) / g) ** 2 + self.add_curve(self.idx(a), d_v, node, ls, dl) ** 2)
                 for e, a in pts)
        if dl is None:
            return lo, None, False
        hi = math.sqrt((_fin(r[0]) / g) ** 2 + max(self.add_curve(i, d_v, node, ls, dl)
                                                   for i in range(len(self.grid))) ** 2)
        return lo, hi, True

    def row_status(self, ks: str, key: tuple, ent: List[tuple], col: str, L: float, lim: float, std_all: dict,
                   zero: bool) -> dict:
        fam, node, d, k, inv, w, l = key
        g = self.guard[node]
        st = {"fail": False, "pass": False, "need_std": [], "need_edl": set(), "need_exact": [], "vals": {}}
        undecided = []
        for tp, tr in ent:
            pair = f"{tp}>{tr}"
            std = std_all.get(pair)
            if zero:
                if std is None:
                    st["need_std"].append((tp, tr))
                    continue
                x = _fin(std[col][0])
                if x > lim:
                    st["fail"] = True
                    return st
                st["vals"][pair] = (x / g, True)
                continue
            ex = self.bud.get(ks, {}).get(pair, {}).get(col)
            if ex is not None:
                if ex[0] > L:
                    st["fail"] = True
                    return st
                st["vals"][pair] = (ex[0], True)
                continue
            if std is None:
                st["need_std"].append((tp, tr))
                continue
            lo, hi, has_dl = self.bounds(ks, pair, col, std, g, d, node)
            if lo > L:
                st["fail"] = True
                return st
            if not has_dl:
                st["need_edl"].add(tr)
                continue
            if hi <= L:
                st["vals"][pair] = (hi, False)
                continue
            undecided.append((tp, tr))
        if not st["need_std"] and not st["need_edl"]:
            st["need_exact"] = undecided
            st["pass"] = not undecided
        return st

    def add_exact(self, r: dict, rng_before: Dict[str, dict]) -> None:
        """Store the exact values of a job; R4f: bounds and equality with S4v-format values stored before."""
        for ks, d in r["edl"].items():
            self.edl.setdefault(ks, {}).update(d)
        for ks, prs in r["budget"].items():
            key = S.parse_ks(ks)
            fam, node, d_v, k, inv, w, l = key
            g = self.guard[node]
            for pair, cols in prs.items():
                old = rng_before.get(ks, {}).get(pair)
                new_std = r["rows"][ks][pair]
                for col, bv in cols.items():
                    if old is not None:
                        lo, hi, _ = self.bounds(ks, pair, col, old, g, d_v, node)
                        same = all((x == y) or (abs(x - y) <= TOL * max(1.0, abs(y)))
                                   for x, y in zip(old[col], new_std[col]) if math.isfinite(x) or math.isfinite(y))
                        ok = (lo - TOL <= bv[0] <= hi + TOL) and same
                        self.r4["rows"].append({"ks": ks, "pair": pair, "col": col, "lower": lo, "B": bv[0],
                                                "upper": hi, "std_equal": same, "pass": ok})
                self.bud.setdefault(ks, {}).setdefault(pair, {}).update(cols)

    def add_edl(self, r: dict) -> None:
        for ks, d in r["edl"].items():
            self.edl.setdefault(ks, {}).update(d)


# ----------------------------------------------------------------------------------------------- selection
def next_combo_pairs(rng, missing: List[tuple], n_eval: int) -> List[tuple]:
    if n_eval >= CFG["rule"]["screen_combos"]:
        return missing
    by = {}
    for tp, tr in missing:
        by.setdefault(rng.base.combo_of_tag[tp][0], []).append((tp, tr))
    for name in COMBO_ORDER:
        if name in by:
            return by[name]
    return missing


def select_f(sel, rng, bud: Budget, delay, lay, scn, g, node, fams, factor, cap, ref, use_delay, need,
             zero: bool = False):
    """One S5e search with the budget condition (zero: e_add = 0, the S5e range condition). Returns a record,
    'none', 'none_within_budget' or 'pending'."""
    r, col, enc = g["target_lsb"], g["col"], g["enc"]
    cut = sel.cfg["clipping_signoff"]["cutoff"]
    feas = sel.feasible(scn)
    em = sel.emax(scn, col)
    cv, _ = sel.cvals(scn, enc)
    cmax = np.max(cv, axis=0)
    ent = sel.ent[scn][0]
    lim = factor * r * sel.node_guard
    L = factor * r
    ccut = np.array([cut[f] for f in sel.fam])
    ok = feas & np.isin(sel.fam, fams) & (em <= lim) & (cmax <= ccut)
    if node is not None:
        ok &= np.array([k[1] == node for k in sel.sp.key_t])
    idx = sorted(np.nonzero(ok)[0], key=lambda i: (sel.sp.area[i], sel.sp.keys[i]))
    rejected = []
    j = 0
    while j < len(idx):
        a0 = sel.sp.area[idx[j]]
        level = [i for i in idx[j:] if abs(sel.sp.area[i] - a0) <= 1e-12]
        j += len(level)
        miss = {i: sel.e2_missing(i, scn) for i in level}
        if any(miss.values()):
            ahead = [i for i in idx[j - len(level):] if sel.e2_missing(i, scn)][:PREFETCH]
            for i in set(ahead) | {i for i, m_ in miss.items() if m_}:
                need["e2"].add((i, tuple(sel.e2_missing(i, scn))))
            return "pending"
        cand = []
        for i in level:
            e2 = sel.e2_wc(i, scn)
            if e2 > cap:
                continue
            st, jobs, used = sel.clip(i, scn, enc, sel.fam[i], False)
            if st == "fail":
                continue
            cand.append((i, e2, st, jobs, used))
        # budget condition: a row fails as soon as one pair fails; it passes when every pair passes
        waiting, failed_b, info = False, set(), {}
        for i, *_ in cand:
            ks = sel.sp.keys[i]
            s_ = bud.row_status(ks, sel.sp.key_t[i], ent, col, L, float(lim[i]), rng.vals.get(ks, {}), zero)
            if s_["fail"]:
                failed_b.add(i)
                continue
            if s_["pass"]:
                info[i] = s_
                continue
            waiting = True
            if s_["need_edl"]:
                need["edl"].setdefault(ks, set()).update(s_["need_edl"])
            if s_["need_std"]:
                ev = {rng.base.combo_of_tag[tp][0] for tp, tr in ent if f"{tp}>{tr}" in rng.vals.get(ks, {})}
                need["exact"].setdefault(ks, set()).update(next_combo_pairs(rng, s_["need_std"], len(ev)))
            if s_["need_exact"]:
                need["exact"].setdefault(ks, set()).update(s_["need_exact"])
        if waiting:
            # run time only: first-combo exact evaluation of rows ahead without stored values, and data-line terms
            # of rows ahead with stored values
            n_pf, n_dl = 0, 0
            for i in idx[j:]:
                ks = sel.sp.keys[i]
                if sel.e2_missing(i, scn) or sel.e2_wc(i, scn) > cap:
                    continue
                if ks not in rng.vals:
                    if n_pf < CFG["rule"]["screen_prefetch_rows"] and not zero:
                        need["exact"].setdefault(ks, set()).update(next_combo_pairs(rng, rng.missing(ks, ent), 0))
                        n_pf += 1
                elif not zero and n_dl < PREFETCH:
                    tr_ = {tr for tp, tr in ent if tr not in bud.edl.get(ks, {})}
                    if tr_:
                        need["edl"].setdefault(ks, set()).update(tr_)
                        n_dl += 1
            return "pending"
        cand = [c for c in cand if c[0] not in failed_b]
        passing, pending = [], False
        for i, e2, st, jobs, used in cand:
            if st == "pending":
                pending = True
                need["mc"].extend(jobs)
                continue
            ks = sel.sp.keys[i]
            x, pr, a_ = rng.role_max(ks, ent, col)
            vals = info[i]["vals"]
            bp = max(vals, key=lambda p: vals[p][0])
            passing.append({"ks": ks, "family": str(sel.fam[i]), "area": float(sel.sp.area[i]),
                            "e2_wc": e2, "e_over_limit": float(em[i] / lim[i]), "clip_model_max": float(cmax[i]),
                            "mc": used, "limit_lsb": float(lim[i]), "range_over_limit": float(x / lim[i]),
                            "range_pair": list(pr), "range_a": a_, "L_lsb": L,
                            "budget_over_L": float(vals[bp][0] / L), "budget_pair": bp,
                            "budget_exact": bool(vals[bp][1]),
                            "budget_all_exact": all(v[1] for v in vals.values())})
        if pending:
            return "pending"
        if passing and use_delay and ref is not None:
            waiting = False
            for ks in [ref] + [p["ks"] for p in passing]:
                if delay.get(ks) is None and ks not in lay.failed:
                    need["delay"].add(ks)
                    waiting = True
            if waiting:
                return "pending"
            kept = []
            for p in passing:
                if p["ks"] in lay.failed:
                    rejected.append({"ks": p["ks"], "reason": "unbuildable"})
                    continue
                if delay.failed(p["ks"]):
                    rejected.append({"ks": p["ks"], "reason": "not_evaluable"})
                    continue
                c = delay.compare(p["ks"], ref)
                p["delay"] = c
                if c["pass"]:
                    kept.append(p)
                else:
                    rejected.append({"ks": p["ks"], "reason": "delay", "worst": c["worst"], "failing": c["failing"]})
            if not kept and len(rejected) >= CFG["rule"]["delay_budget_per_search"]:
                return {"status": "none_within_budget", "rejected": rejected}
            passing = kept
        if passing:
            best = min(passing, key=lambda t: t["e2_wc"])
            return dict(best, rejected_before=rejected)
        continue
    return {"status": "none", "rejected": rejected}


def select_group(sel, rng, bud, delay, lay, scn, g, need, zero=False) -> dict:
    """U per node, then M per (available U, node) with the delay condition (as S5e)."""
    out = {"scenario": scn, "group": g["name"], "U": {}, "M": {}, "status": "pending"}
    pending = False
    us = {}
    for n in CFG["nodes"]:
        u = select_f(sel, rng, bud, delay, lay, scn, g, n, ["U"], 1.10, math.inf, None, False, need, zero)
        if u == "pending":
            pending = True
            continue
        if E.is_rec(u):
            if u["ks"] in lay.failed:
                u = {"status": "unbuildable", "ks": u["ks"]}
            elif delay.failed(u["ks"]):
                u = {"status": "unbuildable", "ks": u["ks"], "reason": "not_evaluable"}
            elif delay.get(u["ks"]) is None:
                need["delay"].add(u["ks"])
                pending = True
        out["U"][n] = u
        if E.is_rec(u) and u.get("status") != "unbuildable":
            us[n] = u
    if pending:
        return out
    for un, u in us.items():
        for n in CFG["nodes"]:
            m = select_f(sel, rng, bud, delay, lay, scn, g, n, ["M"], 1.0, u["e2_wc"], u["ks"], True, need, zero)
            if m == "pending":
                pending = True
                continue
            out["M"][f"{un}>{n}"] = m
    out["status"] = "pending" if pending else "decided"
    return out


# ----------------------------------------------------------------------------------------------- phases
def load_state(run: Path, smoke: bool):
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    q_run = ROOT / ECFG["reuse"]["s4q_run"]
    plan = json.loads((q_run / "plan.json").read_text())
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    more = [ROOT / ECFG["reuse"][k] for k in ("s4t_run", "s4u_run", "s4v_run", "s4w_run")] + [E_RUN]
    store = W.Store(cfg_q, run, tags25, q_run, more)
    sel = S.Selector(cfg_q, plan, base, store, tags25, guard, False)
    rng = W.RangePCM(run, base, cfg_q, plan, ROOT / ECFG["reuse"]["s4v_run"])
    for src in (ROOT / ECFG["reuse"]["s4w_run"], E_RUN):
        for ks, v in json.loads((src / "range.json").read_text())["vals"].items():
            for k_, rec in v.items():
                rng.vals.setdefault(ks, {}).setdefault(k_, rec)
    COMBO_ORDER[:] = E.combo_order(base)
    E.COMBO_ORDER[:] = COMBO_ORDER
    groups = [g for g in S.group_defs(cfg_q, jcfg) if g["target_lsb"] in CFG["targets_lsb"]
              and (not smoke or g["name"] in CFG["smoke"]["groups"])]
    return cfg_q, plan, base, store, sel, rng, groups, guard


def phase_init(args) -> int:
    cfg_q = json.loads((ROOT / ECFG["reuse"]["s4q_config"]).read_text())
    run = make_run_dir(ROOT / "results", "S5f", args.smoke)
    write_json(run / "run_info_init.json", {"experiment": "S5f", "smoke": args.smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": hashes(cfg_q), "environment": environment_info(),
                                            "tools": LAY.tool_versions()})
    write_json(run / "config_used.json", CFG)
    print(run.relative_to(ROOT))
    return 0


def _norm_sel(x: dict) -> dict:
    """The fields of a selection that R1f compares."""
    def rec(v):
        if not isinstance(v, dict):
            return v
        out = {"ks": v.get("ks"), "status": v.get("status")}
        rj = v.get("rejected_before", v.get("rejected"))
        if rj is not None:
            out["rejected"] = [(r_["ks"], r_["reason"]) for r_ in rj]
        return out
    return {"status": x["status"], "U": {k: rec(v) for k, v in x["U"].items()},
            "M": {k: rec(v) for k, v in x["M"].items()}}


def phase_run(args) -> int:
    run = ROOT / args.run
    smoke = run.name.endswith("_smoke")
    log = S.make_logger(run / "run.log")
    t_start = time.time()
    cfg_q, plan, base, store, sel, rng, groups, guard = load_state(run, smoke)
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg_q),
                "budget_min": args.budget_min})
    log(f"run: start ({len(groups)} groups, budget {args.budget_min} min)")
    td = build_terms(run, log)
    bud_ = Budget(run, td, guard)
    lay = Layouts(run)
    delay = Delay(run)
    sub_run = run / "s5a"
    sub_run.mkdir(exist_ok=True)
    if not (sub_run / "config_used.json").exists():
        write_json(sub_run / "config_used.json", E.ACFG)
    bud = CFG["smoke"] if smoke else CFG["budgets"]
    mcfg = cfg_q["monte_carlo"]
    jterms = {k: td[k] for k in ("grid", "setting", "replica", "g_lo", "dg")}

    # R1f: e_add = 0 -> the S5e selections, without new work
    if not (run / "r1f.json").exists():
        e_sel = {(x["scenario"], x["group"]): x for x in
                 json.loads((E_RUN / "selections.json").read_text())["selections"]}
        r1 = {"compared": 0, "mismatch": [], "pending": [], "work_requested": 0}
        for scn in CFG["scenarios"]:
            for g in groups:
                need = {"e2": set(), "mc": [], "exact": {}, "edl": {}, "delay": set()}
                x = select_group(sel, rng, bud_, delay, lay, scn, g, need, zero=True)
                r1["compared"] += 1
                r1["work_requested"] += sum(len(v) for v in need.values())
                if x["status"] != "decided":
                    r1["pending"].append(f"{scn}|{g['name']}")
                    continue
                if _norm_sel(x) != _norm_sel(e_sel[(scn, g["name"])]):
                    r1["mismatch"].append(f"{scn}|{g['name']}")
        r1["pass"] = not r1["mismatch"] and not r1["pending"] and r1["work_requested"] == 0
        write_json(run / "r1f.json", r1, indent=1)
        log(f"R1f: {'pass' if r1['pass'] else 'FAIL'} ({r1['compared']} groups)")

    rounds, status, res = 0, "decided", []
    while True:
        if args.budget_min and time.time() - t_start > args.budget_min * 60:
            status = "segment_end"
            log("segment budget reached; stopping (the next segment resumes)")
            break
        need = {"e2": set(), "mc": [], "exact": {}, "edl": {}, "delay": set()}
        res = [select_group(sel, rng, bud_, delay, lay, scn, g, need) for scn in CFG["scenarios"] for g in groups]
        rounds += 1
        if need["edl"]:
            by: Dict[str, Dict[str, set]] = {}
            for ks, trs in need["edl"].items():
                for tr in trs:
                    by.setdefault(rng.base.combo_of_tag[tr][0], {}).setdefault(ks, set()).add(tr)
            jobs = []
            for name, rows in sorted(by.items()):
                corner, vdd = next((c, v) for c, v in rng.combos if S.combo_name(c, v) == name)
                rl = [{"ks": ks, "tags": sorted(t_)} for ks, t_ in sorted(rows.items())]
                k_ = CFG["range_workers"]
                for c in range(k_):
                    if rl[c::k_]:
                        jobs.append({"combo": [corner, vdd], "rows": rl[c::k_], "terms": jterms})
            t1 = time.time()
            with ProcessPoolExecutor(max_workers=CFG["range_workers"]) as ex:
                for r_ in ex.map(edl_job, jobs):
                    bud_.add_edl(r_)
            bud_.save()
            log(f"round {rounds}: data-line terms of {len(need['edl'])} rows ({time.time() - t1:.0f} s)")
        if need["exact"]:
            n_new = len(set(bud_.bud) | set(need["exact"]))
            if n_new > bud["max_new_exact_rows"]:
                status = "budget_exceeded_exact"
                log("exact-evaluation budget exceeded; stopping")
                break
            jobs = []
            for jb in rng.jobs_for(need["exact"]):
                k_ = CFG["range_workers"]
                for c in range(k_):
                    part = jb["rows"][c::k_]
                    if part:
                        jobs.append(dict(jb, rows=part, terms=jterms, guard=guard))
            t1 = time.time()
            with ProcessPoolExecutor(max_workers=CFG["range_workers"]) as ex:
                for r_ in ex.map(exact_job, jobs):
                    before = {ks: dict(rng.vals.get(ks, {})) for ks in r_["rows"]}
                    bud_.add_exact(r_, before)
                    rng.add({"combo": r_["combo"], "a": r_["a"], "rows": r_["rows"]})
                    rng.save()
                    bud_.save()
            log(f"round {rounds}: exact budget values of {len(need['exact'])} rows ({time.time() - t1:.0f} s)")
        if need["e2"]:
            ne2: Dict[int, set] = {}
            for i, tgs in need["e2"]:
                ne2.setdefault(i, set()).update(tgs)
            if len(store.e2_new) + len(ne2) > bud["max_new_energy_rows"]:
                status = "budget_exceeded_energy"
                log("energy budget exceeded; stopping")
                break
            jobs = []
            for i, tgs in sorted(ne2.items()):
                fam, node, d, k, inv, w, l = base.key_t[i]
                recs = {tg: {"inv": inv, "k": k, "w": w, "l": l, "d_v": d, "node": node,
                             "energy_fJ": float(base.iso[tg]["energy_fJ"][i]),
                             "v_sp_UINV": float(base.iso[tg]["v_sp_UINV"][i])} for tg in sorted(tgs)}
                jobs.append({"ks": base.keys[i], "recs": recs})

            def on_e(r_):
                store.e2_new.setdefault(r_["ks"], {}).update(r_["e2"])
                for tg, v in r_["e2"].items():
                    store.e2[(S.parse_ks(r_["ks"]), tg)] = float(v)
                store.save_e2()
            S.run_pool(S.energy_job, jobs, 1, on_e)
            log(f"round {rounds}: energies of {len(jobs)} rows")
        if need["mc"]:
            nmc = {}
            for hw, tg, b, ch, p, n in need["mc"]:
                nmc[(tuple(hw), tg, b, ch, p)] = n
            simulated = {(tuple(x["hw"]), x["pvt"]) for x in store.mc_new} | {(k_[0], k_[1]) for k_ in nmc}
            if len(simulated) > bud["max_new_mc_cellpoints"]:
                status = "budget_exceeded_mc"
                log("Monte Carlo budget exceeded; stopping")
                break
            jobs = []
            for (hw, tg, b, ch, p), n in sorted(nmc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2],
                                                                            kv[0][3], kv[0][4])):
                seed = [mcfg["base_seed"], zlib.crc32(S.cell_name(hw).encode()), plan["tags"].index(tg),
                        S.BRANCHES.index(b), ch, p]
                jobs.append({"hw": list(hw), "pvt": tg, "branch": b, "chunk": ch, "part": p, "n": n, "seed": seed})
            jobs.sort(key=lambda x: (x["branch"] != "upper", -x["n"]))
            S.run_pool(S.mc_job, jobs, 1, store.add_mc)
            log(f"round {rounds}: {len(jobs)} Monte Carlo jobs")
        if need["delay"]:
            n_new = len(delay.own)
            todo = sorted(need["delay"])
            if n_new + len(todo) > bud["max_new_delay_cells"]:
                todo = todo[:max(0, bud["max_new_delay_cells"] - n_new)]
                if not todo:
                    status = "budget_exceeded_delay"
                    log("delay budget exceeded; stopping")
                    break
            for ks in todo:
                if args.budget_min and time.time() - t_start > args.budget_min * 60:
                    break
                if not lay.has(ks):
                    if not lay.make(ks, log):
                        continue
                t1 = time.time()
                try:
                    rec = E.evaluate_cell(ks, lay.idx[ks], sub_run, log)
                    rec["source"] = "S5f"
                except RuntimeError as e_:
                    # as S5e amendment 3: an ngspice failure makes the cell not evaluable
                    rec = {"source": "S5f", "cell": lay.idx[ks]["name"], "failed": str(e_)[-1500:], "metrics": {}}
                    log(f"round {rounds}: {rec['cell']} {ks} not evaluable (ngspice failed)")
                delay.add(ks, rec)
                log(f"round {rounds}: delay of {rec['cell']} {ks} ({time.time() - t1:.0f} s, {len(delay.own)} new)")
        if need["exact"] or need["edl"] or need["e2"] or need["mc"] or need["delay"]:
            continue
        break
    out = {"status": status, "rounds": rounds, "n_e2_rows_new": len(store.e2_new), "n_mc_new": len(store.mc_new),
           "n_delay_new": len(delay.own), "n_layouts_new": len(lay.new), "n_exact_rows": len(bud_.bud),
           "n_edl_rows": len(bud_.edl), "e2_conflicts": store.e2_conflicts,
           "selections": res if status != "segment_end" else []}
    write_json(run / "selections.json", S.s4.clean(out), indent=1)
    log(f"run: {status}; {sum(x['status'] == 'decided' for x in res)} of {len(res)} groups decided")
    return 0


def phase_decide(args) -> int:
    run = ROOT / args.run
    cfg_q = json.loads((ROOT / ECFG["reuse"]["s4q_config"]).read_text())
    write_json(run / "run_info_decide.json", {"start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg_q)})
    sel = json.loads((run / "selections.json").read_text())
    td = json.loads((run / "terms.json").read_text())
    lay = Layouts(run)
    delay = Delay(run)
    ds = E.datasets()
    r1 = json.loads((run / "r1f.json").read_text())
    r2, r3 = td["R2f"], {k: v for k, v in td["R3f"].items() if k != "rows"}
    r4rows = json.loads((run / "r4f.json").read_text())["rows"] if (run / "r4f.json").exists() else []
    r4 = {"pass": all(x["pass"] for x in r4rows), "compared": len(r4rows),
          "failures": [x for x in r4rows if not x["pass"]][:20]}
    new_clean = [c for c in lay.new if c.get("clean")]
    r5 = {"layouts": len(lay.new), "clean": len(new_clean),
          "controls": all(c["controls"]["R3"] and c["controls"]["R4"] for c in new_clean),
          "unbuildable_new": sorted(c["cell"] for c in lay.new if not c.get("clean"))}
    own = {k: v for k, v in delay.own.items() if not v.get("failed")}
    r5["not_evaluable"] = sorted(f"{v['cell']} {k}" for k, v in delay.own.items() if v.get("failed"))
    r5["extraction_max_dev_nm"] = max([v["max_dev_nm"] for v in own.values()] or [0.0])
    r5["r2_lower_max_lsb"] = max([m["r2_lsb_max"] for v in own.values() for m in v["metrics"].values()] or [0.0])
    r5["unsettled"] = [f"{v['cell']} {k}" for v in own.values() for k, m in v["metrics"].items() if not m["settled"]]
    r5["pass"] = (r5["controls"] and r5["extraction_max_dev_nm"] <= 1.0
                  and r5["r2_lower_max_lsb"] <= E.ACFG["checks"]["r2_tol_lsb"] and not r5["unsettled"])
    gate = bool(r1["pass"]) and bool(r2["pass"]) and bool(r3["pass"]) and r4["pass"] and r5["pass"] \
        and sel["status"] == "decided"
    e_dec = json.loads((E_RUN / "decision.json").read_text())
    e_ch = {(g_["scenario"], g_["group"], c["dataset"], c["bound"]): c for g_ in e_dec["groups"]
            for c in g_["choices"]}
    area = {ks: c["area_um2"] for ks, c in lay.idx.items()}
    rows = []
    for x in sel["selections"]:
        us = {n: u for n, u in x["U"].items() if E.is_rec(u) and u.get("status") != "unbuildable"}
        row = {"scenario": x["scenario"], "group": x["group"], "status": x["status"], "U": x["U"], "M": x["M"],
               "choices": []}
        for d in ds:
            for b, copies in (("shared", 1), ("per_feature_column", d["features"])):
                ch = {"dataset": d["dataset"], "bound": b}
                for tab, lut in (("lut8", LUT8_UM2), ("lut10", LUT10_UM2)):
                    def cost(ks):
                        return d["cells"] * area[ks] + (copies * lut if ks.split("|")[1] == "dac_remap" else 0.0)
                    c_ = {}
                    if not us:
                        c_["status"] = "no_U"
                        ch[tab] = c_
                        continue
                    un = min(us, key=lambda n: (cost(us[n]["ks"]), n))
                    u = us[un]
                    ms = {n: x["M"].get(f"{un}>{n}") for n in CFG["nodes"]}
                    ms = {n: m for n, m in ms.items() if E.is_rec(m)}
                    c_.update({"U": u["ks"], "U_node": un, "cost_U": cost(u["ks"])})
                    if not ms:
                        c_["status"] = "no_M"
                        ch[tab] = c_
                        continue
                    mn = min(ms, key=lambda n: (cost(ms[n]["ks"]), n))
                    m = ms[mn]
                    c_.update({"status": "chosen", "M": m["ks"], "M_node": mn, "cost_M": cost(m["ks"]),
                               "r_eff": cost(m["ks"]) / cost(u["ks"]), "r_cell": area[m["ks"]] / area[u["ks"]],
                               "delay": delay.compare(m["ks"], u["ks"])})
                    ch[tab] = c_
                old = e_ch.get((x["scenario"], x["group"], d["dataset"], b))
                if old:
                    ch["s5e"] = {k: old.get(k) for k in ("U", "M", "r_eff", "r_cell", "status")}
                    ch["changed_vs_s5e"] = (ch["lut10"].get("U"), ch["lut10"].get("M")) != (old.get("U"), old.get("M"))
                row["choices"].append(ch)
        rows.append(row)
    new_keys = list(own)
    u0 = next((k for k in new_keys if k.startswith("U|")), new_keys[0] if new_keys else None)
    m0 = next((k for k in new_keys if k.startswith("M|") and k != u0), None)
    if u0 and m0:
        write_json(run / "s5a" / "pairs.json", [{"U": u0, "M": m0, "groups": [], "pair": "p00"}], indent=1)
    labels = {}
    for scn in CFG["scenarios"]:
        for b in ("shared", "per_feature_column"):
            for d in ds:
                cs = [c for r_ in rows if r_["scenario"] == scn for c in r_["choices"]
                      if c["dataset"] == d["dataset"] and c["bound"] == b]
                n_all = len(cs)
                c8 = [c["lut8"] for c in cs]
                c10 = [c["lut10"] for c in cs]
                n_m = sum(1 for c in c8 if c.get("status") == "chosen")
                n_safe = sum(1 for c in c8 if c.get("status") == "chosen" and c["delay"]["pass"])
                n_cell = sum(1 for c in c8 if c.get("status") == "chosen" and c["r_cell"] <= 0.80)
                n_adv8 = sum(1 for c in c8 if c.get("status") == "chosen" and c["r_eff"] <= 0.80)
                n_adv10 = sum(1 for c in c10 if c.get("status") == "chosen" and c["r_eff"] <= 0.80)
                n_e = sum(1 for c in cs if c.get("s5e") and c["s5e"].get("r_eff") is not None
                          and c["s5e"]["r_eff"] <= 0.80)
                key = f"{scn}|{b}|{d['dataset']}"
                labels[f"Q1f|{key}"] = f"CO_DESIGN_EXISTS_{n_m}/{n_all}; DELAY_SAFE_{n_safe}/{n_m}"
                labels[f"Q2f|{key}"] = f"CELL_ADVANTAGE_{n_cell}/{n_all}"
                labels[f"Q3f|{key}"] = (f"ARRAY_ADVANTAGE_{n_adv8}/{n_all} (provisional; 10-bit table {n_adv10}/"
                                        f"{n_all}; S5e {n_e}/{n_all})")
    write_json(run / "decision.json", {"gate": {"R1f": r1, "R2f": r2, "R3f": r3, "R4f": r4, "R5f": r5,
                                                "selection_status": sel["status"]},
                                       "labels": labels if gate else {}, "labels_if_gate_passed": labels,
                                       "groups": rows, "end_jst": now_jst().isoformat(timespec="seconds")},
               indent=1)
    print(json.dumps({"gate": {"R1f": r1["pass"], "R2f": r2["pass"], "R3f": r3["pass"], "R4f": r4["pass"],
                               "R5f": r5["pass"], "selection": sel["status"]}}, indent=1))
    for k, v in labels.items():
        if k.startswith("Q3f"):
            print(k, v)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    b = sub.add_parser("run")
    b.add_argument("--run", required=True)
    b.add_argument("--budget-min", type=float, default=0.0)
    c = sub.add_parser("decide")
    c.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
