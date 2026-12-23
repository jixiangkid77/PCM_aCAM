"""S5e: re-selection of the final C and G groups with the post-layout delay and the array periphery in the selection.

    python3 experiments/S5e_reselect.py init [--smoke]                 # prints results/S5e_<stamp>
    python3 experiments/S5e_reselect.py run --run results/S5e_<stamp> [--budget-min 100]
    python3 experiments/S5e_reselect.py decide --run results/S5e_<stamp>

Plan: experiments/S5e_config.json; written description: experiments/S5e_protocol.md. The selection rules are those of
S4v (select_range), with a node restriction and a delay condition; the delay condition uses the S5a extraction,
settings, jobs and definitions (S5a amendment 1 included); new layouts come from the S4s generator (as S4x).
"""
from __future__ import annotations

import argparse
import csv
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
import S5_pex as PEX  # noqa: E402
import S5a_postlayout_ppa as A  # noqa: E402
from pcm_acam.io_utils import environment_info, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S5e_config.json"
PROTOCOL = ROOT / "experiments" / "S5e_protocol.md"
CODE = Path(__file__).resolve()
CFG = json.loads(CFG_PATH.read_text())
ACFG = json.loads((ROOT / CFG["reuse"]["s5a_config"]).read_text())
QUANT = ("settle_max_s", "t_search_s", "e_search_j")
LUT_UM2 = 51249.152
PREFETCH = CFG["prefetch_rows"]


def hashes(cfg_q: dict) -> Dict[str, str]:
    files = [CFG_PATH, PROTOCOL, CODE, ROOT / "experiments" / "S4v_drift_range.py",
             ROOT / "experiments" / "S4w_pcm_range.py", ROOT / "experiments" / "S5a_postlayout_ppa.py",
             ROOT / "experiments" / "S5_pex.py", ROOT / "experiments" / "S4s_layout.py",
             ROOT / CFG["reuse"]["s5a_config"], ROOT / "experiments" / "S5a_amendment_1.json"]
    out = {str(p.relative_to(ROOT)): sha256_file(p) for p in files}
    out.update(S.hashes(cfg_q))
    return out


# ----------------------------------------------------------------------------------------------- delay metrics
def cell_metrics(records: List[dict], ml: Dict[str, dict], ext_entry: dict) -> Dict[str, dict]:
    """Per (condition, drift end) metrics with the S5a definitions; S5a amendment-1 records supply only the cases
    that were unsettled in the record before them."""
    cellr: Dict[tuple, dict] = {}
    for r in records:
        k = (r["cond"], r["a_name"])
        if r.get("amendment") == 1 and k in cellr:
            old = cellr[k]
            rows = []
            for xo, xn in zip(old["rows"], r["rows"]):
                x = dict(xo)
                for b in ("lo", "up"):
                    if not math.isfinite(xo[f"settle_{b}_s"]):
                        x[f"settle_{b}_s"] = xn[f"settle_{b}_s"]
                        x[f"final_dev_{b}_lsb"] = xn[f"final_dev_{b}_lsb"]
                rows.append(x)
            r = dict(old, rows=rows, amendment=1)
        cellr[k] = r
    out = {}
    for (cond, an), r in cellr.items():
        m = ml[cond]
        smax = max(max(x["settle_lo_s"], x["settle_up_s"]) for x in r["rows"])
        t_search = smax + m["t_s_s"]
        vdd = next(c["vdd"] for c in ACFG["conditions"] if c["name"] == cond)
        e_dl = float(np.mean([x["e_dl_j"] for x in r["rows"]]))
        pd = ext_entry["sizes"]["pd_lo"]
        out[f"{cond}|{an}"] = {
            "settle_max_s": smax, "t_s_s": m["t_s_s"], "t_search_s": t_search,
            "e_search_j": r["p_static_mean_w"] * t_search + e_dl + m["c_ml_cell_f"] * vdd ** 2,
            "c_ml_cell_f": m["c_ml_cell_f"], "leak_weight": r["leak_max_a"] / (100e-9 * pd["w"] / pd["l"]),
            "settled": all(math.isfinite(x[f"settle_{b}_s"]) for x in r["rows"] for b in ("lo", "up")),
            "r2_lsb_max": r["r2_lsb_max"],
            "final_dev_lo_max_lsb": max(x["final_dev_lo_lsb"] for x in r["rows"])}
    return out


def s5a_metrics() -> Dict[str, dict]:
    """Metrics of the cells of the S5a main run, from its stored records."""
    run = ROOT / CFG["reuse"]["s5a_run"]
    ext = {c["key"]: c for c in json.loads((run / "extraction.json").read_text())["cells"]}
    res = [json.loads(x) for x in (run / "results.jsonl").read_text().splitlines()]
    out = {}
    for ks, e in ext.items():
        recs = [r for r in res if r["kind"] == "cell" and r["key"] == ks]
        ml = {r["cond"]: r for r in res if r["kind"] == "ml" and r["cell"] == e["cell"]}
        out[ks] = {"source": "S5a", "cell": e["cell"], "metrics": cell_metrics(recs, ml, e)}
    return out


def evaluate_cell(ks: str, entry: dict, sub_run: Path, log) -> dict:
    """Extraction, characterization, match-line and settling jobs of one cell with the S5a code, written to the
    S5a-format folder sub_run; returns its metrics."""
    cfg = ACFG
    name = entry["name"]
    tech = ROOT / cfg["tech"]
    p = PEX.extract(ROOT / entry["mag"], tech, sub_run / "pex" / name)
    sub_name = f"cell_{name}"
    sub_path = sub_run / "pex" / name / f"{name}_sub.spice"
    sub_path.write_text(PEX.subckt(p, sub_name))
    sz = PEX.device_sizes(p)
    drawn = entry["drawn"]["devices"]
    want = {"div_x": drawn["D:X"], "div_y": drawn["D:Y"], "pd_lo": drawn["P:X"], "pd_up": drawn["P:Z"],
            "inv_n": drawn["N:Y"], "inv_p": drawn["PM:Y"]}
    dev = max(max(abs(sz[r]["w"] * 1000 - want[r]["w_drawn"]), abs(sz[r]["l"] * 1000 - want[r]["l_drawn"][0]),
                  1e9 * (sz[r]["fingers"] != want[r]["fingers"])) for r in want)
    ext_entry = {"cell": name, "key": ks, "max_dev_nm": dev, "sizes": sz,
                 "caps_f": {n: PEX.net_cap(p, n) for n in ("X", "Y", "Z", "ML", "DL")}}
    f = A.key_fields(ks)
    cell = {"name": name, "key": ks, "node": f["node"], "d": f["d"], "sub": sub_name, "sizes": sz,
            "sub_path": str(sub_path)}
    chars = {}
    for cond in cfg["conditions"]:
        for temp in (cond["t_p"], cond["t_r"]):
            k_ = (cond["corner"], temp, cond["vdd"])
            if k_ not in chars:
                chars[k_] = A.characterize(cfg, cell, cond["corner"], temp, cond["vdd"])
    char_rows = [{"key": ks, "corner": k[0], "temp": k[1], "vdd": k[2], "vsw": v["vsw"], "vy": v["vy"],
                  "vsw_up": v["vsw_up"]} for k, v in chars.items()]
    recs, mls = [], {}
    a1y = A.a_1y(cfg)
    for cond in cfg["conditions"]:
        ch_p = chars[(cond["corner"], cond["t_p"], cond["vdd"])]
        ch_r = chars[(cond["corner"], cond["t_r"], cond["vdd"])]
        m = A.ml_job({"cfg": cfg, "cell": cell, "cond": cond, "ch_r": ch_r, "sub_path": str(sub_path)})
        mls[cond["name"]] = dict(m, kind="ml")
        for an, a in (("a1", 1.0), ("a1y", a1y)):
            jb = {"cfg": cfg, "cell": cell, "cond": cond, "a": a, "a_name": an, "ch_p": ch_p, "ch_r": ch_r,
                  "sub_path": str(sub_path), "t_stop": cfg["settle"]["t_stop_s"]}
            r = A.job(jb)
            unsettled = any(not math.isfinite(x[f"settle_{b}_s"]) for x in r["rows"] for b in ("lo", "up"))
            if unsettled:
                r = A.job(dict(jb, t_stop=cfg["settle"]["t_stop_long_s"]))
            recs.append(dict(r, kind="cell"))
            if any(not math.isfinite(x[f"settle_{b}_s"]) for x in r["rows"] for b in ("lo", "up")):
                am = json.loads((ROOT / "experiments" / "S5a_amendment_1.json").read_text())
                r2 = A.job(dict(jb, t_stop=am["t_stop_s"], t_max_step=am["t_stop_s"] / 12000))
                recs.append(dict(r2, kind="cell", amendment=1))
    with open(sub_run / "results.jsonl", "a") as fo:
        for r in list(mls.values()) + recs:
            fo.write(json.dumps(r) + "\n")
    # S5a-format extraction and characterization files (rewritten as a whole)
    ep = sub_run / "extraction.json"
    e_all = json.loads(ep.read_text()) if ep.exists() else {"cells": [], "magic": PEX.magic_version()}
    e_all["cells"] = [c for c in e_all["cells"] if c["key"] != ks] + [ext_entry]
    write_json(ep, e_all, indent=1)
    cp = sub_run / "characterization.json"
    c_all = json.loads(cp.read_text()) if cp.exists() else []
    write_json(cp, [c for c in c_all if c["key"] != ks] + char_rows, indent=1)
    met = cell_metrics([r for r in recs], mls, ext_entry)
    return {"source": "S5e", "cell": name, "metrics": met, "max_dev_nm": dev}


# ----------------------------------------------------------------------------------------------- layouts
class Layouts:
    """Clean layouts of S4s and S4x, and this run's new ones (cells.json, S4x format, names e000, e001, ...)."""

    def __init__(self, run: Path):
        self.run = run
        self.path = run / "cells.json"
        self.idx: Dict[str, dict] = {}
        for src in ("s4s_run", "s4x_run"):
            r = ROOT / CFG["reuse"][src]
            for c in json.loads((r / "cells.json").read_text())["cells"]:
                if c.get("clean"):
                    self.idx.setdefault(c["cell"], dict(c, mag=str((r / "cells" / c["name"] / f"{c['name']}.mag")
                                                                 .relative_to(ROOT)), src=src))
        self.new: List[dict] = json.loads(self.path.read_text())["cells"] if self.path.exists() else []
        for c in self.new:
            if c.get("clean"):
                self.idx[c["cell"]] = dict(c, mag=str((run / "cells" / c["name"] / f"{c['name']}.mag")
                                                       .relative_to(ROOT)), src="S5e")
        self.failed = {c["cell"] for c in self.new if not c.get("clean")}

    def has(self, ks: str) -> bool:
        return ks in self.idx

    def make(self, ks: str, log) -> bool:
        inv = LAY.AREA.inverters()
        name = f"e{len(self.new):03d}"
        work = Path(tempfile.mkdtemp(prefix="S5e_lay_"))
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
            self.idx[ks] = dict(rec, mag=str((self.run / "cells" / name / f"{name}.mag").relative_to(ROOT)), src="S5e")
        else:
            self.failed.add(ks)
        log(f"layout {name} {ks}: clean={rec.get('clean')} area={rec.get('area_um2')} ({rec['seconds']} s)")
        return bool(rec.get("clean"))


class Delay:
    """Delay metrics per cell: S5a records, then this run's evaluations (delay.json)."""

    def __init__(self, run: Path):
        self.path = run / "delay.json"
        self.base = s5a_metrics()
        self.own: Dict[str, dict] = json.loads(self.path.read_text()) if self.path.exists() else {}

    def get(self, ks: str) -> Optional[dict]:
        return self.own.get(ks) or self.base.get(ks)

    def failed(self, ks: str) -> bool:
        """Amendment 3: a cell whose ngspice run failed is not evaluable."""
        r = self.get(ks)
        return bool(r and r.get("failed"))

    def add(self, ks: str, rec: dict) -> None:
        self.own[ks] = rec
        tmp = self.path.with_suffix(".tmp")
        write_json(tmp, self.own, indent=1)
        tmp.replace(self.path)

    def compare(self, m_ks: str, u_ks: str) -> dict:
        """The delay condition: every quantity of the candidate <= that of the baseline at every condition and
        drift end; returns the largest ratio per quantity."""
        dm, du = self.get(m_ks)["metrics"], self.get(u_ks)["metrics"]
        worst = {q: max(dm[k][q] / du[k][q] for k in du) for q in QUANT}
        return {"pass": all(v <= 1.0 for v in worst.values()), "worst": worst,
                "failing": [q for q, v in worst.items() if v > 1.0]}


# ----------------------------------------------------------------------------------------------- selection

COMBO_ORDER: List[str] = []


def combo_order(base) -> List[str]:
    """Combos in the order of how often they bind the S4v Part B selections (C and G, U, M and Mplus), then by
    name; a fixed order derived from stored records."""
    from collections import Counter
    pb = json.loads((ROOT / CFG["reuse"]["s4v_run"] / "part_b.json").read_text())["selections"]
    cnt = Counter()
    for x in pb:
        for d in ("U", "M", "Mplus"):
            v = x.get(d)
            if isinstance(v, dict) and v.get("range_pair"):
                cnt[base.combo_of_tag[v["range_pair"][1]][0]] += 1
    names = sorted({name for name, _ in base.combo_of_tag.values()})
    return sorted(names, key=lambda n: (-cnt[n], n))


def partial_max(rng, ks: str, ent: List[tuple], col: str) -> float:
    """Largest stored range value over the evaluated pairs of the entries (-inf if none)."""
    v = rng.vals.get(ks, {})
    best = -math.inf
    for tp, tr in ent:
        r = v.get(f"{tp}>{tr}")
        if r is None:
            continue
        x = r[col][0]
        best = max(best, math.inf if not math.isfinite(x) else x)
    return best


def next_combo_pairs(rng, missing: List[tuple], n_eval: int) -> List[tuple]:
    """Screening: while fewer than SCREEN_COMBOS combos are evaluated, the missing pairs of the next combo in
    COMBO_ORDER; after that, all missing pairs at once."""
    if n_eval >= CFG["rule"]["screen_combos"]:
        return missing
    by = {}
    for tp, tr in missing:
        by.setdefault(rng.base.combo_of_tag[tp][0], []).append((tp, tr))
    for name in COMBO_ORDER:
        if name in by:
            return by[name]
    return missing

def select_e(sel: S.Selector, rng: V.Range, delay: Delay, lay: Layouts, scn: str, g: dict, node: Optional[str],
             fams: List[str], factor: float, cap: float, ref: Optional[str], use_delay: bool, need: dict) -> object:
    """One S4v search (select_range rule, range condition on) restricted to a node, with the delay condition against
    the baseline ref when use_delay is set. Returns a record, 'none', 'none_within_budget' or 'pending'."""
    r, col, enc = g["target_lsb"], g["col"], g["enc"]
    cut = sel.cfg["clipping_signoff"]["cutoff"]
    feas = sel.feasible(scn)
    em = sel.emax(scn, col)
    cv, _ = sel.cvals(scn, enc)
    cmax = np.max(cv, axis=0)
    ent = sel.ent[scn][0]
    lim = factor * r * sel.node_guard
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
            # this level and, as a prefetch (no effect on the result), the next pool rows without energies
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
        # range condition, evaluated combo by combo in the priority order: a row whose evaluated pairs already
        # exceed its limit fails (its range error can only be larger); a row passes only with every pair evaluated
        waiting, failed_rng = False, set()
        for i, *_ in cand:
            ks = sel.sp.keys[i]
            m_ = rng.missing(ks, ent)
            if not m_:
                continue
            if partial_max(rng, ks, ent, col) > lim[i]:
                failed_rng.add(i)
                continue
            ev = {rng.base.combo_of_tag[tp][0] for tp, tr in ent if f"{tp}>{tr}" in rng.vals.get(ks, {})}
            nxt = next_combo_pairs(rng, m_, len(ev))
            need["rng"].setdefault(ks, set()).update(nxt)
            waiting = True
        if waiting:
            # amendment 2 (run time only): first-combo screening of the next pool rows with stored energies within
            # the cap and no evaluated pair yet
            n_pf = 0
            for i in idx[j:]:
                if n_pf >= CFG["rule"]["screen_prefetch_rows"]:
                    break
                ks = sel.sp.keys[i]
                if sel.e2_missing(i, scn) or sel.e2_wc(i, scn) > cap or ks in rng.vals:
                    continue
                need["rng"].setdefault(ks, set()).update(next_combo_pairs(rng, rng.missing(ks, ent), 0))
                n_pf += 1
            return "pending"
        cand = [c for c in cand if c[0] not in failed_rng]
        rinfo = {i: rng.role_max(sel.sp.keys[i], ent, col) for i, *_ in cand}
        cand = [c for c in cand if rinfo[c[0]][0] <= lim[c[0]]]
        passing, pending = [], False
        for i, e2, st, jobs, used in cand:
            if st == "pending":
                pending = True
                need["mc"].extend(jobs)
                continue
            x, pr, a_ = rinfo[i]
            passing.append({"ks": sel.sp.keys[i], "family": str(sel.fam[i]), "area": float(sel.sp.area[i]),
                            "e2_wc": e2, "e_over_limit": float(em[i] / lim[i]), "clip_model_max": float(cmax[i]),
                            "mc": used, "limit_lsb": float(lim[i]), "range_over_limit": float(x / lim[i]),
                            "range_pair": list(pr), "range_a": a_})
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


def is_rec(x) -> bool:
    return isinstance(x, dict) and "ks" in x


def select_group(sel, rng, delay, lay, scn, g, need) -> dict:
    """U per node, then M per (available U, node) with the delay condition."""
    out = {"scenario": scn, "group": g["name"], "U": {}, "M": {}, "status": "pending"}
    pending = False
    us = {}
    for n in CFG["nodes"]:
        u = select_e(sel, rng, delay, lay, scn, g, n, ["U"], 1.10, math.inf, None, False, need)
        if u == "pending":
            pending = True
            continue
        if is_rec(u):
            if u["ks"] in lay.failed:
                u = {"status": "unbuildable", "ks": u["ks"]}
            elif delay.failed(u["ks"]):
                u = {"status": "unbuildable", "ks": u["ks"], "reason": "not_evaluable"}
            elif delay.get(u["ks"]) is None:
                need["delay"].add(u["ks"])
                pending = True
        out["U"][n] = u
        if is_rec(u) and u.get("status") != "unbuildable":
            us[n] = u
    if pending:
        return out
    for un, u in us.items():
        for n in CFG["nodes"]:
            m = select_e(sel, rng, delay, lay, scn, g, n, ["M"], 1.0, u["e2_wc"], u["ks"], True, need)
            if m == "pending":
                pending = True
                continue
            out["M"][f"{un}>{n}"] = m
    out["status"] = "pending" if pending else "decided"
    return out


# ----------------------------------------------------------------------------------------------- phases
def load_state(run: Path, smoke: bool):
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    q_run = ROOT / CFG["reuse"]["s4q_run"]
    plan = json.loads((q_run / "plan.json").read_text())
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    more = [ROOT / CFG["reuse"][k] for k in ("s4t_run", "s4u_run", "s4v_run", "s4w_run")]
    store = W.Store(cfg_q, run, tags25, q_run, more)
    sel = S.Selector(cfg_q, plan, base, store, tags25, guard, False)
    rng = W.RangePCM(run, base, cfg_q, plan, ROOT / CFG["reuse"]["s4v_run"])
    d_w = json.loads((ROOT / CFG["reuse"]["s4w_run"] / "range.json").read_text())
    for ks, v in d_w["vals"].items():
        for k_, rec in v.items():
            rng.vals.setdefault(ks, {}).setdefault(k_, rec)
    COMBO_ORDER[:] = combo_order(base)
    groups = [g for g in S.group_defs(cfg_q, jcfg) if g["target_lsb"] in CFG["targets_lsb"]
              and (not smoke or g["name"] in CFG["smoke"]["groups"])]
    return cfg_q, plan, base, store, sel, rng, groups


def phase_init(args) -> int:
    cfg_q = json.loads((ROOT / CFG["reuse"]["s4q_config"]).read_text())
    run = make_run_dir(ROOT / "results", "S5e", args.smoke)
    write_json(run / "run_info_init.json", {"experiment": "S5e", "smoke": args.smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": hashes(cfg_q), "environment": environment_info(),
                                            "tools": LAY.tool_versions()})
    write_json(run / "config_used.json", CFG)
    print(run.relative_to(ROOT))
    return 0


def phase_run(args) -> int:
    run = ROOT / args.run
    smoke = run.name.endswith("_smoke")
    log = S.make_logger(run / "run.log")
    t_start = time.time()
    cfg_q, plan, base, store, sel, rng, groups = load_state(run, smoke)
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(cfg_q),
                "budget_min": args.budget_min})
    log(f"run: start ({len(groups)} groups, budget {args.budget_min} min)")
    lay = Layouts(run)
    delay = Delay(run)
    sub_run = run / "s5a"
    sub_run.mkdir(exist_ok=True)
    if not (sub_run / "config_used.json").exists():
        write_json(sub_run / "config_used.json", ACFG)
    bud = CFG["smoke"] if smoke else CFG["budgets"]
    mcfg = cfg_q["monte_carlo"]

    # R1e: no node restriction, no delay condition -> S4v Part B U and M
    if not (run / "r1e.json").exists():
        pb = {(x["scenario"], x["group"]): x for x in
              json.loads((ROOT / CFG["reuse"]["s4v_run"] / "part_b.json").read_text())["selections"]}
        r1 = {"compared": 0, "mismatch": [], "pending": []}
        for scn in CFG["scenarios"]:
            for g in groups:
                need = {"e2": set(), "mc": [], "rng": {}, "delay": set()}
                u = select_e(sel, rng, delay, lay, scn, g, None, ["U"], 1.10, math.inf, None, False, need)
                m = (select_e(sel, rng, delay, lay, scn, g, None, ["M"], 1.0, u["e2_wc"], None, False, need)
                     if is_rec(u) else None)
                y = pb[(scn, g["name"])]
                r1["compared"] += 1
                if "pending" in (u, m):
                    r1["pending"].append(f"{scn}|{g['name']}")
                    continue
                a_u, a_m = (u or {}).get("ks"), (m or {}).get("ks") if is_rec(m) else None
                if a_u != (y.get("U") or {}).get("ks") or a_m != (y.get("M") or {}).get("ks"):
                    r1["mismatch"].append(f"{scn}|{g['name']}: {a_u} {a_m}")
        r1["pass"] = not r1["mismatch"] and not r1["pending"]
        write_json(run / "r1e.json", r1)
        log(f"R1e: {'pass' if r1['pass'] else 'FAIL'} ({r1['compared']} groups)")

    # R2e: the evaluation code on the two cells of S5a pair p00
    if not (run / "r2e.json").exists():
        prs = json.loads((ROOT / CFG["reuse"]["s5a_run"] / "pairs.json").read_text())
        p00 = next(p for p in prs if p["pair"] == "p00")
        chk = run / "r2e_cells"
        chk.mkdir(exist_ok=True)
        rows = []
        for ks in (p00["U"], p00["M"]):
            e = evaluate_cell(ks, lay.idx[ks], chk, log)
            ref = delay.base[ks]["metrics"]
            for k_, v in ref.items():
                w = e["metrics"][k_]
                ds = abs(w["settle_max_s"] - v["settle_max_s"])
                rows.append({"key": ks, "point": k_,
                             "settle_ok": ds <= max(0.03 * v["settle_max_s"], 0.5e-9),
                             "t_s_rel": abs(w["t_s_s"] / v["t_s_s"] - 1),
                             "e_rel": abs(w["e_search_j"] / v["e_search_j"] - 1), "settle_dev_s": ds})
        r2 = {"rows": rows, "pass": all(x["settle_ok"] and x["t_s_rel"] <= 0.01 and x["e_rel"] <= 0.01 for x in rows)}
        write_json(run / "r2e.json", r2, indent=1)
        log(f"R2e: {'pass' if r2['pass'] else 'FAIL'}")

    rounds, status, res = 0, "decided", []
    while True:
        if args.budget_min and time.time() - t_start > args.budget_min * 60:
            status = "segment_end"
            log("segment budget reached; stopping (the next segment resumes)")
            break
        need = {"e2": set(), "mc": [], "rng": {}, "delay": set()}
        res = [select_group(sel, rng, delay, lay, scn, g, need) for scn in CFG["scenarios"] for g in groups]
        rounds += 1
        if need["rng"]:
            n_new = len(rng.own_vals)
            if n_new + len(need["rng"]) > bud["max_new_range_rows"]:
                status = "budget_exceeded_range"
                log("range budget exceeded; stopping")
                break
            jobs = []
            for jb in rng.jobs_for(need["rng"]):
                # amendment 1 (run time only): a combo job is split into row chunks so that both processes work
                k = CFG["range_workers"]
                rows_ = jb["rows"]
                for c in range(k):
                    part = rows_[c::k]
                    if part:
                        jobs.append(dict(jb, rows=part))
            t1 = time.time()
            with ProcessPoolExecutor(max_workers=CFG["range_workers"]) as ex:
                for r_ in ex.map(V.range_job, jobs):
                    rng.add(r_)
                    rng.save()
            log(f"round {rounds}: range of {len(need['rng'])} rows ({time.time() - t1:.0f} s)")
        # amendment 2 (run time only): every kind of pending work of a round is done in that round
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
                    rec = evaluate_cell(ks, lay.idx[ks], sub_run, log)
                except RuntimeError as e_:
                    # amendment 3: an ngspice failure makes the cell not evaluable (it fails the delay condition)
                    rec = {"source": "S5e", "cell": lay.idx[ks]["name"], "failed": str(e_)[-1500:], "metrics": {}}
                    log(f"round {rounds}: {rec['cell']} {ks} not evaluable (ngspice failed)")
                delay.add(ks, rec)
                log(f"round {rounds}: delay of {rec['cell']} {ks} ({time.time() - t1:.0f} s, {len(delay.own)} new)")
        if need["rng"] or need["e2"] or need["mc"] or need["delay"]:
            continue
        break
    out = {"status": status, "rounds": rounds, "n_e2_rows_new": len(store.e2_new), "n_mc_new": len(store.mc_new),
           "n_delay_new": len(delay.own), "n_layouts_new": len(lay.new), "e2_conflicts": store.e2_conflicts,
           "selections": res if status != "segment_end" else []}
    write_json(run / "selections.json", S.s4.clean(out), indent=1)
    log(f"run: {status}; {sum(x['status'] == 'decided' for x in res)} of {len(res)} groups decided")
    return 0


def datasets() -> List[dict]:
    ov = list(csv.DictReader(open(ROOT / CFG["reuse"]["e6_run"] / "overhead.csv", encoding="utf-8")))
    return [{"dataset": r["dataset"], "cells": float(r["cells"]), "features": int(r["features"])}
            for r in ov if r["dataset"]]


def phase_decide(args) -> int:
    run = ROOT / args.run
    cfg_q = json.loads((ROOT / CFG["reuse"]["s4q_config"]).read_text())
    write_json(run / "run_info_decide.json", {"start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg_q)})
    sel = json.loads((run / "selections.json").read_text())
    lay = Layouts(run)
    delay = Delay(run)
    ds = datasets()
    # checks
    r1 = json.loads((run / "r1e.json").read_text())
    r2 = json.loads((run / "r2e.json").read_text()) if (run / "r2e.json").exists() else {"pass": None}
    new_clean = [c for c in lay.new if c.get("clean")]
    r3_rows = {"layouts": len(lay.new), "clean": len(new_clean),
               "controls": all(c["controls"]["R3"] and c["controls"]["R4"] for c in new_clean),
               "unbuildable": sorted(lay.failed)}
    own = {k: v for k, v in delay.own.items() if not v.get("failed")}
    r3_rows_failed = sorted(f"{v['cell']} {k}" for k, v in delay.own.items() if v.get("failed"))
    r3_rows["extraction_max_dev_nm"] = max([v["max_dev_nm"] for v in own.values()] or [0.0])
    r3_rows["r2_lower_max_lsb"] = max([m["r2_lsb_max"] for v in own.values() for m in v["metrics"].values()] or [0.0])
    r3_rows["unsettled"] = [f"{v['cell']} {k}" for v in own.values() for k, m in v["metrics"].items()
                            if not m["settled"]]
    r3 = {"pass": r3_rows["controls"] and r3_rows["extraction_max_dev_nm"] <= 1.0
          and r3_rows["r2_lower_max_lsb"] <= ACFG["checks"]["r2_tol_lsb"] and not r3_rows["unsettled"],
          "not_evaluable": r3_rows_failed, **r3_rows}
    gate = bool(r1["pass"]) and bool(r2["pass"]) and r3["pass"] and sel["status"] == "decided"
    # array choice
    s5c = json.loads((ROOT / CFG["reuse"]["s5c_run"] / "array.json").read_text())
    s5c_g = {(g["set"], g["group"]): g for g in s5c["groups"]}
    area = {ks: c["area_um2"] for ks, c in lay.idx.items()}
    rows = []
    for x in sel["selections"]:
        us = {n: u for n, u in x["U"].items() if is_rec(u) and u.get("status") != "unbuildable"}
        row = {"scenario": x["scenario"], "group": x["group"], "status": x["status"], "U": x["U"], "M": x["M"],
               "choices": []}
        for d in ds:
            for b, copies in (("shared", 1), ("per_feature_column", d["features"])):
                def cost(ks):
                    node = ks.split("|")[1]
                    return d["cells"] * area[ks] + (copies * LUT_UM2 if node == "dac_remap" else 0.0)
                ch = {"dataset": d["dataset"], "bound": b}
                if not us:
                    ch["status"] = "no_U"
                    row["choices"].append(ch)
                    continue
                un = min(us, key=lambda n: (cost(us[n]["ks"]), n))
                u = us[un]
                ms = {n: x["M"].get(f"{un}>{n}") for n in CFG["nodes"]}
                ms = {n: m for n, m in ms.items() if is_rec(m)}
                ch.update({"U": u["ks"], "U_node": un, "cost_U": cost(u["ks"])})
                if not ms:
                    ch["status"] = "no_M"
                    row["choices"].append(ch)
                    continue
                mn = min(ms, key=lambda n: (cost(ms[n]["ks"]), n))
                m = ms[mn]
                ch.update({"status": "chosen", "M": m["ks"], "M_node": mn, "cost_M": cost(m["ks"]),
                           "r_eff": cost(m["ks"]) / cost(u["ks"]), "r_cell": area[m["ks"]] / area[u["ks"]],
                           "delay": delay.compare(m["ks"], u["ks"])})
                old = s5c_g.get((x["scenario"], x["group"]))
                if old:
                    o = next(a for a in old["arrays"] if a["dataset"] == d["dataset"] and a["lut_copies"] == b
                             and a["lut"] == "lut_hi")
                    ch["r_eff_s5c"] = o["r_eff"]
                    ch["changed"] = (m["ks"], u["ks"]) != (old["M"], old["U"])
                row["choices"].append(ch)
        rows.append(row)
    # S5a-format pair list of the new cells for the S5a independent check (R4e b): p00 = the first new baseline
    # (or the first new cell) and the first new co-design cell evaluated in this run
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
                n_adv = sum(1 for c in cs if c.get("status") == "chosen" and c["r_eff"] <= 0.80)
                n_old = sum(1 for c in cs if c.get("r_eff_s5c") is not None and c["r_eff_s5c"] <= 0.80)
                n_m = sum(1 for c in cs if c.get("status") == "chosen")
                n_cell = sum(1 for c in cs if c.get("status") == "chosen" and c["r_cell"] <= 0.80)
                n_safe = sum(1 for c in cs if c.get("status") == "chosen" and c["delay"]["pass"])
                key = f"{scn}|{b}|{d['dataset']}"
                labels[f"Q1e|{key}"] = f"ARRAY_ADVANTAGE_{n_adv}/{n_all} (S5c {n_old}/{n_all})"
                labels[f"Q2e|{key}"] = f"CO_DESIGN_EXISTS_{n_m}/{n_all}; DELAY_SAFE_{n_safe}/{n_m}"
                labels[f"Q3e|{key}"] = f"CELL_ADVANTAGE_{n_cell}/{n_all}"
    write_json(run / "decision.json", {"gate": {"R1e": r1, "R2e": r2, "R3e": r3, "selection_status": sel["status"]},
                                       "labels": labels if gate else {}, "labels_if_gate_passed": labels,
                                       "groups": rows, "end_jst": now_jst().isoformat(timespec="seconds")},
               indent=1)
    print(json.dumps({"gate": {"R1e": r1["pass"], "R2e": r2["pass"], "R3e": r3["pass"],
                               "selection": sel["status"]}}, indent=1))
    for k, v in labels.items():
        if k.startswith("Q1e"):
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
