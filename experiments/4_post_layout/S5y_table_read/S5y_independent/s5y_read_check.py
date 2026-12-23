#!/usr/bin/env python3
"""Independent check of S5y (protocol: experiments/S5y_protocol.md, check R4y).

Written from the protocol, the plan, the S5g table and the input files, without the code or the decks of the
step. Part 1 writes my own ngspice decks of the read path (2 netlists x 8 address bits x 3 conditions x 3 wire
capacitances), runs them and compares every delay and read time with decision_s5y.json. Part 2 rebuilds every
row and summary value of both forms from the stored records, with the read times of the result file (exact) and,
for information, with my own read times.

    python experiments/S5y_independent/s5y_read_check.py --run results/S5y_<stamp> [--cache DIR] [--workers 2]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from statistics import median

import numpy as np

sys.dont_write_bytecode = True   # the modules imported from the repository leave nothing behind

NETS = ("T_lo", "T_hi")
BITS = range(8)
CELL_FILES = ("sky130_fd_sc_hd__buf_1.spice", "sky130_fd_sc_hd__mux4_1.spice")
PVT_DIR = "third_party/sky130_fd_pr_subset_pvt"
OPTS = {"dac_remap": ("T_lo", "T_hi"), "supply": ("none", "T_hi")}  # periphery choices per node
V_TOL = 1e-3          # absolute tolerance (V) for the three swing voltages
ARITH_TOL = 1e-9      # relative tolerance of the arithmetic of part 2
R3_TOL = 1e-12
STEP_CODE = "experiments/S5y_table_read.py"   # hashed (bytes only), never read otherwise
# the settings of the other steps, and one thread (ngspice runs 2 by default); part of the cache key
SPICEINIT = "set ngbehavior=hsa\nset ng_nomodcheck\nset num_threads=1\n"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rdev(a: float, b: float) -> float:
    m = max(abs(a), abs(b))
    return 0.0 if m == 0 else abs(a - b) / m


def cap_key(c: float) -> str:
    return str(int(round(c * 1e15)))


class Cmp:
    """Collects compared values, differences and the largest relative deviation per category."""

    def __init__(self):
        self.n, self.diffs, self.dev = Counter(), [], {}

    def bad(self, cat, where, got, exp, why=""):
        self.diffs.append({"cat": cat, "where": where, "mine": got, "result": exp, "why": why})

    def num(self, cat, where, got, exp, tol):
        self.n[cat] += 1
        if not isinstance(exp, (int, float)) or isinstance(exp, bool) or exp is None or got is None:
            return self.bad(cat, where, got, exp, "type")
        d = rdev(float(got), float(exp))
        self.dev[cat] = max(self.dev.get(cat, 0.0), d)
        if d > tol:
            self.bad(cat, where, got, exp, f"rel {d:.3g}")

    def same(self, cat, where, got, exp):
        self.n[cat] += 1
        if got != exp or type(got) is not type(exp):
            self.bad(cat, where, got, exp)

    def tree(self, cat, where, got, exp, tol):
        """Recursive comparison: keys must match, floats relative tol, everything else exact."""
        if isinstance(got, dict):
            if not isinstance(exp, dict):
                return self.bad(cat, where, "dict", type(exp).__name__)
            if set(got) != set(exp):
                self.n[cat] += 1
                self.bad(cat, where, sorted(set(got) - set(exp)), sorted(set(exp) - set(got)), "keys")
            for k in got:
                if k in exp:
                    self.tree(cat, f"{where}.{k}", got[k], exp[k], tol)
        elif isinstance(got, list) and isinstance(exp, list) and len(got) == len(exp):
            for k, (x, y) in enumerate(zip(got, exp)):
                self.tree(cat, f"{where}[{k}]", x, y, tol)
        elif isinstance(got, float):
            self.num(cat, where, got, exp, tol)
        else:
            self.same(cat, where, got, exp)


# ---------------------------------------------------------------- part 1: my decks of the read path
def make_deck(cells: Path, models: Path, cfg: dict, net: str, bit: int, cond: str, cap_f: float) -> str:
    """One transient of the path of address bit `bit` (output bit 0, the first multiplexer of every level)."""
    c = cfg["conditions"][cond]
    vdd, lvl = c["vdd"], bit // 2
    sel, oth, hi = ("S0", "S1", "A1") if bit % 2 == 0 else ("S1", "S0", "A2")
    e, s, hp = cfg["tran"]["edge_s"], cfg["source"]["slew_s"], cfg["tran"]["half_period_s"]
    L = [f"* S5y independent: {net} ra{bit} {cond} C={cap_f:g}"]
    L += [f'.include "{cells / f}"' for f in CELL_FILES]
    L += [f'.include "{models / ("hd_" + c["corner"] + ".lib.spice")}"', f".temp {c['temp_c']}",
          f"vdd vdd 0 {vdd}",
          f"vsrc src 0 pwl(0 0 {e:g} 0 {e + s:g} {vdd} {e + hp:g} {vdd} {e + hp + s:g} 0)"]
    wired = []

    def buf(name, a, x):
        L.append(f"x{name} {a} 0 0 vdd vdd {x} sky130_fd_sc_hd__buf_1")

    def mux(name, pins, x):
        p = {k: "0" for k in ("A0", "A1", "A2", "A3", "S0", "S1")}
        p.update(pins)
        L.append(f"x{name} {p['A0']} {p['A1']} {p['A2']} {p['A3']} {p['S0']} {p['S1']} 0 0 vdd vdd {x} "
                 "sky130_fd_sc_hd__mux4_1")

    node = "src"
    if net == "T_hi":
        for j in range(4 - lvl):                  # buffer levels of the tree, source side first
            out = f"b{j}"
            buf(f"bp{j}", node, out)
            for k in range(1 if j == 0 else 3):   # the other buffers on the same net, outputs open
                buf(f"be{j}_{k}", node, f"beo{j}_{k}")
            wired.append(out)
            node = out
        for k in range(3):                        # the three other select pins on the last net, outputs open
            mux(f"me{k}", {sel: node}, f"meo{k}")
    mux(f"mp{lvl}", {sel: node, hi: "vdd"}, f"m{lvl}")
    wired.append(f"m{lvl}")
    for lv in range(lvl + 1, 4):
        mux(f"mp{lv}", {"A0": f"m{lv - 1}"}, f"m{lv}")
        wired.append(f"m{lv}")
    buf("load", "m3", "ld")
    if cap_f > 0:
        L += [f"cw{k} {n} 0 {cap_f:g}" for k, n in enumerate(wired)]
    stop = e + 2 * hp
    L += [f".tran {cfg['tran']['step_s']:g} {stop:g}", ".control", "set wr_singlescale", "set wr_vecnames",
          "run", "wrdata wave.txt v(src) v(m3)", "quit", ".endc", ".end", ""]
    return "\n".join(L)


def crossing(t, v, level, rising, after):
    """First crossing of `level` in the given direction after time `after`, linear between time points."""
    a = v - level
    i0 = int(np.searchsorted(t, after))
    for k in range(max(i0, 0), len(t) - 1):
        if (a[k] < 0 <= a[k + 1]) if rising else (a[k] > 0 >= a[k + 1]):
            return float(t[k] + (t[k + 1] - t[k]) * (-a[k]) / (a[k + 1] - a[k]))
    return None


def measure(wave: Path, vdd: float, cfg: dict) -> dict:
    d = np.loadtxt(wave, skiprows=1)
    t, vs, vo = d[:, 0], d[:, 1], d[:, 2]
    e, hp = cfg["tran"]["edge_s"], cfg["tran"]["half_period_s"]
    h = cfg["threshold"] * vdd
    sr, sf = crossing(t, vs, h, True, 0.0), crossing(t, vs, h, False, e + hp / 2)
    orr = crossing(t, vo, h, True, sr) if sr is not None else None
    of = crossing(t, vo, h, False, sf) if sf is not None else None
    return {"t_rise": None if orr is None else orr - sr, "t_fall": None if of is None else of - sf,
            "v_low": float(np.interp(e - 0.5e-9, t, vo)), "v_high": float(np.interp(e + hp - 0.4e-9, t, vo)),
            "v_end": float(np.interp(e + 2 * hp - 0.4e-9, t, vo)), "points": int(len(t))}


def swing_ok(m: dict, vdd: float) -> bool:
    return (m["t_rise"] is not None and m["t_fall"] is not None and m["t_rise"] > 0 and m["t_fall"] > 0
            and m["v_low"] < 0.05 * vdd and m["v_high"] > 0.95 * vdd and m["v_end"] < 0.05 * vdd)


def simulate(root: Path, cfg: dict, work: Path, cache: Path | None, workers: int):
    cells, models = root / cfg["cells_dir"], root / cfg["models_dir"]
    fh = "".join(sha(p) for d in (cells, models, root / PVT_DIR) for p in sorted(d.iterdir()) if p.is_file())
    jobs = [(n, b, c, x) for n in NETS for c in cfg["conditions"] for x in cfg["wire_cap_f"] for b in BITS]
    v = subprocess.run(["ngspice", "-v"], capture_output=True, text=True)
    version = [x.strip(" *") for x in (v.stdout + v.stderr).splitlines() if "ngspice-" in x][:1]

    def one(job):
        net, bit, cond, cap = job
        text = make_deck(cells, models, cfg, net, bit, cond, cap)
        key = hashlib.sha256((text.replace(str(root), "<ROOT>") + SPICEINIT + fh).encode()).hexdigest()
        if cache is not None and (cache / f"{key}.json").exists():
            return job, json.loads((cache / f"{key}.json").read_text()), True
        d = work / key[:16]
        d.mkdir(parents=True, exist_ok=True)
        (d / "deck.cir").write_text(text)
        (d / ".spiceinit").write_text(SPICEINIT)
        p = subprocess.run(["ngspice", "-b", "deck.cir"], cwd=d, capture_output=True, text=True, timeout=900,
                           env=dict(os.environ, OMP_NUM_THREADS="1", OMP_WAIT_POLICY="PASSIVE"))
        try:
            m = measure(d / "wave.txt", cfg["conditions"][cond]["vdd"], cfg)
        except (OSError, ValueError, IndexError):
            m = {"t_rise": None, "t_fall": None, "v_low": None, "v_high": None, "v_end": None, "error": p.returncode}
        if cache is not None and "error" not in m:
            (cache / f"{key}.json").write_text(json.dumps(m))
        shutil.rmtree(d, ignore_errors=True)
        return job, m, False

    with ThreadPoolExecutor(max_workers=workers) as ex:
        res = list(ex.map(one, jobs))
    return res, version


def part1(root, cfg, res, stored, cmp: Cmp, tol):
    per_bit, tread, bad = {}, {}, []
    for (net, bit, cond, cap), m, _ in res:
        vdd = cfg["conditions"][cond]["vdd"]
        ok = m.get("v_low") is not None and swing_ok(m, vdd)
        if not ok:
            bad.append(f"{net}|{cond}|{cap_key(cap)}|ra{bit}")
        per_bit.setdefault(net, {}).setdefault(cond, {}).setdefault(cap_key(cap), {})[f"ra{bit}"] = dict(m, ok=ok)
    for net, cond, ck in product(NETS, cfg["conditions"], map(cap_key, cfg["wire_cap_f"])):
        b = per_bit[net][cond][ck]
        cand = [(v[e], k) for k, v in b.items() for e in ("t_rise", "t_fall") if v[e] is not None]
        tr, bit = max(cand) if cand else (None, None)
        tread.setdefault(net, {}).setdefault(cond, {})[ck] = {"t_read_s": tr, "bit": bit}
    sp, sr = stored["read"].get("per_bit", {}), stored["read"].get("t_read", {})
    for net, cond, ck in product(NETS, cfg["conditions"], map(cap_key, cfg["wire_cap_f"])):
        vdd = cfg["conditions"][cond]["vdd"]
        w = f"{net}|{cond}|{ck}"
        sb = sp.get(net, {}).get(cond, {}).get(ck, {})
        mine = per_bit[net][cond][ck]
        if set(sb) != set(mine):
            cmp.bad("per_bit", w, sorted(mine), sorted(sb), "bits")
        for bk, m in mine.items():
            s = sb.get(bk)
            if s is None:
                continue
            for e in ("t_rise", "t_fall"):
                cmp.num("delay", f"{w}|{bk}|{e}", m[e], s.get(e), tol)
            for e in ("v_low", "v_high", "v_end"):
                cmp.n["swing"] += 1
                if s.get(e) is None or m[e] is None or abs(m[e] - s[e]) > V_TOL:
                    cmp.bad("swing", f"{w}|{bk}|{e}", m[e], s.get(e), f"abs > {V_TOL}")
            cmp.same("ok", f"{w}|{bk}|ok", m["ok"], s.get("ok"))
            try:                                   # the stored flag must follow the rule on the stored values
                rule = swing_ok(s, vdd)
            except (TypeError, KeyError):
                rule = None
            cmp.same("ok_rule", f"{w}|{bk}|ok from stored values", rule, s.get("ok"))
        st = sr.get(net, {}).get(cond, {}).get(ck, {})
        cmp.num("t_read", f"{w}|t_read_s", tread[net][cond][ck]["t_read_s"], st.get("t_read_s"), tol)
        cmp.same("t_read_bit", f"{w}|bit", tread[net][cond][ck]["bit"], st.get("bit"))
        if sb:                                     # the stored read time must be the largest stored delay
            mx = max((v[e], k) for k, v in sb.items() for e in ("t_rise", "t_fall"))
            cmp.num("t_read_from_stored", f"{w}|max of stored delays", mx[0], st.get("t_read_s"), 1e-15)
            cmp.same("t_read_from_stored", f"{w}|bit of stored delays", mx[1], st.get("bit"))
    cmp.same("read", "read.decks", len(res), stored["read"].get("decks"))
    cmp.same("read", "read.bad", bad, stored["read"].get("bad"))
    caps = [cap_key(c) for c in sorted(cfg["wire_cap_f"])]
    falls = [f"{n}|{c}|{caps[i + 1]}" for n in NETS for c in cfg["conditions"] for i in range(len(caps) - 1)
             if (tread[n][c][caps[i + 1]]["t_read_s"] or 0) < (tread[n][c][caps[i]]["t_read_s"] or 0)]
    pos = all(v["t_rise"] is not None and v["t_rise"] > 0 and v["t_fall"] > 0
              for n in per_bit.values() for c in n.values() for k in c.values() for v in k.values())
    r1 = {"decks": len(res), "bad": bad, "delays_positive": pos, "not_growing_with_wire_cap": falls,
          "pass": len(res) == 144 and not bad and pos and not falls}
    for k in ("decks", "bad", "delays_positive", "not_growing_with_wire_cap", "pass"):
        cmp.same("gate", f"gate.R1y.{k}", r1[k], stored["gate"]["R1y"].get(k))
    return tread, r1


def paths(root, cfg):
    """The read path of every address bit from the S5g table (class Table, function buffers)."""
    sys.path[:0] = [str(root / "experiments"), str(root / "src")]
    import S5g_periphery as G
    g = json.loads((root / cfg["s5g_config"]).read_text())
    out, facts = {}, {}
    for net in NETS:
        n = g["netlists"][net]
        t = G.Table(g["table"]["entries_bits"], g["table"]["word_bits"], n["storage"], n["clock_gate"])
        fo, f = t.fanouts(), n["max_fanout"]
        facts[net] = {"mux4": sum(1 for i in t.inst if i[0] == "mux4_1"), "ra0": fo["ra0"], "ra1": fo["ra1"],
                      "max_fanout": f, "buf_1": t.counts(f).get("buf_1", 0)}
        lst = []
        for b in BITS:
            levels, k = [], fo[f"ra{b}"]
            while f is not None and k > f:
                k = -(-k // f)
                levels.append(k)
            lvl = b // 2
            chain = [{"mux": f"mx0_{lvl}_0", "select": "S0" if b % 2 == 0 else "S1"}]
            chain += [{"mux": f"mx0_{x}_0", "data": "A0"} for x in range(lvl + 1, 4)]
            for x in chain:                        # the chain must exist in the table as named
                inst = {i[1]: i[2] for i in t.inst if i[0] == "mux4_1"}
                assert x["mux"] in inst and (inst[x["mux"]][x["select"]] == f"ra{b}" if "select" in x else True)
            lst.append({"bit": b, "net": f"ra{b}", "select_pins": fo[f"ra{b}"], "buffer_levels": levels,
                        "loads_per_buffer": [f] * len(levels), "source_loads": levels[-1] if levels else fo[f"ra{b}"],
                        "chain": chain, "output": "r0"})
            assert G.buffers(fo[f"ra{b}"], f) == sum(levels)
        out[net] = lst
    m0 = g["netlists"]["M0_hi"]
    t = G.Table(g["table"]["entries_bits"], g["table"]["word_bits"], "dfxtp_1", False)
    mux = [i for i in t.inst if i[0] == "mux4_1"]
    fo = Counter(p[s] for _, _, p in mux for s in ("S0", "S1"))
    facts["M0_hi"] = {"mux4": len(mux), "ra0": fo["ra0"], "ra1": fo["ra1"], "max_fanout": m0["max_fanout"],
                      "buf_1": sum(G.buffers(x, m0["max_fanout"]) for x in fo.values())}
    return out, facts, g


# ---------------------------------------------------------------- part 2: the reads of one search
def s5a_records(root):
    sys.path[:0] = [str(root / "experiments"), str(root / "src")]
    argv, sys.argv = sys.argv, sys.argv[:1]
    try:
        import S5e_reselect as E
        return dict(E.s5a_metrics())
    finally:
        sys.argv = argv


def stats(xs):
    return {"n": len(xs), "min": min(xs), "median": median(xs), "max": max(xs)} if xs else {"n": 0}


def build_form(root, cfg, form, tread, s5a, feats):
    run = root / cfg["forms"][form]
    rec = dict(s5a)
    for f in cfg["record_files"][form]:
        rec.update(json.loads((root / f).read_text()))
    cases = [c for c in json.loads((run / "decision.json").read_text())["part_b"]["final"]["cases"]
             if c.get("bound") == "shared" and c.get("status") == "chosen"]
    pts = [f"{c}|{e}" for c in cfg["conditions"] for e in cfg["ends"]]
    caps = [cap_key(c) for c in cfg["wire_cap_f"]]
    rows, missing = [], []
    for c in cases:
        F = feats[c["dataset"]]
        if c["M"] not in rec or c["U"] not in rec:
            missing += [k for k in (c["M"], c["U"]) if k not in rec]
            continue
        tM = {p: rec[c["M"]]["metrics"][p]["t_search_s"] for p in pts}
        tU = {p: rec[c["U"]]["metrics"][p]["t_search_s"] for p in pts}
        om, ou = OPTS[c["M_node"]], OPTS[c["U_node"]]
        combos = [(k, k) for k in om] if c["M_node"] == c["U_node"] else list(product(om, ou))
        wire = {}
        for ck in caps:
            def tr(k, p):
                return 0.0 if k == "none" else tread[k][p.split("|")[0]][ck]["t_read_s"]
            lr = {f"{a}|{b}": max((tM[p] + F * tr(a, p)) / (tU[p] + F * tr(b, p)) for p in pts) for a, b in combos}
            ros = {}
            for k in om:
                v = [F * tr(k, p) / tM[p] for p in pts]
                ros[k] = {"min": min(v), "max": max(v)}
            wire[ck] = {"latency_ratio": lr, "latency_ratio_worst": max(lr.values()),
                        "latency_ratio_best": min(lr.values()), "reads_over_search_M": ros}
        rows.append({"scenario": c["scenario"], "group": c["group"], "dataset": c["dataset"], "features": F,
                     "U": c["U"], "M": c["M"], "U_node": c["U_node"], "M_node": c["M_node"],
                     "search_ratio_no_reads": max(tM[p] / tU[p] for p in pts),
                     "t_search_M_s": tM, "t_search_U_s": tU, "wire": wire})
    summ = {}
    for ds in dict.fromkeys(r["dataset"] for r in rows):
        rs = [r for r in rows if r["dataset"] == ds]
        tab = [r for r in rs if r["M_node"] == "dac_remap"]
        F = feats[ds]
        e = {"features": F, "cases": len(rs), "pair_types": dict(Counter(f"{r['U_node']}>{r['M_node']}" for r in rs)),
             "reads_per_search_s": {n: {c: {ck: F * tread[n][c][ck]["t_read_s"] for ck in caps}
                                        for c in cfg["conditions"]} for n in NETS},
             "search_ratio_no_reads": stats([r["search_ratio_no_reads"] for r in rs]), "wire": {}}
        for ck in caps:
            w = [r["wire"][ck] for r in rs]
            e["wire"][ck] = {"latency_ratio_worst": stats([x["latency_ratio_worst"] for x in w]),
                             "latency_ratio_best": stats([x["latency_ratio_best"] for x in w]),
                             "cases_worst_at_most_1": sum(x["latency_ratio_worst"] <= 1 for x in w),
                             "table_cases": len(tab),
                             "reads_over_search_M_T_lo_min": stats(
                                 [r["wire"][ck]["reads_over_search_M"]["T_lo"]["min"] for r in tab]),
                             "reads_over_search_M_T_hi_max": stats(
                                 [r["wire"][ck]["reads_over_search_M"]["T_hi"]["max"] for r in tab])}
        summ[ds] = e
    # R3y: the ratio without reads against delay.worst.t_search_s of the selection record of M
    sel_run = root / json.loads((run / "config_used.json").read_text())["s5f_run"]
    sels = {(s["scenario"], s["group"]): s for s in json.loads((sel_run / "selections.json").read_text())["selections"]}
    r3_dev, r3_differ, r3_missing = 0.0, [], list(missing)
    for r in rows:
        pt = f"{r['U_node']}>{r['M_node']}"
        try:
            m = sels[(r["scenario"], r["group"])]["M"][pt]
            ref = m["delay"]["worst"]["t_search_s"]
            if m.get("ks") != r["M"]:
                r3_differ.append([r["scenario"], r["group"], r["dataset"], "selected M differs"])
        except (KeyError, TypeError):
            r3_missing.append(f"selection {r['scenario']}|{r['group']}|{pt}")
            continue
        d = rdev(r["search_ratio_no_reads"], ref)
        r3_dev = max(r3_dev, d)
        if d > R3_TOL:
            r3_differ.append([r["scenario"], r["group"], r["dataset"], d])
    # R3y, second condition: search time = settling time + sensing time, every point, both records
    n_sum, sum_dev, sum_differ = 0, 0.0, []
    for r in rows:
        for cell in dict.fromkeys((r["U"], r["M"])):
            for p in pts:
                e = rec[cell]["metrics"][p]
                d = rdev(e["t_search_s"], e["settle_max_s"] + e["t_s_s"])
                n_sum, sum_dev = n_sum + 1, max(sum_dev, d)
                if d > R3_TOL:
                    sum_differ.append([cell, p, d])
    r3 = {"cases": len(cases), "missing_records": r3_missing, "largest_rel_dev": r3_dev, "differ": r3_differ,
          "sum_entries_checked": n_sum, "sum_largest_rel_dev": sum_dev, "sum_differ": sum_differ,
          "pass": not r3_missing and not r3_differ and not sum_differ}
    dec = json.loads((run / "decision_s5t.json").read_text())
    r0 = {"form_of_run": dec.get("form"), "smoke_of_run": dec.get("smoke"), "gate_pass": dec.get("gate", {}).get("pass")}
    r0["pass"] = r0["form_of_run"] == form and r0["smoke_of_run"] is False and r0["gate_pass"] is True
    return {"s5t_run": cfg["forms"][form], "cases": len(cases), "summary": summ, "rows": rows}, r3, r0


def compare_form(cmp: Cmp, cat, mine, stored, tol):
    cmp.same(cat, "s5t_run", mine["s5t_run"], stored.get("s5t_run"))
    cmp.same(cat, "cases", mine["cases"], stored.get("cases"))
    key = lambda r: (r["scenario"], r["group"], r["dataset"])  # noqa: E731
    srows = stored.get("rows", [])
    cnt = Counter(key(r) for r in srows)
    for k, n in cnt.items():
        if n > 1:
            cmp.bad(cat, f"rows {k}", 1, n, "duplicated row")
    sidx = {key(r): r for r in srows}
    mk = {key(r) for r in mine["rows"]}
    for k in sorted(set(sidx) - mk):
        cmp.bad(cat, f"rows {k}", None, "present", "row not rebuilt")
    for r in mine["rows"]:
        s = sidx.get(key(r))
        if s is None:
            cmp.n[cat] += 1
            cmp.bad(cat, f"rows {key(r)}", "present", None, "row missing")
        else:
            cmp.tree(cat, f"rows[{'|'.join(key(r))}]", r, s, tol)
    cmp.tree(cat, "summary", mine["summary"], stored.get("summary", {}), tol)


def inputs_check(root, run, stored, allow_missing):
    out = {"checked": 0, "differ": [], "missing": [], "not_hashed": []}
    for sec in ("inputs", "sha256"):
        for rel, h in stored.get(sec, {}).items():
            p = root / rel                         # STEP_CODE too: only the sha256 of its bytes
            if not p.exists():
                out["missing"].append(rel)
                continue
            out["checked"] += 1
            if sha(p) != h:
                out["differ"].append(rel)
                if rel.endswith("S5y_config.json") and (run / "config_used.json").exists():
                    out["config_used_matches_stored_hash"] = sha(run / "config_used.json") == h
    out["pass"] = not out["differ"] and (allow_missing or not out["missing"])
    return out


def manifest(d: Path):
    man = json.loads((d / "MANIFEST.json").read_text())["files"]
    files = [p for p in sorted(d.iterdir()) if p.is_file() and p.name != "MANIFEST.json"]
    differ = [p.name for p in files if p.name in man and sha(p) != man[p.name]]
    differ += [n for n in man if not (d / n).exists()]
    extra = [p.name for p in files if p.name not in man]
    return {"files": len(files), "differ": differ, "not_in_manifest": extra, "pass": not differ and not extra}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--root", default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument("--out")
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--cache")
    ap.add_argument("--work")
    ap.add_argument("--allow-missing-inputs", action="store_true")
    ap.add_argument("--tol", type=float, default=1e-5, help="relative tolerance for delays and read times")
    a = ap.parse_args()
    t0 = time.time()
    root = Path(a.root).resolve()
    run = Path(a.run) if Path(a.run).is_absolute() else root / a.run
    run = run.resolve()
    run_name = str(run.relative_to(root)) if run.is_relative_to(root) else run.name
    stored = json.loads((run / "decision_s5y.json").read_text())
    cfg = json.loads((run / "config_used.json").read_text())
    cache = Path(a.cache).resolve() if a.cache else None
    if cache:
        cache.mkdir(parents=True, exist_ok=True)
    cmp, own = Cmp(), {}

    # R0y facts of the table, the read paths of the S5g table
    mypaths, facts, g = paths(root, cfg)
    cmp.tree("paths", "read.paths", mypaths, stored["read"].get("paths", {}), 0.0)
    per = json.loads((root / cfg["s5g_run"] / "periphery.json").read_text())
    s5g_ok = (per.get("gate") is True and all(facts[n]["mux4"] == 680 for n in facts)
              and all(facts[n][b] == 512 for n in facts for b in ("ra0", "ra1"))
              and facts["T_lo"]["max_fanout"] is None and facts["T_hi"]["max_fanout"] == 4
              and facts["M0_hi"]["max_fanout"] == 4
              and per["tables"]["T_hi"]["cells"].get("buf_1") == facts["T_hi"]["buf_1"]
              and per["m0"]["upper"]["cells"].get("buf_1") == facts["M0_hi"]["buf_1"]
              and all(per["tables"][n]["cells"]["mux4_1"] == 680 for n in NETS))
    own["R0y_table"] = {"facts": facts, "s5g_gate": per.get("gate"), "pass": s5g_ok}
    sg = stored["gate"]["R0y"].get("s5g", {})
    cmp.same("gate", "gate.R0y.s5g.gate_pass", per.get("gate"), sg.get("gate_pass"))
    cmp.same("gate", "gate.R0y.s5g.mux4_cells all 680", True, all(x == 680 for x in sg.get("mux4_cells", [0])))
    cmp.same("gate", "gate.R0y.s5g.select_pins all 512", True,
             all(x == 512 for x in sg.get("select_pins_ra0_ra1", [0])))
    cmp.same("gate", "gate.R0y.s5g.max_fanout", {"T_lo": [None, None], "T_hi": [4, 4]}, sg.get("max_fanout"))
    cmp.same("gate", "gate.R0y.s5g.m0_hi_max_fanout", [4, 4], sg.get("m0_hi_max_fanout"))
    cmp.same("gate", "gate.R0y.s5g.pass", s5g_ok, sg.get("pass"))

    # R2y
    own["R2y"] = {"cells": manifest(root / cfg["cells_dir"]), "models": manifest(root / cfg["models_dir"])}
    own["R2y"]["pass"] = own["R2y"]["cells"]["pass"] and own["R2y"]["models"]["pass"]
    cmp.tree("gate", "gate.R2y", own["R2y"], stored["gate"].get("R2y", {}), 0.0)

    # part 1
    work = Path(a.work) if a.work else Path(tempfile.mkdtemp(prefix="s5y_indep_"))
    work.mkdir(parents=True, exist_ok=True)
    res, version = simulate(root, cfg, work, cache, a.workers)
    if not a.work:
        shutil.rmtree(work, ignore_errors=True)
    cached = sum(1 for *_, c in res if c)
    tread_mine, own["R1y"] = part1(root, cfg, res, stored, cmp, a.tol)
    tread_res = {n: {c: {k: dict(v) for k, v in x.items()} for c, x in stored["read"]["t_read"][n].items()}
                 for n in NETS}

    # part 2
    s5a = s5a_records(root)
    with open(root / cfg["e6_overhead"]) as fh:
        feats = {r["dataset"]: int(r["features"]) for r in csv.DictReader(fh) if r["dataset"]}
    own["R0y_runs"], own["R3y"], mine_dev = {}, {}, {}
    for form in cfg["forms"]:
        mine, r3, r0 = build_form(root, cfg, form, tread_res, s5a, feats)
        own["R0y_runs"][form], own["R3y"][form] = r0, r3
        compare_form(cmp, f"form_{form}", mine, stored["forms"].get(form, {}), ARITH_TOL)
        for k in r0:
            cmp.same("gate", f"gate.R0y.{form}.{k}", r0[k], stored["gate"]["R0y"].get(form, {}).get(k))
        for k in ("cases", "missing_records", "differ", "pass"):
            cmp.same("gate", f"gate.R3y.{form}.{k}", r3[k], stored["gate"]["R3y"].get(form, {}).get(k))
        mine2, _, _ = build_form(root, cfg, form, tread_mine, s5a, feats)   # informative: my read times
        info = Cmp()
        compare_form(info, "x", mine2, stored["forms"].get(form, {}), float("inf"))
        mine_dev[form] = max(info.dev.values(), default=0.0)
    own["inputs"] = inputs_check(root, run, stored, a.allow_missing_inputs)
    ok_gate = (own["R0y_table"]["pass"] and all(x["pass"] for x in own["R0y_runs"].values()) and own["R1y"]["pass"]
               and own["R2y"]["pass"] and all(x["pass"] for x in own["R3y"].values()))
    cmp.same("gate", "gate.pass (R0y-R3y, R5y as stored)",
             ok_gate and stored["gate"].get("R5y", {}).get("pass") is True, stored["gate"].get("pass"))

    r0_all = s5g_ok and all(x["pass"] for x in own["R0y_runs"].values())
    cmp.same("gate", "gate.R0y.pass", r0_all, stored["gate"]["R0y"].get("pass"))
    cmp.same("gate", "gate.R3y.pass", all(x["pass"] for x in own["R3y"].values()), stored["gate"]["R3y"].get("pass"))
    not_rebuilt = ["gate.R5y (hashes at the start and end of the step run)",
                   "gate.R3y.*.largest_rel_dev (my own value is reported, not compared)",
                   "gate.R0y.s5g list orders (checked as values: all 680, all 512, fan-out rules)",
                   "ngspice (version text)", "start_jst", "end_jst", "experiment"]
    known_r = {"paths", "decks", "bad", "per_bit", "t_read"}
    known_f = {"s5t_run", "cases", "summary", "rows"}
    not_rebuilt += [f"read.{k}" for k in stored.get("read", {}) if k not in known_r]
    not_rebuilt += [f"forms.{f}.{k}" for f in stored.get("forms", {}) for k in stored["forms"][f] if k not in known_f]
    not_rebuilt += [f"forms.{f}" for f in stored.get("forms", {}) if f not in cfg["forms"]]
    if own["inputs"]["not_hashed"]:
        not_rebuilt.append("sha256 of " + ", ".join(own["inputs"]["not_hashed"]) + " (the step's code, not opened)")
    delays = [rdev(m[e], stored["read"]["per_bit"][n][c][cap_key(x)][f"ra{b}"][e])
              for (n, b, c, x), m, _ in res for e in ("t_rise", "t_fall")
              if m.get(e) is not None and isinstance(stored["read"]["per_bit"].get(n, {}).get(c, {}).get(cap_key(x), {})
                                                    .get(f"ra{b}", {}).get(e), float)]
    own_pass = ok_gate and own["inputs"]["pass"]
    out = {"what": "S5y independent check (R4y)", "run": run_name, "tol_delay_rel": a.tol, "tol_arith_rel": ARITH_TOL,
           "ngspice": version, "simulations": len(res), "from_cache": cached,
           "values_compared": dict(cmp.n), "values_compared_total": sum(cmp.n.values()),
           "differences": cmp.diffs[:300], "n_differences": len(cmp.diffs),
           "largest_rel_dev": cmp.dev,
           "delay_dev_stats": {"n": len(delays), "max": max(delays, default=None),
                               "above_1e-4": sum(d > 1e-4 for d in delays), "above_1e-3": sum(d > 1e-3 for d in delays),
                               "above_1e-2": sum(d > 1e-2 for d in delays)},
           "my_read_times": tread_mine, "rows_with_my_read_times_largest_rel_dev": mine_dev,
           "own_checks": own, "not_rebuilt": not_rebuilt, "seconds": round(time.time() - t0, 1)}
    out["pass"] = not cmp.diffs and own_pass
    if not a.no_write:
        dst = Path(a.out) if a.out else run / "independent_check.json"
        dst.write_text(json.dumps(out, indent=1, default=str))
    print(f"S5y independent check of {run_name}: {sum(cmp.n.values())} values compared, {len(cmp.diffs)} differ")
    print(f"simulations {len(res)} ({cached} from cache); largest relative deviation of delays "
          f"{out['delay_dev_stats']['max']}; with my read times the rows deviate by at most {mine_dev}")
    print("own checks: " + ", ".join(f"{k} {'pass' if (v.get('pass') if 'pass' in v else all(x['pass'] for x in v.values())) else 'FAIL'}"
                                     for k, v in own.items()))
    print("R3y settle + sense: " + ", ".join(f"{f} {x['sum_entries_checked']} entries, largest rel "
                                              f"{x['sum_largest_rel_dev']:.3g}" for f, x in own["R3y"].items()))
    if own["inputs"]["differ"] or own["inputs"]["missing"]:
        print(f"input hashes differ: {own['inputs']['differ']}; missing: {own['inputs']['missing']}")
    for d in cmp.diffs[:20]:
        print("  differs:", json.dumps(d, default=str)[:300])
    print("PASS" if out["pass"] else "FAIL")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
