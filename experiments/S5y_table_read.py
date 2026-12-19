"""S5y: read time of the shared look-up table of S5g, and what the serial reads add to a search.

S5h finds an array advantage that holds over the whole periphery box only with one table shared by the array. A shared
table is read once per feature before a search, and S5g gave the table an area but no timing. Here I simulate the read
path of the two table netlists of S5g with the transistor netlists of the standard cells (ngspice, sky130 models), and
set the reads of one search against the stored search times of the chosen cells.

    python experiments/S5y_table_read.py
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5e_reselect as E  # noqa: E402  (only the stored S5a metric records)
import S5g_periphery as P  # noqa: E402  (the table netlist of S5g, unchanged)

sys.argv = _ARGV

from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import SPICEINIT  # noqa: E402  (the ngspice settings of the other steps)

CFG = json.loads((ROOT / "experiments" / "S5y_config.json").read_text())
BUF, MUX = "sky130_fd_sc_hd__buf_1", "sky130_fd_sc_hd__mux4_1"
FILES = ["experiments/S5y_config.json", "experiments/S5y_table_read.py", "experiments/S5g_config.json",
         "experiments/S5g_periphery.py", "experiments/S5e_reselect.py", "src/pcm_acam/io_utils.py",
         "src/pcm_acam/spice_iv.py"]


# ---------------------------------------------------------------- the read path of a table netlist
def tree_levels(n: int, f) -> list:
    """Buffers per level of the tree S5g counts for a net of n loads (its function `buffers`), loads side first."""
    if f is None or n <= f:
        return []
    b = math.ceil(n / f)
    return [b] + tree_levels(b, f)


def read_path(bit: int, max_fanout) -> dict:
    """The path from address bit `bit` to output bit 0 in the table of S5g: the buffer levels on the select net, the
    multiplexer that the net selects, and the multiplexers behind it with the data pin the signal enters."""
    g = P.CFG["table"]
    t = P.Table(g["entries_bits"], g["word_bits"], "dlxtp_1", False)
    mux = [(name, pins) for cell, name, pins in t.inst if cell == "mux4_1"]
    net = f"ra{bit}"
    fan = sum(1 for _, p in mux for s in ("S0", "S1") if p[s] == net)
    first = next((name, p) for name, p in mux if net in (p["S0"], p["S1"]) and name.startswith("mx0_"))
    chain = [{"mux": first[0], "select": "S0" if first[1]["S0"] == net else "S1"}]
    out = first[1]["X"]
    while True:
        nxt = [(name, p, pin) for name, p in mux for pin in ("A0", "A1", "A2", "A3") if p[pin] == out]
        if not nxt:
            break
        name, p, pin = nxt[0]
        chain.append({"mux": name, "data": pin})
        out = p["X"]
    levels = tree_levels(fan, max_fanout)                    # loads side first
    sizes = [fan] + levels                                   # loads, then the buffers of each level
    drives = [math.ceil(sizes[k] / sizes[k + 1]) for k in range(len(levels))]   # loads of one buffer of level k
    return {"bit": bit, "net": net, "select_pins": fan, "buffer_levels": levels,
            "loads_per_buffer": drives, "source_loads": sizes[-1] if levels else fan, "chain": chain, "output": out}


def deck(path: dict, buffered: bool, cond: dict, cw: float, rel: str) -> str:
    """One transient: the address bit rises and falls, every other input is static, the output follows."""
    v, tr = cond["vdd"], CFG["source"]["slew_s"]
    t1, hp = CFG["tran"]["edge_s"], CFG["tran"]["half_period_s"]
    L = [f"* S5y read path, address bit {path['bit']}, {'buffered' if buffered else 'ideal source'}",
         f'.include "{rel}/{CFG["models_dir"]}/hd_{cond["corner"]}.lib.spice"',
         f'.include "{rel}/{CFG["cells_dir"]}/{BUF}.spice"', f'.include "{rel}/{CFG["cells_dir"]}/{MUX}.spice"',
         f".temp {cond['temp_c']}", f"vdd vdd 0 {v}",
         f"vin a 0 pwl(0 0 {t1:.6g} 0 {t1 + tr:.6g} {v} {t1 + hp:.6g} {v} {t1 + hp + tr:.6g} 0)"]
    node, nd = "a", 0

    def cap(n):
        nonlocal nd
        if cw > 0:
            L.append(f"cw{nd} {n} 0 {cw:.6g}")
            nd += 1

    if buffered:
        levels = path["buffer_levels"][::-1]                 # source side first
        loads = [path["source_loads"]] + path["loads_per_buffer"][::-1]
        for j in range(len(levels)):
            for k in range(loads[j] - 1):                    # the other buffers on this net
                L.append(f"xd{j}_{k} {node} 0 0 vdd vdd nc_b{j}_{k} {BUF}")
            L.append(f"xb{j} {node} 0 0 vdd vdd n{j + 1} {BUF}")
            node = f"n{j + 1}"
            cap(node)
        for k in range(loads[len(levels)] - 1):              # the other select pins on the last net
            L.append(f"xs{k} 0 0 0 0 {node} 0 0 0 vdd vdd nc_s{k} {MUX}" if path["chain"][0]["select"] == "S0"
                     else f"xs{k} 0 0 0 0 0 {node} 0 0 vdd vdd nc_s{k} {MUX}")
    first = path["chain"][0]
    if first["select"] == "S0":                              # S1 = 0: the bit moves the choice from A0 to A1
        L.append(f"xm0 0 vdd 0 0 {node} 0 0 0 vdd vdd m0 {MUX}")
    else:                                                    # S0 = 0: from A0 to A2
        L.append(f"xm0 0 0 vdd 0 0 {node} 0 0 vdd vdd m0 {MUX}")
    cap("m0")
    prev = "m0"
    for j, c in enumerate(path["chain"][1:], start=1):
        k = int(c["data"][1])
        a = ["0"] * 4
        a[k] = prev
        s0, s1 = ("vdd" if k & 1 else "0"), ("vdd" if k >> 1 else "0")
        L.append(f"xm{j} {' '.join(a)} {s0} {s1} 0 0 vdd vdd m{j} {MUX}")
        prev = f"m{j}"
        cap(prev)
    L.append(f"xload {prev} 0 0 vdd vdd nc_out {BUF}")
    th = CFG["threshold"] * v
    L += [f".tran {CFG['tran']['step_s']:.6g} {t1 + 2 * hp:.6g}",
          f".measure tran t_rise trig v(a) val={th:.6g} rise=1 targ v({prev}) val={th:.6g} rise=1",
          f".measure tran t_fall trig v(a) val={th:.6g} fall=1 targ v({prev}) val={th:.6g} fall=1",
          f".measure tran v_low find v({prev}) at={0.5 * t1:.6g}",
          f".measure tran v_high find v({prev}) at={t1 + 0.98 * hp:.6g}",
          f".measure tran v_end find v({prev}) at={t1 + 1.98 * hp:.6g}", ".end"]
    return "\n".join(L) + "\n"


def simulate(run: Path, name: str, text: str) -> dict:
    d = run / "decks"
    d.mkdir(exist_ok=True)
    (d / ".spiceinit").write_text(SPICEINIT + "set num_threads=1\n")
    (d / f"{name}.cir").write_text(text)
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_WAIT_POLICY="PASSIVE")
    r = subprocess.run(["ngspice", "-b", f"{name}.cir"], cwd=d, capture_output=True, text=True, timeout=600, env=env)
    out = {}
    for key in ("t_rise", "t_fall", "v_low", "v_high", "v_end"):
        m = re.search(rf"^{key}\s*=\s*([-+0-9.eE]+)", r.stdout, re.M)
        out[key] = float(m.group(1)) if m else None
    out["ok"] = r.returncode == 0 and all(v is not None for v in out.values())
    if not out["ok"]:
        (d / f"{name}.log").write_text(r.stdout[-4000:] + "\n---\n" + r.stderr[-4000:])
    return out


def phase_read(run: Path) -> dict:
    """Read time of both netlists at every condition and wire capacitance: all eight address bits, both edges."""
    g = json.loads((ROOT / CFG["s5g_config"]).read_text())
    bits = P.CFG["table"]["entries_bits"]
    jobs, paths = [], {}
    for net in ("T_lo", "T_hi"):
        f = g["netlists"][net]["max_fanout"]
        paths[net] = [read_path(b, f) for b in range(bits)]
        for cname, cond in CFG["conditions"].items():
            for cw in CFG["wire_cap_f"]:
                for p in paths[net]:
                    name = f"{net}__{cname}__cw{cw * 1e15:g}f__ra{p['bit']}"
                    jobs.append((net, cname, cw, p["bit"], name, deck(p, f is not None, cond, cw, "../../..")))
    with ThreadPoolExecutor(max_workers=int(CFG["workers"])) as ex:
        res = list(ex.map(lambda j: simulate(run, j[4], j[5]), jobs))
    table, bad = {}, []
    for (net, cname, cw, bit, name, _), r in zip(jobs, res):
        v = CFG["conditions"][cname]["vdd"]
        swing = r["ok"] and r["v_low"] < 0.05 * v and r["v_high"] > 0.95 * v and r["v_end"] < 0.05 * v
        if not swing:
            bad.append(name)
        table.setdefault(net, {}).setdefault(cname, {}).setdefault(f"{cw * 1e15:g}", {})[f"ra{bit}"] = r
    summary = {}
    for net in table:
        for cname in table[net]:
            for cw, per in table[net][cname].items():
                worst = max((max(r["t_rise"] or 0.0, r["t_fall"] or 0.0), b) for b, r in per.items())
                summary.setdefault(net, {}).setdefault(cname, {})[cw] = {"t_read_s": worst[0], "bit": worst[1]}
    return {"paths": paths, "decks": len(jobs), "bad": bad, "per_bit": table, "t_read": summary}


# ---------------------------------------------------------------- the reads of one search against the search time
def records_of(form: str) -> dict:
    """The stored post-layout records as S5p collected them: the S5a metrics, then the delay records of the plan."""
    rec = dict(E.s5a_metrics())
    for f in CFG["record_files"][form]:
        rec.update(json.loads((ROOT / f).read_text()))
    return rec


def stats(v: list):
    v = sorted(v)
    if not v:
        return None
    n = len(v)
    med = v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2])
    return {"n": n, "min": v[0], "median": med, "max": v[-1]}


def phase_latency(read: dict) -> tuple:
    """Per form: every case of S5t with one shared table and a chosen pair. F reads before a search, with the read
    time of the netlist of the node; the two designs of a pair share the periphery when they sit at the same node."""
    conds, ends = list(CFG["conditions"]), CFG["ends"]
    caps = [f"{c * 1e15:g}" for c in CFG["wire_cap_f"]]
    tr = lambda net, c, cw: 0.0 if net == "none" else read["t_read"][net][c][cw]["t_read_s"]
    impl = {"dac_remap": ("T_lo", "T_hi"), "supply": ("none", "T_hi")}   # table; fixed map from folded to M0_hi
    with open(ROOT / CFG["e6_overhead"], encoding="utf-8") as fh:
        feats = {r["dataset"]: int(r["features"]) for r in csv.DictReader(fh) if r["dataset"]}
    gate = {"R0y": {}, "R3y": {}}
    out = {}
    for form, src in CFG["forms"].items():
        dt = json.loads((ROOT / src / "decision_s5t.json").read_text())
        plan = json.loads((ROOT / src / "config_used.json").read_text())
        gate["R0y"][form] = {"form_of_run": dt["form"], "smoke_of_run": bool(dt["smoke"]), "gate_pass": bool(dt["gate"]["pass"])}
        gate["R0y"][form]["pass"] = bool(dt["form"] == form and not dt["smoke"] and dt["gate"]["pass"])
        cases = [c for c in json.loads((ROOT / src / "decision.json").read_text())["part_b"]["final"]["cases"]
                 if c["bound"] == "shared" and c["status"] == "chosen"]
        sel = {(x["scenario"], x["group"]): x
               for x in json.loads((ROOT / plan["s5f_run"] / "selections.json").read_text())["selections"]}
        rec = records_of(form)
        r3 = {"cases": len(cases), "missing_records": [], "largest_rel_dev": 0.0, "differ": [], "sum_differs": []}
        rows = []
        for c in cases:
            key = [c["scenario"], c["group"], c["dataset"]]
            if c["U"] not in rec or c["M"] not in rec:
                r3["missing_records"].append(key)
                continue
            ts = lambda ks, cn, e: float(rec[ks]["metrics"][f"{cn}|{e}"]["t_search_s"])
            pts = [(cn, e) for cn in conds for e in ends]
            r0 = max(ts(c["M"], cn, e) / ts(c["U"], cn, e) for cn, e in pts)
            # R3y: the largest search-time ratio of the pair is the one stored with the selection record
            old = sel[(c["scenario"], c["group"])]["M"][f"{c['U_node']}>{c['M_node']}"]["delay"]["worst"]["t_search_s"]
            dev = abs(r0 / old - 1.0)
            r3["largest_rel_dev"] = max(r3["largest_rel_dev"], dev)
            if dev > 1e-12:
                r3["differ"].append(key)
            # and at every point the search time of a record is its settling time plus its sensing time
            for ks in (c["U"], c["M"]):
                for cn, e in pts:
                    m = rec[ks]["metrics"][f"{cn}|{e}"]
                    if abs((m["settle_max_s"] + m["t_s_s"]) / m["t_search_s"] - 1.0) > 1e-12:
                        r3["sum_differs"].append(key + [ks, f"{cn}|{e}"])
            f = feats[c["dataset"]]
            row = {"scenario": c["scenario"], "group": c["group"], "dataset": c["dataset"], "features": f,
                   "U": c["U"], "M": c["M"], "U_node": c["U_node"], "M_node": c["M_node"],
                   "search_ratio_no_reads": r0,
                   "t_search_M_s": {f"{cn}|{e}": ts(c["M"], cn, e) for cn, e in pts},
                   "t_search_U_s": {f"{cn}|{e}": ts(c["U"], cn, e) for cn, e in pts}, "wire": {}}
            for cw in caps:
                if c["U_node"] == c["M_node"]:               # same periphery for both designs
                    pairs = [(k, k) for k in impl[c["M_node"]]]
                else:                                        # every combination of the two peripheries
                    pairs = [(km, ku) for km in impl[c["M_node"]] for ku in impl[c["U_node"]]]
                ratios = {f"{km}|{ku}": max((ts(c["M"], cn, e) + f * tr(km, cn, cw)) / (ts(c["U"], cn, e) + f * tr(ku, cn, cw))
                                           for cn, e in pts) for km, ku in pairs}
                share = {k: {"min": min(f * tr(k, cn, cw) / ts(c["M"], cn, e) for cn, e in pts),
                             "max": max(f * tr(k, cn, cw) / ts(c["M"], cn, e) for cn, e in pts)} for k in impl[c["M_node"]]}
                row["wire"][cw] = {"latency_ratio": ratios, "latency_ratio_worst": max(ratios.values()),
                                   "latency_ratio_best": min(ratios.values()), "reads_over_search_M": share}
            rows.append(row)
        r3["pass"] = bool(not r3["missing_records"] and not r3["differ"] and not r3["sum_differs"]
                          and len(rows) == len(cases) and rows)
        gate["R3y"][form] = r3
        summary = {}
        for ds, f in feats.items():
            rs = [r for r in rows if r["dataset"] == ds]
            s = {"features": f, "cases": len(rs), "pair_types": {},
                 "reads_per_search_s": {net: {cn: {cw: f * tr(net, cn, cw) for cw in caps} for cn in conds} for net in ("T_lo", "T_hi")},
                 "search_ratio_no_reads": stats([r["search_ratio_no_reads"] for r in rs]), "wire": {}}
            for r in rs:
                k = f"{r['U_node']}>{r['M_node']}"
                s["pair_types"][k] = s["pair_types"].get(k, 0) + 1
            for cw in caps:
                tab = [r for r in rs if r["M_node"] == "dac_remap"]
                s["wire"][cw] = {
                    "latency_ratio_worst": stats([r["wire"][cw]["latency_ratio_worst"] for r in rs]),
                    "latency_ratio_best": stats([r["wire"][cw]["latency_ratio_best"] for r in rs]),
                    "cases_worst_at_most_1": sum(r["wire"][cw]["latency_ratio_worst"] <= 1.0 for r in rs),
                    "table_cases": len(tab),
                    "reads_over_search_M_T_lo_min": stats([r["wire"][cw]["reads_over_search_M"]["T_lo"]["min"] for r in tab]),
                    "reads_over_search_M_T_hi_max": stats([r["wire"][cw]["reads_over_search_M"]["T_hi"]["max"] for r in tab])}
            summary[ds] = s
        out[form] = {"s5t_run": src, "cases": len(rows), "summary": summary, "rows": rows}
    gate["R0y"]["pass"] = all(v["pass"] for v in gate["R0y"].values())
    gate["R3y"]["pass"] = all(v["pass"] for v in gate["R3y"].values() if isinstance(v, dict))
    return gate, out



def manifest_check(folder: str) -> dict:
    """R2y: every file of a third-party folder has the hash of its manifest."""
    d = ROOT / folder
    man = json.loads((d / "MANIFEST.json").read_text())["files"]
    bad = sorted(n for n, h in man.items() if not (d / n).exists() or sha256_file(d / n) != h)
    extra = sorted(q.name for q in d.iterdir() if q.is_file() and q.name not in man and q.name != "MANIFEST.json")
    return {"files": len(man), "differ": bad, "not_in_manifest": extra, "pass": not bad and not extra}


def input_files() -> list:
    v = [CFG["e6_overhead"], f"{CFG['s5g_run']}/periphery.json", f"{CFG['s5a_run']}/extraction.json",
         f"{CFG['s5a_run']}/results.jsonl"]
    for form, src in CFG["forms"].items():
        plan = json.loads((ROOT / src / "config_used.json").read_text())
        v += [f"{src}/decision.json", f"{src}/decision_s5t.json", f"{src}/config_used.json",
              f"{plan['s5f_run']}/selections.json"] + list(CFG["record_files"][form])
    for folder in (CFG["cells_dir"], CFG["models_dir"]):
        v += [f"{folder}/{q.name}" for q in sorted((ROOT / folder).iterdir()) if q.is_file()]
    v += [f"third_party/sky130_fd_pr_subset_pvt/{q.name}" for q in sorted((ROOT / "third_party/sky130_fd_pr_subset_pvt").iterdir())
          if q.is_file()]
    return sorted(set(v))


def main() -> int:
    argparse.ArgumentParser(description="S5y: one run, no options").parse_args()
    run = make_run_dir(ROOT / "results", "S5y", False)
    start_jst = now_jst().isoformat(timespec="seconds")
    write_json(run / "config_used.json", CFG, indent=1)
    files = input_files()
    start = {f: sha256_file(ROOT / f) for f in files}
    ver = subprocess.run(["ngspice", "--version"], capture_output=True, text=True).stdout.strip().splitlines()
    read = phase_read(run)
    gate, forms = phase_latency(read)

    # R0y: the table of this step is the table of the S5g run
    per = json.loads((ROOT / CFG["s5g_run"] / "periphery.json").read_text())
    g = json.loads((ROOT / CFG["s5g_config"]).read_text())
    t = P.Table(P.CFG["table"]["entries_bits"], P.CFG["table"]["word_bits"], "dlxtp_1", False)
    n_mux = sum(1 for cell, _, _ in t.inst if cell == "mux4_1")
    s5g = {"gate_pass": bool(per["gate"]["pass"]) if isinstance(per["gate"], dict) else bool(per["gate"]),
           "mux4_cells": [n_mux, per["tables"]["T_lo"]["cells"]["mux4_1"], per["tables"]["T_hi"]["cells"]["mux4_1"]],
           "select_pins_ra0_ra1": [read["paths"]["T_lo"][0]["select_pins"], read["paths"]["T_lo"][1]["select_pins"],
                                   per["tables"]["T_lo"]["largest_fanouts"]["ra0"], per["tables"]["T_lo"]["largest_fanouts"]["ra1"]],
           "max_fanout": {k: [g["netlists"][k]["max_fanout"], per["tables"][k]["spec"]["max_fanout"]] for k in ("T_lo", "T_hi")},
           "m0_hi_max_fanout": [g["netlists"]["M0_hi"]["max_fanout"], g["netlists"]["T_hi"]["max_fanout"]]}
    s5g["pass"] = bool(s5g["gate_pass"] and len(set(s5g["mux4_cells"])) == 1 and len(set(s5g["select_pins_ra0_ra1"])) == 1
                       and all(a == b for a, b in s5g["max_fanout"].values())
                       and s5g["m0_hi_max_fanout"][0] == s5g["m0_hi_max_fanout"][1])
    gate["R0y"]["s5g"] = s5g
    gate["R0y"]["pass"] = bool(gate["R0y"]["pass"] and s5g["pass"])

    # R1y: every transient ran with a full swing, and the read time grows with the wire capacitance
    caps = [f"{c * 1e15:g}" for c in CFG["wire_cap_f"]]
    order = [f"{net} {cn}" for net in read["t_read"] for cn in read["t_read"][net]
             if [read["t_read"][net][cn][c]["t_read_s"] for c in caps] != sorted(read["t_read"][net][cn][c]["t_read_s"] for c in caps)]
    pos = all(r["t_rise"] and r["t_fall"] and r["t_rise"] > 0 and r["t_fall"] > 0
              for net in read["per_bit"].values() for cn in net.values() for cw in cn.values() for r in cw.values()) if not read["bad"] else False
    gate["R1y"] = {"decks": read["decks"], "bad": read["bad"], "delays_positive": pos, "not_growing_with_wire_cap": order,
                   "pass": bool(not read["bad"] and pos and not order and read["decks"] == 2 * 8 * len(CFG["conditions"]) * len(caps))}
    gate["R2y"] = {"cells": manifest_check(CFG["cells_dir"]), "models": manifest_check(CFG["models_dir"])}
    gate["R2y"]["pass"] = bool(gate["R2y"]["cells"]["pass"] and gate["R2y"]["models"]["pass"])
    end = {f: sha256_file(ROOT / f) for f in files}
    gate["R5y"] = {"files": len(files), "changed": sorted(f for f in files if start[f] != end[f])}
    gate["R5y"]["pass"] = not gate["R5y"]["changed"]
    gate["pass"] = all(gate[k]["pass"] for k in ("R0y", "R1y", "R2y", "R3y", "R5y"))
    write_json(run / "decision_s5y.json", {
        "experiment": "S5y", "ngspice": ver[:2], "gate": gate, "read": read, "forms": forms, "inputs": start,
        "sha256": {f: sha256_file(ROOT / f) for f in FILES if (ROOT / f).exists()},
        "start_jst": start_jst, "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(run.relative_to(ROOT))
    for net, a in read["t_read"].items():
        for cname, b in a.items():
            print(f"  {net} {cname}: " + "; ".join(f"{cw} fF: {v['t_read_s'] * 1e9:.3f} ns ({v['bit']})" for cw, v in b.items()))
    for form, o in forms.items():
        for ds, sm in o["summary"].items():
            w = sm["wire"][caps[0]]
            hi = w["reads_over_search_M_T_hi_max"]
            print(f"  {form} {ds} (F {sm['features']}, {sm['cases']} cases): reads/search with T_hi, no wire: "
                  + ("-" if hi is None else f"median {hi['median']:.3f} max {hi['max']:.3f}")
                  + f"; latency ratio worst max {w['latency_ratio_worst']['max']:.3f}; at most 1 in {w['cases_worst_at_most_1']}")
    print("gate:", {k: gate[k]["pass"] for k in ("R0y", "R1y", "R2y", "R3y", "R5y")}, "pass", gate["pass"])
    return 0 if gate["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
