"""S5g: bounds of the node-specific periphery (protocol: experiments/S5g_protocol.md).

Builds the structural netlists of the rewritable table (two variants) and of a fixed-map ROM as explicit cell
instances, simulates the table netlists at gate level, and sums the LEF areas of the same instances.

    python experiments/S5g_periphery.py [--smoke]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pcm_acam.io_utils import make_run_dir, now_jst, write_json  # noqa: E402

CFG = json.loads((ROOT / "experiments" / "S5g_config.json").read_text())


def lef_size(path: Path):
    m = re.search(r"SIZE\s+([\d.]+)\s+BY\s+([\d.]+)", path.read_text())
    return float(m.group(1)), float(m.group(2))


def buffers(n: int, f) -> int:
    """buf_1 cells of a tree with branching f for a net of n loads (0 if n <= f or no rule)."""
    if f is None or n <= f:
        return 0
    b = math.ceil(n / f)
    return b + buffers(b, f)


class Table:
    """2^A entries x W bits. Instances: (cell, name, pins). Nets are plain strings."""

    def __init__(self, a_bits: int, w_bits: int, storage: str, clock_gate: bool):
        self.A, self.W, self.storage, self.cg = a_bits, w_bits, storage, clock_gate
        self.n = 2 ** a_bits
        self.inst = []
        half = a_bits // 2
        self.lo_bits, self.hi_bits = list(range(half)), list(range(half, a_bits))
        for i in range(a_bits):
            self.inst.append(("inv_1", f"ainv{i}", {"A": f"a{i}", "Y": f"an{i}"}))
        for part, bits in (("lo", self.lo_bits), ("hi", self.hi_bits)):
            for k in range(2 ** len(bits)):
                pins = {p: (f"a{b}" if (k >> j) & 1 else f"an{b}") for j, (p, b) in enumerate(zip("ABCD", bits))}
                pins["X"] = f"pre_{part}{k}"
                self.inst.append(("and4_1", f"pre_{part}{k}", pins))
        for w in range(self.n):
            lo, hi = w & (2 ** half - 1), w >> half
            self.inst.append(("and3_1", f"we{w}", {"A": f"pre_lo{lo}", "B": f"pre_hi{hi}", "C": "we", "X": f"wen{w}"}))
            if clock_gate:
                self.inst.append(("dlclkp_1", f"cg{w}", {"GATE": f"wen{w}", "CLK": "clk", "GCLK": f"ck{w}"}))
            for b in range(w_bits):
                ck = f"ck{w}" if clock_gate else f"wen{w}"
                pin = "CLK" if storage == "dfxtp_1" else "GATE"
                self.inst.append((storage, f"s{w}_{b}", {"D": f"d{b}", pin: ck, "Q": f"q{w}_{b}"}))
        for b in range(w_bits):
            cur = [f"q{w}_{b}" for w in range(self.n)]
            lvl = 0
            while len(cur) > 1:
                nxt = []
                for k in range(0, len(cur), 4):
                    out = f"m{b}_{lvl}_{k // 4}" if len(cur) > 4 else f"r{b}"
                    self.inst.append(("mux4_1", f"mx{b}_{lvl}_{k // 4}",
                                      {"A0": cur[k], "A1": cur[k + 1], "A2": cur[k + 2], "A3": cur[k + 3],
                                       "S0": f"ra{2 * lvl}", "S1": f"ra{2 * lvl + 1}", "X": out}))
                    nxt.append(out)
                cur, lvl = nxt, lvl + 1

    def fanouts(self) -> Counter:
        outs = {"Y", "X", "Q", "GCLK"}
        c = Counter()
        for _, _, pins in self.inst:
            for p, net in pins.items():
                if p not in outs:
                    c[net] += 1
        return c

    def counts(self, max_fanout) -> Counter:
        c = Counter(cell for cell, _, _ in self.inst)
        nb = sum(buffers(n, max_fanout) for n in self.fanouts().values())
        if nb:
            c["buf_1"] += nb
        return c

    # ---- gate-level simulation (zero delay, phases as in the protocol)
    def _comb(self, v: dict) -> None:
        for cell, _, p in self.inst:
            if cell == "inv_1":
                v[p["Y"]] = 1 - v[p["A"]]
            elif cell == "and4_1":
                v[p["X"]] = v[p["A"]] & v[p["B"]] & v[p["C"]] & v[p["D"]]
            elif cell == "and3_1":
                v[p["X"]] = v[p["A"]] & v[p["B"]] & v[p["C"]]

    def _read(self, v: dict, addr: int) -> int:
        for i in range(self.A):
            v[f"ra{i}"] = (addr >> i) & 1
        for cell, _, p in self.inst:
            if cell == "mux4_1":
                v[p["X"]] = v[p[f"A{2 * v[p['S1']] + v[p['S0']]}"]]
        return sum(v[f"r{b}"] << b for b in range(self.W))

    def new_state(self) -> dict:
        v = Counter()
        for cell, name, p in self.inst:
            if cell == self.storage:
                v[p["Q"]] = 0
            if cell == "dlclkp_1":
                v["_lat_" + name] = 0
        return v

    def write(self, v: dict, addr: int, data: int, we: int) -> None:
        for i in range(self.A):
            v[f"a{i}"] = (addr >> i) & 1
        for b in range(self.W):
            v[f"d{b}"] = (data >> b) & 1
        if self.cg:
            v["we"], v["clk"] = we, 0
            self._comb(v)
            for cell, name, p in self.inst:          # clock low: the gate latch is transparent
                if cell == "dlclkp_1":
                    v["_lat_" + name] = v[p["GATE"]]
                    v[p["GCLK"]] = 0
            v["clk"] = 1                             # rising edge
            for cell, name, p in self.inst:
                if cell == "dlclkp_1":
                    v[p["GCLK"]] = v["_lat_" + name]
            for cell, _, p in self.inst:
                if cell == "dfxtp_1" and v[p["CLK"]] == 1:
                    v[p["Q"]] = v[p["D"]]
            v["clk"] = 0
            for cell, _, p in self.inst:
                if cell == "dlclkp_1":
                    v[p["GCLK"]] = 0
        else:
            v["we"] = 0
            self._comb(v)
            v["we"] = we                             # write strobe high: the selected latches are transparent
            self._comb(v)
            for cell, _, p in self.inst:
                if cell == "dlxtp_1" and v[p["GATE"]] == 1:
                    v[p["Q"]] = v[p["D"]]
            v["we"] = 0
            self._comb(v)


def simulate(t: Table, seed: int, rewrites: int) -> dict:
    rnd = random.Random(seed)
    v = t.new_state()
    full = 2 ** t.W - 1
    ref = [rnd.randrange(2 ** t.W) for _ in range(t.n)]
    for a in rnd.sample(range(t.n), t.n):
        t.write(v, a, ref[a], 1)
    bad1 = sum(t._read(v, a) != ref[a] for a in range(t.n))
    ref = [x ^ full for x in ref]                    # every bit of every word toggles
    for a in rnd.sample(range(t.n), t.n):
        t.write(v, a, ref[a], 1)
    bad2 = sum(t._read(v, a) != ref[a] for a in range(t.n))
    bad_addr = 0
    for k in range(t.A):                             # every bit of word w = bit k of w, then its complement:
        for inv in (0, 1):                           # any two words differ in every bit in some pass
            ref = [full if ((a >> k) & 1) ^ inv else 0 for a in range(t.n)]
            for a in rnd.sample(range(t.n), t.n):
                t.write(v, a, ref[a], 1)
            bad_addr += sum(t._read(v, a) != ref[a] for a in range(t.n))
    for a in rnd.sample(range(t.n), min(rewrites, t.n)):
        ref[a] = rnd.randrange(2 ** t.W)
        t.write(v, a, ref[a], 1)
    bad3 = sum(t._read(v, a) != ref[a] for a in range(t.n))
    for a in range(t.n):                             # enable low at every address, complement data
        t.write(v, a, ref[a] ^ full, 0)
    bad4 = sum(t._read(v, a) != ref[a] for a in range(t.n))
    return {"after_first_write": bad1, "after_complement_write": bad2, "address_bit_passes": bad_addr,
            "after_rewrite": bad3, "after_disabled_write": bad4,
            "pass": bad1 == 0 and bad2 == 0 and bad_addr == 0 and bad3 == 0 and bad4 == 0}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    run = make_run_dir(ROOT / "results", "S5g", args.smoke)
    lef_dir = ROOT / CFG["lef_dir"]
    man = json.loads((lef_dir / "MANIFEST.json").read_text())["files"]
    size, r2 = {}, True
    for f in sorted(lef_dir.glob("*.lef")):
        if hashlib.sha256(f.read_bytes()).hexdigest() != man[f.name]:
            r2 = False
        w, h = lef_size(f)
        r2 &= abs(h - 2.72) < 1e-9
        size[f.name.split("__")[1][:-4]] = w * h
    dman = json.loads((ROOT / CFG["dac_lef"]).parent.joinpath("MANIFEST.json").read_text())["files"]
    dac = ROOT / CFG["dac_lef"]
    r2 &= hashlib.sha256(dac.read_bytes()).hexdigest() == dman[dac.name]
    dw, dh = lef_size(dac)
    a_bits, w_bits = (CFG["table"]["entries_bits"], 2 if args.smoke else CFG["table"]["word_bits"])

    out = {"what": CFG["title"], "smoke": args.smoke, "cell_area_um2": size, "tables": {}}
    sims = {}
    for name in ("T_lo", "T_hi"):
        n = CFG["netlists"][name]
        t = Table(a_bits, w_bits, n["storage"], n["clock_gate"])
        sims[name] = simulate(t, CFG["simulation"]["seed"], CFG["simulation"]["rewrites"])
        c = t.counts(n["max_fanout"])
        cells = sum(size[k] * v for k, v in c.items())
        fo = t.fanouts()
        out["tables"][name] = {"spec": n, "cells": dict(sorted(c.items())), "cell_area_um2": cells,
                               "area_um2": cells / n["density"], "largest_fanouts": dict(fo.most_common(6)),
                               "storage_only_um2": size[n["storage"]] * c[n["storage"]]}
    n = CFG["netlists"]["M0_hi"]
    t = Table(a_bits, w_bits, "dfxtp_1", False)
    mux = [i for i in t.inst if i[0] == "mux4_1"]
    fo = Counter()
    for _, _, p in mux:
        fo[p["S0"]] += 1
        fo[p["S1"]] += 1
    c = Counter({"mux4_1": len(mux)})
    nb = sum(buffers(x, n["max_fanout"]) for x in fo.values())
    if nb:
        c["buf_1"] = nb
    cells = sum(size[k] * v for k, v in c.items())
    out["m0"] = {"lower_um2": CFG["m0_lower_um2"], "upper": {"spec": n, "cells": dict(c), "cell_area_um2": cells,
                                                              "area_um2": cells / n["density"]}}
    k = CFG["dac"]["supplies_per_array"] * 2 ** (CFG["dac"]["needed_bits"] - CFG["dac"]["anchor_bits"])
    out["dac"] = {"anchor_size_um": [dw, dh], "anchor_um2": dw * dh, "lower_um2": CFG["dac"]["lower_um2"],
                  "upper_um2": k * dw * dh, "rule": CFG["dac"]["upper_rule"]}
    out["bounds_um2"] = {"T": [out["tables"]["T_lo"]["area_um2"], out["tables"]["T_hi"]["area_um2"]],
                         "M0": [out["m0"]["lower_um2"], out["m0"]["upper"]["area_um2"]],
                         "S_dac": [out["dac"]["lower_um2"], out["dac"]["upper_um2"]]}
    r3 = None
    if not args.smoke:
        ff = out["tables"]["T_hi"]["storage_only_um2"]
        with open(ROOT / CFG["e6_overhead"]) as fh:
            rows = list(csv.DictReader(fh))
        lut = sorted({float(r["lut_area_um2_ff"]) for r in rows if r["lut_area_um2_ff"]})
        sup = {int(r["adjustable_supplies_per_cell_set"]) for r in rows if r["adjustable_supplies_per_cell_set"]}
        r3 = {"ff_table_um2": ff, "s5f_table_um2": 2 ** 8 * 8 * 20.0192, "e6_tables_um2": lut,
              "pass": abs(ff - 2 ** 8 * 8 * 20.0192) < 1e-6 and bool(lut) and abs(ff * 10 / 8 - max(lut)) < 1e-6
              and sup == {CFG["dac"]["supplies_per_array"]}, "e6_supplies_per_cell_set": sorted(sup)}
    out["checks"] = {"R1g": sims, "R2g": {"pass": bool(r2)}, "R3g": r3}
    out["gate"] = all(s["pass"] for s in sims.values()) and bool(r2) and (args.smoke or r3["pass"])
    out["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(run / "periphery.json", out, indent=1)
    print(run.relative_to(ROOT))
    print(json.dumps({"bounds_um2": out["bounds_um2"], "checks": out["checks"], "gate": out["gate"],
                      "cells": {k_: v["cells"] for k_, v in out["tables"].items()}, "m0": out["m0"]["upper"]["cells"]},
                     indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
