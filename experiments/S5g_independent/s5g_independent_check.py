#!/usr/bin/env python3
"""S5g, check R4g: independent recomputation of the periphery intervals.

Written from experiments/S5g_protocol.md and experiments/S5g_config.json
only. The experiment script (S5g_periphery.py) is neither read nor imported.

What is recomputed here:
  * cell outlines from the LEF files (SIZE w BY h, area = w * h);
  * cell counts of T_lo, T_hi and M0_hi, twice: from closed-form load
    counts of every net class, and from netlists that we build ourselves
    and pass through our own buffer insertion;
  * cell-area sums, areas with the densities, the DAC anchor and S_hi,
    and the three intervals;
  * R2g (SHA-256 against the manifests, cell height) and R3g (flip-flop
    table against S5f and E6);
  * the write/read function of both table netlists with our own
    event-driven gate-level simulator, plus a mutation self-test that
    shows the stimulus catches swapped multiplexer inputs and broken
    write enables.

Every recomputed number is compared with <run>/periphery.json
(relative tolerance 1e-9, counts exact). The outcome is printed and
written to <run>/independent_check.json.

Usage:
    python3 experiments/S5g_independent/s5g_independent_check.py \
        --run results/S5g_<stamp>
"""

import argparse
import csv
import hashlib
import json
import math
import os
import random
import re
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))

# Inputs named by the protocol.
LEF_DIR = os.path.join(REPO, "third_party", "sky130_fd_sc_hd_lef_s5g")
DAC_DIR = os.path.join(REPO, "third_party", "sky130_ef_ip_rdac3v_8bit_lef")
DAC_LEF = os.path.join(DAC_DIR, "sky130_ef_ip__rdac3v_8bit.lef")
E6_CSV = os.path.join(REPO, "results", "E6_20261024_1032", "overhead.csv")

# Numbers taken from the protocol text.
ADDR_BITS = 8            # 256 entries
WORD_BITS = 8
FANOUT = 4               # F of the buffer rule
DENSITY_LO = 1.0
DENSITY_HI = 0.5
CELL_HEIGHT = 2.72
S5F_TABLE_UM2 = 40999.3216
DAC_ANCHOR_BITS = 8
DAC_NEEDED_BITS = 10
DAC_SUPPLIES = 2
DAC_SIZE_PROTOCOL = (84.615, 156.255)

REL_TOL = 1e-9
PREFIX = "sky130_fd_sc_hd__"

# Own seed of the stimulus; it does not have to equal the seed of the run.
SIM_SEED = 4202612
REWRITES = 64
MUTATIONS_PER_NETLIST = 14


# --------------------------------------------------------------------------
# LEF files and manifests
# --------------------------------------------------------------------------

def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 16), b""):
            h.update(block)
    return h.hexdigest()


def read_lef_size(path):
    """Return (macro name, width, height) of a LEF file with one macro."""
    macro = None
    size = None
    with open(path, "r") as f:
        for line in f:
            m = re.match(r"\s*MACRO\s+(\S+)", line)
            if m:
                if macro is not None:
                    raise ValueError("more than one MACRO in " + path)
                macro = m.group(1)
            m = re.match(r"\s*SIZE\s+([0-9.eE+-]+)\s+BY\s+([0-9.eE+-]+)\s*;",
                         line)
            if m:
                if size is not None:
                    raise ValueError("more than one SIZE in " + path)
                size = (float(m.group(1)), float(m.group(2)))
    if macro is None or size is None:
        raise ValueError("no MACRO or SIZE in " + path)
    return macro, size[0], size[1]


def check_manifest(directory):
    """Compare every file of a directory with the SHA-256 of its manifest.

    Returns (rows, lef_ok, other_ok). The protocol asks for the LEF files;
    the other files of the manifest (licence, readme) are reported apart.
    """
    with open(os.path.join(directory, "MANIFEST.json"), "r") as f:
        manifest = json.load(f)
    listed = manifest["files"]
    rows = []
    lef_ok = True
    other_ok = True
    on_disk = sorted(n for n in os.listdir(directory) if n != "MANIFEST.json")
    for name in sorted(set(on_disk) | set(listed)):
        path = os.path.join(directory, name)
        want = listed.get(name)
        have = sha256_of(path) if os.path.isfile(path) else None
        ok = (want is not None) and (have == want)
        rows.append({"file": name, "ok": ok, "sha256": have})
        if name.endswith(".lef"):
            lef_ok = lef_ok and ok
        else:
            other_ok = other_ok and ok
    return rows, lef_ok, other_ok


# --------------------------------------------------------------------------
# Buffer rule and closed-form load counts
# --------------------------------------------------------------------------

def buffers_for(loads, fanout=FANOUT):
    """Buffers on one net: n > F gives ceil(n / F) buffers, and the net
    that drives these buffers is treated the same way."""
    total = 0
    n = loads
    while n > fanout:
        n = -(-n // fanout)
        total += n
    return total


def table_net_classes(variant, inverter_is_load=True):
    """Loads of every net class of a table, from the structure alone.

    Returns a list of (class name, number of nets, loads per net).
    The loads are input pins of the listed cells, buffers excluded.
    """
    words = 1 << ADDR_BITS                 # 256
    half = ADDR_BITS // 2                  # 4 address bits per predecoder
    pre_out = 1 << half                    # 16 outputs per predecoder
    # A predecoder output is the and4 of one polarity of each of its four
    # address bits. A given bit enters half of the 16 cells true and half
    # complemented.
    true_loads = pre_out // 2 + (1 if inverter_is_load else 0)
    comp_loads = pre_out // 2
    # Word w uses low output w mod 16 and high output w div 16, so each
    # predecode output is used by 16 words.
    pre_loads = words // pre_out
    classes = [
        ("write address a[k]", ADDR_BITS, true_loads),
        ("write address complement", ADDR_BITS, comp_loads),
        ("predecode output", 2 * pre_out, pre_loads),
        ("write enable", 1, words),
    ]
    if variant == "T_lo":
        # The and3 output gates the 8 latches of its word.
        classes.append(("word enable", words, WORD_BITS))
        classes.append(("data input d[b]", WORD_BITS, words))
    else:
        # The and3 output is the gate of one clock gate; the gated clock
        # clocks the 8 flip-flops of the word.
        classes.append(("word enable", words, 1))
        classes.append(("clock", 1, words))
        classes.append(("gated clock", words, WORD_BITS))
        classes.append(("data input d[b]", WORD_BITS, words))
    classes.extend(mux_select_classes())
    classes.append(("storage output", words * WORD_BITS, 1))
    return classes


def mux_select_classes():
    """Select nets of the read multiplexer: per output bit 64 + 16 + 4 + 1
    mux4 cells; level j is selected by ra[2j] and ra[2j+1]."""
    out = []
    cells = 1 << ADDR_BITS
    for level in range(ADDR_BITS // 2):
        cells //= 4
        out.append(("read select ra[%d],ra[%d]" % (2 * level, 2 * level + 1),
                    2, cells * WORD_BITS))
    return out


def buffers_by_class(classes):
    return {name: count * buffers_for(loads) for name, count, loads in classes}


def mux_cells_per_bit():
    total = 0
    cells = 1 << ADDR_BITS
    while cells > 1:
        cells //= 4
        total += cells
    return total


def closed_form_cells(variant):
    """Cell counts per cell type from the structure of the protocol."""
    words = 1 << ADDR_BITS
    cells = {
        "inv_1": ADDR_BITS,
        "and4_1": 2 * (1 << (ADDR_BITS // 2)),
        "and3_1": words,
        "mux4_1": WORD_BITS * mux_cells_per_bit(),
    }
    if variant == "T_lo":
        cells["dlxtp_1"] = words * WORD_BITS
    elif variant == "T_hi":
        cells["dfxtp_1"] = words * WORD_BITS
        cells["dlclkp_1"] = words
        cells["buf_1"] = sum(buffers_by_class(
            table_net_classes("T_hi")).values())
    return cells


def closed_form_m0_cells():
    return {
        "mux4_1": WORD_BITS * mux_cells_per_bit(),
        "buf_1": sum(buffers_by_class(mux_select_classes()).values()),
    }


# --------------------------------------------------------------------------
# Netlists (own data structure)
# --------------------------------------------------------------------------

# Pin order of the inputs of every cell type used here.
#   inv, buf : A
#   and3     : A B C            and4 : A B C D
#   mux4     : A0 A1 A2 A3 S0 S1   (X = A[S1 S0])
#   dlxtp    : D GATE           (transparent while GATE is high)
#   dfxtp    : D CLK            (captures D at the rising edge of CLK)
#   dlclkp   : GATE CLK         (GCLK = CLK and the GATE value latched
#                                while CLK is low)

class Netlist:
    def __init__(self):
        self.net_name = []
        self.net_class = []
        self.cell_type = []
        self.cell_in = []
        self.cell_out = []
        self.by_name = {}

    def net(self, name, cls):
        idx = len(self.net_name)
        self.net_name.append(name)
        self.net_class.append(cls)
        self.by_name[name] = idx
        return idx

    def cell(self, ctype, inputs, out_name, out_class):
        out = self.net(out_name, out_class)
        self.cell_type.append(ctype)
        self.cell_in.append(list(inputs))
        self.cell_out.append(out)
        return out

    def counts(self):
        c = {}
        for t in self.cell_type:
            c[t] = c.get(t, 0) + 1
        return c

    def loads(self):
        """Load pins (cell, pin) of every net, buffers excluded."""
        pins = [[] for _ in self.net_name]
        for ci, ins in enumerate(self.cell_in):
            if self.cell_type[ci] == "buf_1":
                continue
            for pi, n in enumerate(ins):
                pins[n].append((ci, pi))
        return pins


def add_read_mux(nl, sources, ra):
    """Per output bit a 256-to-1 multiplexer of mux4 cells in four levels.
    sources[w][b] is the net of bit b of word w. Returns the output nets."""
    outs = []
    for b in range(WORD_BITS):
        level_nets = [sources[w][b] for w in range(1 << ADDR_BITS)]
        level = 0
        while len(level_nets) > 1:
            nxt = []
            for j in range(len(level_nets) // 4):
                ins = level_nets[4 * j:4 * j + 4]
                ins = ins + [ra[2 * level], ra[2 * level + 1]]
                last = len(level_nets) == 4
                name = ("r%d" % b) if last else ("m%d_%d_%d" % (b, level, j))
                nxt.append(nl.cell("mux4_1", ins, name,
                                   "read data" if last else "mux internal"))
            level_nets = nxt
            level += 1
        outs.append(level_nets[0])
    return outs


def build_table(variant):
    """Structural netlist of the rewritable table, without buffers."""
    nl = Netlist()
    a = [nl.net("a%d" % k, "write address a[k]") for k in range(ADDR_BITS)]
    d = [nl.net("d%d" % b, "data input d[b]") for b in range(WORD_BITS)]
    we = nl.net("we", "write enable")
    ra = [nl.net("ra%d" % k, "read select ra[%d],ra[%d]"
                 % (2 * (k // 2), 2 * (k // 2) + 1))
          for k in range(ADDR_BITS)]
    clk = nl.net("clk", "clock") if variant == "T_hi" else None

    a_n = [nl.cell("inv_1", [a[k]], "a_n%d" % k, "write address complement")
           for k in range(ADDR_BITS)]

    half = ADDR_BITS // 2
    pre = []
    for part in range(2):
        outs = []
        for v in range(1 << half):
            ins = []
            for j in range(half):
                k = part * half + j
                ins.append(a[k] if (v >> j) & 1 else a_n[k])
            outs.append(nl.cell("and4_1", ins, "pre%d_%d" % (part, v),
                                "predecode output"))
        pre.append(outs)

    q = []
    for w in range(1 << ADDR_BITS):
        lo = pre[0][w & ((1 << half) - 1)]
        hi = pre[1][w >> half]
        wen = nl.cell("and3_1", [lo, hi, we], "wen%d" % w, "word enable")
        if variant == "T_lo":
            q.append([nl.cell("dlxtp_1", [d[b], wen], "q%d_%d" % (w, b),
                              "storage output") for b in range(WORD_BITS)])
        else:
            g = nl.cell("dlclkp_1", [wen, clk], "gclk%d" % w, "gated clock")
            q.append([nl.cell("dfxtp_1", [d[b], g], "q%d_%d" % (w, b),
                              "storage output") for b in range(WORD_BITS)])
    r = add_read_mux(nl, q, ra)
    ports = {"a": a, "d": d, "we": we, "ra": ra, "clk": clk, "r": r}
    return nl, ports


def build_rom(contents):
    """Fixed map: the read multiplexer of the table with constant inputs.
    The two constant nets stand for ties; no cell is counted for them."""
    nl = Netlist()
    const = [nl.net("const0", "constant"), nl.net("const1", "constant")]
    ra = [nl.net("ra%d" % k, "read select ra[%d],ra[%d]"
                 % (2 * (k // 2), 2 * (k // 2) + 1))
          for k in range(ADDR_BITS)]
    src = [[const[(contents[w] >> b) & 1] for b in range(WORD_BITS)]
           for w in range(1 << ADDR_BITS)]
    r = add_read_mux(nl, src, ra)
    return nl, {"ra": ra, "r": r, "const": const}


def insert_buffers(nl, only_classes=None, fanout=FANOUT):
    """Apply the buffer rule to every net of the netlist.

    A net with n > F load pins gets ceil(n / F) buffers that take over
    the loads in groups of at most F; the net then drives the buffers
    and is treated again. Returns the buffers per net class and the
    largest number of load pins seen per net class before buffering.
    """
    pins = nl.loads()
    per_class = {}
    max_loads = {}
    for net in range(len(pins)):
        cls = nl.net_class[net]
        n = len(pins[net])
        if n > max_loads.get(cls, 0):
            max_loads[cls] = n
        if only_classes is not None and cls not in only_classes:
            continue
        sinks = pins[net]
        stage = 0
        while len(sinks) > fanout:
            groups = -(-len(sinks) // fanout)
            new_sinks = []
            for g in range(groups):
                ci = len(nl.cell_type)
                out = nl.cell("buf_1", [net], "%s_b%d_%d"
                              % (nl.net_name[net], stage, g), cls)
                for (c, p) in sinks[g * fanout:(g + 1) * fanout]:
                    nl.cell_in[c][p] = out
                new_sinks.append((ci, 0))
            per_class[cls] = per_class.get(cls, 0) + groups
            sinks = new_sinks
            stage += 1
    return per_class, max_loads


# --------------------------------------------------------------------------
# Event-driven, levelised, zero-delay simulator
# --------------------------------------------------------------------------

class Simulator:
    def __init__(self, nl):
        self.nl = nl
        ncell = len(nl.cell_type)
        nnet = len(nl.net_name)
        self.val = [0] * nnet
        self.state = [0] * ncell     # latch content or previous clock
        self.fan = [[] for _ in range(nnet)]
        driver = [-1] * nnet
        for ci in range(ncell):
            driver[nl.cell_out[ci]] = ci
            for n in set(nl.cell_in[ci]):
                self.fan[n].append(ci)
        # Levels: every cell, storage included, lies after the drivers of
        # its inputs. The netlists have no loops.
        level = [0] * ncell
        waiting = [0] * ncell
        for ci in range(ncell):
            waiting[ci] = sum(1 for n in set(nl.cell_in[ci])
                              if driver[n] >= 0)
        ready = [ci for ci in range(ncell) if waiting[ci] == 0]
        done = 0
        while ready:
            c = ready.pop()
            done += 1
            for cj in self.fan[nl.cell_out[c]]:
                if level[cj] < level[c] + 1:
                    level[cj] = level[c] + 1
                waiting[cj] -= 1
                if waiting[cj] == 0:
                    ready.append(cj)
        if done != ncell:
            raise ValueError("the netlist has a loop")
        self.level = level
        self.nlevel = max(level) + 1
        self.bucket = [[] for _ in range(self.nlevel)]
        self.dirty = [False] * ncell
        # Settle the initial state: evaluate every cell once.
        for ci in range(ncell):
            self._mark(ci)
        self._propagate()

    def _mark(self, ci):
        if not self.dirty[ci]:
            self.dirty[ci] = True
            self.bucket[self.level[ci]].append(ci)

    def set(self, net, value):
        if self.val[net] != value:
            self.val[net] = value
            for ci in self.fan[net]:
                self._mark(ci)

    def settle(self):
        self._propagate()

    def _propagate(self):
        nl = self.nl
        val = self.val
        ctype = nl.cell_type
        cin = nl.cell_in
        cout = nl.cell_out
        state = self.state
        dirty = self.dirty
        fan = self.fan
        for lv in range(self.nlevel):
            cells = self.bucket[lv]
            if not cells:
                continue
            self.bucket[lv] = []
            for ci in cells:
                dirty[ci] = False
                t = ctype[ci]
                i = cin[ci]
                o = cout[ci]
                if t == "mux4_1":
                    new = val[i[val[i[4]] + 2 * val[i[5]]]]
                elif t == "buf_1":
                    new = val[i[0]]
                elif t == "inv_1":
                    new = 1 - val[i[0]]
                elif t == "and3_1":
                    new = val[i[0]] & val[i[1]] & val[i[2]]
                elif t == "and4_1":
                    new = val[i[0]] & val[i[1]] & val[i[2]] & val[i[3]]
                elif t == "dlxtp_1":
                    new = val[i[0]] if val[i[1]] else val[o]
                elif t == "dfxtp_1":
                    c = val[i[1]]
                    new = val[i[0]] if (c and not state[ci]) else val[o]
                    state[ci] = c
                elif t == "dlclkp_1":
                    c = val[i[1]]
                    if not c:
                        state[ci] = val[i[0]]
                    new = c & state[ci]
                else:
                    raise ValueError("unknown cell type " + t)
                if new != val[o]:
                    val[o] = new
                    for cj in fan[o]:
                        if not dirty[cj]:
                            dirty[cj] = True
                            self.bucket[self.level[cj]].append(cj)


class TableBench:
    """Drives one table netlist: a write is one enable pulse (T_lo) or one
    clock edge (T_hi)."""

    def __init__(self, nl, ports, variant):
        self.sim = Simulator(nl)
        self.p = ports
        self.variant = variant

    def write(self, addr, data, enable=1):
        s = self.sim
        p = self.p
        for k in range(ADDR_BITS):
            s.set(p["a"][k], (addr >> k) & 1)
        for b in range(WORD_BITS):
            s.set(p["d"][b], (data >> b) & 1)
        s.settle()
        s.set(p["we"], enable)
        s.settle()
        if self.variant == "T_hi":
            s.set(p["clk"], 1)
            s.settle()
            s.set(p["clk"], 0)
            s.settle()
        s.set(p["we"], 0)
        s.settle()

    def read(self, addr):
        s = self.sim
        p = self.p
        for k in range(ADDR_BITS):
            s.set(p["ra"][k], (addr >> k) & 1)
        s.settle()
        word = 0
        for b in range(WORD_BITS):
            word |= s.val[p["r"][b]] << b
        return word


def function_test(bench, seed, stop_at_first=False):
    """Write/read stimulus. Returns the number of wrong words per pass.

    Passes: random words; their complements; for every address bit k the
    word whose bits all equal bit k of the address, then its complement;
    rewrites of random addresses; writes of the complement with the
    enable low at every address.
    """
    rng = random.Random(seed)
    words = 1 << ADDR_BITS
    mask = (1 << WORD_BITS) - 1
    model = [None] * words
    result = {}

    def write_all(values):
        for w in range(words):
            bench.write(w, values[w], 1)
            model[w] = values[w]

    def wrong():
        return sum(1 for w in range(words) if bench.read(w) != model[w])

    first = [rng.randrange(words) for _ in range(words)]
    write_all(first)
    result["after_first_write"] = wrong()
    if stop_at_first and result["after_first_write"]:
        return result

    write_all([v ^ mask for v in first])
    result["after_complement_write"] = wrong()
    if stop_at_first and result["after_complement_write"]:
        return result

    bad = 0
    for k in range(ADDR_BITS):
        for invert in (0, 1):
            write_all([mask if (((w >> k) & 1) ^ invert) else 0
                       for w in range(words)])
            bad += wrong()
            if stop_at_first and bad:
                result["address_bit_passes"] = bad
                return result
    result["address_bit_passes"] = bad

    # Random contents again, so that the rewrite and the disabled write
    # act on words that differ between neighbours.
    write_all([rng.randrange(words) for _ in range(words)])
    for _ in range(REWRITES):
        w = rng.randrange(words)
        v = rng.randrange(words)
        bench.write(w, v, 1)
        model[w] = v
    result["after_rewrite"] = wrong()
    if stop_at_first and result["after_rewrite"]:
        return result

    for w in range(words):
        bench.write(w, model[w] ^ mask, 0)
    result["after_disabled_write"] = wrong()
    return result


def mutate(nl, ports, kind, rng):
    """Change one cell of a netlist. Returns a description."""
    types = nl.cell_type
    if kind == "mux_swap":
        cells = [c for c, t in enumerate(types) if t == "mux4_1"]
        while True:
            c = rng.choice(cells)
            i, j = rng.sample(range(4), 2)
            if nl.cell_in[c][i] != nl.cell_in[c][j]:
                break
        nl.cell_in[c][i], nl.cell_in[c][j] = nl.cell_in[c][j], nl.cell_in[c][i]
        return "mux4 cell %d: inputs A%d and A%d swapped" % (c, i, j)
    if kind == "and_input":
        cells = [c for c, t in enumerate(types) if t in ("and3_1", "and4_1")]
        c = rng.choice(cells)
        i, j = rng.sample(range(len(nl.cell_in[c])), 2)
        nl.cell_in[c][i] = nl.cell_in[c][j]
        return "%s cell %d: input %d replaced by input %d" % (types[c], c, i, j)
    if kind == "enable_ignored":
        cells = [c for c, t in enumerate(types) if t == "and3_1"]
        c = rng.choice(cells)
        nl.cell_in[c][2] = nl.cell_in[c][rng.randrange(2)]
        return "and3 cell %d: write enable replaced by a predecode input" % c
    if kind == "inv_to_we":
        cells = [c for c, t in enumerate(types) if t == "inv_1"]
        c = rng.choice(cells)
        nl.cell_in[c][0] = ports["we"]
        return "inv cell %d: input tied to the write enable" % c
    raise ValueError(kind)


def mutation_self_test(variant, seed):
    """Show that the stimulus detects single-cell faults of the kinds the
    protocol names. Returns the list of mutations with a detected flag."""
    rng = random.Random(seed)
    kinds = (["mux_swap"] * 6 + ["enable_ignored"] * 3 + ["and_input"] * 3
             + ["inv_to_we"] * 2)[:MUTATIONS_PER_NETLIST]
    rows = []
    for kind in kinds:
        nl, ports = build_table(variant)
        if variant == "T_hi":
            insert_buffers(nl)
        text = mutate(nl, ports, kind, rng)
        res = function_test(TableBench(nl, ports, variant), SIM_SEED,
                            stop_at_first=True)
        caught_in = [k for k, v in res.items() if v]
        rows.append({"kind": kind, "mutation": text,
                     "detected": bool(caught_in),
                     "first_failing_pass": caught_in[0] if caught_in else None})
    return rows


# --------------------------------------------------------------------------
# Comparison helpers
# --------------------------------------------------------------------------

class Comparison:
    def __init__(self):
        self.rows = []

    def number(self, name, own, stored):
        if not isinstance(stored, (int, float)) or isinstance(stored, bool):
            self.rows.append({"quantity": name, "own": own, "stored": stored,
                              "kind": "number", "rel_dev": None, "ok": False})
            return
        scale = max(abs(own), abs(stored))
        dev = 0.0 if scale == 0.0 else abs(own - stored) / scale
        self.rows.append({"quantity": name, "own": own, "stored": stored,
                          "kind": "number", "rel_dev": dev,
                          "ok": dev <= REL_TOL})

    def exact(self, name, own, stored):
        self.rows.append({"quantity": name, "own": own, "stored": stored,
                          "kind": "exact", "rel_dev": None,
                          "ok": own == stored})

    def counts(self, name, own, stored):
        """Cell counts per type: the same cell types, the same numbers."""
        stored = stored if isinstance(stored, dict) else {}
        for key in sorted(set(own) | set(stored)):
            self.exact("%s[%s]" % (name, key), own.get(key), stored.get(key))

    def failed(self):
        return [r for r in self.rows if not r["ok"]]

    def largest_deviation(self):
        devs = [r["rel_dev"] for r in self.rows if r["rel_dev"] is not None]
        return max(devs) if devs else 0.0


def dig(obj, *keys):
    for k in keys:
        if isinstance(obj, dict) and k in obj:
            obj = obj[k]
        elif isinstance(obj, list) and isinstance(k, int) and k < len(obj):
            obj = obj[k]
        else:
            return None
    return obj


def area_sum(cells, area):
    return math.fsum(n * area[c] for c, n in cells.items())


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", required=True,
                    help="run directory with periphery.json")
    args = ap.parse_args()
    run_dir = os.path.abspath(args.run)
    t0 = time.time()

    with open(os.path.join(run_dir, "periphery.json"), "r") as f:
        stored = json.load(f)

    cmp_ = Comparison()
    own_checks = {}
    notes = []

    # ---- R2g: manifests and cell height ---------------------------------
    rows_sc, lef_ok_sc, other_ok_sc = check_manifest(LEF_DIR)
    rows_dac, lef_ok_dac, other_ok_dac = check_manifest(DAC_DIR)
    area = {}
    heights_ok = True
    names_ok = True
    for name in sorted(os.listdir(LEF_DIR)):
        if not name.endswith(".lef"):
            continue
        macro, w, h = read_lef_size(os.path.join(LEF_DIR, name))
        if macro + ".lef" != name or not macro.startswith(PREFIX):
            names_ok = False
        if abs(h - CELL_HEIGHT) > 1e-9:
            heights_ok = False
        area[macro[len(PREFIX):]] = w * h
    r2g = lef_ok_sc and lef_ok_dac and heights_ok and names_ok
    own_checks["R2g"] = {
        "pass": r2g,
        "lef_sha256_ok": lef_ok_sc and lef_ok_dac,
        "other_manifest_files_ok": other_ok_sc and other_ok_dac,
        "all_standard_cells_2p72_high": heights_ok,
        "macro_names_match_file_names": names_ok,
        "lef_files_checked": sum(1 for r in rows_sc + rows_dac
                                 if r["file"].endswith(".lef")),
        "files_not_ok": [r["file"] for r in rows_sc + rows_dac if not r["ok"]],
    }
    cmp_.exact("checks.R2g.pass", r2g, dig(stored, "checks", "R2g", "pass"))

    stored_area = dig(stored, "cell_area_um2") or {}
    for key in sorted(set(area) | set(stored_area)):
        if key in area:
            cmp_.number("cell_area_um2[%s]" % key, area[key],
                        stored_area.get(key))
        else:
            cmp_.exact("cell_area_um2[%s]" % key, None, stored_area.get(key))

    # ---- Counts: closed form and from our netlists ----------------------
    own_counts = {}
    netlist_agrees = True
    buffers_closed = {}
    buffers_netlist = {}
    loads_closed = {}
    for variant in ("T_lo", "T_hi"):
        classes = table_net_classes(variant)
        loads_closed[variant] = {n: {"nets": c, "loads_per_net": l}
                                 for n, c, l in classes}
        closed = closed_form_cells(variant)
        nl, ports = build_table(variant)
        # Load pins of every class as found in the netlist.
        pins = nl.loads()
        seen = {}
        for net, lst in enumerate(pins):
            cls = nl.net_class[net]
            seen.setdefault(cls, set()).add(len(lst))
        for name, count, loads in classes:
            if seen.get(name) != {loads}:
                netlist_agrees = False
                notes.append("load count of class '%s' in %s: closed form "
                             "%d, netlist %s" % (name, variant, loads,
                                                 sorted(seen.get(name, []))))
        if variant == "T_hi":
            per_class, _ = insert_buffers(nl)
            buffers_netlist[variant] = per_class
            buffers_closed[variant] = {k: v for k, v in
                                       buffers_by_class(classes).items()}
            for name, n in buffers_closed[variant].items():
                if per_class.get(name, 0) != n:
                    netlist_agrees = False
        from_netlist = {t: n for t, n in nl.counts().items()}
        if from_netlist != closed:
            netlist_agrees = False
        own_counts[variant] = closed
        cmp_.counts("tables.%s.cells" % variant, closed,
                    dig(stored, "tables", variant, "cells"))

    m0_classes = mux_select_classes()
    m0_closed = closed_form_m0_cells()
    rom_contents = [(37 * w + 11) % 256 for w in range(1 << ADDR_BITS)]
    rom, rom_ports = build_rom(rom_contents)
    m0_per_class, _ = insert_buffers(
        rom, only_classes=set(n for n, _, _ in m0_classes))
    buffers_closed["M0_hi"] = buffers_by_class(m0_classes)
    buffers_netlist["M0_hi"] = m0_per_class
    if rom.counts() != m0_closed or m0_per_class != buffers_closed["M0_hi"]:
        netlist_agrees = False
    own_counts["M0_hi"] = m0_closed
    cmp_.counts("m0.upper.cells", m0_closed, dig(stored, "m0", "upper", "cells"))
    own_checks["closed_form_equals_own_netlists"] = netlist_agrees

    # Largest fan-outs listed in the stored result: compare the ones given.
    port_loads = {}
    for variant in ("T_lo", "T_hi"):
        pl = {"we": 1 << ADDR_BITS}
        if variant == "T_hi":
            pl["clk"] = 1 << ADDR_BITS
        for b in range(WORD_BITS):
            pl["d%d" % b] = 1 << ADDR_BITS
        for name, count, loads in mux_select_classes():
            for k in re.findall(r"ra\[(\d+)\]", name):
                pl["ra%s" % k] = loads
        port_loads[variant] = pl
        for net, n in (dig(stored, "tables", variant, "largest_fanouts")
                       or {}).items():
            cmp_.exact("tables.%s.largest_fanouts[%s]" % (variant, net),
                       pl.get(net), n)

    # ---- Areas and intervals --------------------------------------------
    own_area = {}
    for variant, density, storage in (("T_lo", DENSITY_LO, "dlxtp_1"),
                                      ("T_hi", DENSITY_HI, "dfxtp_1")):
        cell_sum = area_sum(own_counts[variant], area)
        total = cell_sum / density
        storage_only = own_counts[variant][storage] * area[storage]
        own_area[variant] = {"cell_area_um2": cell_sum, "area_um2": total,
                             "storage_only_um2": storage_only}
        cmp_.number("tables.%s.spec.density" % variant, density,
                    dig(stored, "tables", variant, "spec", "density"))
        for key in ("cell_area_um2", "area_um2", "storage_only_um2"):
            cmp_.number("tables.%s.%s" % (variant, key),
                        own_area[variant][key],
                        dig(stored, "tables", variant, key))
    m0_sum = area_sum(m0_closed, area)
    m0_hi = m0_sum / DENSITY_HI
    own_area["M0_hi"] = {"cell_area_um2": m0_sum, "area_um2": m0_hi}
    cmp_.number("m0.upper.spec.density", DENSITY_HI,
                dig(stored, "m0", "upper", "spec", "density"))
    cmp_.number("m0.upper.cell_area_um2", m0_sum,
                dig(stored, "m0", "upper", "cell_area_um2"))
    cmp_.number("m0.upper.area_um2", m0_hi,
                dig(stored, "m0", "upper", "area_um2"))
    cmp_.number("m0.lower_um2", 0.0, dig(stored, "m0", "lower_um2"))

    _, dac_w, dac_h = read_lef_size(DAC_LEF)
    dac_anchor = dac_w * dac_h
    s_hi = DAC_SUPPLIES * 2 ** (DAC_NEEDED_BITS - DAC_ANCHOR_BITS) * dac_anchor
    own_area["dac"] = {"anchor_size_um": [dac_w, dac_h],
                       "anchor_um2": dac_anchor, "upper_um2": s_hi}
    cmp_.number("dac.anchor_size_um[0]", dac_w,
                dig(stored, "dac", "anchor_size_um", 0))
    cmp_.number("dac.anchor_size_um[1]", dac_h,
                dig(stored, "dac", "anchor_size_um", 1))
    cmp_.number("dac.anchor_size_um[0] vs protocol text", dac_w,
                DAC_SIZE_PROTOCOL[0])
    cmp_.number("dac.anchor_size_um[1] vs protocol text", dac_h,
                DAC_SIZE_PROTOCOL[1])
    cmp_.number("dac.anchor_um2", dac_anchor, dig(stored, "dac", "anchor_um2"))
    cmp_.number("dac.lower_um2", 0.0, dig(stored, "dac", "lower_um2"))
    cmp_.number("dac.upper_um2", s_hi, dig(stored, "dac", "upper_um2"))

    bounds = {"T": [own_area["T_lo"]["area_um2"], own_area["T_hi"]["area_um2"]],
              "M0": [0.0, m0_hi], "S_dac": [0.0, s_hi]}
    stored_bounds = dig(stored, "bounds_um2") or {}
    cmp_.exact("bounds_um2 keys", sorted(bounds), sorted(stored_bounds))
    for key in sorted(bounds):
        for i, side in enumerate(("lower", "upper")):
            cmp_.number("bounds_um2.%s.%s" % (key, side), bounds[key][i],
                        dig(stored_bounds, key, i))

    # ---- R3g -------------------------------------------------------------
    ff_table = (1 << ADDR_BITS) * WORD_BITS * area["dfxtp_1"]
    e6_tables = []
    e6_supplies = []
    with open(E6_CSV, "r", newline="") as f:
        for row in csv.DictReader(f):
            if row.get("lut_area_um2_ff", "").strip():
                e6_tables.append(float(row["lut_area_um2_ff"]))
            if row.get("adjustable_supplies_per_cell_set", "").strip():
                e6_supplies.append(
                    float(row["adjustable_supplies_per_cell_set"]))
    n_ff = (1 << ADDR_BITS) * WORD_BITS

    def close(x, y):
        return abs(x - y) <= REL_TOL * max(abs(x), abs(y))

    r3g = (n_ff == 2048 and close(ff_table, S5F_TABLE_UM2)
           and len(e6_tables) > 0
           and close(ff_table * 10.0 / 8.0, max(e6_tables))
           and len(e6_supplies) > 0
           and all(s == DAC_SUPPLIES for s in e6_supplies))
    own_checks["R3g"] = {
        "pass": r3g, "flip_flops": n_ff, "ff_table_um2": ff_table,
        "s5f_table_um2": S5F_TABLE_UM2,
        "ff_table_times_10_over_8_um2": ff_table * 10.0 / 8.0,
        "e6_tables_um2": sorted(e6_tables),
        "e6_supplies_per_cell_set": sorted(set(e6_supplies)),
    }
    cmp_.exact("checks.R3g.pass", r3g, dig(stored, "checks", "R3g", "pass"))
    cmp_.number("checks.R3g.ff_table_um2", ff_table,
                dig(stored, "checks", "R3g", "ff_table_um2"))
    cmp_.number("checks.R3g.s5f_table_um2", S5F_TABLE_UM2,
                dig(stored, "checks", "R3g", "s5f_table_um2"))
    st_e6 = dig(stored, "checks", "R3g", "e6_tables_um2") or []
    cmp_.exact("checks.R3g.e6_tables_um2 length", len(e6_tables), len(st_e6))
    for i, (x, y) in enumerate(zip(sorted(e6_tables), sorted(st_e6))):
        cmp_.number("checks.R3g.e6_tables_um2[%d]" % i, x, y)
    cmp_.exact("checks.R3g.e6_supplies_per_cell_set",
               sorted(set(int(s) for s in e6_supplies)),
               sorted(dig(stored, "checks", "R3g",
                          "e6_supplies_per_cell_set") or []))

    # ---- Function of our own netlists ------------------------------------
    sim = {}
    sim_ok = True
    for variant in ("T_lo", "T_hi"):
        nl, ports = build_table(variant)
        if variant == "T_hi":
            insert_buffers(nl)
        res = function_test(TableBench(nl, ports, variant), SIM_SEED)
        res["pass"] = all(v == 0 for v in res.values())
        res["instances"] = len(nl.cell_type)
        sim[variant] = res
        sim_ok = sim_ok and res["pass"]
        cmp_.exact("checks.R1g.%s.pass" % variant, res["pass"],
                   dig(stored, "checks", "R1g", variant, "pass"))
    # The fixed map: every address reads the constant that was wired in.
    rom_sim = Simulator(rom)
    rom_sim.set(rom_ports["const"][1], 1)
    rom_sim.settle()
    rom_wrong = 0
    for w in range(1 << ADDR_BITS):
        for k in range(ADDR_BITS):
            rom_sim.set(rom_ports["ra"][k], (w >> k) & 1)
        rom_sim.settle()
        word = sum(rom_sim.val[rom_ports["r"][b]] << b
                   for b in range(WORD_BITS))
        rom_wrong += word != rom_contents[w]
    sim["M0_hi"] = {"wrong_words": rom_wrong, "pass": rom_wrong == 0}
    sim_ok = sim_ok and rom_wrong == 0
    own_checks["own_gate_level_simulation"] = sim

    mutations = {}
    self_test_ok = True
    for variant in ("T_lo", "T_hi"):
        rows = mutation_self_test(variant, SIM_SEED + len(variant)
                                  + (1 if variant == "T_hi" else 0))
        mutations[variant] = {
            "tried": len(rows),
            "detected": sum(1 for r in rows if r["detected"]),
            "rows": rows,
        }
        self_test_ok = self_test_ok and all(r["detected"] for r in rows)
    own_checks["mutation_self_test"] = mutations

    cmp_.exact("gate", True, dig(stored, "gate"))

    # ---- Readings of the protocol and their effect -----------------------
    def t_hi_area_with(buffers):
        cells = dict(own_counts["T_hi"])
        cells["buf_1"] = buffers
        return area_sum(cells, area) / DENSITY_HI

    ref_buf = own_counts["T_hi"]["buf_1"]
    alt_inv = sum(buffers_by_class(
        table_net_classes("T_hi", inverter_is_load=False)).values())
    alt_single = sum(c * (-(-l // FANOUT) if l > FANOUT else 0)
                     for _, c, l in table_net_classes("T_hi"))
    alt_ge = 0
    for _, c, l in table_net_classes("T_hi"):
        n, tot = l, 0
        while n >= FANOUT and n > 1:
            n = -(-n // FANOUT)
            tot += n
        alt_ge += c * tot
    readings = [
        {"item": "loads of a write address bit",
         "text": "8 inverters for the write address; loads are the input "
                 "pins of the cells listed above",
         "reading": "the inverter input counts as a load: a[k] has 8 and4 "
                    "pins + 1 inverter pin = 9 loads (3 buffers); its "
                    "complement has 8 loads (2 buffers)",
         "alternative": "inverter not counted: 8 loads, 2 buffers per bit",
         "alternative_T_hi_buffers": alt_inv,
         "alternative_T_hi_um2": t_hi_area_with(alt_inv),
         "result_depends": alt_inv != ref_buf},
        {"item": "recursion of the buffer rule",
         "text": "the net that drives those buffers is treated the same "
                 "way ... (buffers excluded)",
         "reading": "first level: loads are pins of listed cells; upper "
                    "levels: the loads of the driving net are the buffers "
                    "just added; a level with exactly 4 buffers gets no "
                    "further buffer (n > F is strict)",
         "alternative": "one level of buffers only, no recursion",
         "alternative_T_hi_buffers": alt_single,
         "alternative_T_hi_um2": t_hi_area_with(alt_single),
         "result_depends": alt_single != ref_buf},
        {"item": "threshold of the buffer rule",
         "text": "every net with more than 4 loads; n > F",
         "reading": "strict inequality, as written twice",
         "alternative": "n >= F (not what the text says; for scale only)",
         "alternative_T_hi_buffers": alt_ge,
         "alternative_T_hi_um2": t_hi_area_with(alt_ge),
         "result_depends": alt_ge != ref_buf},
        {"item": "clock of T_hi",
         "text": "the port list of T names address, data and enable only; "
                 "T_hi has one dlclkp_1 clock gate per word",
         "reading": "one free-running clock input that drives the CLK pin "
                    "of the 256 clock gates (256 loads, 84 buffers); the "
                    "and3 output drives only the GATE pin (1 load); the "
                    "gated clock drives the 8 flip-flops of the word "
                    "(8 loads, 2 buffers)",
         "alternative": "none that keeps the listed cells",
         "result_depends": False},
        {"item": "constant inputs of M0_hi",
         "text": "680 mux4 cells with constant inputs",
         "reading": "the constants are ties to the rails; no tie cell is "
                    "counted and the multiplexer is not simplified; "
                    "buffers on the 8 select nets only",
         "alternative": "tie cells would add area; none is in the pinned "
                        "LEF set, so this cannot be evaluated here",
         "result_depends": False},
        {"item": "T_lo without buffers",
         "text": "no buffers; density 1",
         "reading": "nets with up to 512 loads stay unbuffered in T_lo by "
                    "definition; the word enable gates 8 latches directly",
         "alternative": "none",
         "result_depends": False},
        {"item": "scope of R2g",
         "text": "every LEF file has the SHA-256 of its manifest; every "
                 "standard cell is 2.72 um high",
         "reading": "the 17 cell LEF files and the DAC LEF are hashed; the "
                    "height applies to the 17 cells, not to the DAC macro; "
                    "the other manifest files (licence, readme) are hashed "
                    "too and reported apart",
         "alternative": "LEF files only",
         "result_depends": False},
        {"item": "R3g, largest E6 table",
         "text": "10/8 of that to the largest E6 table",
         "reading": "the maximum of the column lut_area_um2_ff of the E6 "
                    "overhead table (design P1, 10 bits); the supplies are "
                    "the non-empty entries of "
                    "adjustable_supplies_per_cell_set, all equal to 2",
         "alternative": "none",
         "result_depends": False},
        {"item": "S_hi",
         "text": "2 supplies x 2^(10-8) x the outline of the 8-bit DAC",
         "reading": "2 x 4 x (LEF width x LEF height), no density factor",
         "alternative": "none",
         "result_depends": False},
        {"item": "write timing in the simulation",
         "text": "a write is one enable pulse for T_lo and one clock edge "
                 "for T_hi",
         "reading": "address and data are set first, then the enable; the "
                    "clock gate latches its GATE input while the clock is "
                    "low; with the enable low the clock is still pulsed",
         "alternative": "none that changes counts or areas",
         "result_depends": False},
    ]

    # ---- Verdict ---------------------------------------------------------
    failed = cmp_.failed()
    passed = (not failed and r2g and r3g and netlist_agrees and sim_ok
              and self_test_ok)

    print("S5g independent check (R4g)")
    print("run: %s" % run_dir)
    print("")
    print("Compared quantities (%d):" % len(cmp_.rows))
    for r in cmp_.rows:
        dev = "" if r["rel_dev"] is None else "  rel.dev %.3g" % r["rel_dev"]
        print("  [%s] %-46s own %-22s stored %s%s"
              % ("ok" if r["ok"] else "DEVIATION", r["quantity"],
                 repr(r["own"]), repr(r["stored"]), dev))
    print("")
    print("Own buffer counts of T_hi per net class (F = %d):" % FANOUT)
    for name, count, loads in table_net_classes("T_hi"):
        b = buffers_for(loads)
        print("  %-28s %5d nets x %3d loads -> %3d buffers each, %4d"
              % (name, count, loads, b, count * b))
    print("  total %d (from our buffered netlist: %d)"
          % (ref_buf, sum(buffers_netlist["T_hi"].values())))
    print("Own buffer counts of M0_hi: %d" % m0_closed["buf_1"])
    print("")
    print("Own checks:")
    print("  R2g (SHA-256, cell height 2.72)        : %s"
          % ("pass" if r2g else "FAIL"))
    print("  R3g (2048 flip-flops, E6 table, supplies): %s"
          % ("pass" if r3g else "FAIL"))
    print("  closed-form counts = own netlists      : %s"
          % ("pass" if netlist_agrees else "FAIL"))
    for variant in ("T_lo", "T_hi"):
        print("  own gate-level function of %s        : %s  %s"
              % (variant, "pass" if sim[variant]["pass"] else "FAIL",
                 {k: v for k, v in sim[variant].items()
                  if k not in ("pass", "instances")}))
    print("  own fixed-map read-out                 : %s"
          % ("pass" if sim["M0_hi"]["pass"] else "FAIL"))
    for variant in ("T_lo", "T_hi"):
        print("  mutation self-test of %s             : %d of %d detected"
              % (variant, mutations[variant]["detected"],
                 mutations[variant]["tried"]))
    print("")
    print("Readings of the protocol on which the result depends:")
    for r in readings:
        if r["result_depends"]:
            print("  - %s: alternative gives %d buffers, T_hi = %.4f um^2"
                  % (r["item"], r["alternative_T_hi_buffers"],
                     r["alternative_T_hi_um2"]))
    print("")
    if failed:
        print("Deviations (%d):" % len(failed))
        for r in failed:
            print("  %s: own %r, stored %r" % (r["quantity"], r["own"],
                                               r["stored"]))
    else:
        print("Deviations: none")
    print("Largest relative deviation: %.3g" % cmp_.largest_deviation())
    print("")
    print("R4g: %s" % ("PASS" if passed else "FAIL"))

    out = {
        "what": "S5g R4g: independent check of cell counts, buffer counts, "
                "areas and intervals, written from the protocol",
        "pass": passed,
        "run": os.path.relpath(run_dir, REPO)
        if run_dir.startswith(REPO + os.sep) else run_dir,
        "rel_tolerance": REL_TOL,
        "quantities_compared": len(cmp_.rows),
        "deviations": failed,
        "largest_rel_deviation": cmp_.largest_deviation(),
        "compared": cmp_.rows,
        "own_cell_counts": own_counts,
        "own_net_classes": loads_closed,
        "own_buffers_per_net_class": buffers_closed,
        "own_buffers_per_net_class_from_netlist": buffers_netlist,
        "own_areas_um2": own_area,
        "own_bounds_um2": bounds,
        "own_checks": own_checks,
        "protocol_readings": readings,
        "notes": notes + [
            "The experiment script S5g_periphery.py was not read, searched "
            "or imported for this check.",
            "The counts are derived twice here: from load counts per net "
            "class in closed form, and from netlists built and buffered by "
            "the code of this file.",
            "The stored R1g flags are compared with the outcome of our own "
            "netlists and stimulus; the stored netlist itself is not "
            "available to this check.",
        ],
        "seconds": round(time.time() - t0, 1),
    }
    with open(os.path.join(run_dir, "independent_check.json"), "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
