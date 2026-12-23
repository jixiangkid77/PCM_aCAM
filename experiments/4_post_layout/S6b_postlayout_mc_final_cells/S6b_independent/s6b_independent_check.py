#!/usr/bin/env python3
"""S6b check R4b: independent check of the plan, the simulated bounds and the decision of the Monte Carlo of the
extracted final cells.

Written from experiments/S6b_protocol.md and experiments/S6b_config.json, the S5d protocol and plan (switching points,
verify, read, sweep), the S5i protocol (terms of the sign-off, pool evaluation) and the S5d independent check, without
reading S6b_postlayout_mc.py or S5d_mc.py. Project code used: spice_iv.run_netlist (ngspice batch run and raw-file
reader), the pool containers of row_model (Pool, Curve1D) and pool_draws of E4_forest_system.py (the draws).

    OMP_NUM_THREADS=1 python3 experiments/S6b_independent/s6b_independent_check.py --run results/S6b_<stamp>
        [--cases N] [--out FILE] [--no-sim]

1. Plan. The cells are those of the pairs of the form `each` in the S5r plan. The conditions of a pair are the rows of
   the sign-off record that name the slot of the pair (group, role, nodes); a case is a cell at a temperature pair of
   these conditions, with the condition of the largest budget over its limit. Every entry of the plan of the run is
   derived again: conditions, terms, read law, encoding, pools, number of final pairs, sizes, layout (the first run of
   the list with a clean layout of the cell), file hashes. The extracted subcircuits of the run are compared with the
   sizes: device of every role found from its nets, total width, length, fingers, and the division of the draws by
   sqrt(fingers).
2. Simulation, for the chosen cases, with own netlists on the stored subcircuits; instances: the nominal one and
   3 seeded ones; levels 0, 7, 14; both branches:
     a. switching points at P and R from sweeps of X, Z and Y (0.5 mV);
     b. verify at P: data line at the nominal map of P, X (Y) held at the switching point of the instance; the divider
        current gives the amplitude, amp = I / s(V_PCM), s(V) = V or V0 sinh(V / V0);
     c. read at R: the PCM device as a current source a amp s(V) between the supply node and X (Y) of the complete
        mismatched cell. The place of the bound is first estimated from the divider current of the cell with its nodes
        held; then every bound gets a data line of its own that is swept +-1 mV around the estimate (+-2 LSB if the
        crossing is not there), beside a nominal cell held at its switching points whose divider current gives the
        input at the same data-line voltage (inverse nominal map);
     d. the same for the nominal cell read at P without drift.
3. Pools: the pool evaluation of all cases and instances (errors, clipping flags) and the errors on all instances of
   the pools against the sign-off.
4. Decision: every number, flag, label, summary and gate entry of decision.json from the case files. A key of `cases`,
   `labels`, `labels_if_gate_passed`, `summary` or `gate` without a recomputed counterpart counts as a difference.

Intervals. The protocol fixes 2000 resamples of the instances, the same for both evaluations, and the plan the seed; how
the seed enters is not written there. Two tests are made. (i) A stored end must lie between the quantiles of an own
large resample that a percentile of 2000 resamples can reach (5 sigma of its rank). With at most 5 instances it must
also be one of the few values that a resample can take. (ii) Common ways to use the seed are tried; if one of them gives
the stored intervals of most cases within 1e-9 with 20 instances or more, it is the convention of the run and every
interval must agree with it.

Open readings. Where the protocol leaves open which instance-levels a count, share or maximum covers (level 15 where it is
not programmed, the nominal instance), every reading is computed; one of them must give the stored value in every row of
the run, and the output lists the readings that do.

Not covered: the extraction itself (the stored subcircuits are the input; their devices are compared with the drawn ones)
and the transients behind the match-line decisions (the decisions are taken again from the stored line voltages).

Output: <run>/independent_check.json with the tallies per part; exit code 0 if R4b passes. With --no-sim part 2 is left
out, the result is written to independent_check_nosim.json and `pass` stays empty: it is a test aid, not R4b.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import re
import sys
import time
import zlib
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
from pcm_acam.row_model import Curve1D, Pool  # noqa: E402
from pcm_acam.spice_iv import run_netlist  # noqa: E402

CONFIG = "experiments/S6b_config.json"
MODELS = ROOT / "third_party" / "sky130_fd_pr_subset_skew"

# ---- constants of the protocols
ROLES = ("div_x", "div_y", "pd_lo", "pd_up", "inv_n", "inv_p")
DRAW_OF_ROLE = {"div_x": "div_lo", "div_y": "div_hi", "pd_lo": "pd_lo", "pd_up": "pd_hi", "inv_n": "un", "inv_p": "up"}
DRAWN_OF_ROLE = {"div_x": "D:X", "div_y": "D:Y", "pd_lo": "P:X", "pd_up": "P:Z", "inv_n": "N:Y", "inv_p": "PM:Y"}
PARAMS = ("vth0", "toxe", "voff", "nfactor")
MODEL_OF_ROLE = {"div_x": "nfet_01v8", "div_y": "nfet_01v8", "pd_lo": "nfet_01v8_lvt", "pd_up": "nfet_01v8_lvt",
                 "inv_n": "nfet_01v8", "inv_p": "pfet_01v8"}
BRANCHES = ("lo", "up")
TYPE_OF = {"lo": "L6T", "up": "UINV"}
G_LO, G_HI, G_MAX, G_REF = 2.5e-6, 22.5e-6, 25e-6, 12.5e-6      # S
I_UNIT = 100e-9                                                  # A, switching current per W/L
GUARD = {"dac_remap": 1.0, "supply": 0.91}
NU, T0_S, YEAR_S = 0.049, 20.0, 31536000.0
WINDOW_LSB = 2.0
X_CAP = 10.0                                                     # limit of the bound in the pool evaluation (row_model)

# ---- choices of this check
SEED = [20261224, 4, 2]                    # cases and instances of the simulated sample
LEVELS_SIM = (0, 7, 14)
N_INST_SIM = 3
SWEEP_V = 0.5e-3
FINE_HALF_V, FINE_POINTS, WIDE_POINTS = 1e-3, 41, 2001
SPICE_OPTIONS = ".options reltol=1e-6 vntol=1e-9 abstol=1e-15"
OWN_RESAMPLES = 20000
RANK_SIGMA = 5.0
DECISIVE_INSTANCES = 20                    # below this number several seeds give the same interval

TOL = {"value": 1e-9, "bound_lsb": 0.002, "amplitude_rel": 1e-3, "switching_v": 0.2e-3, "pool_lsb": 1e-6,
       "size_um": 1.5e-3}
MAX_LIST = 25


class Malformed(Exception):
    """A file or an entry that cannot be read as the protocol describes it."""


# --------------------------------------------------------------------------------------------- comparison
def number(x) -> float:
    """A stored number; a missing value (None) is NaN. Anything else is not a number of the record."""
    if x is None:
        return math.nan
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise Malformed(f"not a number: {str(x)[:40]!r}")
    return float(x)


class Tally:
    """Comparisons per part: number of values, differences, first mismatches, largest deviation per quantity."""

    def __init__(self):
        self.parts, self.notes, self.readings = {}, [], {}

    def part(self, name: str) -> dict:
        return self.parts.setdefault(name, {"compared": 0, "differ": 0, "first_mismatches": [], "largest_deviation": {}})

    def fail(self, part: str, what: str, where: str, stored=None, mine=None) -> None:
        p = self.part(part)
        p["compared"] += 1
        p["differ"] += 1
        if len(p["first_mismatches"]) < MAX_LIST:
            p["first_mismatches"].append({"what": what, "where": where, "stored": clean(stored), "recomputed": clean(mine)})

    def same(self, part: str, what: str, where: str, stored, mine) -> bool:
        if type(stored) is type(mine) and stored == mine:
            self.part(part)["compared"] += 1
            return True
        self.fail(part, what, where, stored, mine)
        return False

    def num(self, part: str, what: str, where: str, stored, mine, tol: float, relative: bool = False) -> bool:
        try:
            s, m = number(stored), number(mine)
        except Malformed:
            self.fail(part, what, where, stored, mine)
            return False
        if math.isnan(s) and math.isnan(m):
            self.part(part)["compared"] += 1
            return True
        dev = abs(s - m)
        if relative:
            dev = dev / abs(m) if m else (0.0 if dev == 0 else math.inf)
        if not dev <= tol:                       # also when one of the two is missing
            self.fail(part, what, where, stored, mine)
            return False
        p = self.part(part)
        p["compared"] += 1
        big = p["largest_deviation"].get(what)
        if big is None or dev > big["deviation"]:
            p["largest_deviation"][what] = {"deviation": dev, "where": where, "tolerance": tol,
                                            "kind": "relative" if relative else "absolute"}
        return True

    def reading(self, quantity: str, options: dict):
        """A leaf for a quantity whose set of instance-levels the protocol leaves open: the stored value must equal one
        of the options, and one and the same reading must hold in every row of the run."""
        def test(t: "Tally", part: str, where: str, stored) -> None:
            fits = {k for k, v in options.items() if close(stored, v)}
            if not fits:
                t.fail(part, quantity, where, stored, next(iter(options.values())))
                return
            left = t.readings.setdefault(quantity, list(options))
            t.readings[quantity] = [k for k in left if k in fits]
            t.same(part, f"{quantity}: one reading for all rows" if not t.readings[quantity] else quantity, where,
                   bool(t.readings[quantity]), True)
        return test

    def note(self, text: str) -> None:
        if text not in self.notes:
            self.notes.append(text)

    def differ(self) -> int:
        return sum(p["differ"] for p in self.parts.values())


def close(stored, mine) -> bool:
    if isinstance(mine, int) and not isinstance(mine, bool):
        return type(stored) is int and stored == mine
    try:
        return abs(number(stored) - mine) <= TOL["value"]
    except Malformed:
        return False


def clean(x):
    """A value for the output: plain types, short, without the place of the project on the disk."""
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        x = x.item()
    if isinstance(x, float) and not math.isfinite(x):
        return None if math.isnan(x) else str(x)
    if x is None or isinstance(x, (bool, int, float)):
        return x
    s = str(x) if not isinstance(x, (dict, list, tuple)) else json.dumps(x, default=str)
    s = s.replace(str(ROOT) + "/", "")
    return re.sub(r"(?<![\w.])/(?:[\w.\-]+/)+", "", s)[:300]


def read_json(path: Path):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError) as err:
        raise Malformed(f"{Path(path).name}: cannot be read ({type(err).__name__})") from None


def sha256(path: Path):
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except OSError:
        return None


# --------------------------------------------------------------------------------------------- small definitions
def parse_ks(ks: str) -> dict:
    fam, node, d, k, inv, w, l = ks.split("|")
    return {"family": fam, "node": node, "d": float(d), "k": float(k), "inv": inv, "w": float(w), "l": float(l)}


def parse_tag(tag: str) -> tuple:
    """corner, temperature (deg C), supply (V) of a condition tag such as ffm40_v162; 1.8 V without a voltage part."""
    m = re.fullmatch(r"([a-z]{2})(m?)(\d+)(?:_v(\d+))?", tag)
    if not m:
        raise Malformed(f"condition tag {tag!r}")
    corner, neg, t, v = m.groups()
    return corner, (-1.0 if neg else 1.0) * float(t), 1.8 if v is None else int(v) / 100.0


def pool_name(key: dict, tag: str) -> str:
    return f"k{key['k']:g}_{key['inv']}_{key['w']:g}x{key['l']:g}@{tag}"


def read_of_col(col: str):
    """[V0,ref, beta] of the error column, None for the linear read."""
    if col in ("e14", "e15"):
        return None
    if col == "e14_nl":
        return [1.0, 0.0]
    m = re.fullmatch(r"e15\|v([0-9.]+)_b([+-][0-9.]+)", col)
    if not m:
        raise Malformed(f"error column {col!r}")
    return [float(m.group(1)), float(m.group(2))]


def top_of_col(col: str) -> int:
    return 14 if col.startswith("e14") else 15


def g_level(j):
    return G_LO + np.asarray(j, float) / 15.0 * (G_HI - G_LO)


def s_read(v, read, j):
    """s(V) of the read law at level j."""
    if read is None:
        return v
    v0 = v0_of(read, j)
    return v0 * np.sinh(v / v0)


def v0_of(read, j):
    return read[0] * (g_level(j) / G_REF) ** read[1]


def budget(e: float, c: dict) -> float:
    """Budget value over the limit for the cell error e, with the terms of the case."""
    return math.sqrt((e / c["guard"]) ** 2 + c["e_rep"] ** 2 + c["e_DL"] ** 2 + c["e_SL"] ** 2) / c["L"]


# --------------------------------------------------------------------------------------------- 1. plan
def derive_cases(cfg: dict) -> tuple:
    """Final cells with their number of pairs, and all cases of the plan, from the records of the sign-off."""
    conf = read_json(ROOT / cfg["s5p_run"] / "confirm_r0.json")
    pairs = read_json(ROOT / cfg["s5r_run"] / "plan.json")["sources"][cfg["source"]]
    by_slot = {}
    for r in conf["rows"]:
        for slot in r["slots"]:
            by_slot.setdefault((r["scenario"], slot, r["ks"]), []).append(r)
    count, groups = {}, {}
    for p in pairs:
        for role in ("U", "M"):
            ks = p[role]
            count[ks] = count.get(ks, 0) + 1
            slot = f"{p['group']} U {p['U_node']}" if role == "U" else f"{p['group']} M {p['U_node']}>{p['M_node']}"
            rows = by_slot.get((p["scenario"], slot, ks), [])
            if len(rows) != 1:
                raise Malformed(f"{len(rows)} sign-off rows for the slot {slot} of {ks}")
            if rows[0]["col"] != p["col"]:
                raise Malformed(f"error column of the slot {slot} of {ks}")
            groups.setdefault((ks, rows[0]["pair"]), {})[(rows[0]["scenario"], rows[0]["col"], rows[0]["L"])] = rows[0]
    a_year = ((YEAR_S + T0_S) / T0_S) ** -NU
    cases = {}
    for (ks, pair), rows in groups.items():
        order = sorted(rows.values(), key=lambda r: -r["points"]["1y"]["budget_sys_over_L"])
        r, pt, key = order[0], order[0]["points"]["1y"], parse_ks(ks)
        tie = len(order) > 1 and order[1]["points"]["1y"]["budget_sys_over_L"] == pt["budget_sys_over_L"]
        c = {"ks": ks, "pair": pair.split(">"), "scenario": r["scenario"], "col": r["col"], "read": read_of_col(r["col"]),
             "top": top_of_col(r["col"]), "a": a_year, "L": r["L"], "guard": GUARD[key["node"]],
             "stored_enc": {t: pt["enc"][t] for t in TYPE_OF.values()}, "e_model": pt["e_model"], "e_rep": pt["e_rep"],
             "e_DL": pt["e_DL"], "e_SL": pt["e_SL"],
             "pools": {tag: conf["pools"][pool_name(key, tag)]["file"] for tag in pair.split(">")}}
        c["budget_pool_over_L"] = budget(max(c["stored_enc"].values()), c)
        c["_signoff"] = {"all_bind_at_1y": all(x["binding_point"] == "1y" for x in rows.values()), "tie": tie,
                         "read": r["read"], "guard": r["guard"], "a": pt["a"], "budget": r["budget_sys_over_L"]}
        cases[(ks, pair)] = c
    return count, cases


def layout_of(ks: str, layouts: list, cache: dict):
    """The first run of the list with a clean layout of the cell: (path, record of the cell)."""
    for run in layouts:
        if run not in cache:
            cache[run] = read_json(ROOT / run / "cells.json")["cells"]
        for c in cache[run]:
            if parse_ks(c["cell"]) == parse_ks(ks) and c.get("clean") is True:
                return f"{run}/cells/{c['name']}/{c['name']}.mag", c
    return None, None


def parse_subckt(path: Path) -> dict:
    """Name, ports, devices and capacitors of an extracted subcircuit."""
    try:
        lines = Path(path).read_text(encoding="utf-8").splitlines()
    except OSError as err:
        raise Malformed(f"{Path(path).name}: cannot be read ({type(err).__name__})") from None
    if not lines or not lines[0].lower().startswith(".subckt"):
        raise Malformed(f"{Path(path).name}: no subcircuit")
    head = lines[0].split(" params:")
    out = {"name": head[0].split()[1], "ports": head[0].split()[2:], "devices": [], "caps": [],
           "defaults": dict(x.split("=") for x in head[1].split()) if len(head) > 1 else {}}
    for ln in lines[1:]:
        f = ln.split()
        if not f:
            continue
        if f[0][0] in "xX":
            nets, model, par = f[1:5], f[5], dict(x.split("=", 1) for x in f[6:])
            out["devices"].append({"d": nets[0], "g": nets[1], "s": nets[2], "b": nets[3],
                                   "model": model.replace("sky130_fd_pr__", ""), "par": par})
        elif f[0][0] in "cC":
            out["caps"].append((f[1], f[2], f[3]))
        elif f[0].lower() != ".ends":
            raise Malformed(f"{Path(path).name}: unknown line {f[0]!r}")
    return out


def role_of(dev: dict) -> str:
    """The role of a device from its nets."""
    ends = {dev["d"], dev["s"]}
    table = {("DL", "X", "VGND"): "div_x", ("DL", "Y", "VGND"): "div_y", ("X", "ML", "VGND"): "pd_lo",
             ("Z", "ML", "VGND"): "pd_up", ("Y", "Z", "VGND"): "inv_n", ("Y", "Z", "VPWR"): "inv_p"}
    for (g, a, b), role in table.items():
        if dev["g"] == g and ends == {a, b}:
            return role
    raise Malformed(f"device with gate {dev['g']} between {sorted(ends)}")


def check_subcircuits(t: Tally, run: Path, cell: dict, drawn: dict) -> None:
    name = cell["name"]
    folder = run / "pex" / name
    mm, plain = parse_subckt(folder / f"{name}_mm.spice"), parse_subckt(folder / f"{name}_sub.spice")
    p, w = "plan", f"{name} subcircuit"
    t.same(p, "subcircuit name (mismatch)", w, cell["subname"], mm["name"])
    t.same(p, "subcircuit name (plain)", w, cell["subname_plain"], plain["name"])
    ports = "DL ML VGND VPWR VPB VNB X Y Z SLLO SLHI".split()
    t.same(p, "ports", w, mm["ports"], ports)
    t.same(p, "ports", w, plain["ports"], ports)
    t.same(p, "capacitors of the two subcircuits", w, mm["caps"], plain["caps"])
    t.same(p, "default draws are zero", w, all(float(v) == 0 for v in mm["defaults"].values()), True)
    strip = [dict(d, par={k: v for k, v in d["par"].items() if not k.startswith("mm_")}) for d in mm["devices"]]
    t.same(p, "devices of the two subcircuits", w, strip, plain["devices"])
    by_role = {r: [] for r in ROLES}
    for d in mm["devices"]:
        by_role[role_of(d)].append(d)
    for r, devs in by_role.items():
        n, wr = len(devs), f"{name} {r}"
        t.same(p, "fingers of the extracted device", wr, n, drawn[r]["fingers"])
        t.num(p, "total width of the extracted device (um)", wr, sum(float(d["par"]["w"]) for d in devs), drawn[r]["w"],
              TOL["size_um"])
        for d in devs:
            t.num(p, "length of the extracted device (um)", wr, float(d["par"]["l"]), drawn[r]["l"], TOL["size_um"])
            t.same(p, "device model", wr, d["model"], MODEL_OF_ROLE[r])
            for q in PARAMS:
                m = re.fullmatch(r"\{m_(\w+)_(\w+?)/([0-9.eE+-]+)\}", d["par"].get(f"mm_{q}", ""))
                if not m:
                    t.fail(p, "draw of the extracted device", f"{wr} {q}", d["par"].get(f"mm_{q}"))
                    continue
                t.same(p, "draw of the extracted device", f"{wr} {q}", [m.group(1), m.group(2)], [r, q])
                t.num(p, "divisor of the draw, sqrt(fingers)", f"{wr} {q}", float(m.group(3)), math.sqrt(max(n, 1)), 1e-9)


def check_plan(t: Tally, run: Path, plan: dict, cfg: dict, smoke: bool) -> dict:
    """Compares the plan of the run; returns the derived cases by name of the case."""
    P = "plan"
    count, cases = derive_cases(cfg)
    t.same(P, "number of final cells", "plan of all cells", len(count), cfg["expected_totals"]["cells"])
    t.same(P, "number of cases", "plan of all cells", len(cases), cfg["expected_totals"]["cases"])
    for (ks, pair), c in cases.items():
        s, w = c["_signoff"], f"{ks} {pair}"
        t.same(P, "every condition of the case binds at one year", w, s["all_bind_at_1y"], True)
        t.same(P, "read law of the sign-off row", w, s["read"], c["read"])
        t.num(P, "guard of the sign-off row", w, s["guard"], c["guard"], 0.0)
        t.num(P, "drift factor of one year in the sign-off row", w, s["a"], c["a"], TOL["value"])
        t.num(P, "budget over the limit of the sign-off row", w, s["budget"], c["budget_pool_over_L"], TOL["value"])
        if s["tie"]:
            t.note(f"two conditions of {w} have the same largest budget")

    want_cells = sorted(cfg["smoke"]["cells"]) if smoke else sorted(count)
    t.same(P, "cells of the plan", "plan.json", sorted(plan["cells"]), want_cells)
    t.same(P, "instances", "plan.json", plan["instances"], cfg["smoke"]["instances"] if smoke else cfg["instances"])
    t.same(P, "transient instances", "plan.json", plan["transient_instances"],
           cfg["smoke"]["transient_instances"] if smoke else cfg["transient"]["instances"])
    t.same(P, "totals", "plan.json", plan["totals"], {"cells": len(plan["cells"]), "cases": len(plan["cases"])})
    t.same(P, "config of the run equals the plan file", "config_used.json", read_json(run / "config_used.json"), cfg)
    info = read_json(run / "run_info_init.json")
    t.same(P, "hash of the plan file", "run_info_init.json", info["sha256"][CONFIG], sha256(ROOT / CONFIG))
    t.same(P, "totals of the run record", "run_info_init.json", info["totals"], plan["totals"])
    known = {"cells", "cases", "totals", "instances", "transient_instances", "inputs"}
    for k in sorted(set(plan) ^ known):
        t.fail(P, "entry of the plan without a counterpart", k, k in plan, k in known)
    need = {f"{cfg['s5p_run']}/confirm_r0.json", f"{cfg['s5r_run']}/plan.json"}
    t.same(P, "sign-off records among the hashed inputs", "plan.json", need <= set(plan["inputs"]), True)
    for f, h in plan["inputs"].items():
        t.same(P, "hash of an input", f, h, sha256(ROOT / f))

    cache = {}
    names = [c["name"] for c in plan["cells"].values()]
    t.same(P, "names of the cells are distinct", "plan.json", len(set(names)), len(names))
    for ks, c in plan["cells"].items():
        key = parse_ks(ks)
        path, rec = layout_of(ks, cfg["layouts"], cache)
        if rec is None:
            t.fail(P, "clean layout of the cell", ks, c.get("layout"))
            continue
        design, drawn = ({r: {"w": rec["drawn"]["devices"][d][f"w_{kind}"] / 1000.0,
                              "l": rec["drawn"]["devices"][d]["l_design"] / 1000.0,
                              "fingers": rec["drawn"]["devices"][d]["fingers"]} for r, d in DRAWN_OF_ROLE.items()}
                         for kind in ("design", "drawn"))
        mine = {"name": c["name"], "key": ks, "node": key["node"], "d": key["d"], "final_pairs": count.get(ks, 0),
                "subname": f"cellmm_{c['name']}", "subname_plain": f"cell_{c['name']}", "layout": path,
                "sha256": sha256(ROOT / path)}
        for k in sorted((set(c) | set(mine)) - {"sizes"}):
            if k not in mine or k not in c:
                t.fail(P, "entry of a cell without a counterpart", f"{ks} {k}", c.get(k), mine.get(k))
            else:
                t.same(P, f"cell: {k}", ks, c[k], mine[k])
        t.same(P, "roles of the sizes", ks, sorted(c["sizes"]), sorted(design))
        for r in design:                         # a width that is split into fingers can be drawn 5 nm larger
            s, w = c["sizes"].get(r, {}), f"{ks} {r}"
            t.reading("width of a device (um)", {"design": design[r]["w"], "drawn": drawn[r]["w"]})(t, P, w, s.get("w"))
            t.num(P, "length of a device (um)", w, s.get("l"), design[r]["l"], TOL["value"])
            t.same(P, "fingers", w, s.get("fingers"), design[r]["fingers"])
        t.same(P, "layout copy used by the extraction", ks,
               sha256(run / "pex" / c["name"] / Path(path).name), mine["sha256"])
        check_subcircuits(t, run, c, drawn)

    derived = {}
    for c in plan["cases"]:
        k = (c.get("ks"), ">".join(c.get("pair") or []))
        if k not in cases or k[0] not in plan["cells"]:
            t.fail(P, "case of the plan is not a case of the sign-off", str(c.get("name")), list(k))
            continue
        m = {x: v for x, v in cases[k].items() if x != "_signoff"}
        m["name"] = "_".join([plan["cells"][k[0]]["name"], *m["pair"]])
        m["pools"] = {tag: {"file": f, "sha256": sha256(ROOT / f)} for tag, f in m["pools"].items()}
        if m["name"] in derived:
            t.fail(P, "case listed twice", m["name"])
        derived[m["name"]] = m
        compare_tree(t, P, f"case {m['name']}", c, m)
    have = {(c["ks"], ">".join(c["pair"])) for c in derived.values()}
    if smoke:
        t.same(P, "every smoke cell has a case", "plan.json", sorted({k[0] for k in have}), want_cells)
        left = sorted(" ".join(k) for k in cases if k[0] in want_cells and k not in have)
        if left:
            t.note(f"the smoke leaves out {len(left)} case(s) of its cells: {'; '.join(left)}")
    else:
        for k in cases:
            t.same(P, "case of the sign-off is in the plan", " ".join(k), k in have, True)
    return derived


def compare_tree(t: Tally, part: str, where: str, stored, mine, tol: float = TOL["value"], what: str = "") -> None:
    """Every leaf of the stored record against ours; keys on one side only are differences."""
    if isinstance(mine, dict):
        if not isinstance(stored, dict):
            t.fail(part, what or "record", where, stored, mine)
            return
        for k in sorted(set(stored) | set(mine), key=str):
            if k not in mine:
                t.fail(part, "key without a recomputed counterpart", f"{where} / {k}", stored[k])
            elif k not in stored:
                t.fail(part, "recomputed key that is not stored", f"{where} / {k}", None, show(mine[k]))
            else:
                compare_tree(t, part, f"{where} / {k}", stored[k], mine[k], tol, str(k))
    elif isinstance(mine, list):
        if not isinstance(stored, list) or len(stored) != len(mine):
            t.fail(part, what or "list", where, stored, show(mine))
            return
        for i, (s, m) in enumerate(zip(stored, mine)):
            compare_tree(t, part, f"{where} [{i}]", s, m, tol, what)
    elif callable(mine):
        mine(t, part, where, stored)
    elif isinstance(mine, float) or (isinstance(mine, int) and not isinstance(mine, bool) and isinstance(stored, float)):
        t.num(part, what, where, stored, mine, tol)
    else:
        t.same(part, what, where, stored, mine)


def show(x):
    return "(tested value)" if callable(x) else x


# --------------------------------------------------------------------------------------------- case files
class Case:
    """The stored record of a case as arrays; shapes are checked here."""

    def __init__(self, run: Path, c: dict, n: int):
        f = self.raw = read_json(run / "cases" / f"{c['name']}.json")
        self.c, self.n, self.top = c, n, c["top"]
        self.sw = {p: {k: self._vec(f[f"sw_{p}"][k], n + 1) for k in ("vsw_lo", "vsw_up", "vy")} for p in ("p", "r")}
        self.char = {p: {k: number(f[f"char_{p}"][k]) for k in ("vsw", "vsw_up", "vy")} for p in ("p", "r")}
        self.amp = {b: self._mat(f["prog"][b]["amp"], n + 1) for b in BRANCHES}
        self.clip = {b: self._flags(f["prog"][b]["clipped"], n + 1) for b in BRANCHES}
        self.bound, self.nom_p = {}, {}
        for b in BRANCHES:
            if not isinstance(f["bounds"][b], dict) or set(f["bounds"][b]) != {str(i) for i in range(n + 1)}:
                raise Malformed(f"{c['name']}: instances of the bounds of branch {b}")
            self.bound[b] = self._mat([f["bounds"][b][str(i)] for i in range(n + 1)], n + 1)
            self.nom_p[b] = self._mat([f["nominal_at_p"][b]["0"]], 1)[0]
        self.pool_e = {b: self._mat(f["pool"][b]["e"], n) for b in BRANCHES}
        self.pool_clip = {b: self._flags(f["pool"][b]["clipped"], n) for b in BRANCHES}
        self.pool_enc = {TYPE_OF[b]: number(f["pool"]["enc"][TYPE_OF[b]]) for b in BRANCHES}
        # instance-levels of the statistics: encoded levels, clipped in neither evaluation, bound found
        self.ok = {b: (~self.clip[b][1:] & ~self.pool_clip[b] & np.isfinite(self.bound[b][1:]))[:, :self.top + 1]
                   for b in BRANCHES}

    def _vec(self, x, n):
        if not isinstance(x, list) or len(x) != n:
            raise Malformed(f"{self.c['name']}: list of {n} values expected")
        return np.array([number(v) for v in x])

    def _rows(self, x, n, fill):
        """n rows of 16 levels; a record may hold the encoded levels only, the rest is filled."""
        if not isinstance(x, list) or len(x) != n or not all(isinstance(r, list) for r in x):
            raise Malformed(f"{self.c['name']}: {n} rows expected")
        if any(len(r) not in (16, self.top + 1) for r in x):
            raise Malformed(f"{self.c['name']}: rows of 16 levels expected")
        return [r + [fill] * (16 - len(r)) for r in x]

    def _mat(self, x, n):
        return np.array([[number(v) for v in r] for r in self._rows(x, n, None)]).reshape(n, 16)

    def _flags(self, x, n):
        rows = self._rows(x, n, False)
        if not all(isinstance(v, bool) for r in rows for v in r):
            raise Malformed(f"{self.c['name']}: flags expected")
        return np.array(rows, bool).reshape(n, 16)

    def rms(self, b: str, which: str, weights=None) -> np.ndarray:
        """Rms over the levels of the per-level rms over the instances; weights: (resamples, instances) counts."""
        x = (self.bound[b][1:] if which == "ext" else self.pool_e[b])[:, :self.top + 1]
        ok = self.ok[b].astype(float)
        w = np.ones((1, self.n)) if weights is None else weights
        with np.errstate(invalid="ignore", divide="ignore"):
            m = (w @ np.where(self.ok[b], x * x, 0.0)) / (w @ ok)
        return np.sqrt(m.mean(axis=1))

    def ratios(self, weights=None) -> tuple:
        """(ratio of the case, budget over the limit with the extracted error), per resample."""
        e = {b: self.rms(b, "ext", weights) for b in BRANCHES}
        p = {b: self.rms(b, "pool", weights) for b in BRANCHES}
        c = self.c
        with np.errstate(invalid="ignore", divide="ignore"):
            ratio = np.maximum(e["lo"], e["up"]) / np.maximum(p["lo"], p["up"])
            err = np.maximum(*[c["stored_enc"][TYPE_OF[b]] * e[b] / p[b] for b in BRANCHES])
            bud = np.sqrt((err / c["guard"]) ** 2 + c["e_rep"] ** 2 + c["e_DL"] ** 2 + c["e_SL"] ** 2) / c["L"]
        return ratio, bud


# --------------------------------------------------------------------------------------------- 3. pools
def load_pool(path: Path) -> dict:
    """The two branch pools of a file of device pools (one design per file)."""
    z = np.load(path)
    out = {}
    for typ in TYPE_OF.values():
        pre = {k.rsplit("__", 1)[0] for k in z.files if k.startswith("pool__") and f"__{typ}__" in k}
        if len(pre) != 1:
            raise Malformed(f"{Path(path).name}: {len(pre)} pools of type {typ}")
        pre = pre.pop() + "__"
        out[typ] = Pool(v_sp=z[pre + "v_sp"], vg_c=z[pre + "vg_c"], dln=z[pre + "dln"],
                        nominal=Curve1D(z[pre + "nom_vg"], z[pre + "nom_ln_i"]))
    return out


def pool_errors(pp: Pool, pr: Pool, map_p: Curve1D, map_r: Curve1D, c: dict) -> tuple:
    """Errors (LSB) and clipping flags, (instances, 16), of one branch type: verify on the pool of P, read on that of R."""
    key = parse_ks(c["ks"])
    d, a, read = key["d"], c["a"], c["read"]
    n = pp.v_sp.size - 1
    k = np.arange(1, n + 1)
    remap = key["node"] == "dac_remap"
    v_read, m = (d, a) if remap else (d / a, 1.0)
    e, cl = np.empty((n, 16)), np.empty((n, 16), bool)
    for j in range(16):
        g = float(g_level(j))
        v_dl = float(np.interp(math.log(g * d), map_p.ln_i, map_p.vg))
        dp, dr = pp.v_sp[k] - pp.v_sp[0], pr.v_sp[k] - pr.v_sp[0]
        with np.errstate(invalid="ignore", divide="ignore"):
            chord = pp.i_at(k, np.full(n, v_dl)) / s_read(d - dp, read, j) * s_read(d, read, j) / d
        cl[:, j] = ~np.isfinite(chord) | (chord > G_MAX)
        amp = np.maximum(np.where(cl[:, j], G_MAX, chord), 0.0) * d / s_read(d, read, j)
        v_b = pr.v_at(k, a * amp * s_read(v_read - dr, read, j))
        fin = np.isfinite(v_b)
        x = (map_r.i_at(np.where(fin, v_b, 0.0)) / (m * d) - G_LO) / (G_HI - G_LO)
        x = np.where(fin, x, np.where(v_b > 0, X_CAP, -X_CAP))
        e[:, j] = 15.0 * np.clip(x, -X_CAP, X_CAP) - j
    return e, cl


def check_pools(t: Tally, recs: dict, tol_signoff: float) -> None:
    P, cache = "pools", {}                      # the last four files: the cases of a cell follow each other
    for name, r in recs.items():
        c = r.c
        inst = []
        for tag in c["pair"]:
            f = c["pools"][tag]["file"]
            if f not in cache:
                while len(cache) >= 4:
                    cache.pop(next(iter(cache)))
                cache[f] = load_pool(ROOT / f)
            inst.append(cache[f])
        pp, pr = inst
        t.num(P, "g_max of the pool evaluation (uS)", name, r.raw["pool"]["g_max_us"], G_MAX * 1e6, TOL["value"])
        for b in BRANCHES:
            typ = TYPE_OF[b]
            e, cl = pool_errors(pp[typ], pr[typ], pp["L6T"].nominal, pr["L6T"].nominal, c)
            ok = (~cl & (np.abs(e) <= 15.0))[:, :r.top + 1]
            enc = math.sqrt(np.mean(np.where(ok, e[:, :r.top + 1] ** 2, 0.0).sum(0) / ok.sum(0)))
            t.num(P, "error on all instances of the pools (LSB)", f"{name} {b}", r.pool_enc[typ], enc, TOL["pool_lsb"])
            t.num(P, "sign-off error against ours (LSB)", f"{name} {b}", c["stored_enc"][typ], enc, tol_signoff)
            for i in range(1, r.n + 1):
                for j in range(len(r.raw["pool"][b]["e"][0])):
                    w = f"{name} {b} instance {i} level {j}"
                    t.same(P, "clipping flag of the pools", w, bool(r.pool_clip[b][i - 1, j]), bool(cl[i - 1, j]))
                    if not cl[i - 1, j]:
                        t.num(P, "error of an instance in the pools (LSB)", w, float(r.pool_e[b][i - 1, j]),
                              float(e[i - 1, j]), TOL["pool_lsb"])


# --------------------------------------------------------------------------------------------- 2. simulation
class Bench:
    """Netlists of one case: extracted cells with the draws of the chosen instances (0: nominal)."""

    def __init__(self, run: Path, plan_cell: dict, c: dict, insts: list, draws: dict):
        name = plan_cell["name"]
        self.files = [(run / "pex" / name / f"{name}{s}.spice").resolve() for s in ("_mm", "_sub")]
        self.mm, self.plain = plan_cell["subname"], plan_cell["subname_plain"]
        self.c, self.insts, self.d = c, insts, plan_cell["d"]
        self.wl = {b: plan_cell["sizes"][r]["w"] / plan_cell["sizes"][r]["l"] for b, r in (("lo", "pd_lo"), ("up", "pd_up"))}
        self.par = {0: ""}
        for i in insts:
            if i:
                self.par[i] = " " + " ".join(f"m_{r}_{q}={draws[DRAW_OF_ROLE[r]][i - 1, k]:.12g}"
                                             for r in ROLES for k, q in enumerate(PARAMS))

    def head(self, title: str, tag: str) -> list:
        corner, temp, vdd = parse_tag(tag)
        lib = MODELS / f"sky130_subset_{corner}.lib.spice"
        if not lib.exists():
            raise Malformed(f"no device model for {tag}")
        return [f"* {title}", f'.include "{lib}"', *[f'.include "{f}"' for f in self.files], f".temp {temp:g}",
                SPICE_OPTIONS, f"vdd vdd 0 {vdd:.12g}", f"vml ml 0 {vdd:.12g}"]

    def cell(self, tag: str, i, dl: str, x: str, y: str, z: str, ml: str = "ml", sllo: str = "0", slhi: str = "0") -> str:
        """An instance of the cell; i = None: the plain nominal subcircuit."""
        sub = self.plain if i is None else self.mm + self.par[i]
        return f"xc{tag} {dl} {ml} 0 vdd vdd 0 {x} {y} {z} {sllo} {slhi} {sub}"

    # ---- a. switching points
    def switching(self, tag: str) -> dict:
        vdd = parse_tag(tag)[2]
        net = self.head("switching points", tag) + ["vs s 0 0"]
        for i in self.insts:
            net += [f"vma{i} ma{i} 0 {vdd:.12g}", self.cell(f"a{i}", i, "0", "s", "vdd", f"za{i}", ml=f"ma{i}"),
                    f"vmb{i} mb{i} 0 {vdd:.12g}", self.cell(f"b{i}", i, "0", "0", "vdd", "s", ml=f"mb{i}"),
                    self.cell(f"c{i}", i, "0", "0", "s", f"zc{i}")]
        v = run_netlist("\n".join(net + [f".dc vs 0 {vdd:.12g} {SWEEP_V:g}", ".end"]) + "\n")
        s, out = v["v(s)"], {}
        for i in self.insts:
            pts = {}
            for key, src, b in (("vsw_lo", f"i(vma{i})", "lo"), ("vsw_up", f"i(vmb{i})", "up")):
                cur = -v[src]
                pts[key] = first_crossing(s, np.log(np.maximum(cur - cur[0], 1e-18)), math.log(I_UNIT * self.wl[b]))
            pts["vy"] = first_crossing(s, v[f"v(zc{i})"], pts["vsw_up"])
            out[i] = pts
        return out

    # ---- nominal map of a condition: data line and divider current with X at its switching point
    def nominal_map(self, tag: str, nom: dict) -> tuple:
        vdd = parse_tag(tag)[2]
        net = self.head("nominal map", tag) + ["vdl dl 0 0", self.cell("n", None, "dl", "x", "y", "z"),
                                               f"vx x 0 {nom['vsw_lo']:.12g}", f"vy y 0 {nom['vy']:.12g}"]
        v = run_netlist("\n".join(net + [f".dc vdl 0 {vdd:.12g} {SWEEP_V:g}", ".end"]) + "\n")
        return v["v(dl)"], -v["i(vx)"]

    # ---- b. verify
    def verify(self, tag: str, sw: dict, v_dl: dict) -> dict:
        """Divider currents (A) of the instances at the data-line voltages v_dl[level], nodes at their switching points."""
        net = self.head("verify", tag) + ["vs s 0 0"] + [f"vd{j} d{j} 0 {v:.12g}" for j, v in v_dl.items()]
        for i in self.insts:
            for j in v_dl:
                q = f"{i}_{j}"
                net += [self.cell(q, i, f"d{j}", f"x{q}", f"y{q}", f"z{q}"),
                        f"vx{q} x{q} 0 {sw[i]['vsw_lo']:.12g}", f"vy{q} y{q} 0 {sw[i]['vy']:.12g}"]
        v = run_netlist("\n".join(net + [".dc vs 0 1 1", ".end"]) + "\n")
        return {(i, j, b): float(-v[f"i(v{n}{i}_{j})"][0]) for i in self.insts for j in v_dl
                for b, n in (("lo", "x"), ("up", "y"))}

    # ---- c. read
    def held_curves(self, tag: str, sw: dict, insts: list) -> tuple:
        vdd = parse_tag(tag)[2]
        net = self.head("divider curves of the instances", tag) + ["vdl dl 0 0"]
        for i in insts:
            net += [self.cell(str(i), i, "dl", f"x{i}", f"y{i}", f"z{i}"),
                    f"vx{i} x{i} 0 {sw[i]['vsw_lo']:.12g}", f"vy{i} y{i} 0 {sw[i]['vy']:.12g}"]
        v = run_netlist("\n".join(net + [f".dc vdl 0 {vdd:.12g} {SWEEP_V:g}", ".end"]) + "\n")
        return v["v(dl)"], {(i, b): -v[f"i(v{n}{i})"] for i in insts for b, n in (("lo", "x"), ("up", "y"))}

    def read(self, tag: str, sw: dict, amp: dict, a: float, v_node: float, m: float) -> dict:
        """Bounds (LSB) of the (instance, level, branch) of amp; v_node: nominal PCM voltage of the read (D or D / a);
        m: factor of the input map. NaN: no bound within +-2 LSB."""
        nom, read, insts = sw[0], self.c["read"], sorted({k[0] for k in amp})
        supply = {"lo": nom["vsw_lo"] + v_node, "up": nom["vy"] + v_node}
        vdl, held = self.held_curves(tag, sw, insts)
        grid, cur0 = self.nominal_map(tag, nom)
        guess = {}
        for (i, j, b), g in amp.items():
            v_pcm = supply[b] - sw[i]["vsw_lo" if b == "lo" else "vy"]
            guess[(i, j, b)] = gate_at(vdl, held[(i, b)], a * g * float(s_read(v_pcm, read, j)))
        out = self._sweep(tag, sw, amp, a, supply, m, {k: (v - FINE_HALF_V, v + FINE_HALF_V) for k, v in guess.items()
                                                       if math.isfinite(v)}, FINE_POINTS)
        rest = [k for k in amp if not math.isfinite(out.get(k, math.nan))]
        if rest:                                     # no crossing near the estimate: the window of the protocol
            win = {}
            for k in rest:
                cur = [m * self.d * float(g_level(k[1] + s * WINDOW_LSB)) for s in (-1.0, 1.0)]
                win[k] = (gate_at(grid, cur0, cur[0]) if cur[0] > 0 else 0.0, gate_at(grid, cur0, cur[1]))
                if not math.isfinite(win[k][0]):
                    win[k] = (0.0, win[k][1])
                if not math.isfinite(win[k][1]):
                    win[k] = (win[k][0], parse_tag(tag)[2])
            out.update(self._sweep(tag, sw, amp, a, supply, m, win, WIDE_POINTS))
        return {k: (out[k] if abs(out[k]) <= WINDOW_LSB else math.nan) for k in amp}

    def _sweep(self, tag, sw, amp, a, supply, m, win, points) -> dict:
        if not win:
            return {}
        nom, read = sw[0], self.c["read"]
        net = self.head("bounds at the read", tag) + ["vs s 0 0", f"vslo slo 0 {supply['lo']:.12g}",
                                                      f"vshi shi 0 {supply['up']:.12g}"]
        for n, (k, (lo, hi)) in enumerate(win.items()):
            i, j, _ = k
            net += [f"vo{n} d{n} e{n} {lo:.12g}", f"ed{n} e{n} 0 s 0 {hi - lo:.12g}",
                    self.cell(f"t{n}", i, f"d{n}", f"x{n}", f"y{n}", f"z{n}", sllo="slo", slhi="shi"),
                    self.cell(f"n{n}", None, f"d{n}", f"hx{n}", f"hy{n}", f"hz{n}", sllo="slo", slhi="shi"),
                    f"vhx{n} hx{n} 0 {nom['vsw_lo']:.12g}", f"vhy{n} hy{n} 0 {nom['vy']:.12g}"]
            for node, src, b in ((f"x{n}", "slo", "lo"), (f"y{n}", "shi", "up")):
                g = a * amp[(i, j, b)]
                if read is None:
                    net.append(f"b{b}{n} {src} {node} i={g:.12g}*v({src},{node})")
                else:
                    v0 = float(v0_of(read, j))
                    net.append(f"b{b}{n} {src} {node} i={g * v0:.12g}*sinh(v({src},{node})/{v0:.12g})")
        v = run_netlist("\n".join(net + [f".dc vs 0 1 {1.0 / (points - 1):.12g}", ".end"]) + "\n")
        s, out = v["v(s)"], {}
        for n, (i, j, b) in enumerate(win):
            node, level = (f"v(x{n})", sw[i]["vsw_lo"]) if b == "lo" else (f"v(z{n})", sw[i]["vsw_up"])
            at = first_crossing(s, v[node], level)
            i_nom = -v[f"i(vhx{n})"]
            if not math.isfinite(at) or np.any(i_nom <= 0):
                out[(i, j, b)] = math.nan
                continue
            i_b = math.exp(float(np.interp(at, s, np.log(i_nom))))
            out[(i, j, b)] = 15.0 * (i_b / (m * self.d) - G_LO) / (G_HI - G_LO) - j
        return out


def first_crossing(s: np.ndarray, y: np.ndarray, level: float) -> float:
    f = y - level
    k = np.where((f[:-1] <= 0) != (f[1:] <= 0))[0]
    if k.size == 0:
        return math.nan
    k = int(k[0])
    return float(s[k] + (s[k + 1] - s[k]) * f[k] / (f[k] - f[k + 1]))


def gate_at(v: np.ndarray, cur: np.ndarray, target: float) -> float:
    """Data-line voltage at which the divider current equals the target (log interpolation on the rising part)."""
    if not target > 0:
        return math.nan
    y = np.log(np.maximum(cur, 1e-16))
    fall = np.where(np.diff(y) <= 0)[0]
    k = 0 if fall.size == 0 else int(fall[-1]) + 1
    y, v = y[k:], v[k:]
    return float(np.interp(math.log(target), y, v)) if y[0] <= math.log(target) <= y[-1] else math.nan


def choose_cases(recs: dict, n_cases, smoke: bool) -> list:
    """The simulated cases: all of a smoke run; otherwise a seeded choice of different cells with both nodes, both
    families, both encodings and at least three temperature pairs."""
    names = sorted(recs)
    if smoke and n_cases is None:
        return names
    n = min(len(names), 6 if n_cases is None else n_cases)
    rng = np.random.default_rng(SEED)
    for _ in range(100000):
        pick = [names[k] for k in rng.choice(len(names), n, replace=False)]
        if smoke or covers(pick, recs, n):
            return sorted(pick)
    raise Malformed(f"no choice of {n} cases covers nodes, families and temperature pairs")


def covers(pick: list, recs: dict, n: int) -> bool:
    keys = [parse_ks(recs[p].c["ks"]) for p in pick]
    temps = {tuple(parse_tag(x)[1] for x in recs[p].c["pair"]) for p in pick}
    return (len({k["node"] for k in keys}) == 2 and len({k["family"] for k in keys}) == 2 and len(temps) >= 3
            and len({recs[p].c["ks"] for p in pick}) == n and len({recs[p].top for p in pick}) == 2)


def simulate_case(t: Tally, run: Path, plan: dict, r: Case, insts: list, draws: dict) -> dict:
    P, c, name = "simulation", r.c, r.c["name"]
    bench = Bench(run, plan["cells"][c["ks"]], c, insts, draws)
    d, a, read = bench.d, c["a"], c["read"]
    tag_p, tag_r = c["pair"]
    sw = {}
    for p, tag in (("p", tag_p), ("r", tag_r)):
        sw[p] = bench.switching(tag)
        for i in insts:
            for k in ("vsw_lo", "vsw_up", "vy"):
                t.num(P, "switching point (V)", f"{name} {tag} instance {i} {k}", float(r.sw[p][k][i]), sw[p][i][k],
                      TOL["switching_v"])
        for k, q in (("vsw", "vsw_lo"), ("vsw_up", "vsw_up"), ("vy", "vy")):
            t.num(P, "characterization of the nominal cell (V)", f"{name} {tag} {k}", r.char[p][k], sw[p][0][q],
                  TOL["switching_v"])

    # verify at P
    grid, cur = bench.nominal_map(tag_p, sw["p"][0])
    v_dl = {j: gate_at(grid, cur, float(g_level(j)) * d) for j in LEVELS_SIM}
    i_div = bench.verify(tag_p, sw["p"], v_dl)
    amp = {}
    for (i, j, b), current in i_div.items():
        q = "vsw_lo" if b == "lo" else "vy"
        g = current / float(s_read(sw["p"][0][q] + d - sw["p"][i][q], read, j))
        chord = g * float(s_read(d, read, j)) / d
        w = f"{name} {b} instance {i} level {j}"
        stored = float(r.amp[b][i, j])
        if abs(chord / G_MAX - 1.0) > TOL["amplitude_rel"]:
            t.same(P, "clipping flag of the verify", w, bool(r.clip[b][i, j]), bool(chord > G_MAX))
        if r.clip[b][i, j]:
            limited = G_MAX * d / float(s_read(d, read, j))
            if abs(stored / limited - 1.0) < abs(stored / g - 1.0):
                t.note("clipped instance-levels are stored with the amplitude of the largest conductance, as in the pools")
                g = limited
            else:
                t.note("clipped instance-levels are stored with the amplitude of the verify without a limit")
        t.num(P, "PCM amplitude (relative)", w, stored, g, TOL["amplitude_rel"], relative=True)
        amp[(i, j, b)] = g

    # read at R, and the nominal cell at P without drift
    remap = parse_ks(c["ks"])["node"] == "dac_remap"
    got = bench.read(tag_r, sw["r"], amp, a, d if remap else d / a, a if remap else 1.0)
    for (i, j, b), e in got.items():
        t.num(P, "bound error at the read (LSB)", f"{name} {b} instance {i} level {j}", float(r.bound[b][i, j]), e,
              TOL["bound_lsb"])
    nom = bench.read(tag_p, sw["p"], {k: v for k, v in amp.items() if k[0] == 0}, 1.0, d, 1.0)
    for (i, j, b), e in nom.items():
        t.num(P, "nominal bound at P without drift (LSB)", f"{name} {b} level {j}", float(r.nom_p[b][j]), e,
              TOL["bound_lsb"])
    dev = [abs(float(r.bound[b][i, j]) - e) for (i, j, b), e in got.items()
           if math.isfinite(e) and math.isfinite(r.bound[b][i, j])]
    return {"case": name, "instances": insts, "levels": list(LEVELS_SIM), "bounds": len(got),
            "largest_deviation_lsb": max(dev) if dev else None}


# --------------------------------------------------------------------------------------------- 4. decision
def counts_of(idx: np.ndarray, n: int) -> np.ndarray:
    return np.stack([(idx == k).sum(axis=1) for k in range(n)], axis=1).astype(float)


def seed_conventions(seed: int, name: str, ks: str, pos: int, n: int, reps: int):
    """Weights of the resamples for common ways to use the seed of the plan."""
    seeds = {"seed": seed, "[seed, case]": [seed, pos], "[case, seed]": [pos, seed], "seed + case": seed + pos,
             "[seed, case + 1]": [seed, pos + 1], "[seed, crc32(name)]": [seed, zlib.crc32(name.encode())],
             "[seed, crc32(cell)]": [seed, zlib.crc32(ks.encode())], "crc32(name)": zlib.crc32(name.encode()),
             "[seed, crc32(name) mod 2^16]": [seed, zlib.crc32(name.encode()) & 0xffff],
             "[seed, instances]": [seed, n]}
    for label, s in seeds.items():
        yield f"{label}, integers(0, n, (resamples, n))", counts_of(np.random.default_rng(s).integers(0, n, (reps, n)), n)
        yield f"{label}, integers(0, n, (n, resamples))", counts_of(np.random.default_rng(s).integers(0, n, (n, reps)).T, n)
        yield f"{label}, multinomial", np.random.default_rng(s).multinomial(n, [1.0 / n] * n, reps).astype(float)


def interval_values(r: Case, w: np.ndarray) -> np.ndarray:
    """Ends of the two intervals of a case: ratio (2.5, 97.5 %), budget (2.5, 97.5 %)."""
    x, b = r.ratios(w)
    return np.concatenate([np.percentile(x, [2.5, 97.5]), np.percentile(b, [2.5, 97.5])])


class Intervals:
    """Tests of the stored intervals, described in the header."""

    def __init__(self, t: Tally, recs: dict, order: list, stored: dict, cfg: dict):
        self.recs, self.t = recs, t
        self.reps, seed = int(cfg["bootstrap"]["replicates"]), int(cfg["bootstrap"]["seed"])
        self.exact, self.label = {}, None
        self.own = {}
        hits = {}
        for pos, name in enumerate(order):
            r = recs[name]
            ends = stored.get(name)
            if ends is None or len(ends) != 4:
                continue
            for label, w in seed_conventions(seed, name, r.c["ks"], pos, r.n, self.reps):
                v = interval_values(r, w)
                h = hits.setdefault(label, {"n": 0, "values": {}})
                h["values"][name] = v
                h["n"] += int(np.all(np.abs(v - ends) <= TOL["value"]))
        rng = np.random.default_rng(seed)
        if hits and recs:                        # one stream of numbers over all cases, in the order of the plan
            h = hits.setdefault("seed, one stream over the cases, integers(0, n, (resamples, n))", {"n": 0, "values": {}})
            for name in order:
                r = recs[name]
                h["values"][name] = v = interval_values(r, counts_of(rng.integers(0, r.n, (self.reps, r.n)), r.n))
                if stored.get(name) is not None and len(stored[name]) == 4:
                    h["n"] += int(np.all(np.abs(v - stored[name]) <= TOL["value"]))
        self.n_inst = min((r.n for r in recs.values()), default=0)
        if hits:
            label, h = max(hits.items(), key=lambda x: x[1]["n"])
            self.best = {"convention": label, "cases_reproduced": h["n"], "cases": len(order)}
            if self.n_inst >= DECISIVE_INSTANCES and 2 * h["n"] >= len(order) and h["n"] > 0:
                self.exact, self.label = h["values"], label
        else:
            self.best = None
        if self.label:
            t.note(f"intervals: the seed convention of the run is '{self.label}'; all intervals are held against it")
        elif self.n_inst >= DECISIVE_INSTANCES:
            t.note("intervals: none of the tried uses of the seed gives the stored intervals; they are tested by rank only")
        else:
            t.note(f"intervals: with {self.n_inst} instances many seeds give the same ends, so the use of the seed cannot be "
                   "told; the intervals are tested by rank and against the values that a resample can take")

    def _own(self, name: str):
        if name not in self.own:
            r = self.recs[name]
            rng = np.random.default_rng([SEED[0], 97, zlib.crc32(name.encode())])
            x, b = r.ratios(rng.multinomial(r.n, [1.0 / r.n] * r.n, OWN_RESAMPLES).astype(float))
            every = None
            if r.n <= 5:                         # all multisets of the instances
                w = counts_of(np.array(list(itertools.combinations_with_replacement(range(r.n), r.n))), r.n)
                every = [np.unique(v) for v in r.ratios(w)]
            self.own[name] = ((x, b), every)
        return self.own[name]

    def tester(self, name: str, which: int):
        """A function that compares the stored interval (which: 0 ratio, 1 budget) of a case."""
        def test(t: Tally, part: str, where: str, stored) -> None:
            what = "interval of the " + ("ratio" if which == 0 else "budget")
            if not isinstance(stored, list) or len(stored) != 2:
                t.fail(part, what, where, stored)
                return
            sample, every = self._own(name)
            for k, q in enumerate((0.025, 0.975)):
                try:
                    s = number(stored[k])
                except Malformed:
                    s = math.nan
                slack = RANK_SIGMA * math.sqrt(q * (1 - q) / self.reps)
                lo, hi = np.quantile(sample[which], [q - slack, q + slack])
                t.same(part, f"{what}: rank of the end", f"{where} [{k}]",
                       bool(lo - TOL["value"] <= s <= hi + TOL["value"]), True)
                if every is not None:
                    v, step = every[which], np.diff(every[which])
                    can = np.concatenate([v, v[:-1] + 0.975 * step, v[:-1] + 0.025 * step])
                    t.same(part, f"{what}: a value that a resample can take", f"{where} [{k}]",
                           bool(np.min(np.abs(can - s)) <= TOL["value"]), True)
                if name in self.exact:
                    t.num(part, what, f"{where} [{k}]", stored[k], float(self.exact[name][2 * which + k]), TOL["value"])
        return test


def check_flags(t: Tally, recs: dict) -> None:
    """Clipping flags of the extracted cells from the stored amplitudes: chord conductance at D above 25 uS."""
    for name, r in recs.items():
        d = parse_ks(r.c["ks"])["d"]
        for b in BRANCHES:
            for j in range(16):
                chord = r.amp[b][:, j] * float(s_read(d, r.c["read"], j)) / d
                for i in range(r.n + 1):
                    flag, g = bool(r.clip[b][i, j]), float(chord[i])
                    if math.isnan(g) and j > r.top:
                        continue
                    # a clipped amplitude may be stored as it is or limited to 25 uS
                    t.same("decision", "clipping flag against the stored amplitude", f"{name} {b} instance {i} level {j}",
                           flag, bool(g > G_MAX * (1 - 1e-9)))


def check_transients(t: Tally, recs: dict, cfg: dict, n_tr: int) -> dict:
    """The match-line decisions of the case files: complete sets, and every flag from the stored line voltage."""
    P, tally = "decision", {float(x): [0, 0] for x in cfg["transient"]["delta_lsb"]}
    for name, r in recs.items():
        vdd = parse_tag(r.c["pair"][1])[2]
        dec = r.raw["decisions"]
        t.same(P, "instances of the transients", name, [x["inst"] for x in dec], list(range(1, n_tr + 1)))
        for x in dec:
            seen = []
            for b, level, delta, side, v_ml, agrees in x["rows"]:
                w = f"{name} instance {x['inst']} {b} level {level} {delta} {side}"
                seen.append((b, level, float(delta), side))
                mismatch = number(v_ml) < vdd / 2.0
                mine = mismatch if side == "out" else not mismatch
                t.same(P, "match-line decision", w, agrees, bool(mine))
                if float(delta) in tally:
                    tally[float(delta)][0] += int(mine)
                    tally[float(delta)][1] += 1
            w = f"{name} instance {x['inst']}"
            t.same(P, "match-line decisions are listed once", w, len(seen), len(set(seen)))
            every = {(b, j, dl, s) for b in BRANCHES for j in range(16) for dl in tally for s in ("out", "in")}
            t.same(P, "match-line decision outside the plan", w, sorted(set(seen) - every), [])
            left = {(b, j) for b, j, _, _ in every - set(seen) if j <= r.top}
            free = {(b, j) for b, j in left if r.clip[b][x["inst"], j] or not math.isfinite(r.bound[b][x["inst"], j])}
            t.same(P, "match-line decision is missing", w, sorted(left - free), [])
            if free:
                t.note(f"no match-line decision for {len(free)} clipped or missing bound(s) of {w}")
            if r.top != 15 and any(j > r.top for _, j, _, _ in seen):
                t.note("the match-line decisions cover level 15 also where it is not programmed")
    return tally


def recompute_decision(t: Tally, run: Path, plan: dict, recs: dict, cfg: dict, smoke: bool, stored: dict) -> dict:
    crit = cfg["criteria"]
    order = [c["name"] for c in plan["cases"]]
    ends = {}
    for c in stored.get("cases", []):
        try:
            ends[c["name"]] = np.array([number(v) for k in ("ratio_ci95", "budget_extracted_ci95") for v in c[k]])
        except (KeyError, TypeError, Malformed):
            continue
    iv = Intervals(t, recs, order, ends, cfg)
    out_cases, r1, r2, r3 = {}, {}, {}, {}
    other_word = {str(c.get("budget")) for c in stored.get("cases", []) if c.get("budget") != "held"}
    for name in order:
        r, c = recs[name], recs[name].c
        rows, ratio_b = {}, {}
        for b in BRANCHES:
            e, p = r.bound[b][1:, :r.top + 1][r.ok[b]], r.pool_e[b][:, :r.top + 1][r.ok[b]]
            ce_all, cp_all = r.clip[b][1:], r.pool_clip[b]
            ce, cp = ce_all[:, :r.top + 1], cp_all[:, :r.top + 1]
            ext, pool, dif = float(r.rms(b, "ext")[0]), float(r.rms(b, "pool")[0]), e - p
            ratio_b[b] = ext / pool
            de, dp = e - e.mean(), p - p.mean()
            rows[b] = {"e_extracted_lsb": ext, "e_pool_same_instances_lsb": pool,
                       "e_pool_2000_lsb": c["stored_enc"][TYPE_OF[b]], "ratio": ratio_b[b],
                       "difference_rms_lsb": float(np.sqrt(np.mean(dif ** 2))), "difference_mean_lsb": float(dif.mean()),
                       "difference_largest_lsb": float(np.abs(dif).max()),
                       "correlation": float((de * dp).sum() / math.sqrt((de ** 2).sum() * (dp ** 2).sum())),
                       "clipped_extracted": counts(t, ce, ce_all), "clipped_pool": counts(t, cp, cp_all),
                       "clipping_differs": counts(t, ce != cp, ce_all != cp_all)}
            r2[(name, b)] = found_share(r, b)
        ratio = max(x["e_extracted_lsb"] for x in rows.values()) / max(x["e_pool_same_instances_lsb"] for x in rows.values())
        bud = budget(max(c["stored_enc"][TYPE_OF[b]] * ratio_b[b] for b in BRANCHES), c)
        out_cases[name] = {
            "name": name, "ks": c["ks"], "pair": c["pair"], "scenario": c["scenario"], "col": c["col"], "read": c["read"],
            "L": c["L"], "guard": c["guard"], "final_pairs": plan["cells"][c["ks"]]["final_pairs"], "branches": rows,
            "ratio": ratio, "ratio_ci95": iv.tester(name, 0), "within": bool(abs(ratio - 1.0) <= crit["ratio_tol"]),
            "e_pool_lsb": max(c["stored_enc"].values()), "e_model_lsb": c["e_model"],
            "budget_pool_over_L": budget(max(c["stored_enc"].values()), c), "budget_extracted_over_L": bud,
            "budget_extracted_ci95": iv.tester(name, 1), "budget": budget_word(bud, other_word)}
        dev = [abs(r.sw[p][q][0] - r.char[p][k]) for p in ("p", "r") for k, q in (("vsw", "vsw_lo"), ("vsw_up", "vsw_up"),
                                                                                  ("vy", "vy"))]
        r1[name] = {"case": name, "switching_v": float(np.max(dev)),
                    "nominal_at_p_lsb": {k: float(max(np.max(np.abs(r.nom_p[b][:z])) for b in BRANCHES))
                                         for k, z in (("levels 0 to 15", 16), ("encoded levels", r.top + 1))}}
        r3[name] = {"case": name, "max_dev_lsb": max(abs(r.pool_enc[x] - c["stored_enc"][x]) for x in TYPE_OF.values())}

    changed = sorted([f for f, h in plan["inputs"].items() if sha256(ROOT / f) != h]
                     + [c["layout"] for c in plan["cells"].values() if sha256(ROOT / c["layout"]) != c["sha256"]]
                     + list({p["file"] for c in plan["cases"] for p in c["pools"].values()
                             if sha256(ROOT / p["file"]) != p["sha256"]}))
    # the two gates whose level range the protocol leaves open: the verdict from the value of the reading that is stored
    gate_of = {}
    for k, q, rows, keys in (("R1b", "nominal_at_p_lsb", {n: x["nominal_at_p_lsb"] for n, x in r1.items()}, ("case",)),
                             ("R2b", "found_share", {f"{n} {b}": v for (n, b), v in r2.items()}, ("case", "branch"))):
        kept = {" ".join(str(x.get(y)) for y in keys): x.get(q) for x in stored["gate"][k]["rows"]}
        gate_of[k] = [next((v for v in opts.values() if close(kept.get(n), v)), next(iter(opts.values())))
                      for n, opts in rows.items()]
    for x in r1.values():
        x["nominal_at_p_lsb"] = t.reading("nominal_at_p_lsb", x["nominal_at_p_lsb"])
    gate = {"R1b": {"rows": r1, "pass": all(x["switching_v"] <= crit["nominal_tol_v"] for x in r1.values())
                    and all(v <= crit["nominal_tol_lsb"] for v in gate_of["R1b"])},
            "R2b": {"rows": {f"{n} {b}": {"case": n, "branch": b, "found_share": t.reading("found_share", v)}
                             for (n, b), v in r2.items()},
                    "pass": all(v >= crit["share_found"] for v in gate_of["R2b"])},
            "R3b": {"rows": r3, "pass": all(x["max_dev_lsb"] <= crit["pool_tol_lsb"] for x in r3.values())},
            "R5b": {"changed": changed, "pass": not changed}}
    gate["pass"] = all(gate[k]["pass"] for k in ("R1b", "R2b", "R3b", "R5b"))
    tally = check_transients(t, recs, cfg, plan["transient_instances"])
    held = {}
    for c in out_cases.values():
        held[c["ks"]] = held.get(c["ks"], True) and c["budget_extracted_over_L"] <= 1.0
    labels = {"Q1b": f"EXTRACTED_AGREES_{sum(c['within'] for c in out_cases.values())}/{len(out_cases)}",
              "Q2b": f"BUDGET_HELD_{sum(held.values())}/{len(held)}_CELLS",
              **{f"Q3b|{d:g}": f"DECISION_AGREES_{k}/{n}" for d, (k, n) in tally.items()}}
    summary = {q: {f: float(getattr(np, f)([c[q] for c in out_cases.values()])) for f in ("min", "median", "max")}
               for q in ("ratio", "budget_pool_over_L", "budget_extracted_over_L")}
    if smoke:
        t.note("smoke run: its labels are not read, so `labels` is expected to be empty also with a passed gate")
    t.interval_test = {"best_tried": iv.best, "convention": iv.label}
    return {"gate": gate, "labels": labels if gate["pass"] and not smoke else {}, "labels_if_gate_passed": labels,
            "cases": out_cases, "summary": summary}


def counts(t: Tally, encoded: np.ndarray, every: np.ndarray):
    """Number of clipped instance-levels of the instances 1 to n."""
    return t.reading("number of clipped instance-levels", {"encoded levels": int(encoded.sum()),
                                                           "levels 0 to 15": int(every.sum())})


def found_share(r: Case, b: str) -> dict:
    """Share of the instance-levels that are not clipped with a bound inside the sweep."""
    free, fin = ~r.clip[b], np.isfinite(r.bound[b])
    return {f"{levels}, {insts}": float((fin & free)[a:, :z].sum() / max(int(free[a:, :z].sum()), 1))
            for levels, z in (("encoded levels", r.top + 1), ("levels 0 to 15", 16))
            for insts, a in (("instances 1 to n", 1), ("nominal instance included", 0))}


def budget_word(value: float, other: set):
    """The word for a budget above its limit is not in the protocol: any single word other than 'held' is accepted."""
    if value <= 1.0:
        return "held"

    def test(t: Tally, part: str, where: str, stored) -> None:
        t.same(part, "budget above its limit is not called held", where,
               isinstance(stored, str) and stored != "held" and len(other) == 1, True)
        t.note(f"the word for a budget above its limit is '{clean(stored)}'")
    return test


def check_decision(t: Tally, run: Path, plan: dict, recs: dict, cfg: dict, smoke: bool) -> None:
    P = "decision"
    check_flags(t, recs)
    stored = read_json(run / "decision.json")
    mine = recompute_decision(t, run, plan, recs, cfg, smoke, stored)
    st = {k: stored.get(k) for k in mine}
    for k in mine:
        t.same(P, "section of the decision is stored", k, k in stored, True)

    def by(rows, *keys):
        """Rows of a list by their keys; a row that repeats is a difference."""
        out = {}
        for x in rows if isinstance(rows, list) else []:
            k = " ".join(str(x.get(q)) for q in keys)
            if k in out:
                t.fail(P, "row listed twice", k)
            out[k] = x
        return out
    st["cases"] = by(st["cases"], "name")
    st["gate"] = json.loads(json.dumps(st["gate"] or {}))
    for k, keys in (("R1b", ("case",)), ("R2b", ("case", "branch")), ("R3b", ("case",))):
        if isinstance(st["gate"].get(k), dict):
            st["gate"][k]["rows"] = by(st["gate"][k].get("rows"), *keys)
    for k in mine:
        compare_tree(t, P, k, st[k], mine[k])
    extra = sorted(set(stored) - set(mine))
    if extra:
        t.note(f"entries of decision.json outside the five sections, not compared: {', '.join(extra)}")


# --------------------------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description="S6b check R4b")
    ap.add_argument("--run", required=True, help="results/S6b_<stamp> or a copy of it")
    ap.add_argument("--cases", type=int, default=None, help="simulated cases (default: 6; all in a smoke run)")
    ap.add_argument("--out", default=None, help="output file (default <run>/independent_check.json)")
    ap.add_argument("--no-sim", action="store_true", help="leave out the simulation (test aid; the result is not R4b)")
    args = ap.parse_args()
    t0 = time.time()
    run, t = Path(args.run), Tally()
    out = Path(args.out) if args.out else run / f"independent_check{'_nosim' if args.no_sim else ''}.json"
    state = {"plan": None, "recs": {}, "smoke": None, "sample": []}

    def step(part: str, fn) -> bool:
        """One part; what cannot be read or evaluated is a difference of this part."""
        t.part(part)
        try:
            fn()
            return True
        except Exception as err:                                                       # noqa: BLE001
            text = str(err) if isinstance(err, Malformed) else f"{type(err).__name__}: {err}"
            t.fail(part, "part ended early", part, clean(text))
            return False

    cfg = read_json(ROOT / CONFIG)

    def plan_part():
        state["smoke"] = bool(read_json(run / "run_info_init.json")["smoke"])
        state["plan"] = read_json(run / "plan.json")
        state["derived"] = check_plan(t, run, state["plan"], cfg, state["smoke"])

    def files_part():
        plan = state["plan"]
        names = [c["name"] for c in plan["cases"]]
        have = {f.stem for f in (run / "cases").glob("*.json")}
        for name in sorted(have - set(names)):
            t.fail("case files", "case file without a case of the plan", name)
        for c in plan["cases"]:
            name = c["name"]
            if name not in have:
                t.fail("case files", "case file is missing", name)
                continue
            derived = state["derived"].get(name)
            if derived is None:
                t.fail("case files", "case has no counterpart in the sign-off", name)
                continue
            r = Case(run, derived, int(plan["instances"]))
            compare_tree(t, "case files", f"{name} / case", r.raw["case"], derived)
            state["recs"][name] = r

    def sim_part():
        import E4_forest_system as E4
        recs, plan = state["recs"], state["plan"]
        n = int(plan["instances"])
        draws = E4.pool_draws(read_json(ROOT / "experiments" / "E4_config.json"), n)
        rng = np.random.default_rng(SEED + [1])
        for name in choose_cases(recs, args.cases, state["smoke"]):
            insts = [0] + sorted(int(i) + 1 for i in rng.choice(n, min(N_INST_SIM, n), replace=False))
            t1 = time.time()
            state["sample"].append(simulate_case(t, run, plan, recs[name], insts, draws))
            print(f"  {name}: instances {insts[1:]}, largest deviation "
                  f"{clean(state['sample'][-1]['largest_deviation_lsb'])} LSB, {time.time() - t1:.0f} s", flush=True)

    ok = step("plan", plan_part) and step("case files", files_part)
    if ok:
        step("pools", lambda: check_pools(t, state["recs"], cfg["criteria"]["pool_tol_lsb"]))
        step("decision", lambda: check_decision(t, run, state["plan"], state["recs"], cfg, state["smoke"]))
        if not args.no_sim:
            step("simulation", sim_part)
    parts = ["plan", "case files", "pools", "decision"] + ([] if args.no_sim else ["simulation"])
    good = all(k in t.parts and t.parts[k]["compared"] > 0 for k in parts) and t.differ() == 0
    result = {"check": "R4b", "pass": None if args.no_sim else good, "complete": not args.no_sim,
              "run": run.resolve().name, "smoke": state["smoke"],
              "values_compared": sum(p["compared"] for p in t.parts.values()), "values_differ": t.differ(),
              "parts": t.parts, "simulated": state["sample"], "readings_that_hold": t.readings,
              "intervals": getattr(t, "interval_test", None),
              "tolerances": TOL, "notes": t.notes,
              "settings": {"seed": SEED, "levels": list(LEVELS_SIM), "instances_per_case": N_INST_SIM,
                           "resamples_of_the_rank_test": OWN_RESAMPLES, "rank_sigma": RANK_SIGMA},
              "script_sha256": sha256(Path(__file__)), "seconds": round(time.time() - t0, 1)}
    if args.no_sim:
        result["pass_without_simulation"] = good
    out.write_text(json.dumps(result, indent=1, default=clean) + "\n", encoding="utf-8")
    for k, p in t.parts.items():
        print(f"{k}: {p['compared']} values, {p['differ']} differ")
        for m in p["first_mismatches"][:5]:
            print(f"    {m['what']} | {m['where']} | stored {m['stored']} | recomputed {m['recomputed']}")
    for x in t.notes:
        print(f"note: {x}")
    print(("PASS" if good else "FAIL") + (" (without the simulation: not R4b)" if args.no_sim else ""))
    return 0 if good else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as err:                                                           # noqa: BLE001
        print(f"the check could not be made: {type(err).__name__}: {clean(str(err))}")
        print("FAIL")
        sys.exit(1)
