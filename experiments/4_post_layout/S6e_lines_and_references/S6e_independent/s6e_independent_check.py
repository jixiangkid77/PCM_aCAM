#!/usr/bin/env python3
"""S6e check R3e: independent check of what the supply and ground lines of a row and an error of the temperature
tracking cost the bounds of the final cells.

Written from experiments/S6e_protocol.md, experiments/S6e_config.json, the protocols of S4s, S5d, S5t, S6b, S6c and S6d,
and the stored records, without reading S6e_lines_references.py, S6_final_cells.py or S6_replica_rule.py. Used from
earlier checks: the test of an extracted subcircuit, the small readers and the interpolations of
experiments/S6b_independent/s6b_independent_check.py, the replica voltage V* of experiments/S6d_independent/own_law.py,
the reader of the selections with my own array choice of experiments/S6f_independent/s6f_independent_check.py.
Project code: the forests and rows of src/pcm_acam/trees.py and the ngspice batch run of src/pcm_acam/spice_iv.py. All
netlists, the ladder and the statistics are written here.

    OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 experiments/S6e_independent/s6e_independent_check.py \
        --run results/S6e_<stamp>[_smoke] [--out FILE] [--cases N] [--inputs N] [--circuits N]

--cases N: cases whose sensitivities and currents are simulated again, all 16 levels, both drift factors (default 8, a
seeded choice that covers nodes, families and curvature exponents; all in a smoke run). --inputs N: inputs of the
current tables per simulated case (default 5 of 31, the two ends included). --circuits N: cases of checks.json whose
line tests R1e and R2e are simulated again (default all of them).

Parts:
  files          plan of the run against the frozen plan, hashes, files that must be there
  technology     sheet resistance of met1 and met3 in the technology file; width of the four lines in every drawn cell
  plan           pairs, cells and cases from the selections and the last sign-off round; layouts; extracted subcircuits
  sensitivities  own netlists: programming at P, reading at R, own switching points and input maps; shift of both bounds
                 for 1 mV on every line and for references at R + 1 K
  currents       own netlists: currents of the four lines with one bound stored and the other one open; in every stored
                 table the ground current equals the sum of the others
  rows           every number of the row statistics from the stored tables: own draw of rows and inputs, own ladder
  line_tests     R1e (5 mV against five times 1 mV) and R2e (two rows of 32 cells as one circuit)
  decision       every number and label of decision_s6e.json from the case files

Conventions of the protocol as read here, and those found from the stored numbers:
  - Pairs: every distinct pair of cells of the array choice, with its use whose larger budget over the limit (of the two
    cells, at the sign-off) is the largest.
  - Bound: input at which the gate of the pull-down is at the nominal switching voltage, counted from the ground of the
    cell; the match line stays at the nominal supply. The wells follow the rails of the cell. The data line is not moved
    by a drop.
  - V0 of the nonlinear read is that of the programmed level. An open lower bound holds 0.1 uS without drift and has V0 of
    the lowest level; an open upper bound holds 40 uS with the drift factor and has V0 of that conductance (S6c).
  - Branch supplies at the supply node: D / a for a linear read, V* of S6d for a nonlinear one.
  - Rows: random stream [seed, number of the data set, split]; one permutation of the rows of the forest: the first 40 are
    the rows, the next 40 their neighbours; then one permutation of the test inputs, the first 40. Cell = feature.
  - Ladder: sections from cell 0 on, the last one can be shorter; half a cell pitch between a strap and the next cell. The
    pitch is the cell width plus 0.70 um over the number of cells per tap column, floor((30 - 0.70) / W). Resistances at
    the temperature of the read.
  - Statistics over the constrained bounds of the 40 rows, both branches together, levels up to the last analog one; the
    current of a digital bound of level 15 is that of a stored one. Every statistic at both corners of the metal; the two
    rows of R2e at the typical one. The drop of ground and VDD is that of the currents of
    both rows. The current of a row is the mean ground current of the row alone. Section lengths of a data set end with the
    first one that holds a whole row. Change over the year: rms of the shift at one year minus that at t0.
  - Tracking: rms over the analog levels of the worse branch and drift factor. Largest section in um: cells times pitch.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import re
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "S6d_independent"))
from typical_pairs import typical_ids  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.spice_iv import run_netlist  # noqa: E402
from pcm_acam.trees import dataset_bundle  # noqa: E402


def _load(name: str, path: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


B = _load("s6b_independent_check", "S6b_independent/s6b_independent_check.py")
F = _load("s6f_independent_check", "S6f_independent/s6f_independent_check.py")
LAW = _load("own_law", "S6d_independent/own_law.py")
Missing, jload, sha = F.Missing, F.jload, F.sha

CONFIG = "experiments/S6e_config.json"
TECH = "third_party/sky130A_magic_tech_c9b68fa/sky130A.tech"
S5T_PLAN = "experiments/S5t_config.json"
LINES = ("sl_lo", "sl_hi", "gnd", "vdd")                       # order of the currents in the stored tables
MET = {"sl": "met3", "gnd": "met1", "vdd": "met1"}
SEED = [20261224, 6, 5]
# first-order temperature coefficients of the metal resistors of the public design kit, tnom 30 deg C (sky130_fd_pr, model
# file r+c: tc1rm1, tc1rm3); the file is not part of third_party
TC = {"met1": 3.179e-3, "met3": 3.424e-3}
# high-resistance corner of the same kit (res_high): sheet resistance (ohm per square) and loss of width (um)
HIGH = {"met1": (0.139, 0.0175), "met3": (0.0533, 0.0455)}
UNIT_UM = 0.005
G_LOWEST = 2.5                                                 # uS, lowest level: V0 of an open lower bound (S6c, S6g)
A_YEAR = B.YEAR_S
S5R = {"tt27": ["tt27", "tt27"], "ss27_m40_v162": ["ss27_v162", "ssm40_v162"], "ff27_85_v198": ["ff27_v198", "ff85_v198"]}
TOL = {"value": 1e-9, "shift_lsb": 3e-4, "shift_rel": 5e-3, "bound_lsb": 5e-4, "g_rel": 2e-5, "current_rel": 1e-3,
       "current_a": 2e-11, "kcl_rel": 2e-3, "circuit_rel": 5e-3, "circuit_mv": 2e-3}


def level_g(j):
    return 2.5 + 20.0 * np.asarray(j, float) / 15.0


class Adapter:
    """The interface that the subcircuit test of the S6b check writes into."""

    def __init__(self, t):
        self.t = t

    def same(self, part, what, where, stored, mine):
        return self.t.same(part, f"{where}: {what}", stored, mine)

    def num(self, part, what, where, stored, mine, tol, relative=False):
        return near(self.t, part, f"{where}: {what}", stored, mine, 0.0 if relative else tol, tol if relative else 0.0)

    def fail(self, part, what, where, stored=None, mine=None):
        return self.t.count(part, False, f"{where}: {what}", stored, mine)


def near(t, part, what, stored, mine, tol_abs, tol_rel=0.0):
    """Within tol_abs or tol_rel of our value."""
    try:
        s, m = float(stored), float(mine)
    except (TypeError, ValueError):
        return t.count(part, stored is None and mine is None, what, stored, mine)
    ok = math.isfinite(s) and math.isfinite(m) and abs(s - m) <= max(tol_abs, tol_rel * abs(m))
    t.count(part, ok, what, s, m)
    if ok:
        q = t.info.setdefault("largest deviation", {})
        q[part] = max(q.get(part, 0.0), abs(s - m))
    return ok


# ------------------------------------------------------------------------------------------------ technology
def drawn_lines(mag: Path) -> dict:
    """Smallest width (um) over the cell of the ground rail, the supply rail and the two met3 lines, and the pitch."""
    planes, labels, layer = {"met1": [], "met3": []}, {}, ""
    of = {"metal1": "met1", "viali": "met1", "via1": "met1", "metal3": "met3", "via2": "met3", "via3": "met3"}
    for ln in mag.read_text(encoding="utf-8").splitlines():
        if ln.startswith("<<"):
            layer = ln.strip("<> ").strip()
        elif ln.startswith("rect ") and layer in of:
            planes[of[layer]].append([int(v) for v in ln.split()[1:]])
        elif ln.startswith("rlabel "):
            f = ln.split()
            labels[f[-1]] = [int(v) for v in f[2:6]]
    x1 = max(r[2] for r in planes["met1"])
    cuts = {k: sorted({0, x1, *(v for r in p for v in (r[0], r[2]) if 0 < v < x1)}) for k, p in planes.items()}

    def width(plane, y):
        least = math.inf
        for a, b in zip(cuts[plane], cuts[plane][1:]):
            iv = sorted((r[1], r[3]) for r in planes[plane] if r[0] <= a and r[2] >= b)
            lo = hi = None
            for p, q in iv:                                     # union of the strips; the part that holds y
                if hi is None or p > hi:
                    if hi is not None and lo <= y <= hi:
                        break
                    lo, hi = p, q
                else:
                    hi = max(hi, q)
            least = min(least, hi - lo if hi is not None and lo <= y <= hi else 0)
        return least * UNIT_UM

    mid = {k: (labels[k][1] + labels[k][3]) / 2 for k in ("VGND", "VPWR", "SLLO", "SLHI")}
    return {"gnd": width("met1", mid["VGND"]), "vdd": width("met1", mid["VPWR"]), "sl_lo": width("met3", mid["SLLO"]),
            "sl_hi": width("met3", mid["SLHI"]), "pitch": x1 * UNIT_UM}


def check_technology(t, cfg: dict, plan: dict) -> None:
    p = "technology"
    text = (ROOT / TECH).read_text(encoding="utf-8", errors="replace")
    sheet = {f"met{n}": float(v) / 1000.0 for n, v in re.findall(r"^\s*resist\s+\(allm(\d)\)/metal\d\s+([0-9.]+)", text, re.M)}
    for k, e in cfg["lines"].items():
        t.same(p, f"{k}: metal of the line in the drawn cells", e["metal"], MET[k])
        t.num(p, f"{k}: sheet resistance of {e['metal']} (ohm per square)", e["typical"]["ohm_per_sq"], sheet[e["metal"]])
        t.num(p, f"{k}: sheet resistance of {e['metal']} at the high corner (ohm per square)", e["high"]["ohm_per_sq"], HIGH[e["metal"]][0])
        t.num(p, f"{k}: temperature coefficient of {e['metal']} (1/K)", e["tc_per_k"], TC[e["metal"]])
    t.num(p, "reference temperature of the coefficients (deg C)", cfg["tref_c"], 30.0)
    seen = {}
    for c in plan["cells"].values():
        d = drawn_lines(ROOT / c["layout"])
        for k, w in d.items():
            if k == "pitch":
                t.num(p, f"{c['name']}: pitch of the cell (um)", c["w_um"], w)
            else:
                e = cfg["lines"][k.split("_")[0]]
                t.num(p, f"{c['name']}: drawn width of the line {k} (um)", e["typical"]["width_um"], w)
                t.num(p, f"{c['name']}: width of the line {k} at the high corner (um)", e["high"]["width_um"], w - HIGH[e["metal"]][1])
                seen.setdefault(k, set()).add(round(w, 4))
    t.info["technology"] = {"sheet resistance": {k: sheet[k] for k in ("met1", "met2", "met3", "met4")},
                            "drawn widths (um)": {k: sorted(v) for k, v in seen.items()}}


# ------------------------------------------------------------------------------------------------ plan
def last_signoff(run: str) -> list:
    f = sorted((ROOT / run).glob("confirm_r*.json"), key=lambda q: int(q.stem.split("_r")[1]))
    if not f:
        raise Missing(f"sign-off record of {run}")
    return jload(f[-1])["rows"]


PAIRS = {"rule": "all"}


def derive_pairs(t, run: str, ar, sizes: dict, conditions: dict) -> dict:
    """Distinct pairs of cells of the array choice, each with its use of the largest budget over the limit and the
    conditions at which its cells are read. {(U, M): record}"""
    s = F.Selection(run, ar, sizes, 0.8)
    pairs = F.compare_choices(_Quiet(t, "plan"), s, s.choices(2 ** 8 * 8 * F.FF_UM2))
    slots = {}
    for r in last_signoff(run):
        for x in r["slots"]:
            slots.setdefault((r["scenario"], x, r["ks"]), []).append(r)
    uses = {}
    kept = typical_ids(ROOT / run) if PAIRS["rule"] == "typical" else None  # one pair per scenario, target and baseline node
    for (scn, g, u, m), (ku, km, _) in pairs.items():
        if kept is not None and (scn, g, u, m) not in kept:
            continue
        rows = []
        for ks, slot in ((ku, f"{g} U {u}"), (km, f"{g} M {u}>{m}")):
            r = slots.get((scn, slot, ks), [])
            if len(r) != 1:
                raise Missing(f"one sign-off row for {scn} {slot} (found {len(r)})")
            rows.append(r[0])
        t.same("plan", f"{run} {scn} {g} {u}>{m}: one error column for both cells", rows[0]["col"], rows[1]["col"])
        uses.setdefault((ku, km), []).append(((scn, g, u, m), rows))
    out = {}
    for (ku, km), us in uses.items():
        key = {"larger of the two cells": lambda x: max(r["budget_sys_over_L"] for r in x[1]),
               "baseline": lambda x: x[1][0]["budget_sys_over_L"], "co-design cell": lambda x: x[1][1]["budget_sys_over_L"]}
        best = {n: max(us, key=f)[0] for n, f in key.items()}
        (scn, g, u, m), rows = max(us, key=key["larger of the two cells"])
        col = rows[0]["col"]
        read, top = B.read_of_col(col), B.top_of_col(col)
        rec = {"scenario": scn, "group": g, "U_node": u, "M_node": m, "U": ku, "M": km, "r_cell": ar.of(km) / ar.of(ku),
               "col": col, "uses": len(us), "cases": {}, "best": best}
        for fam, ks, r in (("U", ku, rows[0]), ("M", km, rows[1])):
            at = {"signoff": tuple(r["pair"].split(">")), **{k: tuple(v) for k, v in conditions.items()}}
            rec["cases"][fam] = {c: (ks, v, tuple(read) if read else None, top) for c, v in at.items()}
        out[(ku, km)] = rec
    return out


def twin(ks: str, layouts: list, first: str, stored):
    """The stored layout with its record, if it is a clean layout of the same cell in a listed run and draws the same as
    the first one."""
    drawing = lambda f: [ln for ln in (ROOT / f).read_text(encoding="utf-8").splitlines() if not ln.startswith("timestamp ")]
    for run in layouts:
        for c in B.read_json(ROOT / run / "cells.json")["cells"]:
            f = f"{run}/cells/{c['name']}/{c['name']}.mag"
            if f == stored and B.parse_ks(c["cell"]) == B.parse_ks(ks) and c.get("clean") is True and drawing(f) == drawing(first):
                return f, c
    return None


def case_text(key: tuple) -> str:
    """Name of a case without its cell; a linear read has no name in the protocol."""
    _, pair, read, top = key
    return "_".join(pair) + (f"_v{read[0]:g}_b{read[1]:+g}" if read else "_*") + f"_L{top}"


class _Quiet:
    """Sends every comparison of a borrowed function to one part."""

    def __init__(self, t, part):
        self.t, self.p = t, part

    def same(self, p, what, s, m):
        return self.t.same(self.p, what, s, m)

    def num(self, p, what, s, m, *a, **k):
        return self.t.num(self.p, what, s, m, *a, **k)

    def count(self, p, ok, what, s=None, m=None):
        return self.t.count(self.p, ok, what, s, m)


def check_plan(t, run: Path, plan: dict, cfg: dict, smoke: bool) -> None:
    p = "plan"
    s5t = jload(ROOT / S5T_PLAN)
    sizes = F.X.read_datasets(ROOT / s5t["e6_overhead"])
    layouts = list(dict.fromkeys([*cfg["layouts"], *(f"{r}/sel" for r in plan["sources"])]))
    ar = F.Areas(layouts)
    name_of, case_of, want = {}, {}, {}
    for c in plan["cases"]:
        k = (c["ks"], tuple(c["pair"]), tuple(c["read"]) if c["read"] else None, c["top"])
        t.same(p, f"{c['name']}: case listed once", k in case_of, False)
        case_of[k] = c["name"]
    chosen = {}
    for src, stored in plan["sources"].items():
        mine = derive_pairs(t, src, ar, sizes, cfg["conditions"])
        have = {(r["U"], r["M"]): r for r in stored}
        t.same(p, f"{src}: every pair listed once", len(have), len(stored))
        t.same(p, f"{src}: number of distinct pairs", len(have), len(mine))
        in_smoke = [(stored[i]["U"], stored[i]["M"]) for i in cfg["smoke"]["pairs"]]
        for k, m in mine.items():
            r, w = have.get(k), f"{src} {k[0]} > {k[1]}"
            if r is None:
                t.count(p, False, f"{w}: pair of the array choice", None, "expected")
                continue
            t.same(p, f"{w}: entries", sorted(r), sorted(set(m) - {"best"}))
            use = (r["scenario"], r["group"], r["U_node"], r["M_node"])
            fit = [n for n, v in m["best"].items() if v == use]
            chosen.setdefault("uses of a pair", []).append(fit)
            t.count(p, "larger of the two cells" in fit, f"{w}: use with the largest budget", use, m["best"]["larger of the two cells"])
            for q in ("col", "uses"):
                t.same(p, f"{w}: {q}", r.get(q), m[q])
            t.num(p, f"{w}: cell ratio", r.get("r_cell"), m["r_cell"])
            for fam in "UM":
                names = (r.get("cases") or {}).get(fam) or {}
                t.same(p, f"{w}: conditions of {fam}", sorted(names), sorted(m["cases"][fam]))
                for c, key in m["cases"][fam].items():
                    nm = str(names.get(c))
                    cell, tail = nm.split("_", 1)[0], nm.split("_", 1)[-1]
                    pat = re.escape(case_text(key)).replace(r"\*", ".+")
                    t.same(p, f"{w}: name of the case of {fam} at {c}", bool(re.fullmatch(pat, tail)), True)
                    name_of.setdefault(key[0], set()).add(cell)
                    t.same(p, f"{w}: one name for the case of {fam} at {c}", want.setdefault(key, nm), nm)
                    if not smoke or (k in in_smoke and c in cfg["smoke"]["conditions"]):
                        t.same(p, f"{w}: case of {fam} at {c} in the plan", case_of.get(key), nm)
    n = chosen.get("uses of a pair", [])
    t.info["choice of the use of a pair: pairs that each reading explains"] = {
        q: sum(q in x for x in n) for q in ("larger of the two cells", "baseline", "co-design cell")} | {"pairs": len(n)}
    t.same(p, "one name per cell", [k for k, v in name_of.items() if len(v) != 1], [])
    t.same(p, "one cell per name", len({n for v in name_of.values() for n in v}), len(name_of))
    if smoke:
        full = {(stored[i][f], c) for stored in plan["sources"].values() for i in cfg["smoke"]["pairs"] for f in "UM"
                for c in cfg["smoke"]["conditions"]}
        t.same(p, "cases of the smoke plan", len(plan["cases"]), len(full))
    else:
        t.same(p, "cases of the plan", len(plan["cases"]), len(want))
        t.same(p, "cells of the plan", sorted(plan["cells"]), sorted({k[0] for k in want}))
    a = ((A_YEAR + B.T0_S) / B.T0_S) ** -B.NU
    for c in plan["cases"]:
        k = (c["ks"], tuple(c["pair"]), tuple(c["read"]) if c["read"] else None, c["top"])
        w = c["name"]
        t.same(p, f"{w}: case of a pair of a source", want.get(k), w)
        t.num(p, f"{w}: drift factor of one year", c["a_1y"], a)
        t.same(p, f"{w}: cell in the plan", k[0] in plan["cells"], True)
        t.same(p, f"{w}: cell of the name", w.split("_", 1)[0], (plan["cells"].get(k[0]) or {}).get("name"))
        t.same(p, f"{w}: entries", sorted(c), sorted(("name", "ks", "pair", "read", "top", "a_1y")))
    for ks, c in plan["cells"].items():
        path, rec = B.layout_of(ks, layouts, {})
        if rec is None:
            t.count(p, False, f"{ks}: clean layout", c.get("layout"), None)
            continue
        if c.get("layout") != path:                              # a second drawing of the cell, equal but for its time stamp
            other = twin(ks, layouts, path, c.get("layout"))
            if other is not None:
                path, rec = other
        key = B.parse_ks(ks)
        t.same(p, f"{ks}: layout", c.get("layout"), path)
        t.same(p, f"{ks}: hash of the layout", c.get("sha256"), sha(ROOT / path))
        t.same(p, f"{ks}: layout used by the extraction", sha(run / "pex" / c["name"] / Path(path).name), c.get("sha256"))
        for q, v in (("node", key["node"]), ("d", key["d"]), ("key", ks), ("subname", f"cellmm_{c['name']}"),
                     ("subname_plain", f"cell_{c['name']}")):
            t.same(p, f"{ks}: {q}", c.get(q), v)
        for q, v in (("w_um", rec["w_nm"] / 1000.0), ("h_um", rec["h_nm"] / 1000.0), ("area_um2", rec["area_um2"])):
            t.num(p, f"{ks}: {q}", c.get(q), v)
        left = sorted(set(c) - {"name", "key", "node", "d", "sizes", "subname", "subname_plain", "sha256", "layout",
                                "w_um", "h_um", "area_um2"})
        t.same(p, f"{ks}: entries without a counterpart", left, [])
        dev = rec["drawn"]["devices"]
        drawn = {r: {"w": dev[d]["w_drawn"] / 1000.0, "l": dev[d]["l_design"] / 1000.0, "fingers": dev[d]["fingers"]}
                 for r, d in B.DRAWN_OF_ROLE.items()}
        for r, d in B.DRAWN_OF_ROLE.items():
            s = c["sizes"].get(r, {})
            fits = [abs(s.get("w", 0) - dev[d][q] / 1000.0) <= 1e-9 for q in ("w_design", "w_drawn")]
            t.same(p, f"{ks} {r}: width of the device (design or drawn)", any(fits), True)
            t.num(p, f"{ks} {r}: length of the device", s.get("l"), drawn[r]["l"])
            t.same(p, f"{ks} {r}: fingers", s.get("fingers"), drawn[r]["fingers"])
        B.check_subcircuits(Adapter(t), run, c, drawn)
    for f, h in plan["inputs"].items():
        t.same("files", f"hash of the input {f}", h, sha(ROOT / f))
    t.same(p, "entries of the plan", sorted(plan), sorted(("cells", "cases", "sources", "inputs")))


# ------------------------------------------------------------------------------------------------ circuits
class Bench:
    """Own netlists of the extracted nominal cell of one case."""

    def __init__(self, run: Path, cell: dict, case: dict, cfg: dict):
        n = cell["name"]
        self.sub = (run / "pex" / n / f"{n}_sub.spice").resolve()
        if not self.sub.exists():
            raise Missing(f"extracted subcircuit of {n}")
        self.name, self.cell, self.case, self.cfg = cell["subname_plain"], cell, case, cfg
        self.d, self.remap = cell["d"], cell["node"] == "dac_remap"
        self.read = tuple(case["read"]) if case["read"] else None
        s = cell["sizes"]
        self.i_sw = {"lo": B.I_UNIT * s["pd_lo"]["w"] / s["pd_lo"]["l"], "up": B.I_UNIT * s["pd_up"]["w"] / s["pd_up"]["l"]}
        self.P, self.R = (B.parse_tag(x) for x in case["pair"])
        self.ref_p, self.ref_r = self.references(self.P), self.references(self.R)
        self.program()

    def head(self, title: str, at: tuple) -> list:
        lib = B.MODELS / f"sky130_subset_{at[0]}.lib.spice"
        if not lib.exists():
            raise Missing(f"device models of the corner {at[0]}")
        return [f"* {title}", f'.include "{lib}"', f'.include "{self.sub}"', f".temp {at[1]:g}", B.SPICE_OPTIONS, "vs s 0 0"]

    @staticmethod
    def solve(net: list, sweep: str) -> dict:
        return run_netlist("\n".join([*net, f".dc vs {sweep}", ".end"]) + "\n")

    def x(self, tag: str, dl: str, ml: str, g: str, v: str, x: str, y: str, z: str, lo: str, hi: str, pw=None) -> str:
        """The wells are tied to the rails of the cell; pw: another node for the p-well."""
        return f"xc{tag} {dl} {ml} {g} {v} {v} {pw or g} {x} {y} {z} {lo} {hi} {self.name}"

    # ---- gate voltages at which the pull-downs carry their switching current, match line at the supply
    def trip(self, at: tuple, ground: float = 0.0, well: str = None) -> dict:
        vdd = at[2]
        net = self.head("switching points", at) + [
            f"vdd v 0 {vdd:.12g}", f"vg g 0 {ground:.12g}", f"va ma 0 {vdd:.12g}", f"vb mb 0 {vdd:.12g}",
            self.x("a", "0", "ma", "g", "v", "s", "v", "za", "0", "0", pw=well),
            self.x("b", "0", "mb", "g", "v", "0", "v", "s", "0", "0", pw=well)]
        r, out = self.solve(net, f"0 {vdd:.12g} 0.0005"), {}
        for k, src in (("lo", "i(va)"), ("up", "i(vb)")):
            i = -r[src]
            out[k] = B.first_crossing(r["v(s)"], np.log(np.maximum(i - i[0], 1e-18)), math.log(self.i_sw[k]))
        return out

    # ---- references: switching points and input map of the nominal cell
    def references(self, at: tuple) -> dict:
        vdd, out = at[2], {"at": at, **self.trip(at)}
        net = self.head("input of the inverter", at) + [f"vdd v 0 {vdd:.12g}", f"vc mc 0 {vdd:.12g}",
                                                        self.x("c", "0", "mc", "0", "v", "0", "s", "zc", "0", "0")]
        r = self.solve(net, f"0 {vdd:.12g} 0.0005")
        out["y"] = B.first_crossing(r["v(s)"], r["v(zc)"], out["up"])
        net = self.head("input map", at) + [f"vdd v 0 {vdd:.12g}", self.x("n", "s", "0", "0", "v", "x", "y", "z", "0", "0"),
                                            f"vx x 0 {out['lo']:.12g}", f"vy y 0 {out['y']:.12g}"]
        r = self.solve(net, f"0 {vdd:.12g} 0.0005")
        out["map"] = (r["v(s)"], -r["i(vx)"])
        return out

    def dl_of(self, ref: dict, g_us: float, m: float) -> float:
        """Data-line voltage that the map of `ref` gives for the input of conductance g_us."""
        return B.gate_at(*ref["map"], m * g_us * 1e-6 * self.d)

    def lsb_of(self, ref: dict, v: float, m: float) -> float:
        i = math.exp(float(np.interp(v, ref["map"][0], np.log(np.maximum(ref["map"][1], 1e-16)))))
        return 15.0 * (i / (m * self.d) - B.G_LO) / (B.G_HI - B.G_LO)

    # ---- programming at P: current of the divider at D of every level with the nodes at their switching points
    def program(self) -> None:
        r = self.ref_p
        net = self.head("programming", r["at"]) + [f"vdd v 0 {r['at'][2]:.12g}"]
        for j in range(16):
            net += [f"vd{j} d{j} 0 {self.dl_of(r, 2.5 + j * 20.0 / 15.0, 1.0):.12g}", f"vx{j} x{j} 0 {r['lo']:.12g}",
                    f"vy{j} y{j} 0 {r['y']:.12g}", self.x(str(j), f"d{j}", "0", "0", "v", f"x{j}", f"y{j}", f"z{j}", "0", "0")]
        v = self.solve(net, "0 1 1")
        self.g = {b: np.array([-v[f"i(v{n}{j})"][0] for j in range(16)]) / self.d * 1e6 for b, n in (("lo", "x"), ("up", "y"))}

    # ---- read; level_g: conductance (uS) that sets V0 of the nonlinear read, that of the programmed level
    v0_drift = False                                             # other reading: V0 of the drifted conductance

    def v0_of(self, level_g: float, drift: float) -> float:
        g = max(level_g * drift if self.v0_drift else level_g, G_LOWEST)
        return self.read[0] * (g / 12.5) ** self.read[1]

    def curve(self, level_g: float, v: float, drift: float) -> float:
        """Current at v over that at D."""
        if self.read is None:
            return v / self.d
        v0 = self.v0_of(level_g, drift)
        return math.sinh(v / v0) / math.sinh(self.d / v0)

    def pcm(self, tag: str, a: str, b: str, g_us: float, drift: float, level_g: float) -> str:
        """Current of a device of chord conductance g_us (uS) at D, times the drift factor."""
        g = drift * g_us * 1e-6
        if self.read is None:
            return f"b{tag} {a} {b} i={g:.12g}*v({a},{b})"
        v0 = self.v0_of(level_g, drift)
        return f"b{tag} {a} {b} i={g * self.d / math.sinh(self.d / v0):.12g}*sinh(v({a},{b})/{v0:.12g})"

    def supply(self, ref: dict, a: float) -> dict:
        if self.remap:
            v = self.d
        elif self.read is None:
            v = self.d / a
        else:
            v = LAW.v_star(self.d, a, self.read[0])
        return {"lo": ref["lo"] + v, "up": ref["y"] + v}

    def bounds(self, states: list, a: float, half: float = 6e-3, step: float = 1e-4) -> list:
        """Both bounds (LSB, minus the level) for every state: (drops in V, references, p-well, criterion)."""
        m = a if self.remap else 1.0
        vdd, out = self.R[2], []
        n = int(round(2 * half / step)) + 1
        mid = []                                                 # middle of the window: divider at the current of the PCM
        for j in range(16):
            i = a * self.g["lo"][j] * 1e-6 * self.d * self.curve(float(level_g(j)), self.supply(self.ref_r, a)["lo"] - self.ref_r["lo"], a)
            mid.append(B.gate_at(*self.ref_r["map"], i))
        for st in states:
            drop, ref = st["drop"], st.get("ref", self.ref_r)
            up = self.supply(ref, a)
            dg = drop.get("gnd", 0.0)
            net = self.head("bounds", self.R) + [
                f"vg g 0 {dg:.12g}", f"vdd v 0 {vdd - drop.get('vdd', 0.0):.12g}", f"vlo lo 0 {up['lo'] - drop.get('sl_lo', 0.0):.12g}",
                f"vhi hi 0 {up['up'] - drop.get('sl_hi', 0.0):.12g}"]
            for j in range(16):
                net += [f"vo{j} d{j} e{j} {mid[j] - half:.12g}", f"ee{j} e{j} 0 s 0 {2 * half:.12g}",
                        f"vm{j} m{j} 0 {vdd:.12g}",
                        self.x(str(j), f"d{j}", f"m{j}", "g", "v", f"x{j}", f"y{j}", f"z{j}", "lo", "hi", pw=st.get("well")),
                        self.pcm(f"l{j}", "lo", f"x{j}", self.g["lo"][j], a, float(level_g(j))),
                        self.pcm(f"h{j}", "hi", f"y{j}", self.g["up"][j], a, float(level_g(j)))]
            v = self.solve(net, f"0 1 {1.0 / (n - 1):.12g}")
            res = {}
            trip = self.trip(self.R, dg, st.get("well")) if st.get("current") else \
                {b: self.ref_r[b] + dg for b in ("lo", "up")}
            for b, node in (("lo", "x"), ("up", "z")):
                e = []
                for j in range(16):
                    at = B.first_crossing(v["v(s)"], v[f"v({node}{j})"], trip[b])
                    e.append(self.lsb_of(ref, mid[j] - half + 2 * half * at, m) - j if math.isfinite(at) else math.nan)
                res[b] = np.array(e)
            out.append(res)
        return out

    def shifts(self, a: float, volt: float = 1e-3, lines=LINES, tracking: float = None, **more) -> dict:
        half = 6e-3 + 1.5 * abs(volt)
        st = [{"drop": {}, **more}] + [{"drop": {k: volt}, **more} for k in lines]
        names = ["bound", *lines]
        if tracking is not None:
            at = (self.R[0], self.R[1] + tracking, self.R[2])
            st.append({"drop": {}, "ref": self.references(at)})
            names.append("tracking")
        r = self.bounds(st, a, half)
        return {"bound": r[0], **{k: {b: x[b] - r[0][b] for b in ("lo", "up")} for k, x in zip(names[1:], r[1:])}}

    # ---- currents, match line at ground
    def devices(self, l, u, a: float) -> tuple:
        """(conductance, drift factor, conductance that sets V0) of the two devices; None: the bound is open. An open lower
        bound does not drift and has V0 of the lowest level, an open upper one drifts and has V0 of its own state."""
        o = self.cfg["open_us"]
        lo = (o["lower"], 1.0, G_LOWEST) if l is None else (float(self.g["lo"][l]), a, float(level_g(l)))
        up = (o["upper"], a, o["upper"]) if u is None else (float(self.g["up"][u]), a, float(level_g(u)))
        return lo, up

    def currents(self, combos: list, xs: list, a: float) -> np.ndarray:
        """(combinations, inputs, 4) in A: out of SL_lo, SL_hi, into ground, out of VDD."""
        m, up, vdd = (a if self.remap else 1.0), self.supply(self.ref_r, a), self.R[2]
        net = self.head("currents", self.R)
        for i, x in enumerate(xs):
            net.append(f"vd{i} d{i} 0 {self.dl_of(self.ref_r, 2.5 + 20.0 * x, m):.12g}")
        for q, (l, u) in enumerate(combos):
            lo, hi = self.devices(l, u, a)
            for i in range(len(xs)):
                k = f"{q}_{i}"
                net += [f"vg{k} g{k} 0 0", f"vv{k} v{k} 0 {vdd:.12g}", f"vl{k} l{k} 0 {up['lo']:.12g}", f"vh{k} h{k} 0 {up['up']:.12g}",
                        self.x(k, f"d{i}", "0", f"g{k}", f"v{k}", f"x{k}", f"y{k}", f"z{k}", f"l{k}", f"h{k}"),
                        self.pcm(f"l{k}", f"l{k}", f"x{k}", *lo), self.pcm(f"h{k}", f"h{k}", f"y{k}", *hi)]
        v = self.solve(net, "0 1 1")
        sign = {"l": -1, "h": -1, "g": 1, "v": -1}
        return np.array([[[sign[n] * v[f"i(v{n}{q}_{i})"][0] for n in "lhgv"] for i in range(len(xs))] for q in range(len(combos))])

    # ---- two mirrored rows as one circuit
    def two_rows(self, lo, up, x, res: dict, a: float) -> dict:
        """lo, up: levels (2, cells), -1 for an open bound; res: ohm per cell pitch of the lines. Drops (V) per line."""
        n, s, vdd = lo.shape[1], self.supply(self.ref_r, a), self.R[2]
        m = a if self.remap else 1.0
        net = self.head("two rows", self.R)
        lines = {"a0": ("sl_lo", s["lo"]), "b0": ("sl_hi", s["up"]), "a1": ("sl_lo", s["lo"]), "b1": ("sl_hi", s["up"]),
                 "g": ("gnd", 0.0), "p": ("vdd", vdd)}
        for k, (kind, v) in lines.items():
            net.append(f"v{k} t{k} 0 {v:.12g}")
            for i in range(n + 1):
                left = f"t{k}" if i == 0 else f"{k}_{i - 1}"
                right = f"t{k}" if i == n else f"{k}_{i}"
                net.append(f"r{k}_{i} {left} {right} {res[kind] * (0.5 if i in (0, n) else 1.0):.12g}")
        for i in range(n):
            net.append(f"vd{i} d{i} 0 {self.dl_of(self.ref_r, 2.5 + 20.0 * float(x[i]), m):.12g}")
            for r in (0, 1):
                l, u = (None if v < 0 else int(v) for v in (lo[r, i], up[r, i]))
                one, two = self.devices(l, u, a)
                k = f"{r}_{i}"
                net += [self.x(k, f"d{i}", "0", f"g_{i}", f"p_{i}", f"x{k}", f"y{k}", f"z{k}", f"a{r}_{i}", f"b{r}_{i}"),
                        self.pcm(f"l{k}", f"a{r}_{i}", f"x{k}", *one), self.pcm(f"h{k}", f"b{r}_{i}", f"y{k}", *two)]
        v = self.solve(net, "0 1 1")
        return {k: np.array([abs(v[f"v({k}_{i})"][0] - lines[k][1]) for i in range(n)]) for k in lines}


# ------------------------------------------------------------------------------------------------ rows
class Rows:
    """The rows and inputs of the statistics, and the ladder."""

    def __init__(self, cfg: dict):
        self.cfg, s = cfg, cfg["row_sample"]
        self.sets = {}
        for n, ds in enumerate(s["datasets"]):
            for sp in s["splits"]:
                b = dataset_bundle(ds, sp)
                x, r = b["x_te"], b["rows"]
                rng = np.random.default_rng([s["seed"], n, sp])
                p = rng.permutation(r.row_ncons.size)
                pick = rng.permutation(x.shape[0])[:s["inputs"]]
                lev = np.round(np.clip(r.cons_thr, 0.0, 1.0) * 15).astype(int)
                tab = []
                for part in (p[:s["rows"]], p[s["rows"]:2 * s["rows"]]):
                    t = np.full((2, len(part), x.shape[1]), -1)
                    for q, row in enumerate(part):
                        c = slice(r.row_start[row], r.row_start[row] + r.row_ncons[row])
                        t[r.cons_kind[c], q, r.cons_feat[c]] = lev[c]
                    tab.append(t)
                self.sets[(ds, sp)] = (x[pick], tab[0], tab[1])

    def pitch(self, w_um: float) -> float:
        """Length of a line per cell (um): the cell and its share of a tap column."""
        tap = self.cfg["tap_rule_um"]
        return w_um + tap["column"] / max(1, int((tap["pitch"] - tap["column"]) / w_um + 1e-9))

    def res(self, w_um: float, temp: float, metal: str = "typical") -> dict:
        """Resistance (ohm) per cell of every line at the temperature of the read, at a corner of the metal."""
        e = self.cfg["lines"]
        r = {k: e[k][metal]["ohm_per_sq"] * (1.0 + e[k]["tc_per_k"] * (temp - self.cfg["tref_c"])) * self.pitch(w_um)
             / e[k][metal]["width_um"] for k in e}
        return {"sl_lo": r["sl"], "sl_hi": r["sl"], "gnd": r["gnd"], "vdd": r["vdd"]}

    def spans(self, cells: int) -> list:
        s = self.cfg["straps_cells"]
        k = next((i for i, v in enumerate(s) if v >= cells), len(s) - 1)
        return s[:k + 1]

    @staticmethod
    def ladder(n: int) -> np.ndarray:
        """Drop at a cell per ampere at another one, for 1 ohm per pitch: nodes 1..n between two straps, half a pitch from
        a strap to the first and the last cell; solved from the node equations."""
        g = np.zeros((n, n))
        for i in range(n):
            g[i, i] = (2.0 if i == 0 else 1.0) + (2.0 if i == n - 1 else 1.0)
            if i:
                g[i, i - 1] = g[i - 1, i] = -1.0
        return np.linalg.solve(g, np.eye(n))

    @staticmethod
    def currents(i_a: np.ndarray, grid: np.ndarray, levels: np.ndarray, x: np.ndarray) -> np.ndarray:
        """(rows, inputs, cells, 4): a cell with both bounds by superposition of the two tables."""
        k = np.clip(np.searchsorted(grid, x, side="right") - 1, 0, len(grid) - 2)
        f = ((x - grid[k]) / (grid[k + 1] - grid[k]))[..., None]
        at = i_a[:, k] * (1.0 - f) + i_a[:, k + 1] * f                          # (33, inputs, cells, 4)
        c = np.arange(x.shape[1])[None, :]
        lo = np.where(levels[0] >= 0, levels[0], 32)
        up = np.where(levels[1] >= 0, 16 + levels[1], 32)
        return (at[lo, :, c] + at[up, :, c]).transpose(0, 2, 1, 3) - at[32][None]

    def drops(self, i1: np.ndarray, i2: np.ndarray, span: int, res: dict) -> np.ndarray:
        cur = np.concatenate([i1[..., :2], i1[..., 2:] + i2[..., 2:]], axis=-1)
        out = np.empty_like(cur)
        for a in range(0, cur.shape[2], span):
            b = min(a + span, cur.shape[2])
            out[:, :, a:b] = np.einsum("ij,rnjk->rnik", self.ladder(b - a), cur[:, :, a:b])
        return out * np.array([res[k] for k in LINES])

    def tables(self, dr: dict) -> tuple:
        """Currents (A), their inputs, and the shifts (LSB per mV) of one drift factor of a case file."""
        sh = {k: np.array([dr["sens"]["shift_lsb"][k][b] for b in ("lo", "up")], float) / (self.cfg["steps"]["line_v"] * 1e3)
              for k in LINES}
        return np.array(dr["currents"]["i_a"], float), np.array(dr["currents"]["x"], float), sh

    def statistics(self, tabs: dict, res: dict, top: int) -> dict:
        """The row records of a case, {drift factor: {data set: record}}, from its tables (the first one is t0)."""
        out = {k: {} for k in tabs}
        first = next(iter(tabs))
        for ds in self.cfg["row_sample"]["datasets"]:
            cur = {}
            for k, (i_a, grid, _) in tabs.items():
                cur[k] = []
                for sp in self.cfg["row_sample"]["splits"]:
                    x, a, b = self.sets[(ds, sp)]
                    cur[k].append((self.currents(i_a, grid, a, x), self.currents(i_a, grid, b, x), a))
            cells = x.shape[1]
            for k in tabs:
                out[k][ds] = {"cells": cells, "spans": {}, "row_current_ua": float(np.mean(np.concatenate(
                    [c[0][..., 2].sum(axis=2) for c in cur[k]])) * 1e6)}
            for span in self.spans(cells):
                at0 = None
                for k, (_, _, sh) in tabs.items():
                    parts, gnd = [], 0.0
                    for i1, i2, lev in cur[k]:
                        mv = 1e3 * self.drops(i1, i2, span, res)
                        gnd = max(gnd, float(mv[..., 2].max()))
                        for br in (0, 1):
                            r, c = np.nonzero((lev[br] >= 0) & (lev[br] <= top))
                            j = lev[br][r, c]
                            parts.append(sum(mv[r, :, c, q] * sh[ln][br, j][:, None] for q, ln in enumerate(LINES)))
                    v = np.concatenate(parts)                                  # (bounds, inputs)
                    at0 = v if k == first else at0
                    out[k][ds]["spans"][str(span)] = {
                        "n": int(v.size), "largest": float(np.abs(v).max()), "gnd_mv": gnd, "rms_lsb": rms(v),
                        "rms_input_lsb": rms(v - v.mean(axis=1, keepdims=True)), "rms_year_lsb": rms(v - at0)}
        return out


def rms(v) -> float:
    return float(np.sqrt(np.mean(np.asarray(v) ** 2)))


# ------------------------------------------------------------------------------------------------ case files
def check_case(t, run: Path, plan: dict, c: dict, cfg: dict, rows: Rows) -> dict:
    """Shape of a case file, the relations inside its tables, and its row statistics."""
    f = jload(run / "cases" / f"{c['name']}.json")
    nm = c["name"]
    t.same("files", f"{nm}: entries", sorted(set(f) - {"elapsed_s"}), ["case", "drift", "g_hi_us", "g_lo_us"])
    t.tree("files", f"{nm}: case of the plan", f["case"], c)
    t.same("files", f"{nm}: drift factors", sorted(f["drift"]), sorted(cfg["drift"]))
    for j in range(16):
        t.num("currents", f"{nm}: lower conductance of level {j} (uS)", f["g_lo_us"][j], level_g(j), 1e-9)
    want = {k: {} for k in cfg["drift"]}
    for metal in cfg["metals"]:
        res = rows.res(plan["cells"][c["ks"]]["w_um"], B.parse_tag(c["pair"][1])[1], metal)
        for k, v in rows.statistics({k: rows.tables(f["drift"][k]) for k in cfg["drift"]}, res, c["top"]).items():
            want[k][metal] = v
    for k in cfg["drift"]:
        d = f["drift"][k]
        t.num("files", f"{nm} {k}: drift factor", d["a"], 1.0 if k == "t0" else c["a_1y"])
        t.same("files", f"{nm} {k}: entries", sorted(d), ["a", "currents", "rows", "sens"])
        i = np.array(d["currents"]["i_a"], float)
        x = np.array(d["currents"]["x"], float)
        n = cfg["input_grid"]
        t.same("currents", f"{nm} {k}: size of the table", list(i.shape), [33, n, 4])
        t.same("currents", f"{nm} {k}: inputs", bool(np.allclose(x, np.linspace(0, 1, n), atol=1e-12)), True)
        gap = np.abs(i[..., 2] - i[..., 0] - i[..., 1] - i[..., 3])
        bad = np.argwhere(gap > TOL["kcl_rel"] * i[..., 2] + TOL["current_a"])
        t.count("currents", len(bad) == 0, f"{nm} {k}: ground current equals the sum of the others (first of {len(bad)}: "
                f"{bad[0].tolist() if len(bad) else None})", float(gap.max()), 0.0)
        t.part("currents")["compared"] += gap.size - 1
        t.same("currents", f"{nm} {k}: no current flows back", bool(np.all(i > -TOL["current_a"])), True)
        t.tree("rows", f"{nm} {k}", d["rows"], want[k], 1e-8, 1e-6)
    return f


def simulate(t, run: Path, plan: dict, c: dict, f: dict, cfg: dict, n_inputs: int, rows: Rows, rng) -> dict:
    nm = c["name"]
    cell = plan["cells"][c["ks"]]
    b = Bench(run, cell, c, cfg)
    for q, br in (("g_lo_us", "lo"), ("g_hi_us", "up")):
        for j in range(16):
            near(t, "sensitivities", f"{nm}: {br} conductance of level {j} (uS)", f[q][j], b.g[br][j], 0.0, TOL["g_rel"])
    volt, dk = cfg["steps"]["line_v"], cfg["steps"]["tracking_k"]
    info, tabs, own = {"case": nm}, {}, {}
    grid = np.linspace(0, 1, cfg["input_grid"])
    pick = sorted({0, len(grid) - 1, *rng.choice(np.arange(1, len(grid) - 1), max(0, n_inputs - 2), replace=False).tolist()})
    combos = [(j, None) for j in range(16)] + [(None, j) for j in range(16)] + [(None, None)]
    for k in cfg["drift"]:
        a, d = f["drift"][k]["a"], f["drift"][k]
        mine = b.shifts(a, volt, tracking=dk)
        cur = b.currents(combos, [float(grid[i]) for i in pick], a)
        st = np.array(d["currents"]["i_a"], float)[:, pick]
        for br in ("lo", "up"):
            for j in range(16):
                s, e = d["sens"]["bound_lsb"][br][j], mine["bound"][br][j]
                w = f"{nm} {k} {br} level {j}"
                if s is None and not abs(e) < 0.98 * cfg["sweep_lsb"]:
                    t.count("sensitivities", True, f"{w}: bound outside the sweep of the run")
                    continue
                near(t, "sensitivities", f"{w}: bound (LSB)", s, e, TOL["bound_lsb"])
                for ln in (*LINES, "tracking"):
                    near(t, "sensitivities", f"{w}: shift, {ln} (LSB)", d["sens"]["shift_lsb"][ln][br][j], mine[ln][br][j],
                         TOL["shift_lsb"], TOL["shift_rel"])
        for q, x in np.ndindex(st.shape[:2]):
            for n, ln in enumerate(LINES):
                near(t, "currents", f"{nm} {k} table {q} input {pick[x]}: current of {ln} (A)", st[q, x, n], cur[q, x, n],
                     TOL["current_a"], TOL["current_rel"])
        if b.read and b.read[1] and k != "t0":                   # the other reading of V0, to name a difference
            b.v0_drift = True
            o_sh, o_cur = b.shifts(a, volt, tracking=dk), b.currents(combos, [float(grid[i]) for i in pick], a)
            b.v0_drift = False
            own_, oth = (readings_v0(d, st, x, y) for x, y in ((mine, cur), (o_sh, o_cur)))
            info[f"stored values at {k} against V0 of the programmed and of the drifted conductance"] = {
                "largest difference of a shift (LSB)": [own_[0], oth[0]], "of a current (uA)": [own_[1], oth[1]],
                "of a bound (LSB)": [own_[2], oth[2]]}
            if oth[0] < own_[0] and oth[1] < own_[1]:
                t.notes.append(f"{nm} {k}: the stored tables follow V0 of the drifted conductance, not of the programmed one: "
                               f"shifts differ by up to {own_[0]:.4f} LSB, currents by up to {own_[1]:.3f} uA, bounds by up to "
                               f"{own_[2]:.4f} LSB from those with the programmed one")
        tabs[k], own[k] = rows.tables(d), (a, mine)
    info["largest rms of a data set (LSB) per section length, t0 and one year"] = variants(b, tabs, own, rows, cell["w_um"],
                                                                                           c["top"], volt)
    return info


def readings_v0(d: dict, st: np.ndarray, sh: dict, cur: np.ndarray) -> list:
    """Largest difference of the stored shifts (LSB), currents (uA) and bounds (LSB) to one reading."""
    def far(x, y):
        return float(np.nanmax(np.abs(np.array(x, float) - y)))
    return [max(far(d["sens"]["shift_lsb"][ln][br], sh[ln][br]) for ln in (*LINES, "tracking") for br in ("lo", "up")),
            1e6 * far(st, cur), max(far(d["sens"]["bound_lsb"][br], sh["bound"][br]) for br in ("lo", "up"))]


def variants(b: Bench, tabs: dict, own: dict, rows: Rows, w_um: float, top: int, volt: float) -> dict:
    """The rms of the rows with other premises (information, no test)."""
    def worst(res, shifts):
        r, o = rows.statistics({k: (*tabs[k][:2], shifts[k]) for k in tabs}, res, top), {}
        for k in r:
            for e in r[k].values():
                for sp, v in e["spans"].items():
                    o.setdefault(sp, {}).setdefault(k, 0.0)
                    o[sp][k] = max(o[sp][k], v["rms_lsb"])
        return {sp: [round(x, 5) for x in v.values()] for sp, v in o.items()}
    temp = b.R[1]
    res = rows.res(w_um, temp)
    base = {k: {ln: np.array([m[ln][q] for q in ("lo", "up")]) / (volt * 1e3) for ln in LINES} for k, (_, m) in own.items()}
    out = {"premises of the run, typical metal": worst(res, base)}
    for name, more in (("real switching current of the pull-down instead of its nominal gate voltage", {"current": True}),
                       ("the same with the p-well at 0 V", {"current": True, "well": "0"})):
        sh = {}
        for k, (a, _) in own.items():
            g = b.shifts(a, volt, lines=("gnd",), **more)["gnd"]
            sh[k] = {**base[k], "gnd": np.array([g[q] for q in ("lo", "up")]) / (volt * 1e3)}
        out[name] = worst(res, sh)
    out["high corner of the metal"] = worst(rows.res(w_um, temp, "high"), base)
    return out


# ------------------------------------------------------------------------------------------------ line tests
def check_line_tests(t, run: Path, plan: dict, cfg: dict, files: dict, rows: Rows, limit) -> list:
    p, k = "line_tests", cfg["checks"]
    ch = jload(run / "checks.json")
    t.same(p, "number of tested cases", len(ch), min(k["cases"], len(plan["cases"])))
    by = {c["name"]: c for c in plan["cases"]}
    t.same(p, "tested cases are different cases of the plan", len({c["name"] for c in ch} & set(by)), len(ch))
    for n, e in enumerate(ch):
        nm = e["name"]
        t.same(p, f"{nm}: entries", sorted(e), ["R1e_largest_dev_lsb", "R1e_outside_sweep", "R1e_pass", "R2e", "name"])
        if nm not in by or (limit is not None and n >= limit):
            continue
        c = by[nm]
        cell = plan["cells"][c["ks"]]
        b = Bench(run, cell, c, cfg)
        volt, big = cfg["steps"]["line_v"], k["large_drop_v"]
        got = {}
        for ak in cfg["drift"]:
            a = files[nm]["drift"][ak]["a"]
            one, five = b.shifts(a, volt), b.shifts(a, big)
            dev, ok, out, n = 0.0, True, 0, 0
            for ln in LINES:
                for br in ("lo", "up"):
                    want = one[ln][br] * big / volt
                    x = np.abs(five[ln][br] - want)
                    here = np.abs(five["bound"][br] + five[ln][br]) <= k["large_drop_sweep_lsb"]     # inside the sweep of the run
                    dev, out, n = max(dev, float(np.max(x))), out + int(np.sum(~here)), n + here.size
                    ok &= bool(np.all(x <= np.maximum(k["linear_rel"] * np.abs(want), k["linear_abs_lsb"])))
            got[ak] = {"largest deviation (LSB)": dev, "within the limits": ok, "shifts outside the sweep": out, "shifts": n}
        t.info.setdefault("R1e, own values", {})[nm] = got
        out = sum(v["shifts outside the sweep"] for v in got.values())
        near(t, p, f"{nm}: largest deviation from proportional shifts, both drift factors (LSB)", e["R1e_largest_dev_lsb"],
             max(v["largest deviation (LSB)"] for v in got.values()), 4 * TOL["shift_lsb"], 0.02)
        t.same(p, f"{nm}: bounds outside the sweep of the 5 mV runs", e["R1e_outside_sweep"], out)
        t.same(p, f"{nm}: R1e at both drift factors", e["R1e_pass"], out == 0 and all(v["within the limits"] for v in got.values()))
        # R2e: first row, its neighbour and the first input of the first split, first section, without drift
        ds, m = k["dataset"], k["section_cells"]
        x, one, two = rows.sets[(ds, cfg["row_sample"]["splits"][0])]
        lo, up = (np.stack([one[q, 0, :m], two[q, 0, :m]]) for q in (0, 1))
        res = rows.res(cell["w_um"], b.R[1])
        real = b.two_rows(lo, up, x[0, :m], res, 1.0)
        cur = files[nm]["drift"]["t0"]["currents"]
        i_a, grid = np.array(cur["i_a"], float), np.array(cur["x"], float)
        i1, i2 = (rows.currents(i_a, grid, q[:, :1, :m], x[:1, :m]) for q in (one, two))
        sup = rows.drops(i1, i2, m, res)[0, 0]
        ok = True
        t.same(p, f"{nm}: lines of R2e", sorted(e["R2e"]), ["a0", "b0", "g", "p", "pass"])
        for q, ln in enumerate(("a0", "b0", "g", "p")):
            drop, dev = 1e3 * float(real[ln].max()), 1e3 * float(np.abs(real[ln] - sup[:, q]).max())
            near(t, p, f"{nm} {ln}: largest drop of the two rows as one circuit (mV)", e["R2e"][ln]["largest_drop_mv"], drop,
                 TOL["circuit_mv"], TOL["circuit_rel"])
            near(t, p, f"{nm} {ln}: largest difference to the superposition (mV)", e["R2e"][ln]["largest_dev_mv"], dev,
                 TOL["circuit_mv"], 0.05)
            ok &= dev <= max(k["drop_rel"] * drop, k["drop_abs_mv"])
        t.same(p, f"{nm}: R2e", e["R2e"]["pass"], ok)
    return ch


# ------------------------------------------------------------------------------------------------ decision
def four(v: list) -> dict:
    return {"n": len(v), "min": float(min(v)), "median": float(np.median(v)), "max": float(max(v))}


def check_decision(t, run: Path, plan: dict, cfg: dict, files: dict, tests: list, smoke: bool, pitch) -> None:
    p, lim, metals = "decision", cfg["criteria"]["line_rms_lsb"], cfg["metals"]
    dec = jload(run / "decision_s6e.json")
    cases = {}
    for c in plan["cases"]:
        f, by, track = files[c["name"]], {}, []
        for metal in metals:
            spans, sets, held = {}, {}, 0
            for d in f["drift"].values():
                for ds, r in d["rows"][metal].items():
                    for s, v in r["spans"].items():
                        e = spans.setdefault(s, dict.fromkeys(("rms_lsb", "rms_input_lsb", "rms_year_lsb", "largest", "gnd_mv"), 0.0))
                        for q in e:
                            e[q] = max(e[q], v[q])
                        sets.setdefault(ds, {})[s] = max(sets.get(ds, {}).get(s, 0.0), v["rms_lsb"])
            for s in cfg["straps_cells"]:
                if str(s) not in spans or not spans[str(s)]["rms_lsb"] <= lim:
                    break
                held = s
            by[metal] = {"spans": spans, "sets": sets, "largest_span": held}
        for d in f["drift"].values():
            for br in ("lo", "up"):
                x = np.array(d["sens"]["shift_lsb"]["tracking"][br], float)[:c["top"] + 1] / cfg["steps"]["tracking_k"]
                track.append((rms(x), float(np.abs(x).max())))
        k = max(x for x, _ in track)
        cases[c["name"]] = {"metal": by, "tracking_rms_lsb_per_k": k, "tracking_largest_lsb_per_k": max(x for _, x in track),
                            "tracking_k_at_criterion": lim / k, "ks": c["ks"], "pair": c["pair"],
                            "pitch_um": pitch(plan["cells"][c["ks"]]["w_um"])}
    t.same(p, "cases of the decision", sorted(dec["cases"]), sorted(cases))
    for nm, m in cases.items():
        t.tree(p, nm, dec["cases"].get(nm), m)

    t.same(p, "selections of the decision", sorted(dec["selections"]), sorted(plan["sources"]))
    want = cfg["smoke"]["conditions"] if smoke else ["signoff", *cfg["conditions"]]
    for src, stored in plan["sources"].items():
        e = dec["selections"].get(src) or {}
        t.same(p, f"{src}: entries", sorted(e), sorted(("pairs", "distinct_pairs", "conditions", "Q1e", "Q1e_per_metal", "Q2e")))
        t.same(p, f"{src}: pairs", e.get("pairs"), sum(r["uses"] for r in stored))
        t.same(p, f"{src}: distinct pairs", e.get("distinct_pairs"), len(stored))
        t.same(p, f"{src}: conditions", sorted(e.get("conditions") or {}), sorted(want))
        worst = {"U": [], "M": []}
        for cond in want:
            c, w = (e.get("conditions") or {}).get(cond) or {}, f"{src} {cond}"
            prs = [(r["cases"]["U"][cond], r["cases"]["M"][cond]) for r in stored]
            prs = [(u, m) for u, m in prs if u in cases and m in cases]
            if len(prs) != (len(cfg["smoke"]["pairs"]) if smoke else len(stored)):
                t.count(p, False, f"{w}: pairs with both cases", len(prs), len(stored))
                continue
            both = [(cases[u], cases[m]) for u, m in prs]
            t.same(p, f"{w}: entries", sorted(c), ["metal", "tolerated_k", "tracking_U_over_M"])
            t.same(p, f"{w}: corners of the metal", sorted(c.get("metal") or {}), sorted(metals))
            t.tree(p, f"{w}: tracking of U over M", c.get("tracking_U_over_M"),
                   four([u["tracking_rms_lsb_per_k"] / m["tracking_rms_lsb_per_k"] for u, m in both]))
            of = {}
            for i, fam in enumerate("UM"):
                x = [y[i] for y in both]
                worst[fam] += x                                  # each case once: another reading of the distribution
                of[fam] = {"distinct pairs": x, "distinct cases": list({n[i]: y for n, y in zip(prs, x)}.values())}
                readings(t, p, f"{w} {fam}: tolerated_k", (c.get("tolerated_k") or {}).get(fam),
                         {n: four([y["tracking_k_at_criterion"] for y in v]) for n, v in of[fam].items()}, "distributions over")
            for metal in metals:
                z, wm = (c.get("metal") or {}).get(metal) or {}, f"{w} {metal}"
                t.same(p, f"{wm}: entries", sorted(z), ["largest_span", "largest_span_um", "rms_U_over_M", "rms_lsb"])
                spans = [str(s) for s in cfg["straps_cells"] if any(str(s) in x["metal"][metal]["spans"] for y in both for x in y)]
                t.tree(p, f"{wm}: rms of U over M", z.get("rms_U_over_M"), {
                    s: four([u["metal"][metal]["spans"][s]["rms_lsb"] / m["metal"][metal]["spans"][s]["rms_lsb"] for u, m in both])
                    for s in spans})
                for fam in "UM":
                    for s in spans:
                        readings(t, p, f"{wm} {fam}: rms at {s} cells", ((z.get("rms_lsb") or {}).get(fam) or {}).get(s),
                                 {n: four([y["metal"][metal]["spans"][s]["rms_lsb"] for y in v]) for n, v in of[fam].items()},
                                 "distributions over")
                    for q, per in (("largest_span", lambda y: 1), ("largest_span_um", lambda y: y["pitch_um"])):
                        readings(t, p, f"{wm} {fam}: {q}", (z.get(q) or {}).get(fam), {
                            n: four([y["metal"][metal]["largest_span"] * per(y) for y in v]) for n, v in of[fam].items()},
                            "distributions over")
        for fam in "UM":
            if not worst[fam]:
                continue
            h = {m: min(y["metal"][m]["largest_span"] for y in worst[fam]) for m in metals}
            text = {m: f"LINES_HELD_{v}" if v else f"LINES_NOT_HELD_{cfg['straps_cells'][0]}" for m, v in h.items()}
            for m in metals:
                t.same(p, f"{src}: Q1e {fam}, {m} metal", ((e.get("Q1e_per_metal") or {}).get(m) or {}).get(fam), text[m])
            t.same(p, f"{src}: Q1e {fam}", (e.get("Q1e") or {}).get(fam), text[min(h, key=h.get)])
            t.num(p, f"{src}: Q2e {fam}, smallest temperature error at the criterion (K)", (e.get("Q2e") or {}).get(fam),
                  min(y["tracking_k_at_criterion"] for y in worst[fam]))
            edge = sorted((abs(v["rms_lsb"] / lim - 1), f"{y['ks']} {'>'.join(y['pair'])} {m} at {s} cells: {v['rms_lsb']:.5f} LSB")
                          for y in worst[fam] for m in metals for s, v in y["metal"][m]["spans"].items())
            t.info.setdefault("rms closest to the criterion", {})[f"{src} {fam}"] = [x for d, x in edge[:4] if d < 0.25]
            low = min(h.values())
            if low:
                x = [v["largest"] / v["rms_lsb"] for y in worst[fam] for v in [y["metal"][min(h, key=h.get)]["spans"][str(low)]]]
                t.info.setdefault("largest shift over the rms at the held section, smallest and largest case", {})[
                    f"{src} {fam}"] = [round(min(x), 2), round(max(x), 2)]
    c = dec.get("checks") or {}
    r1, r2 = all(x["R1e_pass"] is True for x in tests), all(x["R2e"]["pass"] is True for x in tests)
    t.tree(p, "checks", c, {"R1e_largest_dev_lsb": max(x["R1e_largest_dev_lsb"] for x in tests), "R1e_pass": r1,
                            "R1e_outside_sweep": sum(x["R1e_outside_sweep"] for x in tests), "R2e_pass": r2,
                            "cases": len(tests), "pass": r1 and r2})
    left = sorted(set(dec) - {"cases", "selections", "checks", "experiment", "sha256", "start_jst", "end_jst", "gate", "smoke",
                              "seconds"})
    t.same(p, "entries of the decision without a counterpart", left, [])


def readings(t, part: str, what: str, stored, options: dict, group: str) -> None:
    """The protocol leaves open over which set a distribution runs: one of them must give the stored numbers, and the
    same one everywhere."""
    def fits(m):
        return isinstance(stored, dict) and set(stored) == set(m) and all(
            isinstance(stored[k], (int, float)) and not isinstance(stored[k], bool) and abs(stored[k] - m[k]) <= 1e-9 * abs(m[k])
            for k in m)
    ok = {k for k, m in options.items() if fits(m)}
    if not t.count(part, bool(ok), what, stored, next(iter(options.values()))):
        return
    t.part(part)["compared"] += len(stored) - 1
    left = t.info.setdefault("readings that fit everywhere", {})
    left[group] = sorted(ok if group not in left else set(left[group]) & ok)
    if not left[group]:
        t.count(part, False, f"{what}: one reading for all rows", "none", sorted(options))


# ------------------------------------------------------------------------------------------------ run
def choose(plan: dict, n, smoke: bool, rng) -> list:
    cs = plan["cases"]
    n = (len(cs) if smoke else 8) if n is None else n
    if n >= len(cs):
        return list(cs)
    cls = {}
    for c in cs:
        k = B.parse_ks(c["ks"])
        cls.setdefault((k["node"], k["family"], c["read"][1] if c["read"] else None), []).append(c)
    order = [list(rng.permutation(len(v))) for v in cls.values()]
    pick, groups = [], list(cls.values())
    seq = [int(i) for i in rng.permutation(len(groups))]
    seq.sort(key=lambda i: list(cls)[i][0] != "supply" or not list(cls)[i][2])       # supply node with a curvature first
    while len(pick) < n:
        for i in seq:
            if order[i] and len(pick) < n:
                pick.append(groups[i][order[i].pop()])
    return pick


def check(t, run: Path, a) -> None:
    cfg = jload(ROOT / CONFIG)
    smoke = run.name.endswith("_smoke")
    for f in ("plan.json", "config_used.json", "run_info_init.json", "checks.json", "decision_s6e.json"):
        t.count("files", (run / f).exists(), f"file {f}", None, "expected")
    info = jload(run / "run_info_init.json")
    t.tree("files", "config_used.json", jload(run / "config_used.json"), cfg)
    t.same("files", "experiment", info.get("experiment"), "S6e")
    t.same("files", "smoke", info.get("smoke"), smoke)
    t.same("files", "hash of the plan", (info.get("sha256") or {}).get(CONFIG), sha(ROOT / CONFIG))
    plan = jload(run / "plan.json")
    t.same("files", "number of cases", info.get("cases"), len(plan["cases"]))
    names = {f"{c['name']}.json" for c in plan["cases"]}
    t.same("files", "case files", sorted(f.name for f in (run / "cases").glob("*.json")), sorted(names))
    if not smoke:
        t.same("files", "selections of the run are those of S6d", all(Path(s).name.startswith("S6d_") for s in plan["sources"]), True)
    t.tree("files", "conditions of the plan are those of S5r", {k: list(v) for k, v in cfg["conditions"].items()}, S5R)
    check_technology(t, cfg, plan)
    PAIRS["rule"] = info.get("pairs", "all")
    check_plan(t, run, plan, cfg, smoke)
    rows = Rows(cfg)
    rng = np.random.default_rng(SEED)
    files = {c["name"]: check_case(t, run, plan, c, cfg, rows) for c in plan["cases"]}
    sims = []
    for c in choose(plan, a.cases, smoke, rng):
        t0 = time.time()
        sims.append(simulate(t, run, plan, c, files[c["name"]], cfg, a.inputs, rows, rng))
        print(f"  simulated {c['name']} ({time.time() - t0:.0f} s)", flush=True)
    t.info["simulated cases"] = sims
    t.info["cases of the run"] = len(files)
    tests = check_line_tests(t, run, plan, cfg, files, rows, a.circuits)
    check_decision(t, run, plan, cfg, files, tests, smoke, rows.pitch)


ERRORS = (Missing, B.Malformed, KeyError, TypeError, ValueError, AttributeError, IndexError, RuntimeError, OSError)


def main() -> int:
    ap = argparse.ArgumentParser(description="S6e check R3e")
    ap.add_argument("--run", required=True)
    ap.add_argument("--out")
    ap.add_argument("--cases", type=int)
    ap.add_argument("--inputs", type=int, default=5)
    ap.add_argument("--circuits", type=int)
    a = ap.parse_args()
    t0 = time.time()
    run = Path(a.run) if Path(a.run).is_absolute() else ROOT / a.run
    t = F.Ledger()
    try:
        check(t, run, a)
    except ERRORS as err:
        t.count("files", False, f"the run cannot be evaluated: {type(err).__name__}: {F.short(str(err))}", None, "complete files")
    n, d = sum(e["compared"] for e in t.parts.values()), t.differ()
    parts = ("files", "technology", "plan", "sensitivities", "currents", "rows", "line_tests", "decision")
    empty = [p for p in parts if not t.parts.get(p, {}).get("compared")]
    ok = d == 0 and not empty
    out = {"check": "R3e of S6e", "run": run.name, "pass": ok, "values_compared": n, "values_that_differ": d,
           "parts_without_a_value": empty, "parts": t.parts, "information": t.info, "notes": t.notes}
    path = Path(a.out) if a.out else run / "independent_check.json"
    path = path if path.is_absolute() else ROOT / path
    path.write_text(json.dumps(out, indent=1, default=F.plain) + "\n", encoding="utf-8")
    print(f"S6e independent check of {run.name} ({time.time() - t0:.0f} s)")
    for p, e in t.parts.items():
        print(f"  {p:13s} compared {e['compared']:7d}   differ {e['differ']:4d}")
        for m in e["first"][:4]:
            print(f"     {m['what']}: stored {m['stored']}, recomputed {m['recomputed']}"[:300])
    if empty:
        print("  parts without a value:", ", ".join(empty))
    for x in t.notes:
        print("  note:", x)
    print(f"values compared {n}, differ {d}")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
