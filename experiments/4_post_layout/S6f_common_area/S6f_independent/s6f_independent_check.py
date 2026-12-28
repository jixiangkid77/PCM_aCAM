#!/usr/bin/env python3
"""S6f check R3f: independent check of the write path and of the cell and array ratios with the area that both designs
share.

Written from experiments/S6f_protocol.md, experiments/S6f_config.json, the protocols of S4s, S5h, S5t, S5x and S6d, and
the stored selections and layout records, without reading S6f_common_area.py, S6f_write_cells.py, S5x_replica_area.py,
S5t_final_arrays.py or S5h_robust.py. The cells with their write transistors are placed by own_placement.py in this
folder. From the check of S5x (experiments/S5x_independent/s5x_replica_check.py) I use the reader of the array sizes, the
cost of a design and the solver of a case: vertices of every region, with a linear program beside it.

    OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 experiments/S6f_independent/s6f_independent_check.py \
        --run results/S6f_<stamp> [--out FILE] [--lp N]

--lp N: array cases (distinct sizes and areas) whose vertex solution is repeated by linear programs (default 60, spread
over all; 0 leaves them out, -1 takes all).

Parts:
  files        plan of the run, hashes of its inputs, selections named in it, entries of the decision
  areas        area of every cell of the selections: width times height of the record, the outline of the drawn layout, one
               area per cell in all layout runs; the stored array choices and their cell ratios from these areas (own choice
               of the cheapest baseline and co-design cell with the 8-bit table)
  cells        ratio of every group at every write area, against the smallest baseline, against all baselines of the
               smallest area, and at the same node; counts
  pairs        pairs of the array choice, distinct pairs and cells, distributions, write area at the limit
  arrays       robust, possible and the common block of every case, box and write area, and with the write path of every
               current and point; summary
  reference    the decisions without a write area against the stored S5t run (selections of S5p only)
  placement    every cell placed again by an own search over all orders and folds: as it is, with two write transistors in the
               row, with a wider divider; the placement that the record names; the placement as it is against the smallest one
               of the layout search and against the drawn cell (R4f). With the write transistors above other blocks: the named
               placement keeps every rule and has the stored box, and an own search over all places on the 5 nm grid gives a
               box that is smaller by at most 0.05 um2
  write_path   drive currents of the dividers and of the write transistors from own netlists, the width of the write
               transistors and of the wider divider, the smaller of the two areas for every cell, point, placement and
               current, the ratios and counts with it, the distribution over the pairs
  labels       Q1f, Q2f, R1f, R2f, gate

Readings of the protocol used here:
  - ratio: (A_M + w_M) / (A_U + w_U), A the layout area of the cell, w the area added to it: the same for both cells in
    the common write area, that of the write transistors of each cell in the write path.
  - `smallest`: smallest ratio over the co-design cells chosen against a baseline of the smallest area, the added area
    included (both baselines where the two nodes tie). `smallest_all`: every tied baseline needs a co-design cell, and
    the largest of their ratios counts. `same_node`: smallest ratio over the nodes that hold a baseline and a co-design cell of their own.
    A group without such a cell has no value and does not count; a count is out of all groups.
  - arrays: the bound `one shared table` only (240 of the 480 cases of S5t).
  - write path: where the divider delivers less than the programming current, the smaller of two added areas counts: one
    transistor for each of the two devices, of the smallest width of the list that delivers the rest, or a wider divider:
    design width x current / own current x the steps of the plan, rounded up to 5 nm, the smallest that delivers the current,
    up to 1.5 times. The added area is the placement with them less that of the cell as it is, on top of the drawn area.
  - `above`: the smaller of the stored placement (after its test) and the one in the row; the ratios, counts and arrays
    follow from it. What my own smaller boxes would change is given as information.
  - common block of a case: the area R added to both designs up to which the case stays robust; per cell: R / N.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import re
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.spice_iv import run_netlist  # noqa: E402

CONFIG = "experiments/S6f_config.json"
MODELS = "third_party/sky130_fd_pr_subset_skew/sky130_subset_{}.lib.spice"
S5T_PLAN = "experiments/S5t_config.json"
S5T_RUNS = {"results/S5p_each_20261216_1142": "results/S5t_each_20261218_0904",
            "results/S5p_life_20261216_1441": "results/S5t_life_20261218_0904"}
NODES = ("dac_remap", "supply")
BOXES = ("full", "external_supplies")
REL = 1e-9
FF_UM2 = 20.0192                                   # flip-flop of the library, S5f: a table of 2^8 words of 8 bits
UNIT_UM = 0.005                                    # one unit of a drawn layout (magscale 1 2, 10 nm lambda)
MAX_LIST = 40


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


X = _load("s5x_replica_check", ROOT / "experiments" / "S5x_independent" / "s5x_replica_check.py")
PL = _load("own_placement", ROOT / "experiments" / "S6f_independent" / "own_placement.py")


class Missing(Exception):
    """A file or entry that the check needs is not there."""


# ------------------------------------------------------------------------------------------------ comparison
def plain(x):
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        x = x.item()
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


def short(x):
    x = plain(x)
    if x is None or isinstance(x, (bool, int, float)):
        return x
    s = x if isinstance(x, str) else json.dumps(x, default=str)
    return re.sub(r"(?<![\w.])/(?:[\w.\-]+/)+", "", s.replace(str(ROOT) + "/", ""))[:240]


class Ledger:
    def __init__(self):
        self.parts, self.notes, self.info = {}, [], {}

    def part(self, p):
        return self.parts.setdefault(p, {"compared": 0, "differ": 0, "largest_relative_deviation": 0.0, "first": []})

    def count(self, p, ok, what, stored=None, mine=None):
        e = self.part(p)
        e["compared"] += 1
        if not ok:
            e["differ"] += 1
            if len(e["first"]) < MAX_LIST:
                e["first"].append({"what": short(what), "stored": short(stored), "recomputed": short(mine)})
        return ok

    def same(self, p, what, stored, mine):
        stored, mine = plain(stored), plain(mine)
        return self.count(p, type(stored) is type(mine) and stored == mine, what, stored, mine)

    def num(self, p, what, stored, mine, rel=REL, floor=0.0):
        """Relative comparison; floor: a magnitude below which the deviation is measured against it."""
        s, m = plain(stored), plain(mine)
        if s is None or m is None:
            return self.count(p, s is None and m is None, what, s, m)
        if any(isinstance(v, bool) or not isinstance(v, (int, float)) for v in (s, m)):
            return self.count(p, False, what, s, m)
        dev = abs(s - m) / max(abs(m), abs(s), floor, 1e-300) if s != m else 0.0
        ok = self.count(p, dev <= rel, what, s, m)
        if ok:
            self.part(p)["largest_relative_deviation"] = max(self.part(p)["largest_relative_deviation"], dev)
        return ok

    def tree(self, p, where, stored, mine, rel=REL, floor=0.0):
        """Every leaf, in both directions."""
        if isinstance(mine, dict):
            if not isinstance(stored, dict):
                return self.count(p, False, where, stored, mine)
            for k in list(mine) + [k for k in stored if k not in mine]:
                w = f"{where} / {k}"
                if k not in mine:
                    self.count(p, False, f"{w}: stored entry without a counterpart", stored[k], None)
                elif k not in stored:
                    self.count(p, False, f"{w}: entry not stored", None, mine[k])
                else:
                    self.tree(p, w, stored[k], mine[k], rel, floor)
        elif isinstance(mine, list):
            if not isinstance(stored, list) or len(stored) != len(mine):
                return self.count(p, False, where, stored, mine)
            for i, (a, b) in enumerate(zip(stored, mine)):
                self.tree(p, f"{where} [{i}]", a, b, rel, floor)
        elif isinstance(plain(mine), float) or (isinstance(plain(mine), int) and not isinstance(mine, bool)
                                                and isinstance(stored, float)):
            self.num(p, where, stored, mine, rel, floor)
        else:
            self.same(p, where, stored, mine)

    def differ(self):
        return sum(e["differ"] for e in self.parts.values())


def jload(path: Path):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError) as err:
        raise Missing(f"{Path(path).name} of {Path(path).parent.name}: {type(err).__name__}") from None


def sha(path: Path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else None


def dist(v, quart=True):
    """n, smallest, quartiles by linear interpolation, largest."""
    a = np.asarray(v, float)
    if a.size == 0:
        return {"n": 0}
    q = [float(np.percentile(a, x)) for x in (25, 50, 75)]
    return {"n": int(a.size), "min": float(a.min()), "q1": q[0], "median": q[1], "q3": q[2], "max": float(a.max())}


def wkey(w):
    return f"{w:g}"


# ------------------------------------------------------------------------------------------------ areas
class Areas:
    """Layout area of every cell from the clean layouts of all runs that the plans name."""

    def __init__(self, runs: list):
        self.at, self.rec = {}, {}
        for r in runs:
            f = ROOT / r / "cells.json"
            if not f.exists():
                raise Missing(f"{r}/cells.json")
            for c in jload(f)["cells"]:
                if c.get("clean") is True:
                    k = self.key(c["cell"])
                    self.at.setdefault(k, []).append((r, float(c["area_um2"])))
                    self.rec.setdefault(k, (r, c))

    @staticmethod
    def key(ks: str) -> tuple:
        fam, node, d, k, inv, w, l = ks.split("|")
        return fam, node, float(d), float(k), inv, float(w), float(l)

    def of(self, ks: str) -> float:
        k = self.key(ks)
        if k not in self.at:
            raise Missing(f"clean layout of {ks}")
        return self.at[k][0][1]


def outline(mag: Path):
    """Width and height (um) of the drawn cell: length of the ground rail, and the distance between the centre lines of
    the two met1 rails that cross the whole cell."""
    layer, met1 = "", []
    for ln in mag.read_text(encoding="utf-8").splitlines():
        if ln.startswith("<<"):
            layer = ln.strip("<> ").strip()
        elif layer == "metal1" and ln.startswith("rect "):
            met1.append([int(v) for v in ln.split()[1:]])
    x1 = max(r[2] for r in met1)
    full = [r for r in met1 if r[0] == 0 and r[2] == x1]           # strips over the whole width: the rails and ML
    return x1 * UNIT_UM, (max(r[3] for r in full) + min(r[1] for r in full)) * UNIT_UM


def check_areas(t: Ledger, ar: Areas, cells: set) -> None:
    p = "areas"
    for ks in sorted(cells):
        k = ar.key(ks)
        if k not in ar.at:
            t.count(p, False, f"clean layout of {ks}", None, "expected")
            continue
        r, c = ar.rec[k]
        t.num(p, f"{ks}: area against width times height", c["area_um2"], c["w_nm"] * c["h_nm"] * 1e-6)
        t.same(p, f"{ks}: one area in every layout run", len({a for _, a in ar.at[k]}), 1)
        mag = ROOT / r / "cells" / c["name"] / f"{c['name']}.mag"
        if not mag.exists():
            t.count(p, False, f"{ks}: drawn layout", None, "expected")
            continue
        w, h = outline(mag)
        t.num(p, f"{ks}: width of the drawn cell (um)", c["w_nm"] / 1000.0, w)
        t.num(p, f"{ks}: height of the drawn cell (um)", c["h_nm"] / 1000.0, h)


# ------------------------------------------------------------------------------------------------ selection
class Selection:
    def __init__(self, run: str, ar: Areas, sizes: dict, r_max: float):
        self.run, self.r_max = run, r_max
        self.sel = jload(ROOT / run / "sel" / "selections.json")["selections"]
        self.dec = jload(ROOT / run / "sel" / "decision.json")
        self.sizes, self.ar = sizes, ar
        self.groups = {}
        for s in self.sel:
            U = {u: r["ks"] for u, r in (s.get("U") or {}).items() if X.counts(r)}
            M = {tuple(k.split(">")): r["ks"] for k, r in (s.get("M") or {}).items() if X.counts(r)}
            self.groups[(s["scenario"], s["group"])] = (U, {k: v for k, v in M.items() if k[0] in U})

    def cells(self) -> set:
        return {ks for U, M in self.groups.values() for ks in [*U.values(), *M.values()]}

    def columns(self):
        """Scenario and target of the groups, with the groups of each in the order of the record."""
        out = {}
        for scn, g in self.groups:
            out.setdefault((scn, g.split("|")[-1]), []).append(g)
        return out

    def ratios(self, scn: str, g: str, added) -> dict:
        """added: area (um2) that is added to every cell, or a table of it per cell."""
        def A(ks):
            return self.ar.of(ks) + (added[ks] if isinstance(added, dict) else added)
        U, M = self.groups[(scn, g)]
        r = {k: A(m) / A(U[k[0]]) for k, m in M.items()}
        if not U:
            return {"smallest": None, "smallest_all": None, "same_node": None}
        a0 = min(A(x) for x in U.values())
        tied = [u for u in U if abs(A(U[u]) - a0) <= 1e-9]
        per = [min([v for k, v in r.items() if k[0] == u], default=math.inf) for u in tied]
        own = [v for k, v in r.items() if k[0] == k[1]]
        fin = [x if math.isfinite(x) else None for x in (min(per), max(per), min(own, default=math.inf))]
        return dict(zip(("smallest", "smallest_all", "same_node"), fin))

    def ties(self) -> list:
        out = []
        for (scn, g), (U, _) in self.groups.items():
            if len(U) == 2 and abs(self.ar.of(U[NODES[0]]) - self.ar.of(U[NODES[1]])) <= 1e-9:
                out.append(f"{scn}|{g}")
        return out

    def choices(self, table_um2: float) -> dict:
        """Cheapest baseline and cheapest co-design cell of every case at the point (T, 0, 0)."""
        out = {}
        for (scn, g), (U, M) in self.groups.items():
            for ds, z in self.sizes.items():
                for bound, c in (("shared", 1), ("per_feature_column", z["F"])):
                    def cost(ks):
                        return z["N"] * self.ar.of(ks) + (c * table_um2 if ks.split("|")[1] == "dac_remap" else 0.0)
                    if not U:
                        continue
                    u = min(U, key=lambda n: (cost(U[n]), NODES.index(n)))
                    ms = [n for n in NODES if (u, n) in M]
                    m = min(ms, key=lambda n: (cost(M[(u, n)]), NODES.index(n))) if ms else None
                    out[(scn, g, ds, bound)] = (u, U[u], m, M[(u, m)] if ms else None)
        return out


def compare_choices(t: Ledger, s: Selection, mine: dict) -> dict:
    """The stored choices of the 8-bit table against ours; returns the distinct pairs with the stored cell ratio."""
    p, stored, pairs = "areas", {}, {}
    for g in s.dec["groups"]:
        for c in g.get("choices") or []:
            stored[(g["scenario"], g["group"], c["dataset"], c["bound"])] = c["lut8"]
    t.same(p, f"{s.run}: array cases", len(stored), len(mine))
    for k, (u, ku, m, km) in mine.items():
        c, w = stored.get(k), f"{s.run}: array choice {'|'.join(k)}"
        if c is None:
            t.count(p, False, w, None, ku)
            continue
        t.same(p, f"{w}: baseline", [c.get("U_node"), c.get("U")], [u, ku])
        t.same(p, f"{w}: status", c.get("status"), "chosen" if km else "no_M")
        if km:
            t.same(p, f"{w}: co-design cell", [c.get("M_node"), c.get("M")], [m, km])
            t.num(p, f"{w}: cell ratio", c.get("r_cell"), s.ar.of(km) / s.ar.of(ku))
            pairs[(k[0], k[1], u, m)] = (ku, km, c.get("r_cell"))
    return pairs


# ------------------------------------------------------------------------------------------------ arrays
class Arrays:
    def __init__(self, boxes: dict, r_max: float, lp: int):
        self.boxes, self.r_max, self.cache, self.lp, self.lp_dev, self.lp_n = boxes, r_max, {}, lp, 0.0, 0

    def solve(self, U: dict, M: dict, ar: Areas, n: float, added, box: str) -> tuple:
        """(robust, possible, common block) of a case with one shared table; `added` as in Selection.ratios."""
        def area(ks):
            return ar.of(ks) + (added[ks] if isinstance(added, dict) else added)
        base = {u: (ks.split("|")[1], area(ks)) for u, ks in U.items()}
        cand = {}
        for (u, _), ks in sorted(M.items()):
            cand.setdefault(u, []).append((ks.split("|")[1], area(ks)))
        key = (tuple(sorted(base.items())), tuple(sorted((u, tuple(v)) for u, v in cand.items())), n, box)
        if key not in self.cache:
            b = {u: X.cost_fn(node, 1.0, n * a) for u, (node, a) in base.items()}
            c = {u: [X.cost_fn(node, 1.0, n * a) for node, a in v] for u, v in cand.items()}
            lp = self.lp < 0 or (self.lp > 0 and len(self.cache) % max(1, 1200 // self.lp) == 0)
            r = X.solve_case(self.boxes[box], b, c, self.r_max, with_lp=lp)
            if lp:
                self.lp_n += 1
                self.lp_dev = max(self.lp_dev, r["lp_dev"])
            margin = None
            if r["robust"]:
                margin = min(-g["worst"] / (1 - self.r_max) for g in r["regions"].values() if not g["empty"])
            near = any("worst" in g and min(abs(g["worst"]), abs(g["best"])) <= 1e-7 * g["K"]
                       for g in r["regions"].values())
            self.cache[key] = (bool(r["robust"]), bool(r["possible"]), margin, near)
        return self.cache[key]


# ------------------------------------------------------------------------------------------------ one selection
def check_selection(t: Ledger, run: str, st: dict, cfg: dict, ar: Areas, sizes: dict, arr: Arrays) -> None:
    ws, r_max = cfg["write_area_um2"], cfg["ratio_max"]
    s = Selection(run, ar, sizes, r_max)
    name = Path(run).name
    check_areas(t, ar, s.cells())
    form = next((f for f in ("each", "life") if f"_{f}_" in name), None)
    t.same("files", f"{name}: form", st.get("form"), form)

    # cells
    cols = s.columns()
    want = {wkey(w): table(s, w, cfg) for w in ws}
    t.tree("cells", f"{name} cells", st.get("cells"), want)
    near = sorted({f"{scn} {g} w {wkey(w)} {q}: {v:.6f}" for w in ws for scn, g in s.groups
                   for q, v in s.ratios(scn, g, w).items() if v is not None
                   and any(abs(v - x) < 2e-3 for x in cfg["counts_at"])})
    t.info.setdefault("ratios within 0.002 of a counted limit", {})[name] = near[:40]
    t.info.setdefault("groups whose two baselines have the same area", {})[name] = s.ties()

    # pairs
    mine = s.choices(2 ** 8 * 8 * FF_UM2)
    pairs = compare_choices(t, s, mine)
    val = [(ar.of(u), ar.of(m)) for u, m, _ in pairs.values()]
    dis = sorted({(u, m) for u, m, _ in pairs.values()})
    lim = [(r_max * a - b) / (1 - r_max) for a, b in val]
    per = {f"{u} > {m}": {"ratio": ar.of(m) / ar.of(u), "pairs": sum((a, b) == (u, m) for a, b, _ in pairs.values()),
                          "write_area_at_limit_um2": (r_max * ar.of(u) - ar.of(m)) / (1 - r_max)} for u, m in dis}
    rat = {}
    for w in ws:
        v = [(b + w) / (a + w) for a, b in val]
        rat[wkey(w)] = {**dist(v), "at_or_below": sum(x <= r_max for x in v)}
    P = {"pairs": len(val), "distinct_pairs": len(dis), "cells_U": len({u for u, _ in dis}),
         "cells_M": len({m for _, m in dis}), "per_pair": per, "ratio": rat,
         "ratio_distinct": dist([ar.of(m) / ar.of(u) for u, m in dis]), "write_area_at_limit_um2": dist(lim)}
    t.tree("pairs", f"{name} pairs", st.get("pairs"), P, floor=1.0)
    for (a, b), w0 in zip(val, lim):                                      # the limit area does bring the pair to the limit
        if w0 > -b:
            t.num("pairs", f"{name}: ratio at the write area of the limit", (b + w0) / (a + w0), r_max)

    # write path
    extra_area, own_area = write_path(t, name, st, s, pairs, cfg)

    # arrays
    rows = {}
    for r in (st.get("arrays") or {}).get("rows") or []:
        k = (r.get("scenario"), r.get("group"), r.get("dataset"))
        if k in rows:
            t.count("arrays", False, f"{name} row {'|'.join(map(str, k))}", "twice", "once")
        rows[k] = r
    t.same("arrays", f"{name}: cases", len(rows), len(s.groups) * len(sizes))
    summ, res, ties = {}, {}, []
    steps = {**{wkey(w): w for w in ws}, **extra_area}
    for (scn, g), (U, M) in s.groups.items():
        for ds, z in sizes.items():
            w_ = f"{name} {scn}|{g}|{ds}"
            q = summ.setdefault(f"{scn}|{ds}", {"cases": 0, "cells": z["N"], **{w: {b: [] for b in cfg["boxes"]}
                                                                              for w in steps}})
            q["cases"] += 1
            row = {"scenario": scn, "group": g, "dataset": ds, "cells": z["N"]}
            for w, more in steps.items():
                row[w] = {}
                for b in cfg["boxes"]:
                    rob, pos, m, near = arr.solve(U, M, ar, z["N"], more, b)
                    row[w][b] = {"robust": rob, "possible": pos, "common_block_um2": m}
                    q[w][b].append((rob, pos, m))
                    if near:
                        ties.append(f"{w_} {b} {w}")
            res[(scn, g, ds)] = row
            if (scn, g, ds) not in rows:
                t.count("arrays", False, w_, None, "a row")
            else:
                t.tree("arrays", w_, rows[(scn, g, ds)], row, floor=z["N"])
    S = {}
    for k, q in summ.items():
        S[k] = {"cases": q["cases"], "cells": q["cells"]}
        for w in steps:
            S[k][w] = {}
            for b in cfg["boxes"]:
                v = q[w][b]
                blk = [m / q["cells"] for r, _, m in v if r]
                S[k][w][b] = {"robust": sum(x[0] for x in v), "possible": sum(x[1] for x in v),
                              "common_block_per_cell_um2": dist(blk) if blk else None}
    t.tree("arrays", f"{name} summary", (st.get("arrays") or {}).get("summary"), S, floor=1.0)
    extra = sorted(set(st.get("arrays") or {}) - {"rows", "summary"})
    t.same("arrays", f"{name}: entries of the arrays without a counterpart", extra, [])
    if ties:
        t.notes.append(f"{name}: {len(ties)} array values within 1e-7 of the limit, e.g. {ties[0]}")
    changed = {}                                                          # robust cases with my own boxes (information)
    for w, more in own_area.items():
        n = {}
        for (scn, g), (U, M) in s.groups.items():
            for ds, z in sizes.items():
                a, b = (arr.solve(U, M, ar, z["N"], x, "full")[0] for x in (extra_area[w], more))
                e = n.setdefault(f"{scn}|{ds}", [0, 0])
                e[0], e[1] = e[0] + a, e[1] + b
        changed.update({f"{w} {k}": v for k, v in n.items() if v[0] != v[1]})
    t.info.setdefault("robust cases (full box) that my own boxes above other blocks change: run, own", {})[name] = changed
    # a write area w equals a common block of N w: the block falls by w per cell
    for (scn, g, ds), row in res.items():
        for b in cfg["boxes"]:
            r0 = row[wkey(ws[0])][b]
            for w in ws[1:]:
                left = None if r0["common_block_um2"] is None else r0["common_block_um2"] - (w - ws[0]) * sizes[ds]["N"]
                if left is not None and abs(left) > 1e-6 * sizes[ds]["N"]:
                    t.same("arrays", f"{name} {scn}|{g}|{ds} {b}: robust at {w:g} um2 as the block without a write area says",
                           rows.get((scn, g, ds), {}).get(wkey(w), {}).get(b, {}).get("robust"), left > 0)

    # labels
    q1 = held(want, ws, cfg)
    t.tree("labels", f"{name} Q1f", st.get("Q1f"), q1)
    dev = [abs(ar.of(m) / ar.of(u) - r) / r for u, m, r in pairs.values() if isinstance(r, float)]
    r2 = {"pairs": len(pairs), "largest_rel": None, "pass": len(dev) == len(pairs) and max(dev, default=0) <= cfg["reproduction_rel"]}
    st2 = dict(st.get("R2f") or {})
    t.same("labels", f"{name} R2f: a largest deviation within the limit",
           isinstance(st2.get("largest_rel"), (int, float)) and 0 <= st2["largest_rel"] <= cfg["reproduction_rel"], r2["pass"])
    st2["largest_rel"] = None
    t.tree("labels", f"{name} R2f", st2, r2)
    ref = S5T_RUNS.get(run)
    if ref:
        old, bad = {}, []
        for r in jload(ROOT / ref / "arrays" / "decision.json")["rows"]:
            if r["bound"] == "shared":
                old[(r["scenario"], r["group"], r["dataset"])] = r
        t.same("reference", f"{name}: cases of S5t with one shared table", len(old), len(res))
        for k, row in res.items():
            for b in cfg["boxes"]:
                for q in ("robust", "possible"):
                    if not t.same("reference", f"{name} {'|'.join(k)} {b}: {q} in S5t and here",
                                  old.get(k, {}).get(b, {}).get(q), row[wkey(ws[0])][b][q]):
                        bad.append(k)
        t.tree("labels", f"{name} R1f", st.get("R1f"), {"reference": ref, "compared": len(res), "differ": [],
                                                       "pass": not bad})
    elif st.get("R1f") is not None:
        r1 = st["R1f"]
        t.same("labels", f"{name} R1f: no failure stored", bool(r1.get("pass", True)) and not r1.get("differ"), True)
        t.notes.append(f"{name}: R1f is defined for the selections of S5p only; stored: {short(r1)}")
    left = sorted(set(st) - {"form", "cells", "pairs", "arrays", "placed", "write_path", "Q1f", "R1f", "R2f", "R4f"})
    t.same("files", f"{name}: entries without a counterpart", left, [])
    t.info.setdefault("smallest-baseline counts at 0.80, better tied / all tied", {})[name] = {
        f"{scn}|{tgt}": {wkey(w): [want[wkey(w)][f"{scn}|{tgt}"][q][wkey(r_max)] for q in
                                   ("smallest_counts", "smallest_all_counts")] for w in ws} for scn, tgt in cols}


def table(s: Selection, added, cfg: dict) -> dict:
    """Ratios and counts of every scenario and target."""
    one = {}
    for (scn, tgt), groups in s.columns().items():
        tab = {g: s.ratios(scn, g, added) for g in groups}
        e = one[f"{scn}|{tgt}"] = {q: {g: tab[g][q] for g in groups} for q in ("smallest", "smallest_all", "same_node")}
        for q in ("smallest", "smallest_all", "same_node"):
            v = [x for x in e[q].values() if x is not None]
            e[f"{q}_counts"] = {**{wkey(x): sum(y <= x for y in v) for x in cfg["counts_at"]}, "groups": len(groups)}
    return one


def held(want: dict, steps: list, cfg: dict) -> dict:
    """Largest step up to which enough groups meet the limit against all baselines of the smallest area."""
    out = {}
    for k in want[wkey(steps[0])]:
        n = 0
        while n < len(steps) and want[wkey(steps[n])][k]["smallest_all_counts"][wkey(cfg["ratio_max"])] >= cfg["groups_needed"]:
            n += 1
        out[k] = f"HELD_TO_{steps[n - 1]:g}" if n else "NOT_HELD"
    return out


def drive(devices: list, tag: str, vdd: float, gate: float, drain: float) -> list:
    """Drain current (uA) of 1.8 V nMOS devices (W, L in um), source and body at ground."""
    m = re.fullmatch(r"([a-z]{2})(m?)(\d+)(?:_v(\d+))?", tag)
    corner, temp = m.group(1), (-1 if m.group(2) else 1) * float(m.group(3))
    if m.group(4) and abs(int(m.group(4)) / 100.0 - vdd) > 1e-9:
        raise Missing(f"supply of {tag} is not {vdd}")
    lib = ROOT / MODELS.format(corner)
    if not lib.exists():
        raise Missing(f"device models of {corner}")
    net = ["* drive currents", f'.include "{lib.resolve()}"', f".temp {temp:g}", f"vg g 0 {gate * vdd:.12g}", "vs s 0 0"]
    for i, (w, l) in enumerate(devices):
        net += [f"vd{i} d{i} 0 {drain * vdd:.12g}", f"x{i} d{i} g 0 0 sky130_fd_pr__nfet_01v8 w={w:.6g} l={l:.6g}"]
    v = run_netlist("\n".join([*net, ".dc vs 0 1 1", ".end"]) + "\n")
    return [-1e6 * float(v[f"i(vd{i})"][0]) for i in range(len(devices))]


def size(ks: str) -> tuple:
    return tuple(float(x) for x in ks.split("|")[5:])


GAP_UM2 = 0.05                                     # an own box above other blocks may be smaller by this much
PLACERS = {}


def placer(s: Selection, ks: str):
    z = s.ar.rec[s.ar.key(ks)][1]["sizes_nm"]
    k = tuple(sorted(z.items()))
    if k not in PLACERS:
        PLACERS[k] = PL.Placer(z)
    return PLACERS[k]


def wider(s: Selection, ks: str, w: int) -> dict:
    """Smallest placement with a divider of w nm."""
    z = dict(s.ar.rec[s.ar.key(ks)][1]["sizes_nm"], wd=w)
    k = tuple(sorted(z.items()))
    if k not in PLACERS:
        PLACERS[k] = PL.Placer(z)
    return PLACERS[k]


def check_placement(t: Ledger, name: str, st: dict, s: Selection, need: dict) -> tuple:
    """Tests every stored placement; need: {cell: {kind: widths}}. Returns {(cell, kind, width): area (um2)} for the numbers
    that follow, and the same with my own boxes above other blocks."""
    p, area, own = "placement", {}, {}
    stored = {}
    for e in st.get("placed") or []:
        k = (e.get("cell"), e.get("kind"), e.get("width_nm"))
        t.same(p, f"{name} {k}: placed once", k in stored, False)
        stored[k] = e
    keys = [(ks, "plain", None) for ks in sorted(need)] + [(ks, kind, w) for ks in sorted(need) for kind in ("row", "above", "wider")
                                                         for w in sorted(need[ks]["write" if kind != "wider" else "wider"])]
    t.same(p, f"{name}: cells and widths that were placed", sorted(map(str, stored)), sorted(map(str, keys)))
    gaps, larger, off, worse = [], [], [], {}
    for ks, kind, w in keys:
        e, at = stored.get((ks, kind, w)) or {}, f"{name} {ks}, {kind} {w or ''}"
        text, box = str(e.get("variant")), [e.get("w_nm"), e.get("h_nm")]
        t.same(p, f"{at}: entries", sorted(e), ["area_nm2", "area_um2", "cell", "h_nm", "kind", "variant", "w_nm", "width_nm"])
        t.num(p, f"{at}: area of the record (um2)", e.get("area_um2"), (box[0] or 0) * (box[1] or 0) / 1e6)
        t.num(p, f"{at}: area of the record (nm2)", e.get("area_nm2"), (box[0] or 0) * (box[1] or 0))
        pl = wider(s, ks, w) if kind == "wider" else placer(s, ks)
        try:
            if kind == "above":
                named = pl.named_above(text, w)
                fit = [n for n in named if list(n[:2]) == box]
                t.same(p, f"{at}: box of the placement that the record names (nm)", box, list(fit[0][:2]) if fit else list(named[0][:2]))
                t.same(p, f"{at}: the named placement keeps the spacing rules", bool(named[0][2]), True)
            else:
                t.same(p, f"{at}: box of the placement that the record names (nm)", box,
                       list(pl.named(text, w if kind == "row" else None)))
        except (KeyError, AttributeError, ValueError):
            t.count(p, False, f"{at}: placement that the record names", text, "a readable one")
        if kind != "above":
            m = pl.smallest(w if kind == "row" else None)["area_um2"]
            t.num(p, f"{at}: smallest placement (um2)", e.get("area_um2"), m)
            area[(ks, kind, w)] = own[(ks, kind, w)] = m
            continue
        have = min(float(e.get("area_um2") or math.inf), area[(ks, "row", w)])
        if e.get("area_um2") and e["area_um2"] > area[(ks, "row", w)] + 1e-9:
            worse[f"{ks} W {w} nm"] = [e["area_um2"], area[(ks, "row", w)]]
        m = pl.above(w)
        area[(ks, kind, w)], own[(ks, kind, w)] = have, m["area_um2"]
        gap = have - m["area_um2"]
        t.count(p, -1e-9 <= gap <= GAP_UM2, f"{at}: smallest box of an own search (um2), {m['variant']}", have, m["area_um2"])
        gaps.append((round(gap, 4), f"{ks} W {w} nm"))
    for ks in sorted(need):
        c = s.ar.rec[s.ar.key(ks)][1]
        low, m = min(x["lower_bound_um2"] for x in c["tried"]), area[(ks, "plain", None)]
        t.num(p, f"{name} {ks}: placement as it is against the layout search (um2)", m, low)
        off.append(abs(m - low))
        larger.append((round(s.ar.of(ks) - m, 6), m, ks))
    up = [v / m for v, m, _ in larger if v > 1e-9]
    t.info.setdefault("drawn cell less its smallest placement (um2)", {})[name] = {k: v for v, _, k in sorted(larger, reverse=True)
                                                                                 if v > 1e-9}
    g = [x for x, _ in gaps]
    t.info.setdefault("own search above other blocks against the stored placement", {})[name] = {
        "placements": len(g), "smaller by more than 0.001 um2": sum(x > 1e-3 for x in g), f"by more than {GAP_UM2} um2": sum(
            x > GAP_UM2 for x in g), "these (um2)": {k: x for x, k in sorted(gaps, reverse=True) if x > GAP_UM2},
        "stored box larger than the one in the row (the smaller one is used): above, row": worse}
    t.tree("labels", f"{name} R4f", st.get("R4f"), {
        "cells": len(need), "largest_um2": max(off) if max(off) > 1e-6 else 0.0, "pass": max(off) <= 1e-6,
        "drawn_above_placement": {"cells": len(up), "largest_rel": max(up, default=0.0)}}, floor=1.0)
    return area, own


def width_for(rest: float, wide: list, i_w: list):
    """Smallest width (nm) of the list that delivers the rest; None where the divider is enough."""
    if rest <= 0:
        return None
    for n, i in zip(wide, i_w):
        if i >= rest:
            return n
    raise Missing(f"a write transistor for {rest:.0f} uA")


def wider_widths(ks: str, own: float, target: float, w: dict) -> list:
    """Widths (nm) of a wider divider in the order of their test."""
    w0 = size(ks)[0]
    out = [5 * math.ceil(round(1000 * w0 * target / own * x / 5, 6)) for x in w["wider_steps"]]
    return [x for x in out if x <= 1000 * w0 * w["wider_divider_up_to"] + 1e-6]


def write_path(t: Ledger, name: str, rec: dict, s: Selection, pairs: dict, cfg: dict) -> tuple:
    """Checks the write path; returns the added area per cell for every point, placement and current, and that with my own
    boxes above other blocks."""
    p, w, st = "write_path", cfg["write_path"], rec.get("write_path") or {}
    dev, cells = w["write_device"], sorted(s.cells())
    wide = [int(round(1000 * x)) for x in dev["w_um"]]
    t.same(p, f"{name}: points", sorted(st), sorted(w["points"]))
    kind = sorted({size(k) for k in cells})
    drives, needs, need = {}, {}, {k: {"write": set(), "wider": set()} for k in cells}
    for pt, (tag, vdd) in w["points"].items():
        cur = drive(kind + [(x, dev["l_um"]) for x in dev["w_um"]], tag, vdd, w["gate_over_vdd"], w["drain_over_vdd"])
        of, i_w = dict(zip(kind, cur)), cur[len(kind):]
        drives[pt] = ({k: of[size(k)] for k in cells}, i_w)
        ask = {(size(k), i): wider_widths(k, of[size(k)], i, w) for k in cells for i in w["currents_ua"] if i > of[size(k)]}
        flat = sorted({(x / 1000.0, z[1]) for (z, _), v in ask.items() for x in v})
        got = dict(zip(flat, drive(flat, tag, vdd, w["gate_over_vdd"], w["drain_over_vdd"]))) if flat else {}
        needs[pt] = {}
        for i in w["currents_ua"]:
            q = needs[pt][wkey(i)] = {}
            for k in cells:
                if i <= of[size(k)]:
                    q[k] = None
                    continue
                new = next((x for x in ask[(size(k), i)] if got[(x / 1000.0, size(k)[1])] >= i), None)
                q[k] = {"write_nm": width_for(i - of[size(k)], wide, i_w), "divider_nm": new}
                need[k]["write"].add(q[k]["write_nm"])
                need[k]["wider"] |= {new} if new else set()
    area, own = check_placement(t, name, rec, s, need)

    def added(src: dict, k: str, q, mode: str) -> tuple:
        """(added area, ways that give it)."""
        if q is None:
            return 0.0, {"none"}
        a0 = src[(k, "plain", None)]
        v = {"write": src[(k, mode, q["write_nm"])] - a0}
        if q["divider_nm"]:
            v["wider"] = src[(k, "wider", q["divider_nm"])] - a0
        low = min(v.values())
        # a cell placed freely can come out smaller than the plain one in a row; the added area is then zero
        return max(low, 0.0), {n for n, x in v.items() if x - low <= 1e-9}

    out, mine, info = {}, {}, {}
    for pt in w["points"]:
        e, at = st.get(pt) or {}, f"{name} {pt}"
        div, i_w = drives[pt]
        t.same(p, f"{at}: entries", sorted(e), sorted(("divider_ua", "write_device_ua", "need", "row", "above")))
        t.tree(p, f"{at}: current of the dividers (uA)", e.get("divider_ua"), div, 1e-5)
        t.tree(p, f"{at}: current of the write transistors (uA)", e.get("write_device_ua"),
               dict(zip((wkey(x) for x in dev["w_um"]), i_w)), 1e-5)
        t.same(p, f"{at}: the current grows with the width", bool(np.all(np.diff(i_w) > 0)), True)
        t.tree(p, f"{at}: widths", e.get("need"), needs[pt])
        for mode in ("row", "above"):
            z, am = e.get(mode) or {}, f"{at} {mode}"
            t.same(p, f"{am}: entries", sorted(z), ["Q2f", "added", "cells", "pairs"])
            tabs, dst, ours = {}, {}, {}
            for i in w["currents_ua"]:
                c, a = wkey(i), {}
                have = (z.get("added") or {}).get(c) or {}
                t.same(p, f"{am} {c} uA: cells", sorted(have), cells)
                for k in cells:
                    a[k], ways = added(area, k, needs[pt][c][k], mode)
                    x = have.get(k) or {}
                    t.num(p, f"{am} {c} uA {k}: added area (um2)", x.get("um2"), a[k], floor=1.0)
                    t.count(p, x.get("way") in ways and sorted(x) == ["um2", "way"], f"{am} {c} uA {k}: way", x.get("way"), sorted(ways))
                tabs[c] = table(s, a, cfg)
                dst[c] = dist([(s.ar.of(m) + a[m]) / (s.ar.of(u) + a[u]) for u, m, _ in pairs.values()])
                out[f"{pt}_{mode}_{c}ua"] = a
                b = mine[f"{pt}_{mode}_{c}ua"] = {k: added(own, k, needs[pt][c][k], mode)[0] for k in cells}
                ours[c] = table(s, b, cfg)
            t.tree(p, f"{am}: cells", z.get("cells"), tabs)
            t.tree(p, f"{am}: pairs", z.get("pairs"), dst)
            q2 = held(tabs, w["currents_ua"], cfg)
            t.tree("labels", f"{am} Q2f", z.get("Q2f"), q2)
            if mode == "above":
                r = wkey(cfg["ratio_max"])
                info[pt] = {"Q2f with my own boxes": held(ours, w["currents_ua"], cfg), "Q2f of the run": q2,
                            "groups at the limit that differ": {f"{k} {c} uA": [tabs[c][k]["smallest_all_counts"][r], ours[c][k][
                                "smallest_all_counts"][r]] for c in tabs for k in tabs[c]
                                if tabs[c][k]["smallest_all_counts"][r] != ours[c][k]["smallest_all_counts"][r]}}
    t.info.setdefault("write transistors above other blocks", {})[name] = info
    return out, {k: v for k, v in mine.items() if "_above_" in k}


def marginal(ar: Areas) -> dict:
    """Drawn area against footprint over the clean layouts: ratio of the two, and slope of a straight line."""
    out = {}
    for fam in "UM":
        v = np.array([(c["footprint_um2"], c["area_um2"]) for k, (_, c) in ar.rec.items() if k[0] == fam and c.get("footprint_um2")])
        b, a = np.polyfit(v[:, 0], v[:, 1], 1)
        out[fam] = {"cells": len(v), "median of area over footprint": round(float(np.median(v[:, 1] / v[:, 0])), 4),
                    "slope": round(float(b), 4), "offset (um2)": round(float(a), 3)}
    return out


def check(t: Ledger, run: Path, lp: int) -> None:
    cfg = jload(ROOT / CONFIG)
    dec = jload(run / "decision_s6f.json")
    t.tree("files", "config_used.json", jload(run / "config_used.json"), cfg)
    t.same("files", "experiment", dec.get("experiment"), "S6f")
    t.same("files", "hash of the plan", (dec.get("sha256") or {}).get(CONFIG), sha(ROOT / CONFIG))
    sels = dec.get("selections") or {}
    if not sels:
        raise Missing("the decision holds no selection")
    inputs = dec.get("inputs") or {}
    for f, h in inputs.items():
        t.same("files", f"hash of the input {f}", h, sha(ROOT / f))
    for r in sels:
        t.same("files", f"{r}: selections among the hashed inputs", f"{r}/sel/selections.json" in inputs, True)

    s5t = jload(ROOT / S5T_PLAN)
    runs = list(s5t["layout_runs"]) + [f"{r}/sel" for r in (*S5T_RUNS, *sels)]
    ar = Areas(list(dict.fromkeys(runs)))
    sizes = X.read_datasets(ROOT / s5t["e6_overhead"])
    b = jload(ROOT / s5t["s5g_run"] / "periphery.json")["bounds_um2"]
    boxes = {"full": [list(b["T"]), [0.0, b["M0"][1]], [0.0, b["S_dac"][1]]]}
    boxes["external_supplies"] = [*boxes["full"][:2], [0.0, 0.0]]
    t.same("files", "boxes of the plan", cfg["boxes"], list(BOXES))
    t.same("files", "limit of the ratio as in S5t", cfg["ratio_max"], s5t["r_max"])
    arr = Arrays(boxes, cfg["ratio_max"], lp)
    done = []
    for r, st in sels.items():
        try:
            check_selection(t, r, st, cfg, ar, sizes, arr)
            done.append(r)
        except (Missing, KeyError, TypeError, ValueError, AttributeError) as err:
            t.count("files", False, f"{r}: cannot be evaluated: {type(err).__name__}: {err}", None, "a complete record")
    t.count("arrays", arr.lp_dev <= 1e-7, "vertices against linear programs, largest relative deviation", arr.lp_dev, 0.0)
    bad = [v for r in sels for v in [(sels[r] or {}).get("R1f") or {"pass": True}, (sels[r] or {}).get("R2f") or {}, (sels[r] or {}).get("R4f") or {}]
           if v.get("pass") is not True]
    t.same("labels", "gate", dec.get("gate"), not bad)
    t.info["selections"] = done
    t.info["array cases solved"] = {"distinct": len(arr.cache), "with linear programs": arr.lp_n,
                                    "largest relative deviation": arr.lp_dev}
    left = sorted(set(dec) - {"experiment", "selections", "inputs", "gate", "sha256", "end_jst", "start_jst"})
    t.same("files", "entries of the decision without a counterpart", left, [])
    t.info["drawn area against footprint"] = marginal(ar)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--out")
    ap.add_argument("--lp", type=int, default=60)
    a = ap.parse_args()
    t0 = time.time()
    run = Path(a.run) if Path(a.run).is_absolute() else ROOT / a.run
    t = Ledger()
    try:
        check(t, run, a.lp)
    except (Missing, KeyError, TypeError, ValueError, AttributeError, OSError, RuntimeError) as err:
        t.count("files", False, f"the run cannot be evaluated: {type(err).__name__}: {err}", None, "complete files")
    n, d = sum(e["compared"] for e in t.parts.values()), t.differ()
    parts = ("files", "areas", "cells", "pairs", "arrays", "placement", "write_path", "labels")
    empty = [p for p in parts if not t.parts.get(p, {}).get("compared")]
    ok = d == 0 and not empty
    out = {"check": "R3f of S6f", "run": run.name, "pass": ok, "values_compared": n, "values_that_differ": d,
           "parts_without_a_value": empty, "parts": t.parts, "information": t.info, "notes": t.notes}
    path = Path(a.out) if a.out else run / "independent_check.json"
    path = path if path.is_absolute() else ROOT / path
    if path.parent.is_dir():
        path.write_text(json.dumps(out, indent=1, default=plain) + "\n", encoding="utf-8")
    else:
        print(f"no folder {path.parent.name}: nothing is written")
    print(f"S6f independent check of {run.name} ({time.time() - t0:.0f} s)")
    for p, e in t.parts.items():
        print(f"  {p:10s} compared {e['compared']:6d}   differ {e['differ']:4d}")
        for m in e["first"][:4]:
            print(f"     {m['what']}: stored {m['stored']}, recomputed {m['recomputed']}"[:300])
    for x in t.notes:
        print("  note:", x)
    print(f"values compared {n}, differ {d}")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
