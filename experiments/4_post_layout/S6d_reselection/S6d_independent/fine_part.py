"""Part A of the check for the spaces of S6j (results/S6j_space_<stamp>): the co-design dividers in half steps.

Written from experiments/S6j_protocol.md, experiments/S6j_config.json, the S6d protocol and the stored files; I did not
read experiments/S6j_space.py. The class is SpaceCheck of space_part.py with these parts of its own:

  rows     every combination of the W and L of the plan that is not in the old grid, for each node, D, pull-down and
           inverter of the co-design rows of S5m; its neighbours are the next old values of W and of L (two or four rows).
  screen   a row is out if its footprint exceeds area_um2, or if at some corner and supply no neighbour that counts there
           has an error within error_lsb. Error of a row: the smallest of its error columns, each at its largest over the
           reads at 27, -40 and 85 C after programming at 27 C. A neighbour counts if it has an operating point at the
           three temperatures and min(c14, c15) at 27 C is within the cutoff. Its values are those of the S6d space where
           it is stored there, else those of S5m (nonlinear columns at the supply node with the linear rule).
  drop     no stored row meets the rule for dropping a row: every error column above 0.33 LSB in at least one of the three
           reads, or min(c14, c15) at 27 C above the cutoff, or no operating point at one of the temperatures.
  R1j      supply node: the linear columns at P = R equal those of an S5m row with the same pull-down, inverter and D (they
           do not depend on the divider); input remap: own sweeps of the seeded rows.
  R2j      ratio of the error of a stored row to that of its best neighbour, over the rows whose best neighbour lies
           between ratios_from times the limit and the limit; the limit times the smallest ratio against 0.33 LSB.
  own law  seeded rows of six classes per corner (node; new in W, in L or in both), dropped rows (seeded ones and those
           with the best neighbours, apart for rows beside one without an operating point) and rows left out by the screen, by the reason that alone puts them out.
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np

import own_law as L
from space_part import (CUT, LIN, READ27, TOL_SAME, Old, SpaceCheck, gload, jload, num, sha)

CONFIG = "experiments/S6j_config.json"
PROTOCOL = "experiments/S6j_protocol.md"


def key(node, d, k, inv, w, l) -> str:
    return f"M|{node}|{d:g}|{k:g}|{inv}|{w:g}|{l:g}"


def is_fine(run: Path) -> bool:
    return run.name.startswith("S6j_space") or (run / "neighbours.json").exists()


class Fine:
    """The rows of the finer grid, their neighbours, and the screen."""

    def __init__(self, root: Path, fcfg: dict, cfg: dict, old: Old, inverters: dict, screen: bool = True):
        self.fcfg, self.old = fcfg, old
        m = [p for p in old.part if p[0] == "M"]
        ws, ls = [float(x) for x in fcfg["w_div_um"]], [float(x) for x in fcfg["l_div_um"]]
        self.w_old = [x for x in ws if x in {p[5] for p in m}]
        self.l_old = [x for x in ls if x in {p[6] for p in m}]
        self.w_all, self.l_all = ws, ls

        def near(x, olds, grid):
            i = grid.index(x)
            return [x] if x in olds else [grid[i - 1], grid[i + 1]]
        self.rows, self.nb, self.new_in = [], {}, {}
        for node, d, k, inv in sorted({p[1:5] for p in m}):
            for w in ws:
                for l in ls:
                    nw, nl = w not in self.w_old, l not in self.l_old
                    if not (nw or nl):
                        continue
                    r = key(node, d, k, inv, w, l)
                    self.rows.append(r)
                    self.new_in[r] = "W and L" if nw and nl else "W" if nw else "L"
                    self.nb[r] = [key(node, d, k, inv, a, b) for a in near(w, self.w_old, ws)
                                  for b in near(l, self.l_old, ls)]
        self.index = {r: i for i, r in enumerate(self.rows)}
        self.foot = np.array([L.cell_area(p[5], p[6], p[3], inverters[p[4]]) for p in map(L.parse, self.rows)])
        self.at = np.array([[old.index[x] for x in self.nb[r]] + [-1] * (4 - len(self.nb[r])) for r in self.rows])
        if screen:
            self.stored_values(root / fcfg["s6d_space"], cfg)
            self.run_screen()

    # ---------------------------------------------------------------- errors of the old grid as the screen takes them
    def stored_values(self, s6d: Path, cfg: dict) -> None:
        old, nc = self.old, len(L.COLS_ERR)
        sup = [i for i, p in enumerate(old.part) if p[:2] == ("M", "supply")]
        self.combos = list(cfg["combo_order"])
        self.err, self.err_s6d, self.usable, self.state, self.clip = {}, {}, {}, {}, {}
        for n in self.combos:
            v = np.stack([np.column_stack([old.col(n, k2, t, c) for c in L.COLS_ERR]) for _, k2, t in READ27])
            here = np.zeros(len(old.keys), bool)
            rows = gload(s6d / "space" / f"{n}.json.gz")["rows"]
            for i in sup:
                r = rows.get(old.keys[i])
                if r is None:
                    continue
                here[i] = True
                for j, (_, k2, t) in enumerate(READ27):
                    x = (r["iso"] if k2 == "iso" else r["pairs"] or {}).get(t)
                    v[j, i] = [math.nan] * nc if x is None else [num(x.get(c)) for c in L.COLS_ERR]
            del rows
            worst = np.max(v, axis=0)
            e = np.min(np.where(np.isfinite(worst), worst, np.inf), axis=1)
            cl = np.fmin(old.col(n, "iso", "27", "c15"), old.col(n, "iso", "27", "c14"))
            none = ~np.isfinite(np.stack([old.col(n, "iso", str(t), "e15") for t in L.TEMPS])).all(axis=0)
            pruned = np.array([x or "" for x in old.prune[n]])
            clipped = np.nan_to_num(cl, nan=0.0) > CUT["M"]
            self.err[n], self.usable[n], self.clip[n] = e, ~none & ~clipped, cl
            self.err_s6d[n] = np.where(here | np.array([p[1] != "supply" for p in old.part]), e, np.inf)
            self.state[n] = np.where(clipped, "clipped", np.where(np.char.startswith(pruned, "error"), "error",
                                                                  np.where(none, "no operating point", "error")))

    def best(self, n: str, err=None) -> np.ndarray:
        """Error of the best neighbour that counts at n; inf where none counts."""
        e = np.where(self.usable[n], (err or self.err)[n], np.inf)
        return np.min(np.where(self.at >= 0, e[self.at], np.inf), axis=1)

    # ---------------------------------------------------------------- the rule
    def run_screen(self) -> None:
        s = self.fcfg["screen"]
        lim = float(s["error_lsb"])
        big = self.foot > float(s["area_um2"])
        B = np.column_stack([self.best(n) for n in self.combos])
        out = (B > lim).any(axis=1)
        self.B = B
        self.kept = [r for r, a, b in zip(self.rows, big, out) if not a and not b]
        self.by_area = [r for r, a in zip(self.rows, big) if a]
        self.by_error = [r for r, a, b in zip(self.rows, big, out) if not a and b]
        only = (np.column_stack([self.best(n, self.err_s6d) for n in self.combos]) > lim).any(axis=1)
        self.kept_s6d_only = int((~big & ~only).sum())
        # the reason of a row left out by its neighbours, over all corners and supplies, and how close it is
        self.why = {}
        for r in self.by_error:
            i = self.index[r]
            nb = [x for x in self.at[i] if x >= 0]
            kinds, meas = {}, []
            for j, n in enumerate(self.combos):
                if B[i, j] <= lim:
                    continue
                st = {str(self.state[n][x]) for x in nb}
                kind = "error" if math.isfinite(B[i, j]) or "error" in st else (st.pop() if len(st) == 1 else "mixed")
                kinds.setdefault(kind, []).append(n)
                w = {"error": B[i, j], "clipped": min(float(self.clip[n][x]) for x in nb) / CUT["M"]}.get(kind, 1.0)
                meas.append((w, n, kind))
            k = next(iter(kinds)) if len(kinds) == 1 else "several"
            top = max(meas)
            w = min(top[0], 99.0) if k in ("error", "clipped") else float(len(meas))
            self.why[r] = (k, w, top[1])


class FineCheck(SpaceCheck):
    PART = "A (spaces of S6j)"
    NEW = "fine rows"
    CLOSED = "fine rows: footprint, static energy and switching points in closed form"
    AT_SUPPLY = ("R1j at the supply node: linear columns at P = R equal those of an S5m row with the same pull-down, "
                 "inverter and D")
    NONE_IS_OUT = ("dropped rows", "rows left out by the screen")
    MEASURE = "measure of the screen (error: LSB; clipped: over the cutoff; else corners at which it is out)"

    # ---------------------------------------------------------------- files
    def files(self) -> None:
        super().files()
        if not (self.run / "neighbours.json").exists():
            self.missing("neighbours.json is not there")

    def load(self) -> bool:
        T, run, cfg = self.T, self.run, self.cfg
        self.files()
        if not all((run / f).exists() for f in ("rows.json", "plan.json", "neighbours.json", "config_used.json")):
            return False
        self.fcfg = jload(self.root / CONFIG)
        T.same("config_used.json is the plan of S6j", self.fcfg, jload(run / "config_used.json"), "config_used.json")
        self.rows, self.plan = jload(run / "rows.json"), jload(run / "plan.json")
        T.same("plan: corners and supplies", list(cfg["combo_order"]), list(self.plan["combos"]), "plan.json")
        s6d = self.fcfg["s6d_space"]
        T.same("the S6d space passed its own checks", True, jload(self.root / s6d / "check.json").get("pass"), s6d)
        self.old = Old(self.root / cfg["s5m_run"])
        want = {f"{r}/space/{n}.json.gz" for r in (cfg["s5m_run"], s6d) for n in cfg["combo_order"]}
        st = self.plan.get("inputs", {})
        T.same("inputs are the files of S5m and S6d", sorted(want), sorted(st), "plan.json")
        for f in sorted(want & set(st)):
            T.same("inputs are the files of S5m and S6d", sha(self.root / f), st[f], f)
        return self.load_spaces(list(cfg["combo_order"]))

    # ---------------------------------------------------------------- which rows
    def check_rows(self) -> None:
        T = self.T
        F = self.F = Fine(self.root, self.fcfg, self.cfg, self.old, self.c["inverters"])
        ro, rn = self.rows["old"], self.rows["new"]
        T.same("rows.json: no row twice, no row of the old grid", [len(set(rn)), 0, []],
               [len(rn), sum(k in self.old.index for k in rn), list(ro)], "rows.json")
        m, s = set(F.kept), set(rn)
        it = T.item("screen: fine rows", "exact")
        it["compared"] += len(m | s)
        for what, x in (("that the rule keeps are not in rows.json", sorted(m - s)),
                        ("of rows.json are left out by the rule", sorted(s - m))):
            if x:
                it["differ"] += len(x)
                T.fail(f"screen: {len(x)} rows {what}, e.g. {x[:3]}")
        mine = {"all": len(F.rows), "area": len(F.by_area), "error": len(F.by_error), "kept": len(F.kept)}
        T.same("screen: counts of the plan", mine, self.plan.get("screened"), "plan.json")
        x = re.search(r"(\d+) rows, (\d+) out for the footprint, (\d+) for the error, (\d+) to evaluate",
                      (self.root / PROTOCOL).read_text(encoding="utf-8"))
        T.same("screen: counts of the protocol", list(mine.values()), [int(v) for v in x.groups()] if x else None, PROTOCOL)
        nb = jload(self.run / "neighbours.json")
        T.same("neighbours.json holds the rows of rows.json", [], sorted(set(nb) ^ s)[:5], "neighbours.json")
        it = T.item("neighbours of every row", "exact")
        for r in sorted(set(nb) & set(F.nb)):
            it["compared"] += 1
            if sorted(nb[r]) != sorted(F.nb[r]):
                it["differ"] += 1
                T.fail(f"neighbours of {r}: mine {F.nb[r]}, stored {nb[r]}")
        why = {}
        for k, _, _ in F.why.values():
            why[k] = why.get(k, 0) + 1
        i05 = [i for i, p in enumerate(self.old.part) if p[0] == "M" and p[6] == min(F.l_old)]
        lim = float(self.fcfg["screen"]["error_lsb"])
        ok05 = int(np.logical_and.reduce([F.usable[n][i05] & (F.err[n][i05] <= lim) for n in F.combos]).sum())
        self.info["screen"] = {"counts": mine, "left out by the neighbours, by reason": why,
                               "kept if a supply neighbour without a value in the S6d space did not count":
                               F.kept_s6d_only, f"old rows with L = {min(F.l_old):g} um within the limit everywhere": ok05}
        T.note(f"screen: {sum(v for k, v in why.items() if k != 'error')} of {len(F.by_error)} rows left out 'for the error' "
               f"are out (also or only) at corners where no neighbour counts (clipped or without an operating point); R2j says "
               f"nothing about them, seeded ones are recomputed below ({why})")
        if F.kept_s6d_only != len(F.kept):
            T.note(f"screen: the plan does not say which values a supply neighbour has that the S6d space does not hold. "
                   f"rows.json equals the rule with the values of S5m (linear rule); without them {F.kept_s6d_only} rows "
                   f"would be kept")
        below = [x for x in sorted({p[6] for p in self.old.part if p[0] == 'M'}) if x < min(F.l_old)]
        if below and ok05:
            T.note(f"grid: no half step between L = {max(below):g} and {min(F.l_old):g} um, although {ok05} rows with L = "
                   f"{min(F.l_old):g} um are within {lim:g} LSB at every corner and supply")
        self.S = {"base": {}}
        self.check_presence(ro, rn)
        self.check_drop_rule()

    def check_drop_rule(self) -> None:
        """No stored row meets the rule for dropping a row."""
        T, lim = self.T, float(self.cfg["prune_lsb"])
        it = T.item("stored rows do not meet the rule for dropping", "rule")
        for n in self.combos:
            keys = list(self.d[n]["rows"])
            v = np.stack([self.arr(n, keys, k2, t, L.COLS_ERR) for _, k2, t in READ27])
            c = self.arr(n, keys, "iso", "27", ("c14", "c15"))
            none = ~np.isfinite(np.column_stack([self.arr(n, keys, "iso", str(t), ("e15",)) for t in L.TEMPS])).all(axis=1)
            with np.errstate(invalid="ignore"):
                by_err = (np.max(v, axis=0) > lim).all(axis=1)
                by_clip = np.min(c, axis=1) > CUT["M"]
            it["compared"] += len(keys)
            for name, bad in (("no operating point", none), ("every error column above the limit", by_err),
                              ("clipping above the cutoff", by_clip)):
                bad = np.flatnonzero(bad)
                it["differ"] += len(bad)
                if len(bad):
                    T.fail(f"{n}: {len(bad)} stored rows should have been dropped ({name}), e.g. "
                           f"{[keys[i] for i in bad[:3]]}")

    # ---------------------------------------------------------------- R2j
    def check_ratios(self) -> None:
        T, F = self.T, self.F
        sc, prune = self.fcfg["screen"], float(self.cfg["prune_lsb"])
        lim, lo = float(sc["error_lsb"]), float(sc["ratios_from"]) * float(sc["error_lsb"])
        self.r2j, every, self.low = {}, [], {}
        for n in self.combos:
            keys = [k for k in self.d[n]["rows"] if k in F.index]
            v = np.stack([self.arr(n, keys, k2, t, L.COLS_ERR) for _, k2, t in READ27])
            e = np.min(np.max(v, axis=0), axis=1)
            b = F.B[[F.index[k] for k in keys], F.combos.index(n)]
            # smallest ratio outside the band as well, per node and per node and divider: an error with a minimum between two
            # old lengths can lie far below both neighbours
            for k, x in zip(keys, np.where(np.isfinite(e) & np.isfinite(b), e / b, np.inf)):
                p = L.parse(k)
                for q in (p[1], (p[1], p[5], p[6])):
                    if x < self.low.get(q, (math.inf,))[0]:
                        self.low[q] = (float(x), n, k)
            band = np.flatnonzero((b >= lo) & (b <= lim) & np.isfinite(e))
            r = e[band] / b[band]
            every += list(r)
            j = int(np.argmin(r)) if len(r) else None
            node = {q: [float(x) for x, i in zip(r, band) if L.parse(keys[i])[1] == q] for q in ("dac_remap", "supply")}
            self.r2j[n] = {"rows in the band": len(band), "smallest ratio": None if j is None else float(r[j]),
                           "row": None if j is None else keys[band[j]], "its error": None if j is None else float(e[band[j]]),
                           "per node": {q: [len(x), min(x) if x else None] for q, x in node.items()}}
        x = [(v["smallest ratio"], n, v["row"]) for n, v in self.r2j.items() if v["row"]]
        it = T.item("R2j: limit times the smallest ratio at least 0.33 LSB", prune)
        if not x:
            self.missing("R2j: no row of the run lies in the band")
        else:
            it["compared"] += 1
            if min(x)[0] * lim < prune:
                it["differ"] += 1
                T.fail(f"R2j: {min(x)[2]} at {min(x)[1]}: ratio {min(x)[0]:.4f}, times {lim:g} LSB below {prune:g}")
        reach = [k for k, (why, w, _) in F.why.items() if why == "error" and w * self.expected(k) <= prune]
        worst = min((self.low[q] for q in ("dac_remap", "supply") if q in self.low), default=None)
        if worst and worst[0] * lim < prune:
            T.note(f"R2j: over all best neighbours, not only those in the band, the smallest ratio is {worst[0]:.3f} "
                   f"({worst[2]} at {worst[1]}); a limit of {prune / worst[0]:.2f} LSB would be safe. {len(reach)} rows left out "
                   f"for the error alone could then lie within {prune:g} LSB")
        q = np.array(every) if every else np.array([math.nan])
        self.info["R2j"] = {"smallest": min(x) if x else None, "limit times ratio (LSB)": min(x)[0] * lim if x else None,
                            "ratios in the band": {"n": len(every), "1 %": float(np.percentile(q, 1)),
                                                   "median": float(np.median(q)), "max": float(np.max(q))},
                            "smallest ratio at any best neighbour": {q: v for q, v in self.low.items() if isinstance(q, str)},
                            "rows left out for the error alone within reach of the measured ratios": len(reach),
                            "per corner and supply": self.r2j}

    def expected(self, k: str) -> float:
        """Smallest ratio measured for this node and divider, else for the node."""
        p = L.parse(k)
        return min(self.low.get((p[1], p[5], p[6]), self.low.get(p[1], (1.0,)))[0], 1.0)

    # ---------------------------------------------------------------- seeded rows
    def kept_class(self, k: str) -> tuple:
        return (L.parse(k)[1], self.F.new_in.get(k, "?"))

    def dead_class(self, n: str, k: str) -> tuple:
        """Node, and whether every neighbour has an operating point at n: beside one without, a small error of the others
        says nothing against the drop."""
        st = self.F.state[n]
        i = [x for x in self.F.at[self.F.index[k]] if x >= 0]
        return (L.parse(k)[1], "neighbours usable" if all(st[x] != "no operating point" for x in i) else "beside a limit")

    def dead_rows(self, n: str, rows: list, m: int, rng) -> list:
        """Dropped rows: those with the best neighbours at n (the least expected to be out), and seeded ones."""
        i = self.F.combos.index(n)
        near = sorted(rows, key=lambda k: (self.F.B[self.F.index[k], i], k))[:m]
        rest = sorted(set(rows) - set(near))
        return near + [rest[j] for j in sorted(rng.choice(len(rest), min(m, len(rest)), replace=False))]

    def left_rows(self, jobs: dict) -> None:
        """Rows left out by the screen: per reason, node and D those closest to being kept; for the error by the value of the
        best neighbour times the smallest ratio measured for the node and divider."""
        by = {}
        for k, (why, w, n) in self.F.why.items():
            if why != "several":
                by.setdefault((why,) + L.parse(k)[1:3], []).append((w, k, n))
        for c in sorted(by):
            rows = [(w * self.expected(k), w, k, n) for w, k, n in by[c]] if c[0] == "error" else \
                [(w, w, k, n) for w, k, n in by[c]]
            for _, w, k, n in sorted(rows)[:self.args.left]:
                if n in jobs:
                    jobs[n]["left"].append((k, w, (n, c[0])))

    def next_corners(self, k: str, tried: str) -> list:
        return [(float(x), n) for n, x in zip(self.F.combos, self.F.B[self.F.index[k]]) if n != tried]

    def dropped_in_s5m(self) -> None:
        return

    # ---------------------------------------------------------------- the check of the run itself
    def check_own_record(self) -> None:
        """R1j and R2j as the run states them, per corner (summary of each file, check.json) and over all of them. The files
        of a corner have the format of S6d, so R1j stands there under the name R2d (law at P = R against the model)."""
        T = self.T
        for n in self.combos:
            self.own_values(f"summary of {n}", self.d[n].get("summary", {}), [n], ratio=False)
        p = self.run / "check.json"
        if not p.exists():
            return
        c = jload(p)
        T.same("check.json: pass", True, c.get("pass"), "check.json")
        if self.partial:
            return
        T.same("check.json: covers every corner and supply", sorted(self.combos), sorted(c.get("combos", {})), "check.json")
        for n, v in c.get("combos", {}).items():
            if n in self.r2j:
                self.own_values(f"check.json {n}", v, [n], ratio=False)
        self.own_values("check.json", {k: v for k, v in c.items() if k != "combos"}, self.combos)

    def own_values(self, where: str, rec: dict, combos: list, ratio: bool = True) -> None:
        T, tol = self.T, float(self.fcfg["check_tol"])
        flat = {}

        def walk(o, path):
            if isinstance(o, dict):
                for k, v in o.items():
                    walk(v, path + [str(k)])
            elif isinstance(o, (list, tuple)) and len(o) > 1 and isinstance(o[0], (int, float)) and isinstance(o[1], str):
                flat["/".join(path) + "/ratio"] = float(o[0])
            elif isinstance(o, (int, float)) and not isinstance(o, bool):
                flat["/".join(path)] = float(o)
        walk(rec, [])
        r1 = {k: v for k, v in flat.items() if "R1j" in k} or {k: v for k, v in flat.items() if "R2d" in k}
        rel = [v for k, v in r1.items() if "max_rel" in k or k.endswith("max")]
        num_ = [v for k, v in r1.items() if "values" in k]
        if not rel or not num_:
            self.missing(f"{where}: no deviation or no count of R1j ({sorted(r1)[:4]})")
        else:
            it = T.item("R1j as the run states it: within the tolerance, on all rows", tol)
            it["compared"] += 1
            # the values of a row: six linear columns at three temperatures; dropped rows can be among them
            kept, more = (sum(len(x[n]) for n in combos) * len(L.TEMPS) * len(LIN) for x in (
                {n: self.d[n]["rows"] for n in combos}, self.dead))
            if not (max(rel) <= tol and kept <= sum(num_) <= kept + more):
                it["differ"] += 1
                T.fail(f"{where}: R1j {r1}; the stored rows have {kept} such values, the dropped ones at most {more}")
        r2 = [v for k, v in flat.items() if "R2j" in k and "ratio" in k.lower()]
        mine = [self.r2j[n]["smallest ratio"] for n in combos if self.r2j[n]["smallest ratio"] is not None]
        if not r2:
            if mine and ratio:
                self.missing(f"{where}: no ratio of R2j that I can read")
            return
        # the run can hold rows that it dropped afterwards, so its ratio may be lower than that of the stored rows
        it = T.item("R2j as the run states it: not above the smallest ratio of the stored rows", TOL_SAME)
        it["compared"] += 1
        if mine and min(r2) > min(mine) * (1 + TOL_SAME):
            it["differ"] += 1
            T.fail(f"{where}: R2j {min(r2)}, but a stored row has {min(mine)}")
        elif not mine or min(r2) < min(mine) * (1 - TOL_SAME):
            T.note(f"{where}: smallest ratio of R2j {min(r2):.6f}, that of the stored rows "
                   f"{f'{min(mine):.6f}' if mine else 'none'}")
