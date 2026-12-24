"""Part B of the check R3d of S6d: the selections results/S6d_<uniform|decoupled>_<each|life>_<stamp>.

The search checks are those of the earlier independent checks: experiments/S5p_independent/s5p_independent_check.py,
which runs experiments/S5n_independent/s5n_selection_check.py. Their files stay as they are; I replace, in this
process, what S6d changes: the guard, the candidate spaces, and the source of the range values of supply rows with a
nonlinear read. The pool evaluation, the range recomputation, the labels and the comparisons with S5p are written here.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np

import own_law as L
from space_part import PAIRS, SEED, Old, Tally, gload, jload, num, screen_sets

TOL_REC = 1e-9            # numbers that follow from stored numbers
TOL_POOL = 1e-6           # pool errors from the stored pools
TOL_OWN = 1e-6            # own sweeps
POINTS = ("1", "1d", "30d", "1y")
TYPES = ("L6T", "UINV")
FF_UM2 = 20.0192
TABLE8 = 2 ** 8 * 8 * FF_UM2
R_MAX = 0.80
NODES = ("dac_remap", "supply")
NL = set(L.COLS_NL)


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


# --------------------------------------------------------------------------------------------- candidate spaces
class Merged:
    """The candidate rows of an S6d selection, in the form of the S4q class Spaces: input-remap rows of S5m unchanged;
    supply rows with the values of the S6d space; decoupled rows for the selection 'decoupled'. A supply row that the
    screen left out keeps its S5m values in all columns that the supply rule does not change and has none in the
    nonlinear ones, so it can enter the linear groups only. A row dropped at some corner and supply has no value."""

    def __init__(self, old: Old, space: Path, decoupled: bool, lib):
        rows = jload(space / "rows.json")
        new = list(rows["new"]) if decoupled else []
        data = {}
        for n in old.combos:
            p = space / "space" / f"{n}.json.gz"
            if not p.exists():
                raise FileNotFoundError(f"space/{n}.json.gz of {space.name} is not there")
            data[n] = gload(p)["rows"]
        here = set.intersection(*[set(d) for d in data.values()])
        self.keys = list(old.keys) + new
        self.key_t = [lib.parse_ks(k) for k in self.keys]
        self.index = {k: i for i, k in enumerate(self.key_t)}
        self.n = len(self.keys)
        self.n_new, self.n_kept = len(new), len(here)
        self.cols, self.iso_cols = list(old.pcols), list(old.icols)
        asked = set(rows["old"])
        sup = [i for i, p in enumerate(old.part) if p[1] == "supply"]
        run_ = [i for i in sup if old.keys[i] in asked]
        self.iso, self.pair, self.combo_of_tag = {}, {}, {}
        n0 = len(old.keys)
        for n in old.combos:
            corner, v = n.split("_v")
            tag = {t: lib.tag_of(corner, t, int(v) / 100.0) for t in L.TEMPS}
            for kind, t in [("iso", str(x)) for x in L.TEMPS] + [("pair", p) for p in PAIRS]:
                cols = self.iso_cols if kind == "iso" else self.cols
                a = np.full((self.n, len(cols)), np.nan)
                a[:n0] = old.v[(n, kind, t)]
                a[np.ix_(sup, [j for j, c in enumerate(cols) if c in NL])] = np.nan
                a[run_] = np.nan
                part = "iso" if kind == "iso" else "pairs"
                for i in run_ + list(range(n0, self.n)):
                    k = self.keys[i]
                    if k in here:
                        r = data[n][k]
                        r = r[part].get(t) if r.get(part) else None
                        if r is not None:
                            a[i] = [num(r.get(c)) for c in cols]
                d = {c: a[:, j] for j, c in enumerate(cols)}
                if kind == "iso":
                    self.iso[tag[int(t)]] = d
                    self.combo_of_tag[tag[int(t)]] = (n, int(t))
                else:
                    tp, tr = (int(x) for x in t.split(">"))
                    self.pair[(tag[tp], tag[tr])] = d
            del data[n]
        self.area = np.full(self.n, np.nan)
        for d in self.iso.values():
            self.area = np.where(np.isfinite(d["area_um2"]), d["area_um2"], self.area)

    def err(self, tp, tr, col):
        return self.iso[tp][col] if tp == tr else self.pair[(tp, tr)][col]


# --------------------------------------------------------------------------------------------- the earlier checks
class Earlier:
    """The S5p check (and the S5n check behind it) run on one selection with the options of S6d."""

    def __init__(self, root: Path):
        self.root = root
        self.r7 = load_module(root / "experiments" / "S5p_independent" / "s5p_independent_check.py", "s5p_check_r3d")
        self.r8 = self.r7.R8
        self.lib = self.r8.LIB
        self.keep = {n: getattr(self.r8, n) for n in ("Records", "BudgetEval", "Terms")}
        self.keep7 = {n: getattr(self.r7, n) for n in ("Checker7", "form_of")}
        self.spaces = self.lib.Spaces

    def run(self, run: Path, out: Path, guard: dict, replica: bool, merged, form: str, own_screen: bool) -> dict:
        r7, r8, lib = self.r7, self.r8, self.lib
        got = {}
        Base, BaseB, BaseT, Base7 = self.keep["Records"], self.keep["BudgetEval"], self.keep["Terms"], self.keep7["Checker7"]

        class Records(Base):
            def __init__(self, S, rep):
                if merged is not None:
                    lib.Spaces = lambda *a, **k: merged
                try:
                    super().__init__(S, rep)
                finally:
                    lib.Spaces = Earlier_spaces
                self.guard = dict(guard)
                self.sel = lib.Selector(self.cfg, self.plan, self.sp, self.store, self.tags25, self.guard, False)
                self.replica = replica
                self.rng_s6d = {}
                if replica:
                    # range values made with the linear rule: supply rows keep the linear columns only
                    for k, pairs in self.rng_ext.items():
                        if k[1] == "supply":
                            for pk, (cols, src) in list(pairs.items()):
                                pairs[pk] = ({c: v for c, v in cols.items() if c not in NL}, src)
                    for rr in S.run_cfg.get("range_runs", []):
                        if "S6d_" not in str(rr):
                            continue
                        d = r8.rpath(rr)
                        f = d / "range.json" if (d / "range.json").exists() else d / "sel" / "range.json"
                        if f.exists() and f.parent.resolve() != S.sel.resolve():
                            for ks, pairs in jload(f)["vals"].items():
                                k = r8.nkey(ks)
                                if k[1] == "supply":
                                    for pk, cols in pairs.items():
                                        self.rng_s6d.setdefault(k, {}).setdefault(pk, (cols, Path(rr).name))
                got["R"] = self

            def rng(self, k, pk):
                if not self.replica or k[1] != "supply":
                    return super().rng(k, pk)
                out_, src = {}, None
                for store in (self.rng_own, self.rng_s6d, self.rng_ext):
                    x = store.get(k, {}).get(pk)
                    if x is not None:
                        src = src or x[1]
                        for c, v in x[0].items():
                            out_.setdefault(c, v)
                return (out_, src) if out_ else None

        class BudgetEval(BaseB):
            def __init__(self, *a, **k):
                super().__init__(*a, **k)
                got["BE"] = self

        class Terms(BaseT):
            def __init__(self, *a, **k):
                super().__init__(*a, **k)
                got["T"] = self

        class Checker7(Base7):
            def __init__(self, *a, **k):
                super().__init__(*a, **k)
                got["C"] = self

            if not own_screen:
                def own_ratio(self, k, u):
                    r = self.model_ratio(k, u)
                    return r if r is not None else super().own_ratio(k, u)
        Earlier_spaces = self.spaces
        r8.Records, r8.BudgetEval, r8.Terms = Records, BudgetEval, Terms
        r7.Checker7 = Checker7
        r7.form_of = lambda run_, notes: (form, "run folder")
        argv = sys.argv
        sys.argv = ["s5p_check", "--run", str(run), "--out", str(out), "--no-mc"]
        if not own_screen:
            sys.argv += ["--n-compare", "0"]
        text = io.StringIO()
        try:
            with contextlib.redirect_stdout(text):
                code = r7.main()
        finally:
            sys.argv = argv
            lib.Spaces = self.spaces
            for n, v in self.keep.items():
                setattr(r8, n, v)
            for n, v in self.keep7.items():
                setattr(r7, n, v)
        got.update(code=code, text=text.getvalue(), json=jload(out))
        return got


# --------------------------------------------------------------------------------------------- pool evaluation
class Pools:
    """Error of a cell from the stored pools of the program and the read point (rule of S5i, supply rule as option)."""

    def __init__(self, consts: dict):
        import S4n_system_pvt as N
        from pcm_acam import row_model as rm
        self.N, self.rm, self.c = N, rm, consts
        self.cache = {}

    def load(self, path: Path):
        k = str(path)
        if k not in self.cache:
            if len(self.cache) > 5:
                self.cache.pop(next(iter(self.cache)))
            self.cache[k] = self.N.load_pools(path).pools
        return self.cache[k]

    def error(self, ks: str, p_file: Path, r_file: Path, read, a: float, n: int, top: int, rule: str) -> dict:
        """{branch: rms over the levels 0..top of the per-level rms over the usable instances}."""
        rm = self.rm
        fam, node, d, k, inv, w, l = L.parse(ks)
        g_lo, g_hi = self.c["g_lo"], self.c["g_hi"]
        g_max = float(self.c["cfg4"]["circuit"]["g_max_us"])
        pp = {t: self.load(p_file)[(self.N.DESIGN, t)] for t in TYPES}
        pr = {t: self.load(r_file)[(self.N.DESIGN, t)] for t in TYPES}
        line_p, line_r = pp["L6T"].nominal, pr["L6T"].nominal
        if node == "dac_remap":
            v_pcm, m = d, a
        else:
            v_pcm, m = (d / a if (read is None or rule == "linear") else L.v_star(d, a, read[0])), 1.0
        idx = np.arange(1, n + 1)
        out = {}
        for t in TYPES:
            dp = pp[t].v_sp[idx] - float(pp[t].v_sp[0])
            dr = pr[t].v_sp[idx] - float(pr[t].v_sp[0])
            ms = []
            for lev in range(top + 1):
                th = np.full(n, lev / 15.0)
                g = g_lo + th * (g_hi - g_lo)
                i_verify = pp[t].i_at(idx, rm.map_voltage(line_p, th, 1.0, d, g_lo, g_hi))
                v0 = math.inf if read is None else read[0] * (g[0] / L.G_REF) ** read[1]
                with np.errstate(all="ignore"):
                    # A s(D - dP) = I_verify; the state is named by its chord conductance A s(D) / D and held at g_max
                    amp = i_verify / L.s_read(d - dp, v0)
                    chord = amp * L.s_read(d, v0) / d * 1e6
                    bad = ~np.isfinite(chord) | (chord > g_max)
                    chord = np.where(bad, g_max, np.maximum(chord, 0.0))
                    amp = chord * 1e-6 * d / L.s_read(d, v0)
                    i_read = a * amp * L.s_read(v_pcm - dr, v0)
                    g_eq = i_read / (v_pcm - dr) * 1e6
                x = rm.effective_x(pr[t], idx, g_eq, float(pr[t].v_sp[0]) + v_pcm, line_r, m, d, g_lo, g_hi)
                e = L.LSB * (x - th)
                ok = ~bad & (np.abs(e) <= L.LSB)
                ms.append(float(np.mean(e[ok] ** 2)) if ok.any() else math.nan)
            out[t] = float(np.sqrt(np.mean(ms)))
        return out


def read_of(col: str):
    if col in ("e14", "e15"):
        return None
    if col == "e14_nl":
        return (1.0, 0.0)
    m = re.fullmatch(r"e15\|v([0-9.]+)_b([+-][0-9.]+)", col)
    return float(m.group(1)), float(m.group(2))


def col_of(group: str) -> str:
    enc, read, _ = group.split("|")
    if enc == "W14":
        return "e14" if read == "linear" else "e14_nl"
    return "e15" if read == "linear" else f"e15|{read}"


# --------------------------------------------------------------------------------------------- one selection
class SelectionCheck:
    def __init__(self, root: Path, run: Path, cfg: dict, plan: dict, consts: dict, args, earlier: Earlier, shared: dict):
        self.root, self.run, self.cfg, self.plan, self.c, self.args = root, run, cfg, plan, consts, args
        self.E, self.shared = earlier, shared
        self.T = Tally()
        self.complete, self.info = True, {}
        self.s6d = run.name.startswith("S6d_") or (run / "s6d.json").exists()
        self.smoke = run.name.endswith("_smoke")

    def missing(self, what: str) -> None:
        self.complete = False
        self.T.fail(f"incomplete: {what}")

    def rel(self, p: Path) -> str:
        return str(p.relative_to(self.root)) if p.is_relative_to(self.root) else p.name

    # ---------------------------------------------------------------- files and plan
    def load(self) -> bool:
        T, run = self.T, self.run
        meta = {}
        for f in ("s5p.json", "s6d.json"):
            if (run / f).exists():
                meta.update(jload(run / f))
        self.meta = meta
        name = run.name.split("_")

        def told(allowed):
            """From the records of the run, else from the name of the folder."""
            return next((v for v in meta.values() if isinstance(v, str) and v in allowed),
                        next((x for x in name if x in allowed), None))
        self.form = told(("each", "life"))
        self.which = told(("uniform", "decoupled")) if self.s6d else "uniform"
        if self.s6d:
            T.same("the form and the selection of the folder", [True, True],
                   [self.form in self.cfg["forms"], self.which in self.cfg["selections"]],
                   f"form {self.form}, selection {self.which}")
        self.sel = next((run / x for x in ("sel", "sel_smoke") if (run / x).is_dir()), None)
        need = ["state.json", "config_used.json", "s5f_config_used.json", "leak_model.json", "decision.json"]
        need += ["s6d.json", "decision_s6d.json"] if self.s6d else ["s5p.json", "decision_s5p.json"]
        for f in need:
            if not (run / f).exists():
                self.missing(f"{f} is not there")
        if self.sel is None:
            self.missing("no sel folder")
            return False
        for f in ("selections.json", "decision.json", "terms.json", "edl.json", "budget.json", "range.json",
                  "cells.json", "delay.json", "energy.json", "mc.json", "s5a/results.jsonl"):
            if not (self.sel / f).exists():
                self.missing(f"{self.sel.name}/{f} is not there")
        if not self.complete:
            return False
        g = 1.0 if self.s6d else 0.91
        if self.args.guard_supply is not None:
            g = self.args.guard_supply
        elif self.s6d:
            g = float(self.cfg["guard"]["supply"])
        self.guard = {"dac_remap": float(self.cfg["guard"]["dac_remap"]) if self.s6d else 1.0, "supply": g}
        self.rule = self.args.supply_rule or ("replica" if self.s6d else "linear")
        if self.s6d:
            T.same("plan: guard 1.0 at both nodes", {"dac_remap": 1.0, "supply": 1.0},
                   {k: self.cfg["guard"][k] for k in NODES}, "experiments/S6d_config.json")
        self.sj = jload(self.sel / "selections.json")
        self.sels = self.sj["selections"]
        self.state = jload(run / "state.json")
        want = 1 if self.smoke else 48
        if len(self.sels) < want or self.sj.get("status") != "decided" or \
                any(s.get("status") != "decided" for s in self.sels):
            self.missing(f"{len(self.sels)} groups, status {self.sj.get('status')}, undecided "
                         f"{sum(s.get('status') != 'decided' for s in self.sels)}")
        if not self.smoke and self.state.get("status") != "confirmed":
            self.missing(f"state.json: status {self.state.get('status')}")
        self.space = None
        if self.s6d:
            p = self.args.sel_space or self.find_space()
            if p is None:
                self.missing("no S6d space named in the run, --sel-space or --space")
                return False
            p = Path(p)
            self.space = p if p.is_absolute() else self.root / p
            if not (self.space / "rows.json").exists():
                self.missing(f"the space {self.space.name} is not there")
                return False
            self.info["space"] = self.rel(self.space)
        return True

    def find_space(self):
        def walk(o):
            if isinstance(o, str) and "S6d_space_" in o:
                m = re.search(r"results/S6d_space_\w+", o)
                return m.group(0) if m else None
            for v in (o.values() if isinstance(o, dict) else o if isinstance(o, list) else ()):
                r = walk(v)
                if r:
                    return r
            return None
        for f in ("s6d.json", "s6d_config_used.json", "s6d_selection_used.json", "run_info_init.json",
                  "s5f_config_used.json", "config_used.json"):
            if (self.run / f).exists():
                r = walk(jload(self.run / f))
                if r:
                    return r
        return self.args.space

    # ---------------------------------------------------------------- searches
    def searches(self) -> bool:
        T = self.T
        merged = None
        if self.s6d:
            if "old" not in self.shared:
                self.shared["old"] = Old(self.root / self.cfg["s5m_run"])
            try:
                merged = Merged(self.shared["old"], self.space, self.which == "decoupled", self.E.lib)
            except FileNotFoundError as e:
                self.missing(str(e))
                return False
            self.info["candidate rows"] = {"of S5m": merged.n - merged.n_new, "decoupled": merged.n_new,
                                           "in the S6d space at every corner": merged.n_kept}
            self.candidates(merged)
        out = Path(self.args.out)
        out = out.with_name(f"{out.stem}_searches_{self.run.name}.json")
        got = self.E.run(self.run, out, self.guard, self.rule == "replica", merged, self.form, not self.args.no_screen)
        self.got = got
        j = got["json"]
        self.R, self.BE, self.Tm, self.C = got["R"], got["BE"], got["T"], got["C"]
        tot = j["totals"]
        it = T.item("searches in the order of the rule (searches)", "outcome")
        it["compared"] += tot["searches"]
        bad = [x for x in j["searches"] if x.get("result") != "pass"]
        it["differ"] += len(bad)
        it = T.item("rows ahead of an outcome proved failing (rows)", "proof")
        it["compared"] += tot["rows_ahead_U"] + tot["rows_ahead_M"]
        it["differ"] += len(j["b"]["unproved"])
        it = T.item("stored numbers behind the searches (S5n check)", 1e-9)
        it["compared"] += tot["values_compared_r8n"]
        it["max_dev"] = max([v for v in j["max_rel_dev_r8n"].values() if v is not None] or [0.0])
        if tot["pending"]:
            self.missing(f"{tot['pending']} searches pending")
        for f in j["failures"]:
            T.fail(f"searches: {f}")
        if not j["pass"]:
            if not j["failures"]:
                T.fail(f"searches: parts {j['parts']}")
            it["differ"] += len(j["failures"])
        self.info["searches"] = {"parts": j["parts"], "outcomes": tot["outcomes"], "rows ahead of baselines":
                                 tot["rows_ahead_U"], "rows ahead of co-design cells": tot["rows_ahead_M"],
                                 "proved by": j["b"]["proved_by_first_reason"], "close rows": j["b"]["close"],
                                 "chosen co-design cells": j["a"]["chosen"], "largest leakage ratio":
                                 j["a"]["worst_ratio_in_form"], "own weights against the stored model":
                                 {k: j["c"].get(k) for k in ("cells_compared", "max_rel_dev")},
                                 "guard": self.guard, "supply rule": self.rule, "own nominal screen":
                                 not self.args.no_screen}
        if self.s6d:
            cap = self.plan["budgets"]
            for q, c in (("n_e2_rows_new", "max_new_energy_rows"), ("n_delay_new", "max_new_delay_cells"),
                         ("n_exact_rows", "max_new_exact_rows")):
                T.item("records within the caps of the plan", "rule")["compared"] += 1
                if not float(self.sj.get(q, math.inf)) <= cap[c]:
                    T.item("records within the caps of the plan")["differ"] += 1
                    T.fail(f"{q} = {self.sj.get(q)} above {c} = {cap[c]}")
            # the footprint limits of the space screen
            area = self.cfg["screen"]["area_um2"]
            near, none = [], []
            for s in self.sels:
                for n in NODES:
                    x = (s.get("U") or {}).get(n) or {}
                    w = f"{s['scenario']}|{s['group']}|U {n}"
                    if "ks" in x:
                        T.item("chosen footprints within the limits of the screen", "rule")["compared"] += 1
                        if not x["area"] < area[n]:
                            T.item("chosen footprints within the limits of the screen")["differ"] += 1
                            T.fail(f"{w}: footprint {x['area']} at the limit {area[n]} of the screen")
                        near.append((x["area"] / area[n], w))
                    elif n == "supply" or self.which == "decoupled":
                        none.append(w)
            self.info["screen footprint"] = {"largest chosen over the limit": max(near) if near else None,
                                             "baseline searches without a cell (a larger row may have been left out)":
                                             none}
            if none:
                self.above_the_limit(none)
        return True

    def above_the_limit(self, none: list) -> None:
        """Baseline searches without a cell: the rows that the screen left out for their footprint alone, with my own
        sweeps. Such a row is out for a search if its budget value (one year, without the data-line term, which makes it
        a lower bound) exceeds L at one pair of the scenario."""
        T = self.T
        if "left" not in self.shared:
            S = screen_sets(self.cfg, self.shared["old"], self.c["inverters"])
            self.shared["left"] = {q: [k for k, v in S[q].items() if v[0] == ["area"] and k[0] == "U"]
                                   for q in ("left_old", "left_new")}
        left = self.shared["left"]
        todo = []
        for w in none:
            scn, enc, read, t, role = w.split("|")
            rows = [k for q in (("left_old", "left_new") if self.which == "decoupled" else ("left_old",))
                    for k in left[q] if L.parse(k)[1] == role.split()[1]]
            todo += [(k, w, scn, col_of(f"{enc}|{read}|{t}"), 1.10 * float(t)) for k in rows]
        name = "rows above the footprint limit fail the searches without a cell (own sweeps)"
        it = T.item(name, "rule")
        it["compared"] += len(todo)
        g = self.guard
        for n in ("ff_v162", "sf_v198", "fs_v198", "tt_v162"):
            rows = sorted({x[0] for x in todo})
            if not rows:
                break
            if len(rows) > 120:
                T.note(f"{len(rows)} rows above the footprint limit for searches without a cell: not computed")
                break
            corner, v = n.split("_v")
            key = ("above", n)
            pts = self.shared.setdefault(key, {t: L.Point(self.c["lib_of"](corner), t, int(v) / 100.0,
                                                          self.c["inverters"]) for t in L.TEMPS})
            for q in pts.values():
                q.prepare([L.parse(k)[3:] for k in rows])
            val = self.shared.setdefault(key + (self.rule,), {})
            i = self.Tm.idx(self.Tm.a_named["1y"])

            def fails(k, scn, col, L_):
                p, lv = L.parse(k), self.BE.lv_of(col)
                add = float(self.Tm.e_rep[lv][i]) ** 2
                if p[1] == "supply":
                    add += float(self.Tm.e_sl(self.Tm.a_named["1y"], p[2], lv)) ** 2
                pairs = [(27, 85), (27, -40), (27, 27)] + ([] if scn == "C" else [
                    (85, -40), (-40, 85), (85, 27), (-40, 27), (85, 85), (-40, -40)])
                for tp, tr in pairs:
                    if (k, tp, tr) not in val:
                        val[(k, tp, tr)] = L.row_values(pts[tp], pts[tr], k, self.c["a1y"], self.c["g_lo"],
                                                        self.c["g_hi"], rule=self.rule)
                    if not math.sqrt((val[(k, tp, tr)][col] / g[p[1]]) ** 2 + add) <= L_:
                        return True
                return False
            todo = [x for x in todo if not fails(x[0], x[2], x[3], x[4])]
        if todo:
            it["differ"] += len(todo)
            T.fail(f"{name}: {len(todo)} pairs of row and search have no proof, e.g. {[x[:2] for x in todo[:3]]}")

    def candidates(self, mine: Merged) -> None:
        """The candidate rows that the run stores (s4q/space, S4q layout) against those I put together from S5m and the
        S6d space: the same rows are usable (values at every corner, supply and temperature), with the same values."""
        T, d0 = self.T, self.run / "s4q" / "space"
        files = {n: d0 / f"{n}.json.gz" for n in self.shared["old"].combos}
        if not all(p.exists() for p in files.values()):
            self.missing("s4q/space of the run does not hold the 15 corners and supplies")
            return
        lib, at, ok = self.E.lib, None, None
        fine = np.ones(mine.n, bool)
        for v in mine.iso.values():
            fine &= np.isfinite(v["e15"])
        for n, p in files.items():
            d = gload(p)
            if at is None:
                keys = [lib.parse_ks(k) for k in d["keys"]]
                T.same("candidate rows of the run: no row twice, all known to me", [len(keys), 0],
                       [len(set(keys)), sum(k not in mine.index for k in keys)], "s4q/space")
                pos = {k: i for i, k in enumerate(keys)}
                ok = np.ones(len(keys), bool)
                at = np.array([pos.get(k, -1) for k in mine.key_t])
                use = np.flatnonzero(fine & (at >= 0))
                lost = np.flatnonzero(fine & (at < 0))
                if len(lost):
                    T.fail(f"candidate rows of the run: {len(lost)} usable rows are missing, e.g. "
                           f"{[mine.keys[i] for i in lost[:3]]}")
            corner, v = n.split("_v")
            tag = {str(t): lib.tag_of(corner, t, int(v) / 100.0) for t in L.TEMPS}
            for t, rec in d["iso"].items():
                ok &= np.array([r is not None and r.get("e15") is not None for r in rec])
                st = np.array([[num(rec[at[i]].get(c)) if rec[at[i]] else math.nan for c in mine.iso_cols] for i in use])
                mi = np.column_stack([mine.iso[tag[t]][c][use] for c in mine.iso_cols])
                T.bulk("candidate rows of the run: values", mi, st, 1e-12,
                       lambda a, b: f"{n} {t} {mine.keys[use[a]]} {mine.iso_cols[b]}")
            for q, rec in d["pairs"].items():
                tp, tr = q.split(">")
                st = np.array([[num(rec[at[i]].get(c)) if rec[at[i]] else math.nan for c in mine.cols] for i in use])
                mi = np.column_stack([mine.pair[(tag[tp], tag[tr])][c][use] for c in mine.cols])
                T.bulk("candidate rows of the run: values", mi, st, 1e-12,
                       lambda a, b: f"{n} {q} {mine.keys[use[a]]} {mine.cols[b]}")
        more = [k for k, y in zip(keys, ok) if y and (k not in mine.index or not fine[mine.index[k]])]
        T.same("candidate rows of the run: the same rows are usable", [int(fine.sum()), []],
               [int(ok.sum()), [lib.ks_of(k) for k in more[:5]]], "s4q/space")

    # ---------------------------------------------------------------- range values with own sweeps
    def ranges(self) -> None:
        T, n = self.T, self.args.range_rows
        own = {k: v for k, v in self.R.rng_own.items() if k[1] == "supply"}
        own.update({k: v for k, v in self.R.rng_s6d.items() if k not in own})
        chosen = {self.E.r8.nkey(x["ks"]) for s in self.sels for q in ("U", "M") for x in (s.get(q) or {}).values()
                  if isinstance(x, dict) and "ks" in x}
        cand = {"chosen": [], "other": []}
        for k, pairs in own.items():
            for pk, (cols, _) in pairs.items():
                if NL & set(cols):
                    cand["chosen" if k in chosen else "other"].append((self.E.r8.kstr(k), pk))
        rng = np.random.default_rng([SEED, 77])
        jobs = []
        for q, m in (("chosen", n - n // 2), ("other", n // 2)):
            c = sorted(cand[q])
            jobs += [c[i] for i in sorted(rng.choice(len(c), min(m, len(c)), replace=False))]
        if self.s6d and not jobs and n:
            self.missing("no range value of a supply row with a nonlinear read in sel/range.json")
        pts, worst = {}, {}
        grid = self.Tm.grid
        g = self.guard["supply"]
        for ks, pk in jobs:
            k = self.E.r8.nkey(ks)
            cols = own[k][pk][0]
            tags = pk.split(">")
            for tg in tags:
                corner, temp, v = self.parse_tag(tg)
                if tg not in pts:
                    pts[tg] = L.Point(self.c["lib_of"](corner), temp, v, self.c["inverters"])
                pts[tg].prepare([L.parse(ks)[3:]])
            pp, pr = pts[tags[0]], pts[tags[1]]
            val = [L.row_values(pp, pr, ks, a, self.c["g_lo"], self.c["g_hi"], rule=self.rule) for a in grid]
            ip = {q: self.Tm.idx(self.Tm.a_named[q]) for q in ("1y", "1d", "30d")}
            exact = self.BE.budget.get(k, {}).get(pk, {})
            for c in L.COLS_ERR:
                if c not in cols:
                    continue
                e = np.array([v[c] for v in val])
                rec = [num(x) for x in cols[c]]
                mine = [float(np.max(e)), None, e[self.Tm.idx(1.0)], e[ip["1y"]], e[ip["1d"]], e[ip["30d"]]]
                what = "nonlinear" if c in NL else "linear"
                for q, m in enumerate(mine):
                    if m is not None:
                        T.num(f"range values of supply rows, {what} columns, own sweeps, {self.rule} rule", m, rec[q],
                              TOL_OWN, f"{ks} {pk} {c} [{q}]")
                i = self.Tm.idx(rec[1])
                T.num("range values: the maximum lies at the stored drift factor", float(np.max(e)),
                      e[i] if i >= 0 else math.nan, TOL_OWN, f"{ks} {pk} {c}")
                if c in exact:
                    ea = self.BE.e_add2(k, tags[1], self.BE.lv_of(c), True)
                    if ea is not None:
                        T.num(f"exact budget values of supply rows, own sweeps, guard {g:g}",
                              float(np.sqrt(np.max((e / g) ** 2 + ea))), float(exact[c][0]), TOL_OWN, f"{ks} {pk} {c}")
        self.info["range rows"] = [f"{a} {b}" for a, b in jobs]

    @staticmethod
    def parse_tag(tag: str):
        base, _, v = tag.partition("_v")
        t = base[2:]
        return base[:2], (-int(t[1:]) if t[0] == "m" else int(t)), (int(v) / 100.0 if v else 1.8)

    # ---------------------------------------------------------------- pool sign-off
    def pools(self) -> None:
        T, run, r8 = self.T, self.run, self.E.r8
        plans = sorted(run.glob("plan_r*.json"), key=lambda p: int(p.stem.split("_r")[1]))
        conf = {int(p.stem.split("_r")[1]): p for p in run.glob("confirm_r*.json")}
        if not plans or len(plans) != len(conf):
            self.missing(f"{len(plans)} plans and {len(conf)} confirm records of the pool sign-off")
            return
        cfg_s5i = jload(run / "config_used.json")
        n_inst = int(cfg_s5i["smoke"]["n_instances"] if self.smoke else cfg_s5i["n_instances"])
        rounds, seen = {}, {}
        for p in plans:
            r = int(p.stem.split("_r")[1])
            if r not in conf:
                self.missing(f"confirm_r{r}.json is not there")
                continue
            pl, cf = jload(p), jload(conf[r])
            rounds[r] = (pl, cf)
            key = [(c["scenario"], c["ks"], c["col"], round(float(c["L"]), 9)) for c in pl["conditions"]]
            T.same("sign-off: one record per planned condition", sorted(map(str, key)), sorted(
                str((c["scenario"], c["ks"], c["col"], round(float(c["L"]), 9))) for c in cf["rows"]), f"round {r}")
        exceeding = {}
        for r, (pl, cf) in rounds.items():
            exc = []
            for c in cf["rows"]:
                k = r8.nkey(c["ks"])
                node, w = k[1], f"round {r} {c['scenario']} {c['ks']} {c['col']} L {c['L']:g}"
                L_, g = float(c["L"]), self.guard[node]
                T.num("sign-off: guard of the condition", g, c["guard"], 0.0, w)
                lv = self.BE.lv_of(c["col"])
                tp, tr = c["pair"].split(">")
                ea = self.BE.e_add2(k, tr, lv, True)
                # the binding pair: largest lower bound over the pairs of the scenario
                best = {}
                for a, b in self.R.sel.ent[c["scenario"]][0]:
                    rr = self.R.rng(k, f"{a}>{b}")
                    if rr is None or c["col"] not in rr[0] or self.BE.e_add2(k, b, lv, True) is None:
                        best[f"{a}>{b}"] = None
                        continue
                    best[f"{a}>{b}"] = self.BE.bounds(k, b, c["col"], rr[0][c["col"]], g)[0]
                lost = [q for q, v in best.items() if v is None]
                if lost or ea is None:
                    T.same("sign-off: range values and terms for every pair", [], lost[:4] or "no data-line term", w)
                    continue
                top = max(best.values())
                T.num("sign-off: the pair is the binding one", best[c["pair"]], top, TOL_REC, w)
                T.num("sign-off: model value of the condition", top / L_, c["model_lower_over_L"], TOL_REC, w)
                vals = {}
                for pt in POINTS:
                    x = c["points"][pt]
                    a = 1.0 if pt == "1" else self.Tm.a_named[pt]
                    T.num("sign-off: drift factors", a, x["a"], 1e-12, f"{w} @{pt}")
                    add = float(ea[self.Tm.idx(a)])
                    T.num("sign-off: added terms", add, x["e_rep"] ** 2 + x["e_DL"] ** 2 + x["e_SL"] ** 2, 1e-9, f"{w} @{pt}")
                    vals[pt] = math.sqrt((float(x["e_sys"]) / g) ** 2 + add) / L_
                    T.num("sign-off: pool budget value over L", vals[pt], x["budget_sys_over_L"], TOL_REC, f"{w} @{pt}")
                    e_mod = self.R.rng(k, c["pair"])[0][c["col"]][{"1": 2, "1y": 3, "1d": 4, "30d": 5}[pt]]
                    T.num("sign-off: model error at the point", e_mod, x["e_model"], TOL_REC, f"{w} @{pt}")
                T.num("sign-off: value of the condition", max(vals.values()), c["budget_sys_over_L"], TOL_REC, w)
                mine = max(vals.values()) > 1.0
                forced = bool(c.get("forced"))
                if forced and not (self.smoke and r == 0):
                    T.fail(f"sign-off: {w}: forced outside a smoke run")
                if not forced:
                    T.same("sign-off: exceeds", mine, bool(c["exceeds"]), w)
                if mine or forced:
                    exc.append([c["scenario"], c["ks"], c["col"], c["L"]])
                seen.setdefault((c["scenario"], c["ks"], c["col"], round(L_, 9), c["pair"]), (r, c, cf["pools"]))
            stored = [list(x) for x in cf["exceeding"]]
            if not self.smoke:
                T.same("sign-off: exceeding list of the round", sorted(map(str, exc)), sorted(map(str, stored)),
                       f"round {r}")
            exceeding[r] = stored
        last = max(rounds)
        if self.state.get("status") == "confirmed":
            T.same("sign-off: nothing exceeds in the last round", [], exceeding[last], f"round {last}")
        # the conditions of the last round are the chosen records
        want = {(s["scenario"], x["ks"], col_of(s["group"]), round(float(x["L_lsb"]), 9)) for s in self.sels
                for q in ("U", "M") for x in (s.get(q) or {}).values() if isinstance(x, dict) and "ks" in x}
        have = {(c["scenario"], c["ks"], c["col"], round(float(c["L"]), 9)) for c in rounds[last][0]["conditions"]}
        T.same("sign-off: the last round holds the chosen records", sorted(map(str, want)), sorted(map(str, have)),
               f"round {last}")
        # exclusions: those of S5p at the input remap (S6d), then the exceeding conditions of the rounds followed up
        start = [list(x) for x in jload(self.root / self.cfg["s5p_run"] / "state.json")["excluded"]]
        if self.s6d:
            start = [x for x in start if x[1].split("|")[1] == "dac_remap"]
        follow = [x for r in sorted(exceeding) if r < int(self.state.get("round", last)) for x in exceeding[r]]
        st = [list(x) for x in self.state["excluded"]]

        def ek(x):
            return (x[0], x[1], x[2], round(float(x[3]), 9))
        s_, w_ = {ek(x) for x in st}, {ek(x) for x in start + follow}
        extra = s_ - w_
        if self.s6d and extra:
            # exclusions carried over from another S6d selection must exceed in its records
            known = set()
            for p in self.other_runs():
                for f in p.glob("confirm_r*.json"):
                    known |= {ek(x) for x in jload(f)["exceeding"]}
            carried = extra & known
            if carried:
                T.note(f"{len(carried)} exclusions come from the pool sign-off of another S6d selection")
            extra -= carried
        T.same("exclusions: those of S5p at the input remap and those of the rounds", [[], []],
               [sorted(map(str, w_ - s_))[:5], sorted(map(str, extra))[:5]], "state.json")
        T.item("exclusions: those of S5p at the input remap and those of the rounds")["compared"] += len(s_)
        self.info["exclusions"] = {"start": len(start), "of the rounds": len(follow), "in state.json": len(s_)}
        # pool errors of seeded conditions; the read classes that the rule changes come first
        rng = np.random.default_rng([SEED, 11])
        cls = {}
        for key in sorted(seen, key=str):
            nl = key[2] in NL
            cls.setdefault((key[1].split("|")[1], "nonlinear" if nl else "linear", key[1][0]), []).append(key)
        order = sorted(cls, key=lambda c: (not (c[0] == "supply" and c[1] == "nonlinear"), c))
        pick = []
        if self.args.conditions <= 0:
            pick = sorted(seen, key=str)
        else:
            left = {c: list(rng.permutation(len(cls[c]))) for c in order}
            while len(pick) < min(self.args.conditions, len(seen)):
                for c in order:
                    for _ in range(2 if c[:2] == ("supply", "nonlinear") else 1):
                        if left[c] and len(pick) < self.args.conditions:
                            pick.append(cls[c][left[c].pop()])
        P = Pools(self.c)
        n_sup_nl = 0
        for key in pick:
            r, c, files = seen[key]
            k = L.parse(c["ks"])
            node, read = k[1], read_of(c["col"])
            w = f"round {r} {c['scenario']} {c['ks']} {c['col']} {c['pair']}"
            nm = [f"k{k[3]:g}_{k[4]}_{k[5]:g}x{k[6]:g}@{t}" for t in c["pair"].split(">")]
            paths = [self.root / files[x]["file"] if x in files else None for x in nm]
            if any(p is None or not p.exists() for p in paths):
                self.missing(f"pool files of {w}")
                continue
            top = 14 if c["col"].startswith("e14") else 15
            for pt in POINTS:
                a = 1.0 if pt == "1" else self.Tm.a_named[pt]
                e = P.error(c["ks"], *paths, read, a, n_inst, top, self.rule)
                kind = f"{'nonlinear' if read else 'linear'} read at {node}"
                for t in TYPES:
                    T.num(f"pool error from the stored pools, {kind}", e[t], c["points"][pt]["enc"][t], TOL_POOL,
                          f"{w} @{pt} {t}")
                T.num(f"pool error from the stored pools, {kind}", max(e.values()), c["points"][pt]["e_sys"], TOL_POOL,
                      f"{w} @{pt}")
            n_sup_nl += node == "supply" and read is not None
        if self.s6d and not n_sup_nl and any(c[:2] == ("supply", "nonlinear") for c in cls):
            self.missing("no supply condition with a nonlinear read was recomputed from pools")
        self.info["pool conditions recomputed"] = {"conditions": len(pick), "supply node, nonlinear read": n_sup_nl,
                                                   "distinct conditions of the run": len(seen)}
        # R6d: conditions shared with S5p where the rule did not change
        if self.s6d:
            old = {}
            for q in self.plan["pools_from"]:
                for f in (self.root / q).glob("confirm_r*.json"):
                    for c in jload(f)["rows"]:
                        old.setdefault((c["ks"], c["col"], c["pair"]), c)
            for key, (r, c, _) in seen.items():
                o = old.get((c["ks"], c["col"], c["pair"]))
                if o is None or (c["ks"].split("|")[1] == "supply" and c["col"] in NL):
                    continue
                for pt in POINTS:
                    T.num("R6d: pool errors equal those of S5p (input remap or linear read)", o["points"][pt]["e_sys"],
                          c["points"][pt]["e_sys"], TOL_REC, f"{c['ks']} {c['col']} {c['pair']} @{pt}")
        self.budget_ratio(rounds, last)

    def budget_ratio(self, rounds, last) -> None:
        v = {}
        for c in rounds[last][1]["rows"]:
            for pt in POINTS:
                x = c["points"][pt]
                v.setdefault((c["ks"].split("|")[1], "nonlinear" if c["col"] in NL else "linear"), []).append(
                    x["e_model"] / x["e_sys"])
        self.info["model over pool error, last round"] = {
            "|".join(k): {"n": len(x), "min": min(x), "median": float(np.median(x)), "max": max(x)} for k, x in v.items()}

    def other_runs(self) -> list:
        return sorted(p for p in (self.root / "results").glob("S6d_*") if p != self.run and "space" not in p.name)

    # ---------------------------------------------------------------- labels
    def area(self, ks: str):
        k = self.E.r8.nkey(ks)
        st, ent = self.R.layout_of(k)
        return float(ent[0]) if st == "clean" and k not in self.R.failed else None

    def labels(self) -> None:
        T = self.T
        ds = []
        import csv
        with open(self.root / self.R.cfg5["reuse"]["e6_run"] / "overhead.csv", newline="") as f:
            for r in csv.DictReader(f):
                if r["dataset"]:
                    ds.append((r["dataset"], float(r["cells"]), int(r["features"])))
        per = {}
        self.baselines = {}
        for s in self.sels:
            scn, name = s["scenario"], s["group"]
            t = name.split("|")[-1]
            G = per.setdefault((scn, t), {"groups": 0, "adv": 0, "undet": 0, "cases": 0, "with": 0, "pairs": {},
                                          "small": [], "same": [], "cells_small": set(), "cells_same": set(), "tied": 0,
                                          "small_every": []})
            G["groups"] += 1
            U = {n: (x["ks"], self.area(x["ks"])) for n, x in (s.get("U") or {}).items()
                 if isinstance(x, dict) and "ks" in x and x.get("status") != "unbuildable" and self.area(x["ks"])}
            for n, x in U.items():
                self.baselines[(scn, name, n)] = x + (float(s["U"][n]["area"]),)
            M = {}
            for lab, x in (s.get("M") or {}).items():
                if isinstance(x, dict) and "ks" in x:
                    a = self.area(x["ks"])
                    if a is None:
                        T.fail(f"labels: {scn}|{name}|M {lab}: {x['ks']} without a clean layout")
                        continue
                    M[tuple(lab.split(">"))] = (x["ks"], a)
            st = {tuple(lab.split(">")): (x or {}).get("status") for lab, x in (s.get("M") or {}).items()}
            ratios, short, lim_only = [], 0, True
            for _, cells, feat in ds:
                for copies in (1, feat):
                    G["cases"] += 1

                    def cost(n, a):
                        return cells * a + (copies * TABLE8 if n == "dac_remap" else 0.0)
                    if not U:
                        short, lim_only = short + 1, False
                        continue
                    u = min(U, key=lambda n: (cost(n, U[n][1]), NODES.index(n)))
                    ms = [n for n in NODES if (u, n) in M]
                    if not ms:
                        short += 1
                        lim_only &= any(st.get((u, n)) == "none_within_budget" for n in NODES)
                        continue
                    m = min(ms, key=lambda n: (cost(n, M[(u, n)][1]), NODES.index(n)))
                    G["with"] += 1
                    r = M[(u, m)][1] / U[u][1]
                    ratios.append(r)
                    G["pairs"][(name, u, m)] = (r, U[u][0], M[(u, m)][0])
            fit = all(r <= R_MAX for r in ratios)
            G["adv"] += int(short == 0 and bool(ratios) and fit)
            G["undet"] += int(short > 0 and lim_only and fit)
            if U:
                # both nodes can hold the same hardware, so the smallest layout area can be shared; the record of S5p
                # takes the smaller ratio over the tied baselines. The other reading asks every tied baseline for it
                a0 = min(x[1] for x in U.values())
                tied = [u for u in U if abs(U[u][1] - a0) <= 1e-9]
                x = [(M[(u, n)][1] / U[u][1], U[u][0], M[(u, n)][0]) for u in tied for n in NODES if (u, n) in M]
                if x:
                    G["small"].append(min(x)[0])
                    G["cells_small"].add(min(x)[1:])
                G["tied"] += int(len(tied) > 1)
                per_u = [min([M[(u, n)][1] / U[u][1] for n in NODES if (u, n) in M], default=math.inf) for u in tied]
                G["small_every"].append(max(per_u))
                x = [(M[(n, n)][1] / U[n][1], U[n][0], M[(n, n)][0]) for n in U if (n, n) in M]
                if x:
                    G["same"].append(min(x)[0])
                    G["cells_same"].add(min(x)[1:])
        dec = jload(self.run / ("decision_s6d.json" if self.s6d else "decision_s5p.json"))
        if self.s6d and (self.run / "decision_s5p.json").exists():
            for q, v in jload(self.run / "decision_s5p.json").items():
                if q in ("labels", "labels_if_gate_passed", "slot_summary") and q not in dec:
                    dec[q] = v
                    T.note(f"{q} taken from decision_s5p.json of the run (not in decision_s6d.json)")
        lab = dict(dec.get("labels_if_gate_passed") or {})
        if dec.get("labels"):
            if lab and lab != dec["labels"]:
                T.fail("labels and labels_if_gate_passed differ")
            lab = dict(dec["labels"])
        elif not self.smoke:
            self.missing("the decision holds no labels")
        res = {}
        counts = [float(x) for x in self.plan["ratio_counts"]]
        for (scn, t), G in sorted(per.items()):
            r = [x[0] for x in G["pairs"].values()]
            cells = {x[1:]: x[0] for x in G["pairs"].values()}
            m1 = float(np.median(r)) if r else None
            m2 = float(np.median(list(cells.values()))) if r else None
            if not r or (m1 >= 1 and m2 >= 1):
                cl = "LOST"
            else:
                cl = "HOLDS" if G["adv"] >= 9 and m1 <= R_MAX and m2 <= R_MAX else "REDUCED"
            q1 = {"class": cl, "ADVANTAGE_GROUPS": [G["adv"], G["groups"]], "undetermined": G["undet"],
                  "ARRAY_CASES_WITH_CO_DESIGN": [G["with"], G["cases"]], "pairs": len(r), "distinct cell pairs": len(cells),
                  "median": m1, "median of distinct": m2}
            q2 = {"SMALLEST_BASELINE": [sum(x <= R_MAX for x in G["small"]), G["groups"]],
                  "SAME_NODE": [sum(x <= R_MAX for x in G["same"]), G["groups"]]}
            more = {}
            for nm, v, c in (("against_smallest_baseline", G["small"], G["cells_small"]),
                             ("same_node", G["same"], G["cells_same"])):
                more[nm] = {"groups": G["groups"], "with_cell": len(v), "counts": {f"{x:g}": sum(y <= x for y in v)
                                                                                    for x in counts},
                            "distinct cell pairs": len(c), "r": None if not v else {
                                "n": len(v), "min": min(v), "q1": float(np.percentile(v, 25)), "median": float(np.median(v)),
                                "q3": float(np.percentile(v, 75)), "max": max(v)}}
            more["against_smallest_baseline"]["groups with a tie of two baselines"] = G["tied"]
            other = {f"{x:g}": sum(y <= x for y in G["small_every"]) for x in counts}
            more["against_smallest_baseline"]["counts if every tied baseline must be met"] = other
            if other != more["against_smallest_baseline"]["counts"]:
                T.note(f"Q2 {scn}, {t} LSB: {G['tied']} groups have two baselines of the same smallest area; counts with the "
                       f"better of the two {more['against_smallest_baseline']['counts']}, with both {other}")
            res[f"{scn}|{t}"] = {"Q1": q1, "Q2": q2, "ratios": more}
            self.compare_label(lab, "Q1", scn, t, q1)
            self.compare_label(lab, "Q2", scn, t, q2)
            ss = (dec.get("slot_summary") or {}).get(f"{scn}|{t}") or {}
            for nm, v in more.items():
                x = ss.get(nm)
                if not isinstance(x, dict):
                    continue
                w = f"slot_summary {scn}|{t} {nm}"
                for f_, mine in (("groups", v["groups"]), ("with_cell", v["with_cell"]), ("le_r_max", v["counts"]["0.8"])):
                    if f_ in x:
                        T.same("Q2: counts of the decision", mine, x[f_], f"{w} {f_}")
                for q in ("n", "min", "q1", "median", "q3", "max"):
                    if v["r"] and isinstance(x.get("r"), dict) and q in x["r"]:
                        T.num("Q2: distribution of the ratios", v["r"][q], x["r"][q], 1e-12, f"{w} r {q}")
        self.find_counts(dec, res)
        self.info["labels"] = res
        if self.s6d and self.which == "uniform":
            old = {(s["scenario"], s["group"]): s for s in jload(self.root / self.cfg["s5p_run"] / "sel" /
                                                                "selections.json")["selections"]}
            for s in self.sels:
                o = old.get((s["scenario"], s["group"]))
                a, b = ((x or {}).get("U", {}).get("dac_remap") or {} for x in (o, s))
                T.same("R4d: baseline at the input remap as in S5p", a.get("ks", a.get("status")),
                       b.get("ks", b.get("status")), f"{s['scenario']}|{s['group']}")

    def compare_label(self, lab: dict, q: str, scn: str, t: str, mine: dict) -> None:
        T = self.T
        other = {"uniform", "decoupled", "each", "life"} - {self.which, self.form}
        keys = [k for k in lab if k.startswith(q) and scn in k.split("|") and not other & set(k.split("|"))
                and any(self._tgt(x) == float(t) for x in k.split("|"))]
        if len(keys) != 1:
            if lab:
                self.missing(f"label {q} of {scn}, {t} LSB: {len(keys)} stored labels fit ({keys[:3]})")
            return
        v = str(lab[keys[0]])
        name = f"labels {q}{'d' if self.s6d else 'p'}"
        if q == "Q1":
            T.same(name, mine["class"], re.split(r"[:\s]", v)[0], keys[0])
        for f, m in mine.items():
            if isinstance(m, list):
                x = re.search(rf"{f}_(\d+)/(\d+)", v)
                T.same(name, m, [int(x.group(1)), int(x.group(2))] if x else None, f"{keys[0]} {f}")
        if q == "Q1":
            for f, rx in (("undetermined", r"undetermined (\d+)"), ("pairs", r"pairs (\d+)")):
                x = re.search(rx, v)
                if x:
                    T.same(name, mine[f], int(x.group(1)), f"{keys[0]} {f}")
            for f, rx in (("median", r"median r_cell ([0-9.]+)"),
                          ("median of distinct", r"distinct cell pairs ([0-9.]+)")):
                x = re.search(rx, v)
                if x and mine[f] is not None:
                    T.same(name, f"{mine[f]:.3f}", f"{float(x.group(1)):.3f}", f"{keys[0]} {f}")

    @staticmethod
    def _tgt(x: str):
        try:
            return float(x)
        except ValueError:
            return None

    def find_counts(self, dec: dict, res: dict) -> None:
        """Counts at the ratios of the plan, wherever the decision holds a table with those ratios as keys."""
        T, want = self.T, {float(x) for x in self.plan["ratio_counts"]}
        found = 0

        def walk(o, path):
            nonlocal found
            if isinstance(o, dict):
                ks = {self._tgt(str(k)): k for k in o}
                if len(want & set(ks)) >= 4:
                    p = "/".join(path)
                    st = next((x for x in res if x in p), None)
                    nm = "against_smallest_baseline" if "small" in p.lower() else (
                        "same_node" if "same" in p.lower() else None)
                    if st and nm:
                        for r in want & set(ks):
                            v = o[ks[r]]
                            v = int(str(v).split("/")[0])
                            found += 1
                            T.same("Q2: counts at the other ratios", res[st]["ratios"][nm]["counts"][f"{r:g}"], v, f"{p} {r:g}")
                        return
                for k, v in o.items():
                    walk(v, path + [str(k)])
            elif isinstance(o, list):
                for i, v in enumerate(o[:200]):
                    walk(v, path + [str(i)])
        walk(dec, [])
        if self.s6d and not found:
            T.note("no table of counts at the ratios of the plan was recognised in decision_s6d.json; mine are in the output")

    # ---------------------------------------------------------------- all
    def run_all(self) -> dict:
        t0 = time.time()
        if self.load() and self.searches():
            self.pools()
            self.ranges()
            self.labels()
        T = self.T
        return {"part": "B (selection)", "run": self.rel(self.run), "form": getattr(self, "form", None),
                "selection": getattr(self, "which", None), "smoke": self.smoke, "complete": self.complete,
                "pass": self.complete and not T.fails, "compared": sum(v["compared"] for v in T.items.values()),
                "differ": sum(v["differ"] for v in T.items.values()), "items": T.items, "failures": T.fails[:200],
                "n_failures": len(T.fails), "notes": T.notes, "info": self.info, "elapsed_s": round(time.time() - t0, 1)}


def pull_down_share(root: Path, checks: list) -> list:
    """Q3d: A(U decoupled) / A(U uniform) for every group and node with a baseline in both selections of a form."""
    out = []
    for form in ("each", "life"):
        c = {x.which: x for x in checks if x.s6d and getattr(x, "form", None) == form and hasattr(x, "baselines")}
        if set(c) != {"uniform", "decoupled"}:
            continue
        T = Tally()
        u, d = c["uniform"].baselines, c["decoupled"].baselines
        r = {k: d[k][1] / u[k][1] for k in sorted(set(u) & set(d))}
        by = {}
        for (scn, name, node), v in r.items():
            for key in ("all", node, f"{scn}|{name.split('|')[-1]}"):
                by.setdefault(key, []).append(v)
        med = {k: {"n": len(v), "min": min(v), "median": float(np.median(v)), "max": max(v)} for k, v in by.items()}
        # the decoupled search starts from all rows of the uniform one, so it cannot end on a larger footprint, or on
        # nothing, unless the uniform cell is excluded there by the pool sign-off
        it = T.item("Q3d: the decoupled baseline has no larger footprint than the uniform one", "rule")
        for k in sorted(u):
            it["compared"] += 1
            col = col_of(k[1])
            out_ = {(x[0], x[1], x[2]) for x in c["decoupled"].state["excluded"]}
            if (k not in d or d[k][2] > u[k][2] * (1 + 1e-12)) and (k[0], u[k][0], col) not in out_:
                it["differ"] += 1
                T.fail(f"Q3d: {'|'.join(k)}: uniform {u[k][0]}, decoupled {d[k][0] if k in d else 'none'}")
        hit = []

        def walk(o, path, src):
            if isinstance(o, dict):
                for k, v in o.items():
                    walk(v, path + [str(k)], src)
            elif isinstance(o, (int, float)) and not isinstance(o, bool) and path and path[-1] == "median" \
                    and any("q3d" in x.lower() for x in path):
                hit.append((src, "/".join(path), float(o)))
        for x in c.values():
            walk(jload(x.run / "decision_s6d.json"), [], x.run.name)
        for src, p, v in hit:
            near = min(med.values(), key=lambda m: abs(m["median"] - v))["median"]
            T.num("Q3d: stored medians", near, v, 1e-9, f"{src} {p}")
        if not hit:
            T.note("no stored median of Q3d was recognised; mine are in the output")
        out.append({"part": f"B (Q3d, form {form})", "run": " and ".join(x.run.name for x in c.values()), "complete": True,
                    "pass": not T.fails, "compared": sum(v["compared"] for v in T.items.values()),
                    "differ": sum(v["differ"] for v in T.items.values()), "items": T.items, "failures": T.fails,
                    "n_failures": len(T.fails), "notes": T.notes, "info": {"ratio of the layout areas": med, "groups": {
                        "|".join(k): v for k, v in r.items()}}})
    return out


def run_all(root: Path, runs: list, cfg: dict, plan: dict, consts: dict, args) -> list:
    E = Earlier(root)
    shared, checks, out = {}, [], []
    for run in runs:
        if not run.is_dir():
            out.append({"part": "B (selection)", "run": run.name, "complete": False, "pass": False, "compared": 0,
                        "differ": 0, "items": {}, "failures": ["the folder is not there"], "n_failures": 1, "notes": [],
                        "info": {}})
            continue
        c = SelectionCheck(root, run, cfg, plan, consts, args, E, shared)
        out.append(c.run_all())
        c.C = c.got = c.BE = c.R = c.Tm = None
        checks.append(c)
    return out + pull_down_share(root, checks)
