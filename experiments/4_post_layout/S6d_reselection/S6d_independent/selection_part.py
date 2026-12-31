"""Part B of the check R3d of S6d: the selections results/S6d_<uniform|decoupled>_<each|life>_<stamp>.

The search checks are those of the earlier independent checks: experiments/S5p_independent/s5p_independent_check.py,
which runs experiments/S5n_independent/s5n_selection_check.py. Their files stay as they are; I replace, in this
process, what S6d changes: the guard, the candidate spaces, and the source of the range values of supply rows with a
nonlinear read. The pool evaluation, the range recomputation, the labels and the comparisons with S5p are written here.

A selection whose s6d.json names a space of S6j under 'fine' has the co-design rows of that space as candidates beside
the old ones; every item below then covers both. Added for it: R3j and Q1j against the first selection of S6d (uniform,
form each, old grid), own sweeps for range values of the finer rows at both nodes, and what the footprint limit of the
screen of S6j can hide (chosen co-design cells near it, searches that end without a cell).

Amendment 2 of S6d: a co-design cell may have up to static_energy_ratio (s6d.json; 1.0 where it is missing) times the
static energy of its baseline. Baseline searches have no such limit.

Amendment 5 of S6d: a selection of the form life can start with the exclusions of a selection of the form each
('exclusions_from' in s6d.json). The list of the run must then be those of S5p, those of that selection and those of its own
rounds. Every baseline is compared with that selection, and every search with the bound of amendment 3.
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
from types import SimpleNamespace

import numpy as np

import own_law as L
from fine_part import Fine, chain, plan_of, screen_of, values_of
from space_part import CUT, PAIRS, SEED, Old, Tally, gload, jload, num, screen_sets, sha

TOL_REC = 1e-9            # numbers that follow from stored numbers
TOL_POOL = 1e-6           # pool errors from the stored pools
TOL_OWN = 1e-6            # own sweeps
FLOOR_LSB = 1e-12         # errors that vanish (P = R without drift at the supply node) hold rounding only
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
    nonlinear ones, so it can enter the linear groups only. With spaces of S6j (`fine`, the last run first) their
    co-design rows are added. A row dropped at some corner and supply has no value."""

    def __init__(self, old: Old, space: Path, decoupled: bool, lib, fine: list = ()):
        rows = jload(space / "rows.json")
        new = list(rows["new"]) if decoupled else []
        extra = {d: list(jload(d / "rows.json")["new"]) for d in fine}
        more = [k for v in extra.values() for k in v]
        if len(set(more)) != len(more):
            raise ValueError("a finer row stands in two spaces of S6j")
        for d in [space, *fine]:
            for n in old.combos:
                if not (d / "space" / f"{n}.json.gz").exists():
                    raise FileNotFoundError(f"space/{n}.json.gz of {d.name} is not there")
        self.keys = list(old.keys) + new + more
        self.key_t = [lib.parse_ks(k) for k in self.keys]
        self.index = {k: i for i, k in enumerate(self.key_t)}
        self.n = len(self.keys)
        self.n_new, self.n_fine = len(new), len(more)
        self.cols, self.iso_cols = list(old.pcols), list(old.icols)
        asked = set(rows["old"])
        sup = [i for i, p in enumerate(old.part) if p[1] == "supply"]
        run_ = [i for i in sup if old.keys[i] in asked]
        self.iso, self.pair, self.combo_of_tag = {}, {}, {}
        n0 = len(old.keys)
        n1 = n0 + len(new)
        sources = [(space, run_ + list(range(n0, n1)))]
        for d, v in extra.items():
            sources.append((d, list(range(n1, n1 + len(v)))))
            n1 += len(v)
        here, arrays = {}, {}                     # rows stored at every corner and supply; every array of values
        for n in old.combos:
            corner, v = n.split("_v")
            tag = {t: lib.tag_of(corner, t, int(v) / 100.0) for t in L.TEMPS}
            here_n = {}
            for kind, t in [("iso", str(x)) for x in L.TEMPS] + [("pair", p) for p in PAIRS]:
                cols = self.iso_cols if kind == "iso" else self.cols
                a = np.full((self.n, len(cols)), np.nan)
                a[:n0] = old.v[(n, kind, t)]
                a[np.ix_(sup, [j for j, c in enumerate(cols) if c in NL])] = np.nan
                a[run_] = np.nan
                here_n[(kind, t)] = a
                arrays[(n, kind, t)] = a
                d = {c: a[:, j] for j, c in enumerate(cols)}
                if kind == "iso":
                    self.iso[tag[int(t)]] = d
                    self.combo_of_tag[tag[int(t)]] = (n, int(t))
                else:
                    tp, tr = (int(x) for x in t.split(">"))
                    self.pair[(tag[tp], tag[tr])] = d
            for folder, idx in sources:           # one file in memory at a time
                data = gload(folder / "space" / f"{n}.json.gz")["rows"]
                here[folder] = here[folder] & set(data) if folder in here else set(data)
                for i in idx:
                    r = data.get(self.keys[i])
                    if r is None:
                        continue
                    for (kind, t), a in here_n.items():
                        x = (r.get("iso" if kind == "iso" else "pairs") or {}).get(t)
                        if x is not None:
                            a[i] = [num(x.get(c)) for c in (self.iso_cols if kind == "iso" else self.cols)]
                del data
        gone = [i for folder, idx in sources for i in idx if self.keys[i] not in here[folder]]
        # what the space holds of the rows that it dropped at some corner (values at the corners evaluated before)
        self.gone, self.before = {i: j for j, i in enumerate(gone)}, {q: a[gone].copy() for q, a in arrays.items()}
        for a in arrays.values():                 # the columns in iso and pair are views of these arrays
            a[gone] = np.nan
        self.n_kept, self.n_fine_kept = len(here[space]), {d.name: len(here[d]) for d in fine}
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

    def run(self, run: Path, out: Path, guard: dict, replica: bool, merged, form: str, own_screen: bool,
            gives_up: int = None, energy_ratio: float = 1.0) -> dict:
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
                if gives_up is not None:          # the walk of the S5n check reads the limit here
                    self.cfg5f["rule"]["delay_budget_per_search"] = gives_up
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

            def evaluate(self, i, scn, g, factor, cap, u_key):
                # the earlier check hands over the static energy of the baseline as the cap of a co-design search
                return super().evaluate(i, scn, g, factor, cap * energy_ratio if self.sp.key_t[i][0] == "M" else cap, u_key)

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
        self.s6d = run.name.startswith(("S6d_", "S6j_")) or (run / "s6d.json").exists()
        self.fine, self.fines, self.fcfg = None, [], None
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
            return self.find_fine()
        return True

    def find_fine(self) -> bool:
        """The space of S6j named under 'fine' (or by --sel-fine) and those before it along 'after'; none for a selection
        on the old grid."""
        T = self.T

        def walk(o):
            if isinstance(o, str):
                m = re.search(r"[\w./-]*S6j_space_\w+", o)
                return m.group(0) if m else None
            return next((r for v in (o.values() if isinstance(o, dict) else o if isinstance(o, list) else ())
                         for r in [walk(v)] if r), None)
        said = self.meta.get("fine")
        p = self.args.sel_fine or (walk(said) or walk(self.meta) if said else None)
        if p is None:
            if said:
                self.missing(f"s6d.json names a finer space that I cannot read: {str(said)[:100]}")
                return False
            return True
        p = Path(p)
        self.fine = p if p.is_absolute() else self.root / p
        if not (self.fine / "rows.json").exists():
            self.missing(f"the space {self.fine.name} is not there")
            return False
        self.info["fine space"] = self.rel(self.fine)
        self.fcfg = jload(self.root / "experiments" / "S6j_config.json")
        try:
            self.fines = chain(self.root, self.fine)
        except FileNotFoundError as e:
            self.missing(str(e))
            return False
        self.info["finer spaces"] = [p.name for p in self.fines]
        T.same("the finer space was made on the space of the selection", self.fcfg["s6d_space"], self.rel(self.space),
               self.fine.name)
        for p in self.fines:
            T.same("the finer spaces have the values of the plan of S6j", values_of(plan_of(self.fcfg, p)),
                   values_of(jload(p / "config_used.json")), p.name)
            c = jload(p / "check.json") if (p / "check.json").exists() else {}
            ok = c.get("pass")
            if p is not self.fine and ok is False and (c.get("R1j") or {}).get("max_rel", 1.0) <= self.fcfg["check_tol"] \
                    and c.get("inputs_changed") == [] and (c.get("R2j") or {}).get("pass") is False:
                T.note(f"{p.name} fails R2j alone; {self.fine.name} follows it with a wider screen")
                ok = True
            T.same("the finer spaces passed their own checks", True, ok, p.name)
        # hashes of the space files that the run took, where it stores them under the names of the files
        for q, v in self.meta.items():
            if q.startswith("sha256_") and isinstance(v, dict):
                fine, seen = "fine" in q or "s6j" in q.lower(), set()
                for f, h in v.items():
                    d = next((x for x in self.fines if x.name in Path(f).parts), self.fine) if fine else self.space
                    seen.add(d)
                    f = d / "space" / Path(f).name if Path(f).name.endswith(".gz") else d / Path(f).name
                    T.same("the space files are those that the run took", sha(f) if f.exists() else None, h,
                           f"{q} {d.name} {f.name}")
                if fine:
                    T.same("hashes for every finer space", sorted(x.name for x in self.fines), sorted(x.name for x in seen), q)
        return True

    def cells_given_up(self):
        """How many cells a co-design search of this run may give up for their post-layout records (plan of S6d)."""
        if not self.s6d:
            return None
        q = "delay_budget_per_search"
        key = "fine" if self.fine else "old"
        n, told = int(self.plan[q][key]), {}
        told["s5f_config_used.json"] = (self.R_plan("s5f_config_used.json").get("rule") or {}).get(q)
        if (self.run / "s6d_config_used.json").exists():
            d = jload(self.run / "s6d_config_used.json")
            v = next((x[q] for x in [d, *d.values()] if isinstance(x, dict) and q in x), None)
            told["s6d_config_used.json"] = v.get(key) if isinstance(v, dict) else v
        self.info["cells that a search may give up"] = {"plan": n, "files of the run": told}
        if any(v not in (None, n) for v in told.values()):
            self.T.note(f"cells that a search may give up: plan {n}, files of the run {told}; I check with {n}")
        return n

    def energy_ratio(self) -> float:
        """Largest static energy of a co-design cell over that of its baseline: the value that the run states; a run
        without one has the strict rule."""
        return float(self.meta.get("static_energy_ratio", 1.0)) if self.s6d else 1.0

    def static_energy(self) -> None:
        """The ratio of the run against the plan and the decision; the chosen co-design cells against the limit, and their
        static energies over those of their baselines (largest value over the corners, supplies and temperatures)."""
        T, r, plan = self.T, self.energy_ratio(), self.plan["static_energy_ratio"]
        name, dec = self.meta.get("static_energy"), jload(self.run / "decision_s6d.json")
        told = "static_energy" in self.meta or "static_energy_ratio" in self.meta
        T.same("static energy: the ratio of the run is that of the plan", plan.get(name if told else "strict"), r,
               f"s6d.json, rule {name if told else 'strict (not named)'}")
        for q in ("static_energy", "static_energy_ratio"):
            if told or q in dec:
                T.same("static energy: the decision repeats the rule of the run", self.meta.get(q), dec.get(q),
                       f"decision_s6d.json {q}")
        item, rows = T.item("static energy of the chosen co-design cells within the limit", "rule"), {}
        for s in self.sels:
            for lab, x in (s.get("M") or {}).items():
                u = (s.get("U") or {}).get(lab.split(">")[0]) or {}
                if not (isinstance(x, dict) and "ks" in x and "ks" in u):
                    continue
                w, i = f"{s['scenario']}|{s['group']}|{lab}", [self.R.sp.index.get(self.E.r8.nkey(k["ks"])) for k in (x, u)]
                e = [None if j is None else self.C.e2(j, s["scenario"]) for j in i]
                item["compared"] += 1
                if None in e:
                    item["differ"] += 1
                    T.fail(f"static energy: {w}: no value for {x['ks']} or {u['ks']}")
                    continue
                rows[w] = [e[0] / e[1], x["ks"], u["ks"]]
                if e[0] > r * e[1]:
                    item["differ"] += 1
                    T.fail(f"static energy: {w}: {x['ks']} has {e[0] / e[1]:.5f} of that of {u['ks']}, limit {r:g}")
        v = np.array([x[0] for x in rows.values()])
        cells = {tuple(x[1:]): x[0] for x in rows.values()}
        self.info["static energy of the chosen co-design cells over that of the baseline"] = {
            "rule": name if told else "strict (not named)", "limit": r, "n": len(v), "distinct pairs of cells": len(cells),
            "min": float(v.min()) if len(v) else None, "median": float(np.median(v)) if len(v) else None,
            "max": float(v.max()) if len(v) else None, "above 1.00": int((v > 1.0).sum()),
            "distinct pairs above 1.00": sum(x > 1.0 for x in cells.values()),
            "searches": {"columns": "ratio, co-design cell, baseline", **rows}}

    def R_plan(self, name: str) -> dict:
        d = jload(self.run / name)
        return d.get("CFG", d)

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
                merged = Merged(self.shared["old"], self.space, self.which == "decoupled", self.E.lib, self.fines)
            except (FileNotFoundError, ValueError) as e:
                self.missing(str(e))
                return False
            self.info["candidate rows"] = {"of S5m": merged.n - merged.n_new - merged.n_fine, "decoupled": merged.n_new,
                                           "in the S6d space at every corner": merged.n_kept}
            if self.fine:
                self.info["candidate rows"].update({"fine co-design rows": merged.n_fine,
                                                    "of them kept at every corner": merged.n_fine_kept})
                st = self.meta.get("fine_rows")
                if isinstance(st, dict):
                    st = {Path(k).name: v for k, v in st.items()}
                    asked = {p.name: len(jload(p / "rows.json")["new"]) for p in self.fines}
                    T.same("s6d.json: finer rows per run", merged.n_fine_kept if st != asked else asked, st, "fine_rows")
                elif st is not None:
                    T.same("s6d.json: finer rows", sum(merged.n_fine_kept.values()), st, "fine_rows")
            self.candidates(merged)
        out = Path(self.args.out)
        out = out.with_name(f"{out.stem}_searches_{self.run.name}.json")
        got = self.E.run(self.run, out, self.guard, self.rule == "replica", merged, self.form, not self.args.no_screen,
                         self.cells_given_up(), self.energy_ratio())
        self.got = got
        j = got["json"]
        self.R, self.BE, self.Tm, self.C = got["R"], got["BE"], got["T"], got["C"]
        if self.s6d:
            self.static_energy()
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
            if self.fine:
                self.co_design_limit()
        return True

    def co_design_limit(self) -> None:
        """The footprint limit of the screen of S6j. A chosen co-design cell above it fails: the finer rows between the
        limit and that cell were not evaluated. For a search without a cell I count the finer rows between the limit and
        the baseline, and how many of them have a neighbour in the old grid that meets the error and the clipping of the
        search: these were neither evaluated nor are they out by the logic of the screen. The count is a note, since the
        plan leaves these rows out on purpose."""
        T, lim = self.T, float(screen_of(self.fcfg, self.fine)["area_um2"])
        if ("above", lim) not in self.shared:
            F = Fine(self.root, self.fcfg, self.cfg, self.shared["old"], self.c["inverters"])
            self.shared[("above", lim)] = [(r, L.parse(r), float(a), F.nb[r]) for r, a in zip(F.rows, F.foot) if a > lim]
        rows, sp, sel = self.shared[("above", lim)], self.R.sp, self.R.sel
        near, open_, ends = [], [], {}
        name = "chosen co-design footprints within the limit of the finer screen"
        for s in self.sels:
            for lab, x in (s.get("M") or {}).items():
                if not isinstance(x, dict):
                    continue
                u, node = lab.split(">")
                w = f"{s['scenario']}|{s['group']}|M {lab}"
                base = (s.get("U") or {}).get(u) or {}
                if "ks" in x:
                    T.item(name, "rule")["compared"] += 1
                    if float(x["area"]) > lim:
                        T.item(name)["differ"] += 1
                        T.fail(f"{w}: footprint {x['area']} above the limit {lim} of the screen, the finer rows between them "
                               f"were not evaluated")
                    if float(x["area"]) >= 0.9 * lim:
                        near.append([w, x["ks"], float(x["area"])])
                    continue
                ends[x.get("status")] = ends.get(x.get("status"), 0) + 1
                if "ks" not in base or x.get("status") != "none":
                    continue
                enc, _, t = s["group"].split("|")
                em, cl = sel.emax(s["scenario"], col_of(s["group"])), np.max(sel.cvals(s["scenario"], enc)[0], axis=0)
                ok = sel.feasible(s["scenario"]) & (em <= float(t) * self.guard[node]) & (cl <= CUT["M"])
                cand = [r for r in rows if r[1][1] == node and r[2] < float(base["area"])]
                hit = [r for r in cand if any(ok[sp.index[self.E.r8.nkey(q)]] for q in r[3])]
                if cand:
                    open_.append([w, float(base["area"]), len(cand), len(hit)])
        T.item(name, "rule")
        self.info["footprint limit of the finer screen"] = {
            "limit": lim, "chosen cells within 10 % of it": near, "searches without a cell": ends,
            "searches without a cell and with finer rows between the limit and the baseline":
                {"columns": ["search", "footprint of the baseline", "rows", "rows with a neighbour that meets error and "
                             "clipping"], "rows": open_}}
        if near:
            T.note(f"{len(near)} chosen co-design cells lie within 10 % of the footprint limit {lim:g} um2 of the finer screen "
                   f"(largest {max(x[2] for x in near):.2f} um2)")
        n = [x for x in open_ if x[3]]
        if n:
            T.note(f"{len(n)} co-design searches end without a cell although finer rows between {lim:g} um2 and the footprint "
                   f"of the baseline, with a neighbour in the old grid that meets the error and the clipping, were not "
                   f"evaluated (at most {max(x[3] for x in n)} rows in a search); the limit is not tested for them")

    def data_line(self, pt, k: str, a: float) -> dict:
        """Data-line term of the budget (LSB, per level set) at the read point pt, from my own divider curve."""
        p = L.parse(k)
        cur = pt.branch("lo", *p[3:])["c"][0]
        return self.Tm.e_dl_curve(SimpleNamespace(v_at=cur.volt), p[1], p[2], a, self.Tm.g_lo, self.Tm.dg)

    def above_the_limit(self, none: list) -> None:
        """Baseline searches without a cell: the rows that the screen left out for their footprint alone, with my own
        sweeps. Such a row is out for a search if its budget value after one year, with all its terms, exceeds L at one pair
        of the scenario (the budget is the largest value over the drift range, so this is a lower bound). The corners at
        which these rows are worst come first, then the others."""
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
        first = ["ff_v162", "sf_v198", "fs_v198", "tt_v162"]
        seen = self.info.setdefault("rows above the footprint limit", {})
        for n in first + [x for x in self.cfg["combo_order"] if x not in first]:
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
                p, lv, a1 = L.parse(k), self.BE.lv_of(col), self.Tm.a_named["1y"]
                add = float(self.Tm.e_rep[lv][i]) ** 2
                if p[1] == "supply":
                    add += float(self.Tm.e_sl(self.Tm.a_named["1y"], p[2], lv)) ** 2
                pairs = [(27, 85), (27, -40), (27, 27)] + ([] if scn == "C" else [
                    (85, -40), (-40, 85), (85, 27), (-40, 27), (85, 85), (-40, -40)])
                for tp, tr in pairs:
                    if (k, tp, tr) not in val:
                        val[(k, tp, tr)] = L.row_values(pts[tp], pts[tr], k, self.c["a1y"], self.c["g_lo"],
                                                        self.c["g_hi"], rule=self.rule)
                    dl = self.data_line(pts[tr], k, a1)[lv]
                    b = math.sqrt((val[(k, tp, tr)][col] / g[p[1]]) ** 2 + add + dl ** 2)
                    q = seen.setdefault(f"{k} for {scn} {col} {L_:g}", [0.0, None])
                    if not b / L_ <= q[0]:
                        q[:] = [b / L_, f"{n} {tp}>{tr}"]
                    if not b <= L_:
                        return True
                return False
            todo = [x for x in todo if not fails(x[0], x[2], x[3], x[4])]
        self.info["rows above the footprint limit"] = {"columns": "budget value over the limit, at", "closest": dict(
            sorted(seen.items(), key=lambda x: x[1][0])[:6])}
        if todo:
            it["differ"] += len(todo)
            T.fail(f"{name}: {len(todo)} pairs of row and search have no proof, e.g. {[x[:2] for x in todo[:3]]}")

    def candidates(self, mine: Merged) -> None:
        """The candidate rows that the run stores (s4q/space, S4q layout) against those I put together from S5m and the
        S6d space: the same rows are usable (values at every corner, supply and temperature), with the same values.

        One class differs by the form of the records only: a supply row that the space dropped at some corner has no value
        in my list. In the run it keeps its linear columns of S5m, and its nonlinear ones at the corners evaluated before
        the drop. Such rows are compared in dropped_candidates(), which proves for each that it fails every search."""
        T, d0 = self.T, self.run / "s4q" / "space"
        files = {n: d0 / f"{n}.json.gz" for n in self.shared["old"].combos}
        if not all(p.exists() for p in files.values()):
            self.missing("s4q/space of the run does not hold the 15 corners and supplies")
            return
        lib, at, ok = self.E.lib, None, None
        fine = np.ones(mine.n, bool)
        for v in mine.iso.values():
            fine &= np.isfinite(v["e15"])
        side, old = {}, self.shared["old"]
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
                oi = {k: i for i, k in enumerate(mine.key_t[:len(old.keys)])}
                rest = [i for i, k in enumerate(keys) if k in oi and k[1] == "supply" and not fine[oi[k]]]
                src = np.array([oi[keys[i]] for i in rest], int)
            corner, v = n.split("_v")
            tag = {str(t): lib.tag_of(corner, t, int(v) / 100.0) for t in L.TEMPS}
            for t, rec in d["iso"].items():
                ok &= np.array([r is not None and r.get("e15") is not None for r in rec])
                st = np.array([[num(rec[at[i]].get(c)) if rec[at[i]] else math.nan for c in mine.iso_cols] for i in use])
                mi = np.column_stack([mine.iso[tag[t]][c][use] for c in mine.iso_cols])
                T.bulk("candidate rows of the run: values", mi, st, 1e-12,
                       lambda a, b: f"{n} {t} {mine.keys[use[a]]} {mine.iso_cols[b]}")
                side[(n, "iso", t)] = self.aside([rec[i] for i in rest], mine.iso_cols)
            for q, rec in d["pairs"].items():
                tp, tr = q.split(">")
                st = np.array([[num(rec[at[i]].get(c)) if rec[at[i]] else math.nan for c in mine.cols] for i in use])
                mi = np.column_stack([mine.pair[(tag[tp], tag[tr])][c][use] for c in mine.cols])
                T.bulk("candidate rows of the run: values", mi, st, 1e-12,
                       lambda a, b: f"{n} {q} {mine.keys[use[a]]} {mine.cols[b]}")
                side[(n, "pair", q)] = self.aside([rec[i] for i in rest], mine.cols)
        both = self.dropped_candidates(mine, [mine.keys[i] for i in src], ok[rest], side, src)
        more = [k for k, y in zip(keys, ok) if y and (k not in mine.index or not fine[mine.index[k]])
                and lib.ks_of(k) not in both]
        T.same("candidate rows of the run: the same rows are usable", [int(fine.sum()), []],
               [int(ok.sum()) - len(both), [lib.ks_of(k) for k in more[:5]]], "s4q/space")

    @staticmethod
    def aside(rec: list, cols: list) -> np.ndarray:
        return np.array([[num((r or {}).get(c)) for c in cols] for r in rec]).reshape(len(rec), len(cols))

    def dropped_candidates(self, mine: Merged, keys: list, ok: np.ndarray, side: dict, src: np.ndarray) -> set:
        """Supply rows that are usable in the files of the run and have no value in my list. Accepted, and returned, are the
        rows that the space dropped at some corner, if their nonlinear values are those of the space (none at the corner
        that dropped them), their other values those of S5m, and they fail every search. For every error column: at some
        corner and supply it exceeds the loosest limit (1.10 r* for a baseline, r* for a co-design cell, r* the largest
        target) or has no value in a read after programming at 27 C, or the clipping of its number of levels at 27 C
        exceeds the cutoff. Both scenarios hold these reads and programming points, so this covers C and G."""
        T, old = self.T, self.shared["old"]
        use = [j for j, k in enumerate(keys) if ok[j] and int(src[j]) in mine.gone]
        head = "dropped supply rows in the files of the run: "
        a, b, c = head + "nonlinear values of the space", head + "other values of S5m", head + "each fails every search"
        if not use:
            return set()
        at = [mine.gone[int(src[j])] for j in use]
        top = max(float(s["group"].split("|")[-1]) for s in self.sels) * self.guard["supply"]
        lim = np.array([(1.10 if keys[j][0] == "U" else 1.0) * top for j in use])
        cut = np.array([CUT[keys[j][0]] for j in use])
        worst = {q: np.zeros(len(use)) for q in L.COLS_ERR + ("c15", "c14")}
        for (n, kind, t), st in side.items():
            st, cols = st[use], mine.iso_cols if kind == "iso" else mine.cols
            for name, mi, pick in ((a, mine.before[(n, kind, t)][at], [q for q in cols if q in NL]),
                                   (b, old.v[(n, kind, t)][src[use]], [q for q in cols if q not in NL])):
                x = [cols.index(q) for q in pick]
                T.bulk(name, mi[:, x], st[:, x], 1e-12,
                       lambda i, j, n=n, t=t, pick=pick: f"{n} {t} {keys[use[i]]} {pick[j]}")
            if t in ("27", "27>-40", "27>85"):
                for q in worst:
                    if q in cols and (q[0] == "e" or t == "27"):
                        v = st[:, cols.index(q)] / (lim if q[0] == "e" else cut)
                        worst[q] = np.maximum(worst[q], np.where(np.isfinite(v), v, np.inf))
        info = {}
        for q in L.COLS_ERR:
            cl = worst["c14" if q.startswith("e14") else "c15"]
            m = np.maximum(worst[q], cl)
            T.item(c, "rule")["compared"] += len(use)
            j = np.flatnonzero(m <= 1.0)
            if len(j):
                T.item(c)["differ"] += len(j)
                T.fail(f"{c}: {len(j)} rows can pass with {q}, e.g. {[keys[use[i]] for i in j[:3]]}")
            i = int(np.argmin(m))
            info[q] = {"out by the error": int(((worst[q] > 1) & np.isfinite(worst[q])).sum()), "without a value at some "
                       "corner": int(np.isinf(worst[q]).sum()), "out by the clipping only": int(((worst[q] <= 1) & (m > 1)).sum()),
                       "closest": [keys[use[i]], float(worst[q][i]), float(cl[i])]}
        self.info["dropped supply rows in the files of the run"] = {
            "rows": len(use), "closest": "row, error over the loosest limit, clipping over the cutoff", "columns": info}
        T.note(f"{len(use)} supply rows that the space dropped stay in the files of the run with their linear columns of S5m, and "
               f"with nonlinear ones only at the corners evaluated before the drop; every one fails every search")
        return {keys[j] for j in use}

    # ---------------------------------------------------------------- range values with own sweeps
    def ranges(self) -> None:
        T, n = self.T, self.args.range_rows
        # the records can hold rows of another selection (decoupled baselines in a uniform run): only rows of this one
        own = {k: v for k, v in self.R.rng_own.items() if k[1] == "supply" and k in self.R.sp.index}
        own.update({k: v for k, v in self.R.rng_s6d.items() if k not in own and k in self.R.sp.index})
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
        if self.fine and n:
            # finer rows at both nodes, the chosen ones first: their range values are new at the input remap as well
            asked, by = {self.E.r8.nkey(k) for p in self.fines for k in jload(p / "rows.json")["new"]}, {}
            for src in (self.R.rng_own, self.R.rng_s6d):
                for k, pairs in src.items():
                    if k in asked:
                        own.setdefault(k, pairs)
                        by.setdefault((k[1], k not in chosen), set()).update((self.E.r8.kstr(k), pk) for pk in pairs)
            for node in NODES:
                m = n
                for other in (False, True):
                    c = sorted(by.get((node, other), set()) - set(jobs))
                    got = [c[i] for i in sorted(rng.choice(len(c), min(m, len(c)), replace=False))]
                    jobs, m = jobs + got, m - len(got)
            self.info["range values of finer rows"] = {f"{q[0]}, {'other' if q[1] else 'chosen'}": len(v)
                                                       for q, v in sorted(by.items())}
        if self.s6d and not jobs and n:
            self.missing("no range value of a supply row with a nonlinear read in sel/range.json")
        pts, worst = {}, {}
        grid = self.Tm.grid
        for ks, pk in jobs:
            k = self.E.r8.nkey(ks)
            g = self.guard[k[1]]
            rows = "supply rows" if k[1] == "supply" else "input-remap rows"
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
            st = self.BE.edl.get(k, {}).get(tags[1])
            if st is not None:
                for i in (0, len(grid) - 1):
                    dl = self.data_line(pr, ks, grid[i])
                    for lv in (16, 15):
                        T.num(f"data-line term of {rows}, own sweeps", dl[lv], float(st[lv][i]), TOL_OWN,
                              f"{ks} {tags[1]} a {grid[i]:.3f}")
            for c in L.COLS_ERR:
                if c not in cols:
                    continue
                e = np.array([v[c] for v in val])
                rec = [num(x) for x in cols[c]]
                mine = [float(np.max(e)), None, e[self.Tm.idx(1.0)], e[ip["1y"]], e[ip["1d"]], e[ip["30d"]]]
                what = "nonlinear" if c in NL else "linear"
                for q, m in enumerate(mine):
                    if m is not None:
                        T.num(f"range values of {rows}, {what} columns, own sweeps, {self.rule} rule", m, rec[q],
                              TOL_OWN, f"{ks} {pk} {c} [{q}]", FLOOR_LSB)
                i = self.Tm.idx(rec[1])
                T.num("range values: the maximum lies at the stored drift factor", float(np.max(e)),
                      e[i] if i >= 0 else math.nan, TOL_OWN, f"{ks} {pk} {c}", FLOOR_LSB)
                if c in exact:
                    ea = self.BE.e_add2(k, tags[1], self.BE.lv_of(c), True)
                    if ea is not None:
                        T.num(f"exact budget values of {rows}, own sweeps, guard {g:g}",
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
        src = jload(self.run / "s6d.json").get("exclusions_from") if self.s6d else None
        if src:
            ref, mine = self.root / src, jload(self.run / "s6d.json")
            theirs, done = jload(ref / "s6d.json"), jload(ref / "independent_check.json")
            T.same("amendment 5: the source of the exclusions is confirmed, checked and of the same kind",
                   ["confirmed", True] + [mine.get(q) for q in ("baseline", "space", "fine", "static_energy_ratio")],
                   [jload(ref / "state.json").get("status"), done.get("pass")]
                   + [theirs.get(q) for q in ("baseline", "space", "fine", "static_energy_ratio")], src)
            more = [list(x) for x in jload(ref / "state.json")["excluded"] if list(x) not in start]
            T.same("amendment 5: exclusions taken over", sorted(map(str, more)),
                   sorted(map(str, mine.get("excluded_from_selection") or [])), src)
            start = start + more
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
        if self.s6d and extra:
            # amendment 4: conditions of an earlier round whose budget with the extracted error of S6h exceeds the limit; a
            # run that follows such a round carries the exclusions of both
            meta, over = jload(self.run / "s6d.json"), set()
            chain = bool(meta.get("postlayout_run"))
            while meta.get("postlayout_run"):
                ratio = {}
                for c in jload(self.root / meta["postlayout_run"] / "decision.json")["cases"]:
                    if c["budget_extracted_over_L"] > 1.0:
                        ratio[c["ks"]] = max(ratio.get(c["ks"], 0.0), c["ratio"])
                r0 = int(jload(self.root / meta["follows"] / "state.json")["round"])
                for c in rounds[r0][1]["rows"]:
                    if c["ks"] in ratio:
                        q = c["points"][c["binding_point"]]["e_sys"] / float(c["L"])
                        if c["budget_sys_over_L"] ** 2 + q * q * (ratio[c["ks"]] ** 2 - 1.0) > 1.0:
                            over.add(ek((c["scenario"], c["ks"], c["col"], c["L"])))
                meta = jload(self.root / meta["follows"] / "s6d.json")
            if chain:
                T.same("exclusions after the layout (S6h)", sorted(map(str, over)), sorted(map(str, extra)), "state.json")
                extra -= over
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
        return sorted(p for q in ("S6d_*", "S6j_*") for p in (self.root / "results").glob(q)
                      if p != self.run and "space" not in p.name)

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
            # S6d: with two smallest baselines of the same area a group counts only if both are met (protocol, Q2d)
            q2 = {"SMALLEST_BASELINE": [sum(x <= R_MAX for x in G["small_every" if self.s6d else "small"]), G["groups"]],
                  "SAME_NODE": [sum(x <= R_MAX for x in G["same"]), G["groups"]]}
            if self.s6d:                          # the count of S5p, printed next to it
                q2["one of two equal ones"] = [sum(x <= R_MAX for x in G["small"]), G["groups"]]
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
        self.against_first()
        self.against_each()
        if self.s6d and self.which == "uniform":
            old = {(s["scenario"], s["group"]): s for s in jload(self.root / self.cfg["s5p_run"] / "sel" /
                                                                "selections.json")["selections"]}
            for s in self.sels:
                o = old.get((s["scenario"], s["group"]))
                a, b = ((x or {}).get("U", {}).get("dac_remap") or {} for x in (o, s))
                T.same("R4d: baseline at the input remap as in S5p", a.get("ks", a.get("status")),
                       b.get("ks", b.get("status")), f"{s['scenario']}|{s['group']}")

    # ---------------------------------------------------------------- R3j and Q1j
    def references(self) -> tuple:
        """(selection for R3j, selection for Q1j), both with uniform baselines and the form each. R3j: the first such
        selection in the order of records_from; it can be on the finer grid itself. Q1j: the one on the old grid."""
        def fits(p):
            if not (p / "s6d.json").exists() or p.name.endswith("_smoke") or p.resolve() == self.run.resolve():
                return False
            v = [x for x in jload(p / "s6d.json").values() if isinstance(x, str)]
            return "uniform" in v and "each" in v
        src = self.meta.get("records_from") or []
        named = [Path(x) if Path(x).is_absolute() else self.root / x for x in ([src] if isinstance(src, str) else src)]
        named = [p for p in named if fits(p)]
        old = [p for p in named + [p for p in self.other_runs() if fits(p)] if not jload(p / "s6d.json").get("fine")]
        old = old[0] if old else None
        return (named[0] if named else old), old

    def reference(self, p, what: str) -> dict:
        """The searches of a reference selection, which must be complete."""
        if p is None or not (p / "sel" / "selections.json").exists():
            self.missing(f"{what}: the reference selection is not there")
            return {}
        fj, fs = jload(p / "sel" / "selections.json"), jload(p / "state.json")
        if not self.smoke and (fj.get("status") != "decided" or fs.get("status") != "confirmed"):
            self.missing(f"{what}: {p.name} is not complete ({fj.get('status')}, {fs.get('status')})")
        return {(s["scenario"], s["group"]): s for s in fj["selections"]}

    def against_first(self) -> None:
        """R3j: every baseline of a uniform selection of the form each is that of the reference, unless the pools of this
        run excluded it. Q1j: layout area of the co-design cell on the finer grid over that on the old one."""
        if not (self.fine and self.which == "uniform" and self.form == "each"):
            return
        T, (ref, first) = self.T, self.references()
        base, old = self.reference(ref, "R3j"), self.reference(first, "Q1j")
        if not base or not old:
            return
        out_ = {(x[0], x[1], x[2], round(float(x[3]), 9)) for x in self.state["excluded"]}
        cells = {}
        if (first / "sel" / "cells.json").exists():
            for c in jload(first / "sel" / "cells.json")["cells"]:
                if c.get("clean"):
                    cells[self.E.r8.nkey(c["cell"])] = float(c["area_um2"])
        moved, ratios, stopped, name = [], {}, [], "R3j: baseline as in the reference selection"
        for s in self.sels:
            g = (s["scenario"], s["group"])
            t, col = float(s["group"].split("|")[-1]), col_of(s["group"])
            if g not in base or g not in old:
                self.missing(f"R3j, Q1j: {'|'.join(g)} is not in {ref.name} or {first.name}")
                continue

            def cell(q, n):
                x = (q.get("U") or {}).get(n) or {}
                return x.get("ks", x.get("status")), "ks" in x
            for n in NODES:
                (x, chosen), (y, _) = cell(base[g], n), cell(s, n)
                if x != y and chosen and (g[0], x, col, round(1.10 * t, 9)) in out_:
                    moved.append(["|".join(g), n, x, y])
                    T.item(name, "exact")["compared"] += 1
                    continue
                T.same(name, x, y, f"{ref.name} {'|'.join(g)}|{n}")
            o = old[g]
            same = {n: cell(o, n)[0] == cell(s, n)[0] for n in NODES}
            for lab, a in (o.get("M") or {}).items():
                b, w = (s.get("M") or {}).get(lab) or {}, f"{'|'.join(g)}|{lab}"
                if "ks" not in (a or {}):
                    continue
                gone = (g[0], a["ks"], col, round(t, 9)) in out_
                if "ks" not in b:
                    if b.get("status") == "none_within_budget":
                        stopped.append(w)
                    elif same[lab.split(">")[0]] and not gone:
                        T.fail(f"Q1j: {w}: {a['ks']} on the old grid, {b.get('status')} on the finer one")
                    continue
                if same[lab.split(">")[0]] and not gone:
                    it = T.item("Q1j: with the same baseline the finer grid ends on no larger footprint", "rule")
                    it["compared"] += 1
                    if float(b["area"]) > float(a["area"]) * (1 + 1e-12):
                        it["differ"] += 1
                        T.fail(f"Q1j: {w}: {a['ks']} ({a['area']}) on the old grid, {b['ks']} ({b['area']}) on the finer one")
                x = cells.get(self.E.r8.nkey(a["ks"]), self.area(a["ks"]))
                y = self.area(b["ks"])
                if x and y:
                    ratios[(*g, lab)] = y / x
        if moved:
            T.note(f"R3j: {len(moved)} baselines differ from {ref.name} because the pools excluded the cell of that run")
        if stopped:
            T.note(f"{len(stopped)} searches end at the rejection limit on the finer grid and had a cell on the old one: "
                   f"{stopped[:4]}")
        by = {}
        for (scn, name, lab), r in ratios.items():
            t = name.split("|")[-1]
            for q in ("all", lab, f"{scn}|{t}", f"{scn}|{t}|{lab}", scn, t):
                by.setdefault(q, []).append(r)
        for scn, name in sorted({q[:2] for q in ratios}):
            v = [r for q, r in ratios.items() if q[:2] == (scn, name)]
            by.setdefault("groups, smallest ratio", []).append(min(v))
            v = [ratios[(scn, name, f"{n}>{n}")] for n in NODES if (scn, name, f"{n}>{n}") in ratios]
            if v:
                by.setdefault("groups, same node", []).append(min(v))
        med = {q: {"n": len(v), "min": min(v), "q1": float(np.percentile(v, 25)), "median": float(np.median(v)),
                   "q3": float(np.percentile(v, 75)), "max": max(v)} for q, v in sorted(by.items())}
        self.info["R3j"] = {"reference": self.rel(ref), "baselines moved by the pools": moved}
        self.info["Q1j"] = {"old grid": self.rel(first), "ratios": med, "searches": {"|".join(q): r for q, r in ratios.items()},
                            "at the rejection limit on the finer grid only": stopped}
        hit = []

        def walk(o, path):
            if isinstance(o, dict):
                for q, v in o.items():
                    walk(v, path + [str(q)])
            elif isinstance(o, (int, float)) and not isinstance(o, bool) and path[-1] == "median" \
                    and any("q1j" in q.lower() for q in path):
                hit.append(("/".join(path), float(o)))
        dec = jload(self.run / "decision_s6d.json")
        walk(dec, [])
        for p, v in hit:
            T.num("Q1j: stored medians", min((m["median"] for m in med.values()), key=lambda m: abs(m - v), default=math.nan),
                  v, 1e-9, p)
        if not hit:
            T.note("no stored median of Q1j was recognised; mine are in the output")

    def against_each(self) -> None:
        """Amendment 5: a selection of the form life against the one of the form each whose exclusions it starts with. The
        baselines do not depend on the leakage condition. The leakage ratio of a cell in the form life is not above that in
        the form each, so a cell chosen there passes here too, and the search ends on it or on a smaller one."""
        src = self.meta.get("exclusions_from")
        if not src or self.form != "life":
            return
        T, ref = self.T, self.root / src
        base = self.reference(ref, "amendment 5")
        ek = lambda x: (x[0], x[1], x[2], round(float(x[3]), 9))
        late = {ek(x) for x in self.state["excluded"]} - {ek(x) for x in jload(ref / "state.json")["excluded"]}
        n = dict.fromkeys(("same cell", "smaller cell", "cell in life only", "no cell in both", "excluded by the pools of this run",
                           "other baseline", "at the rejection limit"), 0)
        it = T.item("amendment 3: in the form life no search ends on a larger footprint", "rule")
        for s in self.sels:
            g, col, t = (s["scenario"], s["group"]), col_of(s["group"]), float(s["group"].split("|")[-1])
            old, moved = base.get(g), {}
            if old is None:
                self.missing(f"amendment 5: {'|'.join(g)} is not in {ref.name}")
                continue
            for q in NODES:
                x, y = ((v.get("U") or {}).get(q) or {} for v in (old, s))
                moved[q] = x.get("ks") != y.get("ks")
                if moved[q] and (g[0], x.get("ks"), col, round(1.10 * t, 9)) in late:
                    continue
                T.same("amendment 5: baseline as in the form each", x.get("ks", x.get("status")), y.get("ks", y.get("status")),
                       f"{'|'.join(g)}|{q}")
            for lab in sorted(set(old.get("M") or {}) | set(s.get("M") or {})):
                a, b = ((v.get("M") or {}).get(lab) or {} for v in (old, s))
                if moved[lab.split(">")[0]]:
                    n["other baseline"] += 1
                elif "ks" not in a:
                    n["cell in life only" if "ks" in b else "no cell in both"] += 1
                elif (g[0], a["ks"], col, round(t, 9)) in late:
                    n["excluded by the pools of this run"] += 1
                elif "ks" not in b and b.get("status") == "none_within_budget":
                    n["at the rejection limit"] += 1
                else:
                    it["compared"] += 1
                    if "ks" not in b or float(b["area"]) > float(a["area"]) * (1 + 1e-12):
                        it["differ"] += 1
                        T.fail(f"amendment 3: {'|'.join(g)}|{lab}: {a['ks']} in the form each, {b.get('ks', b.get('status'))} in life")
                    else:
                        n["same cell" if a["ks"] == b["ks"] else "smaller cell"] += 1
        self.info["against the form each"] = {"reference": self.rel(ref), "searches": n}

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
                x = re.search(rf"{f}(?:_|: )(\d+)/(\d+)", v)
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
                    # two tables for the smallest baseline: with the better of two tied ones, and with all of them
                    which = "counts if every tied baseline must be met" if "smallest_all" in p.lower() else "counts"
                    if st and nm:
                        for r in want & set(ks):
                            v = o[ks[r]]
                            v = int(str(v).split("/")[0])
                            found += 1
                            T.same("Q2: counts at the other ratios", res[st]["ratios"][nm][which][f"{r:g}"], v, f"{p} {r:g}")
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
