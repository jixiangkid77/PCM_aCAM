"""Part A of the check R3d of S6d: the spaces of results/S6d_space_<stamp>.

Written from experiments/S6d_protocol.md, experiments/S6d_config.json and the stored files only (see the docstring of
s6d_independent_check.py for what I did not read). What is checked is listed in the docstring of that script. The spaces
of S6j use the same class with the changes in fine_part.py.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np

import own_law as L

TOL_SAME = 1e-12          # values that must be the stored ones of S5m, or follow from them in closed form
TOL_OWN = 1e-6            # values from my own sweeps against stored ones
SEED = 20261224
CUT = {"U": 0.08, "M": 0.06}
ISO_KEEP = ("area_um2", "energy_fJ", "c15", "c14", "v_sp_L6T", "v_sp_UINV")
LIN = L.COLS_LINEAR
READ27 = (("27", "iso", "27"), ("other", "pair", "27>-40"), ("other", "pair", "27>85"))
PAIRS = [f"{p}>{r}" for p in L.TEMPS for r in L.TEMPS if p != r]


def jload(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def gload(p):
    with gzip.open(p, "rt", encoding="utf-8") as f:
        return json.load(f)


def sha(p) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def num(x) -> float:
    return math.nan if x is None else float(x)


def dev(a, b) -> float:
    a, b = float(a), float(b)
    if not (math.isfinite(a) and math.isfinite(b)):
        return 0.0 if (math.isnan(a) and math.isnan(b)) or a == b else math.inf
    s = max(abs(a), abs(b))
    return 0.0 if s == 0 else abs(a - b) / s


class Tally:
    """Values compared and values that differ, per item; an item that compared nothing where it should fails."""

    def __init__(self):
        self.items, self.fails, self.notes = {}, [], []

    def item(self, name: str, tol=None) -> dict:
        return self.items.setdefault(name, {"compared": 0, "differ": 0, "max_dev": 0.0, "tolerance": tol})

    def num(self, name, mine, stored, tol, where, floor: float = 0.0) -> bool:
        """Relative comparison; a difference of at most `floor` (absolute) counts as none, for values that vanish."""
        it = self.item(name, tol)
        it["compared"] += 1
        d = 0.0 if abs(float(mine) - float(stored)) <= floor else dev(mine, stored)
        if d > it["max_dev"]:
            it["max_dev"], it["max_dev_at"] = (d if math.isfinite(d) else 1e300), where
        if d > tol:
            it["differ"] += 1
            self.fail(f"{name}: {where}: mine {float(mine)!r}, stored {float(stored)!r} (relative {d:.3g})", name)
            return False
        return True

    def same(self, name, mine, stored, where) -> bool:
        it = self.item(name, "exact")
        it["compared"] += 1
        if mine != stored:
            it["differ"] += 1
            self.fail(f"{name}: {where}: mine {str(mine)[:200]}, stored {str(stored)[:200]}", name)
            return False
        return True

    def bulk(self, name, mine: np.ndarray, stored: np.ndarray, tol, where_of) -> None:
        """Whole arrays; NaN equals NaN only."""
        it = self.item(name, tol)
        m, s = np.asarray(mine, float), np.asarray(stored, float)
        it["compared"] += int(m.size)
        if m.size == 0:
            return
        both = np.isfinite(m) & np.isfinite(s)
        d = np.where(both, 0.0, np.where(np.isnan(m) & np.isnan(s), 0.0, np.inf))
        den = np.maximum(np.maximum(np.abs(m), np.abs(s)), 1e-300)
        d = np.where(both, np.abs(np.where(both, m - s, 0.0)) / den, d)
        w = np.unravel_index(int(np.argmax(d)), d.shape)
        if d[w] > it["max_dev"]:
            it["max_dev"], it["max_dev_at"] = float(min(d[w], 1e300)), where_of(*w)
        bad = np.argwhere(d > tol)
        it["differ"] += len(bad)
        for b in bad[:20]:
            b = tuple(b)
            self.fail(f"{name}: {where_of(*b)}: mine {float(m[b])!r}, stored {float(s[b])!r}", name)

    def fail(self, msg: str, name: str = "") -> None:
        self.fails.append(msg)

    def note(self, msg: str) -> None:
        self.notes.append(msg)


# --------------------------------------------------------------------------------------------- the S5m spaces
class Old:
    """S5m spaces: arrays per combo and read."""

    def __init__(self, run: Path):
        self.run = run
        self.plan = jload(run / "plan.json")
        self.combos = list(self.plan["combos"])
        self.keys, self.v, self.prune = None, {}, {}
        self.icols = L.COLS_ERR + LIN[2:] + ISO_KEEP
        self.pcols = L.COLS_ERR + LIN[2:]
        for n in self.combos:
            d = gload(run / "space" / f"{n}.json.gz")
            if self.keys is None:
                self.keys = d["keys"]
            if d["keys"] != self.keys:
                raise RuntimeError(f"{n}: the rows differ between the S5m spaces")
            for t, rec in d["iso"].items():
                self.v[(n, "iso", t)] = np.array([[math.nan if r is None else num(r.get(c)) for c in self.icols]
                                                  for r in rec])
            for pk, rec in d["pairs"].items():
                self.v[(n, "pair", pk)] = np.array([[math.nan if r is None else num(r.get(c)) for c in self.pcols]
                                                    for r in rec])
            self.prune[n] = d["prune"]
        self.index = {k: i for i, k in enumerate(self.keys)}
        self.part = [L.parse(k) for k in self.keys]

    def col(self, n: str, kind: str, t: str, c: str) -> np.ndarray:
        cols = self.icols if kind == "iso" else self.pcols
        return self.v[(n, kind, t)][:, cols.index(c)]

    def linear(self, n: str, kind: str, t: str) -> np.ndarray:
        """The smaller of the two linear error columns."""
        return np.minimum(self.col(n, kind, t, "e15"), self.col(n, kind, t, "e14"))


def kfmt(node, d, k, inv, w, l) -> str:
    return f"U|{node}|{d:g}|{k:g}|{inv}|{w:g}|{l:g}"


# --------------------------------------------------------------------------------------------- the screen
def screen_sets(cfg: dict, old: Old, inverters: dict) -> dict:
    """The rows that the rule of 'screen' keeps, from the values of S5m.

    'Clipped at some corner': min(c14, c15) at 27 C above the cutoff of the family at some corner and supply (this uses
    the stored values of rows that S5m pruned as well). 'Linear error': the smaller of e15 and e14; a read without a
    stored value (pruned in S5m) counts as no evidence. A row infeasible at 27 C somewhere is left out.
    Two readings of the linear limit, reported apart:
      literal   the error of the row (of the baseline with the same dividers) at every corner and supply;
      unclipped only at the corners and supplies where that S5m row is not clipped at 27 C.
    For the supply rows both give the same set, since a clipped row is left out anyway."""
    sc = cfg["screen"]
    lim, area = sc["linear_lsb"], sc["area_um2"]
    n = len(old.keys)
    worst = np.full(n, -np.inf)                  # largest linear error over limit, literal reading
    worst_u = np.full(n, -np.inf)                # the same where the row is not clipped
    at = np.empty(n, dtype=object)               # where the second one lies
    lim27 = {node: np.array([(lim["27"][f"{p[2]:g}"] if node == "supply" else lim["dac_remap"]) for p in old.part])
             for node in ("supply", "dac_remap")}
    limo = {node: np.array([(lim["other"][f"{p[2]:g}"] if node == "supply" else lim["dac_remap"]) for p in old.part])
            for node in ("supply", "dac_remap")}
    sup = np.array([p[1] == "supply" for p in old.part])
    l27, lot = np.where(sup, lim27["supply"], lim27["dac_remap"]), np.where(sup, limo["supply"], limo["dac_remap"])
    clipped, infeasible = np.zeros(n, bool), np.zeros(n, bool)
    cut = np.array([CUT[p[0]] for p in old.part])
    for c in old.combos:
        cl = np.fmin(old.col(c, "iso", "27", "c15"), old.col(c, "iso", "27", "c14"))
        here = np.nan_to_num(cl, nan=0.0) > cut
        clipped |= here
        for kind, k2, t in READ27:
            v = old.linear(c, k2, t)
            r = np.where(np.isfinite(v), v / (l27 if kind == "27" else lot), -np.inf)
            worst = np.maximum(worst, r)
            r = np.where(here, -np.inf, r)
            for i in np.flatnonzero(r > worst_u):
                at[i] = (c, k2, t)
            worst_u = np.maximum(worst_u, r)
        infeasible |= ~np.isfinite(old.col(c, "iso", "27", "e15"))
    foot = np.array([L.cell_area(p[5], p[6], p[3], inverters[p[4]]) for p in old.part])
    want_old, left_old = [], {}
    for i, p in enumerate(old.part):
        if p[1] != "supply" or infeasible[i]:
            continue
        why = [w for w, b in (("clipped", clipped[i]), ("linear", worst[i] > 1), ("area", foot[i] > area["supply"]))
               if b]
        if why:
            left_old[old.keys[i]] = (why, float(worst_u[i]), at[i])
        else:
            want_old.append(old.keys[i])
    want_new, want_new_literal, left_new, base = [], [], {}, {}
    for i, p in enumerate(old.part):
        if p[0] != "U" or infeasible[i]:
            continue
        for kp in cfg["decoupled"]["pulldown_k"]:
            if not kp < p[3]:
                continue
            ks = kfmt(p[1], p[2], float(kp), p[4], p[5], p[6])
            base[ks] = i
            a = L.cell_area(p[5], p[6], float(kp), inverters[p[4]])
            why = [w for w, b in (("linear", worst_u[i] > 1), ("area", a > area[p[1]])) if b]
            if why:
                left_new[ks] = (why, float(worst_u[i]), at[i])
            else:
                want_new.append(ks)
            if worst[i] <= 1 and a <= area[p[1]]:
                want_new_literal.append(ks)
    return {"old": want_old, "new": want_new, "new_literal": want_new_literal, "left_old": left_old,
            "left_new": left_new, "base": base}


# --------------------------------------------------------------------------------------------- the check
class SpaceCheck:
    PART = "A (spaces)"
    NEW = "decoupled rows"                        # names of the added rows in the items
    CLOSED = "decoupled rows: footprint, static energy and switching points in closed form"
    AT_SUPPLY = ("R2d at the supply node: linear columns at P = R equal those of an S5m row with the same pull-down, "
                 "inverter and D")
    NONE_IS_OUT = ("dropped rows",)               # classes in which a missing operating point is a reason
    MEASURE = "linear error over limit in S5m"    # what the rows left out by the screen are sorted by

    def __init__(self, root: Path, run: Path, cfg: dict, consts: dict, args):
        self.root, self.run, self.cfg, self.args = root, run, cfg, args
        self.c = consts                       # jcfg, inverters, lib_of, g_lo, g_hi, a1y
        self.T = Tally()
        self.smoke = run.name.endswith("_smoke")
        self.partial = [x for x in (getattr(args, "combos", None) or "").split(",") if x]
        self.complete = True
        self.combos, self.info = [], {}

    def missing(self, what: str) -> None:
        self.complete = False
        self.T.fail(f"incomplete: {what}")

    # ---------------------------------------------------------------- files
    def files(self) -> None:
        for f in ("plan.json", "rows.json", "config_used.json") + (() if self.partial else ("check.json",)):
            if not (self.run / f).exists():
                self.missing(f"{f} is not there")

    def load(self) -> bool:
        T, run, cfg = self.T, self.run, self.cfg
        want = list(cfg["smoke"]["combos"] if self.smoke else cfg["combo_order"])
        self.files()
        if not (run / "rows.json").exists() or not (run / "plan.json").exists():
            return False
        self.rows = jload(run / "rows.json")
        plan = jload(run / "plan.json")
        T.same("plan: corners and supplies", sorted(want), sorted(plan["combos"]), "plan.json")
        if (run / "config_used.json").exists():
            T.same("config_used.json is the plan of S6d", cfg, jload(run / "config_used.json"), "config_used.json")
        self.old = Old(self.root / cfg["s5m_run"])
        T.same("the S5m spaces hold the 15 corners and supplies", sorted(cfg["combo_order"]), sorted(self.old.combos),
               cfg["s5m_run"])
        inputs = plan.get("inputs", {})
        for n in want:
            f = f"{cfg['s5m_run']}/space/{n}.json.gz"
            T.same("inputs are the S5m files", sha(self.root / f), inputs.get(f), f)
        return self.load_spaces(want)

    def load_spaces(self, want: list) -> bool:
        """The files of the corners and supplies; with --combos only those named there."""
        T, run = self.T, self.run
        self.combos, self.d, self.dead, self.gone = [], {}, {}, set()
        if self.partial:
            other = [n for n in self.partial if n not in want]
            if other:
                self.missing(f"--combos: {other} are not in the plan")
            for n in want:                        # rows dropped at any finished corner are not evaluated further
                q = run / "space" / f"{n}.dead.json"
                if n not in self.partial and q.exists():
                    dead = jload(q)
                    self.gone |= {x if isinstance(x, str) else x[0] for x in dead}
            want = [n for n in want if n in self.partial]
            self.info["partial"] = want
        for n in want:
            p = run / "space" / f"{n}.json.gz"
            q = run / "space" / f"{n}.dead.json"
            if not p.exists():
                self.missing(f"space/{n}.json.gz is not there")
                continue
            try:
                d = gload(p)
                rows = d["rows"]
            except (OSError, EOFError, ValueError, KeyError) as e:
                self.missing(f"space/{n}.json.gz cannot be read ({type(e).__name__})")
                continue
            if not q.exists():
                self.missing(f"space/{n}.dead.json is not there")
                dead = []
            else:
                dead = jload(q)
            dead = list(dead) if isinstance(dead, dict) else [x if isinstance(x, str) else x[0] for x in dead]
            if not rows:
                self.missing(f"space/{n}.json.gz holds no rows")
                continue
            self.combos.append(n)
            self.d[n], self.dead[n] = d, dead
            if (run / "space" / f"{n}.state.pkl").exists():
                T.note(f"space/{n}.state.pkl is still there beside the finished file")
        return bool(self.combos)

    # ---------------------------------------------------------------- which rows
    def check_rows(self) -> None:
        T, old = self.T, self.old
        S = self.S = screen_sets(self.cfg, old, self.c["inverters"])
        ro, rn = self.rows["old"], self.rows["new"]
        T.same("rows.json: no row twice", len(ro) + len(rn), len(set(ro) | set(rn)), "rows.json")
        if self.smoke:
            T.same("rows.json: the smoke rows", sorted(self.cfg["smoke"]["rows"]), sorted(ro + rn), "rows.json")
            T.same("rows.json: 'old' are rows of S5m, 'new' are not", [True, False],
                   [all(k in old.index for k in ro), any(k in old.index for k in rn)], "rows.json")
            T.note("smoke folder: rows.json holds the smoke rows, so the screen has nothing to compare here")
        else:
            for name, mine, st in (("supply rows of S5m", S["old"], ro), ("decoupled rows", S["new"], rn)):
                m, s = set(mine), set(st)
                it = T.item(f"screen: {name}", "exact")
                it["compared"] += len(m | s)
                lost, extra = sorted(m - s), sorted(s - m)
                info = {"rule": len(m), "rows.json": len(s), "missing": len(lost), "extra": len(extra)}
                for what, x in (("that the rule keeps are not in rows.json", lost),
                                ("of rows.json are left out by the rule", extra)):
                    if x:
                        it["differ"] += len(x)
                        T.fail(f"screen: {name}: {len(x)} rows {what}, e.g. {x[:3]}")
                if name == "decoupled rows":
                    lit = set(S["new_literal"])
                    info["literal reading"] = {"rule": len(lit), "missing": len(lit - s), "extra": len(s - lit)}
                    if lit != m:
                        T.note(f"screen: with the linear limit read literally (at all corners and supplies) the rule "
                               f"keeps {len(lit)} decoupled rows; rows.json holds {len(s - lit)} more and lacks "
                               f"{len(lit - s)}. rows.json equals the rule if the baseline is judged only where it is "
                               f"not clipped at 27 C. The extra rows cost time only")
                self.info[f"screen {name}"] = info
        self.check_presence(ro, rn)

    def check_presence(self, ro: list, rn: list) -> None:
        """Every row is either in every space or dropped somewhere."""
        T = self.T
        allrows = set(ro) | set(rn)
        gone = self.gone | {k for v in self.dead.values() for k in v}
        self.kept = [k for k in ro + rn if k not in gone]
        n_null = 0
        for n in self.combos:
            rows = set(self.d[n]["rows"])
            T.same("space: only rows of rows.json", [], sorted(rows - allrows)[:5], n)
            T.same("space: a dropped row is not stored", [], sorted(rows & set(self.dead[n]))[:5], n)
            T.same("space: dropped rows are rows of rows.json", [], sorted(set(self.dead[n]) - allrows)[:5], n)
            lost = [k for k in self.kept if k not in rows]
            if lost:
                self.missing(f"{n}: {len(lost)} rows are neither stored nor dropped at any corner, e.g. {lost[:3]}")
            T.item("space: every row stored or dropped", "exact")["compared"] += len(allrows)
            s = self.d[n].get("summary", {})
            T.same("space: summary counts", [len(rows), len(self.dead[n])], [s.get("kept"), s.get("dead_here")], n)
            for k, r in self.d[n]["rows"].items():
                iso_none = [t for t in ("-40", "27", "85") if r["iso"].get(t) is None]
                pr = r.get("pairs") or {}
                if iso_none:
                    n_null += 1
                    continue
                bad = [p for p in PAIRS if pr.get(p) is None or any(pr[p].get(c) is None for c in self.old.pcols)]
                bad += [t for t in ("-40", "27", "85") if any(r["iso"][t].get(c) is None for c in self.old.icols)]
                if bad:
                    self.missing(f"{n}: {k} has no complete values at {bad}")
        self.info["rows"] = {"rows.json": len(allrows), "dropped at some corner": len(gone),
                             "kept at every corner": len(self.kept), "rows with an infeasible temperature": n_null,
                             "dropped per corner": {n: len(self.dead[n]) for n in self.combos}}

    # ---------------------------------------------------------------- R1d and closed forms
    def arr(self, n: str, keys: list, kind: str, t: str, cols) -> np.ndarray:
        rows, part = self.d[n]["rows"], ("iso" if kind == "iso" else "pairs")
        out = np.full((len(keys), len(cols)), np.nan)
        for i, k in enumerate(keys):
            r = rows[k][part].get(t) if rows[k].get(part) else None
            if r is not None:
                out[i] = [num(r.get(c)) for c in cols]
        return out

    def check_stored(self) -> None:
        T, old = self.T, self.old
        ro, rn = set(self.rows["old"]), set(self.rows["new"])
        absent = 0
        # one S5m row per pull-down, inverter, D for the closed forms of the decoupled rows (supply node)
        by_pd = {}
        for i, p in enumerate(old.part):
            by_pd.setdefault((p[1], p[2], p[3], p[4]), []).append(i)
        for n in self.combos:
            ko = [k for k in self.d[n]["rows"] if k in ro]
            kn = [k for k in self.d[n]["rows"] if k in rn]
            io = np.array([old.index[k] for k in ko], int)
            for kind, t in [("iso", str(x)) for x in L.TEMPS] + [("pair", p) for p in PAIRS]:
                cols = LIN + (ISO_KEEP if kind == "iso" else ())
                if ko:
                    st = self.arr(n, ko, kind, t, cols)
                    mi = np.column_stack([old.col(n, kind, t, c)[io] for c in cols])
                    no = np.isnan(mi).any(axis=1)
                    absent += int(no.sum())
                    T.bulk("R1d: supply rows keep the linear and other values of S5m", mi[~no], st[~no], TOL_SAME,
                           lambda a, b, kk=[k for k, x in zip(ko, no) if not x]: f"{n} {t} {kk[a]} {cols[b]}")
                if kn:
                    lin = self.arr(n, kn, kind, t, LIN)
                    T.bulk("linear columns are the larger branch", np.column_stack(
                        [np.maximum(lin[:, 2], lin[:, 3]), np.maximum(lin[:, 4], lin[:, 5])]), lin[:, :2], TOL_SAME,
                        lambda a, b: f"{n} {t} {kn[a]} {LIN[b]}")
                    kr = [k for k in kn if L.parse(k)[1] == "dac_remap"]
                    if kr:
                        nl = self.arr(n, kr, kind, t, L.COLS_NL)
                        ls = self.arr(n, kr, kind, t, ("e14",) + ("e15",) * 9)
                        T.bulk("input remap: the nonlinear columns are the linear ones", ls, nl, TOL_SAME,
                               lambda a, b: f"{n} {t} {kr[a]} {L.COLS_NL[b]}")
                if kind == "iso" and kn:
                    st = self.arr(n, kn, kind, t, ISO_KEEP + LIN)
                    mi = np.full_like(st, np.nan)
                    use = np.zeros(st.shape, bool)
                    for i, k in enumerate(kn):
                        fam, node, d, kp, inv, w, l = L.parse(k)
                        if not np.isfinite(st[i, 0]):
                            continue
                        mi[i, 0], use[i, 0] = L.cell_area(w, l, kp, self.c["inverters"][inv]), True
                        src = next((j for j in by_pd.get((node, d, kp, inv), [])
                                    if np.isfinite(old.col(n, "iso", t, "v_sp_L6T")[j])), None)
                        if src is None:
                            src = next((j for nd in ("dac_remap", "supply") for dd in (0.15, 0.2, 0.3)
                                        for j in by_pd.get((nd, dd, kp, inv), [])
                                        if np.isfinite(old.col(n, "iso", t, "v_sp_L6T")[j])), None)
                        if src is not None:
                            vl, vu = old.col(n, "iso", t, "v_sp_L6T")[src], old.col(n, "iso", t, "v_sp_UINV")[src]
                            mi[i, 4], mi[i, 5], use[i, 4:6] = vl, vu, True
                            mi[i, 1], use[i, 1] = L.static_energy(node, d, w, l, vl, vu, self.c["a1y"], self.c["g"]), True
                        if node == "supply":
                            # at P = R the linear law at the supply node holds the switching deviation and D only, so
                            # a decoupled row has the value of any S5m row with its pull-down, inverter and D
                            j = next((j for j in by_pd.get((node, d, kp, inv), [])
                                      if np.isfinite(old.col(n, "iso", t, "e15")[j])), None)
                            if j is not None:
                                mi[i, 6:] = [old.col(n, "iso", t, c)[j] for c in LIN]
                                use[i, 6:] = True
                    names = ISO_KEEP + LIN
                    for name, sl in ((self.CLOSED, [0, 1, 4, 5]), (self.AT_SUPPLY, list(range(6, 12)))):
                        m_, s_, u_ = mi[:, sl], st[:, sl], use[:, sl]
                        T.bulk(name, np.where(u_, m_, 0.0), np.where(u_, s_, 0.0), 1e-11,
                               lambda a, b, sl=sl: f"{n} {t} {kn[a]} {names[sl[b]]}")
                        T.items[name]["compared"] -= int((~u_).sum())
        if absent:
            T.note(f"R1d: {absent} row-reads of supply rows have no S5m value (pruned there)")
        self.info["R1d row-reads without an S5m value"] = absent

    # ---------------------------------------------------------------- R7d
    def check_ratios(self) -> None:
        T, old, S = self.T, self.old, self.S
        sc = self.cfg["screen"]
        lim, lo = sc["linear_lsb"], float(sc["ratios_from"])
        rn = set(self.rows["new"])
        best = {}

        def put(key, r, where):
            if r < best.get(key, (math.inf,))[0]:
                best[key] = (float(r), where)
        n_band = {}
        for n in self.combos:
            keys = list(self.d[n]["rows"])
            P = [L.parse(k) for k in keys]
            sup = np.array([p[1] == "supply" for p in P])
            new = np.array([k in rn for k in keys])
            bi = np.array([S["base"].get(k, -1) for k in keys])
            for kind, k2, t in READ27:
                v = self.arr(n, keys, k2, t, L.COLS_ERR)
                own = np.minimum(v[:, 0], v[:, 1])
                low = np.min(v, axis=1)
                base = np.where(bi >= 0, old.linear(n, k2, t)[np.maximum(bi, 0)], np.nan)
                for i, k in enumerate(keys):
                    if not np.isfinite(own[i]):
                        continue
                    d = f"{P[i][2]:g}"
                    limit = lim[kind][d] if sup[i] else lim["dac_remap"]
                    where = f"{n} {t} {k}"
                    if sup[i] and lo * limit <= own[i] <= limit:
                        put(("nonlinear", kind, d), low[i] / own[i], where)
                        n_band[("nonlinear", kind, d)] = n_band.get(("nonlinear", kind, d), 0) + 1
                    if new[i] and np.isfinite(base[i]) and lo * limit <= base[i] <= limit:
                        key = ("decoupled", "supply" if sup[i] else "dac_remap", kind, d if sup[i] else "all")
                        put(key, own[i] / base[i], where)
                        n_band[key] = n_band.get(key, 0) + 1
                        if sup[i]:
                            put(("both", kind, d), low[i] / base[i], where)
        out = {"|".join(k): {"smallest ratio": v[0], "at": v[1], "rows in the band": n_band.get(k)}
               for k, v in sorted(best.items())}
        prune = float(self.cfg["prune_lsb"])
        rule = {}
        for kind in ("27", "other"):
            for d, limit in lim[kind].items():
                rn_ = best.get(("nonlinear", kind, d))
                rd = best.get(("decoupled", "supply", kind, d))
                if rn_ is None:
                    continue
                rule[f"supply|{kind}|{d}"] = {"limit x nonlinear": limit * rn_[0],
                                              "limit x nonlinear x decoupled": limit * rn_[0] * (rd[0] if rd else 1.0)}
        rm = [best[k] for k in best if k[:2] == ("decoupled", "dac_remap")]
        if rm:
            rule["dac_remap"] = {"limit x decoupled": lim["dac_remap"] * min(x[0] for x in rm)}
        it = T.item("R7d: limit times ratios at least 0.33 LSB", prune)
        for k, v in rule.items():
            for q, x in v.items():
                it["compared"] += 1
                if x < prune:
                    it["differ"] += 1
                    T.fail(f"R7d: {k}: {q} = {x:.4f} LSB, below {prune}")
        if not self.smoke and not rule:
            self.missing("no row of the run lies in the band of R7d")
        self.info["R7d"] = {"ratios": out, "limit times ratios (LSB)": rule}
        # the stored ratios may be lower (they can hold rows that were dropped afterwards), never higher
        p = self.run / "check.json"
        if p.exists():
            st = (jload(p).get("R7d") or {}).get("lowest_ratio") or {}
            cmp_ = {}
            for key, v in st.items():
                x = key.split("|")
                r = float(v[0] if isinstance(v, (list, tuple)) else v)
                if x[0] == "decoupled":           # stored as one number; mine per node, kind of read and D
                    y = [b for q, b in best.items() if q[0] == "decoupled" and all(z in q for z in x[1:])]
                    mine = min(y) if y else None
                else:
                    mine = best.get(tuple(x))
                cmp_[key] = {"stored": r, "mine from the kept rows": None if mine is None else mine[0]}
                if mine is not None:
                    i2 = T.item("R7d: the stored ratio is not above that of the kept rows", TOL_SAME)
                    i2["compared"] += 1
                    if r > mine[0] * (1 + TOL_SAME):
                        i2["differ"] += 1
                        T.fail(f"R7d: {key}: stored {r}, but the kept row {mine[1]} has {mine[0]}")
            self.info["R7d"]["against check.json"] = cmp_

    # ---------------------------------------------------------------- own sweeps
    def verdict27(self, val: dict, clip: dict, fam: str) -> dict:
        """val: {read: columns} at programming 27 C; clip: c14 and c15 at 27 C.

        A row can still enter a group if one error column stays within the limit in all three reads and its clipping
        (c14 for the e14 columns, c15 for the others) within the cutoff. 'free' lists these columns; a row without one
        can enter no group, which is what the protocol claims. The narrower statements are recorded: every column
        exceeds the limit in some read ('by column') or all of them in the same read ('by read'); clipping above the
        cutoff at both top levels."""
        lim, cut = float(self.cfg["prune_lsb"]), CUT[fam]
        worst = {c: max(v[c] for v in val.values()) for c in L.COLS_ERR}
        free = [c for c in L.COLS_ERR if worst[c] <= lim and clip["c14" if c.startswith("e14") else "c15"] <= cut]
        low = {t: min(v[c] for c in L.COLS_ERR) for t, v in val.items()}
        c0 = min(worst, key=worst.get)
        return {"free": free, "smallest column per read": low, "best column over the reads": [c0, worst[c0]],
                "clipping": clip, "by column": not worst[c0] <= lim, "by read": [t for t, x in low.items() if not x <= lim],
                "clipped": min(clip.values()) > cut}

    def next_corners(self, k: str, tried: str) -> list:
        """(measure, corner and supply) for the search below: the linear error of the row (of its baseline) against the
        limit of the screen."""
        old, lim = self.old, self.cfg["screen"]["linear_lsb"]
        i = old.index[k] if k in old.index else self.S["base"][k]
        p = L.parse(k)
        r = []
        for n in old.combos:
            v = [old.linear(n, k2, t)[i] / (lim[kind][f"{p[2]:g}"] if p[1] == "supply" else lim["dac_remap"])
                 for kind, k2, t in READ27]
            v = [x for x in v if math.isfinite(x)]
            if n != tried and v:
                r.append((max(v), n))
        return r

    def elsewhere(self, k: str, tried: str, rec: dict) -> bool:
        """A row left out by the screen that is usable where I looked first: the two next corners and supplies at which
        the measure of the screen is largest."""
        p = L.parse(k)
        for _, n in sorted(self.next_corners(k, tried), reverse=True)[:2]:
            corner, v = n.split("_v")
            pts = {t: L.Point(self.c["lib_of"](corner), t, int(v) / 100.0, self.c["inverters"]) for t in L.TEMPS}
            for q in pts.values():
                q.prepare([p[3:]])
            val = {f"27>{t}": L.row_values(pts[27], pts[t], k, self.c["a1y"], self.c["g_lo"], self.c["g_hi"],
                                           rule=self.args.rule) for t in (27, -40, 85)}
            vd = self.verdict27(val, L.top_clipping(pts[27], k, self.c["g_lo"], self.c["g_hi"]), k[0])
            none = {t: x for t in L.TEMPS for x in [L.no_operating_point(pts[t], k, self.c["a1y"])] if x}
            rec.setdefault("other corners", []).append({"at": n, "no operating point": none, **vd})
            if not vd["free"] or (none and "rows left out by the screen" in self.NONE_IS_OUT):
                return True
        return False

    def kept_class(self, k: str) -> tuple:
        """Classes of the kept rows; each gets its own seeded rows."""
        return ("old" if k in self.is_old else "new",) + L.parse(k)[:2]

    def dead_class(self, n: str, k: str) -> tuple:
        """Classes of the rows dropped at n."""
        return ("old" if k in self.is_old else "new",) + L.parse(k)[1:2]

    def dead_rows(self, n: str, rows: list, m: int, rng) -> list:
        """The dropped rows that I recompute at n, from the sorted rows of one class."""
        return [rows[i] for i in sorted(rng.choice(len(rows), min(m, len(rows)), replace=False))]

    def left_rows(self, jobs: dict) -> None:
        """Rows the screen left out for their linear error alone, those nearest to the limit first."""
        ro, rn = self.is_old, self.is_new
        for src in (self.S["left_old"], self.S["left_new"]):
            by = {}
            for k, (why, w, at) in src.items():
                if why == ["linear"] and k not in ro and k not in rn:
                    by.setdefault(L.parse(k)[1:3], []).append((w, k, at))
            for c in sorted(by):
                for w, k, at in sorted(by[c])[:self.args.left]:
                    if at[0] in jobs:
                        jobs[at[0]]["left"].append((k, w, at))

    def check_sweeps(self) -> None:
        T, a = self.T, self.args
        ro, rn = self.is_old, self.is_new = set(self.rows["old"]), set(self.rows["new"])
        jobs = {n: {"kept": [], "dead": [], "left": []} for n in self.combos}
        for ci, n in enumerate(self.cfg["combo_order"]):
            if n not in self.d:
                continue
            rng = np.random.default_rng([SEED, ci])
            cls = {}
            for k in self.d[n]["rows"]:
                if all(self.d[n]["rows"][k]["iso"].get(str(t)) for t in L.TEMPS):
                    cls.setdefault(self.kept_class(k), []).append(k)
            for c in sorted(cls):
                pick = sorted(cls[c])
                m = min(a.rows, len(pick))
                jobs[n]["kept"] += [pick[i] for i in sorted(rng.choice(len(pick), m, replace=False))]
            cls = {}
            for k in self.dead[n]:
                cls.setdefault(self.dead_class(n, k), []).append(k)
            for c in sorted(cls):
                jobs[n]["dead"] += self.dead_rows(n, sorted(cls[c]), a.dead, rng)
        if not self.smoke and a.left:
            self.left_rows(jobs)
        own_time = {}
        for n in self.combos:
            corner, v = n.split("_v")
            lib = self.c["lib_of"](corner)
            pts = {t: L.Point(lib, t, int(v) / 100.0, self.c["inverters"]) for t in L.TEMPS}
            rows = jobs[n]["kept"] + jobs[n]["dead"] + [x[0] for x in jobs[n]["left"]]
            if not rows:
                continue
            need = [L.parse(k)[3:] for k in rows]
            for p in pts.values():
                p.prepare(need)
            g = (self.c["g_lo"], self.c["g_hi"])
            a1 = self.c["a1y"]
            for k in jobs[n]["kept"]:
                p = L.parse(k)
                kind = self.NEW.split(" rows")[0] if k in rn else "supply row"
                st = self.d[n]["rows"][k]
                for tp in L.TEMPS:
                    for tr in L.TEMPS:
                        same = tp == tr
                        rec = st["iso"][str(tp)] if same else st["pairs"][f"{tp}>{tr}"]
                        val = L.row_values(pts[tp], pts[tr], k, a1, *g, rule=a.rule)
                        where = f"{n} {tp}>{tr} {k}"
                        for c in LIN:
                            T.num(f"own law, linear columns, {kind}, {'P = R' if same else 'P and R'}", val[c],
                                  num(rec.get(c)), TOL_OWN, f"{where} {c}")
                        for c in L.COLS_NL:
                            T.num(f"own law, nonlinear columns, {kind} at {p[1]}, {'P = R' if same else 'P and R'}",
                                  val[c], num(rec.get(c)), TOL_OWN, f"{where} {c}")
                        if same:
                            for c, x in L.top_clipping(pts[tp], k, *g).items():
                                it = T.item("own top-level clipping (absolute 1e-7)", 1e-7)
                                it["compared"] += 1
                                e = abs(x - num(rec.get(c)))
                                it["max_dev"] = max(it["max_dev"], e if math.isfinite(e) else 1e300)
                                if not e <= 1e-7:
                                    it["differ"] += 1
                                    T.fail(f"own clipping: {where} {c}: mine {x}, stored {rec.get(c)}")
            for what, lst in (("dropped rows", [(k, None, None) for k in jobs[n]["dead"]]),
                              ("rows left out by the screen", jobs[n]["left"])):
                for k, w, at in lst:
                    val = {f"27>{t}": L.row_values(pts[27], pts[t], k, a1, *g, rule=a.rule) for t in (27, -40, 85)}
                    vd = self.verdict27(val, L.top_clipping(pts[27], k, *g), k[0])
                    none = {t: x for t in (-40, 27, 85) for x in [L.no_operating_point(pts[t], k, a1)] if x}
                    vd["no operating point"] = none
                    ok = not vd["free"] or (what in self.NONE_IS_OUT and bool(none))
                    it = T.item(f"{what}: no error column is left for a group, own values", "rule")
                    it["compared"] += 1
                    rec = {"row": k, "at": n, **vd}
                    if w is not None:
                        rec[self.MEASURE] = w
                        if len(at) == 2:
                            rec["left out for"] = at[1]
                    self.info.setdefault(what, []).append(rec)
                    if not ok and w is not None and self.elsewhere(k, n, rec):
                        ok = True
                    if not ok:
                        it["differ"] += 1
                        T.fail(f"{what}: {k} at {n}: columns {vd['free']} stay within the limits (best "
                               f"{vd['best column over the reads']}, clipping {vd['clipping']})")
            own_time[n] = round(sum(p.seconds for p in pts.values()), 1)
            print(f"  {n}: own sweeps for {len(rows)} rows ({own_time[n]} s in the simulator)", flush=True)
        for what in ("dropped rows", "rows left out by the screen"):
            v = self.info.get(what, [])
            n1 = sum(1 for r in v if not r["by read"] and not r["clipped"] and r["by column"])
            n2 = sum(1 for r in v if not r["by column"] and not r["clipped"] and not r["free"])
            if n1 or n2:
                T.note(f"{what}: {n1} of {len(v)} recomputed rows exceed 0.33 LSB in every column, but not all columns in "
                       f"the same read; {n2} are out only by error in some columns and clipping in the others")
        self.info["own sweeps"] = {"seconds in the simulator": own_time,
                                   "rows": {n: {q: len(v) for q, v in j.items()} for n, j in jobs.items()}}
        self.dropped_in_s5m()

    def check_possible(self) -> None:
        return

    def dropped_in_s5m(self) -> None:
        # dropped supply rows of S5m: a linear column within 0.33 LSB in every read and no clipping would contradict,
        # unless S5m found no operating point at one of the temperatures
        T, lim = self.T, float(self.cfg["prune_lsb"])
        it = T.item("dropped supply rows: S5m holds nothing that contradicts the drop", "rule")
        for n in self.combos:
            for k in self.dead[n]:
                if k not in self.old.index:
                    continue
                i = self.old.index[k]
                it["compared"] += 1
                cols = {c: max(self.old.col(n, k2, t, c)[i] for _, k2, t in READ27) for c in ("e15", "e14")}
                cl = {c: self.old.col(n, "iso", "27", c)[i] for c in ("c15", "c14")}
                none = [t for t in ("-40", "27", "85") if not math.isfinite(self.old.col(n, "iso", t, "e15")[i])]
                if none:
                    self.info.setdefault("dropped: no operating point in S5m", []).append([n, k, none])
                    continue
                if any(cols[c] <= lim and cl["c" + c[1:]] <= CUT[k[0]] for c in cols):
                    it["differ"] += 1
                    T.fail(f"dropped row {k} at {n}: linear columns {cols}, clipping {cl}: one is within the limits")

    # ---------------------------------------------------------------- the check of the run itself
    def check_own_record(self) -> None:
        T = self.T
        p = self.run / "check.json"
        if not p.exists():
            return
        c = jload(p)
        T.same("check.json: pass", True, c.get("pass"), "check.json")
        T.same("check.json: covers every corner and supply", sorted(self.combos), sorted(c.get("combos", {})),
               "check.json")
        for q in ("R1d", "R2d"):
            v = c.get(q, {})
            it = T.item(f"check.json: {q} within 1e-12", 1e-12)
            it["compared"] += 1
            if not (v.get("values", 0) > 0 and v.get("max_rel", math.inf) <= 1e-12):
                it["differ"] += 1
                T.fail(f"check.json: {q} {v}")

    def run_all(self) -> dict:
        if self.load():
            self.check_rows()
            self.check_stored()
            self.check_ratios()
            self.check_sweeps()
            self.check_possible()
            self.check_own_record()
        T = self.T
        if self.complete and not any(re.match("own law, nonlinear", k) for k in T.items):
            self.missing("no nonlinear value was recomputed")
        ok = self.complete and not T.fails
        if self.partial:
            T.note(f"partial run: only {', '.join(self.combos)}; this is not the check of the whole space")
        return {"part": self.PART, "partial": bool(self.partial),
                "run": str(self.run.relative_to(self.root)) if self.run.is_relative_to(self.root)
                else self.run.name, "smoke": self.smoke, "complete": self.complete, "pass": ok,
                "compared": sum(v["compared"] for v in T.items.values()),
                "differ": sum(v["differ"] for v in T.items.values()), "items": T.items, "failures": T.fails[:200],
                "n_failures": len(T.fails), "notes": T.notes, "info": self.info}
