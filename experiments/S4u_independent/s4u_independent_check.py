"""Independent check of S4u Part B (check R3u of experiments/S4u_protocol.md).

Written from the S4u protocol and plan, the S4q file formats and the S4t independent check only. It does not import
or read the S4u code. It reads the raw S4q space files, the stored worst-case energies (S4q, the runs S4q reuses and
the S4u run) and the stored clipping Monte Carlo records, recomputes the activation-energy tolerance sigma_max of
every candidate row itself and checks every decided M_star and U_star of an S4u run against them.

Tolerance of a row (protocol, Part B):
    sigma_max = min over the scenario's error pairs of sqrt(limit^2 - e^2) / t,
    t = PCM term per meV (S4t): 15 (1e-3 / k) |1/(T_R + 273.15) - 1/(T_P + 273.15)| rms_levels(G/dG),
        15 levels for W14 columns, 16 levels for W15 columns;
    pairs with t = 0 require e <= limit (otherwise the row has no tolerance and is excluded);
    sigma_max = 0 if e >= limit at a pair with t > 0.
    Limit: M family g(node) r, U family 1.10 g(node) r.

R3u, per decided group and designer (M_star, U_star):
  (1) sigma_max recomputed from the raw space files equals the stored value within 1e-9 relative;
  (2) the star is of the right family, its area is at most A_U0, it is feasible at every point of the scenario, its
      model clipping maximum over the scenario's programming points is at most the family's cutoff, and its stored
      worst-case energy E' over the scenario's energy points is at most E_U0;
  (3) no better row: every row of the same family that meets the area, feasibility and model-cutoff conditions and
      has a strictly larger sigma_max (or, for a star of None, every such row) must be explained by
        - energy not stored at every energy point (counted and reported), or
        - stored E' above E_U0, or
        - the clipping rule: its model clipping maximum is above the band and the stored Monte Carlo records give a
          failing decision (records missing: counted and reported).
      A row whose model clipping maximum is at or below the band with stored E' within E_U0 fails the check (the rule
      would have taken it without Monte Carlo), and so does a row whose stored Monte Carlo records give a pass.
Also checked: A_U0, E_U0 and U0's own sigma_max against the raw files, and U0 / M0 against the S4q selections.

Usage: python experiments/S4u_independent/s4u_independent_check.py [results/S4u_<stamp>]
(without an argument: the newest non-smoke S4u run)
"""
import csv
import gzip
import json
import math
import sys
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TEMPS = (-40, 27, 85)
TOL = 1e-9
Z95 = 1.959963984540054           # two-sided 95 % normal quantile (Wilson interval of the clipping sign-off)
BRANCHES = ("lower", "upper")
TOP = {"W14": 14, "W15": 15}
U_FACTOR = 1.10


# --------------------------------------------------------------------------------------------- configuration
def load_plan():
    ucfg = json.loads((ROOT / "experiments" / "S4u_config.json").read_text())
    tcfg = json.loads((ROOT / ucfg["reuse"]["s4t_config"]).read_text())
    qcfg = json.loads((ROOT / ucfg["reuse"]["s4q_config"]).read_text())
    guards = json.loads((ROOT / "experiments" / "S4_config.json").read_text())["cell_model"]["guards"]
    guards = {k: float(v) for k, v in guards.items() if isinstance(v, (int, float))}
    return ucfg, tcfg, qcfg, guards


def norm_key(ks):
    """Row key as a tuple with the numeric fields rounded to 1e-6 (the stored files write them differently)."""
    fam, node, d, k, inv, w, l = ks.split("|") if isinstance(ks, str) else ks
    return (fam, node, round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6))


# --------------------------------------------------------------------------------------------- the PCM term
def pcm_term_per_mev(t_p: int, t_r: int, n_levels: int, pc: dict) -> float:
    """T_enc at 1 meV in LSB: 15 sigma_zeta rms over the levels of G/dG, theta = j/15, G = G_lo + dG theta."""
    if t_p == t_r:
        return 0.0
    off, k = pc["kelvin_offset"], pc["k_eV_per_K"]
    sz = (1e-3 / k) * abs(1.0 / (t_r + off) - 1.0 / (t_p + off))
    g_lo, g_hi = pc["window_uS"]
    dg = g_hi - g_lo
    g = (g_lo + dg * np.arange(n_levels) / 15.0) / dg
    return 15.0 * sz * math.sqrt(float(np.mean(g * g)))


def group_info(name: str):
    """(error column, clipping column, encoding, number of levels, target LSB) of an S4q group name."""
    enc, read, r = name.split("|")
    if enc == "W14":
        return ("e14" if read == "linear" else "e14_nl"), "c14", "W14", 15, float(r)
    return ("e15" if read == "linear" else f"e15|{read}"), "c15", "W15", 16, float(r)


# --------------------------------------------------------------------------------------------- raw S4q spaces
class RawSpaces:
    """Raw S4q space files: iso[tag][col] and pair[(tagP, tagR)][col] as arrays (NaN where there is no record)."""

    def __init__(self, run: Path):
        self.plan = json.loads((run / "plan.json").read_text())
        self.keys = None
        self.iso, self.pair, self.temp_of, self.tag = {}, {}, {}, {}
        self.combos = self.plan["combos"]
        for combo in self.combos:
            with gzip.open(run / "space" / f"{combo}.json.gz", "rt", encoding="utf-8") as f:
                d = json.load(f)
            if self.keys is None:
                self.keys = list(d["keys"])
            if d["keys"] != self.keys:
                raise SystemExit(f"row keys differ in {combo}")
            tags = {int(t): v for t, v in d["summary"]["tags"].items()}
            for t, v in tags.items():
                self.temp_of[v] = (combo, t)
                self.tag[(combo, t)] = v
            for t, recs in d["iso"].items():
                self.iso[tags[int(t)]] = self._arrays(recs)
            for pk, recs in d["pairs"].items():
                tp, tr = (int(x) for x in pk.split(">"))
                self.pair[(tags[tp], tags[tr])] = self._arrays(recs)
        self.n = len(self.keys)
        self.index = {k: i for i, k in enumerate(self.keys)}
        self.nindex = {norm_key(k): i for i, k in enumerate(self.keys)}
        self.ktup = [norm_key(k) for k in self.keys]
        self.fam = np.array([k.split("|")[0] for k in self.keys])
        self.node = [k.split("|")[1] for k in self.keys]
        # area: the same at every point; take every finite value and record the largest spread
        areas = np.vstack([v["area_um2"] for v in self.iso.values()])
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)      # rows without any record (pruned everywhere)
            self.area = np.nanmax(areas, axis=0)
            lo = np.nanmin(areas, axis=0)
        fin = np.isfinite(self.area)
        self.area_spread = float(np.max(np.abs(self.area[fin] - lo[fin]) / self.area[fin])) if fin.any() else 0.0

    def _arrays(self, recs):
        out = {}
        if recs is None:
            return out
        cols = set()
        for r in recs:
            if r:
                cols.update(r.keys())
                break
        for c in cols:
            out[c] = np.array([np.nan if (r is None or r.get(c) is None) else float(r[c]) for r in recs])
        return out

    def col(self, rec: dict, c: str) -> np.ndarray:
        return rec[c] if c in rec else np.full(self.n, np.nan)

    def err(self, tp: str, tr: str, c: str) -> np.ndarray:
        return self.col(self.iso[tp] if tp == tr else self.pair[(tp, tr)], c)

    def find(self, ks: str) -> int:
        return self.index[ks] if ks in self.index else self.nindex[norm_key(ks)]

    def scenario(self, scn: str):
        """(error pairs, programming points, feasibility / energy points) of scenario C or G."""
        errs, progs, feas = [], [], []
        for c in self.combos:
            tg = {t: self.tag[(c, t)] for t in TEMPS}
            feas += [tg[t] for t in TEMPS]
            if scn == "C":
                errs += [(tg[27], tg[t]) for t in TEMPS]
                progs.append(tg[27])
            elif scn == "G":
                errs += [(tg[a], tg[b]) for a in TEMPS for b in TEMPS]
                progs += [tg[t] for t in TEMPS]
            else:
                raise ValueError(scn)
        return errs, progs, feas


# --------------------------------------------------------------------------------------------- stored energies
class Energies:
    """Worst-case energies E' per (row, point) from every stored source; the first source of a value is kept for the
    reused runs, later S4q and S4u records replace them (they are the newer computations); conflicts are counted."""

    def __init__(self, qcfg: dict, s4q_run: Path, tags25, s4u_run: Path):
        r = qcfg["reuse"]
        self.e2, self.src = {}, {}
        self.conflicts = []
        self.counts = {}

        def put(key, tg, v, src, override=False):
            k_ = (norm_key(key), tg)
            v = float(v)
            if k_ in self.e2 and abs(self.e2[k_] - v) > 1e-9 * max(1.0, abs(v)):
                self.conflicts.append(f"{'|'.join(map(str, k_[0]))} {tg}: {self.src[k_]} {self.e2[k_]} vs {src} {v}")
            if override or k_ not in self.e2:
                self.e2[k_], self.src[k_] = v, src
            self.counts[src] = self.counts.get(src, 0) + 1

        for name in ("s4me_run", "s4o_run"):          # lists over the 25 S4j points
            p = ROOT / r[name] / "energy.json"
            if p.exists():
                for ks, v in json.loads(p.read_text()).items():
                    if len(v) != len(tags25):
                        raise SystemExit(f"{p}: {ks} has {len(v)} values, expected {len(tags25)}")
                    for tg, e in zip(tags25, v):
                        put(ks, tg, e, name)
        mc_run = ROOT / r["s4mc_run"]
        for tg in tags25:
            p = mc_run / f"eval_{tg}.csv"
            if not p.exists():
                continue
            with open(p, encoding="utf-8") as f:
                for x in csv.DictReader(f):
                    if x.get("feasible") == "True" and x.get("e2_fJ") not in (None, "", "nan"):
                        key = (x["family"], x["node"], x["d_v"], x["k"], x["inv"], x["w"], x["l"])
                        put(key, tg, x["e2_fJ"], "s4mc_run")
        for name in ("s4md_run", "s4o_run"):
            p = ROOT / r[name] / "eval_new.json"
            if p.exists():
                for ks, recs in json.loads(p.read_text()).items():
                    items = recs.items() if isinstance(recs, dict) else zip(tags25, recs)
                    for tg, x in items:
                        if x.get("feasible") and x.get("e2_fJ") is not None:
                            key = (x["family"], x["node"], x["d_v"], x["k"], x["inv"], x["w"], x["l"])
                            put(key, tg, x["e2_fJ"], name)
        for path, src in ((s4q_run / "energy.json", "S4q"), (s4u_run / "energy.json", "S4u")):
            if path.exists():
                for ks, d in json.loads(path.read_text()).items():
                    for tg, v in d.items():
                        put(ks, tg, v, src, override=True)

    def worst(self, key: tuple, tags):
        vals = []
        for tg in tags:
            v = self.e2.get((key, tg))
            if v is None:
                return None
            vals.append(v)
        return max(vals)


# --------------------------------------------------------------------------------------------- stored Monte Carlo
def wilson(kc: int, n: int):
    if n == 0:
        return math.nan, math.nan
    p = kc / n
    den = 1 + Z95 ** 2 / n
    c = p + Z95 ** 2 / (2 * n)
    half = Z95 * math.sqrt(p * (1 - p) / n + Z95 ** 2 / (4 * n * n))
    return (c - half) / den, (c + half) / den


class MonteCarlo:
    """Stored clipping records of S4mc, S4md, S4me, S4o, S4q and the S4u run, indexed by hardware, point, branch,
    chunk and part (the first record of a slot is used, as in the S4q store)."""

    def __init__(self, qcfg: dict, s4q_run: Path, s4u_run: Path):
        r = qcfg["reuse"]
        rows = []
        for part in ("selected", "rejected"):
            p = ROOT / r["s4mc_run"] / f"mc_{part}.json"
            if p.exists():
                for x in json.loads(p.read_text())["rows"]:
                    rows.append(dict(x, hw=self.hw(x["hw"][1:]), chunk=0, part=0))
        for p in (ROOT / r["s4md_run"] / "mc.json", ROOT / r["s4me_run"] / "mc.json", ROOT / r["s4o_run"] / "mc.json",
                  s4q_run / "mc.json", s4u_run / "mc.json"):
            if p.exists():
                for x in json.loads(p.read_text())["rows"]:
                    rows.append(dict(x, hw=self.hw(x["hw"])))
        self.slots = {}
        self.n_records = len(rows)
        for x in rows:
            s = self.slots.setdefault((x["hw"], x["pvt"], x["branch"], int(x["chunk"])), {})
            s.setdefault(int(x.get("part", 0)), x)
        mc = qcfg["monte_carlo"]
        self.n0, self.n1, self.part_size = mc["n_first"], mc["n_extension"], mc["part_size"]
        self.limit = qcfg["clipping_signoff"]["limit"]

    @staticmethod
    def hw(v):
        d, k, inv, w, l = v
        return (round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6))

    def chunk(self, hw, tg, b, chunk, n, top):
        parts = self.slots.get((hw, tg, b, chunk), {})
        if 0 in parts and len(parts) == 1 and int(parts[0]["n"]) == n:
            return int(parts[0]["n_clipped"][top]), int(parts[0]["n_valid"][top])
        sizes = [min(self.part_size, n - i * self.part_size) for i in range(math.ceil(n / self.part_size))]
        if any(p not in parts for p in range(len(sizes))):
            return None
        return (sum(int(parts[p]["n_clipped"][top]) for p in range(len(sizes))),
                sum(int(parts[p]["n_valid"][top]) for p in range(len(sizes))))

    def point(self, hw, tg, top):
        """('pass' | 'fail' | 'missing', share) of the clipping sign-off at one point from the stored records:
        first chunk on both branches; fail if a Wilson lower bound is above the limit, pass if every upper bound is
        below it, otherwise the undecided branches are extended and the pooled shares compared with the limit."""
        c0 = {}
        for b in BRANCHES:
            c = self.chunk(hw, tg, b, 0, self.n0, top)
            if c is None:
                return "missing", None
            c0[b] = c
        w0 = {b: wilson(*c0[b]) for b in BRANCHES}
        share0 = max(c0[b][0] / max(c0[b][1], 1) for b in BRANCHES)
        if any(w[0] > self.limit for w in w0.values()):
            return "fail", share0
        if all(w[1] < self.limit for w in w0.values()):
            return "pass", share0
        shares = []
        for b in BRANCHES:
            nc, nv = c0[b]
            if w0[b][0] <= self.limit <= w0[b][1]:
                c1 = self.chunk(hw, tg, b, 1, self.n1, top)
                if c1 is None:
                    return "missing", None
                nc, nv = nc + c1[0], nv + c1[1]
            shares.append(nc / max(nv, 1))
        return ("pass" if max(shares) <= self.limit else "fail"), max(shares)

    def rule(self, hw, clip_by_point, band, top):
        """The S4q clipping rule over the points whose model clipping is above the band, in decreasing model value
        (ties by point name), stopping at the first point that does not pass."""
        used = {}
        pts = sorted(((c, tg) for tg, c in clip_by_point.items() if c > band), key=lambda t: (-t[0], t[1]))
        for c, tg in pts:
            st, share = self.point(hw, tg, top)
            used[tg] = {"model": c, "share": share, "result": st}
            if st != "pass":
                return st, used
        return "pass", used


# --------------------------------------------------------------------------------------------- tolerance
def sigma_max_all(sp: RawSpaces, errs, col: str, nlev: int, lim: np.ndarray, pc: dict):
    """sigma_max of every row (NaN: excluded, i.e. an error above the limit at a pair without PCM term, or no error
    record at a pair of the scenario)."""
    sig = np.full(sp.n, np.inf)
    excl = np.zeros(sp.n, bool)
    for tp, tr in errs:
        e = sp.err(tp, tr, col)
        t = pcm_term_per_mev(sp.temp_of[tp][1], sp.temp_of[tr][1], nlev, pc)
        excl |= ~np.isfinite(e)
        if t == 0.0:
            with np.errstate(invalid="ignore"):
                excl |= ~(e <= lim)
            continue
        with np.errstate(invalid="ignore"):
            v = np.where(e >= lim, 0.0, np.sqrt(np.maximum(lim * lim - e * e, 0.0)) / t)
        sig = np.minimum(sig, np.where(np.isfinite(e), v, np.inf))
    sig[excl] = np.nan
    return sig


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# --------------------------------------------------------------------------------------------- R3u
def check_r3u(run: Path, sp: RawSpaces, en: Energies, mc: MonteCarlo, qsel: dict, qcfg: dict, guards: dict,
              pc: dict):
    pb = json.loads((run / "part_b.json").read_text())
    cut = {k: float(v) for k, v in qcfg["clipping_signoff"]["cutoff"].items()}
    band = {k: float(v) for k, v in qcfg["clipping_signoff"]["band"].items()}
    guard_row = np.array([guards[n] for n in sp.node])
    scen = {s: sp.scenario(s) for s in ("C", "G")}
    feas = {}
    for s, (_, _, fp) in scen.items():
        ok = np.ones(sp.n, bool)
        for tg in fp:
            ok &= np.isfinite(sp.col(sp.iso[tg], "e15"))
        feas[s] = ok
    q_final = {(x["scenario"], x["group"]): x for x in qsel["selections"]
               if x["scenario"] in ("C", "G") and not x.get("model_only")}

    fails, notes, groups = [], [], []
    counts = {"groups": 0, "stars_decided": 0, "stars_none": 0, "stars_pending": 0,
              "better_rows_examined": 0, "better_rows_energy_not_stored": 0, "better_rows_energy_above_E_U0": 0,
              "better_rows_mc_fail": 0, "better_rows_mc_missing": 0, "better_rows_flagged": 0,
              "tie_rows_ahead": 0}
    max_dev = {"sigma_max": 0.0, "U0_sigma_max": 0.0, "A_U0": 0.0, "E_U0": 0.0, "area": 0.0, "E2": 0.0,
               "clip_model_max": 0.0}

    for gk, x in pb["results"].items():
        counts["groups"] += 1
        scn, gname = x["scenario"], x["group"]
        col, ccol, enc, nlev, r = group_info(gname)
        errs, progs, fpts = scen[scn]
        tagg = {"scenario": scn, "group": gname}
        cm = np.vstack([sp.col(sp.iso[tg], ccol) for tg in progs])
        cmax = np.where(np.all(np.isfinite(cm), axis=0), np.max(np.where(np.isfinite(cm), cm, -np.inf), axis=0),
                        np.inf)
        ginfo = {"key": gk, "designers": {}}

        # the baseline U0: S4q final U, its area, worst-case energy and own tolerance
        qf = q_final.get((scn, gname))
        if qf is None or not qf.get("U"):
            fails.append({**tagg, "why": "no S4q final U for this group"})
            continue
        if qf["U"]["ks"] != x["U0"]:
            fails.append({**tagg, "why": "U0 is not the S4q final U", "stored": x["U0"], "s4q": qf["U"]["ks"]})
        if (qf.get("M") or {}).get("ks") != x.get("M0"):
            fails.append({**tagg, "why": "M0 is not the S4q final M", "stored": x.get("M0"),
                          "s4q": (qf.get("M") or {}).get("ks")})
        iu = sp.find(x["U0"])
        a_u0 = float(sp.area[iu])
        e_u0 = en.worst(sp.ktup[iu], fpts)
        max_dev["A_U0"] = max(max_dev["A_U0"], rel(a_u0, x["A_U0"]))
        if rel(a_u0, x["A_U0"]) > TOL:
            fails.append({**tagg, "why": "A_U0 differs", "recomputed": a_u0, "stored": x["A_U0"]})
        if e_u0 is None:
            fails.append({**tagg, "why": "E_U0 not stored at every energy point"})
            e_u0 = float(x["E_U0"])
        else:
            max_dev["E_U0"] = max(max_dev["E_U0"], rel(e_u0, x["E_U0"]))
            if rel(e_u0, x["E_U0"]) > TOL:
                fails.append({**tagg, "why": "E_U0 differs", "recomputed": e_u0, "stored": x["E_U0"]})
        lim_u = U_FACTOR * r * guard_row
        sig_u = sigma_max_all(sp, errs, col, nlev, lim_u, pc)
        if x.get("U0_sigma_max_meV") is not None:
            s0 = float(sig_u[iu])
            d = rel(s0, x["U0_sigma_max_meV"]) if x["U0_sigma_max_meV"] else abs(s0)
            max_dev["U0_sigma_max"] = max(max_dev["U0_sigma_max"], d)
            if not d <= TOL:
                fails.append({**tagg, "why": "U0 sigma_max differs", "recomputed": s0,
                              "stored": x["U0_sigma_max_meV"]})

        for des, fam, factor in (("M_star", "M", 1.0), ("U_star", "U", U_FACTOR)):
            star = x.get(des)
            dtag = {**tagg, "designer": des}
            if star == "pending":
                counts["stars_pending"] += 1
                ginfo["designers"][des] = "pending"
                continue
            lim = factor * r * guard_row
            sig = sig_u if fam == "U" else sigma_max_all(sp, errs, col, nlev, lim, pc)
            pool = (sp.fam == fam) & feas[scn] & (sp.area <= a_u0 + 1e-12) & (cmax <= cut[fam]) & np.isfinite(sig)
            info = {"pool_rows": int(pool.sum())}

            if star is None:
                counts["stars_none"] += 1
                s_star, i_star = -math.inf, None
            else:
                counts["stars_decided"] += 1
                i_star = sp.find(star["ks"])
                s_star = float(sig[i_star])
                info.update({"ks": star["ks"], "sigma_max_recomputed": s_star,
                             "sigma_max_stored": star.get("sigma_max_meV")})
                # (1) tolerance
                st = star.get("sigma_max_meV")
                if st is None or not math.isfinite(s_star):
                    fails.append({**dtag, "why": "sigma_max missing or row excluded", "recomputed": s_star,
                                  "stored": st})
                else:
                    d = rel(s_star, st) if st else abs(s_star)
                    max_dev["sigma_max"] = max(max_dev["sigma_max"], d)
                    if not d <= TOL:
                        fails.append({**dtag, "why": "sigma_max differs", "recomputed": s_star, "stored": st})
                # (2) conditions
                if sp.fam[i_star] != fam:
                    fails.append({**dtag, "why": f"family {sp.fam[i_star]} is not {fam}"})
                if not feas[scn][i_star]:
                    fails.append({**dtag, "why": "not feasible at every point of the scenario"})
                if not sp.area[i_star] <= a_u0 + 1e-12:
                    fails.append({**dtag, "why": "area above A_U0", "area": float(sp.area[i_star]), "A_U0": a_u0})
                da = rel(float(sp.area[i_star]), star["area"])
                max_dev["area"] = max(max_dev["area"], da)
                if da > TOL:
                    fails.append({**dtag, "why": "area differs", "recomputed": float(sp.area[i_star]),
                                  "stored": star["area"]})
                if not cmax[i_star] <= cut[fam]:
                    fails.append({**dtag, "why": "model clipping above the cutoff", "clip_max": float(cmax[i_star]),
                                  "cutoff": cut[fam]})
                if star.get("clip_model_max") is not None:
                    dc = rel(float(cmax[i_star]), star["clip_model_max"])
                    max_dev["clip_model_max"] = max(max_dev["clip_model_max"], dc)
                    if dc > TOL:
                        fails.append({**dtag, "why": "clip_model_max differs", "recomputed": float(cmax[i_star]),
                                      "stored": star["clip_model_max"]})
                e2s = en.worst(sp.ktup[i_star], fpts)
                if e2s is None:
                    fails.append({**dtag, "why": "energy not stored at every energy point"})
                else:
                    if not e2s <= e_u0 * (1 + 1e-12):
                        fails.append({**dtag, "why": "E' above E_U0", "E2": e2s, "E_U0": e_u0})
                    if star.get("E2_fJ") is not None:
                        de = rel(e2s, star["E2_fJ"])
                        max_dev["E2"] = max(max_dev["E2"], de)
                        if de > TOL:
                            fails.append({**dtag, "why": "E2_fJ differs", "recomputed": e2s, "stored": star["E2_fJ"]})
                # clipping rule of the star itself from the stored records (where its model is above the band)
                hw = mc.hw(sp.ktup[i_star][2:])
                cbp = {tg: float(cm[j, i_star]) for j, tg in enumerate(progs)}
                res, used = mc.rule(hw, cbp, band[fam], TOP[enc])
                info["clip_rule_recomputed"] = res
                if res == "fail":
                    fails.append({**dtag, "why": "stored Monte Carlo records fail the clipping rule", "mc": used})
                elif res == "missing":
                    notes.append(f"{scn} {gname} {des}: Monte Carlo records of the star not all stored ({used})")
                stored_pts = set((star.get("mc") or {}).keys())
                if stored_pts != set(used.keys()):
                    fails.append({**dtag, "why": "Monte Carlo points differ", "recomputed": sorted(used),
                                  "stored": sorted(stored_pts)})
                for tg, u in used.items():
                    sm = (star.get("mc") or {}).get(tg)
                    if sm and (sm.get("result") != u["result"] or
                               (u["share"] is not None and abs(sm.get("share", -1) - u["share"]) > 1e-12)):
                        fails.append({**dtag, "why": "Monte Carlo decision differs", "point": tg,
                                      "recomputed": u, "stored": sm})

            # (3) no better row
            ahead = []
            for i in np.nonzero(pool)[0]:
                if i == i_star:
                    continue
                s = float(sig[i])
                if star is not None and abs(s - s_star) <= TOL * max(abs(s_star), 1e-300):
                    if (sp.area[i], sp.keys[i]) < (sp.area[i_star], sp.keys[i_star]):
                        counts["tie_rows_ahead"] += 1
                        notes.append(f"{scn} {gname} {des}: tie in sigma_max with {sp.keys[i]} ordered before the "
                                     "star (treated as a tie, not checked)")
                    continue
                if s > s_star:
                    ahead.append(i)
            expl = {"energy_not_stored": 0, "energy_above_E_U0": 0, "mc_fail": 0, "mc_missing": 0, "flagged": 0}
            for i in ahead:
                counts["better_rows_examined"] += 1
                e2 = en.worst(sp.ktup[i], fpts)
                if e2 is None:
                    expl["energy_not_stored"] += 1
                    continue
                if e2 > e_u0 * (1 + 1e-12):
                    expl["energy_above_E_U0"] += 1
                    continue
                rtag = {**dtag, "row": sp.keys[i], "sigma_max": float(sig[i]), "star_sigma_max": s_star,
                        "E2": e2, "E_U0": e_u0, "clip_model_max": float(cmax[i])}
                if cmax[i] <= band[fam]:
                    expl["flagged"] += 1
                    fails.append({**rtag, "why": "better row with model clipping at or below the band and E' within "
                                                 "E_U0 (passes without Monte Carlo)"})
                    continue
                cbp = {tg: float(cm[j, i]) for j, tg in enumerate(progs)}
                res, used = mc.rule(mc.hw(sp.ktup[i][2:]), cbp, band[fam], TOP[enc])
                if res == "fail":
                    expl["mc_fail"] += 1
                elif res == "missing":
                    expl["mc_missing"] += 1
                else:
                    expl["flagged"] += 1
                    fails.append({**rtag, "why": "better row with a stored passing Monte Carlo decision", "mc": used})
            counts["better_rows_energy_not_stored"] += expl["energy_not_stored"]
            counts["better_rows_energy_above_E_U0"] += expl["energy_above_E_U0"]
            counts["better_rows_mc_fail"] += expl["mc_fail"]
            counts["better_rows_mc_missing"] += expl["mc_missing"]
            counts["better_rows_flagged"] += expl["flagged"]
            info.update({"better_rows": len(ahead), **expl})
            ginfo["designers"][des] = info
        groups.append(ginfo)

    ok = not fails and counts["stars_decided"] > 0
    return {"pass": ok, "part_b_status": pb.get("status"), "counts": counts, "max_rel_dev": max_dev,
            "failures": fails[:200], "n_failures": len(fails), "notes": notes[:200], "groups": groups}


# --------------------------------------------------------------------------------------------- main
def newest_run() -> Path:
    runs = sorted(p for p in (ROOT / "results").glob("S4u_2026*_*") if p.is_dir() and "_smoke" not in p.name)
    if not runs:
        raise SystemExit("no S4u run found")
    return runs[-1]


def main() -> int:
    run = Path(sys.argv[1]) if len(sys.argv) > 1 else newest_run()
    if not run.is_absolute():
        run = ROOT / run
    ucfg, tcfg, qcfg, guards = load_plan()
    pc = dict(tcfg["pcm_temperature"])
    s4q = ROOT / ucfg["reuse"]["s4q_run"]
    sp = RawSpaces(s4q)
    en = Energies(qcfg, s4q, sp.plan["s4j_tags"], run)
    mc = MonteCarlo(qcfg, s4q, run)
    qsel = json.loads((s4q / "selections.json").read_text())

    r3 = check_r3u(run, sp, en, mc, qsel, qcfg, guards, pc)
    r3.update({"energy_records_by_source": en.counts, "energy_conflicts": en.conflicts[:50],
               "n_energy_conflicts": len(en.conflicts), "mc_records": mc.n_records,
               "area_spread_over_points": sp.area_spread,
               "pcm_term_per_meV": {f"{a}>{b}": {"15lv": pcm_term_per_mev(a, b, 15, pc),
                                                  "16lv": pcm_term_per_mev(a, b, 16, pc)}
                                    for a in TEMPS for b in TEMPS}})

    c = r3["counts"]
    print(f"S4u independent check (R3u) of {run.name}; Part B status {r3['part_b_status']}")
    print(f"  groups {c['groups']}: stars decided {c['stars_decided']}, none {c['stars_none']}, "
          f"pending {c['stars_pending']}")
    print("  max rel. dev.: " + ", ".join(f"{k} {v:.2e}" for k, v in r3["max_rel_dev"].items()))
    print(f"  better rows examined {c['better_rows_examined']}: energy not stored {c['better_rows_energy_not_stored']}, "
          f"energy above E_U0 {c['better_rows_energy_above_E_U0']}, Monte Carlo fail {c['better_rows_mc_fail']}, "
          f"Monte Carlo not stored {c['better_rows_mc_missing']}, flagged {c['better_rows_flagged']}; "
          f"ties ahead {c['tie_rows_ahead']}")
    print(f"  energy conflicts between sources: {len(en.conflicts)}; area spread over points {sp.area_spread:.1e}")
    for g in r3["groups"]:
        for des, info in g["designers"].items():
            if isinstance(info, dict) and "ks" in info:
                print(f"  {g['key']} {des}: {info['ks']} sigma_max {info['sigma_max_recomputed']:.6g} meV "
                      f"(stored {info['sigma_max_stored']}), better rows {info['better_rows']}")
            else:
                print(f"  {g['key']} {des}: {info if isinstance(info, str) else 'none'}")
    for n in r3["notes"][:20]:
        print(f"  note: {n}")
    for f in r3["failures"][:20]:
        print(f"  FAIL: {f}")
    print(f"R3u: {'PASS' if r3['pass'] else 'FAIL'} ({r3['n_failures']} failures)")

    out = {"run": run.name, "R3u": r3["pass"], "R3u_details": r3,
           "script": "experiments/S4u_independent/s4u_independent_check.py"}
    (run / "independent_check.json").write_text(json.dumps(out, indent=1, default=float))
    return 0 if r3["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
