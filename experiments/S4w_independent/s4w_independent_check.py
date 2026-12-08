"""Independent check of S4w (check R3w of experiments/S4w_protocol.md).

Written from the S4w protocol and plan (experiments/S4w_protocol.md, experiments/S4w_config.json), starting from the
S4v independent check (experiments/S4v_independent/s4v_independent_check.py), the S4q code (pair_values, Spaces,
Selector, Store, scenario_entries, group_defs, tag_of, parse_ks) and the S4t PCM term (experiments/S4t_config.json
"pcm_temperature", PCMSpaces in experiments/S4t_pcm_temperature.py). It does not import or read the S4w or the S4v
selection code.

For every sigma_Ea with status "decided" in <run>/selections.json, every selection with status "decided" and every
designer U (factor 1.10), M and Mplus (1.0) that is not null:
  (1) range with the PCM term. Drift factors a(1y), a(1d), a(30d) from the S4q model at 27 C of each of the 15
      corner-supply combos; own grid = 101 uniform points on [a(1y), 1] (both ends exact) plus a(1d) and a(30d).
      Per error pair of the scenario (C: 27 C -> T; G: all nine ordered pairs) and the group's column,
      e_range = max over the grid of S4q pair_values(mp, mr, key, a, grid)[0][col]. The PCM term is recomputed here
      from the S4t formula,
          T = LSB * sigma[meV] 1e-3 / k * |1/(T_R + 273.15) - 1/(T_P + 273.15)| * rms_levels(n),
          rms_levels(n) = rms over the first n of 16 equally spaced levels of G/(G_hi - G_lo) on the window,
          n = 15 for e14* columns, 16 otherwise; T = 0 where the temperatures are equal,
      and compared with PCMSpaces.term for every pair used. Required: max over pairs of sqrt(e_range^2 + T^2) / limit
      <= 1 + 1e-9, limit = factor * target_lsb * node_guard. Compared with the stored range_over_limit: within 1e-6
      relative where the own grid contains the stored range_a, otherwise recomputed >= stored - 1e-9. The stored
      pcm_term_lsb must equal T at the stored range_pair or at the a(1y) binding pair. The value at a(1y) is also
      compared with the stored S4q space value (independent of sigma).
  (2) stored-record conditions as in the S4v check, with the error at a(1y) taken from PCMSpaces(base, sigma).err
      (e' = sqrt(e^2 + T^2)) and also recomputed with the own T: family, area, worst-case energy E' (stored records
      only: S4q Store with the runs S4q reuses, then S4t, S4u, S4v (energy.json only) and the run's energy.json;
      first record wins), energy cap (M, Mplus: E' <= E'(U)), feasibility, error at a(1y) within the limit at every
      pair, model clipping within the family cutoff, and the clipping rule "pass" reproduced from stored Monte Carlo
      records (S4q and what it reuses, then S4t, S4u, the run; first record wins), including the stored per-point
      Monte Carlo details.
  (3) minimality as in the S4v check: no pool row (S4q pool on the PCM-augmented error) of a smaller area level, and
      no row of the same level with a smaller E', meets all conditions (stored energy within the cap, clipping rule
      passing from stored records, range condition with the PCM term). Rows whose energy is not stored, and rows
      whose Monte Carlo records are not stored but whose range passes, are undecidable (counted, not failures).
  (4) pending groups and sigmas that are not "decided" are counted and skipped.

The range values of a row do not depend on sigma: each (row, combo, pair, column) is computed once and reused for every
sigma. They are kept in memory and in a cache file outside the run folder (--cache-dir; default: the session
scratchpad if present, else the system temporary directory), keyed by the hash of the S4q code and this grid.

Usage:
    python experiments/S4w_independent/s4w_independent_check.py --run results/S4w_<stamp> [--workers 2]
Writes <run>/independent_check.json; the exit code is 0 even on failure (the JSON carries the verdict).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402
import S4t_pcm_temperature as T4  # noqa: E402  (PCMSpaces only: reference for the PCM term and e')

TEMPS = (-40, 27, 85)
U_FACTOR = 1.10
TOL_REL = 1e-9          # recomputed vs stored values (area, energy, model values)
TOL_LIMIT = 1e-9        # value / limit <= 1 + TOL_LIMIT
TOL_RANGE_STORED = 1e-6
TOL_T = 1e-12           # own PCM term vs PCMSpaces.term (relative)
N_GRID = 101
DESIGNERS = (("U", ("U",), U_FACTOR), ("M", ("M",), 1.0), ("Mplus", ("M", "U"), 1.0))
SCRATCH = Path("/tmp/claude-0/-home-claude/6dfef7ba-89f2-5845-85d8-aa33235ce2d6/scratchpad")


# --------------------------------------------------------------------------------------------- worker (range)
_CFGS = None
_MODELS: dict = {}


def _model(tag: str):
    global _CFGS
    if _CFGS is None:
        _CFGS = S.load_all()
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = _CFGS
    if tag not in _MODELS:
        _MODELS[tag] = S.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, tag)
    return _MODELS[tag]


def own_grid(m27) -> list:
    a1y, a1d, a30 = float(m27.a["1y"]), float(m27.a["1d"]), float(m27.a["30d"])
    g = [float(x) for x in np.linspace(a1y, 1.0, N_GRID)]
    g[0], g[-1] = a1y, 1.0
    return sorted(set(g) | {a1d, a30})


def range_job(job: dict) -> dict:
    """Largest pair_values column over the own grid, per row, pair and column, at one corner-supply combo."""
    t0 = time.time()
    global _CFGS
    if _CFGS is None:
        _CFGS = S.load_all()
    nlg = S.J.nl_grid(_CFGS[1])
    corner, vdd = job["combo"]
    tags = {t: S.tag_of(corner, t, vdd) for t in TEMPS}
    for k in list(_MODELS):                       # keep only this combo's models in memory
        if k not in tags.values():
            del _MODELS[k]
    m27 = _model(tags[27])
    a1y = float(m27.a["1y"])
    grid = own_grid(m27)
    out = {}
    n_pairs = 0
    for row in job["rows"]:
        key = S.parse_ks(row["ks"])
        cols = row["cols"]
        # only the nonlinear grid points the requested columns need
        sub = [g for g in nlg if f"e15|{S.h.nl_label(*g)}" in cols or (g == S.NL14 and "e14_nl" in cols)]
        res = {}
        for tp_t, tr_t in row["pairs"]:
            mp, mr = _model(tags[tp_t]), _model(tags[tr_t])
            best = {c: [-math.inf, None] for c in cols}
            at1y = {}
            for a in grid:
                v = S.pair_values(mp, mr, key, a, sub)[0]
                for c in cols:
                    x = v.get(c)
                    x = math.inf if (x is None or not math.isfinite(float(x))) else float(x)
                    if x > best[c][0]:
                        best[c] = [x, a]
                    if a == a1y:
                        at1y[c] = x
            res[f"{tags[tp_t]}>{tags[tr_t]}"] = {c: [best[c][0], best[c][1], at1y[c]] for c in cols}
            n_pairs += 1
        out[row["ks"]] = res
    return {"combo": [corner, vdd], "a": {"1y": a1y, "1d": float(m27.a["1d"]), "30d": float(m27.a["30d"]),
                                          "n_grid": len(grid)},
            "grid": grid, "values": out, "n_pairs": n_pairs, "elapsed_s": round(time.time() - t0, 1)}


# --------------------------------------------------------------------------------------------- stored records
class Store(S.Store):
    """S4q Store of the S4q run (energies and Monte Carlo records of S4q and the runs S4q reuses), then the later
    runs in order (energies; Monte Carlo records only where use_mc); the first record of a point or slot wins."""

    def __init__(self, cfg_q: dict, q_run: Path, tags25: list, later: list):
        super().__init__(cfg_q, q_run, tags25)
        self.e2_sources = {"S4q+reused": len(self.e2)}
        self.e2_later_conflicts = []
        for name, run, _ in later:
            n = 0
            p = run / "energy.json"
            if p.exists():
                for ks, d in json.loads(p.read_text()).items():
                    for tg, v in d.items():
                        k_ = (S.parse_ks(ks), tg)
                        if k_ in self.e2:
                            if abs(self.e2[k_] - float(v)) > 1e-9 * max(1.0, abs(float(v))):
                                self.e2_later_conflicts.append(f"{ks} {tg} {name}: {self.e2[k_]} vs {v}")
                            continue
                        self.e2[k_] = float(v)
                        n += 1
            self.e2_sources[name] = n
        self.mc_sources = {"S4q+reused": len(self.mc_old) + len(self.mc_new)}
        for name, run, use_mc in later:
            if not use_mc:
                continue
            p = run / "mc.json"
            rows = json.loads(p.read_text())["rows"] if p.exists() else []
            for x in rows:
                d, k, inv, w, l = x["hw"]
                self.mc_new.append(dict(x, hw=list(S.hw_of(("_", "_", d, k, inv, w, l))), source=name))
            self.mc_sources[name] = len(rows)
        self.index()


# --------------------------------------------------------------------------------------------- PCM term (own)
class PcmTerm:
    """The S4t PCM term from the formula of S4t_config.json "pcm_temperature"."""

    def __init__(self, pt: dict, tag_temp: dict):
        lo, hi = (float(x) for x in pt["window_uS"])
        self.k = float(pt["k_eV_per_K"])
        self.off = float(pt["kelvin_offset"])
        self.tag_temp = tag_temp
        self.rms = {}
        for n in (15, 16):
            levels = [lo + (j / 15.0) * (hi - lo) for j in range(n)]
            self.rms[n] = math.sqrt(sum((g / (hi - lo)) ** 2 for g in levels) / n)

    def __call__(self, sigma: float, tp: str, tr: str, col: str) -> float:
        t_p, t_r = self.tag_temp[tp], self.tag_temp[tr]
        if t_p == t_r or sigma == 0:
            return 0.0
        n = 15 if col.startswith("e14") else 16
        return S.LSB * float(sigma) * 1e-3 / self.k * abs(1.0 / (t_r + self.off) - 1.0 / (t_p + self.off)) * self.rms[n]


# --------------------------------------------------------------------------------------------- helpers
def rel(a, b) -> float:
    if a == b:
        return 0.0
    return abs(a - b) / max(abs(b), 1e-300)


def combo_list(plan: dict) -> list:
    out = []
    for x in plan["combos"]:
        c, v = x.split("_v")
        out.append((c, int(v) / 100.0))
    return out


def cache_file(cache_dir: Path) -> Path:
    h = hashlib.sha256()
    h.update((ROOT / "experiments" / "S4q_noniso.py").read_bytes())
    h.update(f"N_GRID={N_GRID};ends exact;+a1d,a30d;27C model".encode())
    return cache_dir / f"s4w_range_cache_{h.hexdigest()[:16]}.json"


def load_cache(p: Path) -> dict:
    if p and p.exists():
        try:
            d = json.loads(p.read_text())
            return {"values": d.get("values", {}), "grids": d.get("grids", {}), "a": d.get("a", {})}
        except Exception:                                    # noqa: BLE001  (a broken cache is recomputed)
            pass
    return {"values": {}, "grids": {}, "a": {}}


def save_cache(p: Path, cache: dict) -> None:
    if not p:
        return
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(cache))
    os.replace(tmp, p)


# --------------------------------------------------------------------------------------------- main check
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--cache-dir", default=None,
                    help="directory of the range cache (never the run folder); 'none' keeps it in memory only")
    args = ap.parse_args()
    t_start = time.time()
    run = Path(args.run)
    if not run.is_absolute():
        run = ROOT / run

    wcfg = json.loads((ROOT / "experiments" / "S4w_config.json").read_text())
    tcfg = json.loads((ROOT / wcfg["reuse"]["s4t_config"]).read_text())
    pt = tcfg["pcm_temperature"]
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    q_run = ROOT / wcfg["reuse"]["s4q_run"]
    t_run = ROOT / wcfg["reuse"]["s4t_run"]
    u_run = ROOT / wcfg["reuse"]["s4u_run"]
    v_run = ROOT / wcfg["reuse"]["s4v_run"]
    plan = json.loads((q_run / "plan.json").read_text())
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    store = Store(cfg_q, q_run, tags25, [("S4t", t_run, True), ("S4u", u_run, True), ("S4v", v_run, False),
                                         ("run", run, True)])
    groups = {g["name"]: g for g in S.group_defs(cfg_q, jcfg)}
    cs = cfg_q["clipping_signoff"]
    tag_temp = {S.tag_of(c, t, v): t for c, v in combo_list(plan) for t in TEMPS}
    pterm = PcmTerm(pt, tag_temp)
    if args.cache_dir and args.cache_dir.lower() == "none":
        cpath = None
    else:
        cdir = Path(args.cache_dir) if args.cache_dir else (SCRATCH if SCRATCH.is_dir() else Path(tempfile.gettempdir()))
        cdir.mkdir(parents=True, exist_ok=True)
        cpath = cache_file(cdir)
        if cpath.resolve().is_relative_to(run.resolve()):
            raise SystemExit("the range cache must not be in the run folder")
    t_load = time.time() - t_start
    print(f"loaded spaces ({base.n} rows), stored records ({t_load:.0f} s)", flush=True)

    sj = json.loads((run / "selections.json").read_text())
    failures, notes = [], []
    checked = {"sigmas": [], "sigmas_skipped": [], "selections": 0, "designers": 0, "designers_null": 0,
               "statuses": {}, "rows_ahead_examined": 0, "rows_ahead_energy_above_cap": 0, "rows_ahead_mc_fail": 0,
               "rows_ahead_range_evaluated": 0, "rows_ahead_range_fail": 0, "rows_ahead_range_fail_mc_missing": 0,
               "rows_ahead_meeting_all": 0, "undecidable_energy": 0, "undecidable_mc": 0, "ties_same_E2": 0,
               "pcm_term_pairs_compared": 0, "pcm_term_max_rel_dev": 0.0, "e_a1y_own_T_max_rel_dev": 0.0}
    undecidable = []
    pending_skipped = 0
    t_checked = {}                       # (sigma, tp, tr, col) -> own T (compared with PCMSpaces.term)
    pcm_spaces = {}

    def own_T(sig, tp, tr, col):
        ck = (sig, tp, tr, col)
        if ck not in t_checked:
            t = pterm(sig, tp, tr, col)
            ref = pcm_spaces[sig].term(tp, tr, col)
            checked["pcm_term_pairs_compared"] += 1
            d = rel(t, ref) if ref != 0 else abs(t)
            checked["pcm_term_max_rel_dev"] = max(checked["pcm_term_max_rel_dev"], d)
            if d > TOL_T:
                failures.append({"sigma_Ea_meV": sig, "why": "own PCM term differs from PCMSpaces.term",
                                 "pair": [tp, tr], "col": col, "own": t, "PCMSpaces": ref})
            t_checked[ck] = t
        return t_checked[ck]

    # ---- pass 1: everything from stored records, per sigma; collect the rows whose range is needed
    need = {}            # ks -> {"scns": set, "cols": set}
    tasks = []

    def want(i, scn, col):
        ks = base.keys[i]
        d = need.setdefault(ks, {"scns": set(), "cols": set()})
        d["scns"].add(scn)
        d["cols"].add(col)

    for s_ in sj["sigmas"]:
        sig = float(s_["sigma_Ea_meV"])
        if s_.get("status") != "decided":
            n_p = sum(1 for x in s_.get("selections", []) if x.get("status") != "decided")
            checked["sigmas_skipped"].append({"sigma_Ea_meV": sig, "status": s_.get("status"),
                                              "selections": len(s_.get("selections", [])), "not_decided": n_p})
            pending_skipped += n_p
            continue
        checked["sigmas"].append(sig)
        sp = T4.PCMSpaces(base, sig, pt)
        pcm_spaces[sig] = sp
        sel = S.Selector(cfg_q, plan, sp, store, tags25, guard, False)
        for x in s_["selections"]:
            st = x.get("status")
            skey = f"{sig:g}:{st}"
            checked["statuses"][skey] = checked["statuses"].get(skey, 0) + 1
            if x.get("model_only"):
                notes.append(f"sigma {sig:g} {x['scenario']} {x['group']}: model-only selection skipped")
                continue
            if st != "decided":
                pending_skipped += 1
                continue
            checked["selections"] += 1
            scn, gname = x["scenario"], x["group"]
            g = groups[gname]
            r, col, enc = g["target_lsb"], g["col"], g["enc"]
            tag = {"sigma_Ea_meV": sig, "scenario": scn, "group": gname}
            feas = sel.feasible(scn)
            em = sel.emax(scn, col)                 # PCM-augmented error at a(1y), max over the pairs
            cv, _ = sel.cvals(scn, enc)
            cmax = np.max(cv, axis=0)
            pairs = sel.ent[scn][0]
            e2_u = None
            for des, fams, factor in DESIGNERS:
                rec = x.get(des)
                dtag = {**tag, "designer": des}
                if not rec:
                    checked["designers_null"] += 1
                    notes.append(f"sigma {sig:g} {scn} {gname} {des}: null (not checked)")
                    if des == "U":
                        failures.append({**dtag, "why": "decided selection without U"})
                    continue
                checked["designers"] += 1
                key = S.parse_ks(rec["ks"])
                if key not in base.index:
                    failures.append({**dtag, "why": "row not in the S4q spaces", "ks": rec["ks"]})
                    continue
                i = base.index[key]
                lim = factor * r * sel.node_guard
                fam_i = str(sel.fam[i])
                if fam_i not in fams:
                    failures.append({**dtag, "why": f"family {fam_i} not in {fams}"})
                if rec.get("family") is not None and rec["family"] != fam_i:
                    failures.append({**dtag, "why": "stored family differs", "stored": rec["family"], "row": fam_i})
                area = float(base.area[i])
                if not math.isfinite(area) or rel(area, float(rec["area"])) > TOL_REL:
                    failures.append({**dtag, "why": "area differs", "recomputed": area, "stored": rec["area"]})
                if rec.get("limit_lsb") is not None and rel(float(lim[i]), float(rec["limit_lsb"])) > TOL_REL:
                    failures.append({**dtag, "why": "limit differs", "recomputed": float(lim[i]),
                                     "stored": rec["limit_lsb"]})
                if not feas[i]:
                    failures.append({**dtag, "why": "not feasible at every point of the scenario"})
                # error at a(1y) with the PCM term: PCMSpaces.err, and again from the base space with the own T
                own_e = -math.inf
                bind_pair = None
                for tp, tr in pairs:
                    e0 = float(base.err(tp, tr, col)[i])
                    e0 = e0 if math.isfinite(e0) else math.inf
                    tt = own_T(sig, tp, tr, col)
                    v_ = math.sqrt(e0 * e0 + tt * tt)
                    if v_ > own_e:
                        own_e, bind_pair = v_, (tp, tr)
                dev = rel(own_e, float(em[i])) if math.isfinite(own_e) else (0.0 if own_e == em[i] else math.inf)
                checked["e_a1y_own_T_max_rel_dev"] = max(checked["e_a1y_own_T_max_rel_dev"], dev)
                if dev > TOL_REL:
                    failures.append({**dtag, "why": "error at a(1y) with own T differs from PCMSpaces.err",
                                     "own": own_e, "PCMSpaces": float(em[i])})
                if not em[i] <= lim[i]:
                    failures.append({**dtag, "why": "error at a(1y) (with PCM term) above the limit",
                                     "e_over_limit": float(em[i] / lim[i])})
                if rec.get("e_over_limit") is not None and rel(float(em[i] / lim[i]), float(rec["e_over_limit"])) > TOL_REL:
                    failures.append({**dtag, "why": "e_over_limit differs", "recomputed": float(em[i] / lim[i]),
                                     "stored": rec["e_over_limit"]})
                if not cmax[i] <= cs["cutoff"][fam_i]:
                    failures.append({**dtag, "why": "model clipping above the family cutoff",
                                     "clip_max": float(cmax[i]), "cutoff": cs["cutoff"][fam_i]})
                if rec.get("clip_model_max") is not None and rel(float(cmax[i]), float(rec["clip_model_max"])) > TOL_REL:
                    failures.append({**dtag, "why": "clip_model_max differs", "recomputed": float(cmax[i]),
                                     "stored": rec["clip_model_max"]})
                e2 = sel.e2_wc(i, scn)
                if e2 is None:
                    failures.append({**dtag, "why": "energy not stored at every point of the scenario",
                                     "missing": sel.e2_missing(i, scn)[:10]})
                    e2 = float(rec["e2_wc"])
                elif rel(e2, float(rec["e2_wc"])) > TOL_REL:
                    failures.append({**dtag, "why": "E' differs", "recomputed": e2, "stored": rec["e2_wc"]})
                if des == "U":
                    e2_u = e2
                    cap = math.inf
                else:
                    cap = e2_u if e2_u is not None else math.inf
                    if not e2 <= cap * (1 + 1e-12):
                        failures.append({**dtag, "why": "E' above E'(U)", "E2": e2, "E2_U": cap})
                cst, _, used = sel.clip(i, scn, enc, fam_i, False)
                if cst != "pass":
                    failures.append({**dtag, "why": f"clipping rule from stored records: {cst}", "mc": used})
                smc = rec.get("mc") or {}
                if set(smc) != set(used):
                    failures.append({**dtag, "why": "Monte Carlo points differ", "recomputed": sorted(used),
                                     "stored": sorted(smc)})
                for tg, u in used.items():
                    s2 = smc.get(tg)
                    if s2 and (s2.get("result") != u["result"] or
                               (u["share"] is not None and abs(float(s2.get("share", -1)) - u["share"]) > 1e-12) or
                               abs(float(s2.get("model", -1)) - u["model"]) > 1e-12):
                        failures.append({**dtag, "why": "Monte Carlo decision differs", "point": tg, "recomputed": u,
                                         "stored": s2})
                # stored PCM term: T at the stored range pair or at the a(1y) binding pair
                spt = rec.get("pcm_term_lsb")
                if spt is not None:
                    cands = []
                    rp = rec.get("range_pair")
                    if rp and len(rp) == 2 and rp[0] in tag_temp and rp[1] in tag_temp:
                        cands.append(own_T(sig, rp[0], rp[1], col))
                    if bind_pair is not None:
                        cands.append(own_T(sig, bind_pair[0], bind_pair[1], col))
                    if not any(abs(c_ - float(spt)) <= 1e-12 * max(1.0, abs(c_)) for c_ in cands):
                        failures.append({**dtag, "why": "stored pcm_term_lsb is not T at the range pair or the "
                                                        "a(1y) binding pair", "stored": spt, "candidates": cands})
                want(i, scn, col)

                # minimality: rows ahead in the S4q order that meet all stored-record conditions
                ccut = np.array([cs["cutoff"][f] for f in sel.fam])
                pool = feas & np.isin(sel.fam, list(fams)) & (em <= lim) & (cmax <= ccut)
                ahead_range = []
                for j in np.nonzero(pool)[0]:
                    if j == i:
                        continue
                    aj = float(base.area[j])
                    smaller = aj < area - 1e-12
                    same = abs(aj - area) <= 1e-12
                    if not (smaller or same):
                        continue
                    e2j = sel.e2_wc(j, scn)
                    if same:
                        if e2j is None:
                            pass
                        elif abs(e2j - e2) <= 1e-12 * max(1.0, abs(e2)):
                            checked["ties_same_E2"] += 1
                            notes.append(f"sigma {sig:g} {scn} {gname} {des}: {base.keys[j]} ties in area and E'")
                            continue
                        elif e2j > e2:
                            continue
                    checked["rows_ahead_examined"] += 1
                    rtag = {**dtag, "row": base.keys[j], "area": aj, "level": "smaller area" if smaller else "same area"}
                    if e2j is None:
                        checked["undecidable_energy"] += 1
                        undecidable.append({**rtag, "why": "energy not stored", "missing": sel.e2_missing(j, scn)[:5]})
                        continue
                    if e2j > cap:
                        checked["rows_ahead_energy_above_cap"] += 1
                        continue
                    cj, _, usedj = sel.clip(j, scn, enc, str(sel.fam[j]), False)
                    if cj == "fail":
                        checked["rows_ahead_mc_fail"] += 1
                        continue
                    ahead_range.append((j, e2j, {**rtag, "mc_missing": cj == "pending"}))
                    want(j, scn, col)
                tasks.append({"tag": dtag, "rec": rec, "i": i, "lim": lim, "col": col, "scn": scn, "sigma": sig,
                              "pairs": pairs, "ahead": ahead_range})

    # ---- pass 2: range of the needed rows (once for all sigmas), in parallel over the combos; cached
    t_r0 = time.time()
    cache = load_cache(cpath)
    n_cached_hits = 0
    combo_jobs = []
    for corner, vdd in combo_list(plan):
        cn = S.combo_name(corner, vdd)
        tags = {t: S.tag_of(corner, t, vdd) for t in TEMPS}
        rows = []
        for ks, d in sorted(need.items()):
            pairs = [(tp, tr) for tp in TEMPS for tr in TEMPS] if "G" in d["scns"] else [(27, t) for t in TEMPS]
            cols = sorted(d["cols"])
            cv_ = cache["values"].get(ks, {})
            if cn in cache["grids"] and all(c in cv_.get(f"{tags[tp]}>{tags[tr]}", {}) for tp, tr in pairs
                                            for c in cols):
                n_cached_hits += 1
                continue
            rows.append({"ks": ks, "cols": cols, "pairs": pairs})
        if rows:
            combo_jobs.append({"combo": [corner, vdd], "rows": rows})
    n_pairs = 0
    if combo_jobs:
        print(f"range: {len(need)} rows; {sum(len(j['rows']) for j in combo_jobs)} row-combos to compute "
              f"({n_cached_hits} cached) with {args.workers} workers", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(range_job, j) for j in combo_jobs]
            for f in as_completed(futs):
                res = f.result()
                cn = S.combo_name(*res["combo"])
                cache["grids"][cn] = res["grid"]
                cache["a"][cn] = res["a"]
                n_pairs += res["n_pairs"]
                for ks, v in res["values"].items():
                    dst = cache["values"].setdefault(ks, {})
                    for pk, cols in v.items():
                        dst.setdefault(pk, {}).update(cols)
                save_cache(cpath, cache)
                print(f"  range at {cn}: {len(res['values'])} rows, {res['n_pairs']} row-pairs "
                      f"({res['elapsed_s']} s)", flush=True)
    else:
        print(f"range: {len(need)} rows, all {n_cached_hits} row-combos cached", flush=True)
    t_range = time.time() - t_r0
    rng = cache["values"]
    all_grid = sorted({a for cn, g in cache["grids"].items() for a in g})

    # value at a(1y) against the stored S4q space value (independent of sigma)
    a1y_dev = 0.0
    for ks in need:
        i = base.index[S.parse_ks(ks)]
        for pk, cols in rng.get(ks, {}).items():
            tp, tr = pk.split(">")
            for c, (_, _, v1) in cols.items():
                if c not in need[ks]["cols"]:
                    continue
                s_ = float(base.err(tp, tr, c)[i])
                if not math.isfinite(s_) and not math.isfinite(v1):
                    continue
                d = abs(v1 - s_)
                if d > max(1e-9 * abs(s_), 1e-12):
                    failures.append({"why": "recomputed value at a(1y) differs from the S4q space", "row": ks,
                                     "pair": pk, "col": c, "recomputed": v1, "stored": s_})
                if math.isfinite(s_) and s_ != 0:
                    a1y_dev = max(a1y_dev, d / abs(s_))

    def range_over_limit(i, pairs, col, lim_i, sig):
        """max over the pairs of sqrt(e_range^2 + T^2) / limit, with the pair and the a of e_range."""
        ks = base.keys[i]
        best = (-math.inf, None, None, None)
        for tp, tr in pairs:
            v = rng.get(ks, {}).get(f"{tp}>{tr}", {}).get(col)
            if v is None:
                return (math.nan, (tp, tr), None, None)
            tt = own_T(sig, tp, tr, col)
            x = math.sqrt(v[0] * v[0] + tt * tt) / lim_i if math.isfinite(v[0]) else math.inf
            if x > best[0]:
                best = (x, (tp, tr), v[1], tt)
        return best

    # ---- pass 3: range conditions with the PCM term
    designer_out = []
    max_dev_stored = 0.0
    for t in tasks:
        dtag, rec, i, lim, col, scn, sig = t["tag"], t["rec"], t["i"], t["lim"], t["col"], t["scn"], t["sigma"]
        ro, pair, a_at, tt = range_over_limit(i, t["pairs"], col, float(lim[i]), sig)
        info = {**dtag, "ks": rec["ks"], "range_over_limit": ro, "pair": list(pair) if pair else None, "a": a_at,
                "pcm_term_lsb": tt, "stored_range_over_limit": rec.get("range_over_limit"),
                "stored_range_pair": rec.get("range_pair"), "stored_range_a": rec.get("range_a"),
                "rows_ahead_range_evaluated": len(t["ahead"])}
        if not math.isfinite(ro):
            failures.append({**dtag, "why": "range not evaluated / non-finite", "value": ro})
        elif not ro <= 1 + TOL_LIMIT:
            failures.append({**dtag, "why": "range error with PCM term above the limit", "range_over_limit": ro,
                             "pair": pair, "a": a_at, "pcm_term_lsb": tt})
        sr = rec.get("range_over_limit")
        if sr is None:
            failures.append({**dtag, "why": "stored range_over_limit missing"})
        else:
            sa = rec.get("range_a")
            contained = sa is not None and any(abs(a - float(sa)) <= 1e-12 for a in all_grid)
            d = rel(ro, float(sr))
            info["stored_a_in_grid"] = contained
            info["rel_diff_to_stored"] = d
            if contained:
                max_dev_stored = max(max_dev_stored, d)
                if not d <= TOL_RANGE_STORED:
                    failures.append({**dtag, "why": "range_over_limit differs from stored", "recomputed": ro,
                                     "stored": sr, "stored_a": sa})
            else:
                if not ro >= float(sr) - 1e-9:
                    failures.append({**dtag, "why": "recomputed range below stored (stored a not in own grid)",
                                     "recomputed": ro, "stored": sr, "stored_a": sa})
                notes.append(f"sigma {sig:g} {dtag['scenario']} {dtag['group']} {dtag['designer']}: stored a {sa} "
                             f"not in own grid; recomputed {ro:.9g} vs stored {sr:.9g}")
        n_fail = 0
        for j, e2j, rtag in t["ahead"]:
            checked["rows_ahead_range_evaluated"] += 1
            roj, pj, aj, _ = range_over_limit(j, t["pairs"], col, float(lim[j]), sig)
            if math.isnan(roj):                       # not evaluated (inf = non-finite error: a range fail)
                undecidable.append({**rtag, "why": "range not evaluated"})
                continue
            if rtag.get("mc_missing"):
                if roj <= 1 + TOL_LIMIT:
                    checked["undecidable_mc"] += 1
                    undecidable.append({**rtag, "why": "Monte Carlo records not stored (range passes)", "E2": e2j,
                                        "range_over_limit": roj})
                else:
                    checked["rows_ahead_range_fail_mc_missing"] += 1
                continue
            if roj <= 1 + TOL_LIMIT:
                checked["rows_ahead_meeting_all"] += 1
                n_fail += 1
                failures.append({**rtag, "why": "row ahead meets all conditions (area/E' order, cap, clipping rule, "
                                                "range with PCM term)", "E2": e2j, "range_over_limit": roj,
                                 "selected": rec["ks"]})
            else:
                checked["rows_ahead_range_fail"] += 1
        info["rows_ahead_meeting_all"] = n_fail
        designer_out.append(info)

    # ratios
    for s_ in sj["sigmas"]:
        if s_.get("status") != "decided":
            continue
        for x in s_["selections"]:
            if x.get("status") != "decided" or not x.get("U") or x.get("model_only"):
                continue
            for des in ("M", "Mplus"):
                if x.get(des) and x.get(f"ratio_{des}") is not None:
                    rr = float(x[des]["area"]) / float(x["U"]["area"])
                    if rel(rr, float(x[f"ratio_{des}"])) > TOL_REL:
                        failures.append({"sigma_Ea_meV": s_["sigma_Ea_meV"], "scenario": x["scenario"],
                                         "group": x["group"], "designer": des, "why": "ratio differs",
                                         "recomputed": rr, "stored": x[f"ratio_{des}"]})

    if checked["designers"] == 0:
        notes.append("no decided designer to check")
    ok = not failures and checked["designers"] > 0
    elapsed = time.time() - t_start
    checked.update({"range_rows": len(need), "range_row_pairs_computed": n_pairs,
                    "range_row_combos_cached": n_cached_hits, "range_cache": str(cpath) if cpath else None,
                    "max_rel_dev_a1y_vs_space": a1y_dev, "max_rel_dev_range_vs_stored": max_dev_stored,
                    "grid_points_per_combo": cache["a"],
                    "undecidable": undecidable[:200], "n_undecidable": len(undecidable),
                    "designers_detail": designer_out, "notes": notes[:300],
                    "energy_records_new_by_source": store.e2_sources,
                    "energy_conflicts_S4q_store": len(store.e2_conflicts),
                    "energy_conflicts_later_sources": store.e2_later_conflicts[:50],
                    "mc_records_by_source": store.mc_sources, "mc_duplicates": len(store.duplicates),
                    "mc_duplicates_different": sum("(different)" in d for d in store.duplicates),
                    "timing_s": {"load": round(t_load, 1), "range": round(t_range, 1), "total": round(elapsed, 1)}})
    out = {"run": run.name, "script": "experiments/S4w_independent/s4w_independent_check.py", "check": "R3w",
           "pass": ok, "failures": failures, "n_failures": len(failures), "checked": checked,
           "pending_skipped": pending_skipped}
    (run / "independent_check.json").write_text(json.dumps(out, indent=1, default=float))

    print(f"S4w independent check (R3w) of {run.name}")
    print(f"  sigmas checked {checked['sigmas']}; skipped {checked['sigmas_skipped']}")
    print(f"  selections decided {checked['selections']}, pending skipped {pending_skipped}")
    print(f"  designers checked {checked['designers']} (null {checked['designers_null']})")
    for d in designer_out:
        print(f"  {d['sigma_Ea_meV']:g} {d['scenario']} {d['group']} {d['designer']}: {d['ks']} range/limit "
              f"{d['range_over_limit']:.9g} (stored {d['stored_range_over_limit']}) at {d['pair']} a={d['a']} "
              f"T={d['pcm_term_lsb']:.6g}; rows ahead with range {d['rows_ahead_range_evaluated']}, meeting all "
              f"{d['rows_ahead_meeting_all']}")
    print(f"  rows ahead examined {checked['rows_ahead_examined']}: energy above cap "
          f"{checked['rows_ahead_energy_above_cap']}, Monte Carlo fail {checked['rows_ahead_mc_fail']}, range fail "
          f"{checked['rows_ahead_range_fail']} (+{checked['rows_ahead_range_fail_mc_missing']} without stored Monte "
          f"Carlo), meeting all {checked['rows_ahead_meeting_all']}; undecidable energy "
          f"{checked['undecidable_energy']}, Monte Carlo {checked['undecidable_mc']}; ties {checked['ties_same_E2']}")
    print(f"  PCM term: {checked['pcm_term_pairs_compared']} (sigma, pair, column) compared with PCMSpaces.term, "
          f"max rel. dev. {checked['pcm_term_max_rel_dev']:.2e}; e' at a(1y) own T vs PCMSpaces.err "
          f"{checked['e_a1y_own_T_max_rel_dev']:.2e}")
    print(f"  range rows {len(need)}, row-pairs computed {n_pairs}, row-combos cached {n_cached_hits}; max rel. dev. "
          f"at a(1y) vs space {a1y_dev:.2e}; vs stored range {max_dev_stored:.2e}")
    print(f"  energy conflicts (later sources) {len(store.e2_later_conflicts)}; MC duplicates different "
          f"{checked['mc_duplicates_different']}")
    for f in failures[:25]:
        print(f"  FAIL: {f}")
    print(f"R3w: {'PASS' if ok else 'FAIL'} ({len(failures)} failures); {elapsed:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
