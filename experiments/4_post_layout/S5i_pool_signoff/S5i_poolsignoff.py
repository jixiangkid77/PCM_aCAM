"""S5i: the S5f selections signed off in device pools (protocol: experiments/S5i_protocol.md).

    python experiments/S5i_poolsignoff.py init [--smoke]                 # prints results/S5i_<stamp>
    python experiments/S5i_poolsignoff.py advance --run results/S5i_<stamp> --budget-min 100   # repeat until done
    python experiments/S5i_poolsignoff.py decide --run results/S5i_<stamp>
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]

import S5f_reselect as F  # noqa: E402
import S5f_terms as T  # noqa: E402
import S4r_posthoc_sinh as SH  # noqa: E402
import E5_reliability_cost as E5  # noqa: E402

sys.argv = _ARGV

from pcm_acam.io_utils import make_run_dir, now_jst, write_json  # noqa: E402

Q = F.S                       # S4q_noniso
N, P = Q.N, Q.P               # S4n_system_pvt, S4p_nonisothermal
E4 = N.E4
CFG = json.loads((ROOT / "experiments" / "S5i_config.json").read_text())
_A2 = ROOT / "experiments" / "S5i_amendment_2.json"
if _A2.exists():                                   # amendment 2: the update threshold of the staleness term
    CFG["staleness"]["update_threshold_r"] = json.loads(_A2.read_text())["update_threshold_r"]
    CFG["staleness"]["amendment"] = 2
TEMPS = (-40, 27, 85)
TOL = 1e-12
LSB = N.LSB


# ----------------------------------------------------------------------------------------------- helpers
def col_of(group: str) -> str:
    enc, read, _ = group.split("|")
    if enc == "W14":
        return "e14" if read == "linear" else "e14_nl"
    return "e15" if read == "linear" else f"e15|{read}"


def read_of(group: str):
    return None if group.split("|")[1] == "linear" else SH.read_of(group)


def scenario_pairs(combos) -> Dict[str, set]:
    out = {"C": set(), "G": set()}
    for cv in combos:
        c, v = cv.split("_v")
        sfx = "" if v == "180" else f"_v{v}"
        tg = {t: f"{c}{'m40' if t == -40 else t}{sfx}" for t in TEMPS}
        out["C"] |= {f"{tg[27]}>{tg[t]}" for t in TEMPS}
        out["G"] |= {f"{tg[tp]}>{tg[tr]}" for tp in TEMPS for tr in TEMPS}
    return out


def fin(x) -> float:
    return math.inf if x is None or (isinstance(x, str)) else float(x)


def sel_dir(run: Path) -> Path:
    return run / ("sel_smoke" if run.name.endswith("_smoke") else "sel")


def is_smoke(run: Path) -> bool:
    return run.name.endswith("_smoke")


def state(run: Path) -> dict:
    return json.loads((run / "state.json").read_text())


def save_state(run: Path, st: dict) -> None:
    tmp = run / "state.tmp"
    write_json(tmp, st, indent=1)
    tmp.replace(run / "state.json")


_RUN_POOL = Q.run_pool


def run_pool_mc2(fn, jobs: list, workers: int, on_result) -> None:
    """Amendment 3: the Monte Carlo clipping jobs of the selection in two processes."""
    _RUN_POOL(fn, jobs, CFG["pool_workers"] if fn is Q.mc_job else workers, on_result)


class BudgetX(F.Budget):
    """The S5f budget with rows excluded by the pool sign-off of an earlier round."""
    excluded: set = set()
    n_c: int = 45

    def row_status(self, ks, key, ent, col, L, lim, std_all, zero):
        scn = "C" if len(ent) == self.n_c else "G"
        if not zero and (scn, ks, col, round(float(L), 9)) in self.excluded:
            return {"fail": True, "pass": False, "need_std": [], "need_edl": set(), "need_exact": [], "vals": {}}
        return super().row_status(ks, key, ent, col, L, lim, std_all, zero)


# ----------------------------------------------------------------------------------------------- evaluation
def levels_any(cm_p, cm_r, n: int, a: float, node: str, read, a_hat: Optional[float] = None,
               sl_step: Optional[float] = None, dl_bits: Optional[int] = None) -> Dict[str, tuple]:
    """Per branch type (errors[16, n] in LSB, clipped[16, n]): threshold verify on the programming pool, read on the
    read pool with tracked references. read None: linear PCM; (v0_ref, beta): s(V) = V0 sinh(V / V0).
    a_hat: drift factor used by the compensation (default a). sl_step: grid of the supply-line voltage.
    dl_bits: data-line DAC on the span of the read map."""
    idx = np.arange(1, n + 1)
    d = cm_p.d_v
    ah = a if a_hat is None else a_hat
    out = {}
    for kd, t in enumerate(P.TYPES):
        e = np.empty((16, n))
        cl = np.empty((16, n), dtype=bool)
        kind = np.full(n, kd)
        dp = cm_p.pool[kd].v_sp[idx] - cm_p.v_sp_nom[kd]
        dr = cm_r.pool[kd].v_sp[idx] - cm_r.v_sp_nom[kd]
        d_eff = d if node == "dac_remap" else d / ah
        if sl_step and node == "supply":
            v_sl = round((cm_r.v_sp_nom[kd] + d_eff) / sl_step) * sl_step
            d_eff = v_sl - cm_r.v_sp_nom[kd]
        vp = d_eff - dr
        m = ah if node == "dac_remap" else 1.0
        if dl_bits:
            m01 = E4.map_voltage(cm_r.map_curve, np.array([0.0, 1.0]), m, d, cm_r.g_lo, cm_r.g_hi)
            off, step = float(m01[0]), float(m01[1] - m01[0]) / (2 ** dl_bits - 1)
        for lev in range(16):
            theta = np.full(n, lev / 15.0)
            if read is None:
                g_t, c_ = cm_p.targets(theta, kind, idx)
                cur = a * g_t * 1e-6 * vp
            else:
                v0 = read[0] * ((cm_p.g_lo + lev / 15.0 * (cm_p.g_hi - cm_p.g_lo)) / SH.G_REF) ** read[1]
                v_t = E4.map_voltage(cm_p.map_curve, theta, 1.0, d, cm_p.g_lo, cm_p.g_hi)
                with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                    g_lin = cm_p.pool[kd].i_at(idx, v_t) / (d - dp) * 1e6
                    amp = g_lin * (d - dp) / SH.s_of(d - dp, v0)
                    g_ch = amp * SH.s_of(d, v0) / d
                    c_ = (g_ch > cm_p.g_max) | ~np.isfinite(g_ch)
                    amp = np.clip(np.where(np.isfinite(g_ch), g_ch, cm_p.g_max), 0.0, cm_p.g_max) * d / SH.s_of(d, v0)
                    cur = a * amp * 1e-6 * SH.s_of(vp, v0)
            v = cm_r.pool[kd].v_at(idx, cur)
            if dl_bits:
                v = E5.quantized_switch(v, kind, off, step)
            e[lev] = LSB * (E5.x_of_v(cm_r, v, m) - theta)
            cl[lev] = c_
        out[t] = (e, cl)
    return out


def dev_of(ref: Dict[str, tuple], lv: Dict[str, tuple]) -> float:
    """Largest difference of two evaluations (errors and clipping flags); inf if their undefined entries differ."""
    out = 0.0
    for t in P.TYPES:
        x, y = ref[t][0], lv[t][0]
        if not np.array_equal(np.isnan(x), np.isnan(y)) or not np.array_equal(ref[t][1], lv[t][1]):
            return math.inf
        ok = ~np.isnan(x)
        if ok.any():
            out = max(out, float(np.max(np.abs(x[ok] - y[ok]))))
    return out


def enc_rms(lv: Dict[str, tuple], top: int) -> Dict[str, float]:
    return {t: N.rms(np.asarray(N.level_stats(*lv[t])["rms"], float)[:top + 1]) for t in P.TYPES}


def tails(lv: Dict[str, tuple], top: int) -> dict:
    out = {}
    for t in P.TYPES:
        e, cl = lv[t]
        ok = (~cl & (np.abs(e) <= LSB))[:top + 1]
        x = np.abs(e[:top + 1])[ok]
        out[t] = {"share_gt_0.5": float(np.mean(x > 0.5)), "share_gt_1": float(np.mean(x > 1.0)),
                  "clipped": int(cl[:top + 1].sum()), "n": int(ok.sum())}
    return out


def pool_file(run: Path, hw: tuple, tg: str, smoke: bool) -> Optional[Path]:
    name = f"{N.hw_name(hw)}@{tg}.npz"
    cands = [run / "pools"] + ([] if smoke else [ROOT / p for p in CFG["pool_sources"]])
    for d in cands:
        if (d / name).exists() and (d / name).with_suffix(".json").exists():
            return d / name
    return None


class Ctx:
    def __init__(self, run: Path):
        self.run, self.smoke = run, is_smoke(run)
        self.sel = sel_dir(run)
        self.cfgs = Q.load_all()
        self.cfg4, self.e3b = self.cfgs[2], self.cfgs[3]
        self.td = json.loads((self.sel / "terms.json").read_text())
        self.tm = T.Terms(self.td["setting"], self.td["replica"], self.td["g_lo"], self.td["dg"])
        self.grid = self.td["grid"]
        self.a = {"1": 1.0, "1d": self.td["a"]["1d"], "30d": self.td["a"]["30d"], "1y": self.td["a"]["1y"]}
        self.guard = json.loads((ROOT / "experiments" / "S4_config.json").read_text())["cell_model"]["guards"]
        self.pairs = scenario_pairs(json.loads((ROOT / CFG["plan_run"] / "plan.json").read_text())["combos"])
        self.n = CFG["smoke"]["n_instances"] if self.smoke else CFG["n_instances"]
        self.q = {}
        for r in self.td["replica"]:
            self.q[round(r["a"], 12)] = next(x.get("q_estimate", x["q_rms_ainf_over_ahat_minus_1"])
                                             for x in r["raw"]["per_N"]
                                             if int(x["N"]) == int(self.td["setting"]["replicas"]))
        self.r_stale = float(self.td.get("staleness", {}).get("update_threshold_r", 0.0))
        td0 = json.loads((self.sel / "terms_s5f.json").read_text()) if (self.sel / "terms_s5f.json").exists() \
            else self.td
        self.tm0 = T.Terms(td0["setting"], td0["replica"], td0["g_lo"], td0["dg"])
        self.reload()

    def reload(self) -> None:
        self.edl = json.loads((self.sel / "edl.json").read_text())
        self.vals = {}
        runs = [ROOT / r for r in CFG["range_runs"]] + [self.sel]
        for r in runs:
            for ks, d in json.loads((r / "range.json").read_text())["vals"].items():
                for pr, cols in d.items():
                    self.vals.setdefault(ks, {}).setdefault(pr, cols)

    def gi(self, a: float) -> int:
        return next(i for i, x in enumerate(self.grid) if abs(x - a) <= TOL)

    def add_terms(self, ks: str, tr: str, a: float, ls: str) -> dict:
        node, d_v = ks.split("|")[1], float(ks.split("|")[2])
        dl = self.edl[ks][tr][ls][self.gi(a)]
        return {"e_rep": self.tm.e_rep(a, ls), "e_DL": dl, "e_SL": self.tm.e_sl(a, d_v, node, ls)}

    def stale_part(self, a: float, ls: str) -> float:
        """The staleness share of e_rep (the estimate alone is tm0.e_rep)."""
        return math.sqrt(max(self.tm.e_rep(a, ls) ** 2 - self.tm0.e_rep(a, ls) ** 2, 0.0))

    def binding(self, scn: str, ks: str, col: str) -> Optional[tuple]:
        """(pair, lower-bound budget value) of the largest stored-point value over the pairs of the scenario."""
        node = ks.split("|")[1]
        g, ls = self.guard[node], T.lk(col)
        best = None
        for pr, cols in self.vals.get(ks, {}).items():
            if pr not in self.pairs[scn] or col not in cols:
                continue
            st = cols[col]
            dl_all = self.edl.get(ks, {}).get(pr.split(">")[1])
            if dl_all is None:
                continue
            for e, a in ((st[0], st[1]), (st[2], 1.0), (st[3], self.a["1y"]), (st[4], self.a["1d"]),
                         (st[5], self.a["30d"])):
                t_ = self.add_terms(ks, pr.split(">")[1], a, ls)
                b = math.sqrt((fin(e) / g) ** 2 + sum(v * v for v in t_.values()))
                if best is None or b > best[1]:
                    best = (pr, b)
        return best


def plan_round(cx: Ctx, rnd: int) -> dict:
    sel = json.loads((cx.sel / "selections.json").read_text())
    if sel["status"] != "decided":
        raise SystemExit("selection not decided")
    conds: Dict[tuple, dict] = {}
    for x in sel["selections"]:
        scn, grp = x["scenario"], x["group"]
        col = col_of(grp)
        for tab in ("U", "M"):
            for slot, r in x[tab].items():
                if not (isinstance(r, dict) and "ks" in r and "L_lsb" in r):
                    continue
                key = (scn, r["ks"], col, round(r["L_lsb"], 9))
                c = conds.get(key)
                if c is None:
                    b = cx.binding(scn, r["ks"], col)
                    if b is None:
                        raise SystemExit(f"no binding pair: {key}")
                    c = conds[key] = {"scenario": scn, "ks": r["ks"], "col": col, "L": r["L_lsb"], "pair": b[0],
                                      "model_lower_over_L": b[1] / r["L_lsb"], "group_read": grp.split("|")[1],
                                      "enc": grp.split("|")[0], "slots": []}
                c["slots"].append(f"{grp} {tab} {slot}")
    pools = {}
    for c in conds.values():
        fam, node, d, k, inv, w, l = Q.parse_ks(c["ks"])
        for tg in c["pair"].split(">"):
            pools[f"{N.hw_name((k, inv, w, l))}@{tg}"] = {"hw": [k, inv, w, l], "tag": tg}
    out = {"round": rnd, "conditions": sorted(conds.values(), key=lambda c: (c["scenario"], c["ks"], c["col"], c["L"])),
           "pools": pools}
    write_json(cx.run / f"plan_r{rnd}.json", out, indent=1)
    return out


def eval_condition(cx: Ctx, c: dict, cache: dict) -> dict:
    ks, pair = c["ks"], c["pair"]
    key = Q.parse_ks(ks)
    fam, node, d, k, inv, w, l = key
    hw = (k, inv, w, l)
    tp, tr = pair.split(">")
    n = cx.n
    ck = (ks, pair)
    if ck not in cache:
        inst = {tg: N.load_pools(pool_file(cx.run, hw, tg, cx.smoke)) for tg in dict.fromkeys([tp, tr])}
        cfg_c = N.cell_cfg_of(cx.cfg4, cx.e3b, key, n)
        cache.clear()
        cache[ck] = (E4.CellModel(inst[tp], cfg_c, P.DESIGN, "6T2M"), E4.CellModel(inst[tr], cfg_c, P.DESIGN, "6T2M"),
                     inst, cfg_c, {})
    cm_p, cm_r, inst, cfg_c, lv_cache = cache[ck]
    group = f"{c['enc']}|{c['group_read']}|0"
    read = read_of(group)
    top = Q.TOP[c["enc"]]
    ls = T.lk(c["col"])
    g, L = cx.guard[node], c["L"]
    st = cx.vals[ks][pair][c["col"]]
    model = {"1": st[2], "1y": st[3], "1d": st[4], "30d": st[5]}
    res = {**{k_: c[k_] for k_ in ("scenario", "ks", "col", "L", "pair", "slots", "model_lower_over_L")},
           "guard": g, "read": None if read is None else list(read), "points": {}, "r3i_max_dev_lsb": 0.0}
    tolm = CFG["tolerance_model"]
    worst = None
    for name in CFG["drift_points"]:
        a = cx.a[name]
        lk_ = (None if read is None else tuple(read), name)
        if lk_ not in lv_cache:
            lv_cache[lk_] = levels_any(cm_p, cm_r, n, a, node, read)
        lv = lv_cache[lk_]
        enc = enc_rms(lv, top)
        e_sys = max(enc.values())
        if read is None:                                         # R3i: equals the S4p evaluation
            ref = P.cell_levels_2(inst[tp], inst[tr], cfg_c, node, n, a, "tracked")
            res["r3i_max_dev_lsb"] = max(res["r3i_max_dev_lsb"], dev_of(ref, lv))
        elif node == "dac_remap":                                # R3i: equals the S4r sinh evaluation
            ref = SH.levels(inst[tp], inst[tr], cfg_c, n, a, read)
            res["r3i_max_dev_lsb"] = max(res["r3i_max_dev_lsb"], dev_of(ref, lv))
        terms = cx.add_terms(ks, tr, a, ls)
        add2 = sum(v * v for v in terms.values())
        b_sys = math.sqrt((e_sys / g) ** 2 + add2)
        em = fin(model[name])
        pt = {"a": a, "e_sys": e_sys, "enc": enc, "e_model": em, **terms, "e_stale_in_e_rep": cx.stale_part(a, ls),
              "budget_sys_over_L": b_sys / L,
              "budget_model_over_L": math.sqrt((em / g) ** 2 + add2) / L,
              "model_within_tolerance": bool(abs(e_sys - em) <= max(tolm["rel"] * em, tolm["abs_lsb"])),
              "model_over_sys": em / e_sys if e_sys > 0 else None}
        res["points"][name] = pt
        if worst is None or b_sys > worst[0]:
            worst = (b_sys, name)
    name = worst[1]
    a = cx.a[name]
    res["binding_point"] = name
    res["budget_sys_over_L"] = worst[0] / L
    res["exceeds"] = bool(worst[0] > L)
    lv = lv_cache[(None if read is None else tuple(read), name)]
    res["tails_at_binding"] = tails(lv, top)
    bcfg = CFG["bootstrap"]
    if abs(worst[0] / L - 1.0) <= bcfg["within"]:
        reps = CFG["smoke"]["bootstrap_replicates"] if cx.smoke else bcfg["replicates"]
        b = N.boot_enc(lv, top, reps, [bcfg["base_seed"], zlib.crc32(ks.encode()), top])["e_sys"]
        add2 = sum(v * v for k_, v in res["points"][name].items() if k_ in ("e_rep", "e_DL", "e_SL"))
        res["boot95_budget_over_L"] = [math.sqrt((v / g) ** 2 + add2) / L for v in b]
    # the compensation errors simulated on the pools, at the binding point
    lcfg = CFG["loop"]
    arrays = CFG["smoke"]["arrays"] if cx.smoke else lcfg["arrays"]
    rng = np.random.default_rng([lcfg["base_seed"], zlib.crc32(f"{ks}{pair}".encode()), 7])
    q = cx.q[round(a, 12)]
    s2 = {t: np.zeros(16) for t in P.TYPES}
    nk = {t: np.zeros(16) for t in P.TYPES}
    zs = rng.standard_normal(arrays // 2)
    us = (rng.permutation(arrays) + 0.5) / arrays - 0.5      # staleness: stratified over [-1/2, 1/2]
    for z, u in zip(np.concatenate([zs, -zs]), us):   # antithetic pairs: the sample mean of z is zero
        lj = levels_any(cm_p, cm_r, n, a, node, read, a_hat=a * (1.0 + cx.r_stale * u) / (1.0 + q * z),
                        sl_step=lcfg["sl_full_scale_v"] / (2 ** int(cx.td["setting"]["sl_bits"]) - 1),
                        dl_bits=int(cx.td["setting"]["dl"][1]))
        for t in P.TYPES:
            e, cl = lj[t]
            ok = ~cl & (np.abs(e) <= LSB)
            s2[t] += np.where(ok, e ** 2, 0.0).sum(axis=1)
            nk[t] += ok.sum(axis=1)
    loop = max(N.rms(np.sqrt(s2[t] / nk[t])[:top + 1]) for t in P.TYPES)
    pt = res["points"][name]
    g_l = (cx.td["g_lo"] + T.THETA * cx.td["dg"]) / cx.td["dg"]
    e_rep_u = 15.0 * math.sqrt(q ** 2 + cx.r_stale ** 2 / 12.0) * T.rms(g_l[:top + 1])
    f_u = math.sqrt(pt["e_sys"] ** 2 + e_rep_u ** 2 + pt["e_DL"] ** 2 + pt["e_SL"] ** 2)
    f_s5f = math.sqrt(pt["e_sys"] ** 2 + pt["e_rep"] ** 2 + pt["e_DL"] ** 2 + pt["e_SL"] ** 2)
    res["loop"] = {"arrays": arrays, "q": q, "r_stale": cx.r_stale, "total_lsb": loop, "cell_lsb": pt["e_sys"],
                   "added_lsb": math.sqrt(max(loop ** 2 - pt["e_sys"] ** 2, 0.0)),
                   "formula_uniform_lsb": f_u, "formula_s5f_lsb": f_s5f,
                   "added_formula_uniform_lsb": math.sqrt(e_rep_u ** 2 + pt["e_DL"] ** 2 + pt["e_SL"] ** 2),
                   "added_formula_s5f_lsb": math.sqrt(pt["e_rep"] ** 2 + pt["e_DL"] ** 2 + pt["e_SL"] ** 2),
                   "loop_over_formula_s5f": loop / f_s5f, "loop_over_formula_uniform": loop / f_u}
    return res


# ----------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    run = make_run_dir(ROOT / "results", "S5i", args.smoke)
    src = ROOT / (CFG["s5f_smoke_run"] if args.smoke else CFG["s5f_run"])
    sd = sel_dir(run)
    sd.mkdir()
    for name in CFG["copy"]:
        p = src / name
        if p.is_dir():
            shutil.copytree(p, sd / name)
        elif p.exists():
            shutil.copy2(p, sd / name)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {"experiment": "S5i", "smoke": args.smoke, "copied_from": str(src.name),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": F.hashes(json.loads((ROOT / F.ECFG["reuse"]["s4q_config"])
                                                                          .read_text()))}, indent=1)
    save_state(run, {"phase": "r1i", "round": 0, "excluded": [], "selected_round": -1, "status": "running",
                     "history": []})
    print(run.relative_to(ROOT))
    return 0


def apply_staleness(run: Path, log) -> None:
    """The update staleness enters the replica term of the copied terms: q' = sqrt(q^2 + r^2 / 12). Budget values
    computed with the S5f terms are removed; the stored range values and data-line terms do not depend on q."""
    sd = sel_dir(run)
    if (sd / "terms_s5f.json").exists():           # amendment 1: never applied twice
        raise SystemExit("the staleness was already applied to this run")
    td = json.loads((sd / "terms.json").read_text())
    shutil.copy2(sd / "terms.json", sd / "terms_s5f.json")
    r = float(CFG["staleness"]["update_threshold_r"])
    n_rep = int(td["setting"]["replicas"])
    for row in td["replica"]:
        for x in row["raw"]["per_N"]:
            if int(x["N"]) == n_rep:
                x["q_estimate"] = x["q_rms_ainf_over_ahat_minus_1"]
                x["q_rms_ainf_over_ahat_minus_1"] = math.sqrt(x["q_estimate"] ** 2 + r * r / 12.0)
    tm = T.Terms(td["setting"], td["replica"], td["g_lo"], td["dg"])
    td["e_rep"] = [{"a": a, **v} for a, v in tm.rep]
    td["staleness"] = dict(CFG["staleness"])
    tmp = sd / "terms.tmp"
    write_json(tmp, td)
    tmp.replace(sd / "terms.json")
    for name in ("budget.json", "r4f.json"):
        if (sd / name).exists():
            (sd / name).rename(sd / (name[:-5] + "_s5f.json"))
    log(f"staleness: r = {r}; e_rep at a = 1 {tm.rep[0][1]['l16']:.4f} LSB, at a(1y) "
        f"{tm.e_rep(td['a']['1y'], 'l16'):.4f} LSB (16 levels)")


def run_selection(run: Path, st: dict, budget_min: float, log) -> bool:
    """The S5f selection on the copied records with the current exclusions; True when decided."""
    sd = sel_dir(run)
    BudgetX.excluded = {(e[0], e[1], e[2], round(float(e[3]), 9)) for e in st["excluded"]}
    F.Budget = BudgetX
    Q.run_pool = run_pool_mc2
    if is_smoke(run):                                  # the smoke budgets of S5f allow no Monte Carlo and 6 delay cells
        F.CFG["smoke"].update(CFG["smoke"]["s5f_budgets"])
    before = json.loads((sd / "selections.json").read_text())
    F.phase_run(argparse.Namespace(run=str(sd.relative_to(ROOT)), budget_min=budget_min))
    after = json.loads((sd / "selections.json").read_text())
    if after["status"] != "decided":
        log(f"round {st['round']}: selection {after['status']}")
        if after["status"] != "segment_end":
            st["status"] = after["status"]
        return False
    if st["phase"] == "r1i":
        base = json.loads((ROOT / (CFG["s5f_smoke_run"] if is_smoke(run) else CFG["s5f_run"]) / "selections.json")
                          .read_text())
        keys = ("n_e2_rows_new", "n_mc_new", "n_delay_new", "n_layouts_new", "n_exact_rows", "n_edl_rows")
        same = [F._norm_sel(x) for x in after["selections"]] == [F._norm_sel(x) for x in base["selections"]]
        write_json(run / "r1i.json", {"selections_equal": same, "counters": {k: [base[k], after[k]] for k in keys},
                                      "pass": bool(same and all(base[k] == after[k] for k in keys))}, indent=1)
        log(f"R1i: selections equal {same}")
    del before
    if st["phase"] == "r1i":
        apply_staleness(run, log)
        st["phase"] = "rounds"
        save_state(run, st)                        # amendment 1: the phase is stored before the next selection starts
        return run_selection(run, st, budget_min, log) if budget_min == 0.0 or budget_min > 2 else False
    st["selected_round"] = st["round"]
    return True


def phase_advance(args) -> int:
    run = ROOT / args.run
    log = Q.make_logger(run / "run.log")
    t0 = time.time()
    smoke = is_smoke(run)

    def left() -> float:
        return args.budget_min - (time.time() - t0) / 60.0 if args.budget_min else 1e9

    st = state(run)
    write_json(run / f"run_info_advance_{now_jst().strftime('%H%M%S')}.json",
               {"start_jst": now_jst().isoformat(timespec="seconds"), "budget_min": args.budget_min, "state": st})
    log(f"advance: start (round {st['round']}, {len(st['excluded'])} exclusions, budget {args.budget_min} min)")
    max_rounds = CFG["smoke"]["max_rounds"] if smoke else CFG["max_rounds"]
    while st["status"] == "running":
        if left() <= 1:
            break
        rnd = st["round"]
        if st["selected_round"] != rnd:
            if not run_selection(run, st, max(left() - 1, 1) if args.budget_min else 0.0, log):
                save_state(run, st)
                break
            save_state(run, st)
        cx = Ctx(run)
        plan = plan_round(cx, rnd)
        (run / "pools").mkdir(exist_ok=True)
        todo = [dict(v, run=str(run), n=cx.n) for name, v in sorted(plan["pools"].items())
                if pool_file(run, tuple(v["hw"]), v["tag"], smoke) is None]
        if todo:
            log(f"round {rnd}: {len(plan['conditions'])} conditions, {len(plan['pools'])} pools, {len(todo)} to build")
            done = 0
            with ProcessPoolExecutor(max_workers=CFG["pool_workers"]) as ex:
                futs = []
                for job in todo:
                    futs.append(ex.submit(Q.pool_job, job))
                for job, f in zip(todo, futs):
                    if left() <= 0 and not f.done():
                        f.cancel()
                        continue
                    r = f.result()
                    done += 1
                    log(f"round {rnd}: pool {N.hw_name(tuple(job['hw']))}@{job['tag']} ({r['elapsed_s']} s, "
                        f"nominal {'ok' if r['R1q']['pass'] else 'FAIL'}; {done} of {len(todo)})")
            if done < len(todo):
                log("segment budget reached during the pools; the next segment resumes")
                break
        cache: dict = {}
        rows = []
        t1 = time.time()
        old = {}
        for r0 in range(rnd):                              # a condition evaluated in an earlier round is not repeated
            for r in json.loads((run / f"confirm_r{r0}.json").read_text())["rows"]:
                if not r.get("forced"):
                    old[(r["scenario"], r["ks"], r["col"], round(r["L"], 9), r["pair"])] = r
        n_new = 0
        for i, c in enumerate(plan["conditions"]):
            r = old.get((c["scenario"], c["ks"], c["col"], round(c["L"], 9), c["pair"]))
            if r is None:
                r = eval_condition(cx, c, cache)
                n_new += 1
            else:
                r = dict(r, slots=c["slots"], from_earlier_round=True)
            if smoke and CFG["smoke"]["force_exceed_first"] and rnd == 0 and i == 0:
                r["exceeds"], r["forced"] = True, True
            rows.append(r)
        nominal = {}
        for name, v in plan["pools"].items():
            pf = pool_file(run, tuple(v["hw"]), v["tag"], smoke)
            nominal[name] = {"file": str(pf.relative_to(ROOT)), **json.loads(pf.with_suffix(".json").read_text())["R1q"]}
        exc = [[r["scenario"], r["ks"], r["col"], r["L"]] for r in rows if r["exceeds"]]
        if smoke and CFG["smoke"]["force_exceed_first"] and rnd == 0:
            # smoke: only the forced condition is followed up (100-instance pools scatter around the limit)
            exc = [[r["scenario"], r["ks"], r["col"], r["L"]] for r in rows if r.get("forced")]
        write_json(run / f"confirm_r{rnd}.json", {"round": rnd, "rows": rows, "pools": nominal, "exceeding": exc,
                                                  "seconds": round(time.time() - t1, 1)}, indent=1)
        log(f"round {rnd}: {len(rows)} conditions, {n_new} evaluated ({time.time() - t1:.0f} s); {len(exc)} exceed")
        st["history"].append({"round": rnd, "conditions": len(rows), "exceeding": len(exc)})
        if not exc:
            st["status"] = "confirmed"
        elif rnd >= max_rounds:
            st["status"] = "max_rounds"
        else:
            st["excluded"] += exc
            st["round"] = rnd + 1
        save_state(run, st)
    save_state(run, st)
    log(f"advance: end (status {st['status']}, round {st['round']})")
    return 0


def phase_decide(args) -> int:
    run = ROOT / args.run
    st = state(run)
    sd = sel_dir(run)
    r1 = json.loads((run / "r1i.json").read_text())
    confs = [json.loads((run / f"confirm_r{r}.json").read_text()) for r in range(st["round"] + 1)
             if (run / f"confirm_r{r}.json").exists()]
    r3 = 0.0
    pools = {}
    for c in confs:
        pools.update(c["pools"])
        r3 = max([r3] + [r["r3i_max_dev_lsb"] for r in c["rows"]])
    # amendment 4: a pool and a condition are counted once, also when a later round reuses them
    r2 = {"pools": len(pools), "failed": sorted(name for name, v in pools.items() if not v["pass"])}
    r2["pass"] = not r2["failed"]
    gate = bool(r1["pass"] and r2["pass"] and r3 <= 1e-9 and st["status"] == "confirmed")
    last = confs[-1]["rows"] if confs else []
    allr = [r for c in confs for r in c["rows"] if not r.get("from_earlier_round")]
    pts = [p for r in allr for p in r["points"].values()]
    n_hold = sum(p["model_within_tolerance"] for p in pts)
    ms = [p["model_over_sys"] for p in pts if p["model_over_sys"] is not None and p["e_sys"] > 0.02]
    loops = [r["loop"] for r in allr]
    labels = {
        "Q1i": f"MODEL_HOLDS_AT_SELECTED_CELLS_{n_hold}/{len(pts)}",
        "Q2i": (f"SELECTED_CELLS_MEET_BUDGET_IN_POOLS_{sum(not r['exceeds'] for r in last)}/{len(last)}"
                f" after {st['round']} follow-up rounds ({len(st['excluded'])} exclusions)"),
        "Q3i": (f"BUDGET_FORMULA_NOT_BELOW_LOOP_{sum(x['loop_over_formula_s5f'] <= 1.0 for x in loops)}/{len(loops)}"),
    }
    F.Budget = BudgetX
    out = {"gate": {"R1i": r1, "R2i": r2, "R3i": {"max_dev_lsb": r3, "pass": bool(r3 <= 1e-9)},
                    "status": st["status"]},
           "labels": labels if gate else {}, "labels_if_gate_passed": labels,
           "reported": {"model_over_sys_range": [min(ms), max(ms)] if ms else None,
                        "loop_over_formula_s5f_range": [min(x["loop_over_formula_s5f"] for x in loops),
                                                        max(x["loop_over_formula_s5f"] for x in loops)] if loops else None,
                        "loop_over_formula_uniform_range": [min(x["loop_over_formula_uniform"] for x in loops),
                                                            max(x["loop_over_formula_uniform"] for x in loops)]
                        if loops else None,
                        "budget_sys_over_L_last_round": sorted(r["budget_sys_over_L"] for r in last),
                        "history": st["history"], "excluded": st["excluded"]},
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision.json", out, indent=1)
    print(json.dumps({"gate": {"R1i": r1["pass"], "R2i": r2["pass"], "R3i": r3, "status": st["status"]},
                      "labels": labels, "history": st["history"]}, indent=1))
    if st["status"] == "confirmed":
        F.phase_decide(argparse.Namespace(run=str(sd.relative_to(ROOT))))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    b = sub.add_parser("advance")
    b.add_argument("--run", required=True)
    b.add_argument("--budget-min", type=float, default=0.0)
    c = sub.add_parser("decide")
    c.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "advance": phase_advance, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
