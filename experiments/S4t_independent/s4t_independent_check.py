"""Independent check of S4t (checks R2t and R3t of experiments/S4t_protocol.md).

Written from the S4t plan and protocol and the S4q file formats only. It does not import or read the S4t code; it
reads the raw S4q space files, recomputes the PCM term and the errors e' = sqrt(e^2 + T_enc^2) itself, and checks
every decided selection of an S4t run against them.

R2t  (a) T_enc for every ordered temperature pair and both level counts (15 levels: W14, 16 levels: W15), with the
         mean of (G/dG)^2 from the numerical level set checked against a closed form;
     (b) 500 (row, pair, column) samples drawn with a fixed seed over all combos, all nine ordered pairs and the group
         columns: e' computed directly and from a per-level construction must agree within 1e-12 relative at every
         sigma of the plan grid.
R3t  every decided U, M and Mplus (Monte Carlo rule and model-only) at every sigma: max e' over the scenario's error
     pairs <= limit (1 + 1e-9), model clipping max over the scenario's programming points <= the family's cutoff
     (model-only: <= the clipping limit 0.05), and the recomputed max e'/limit equal to the stored binding value
     within 1e-9 relative.

Usage: python experiments/S4t_independent/s4t_independent_check.py [results/S4t_<stamp>]
(without an argument: the newest non-smoke S4t run)
"""
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TEMPS = (-40, 27, 85)
TOL_R2 = 1e-12
TOL_R3 = 1e-9
N_SAMPLES = 500
SEED = 20261210


# --------------------------------------------------------------------------------------------- configuration
def load_plan():
    tcfg = json.loads((ROOT / "experiments" / "S4t_config.json").read_text())
    qcfg = json.loads((ROOT / "experiments" / "S4q_config.json").read_text())
    guards = json.loads((ROOT / "experiments" / "S4_config.json").read_text())["cell_model"]["guards"]
    guards = {k: float(v) for k, v in guards.items() if isinstance(v, (int, float))}
    return tcfg, qcfg, guards


# --------------------------------------------------------------------------------------------- the PCM term
def levels_g_over_dg(n_levels: int, window) -> np.ndarray:
    """G/dG at the n encoded levels, theta = j/15 (j = 0 .. n-1), G = G_lo + dG theta."""
    g_lo, g_hi = window
    dg = g_hi - g_lo
    theta = np.arange(n_levels) / 15.0
    return (g_lo + dg * theta) / dg


def mean_sq_closed(n_levels: int, window) -> float:
    """mean over j = 0 .. n-1 of ((G_lo + dG j/15) / dG)^2 from the sums of j and j^2."""
    g_lo, g_hi = window
    dg = g_hi - g_lo
    a, b = g_lo / dg, 1.0 / 15.0
    m1 = (n_levels - 1) / 2.0
    m2 = (n_levels - 1) * (2 * n_levels - 1) / 6.0
    return a * a + 2 * a * b * m1 + b * b * m2


def sigma_zeta(sigma_mev: float, t_p: int, t_r: int, k: float, off: float) -> float:
    if t_p == t_r:
        return 0.0
    return (sigma_mev * 1e-3 / k) * abs(1.0 / (t_r + off) - 1.0 / (t_p + off))


def t_enc(sigma_mev, t_p, t_r, n_levels, pc) -> float:
    """T_enc = 15 sigma_zeta rms_levels(G/dG), in LSB."""
    sz = sigma_zeta(sigma_mev, t_p, t_r, pc["k_eV_per_K"], pc["kelvin_offset"])
    return 15.0 * sz * math.sqrt(mean_sq_closed(n_levels, pc["window_uS"]))


def e_prime_direct(e, sigma_mev, t_p, t_r, n_levels, pc) -> float:
    t = t_enc(sigma_mev, t_p, t_r, n_levels, pc)
    return math.sqrt(e * e + t * t)


def e_prime_per_level(e, sigma_mev, t_p, t_r, n_levels, pc) -> float:
    """Per level the term (G/dG)^2 sigma_zeta^2 (x units); rms over levels, to LSB, in quadrature with e."""
    sz = sigma_zeta(sigma_mev, t_p, t_r, pc["k_eV_per_K"], pc["kelvin_offset"])
    terms = levels_g_over_dg(n_levels, pc["window_uS"]) ** 2 * sz * sz
    t_lsb = 15.0 * math.sqrt(float(np.mean(terms)))
    return math.sqrt(e * e + t_lsb * t_lsb)


# --------------------------------------------------------------------------------------------- groups
def group_info(name: str, guards_unused=None):
    """(column, clipping column, number of levels, target LSB) of an S4q group name."""
    enc, read, r = name.split("|")
    if enc == "W14":
        col = "e14" if read == "linear" else "e14_nl"
        return col, "c14", 15, float(r)
    col = "e15" if read == "linear" else f"e15|{read}"
    return col, "c15", 16, float(r)


# --------------------------------------------------------------------------------------------- raw S4q spaces
class RawSpaces:
    """Columns of the raw S4q space files: iso[tag][col] and pair[(tagP, tagR)][col] as arrays (NaN = no record)."""

    def __init__(self, run: Path):
        self.plan = json.loads((run / "plan.json").read_text())
        self.keys = None
        self.iso, self.pair = {}, {}
        self.temp_of = {}          # tag -> (combo, temperature)
        self.tag = {}              # (combo, temperature) -> tag
        self.cols = None
        for combo in self.plan["combos"]:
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
            if self.cols is None:
                rec = next(x for recs in d["iso"].values() if recs for x in recs if x)
                self.cols = ["e15", "e14", "e14_nl"] + sorted(c for c in rec if c.startswith("e15|"))
            n = len(self.keys)
            for t, recs in d["iso"].items():
                self.iso[tags[int(t)]] = self._arrays(recs, n, self.cols + ["c14", "c15"])
            for pk, recs in d["pairs"].items():
                tp, tr = (int(x) for x in pk.split(">"))
                self.pair[(tags[tp], tags[tr])] = self._arrays(recs, n, self.cols)
        self.index = {k: i for i, k in enumerate(self.keys)}
        self.combos = self.plan["combos"]

    @staticmethod
    def _arrays(recs, n, cols):
        if recs is None:
            return {c: np.full(n, np.nan) for c in cols}
        out = {}
        for c in cols:
            out[c] = np.array([np.nan if r is None or r.get(c) is None else float(r[c]) for r in recs])
        return out

    def err(self, tp: str, tr: str, col: str) -> np.ndarray:
        return self.iso[tp][col] if tp == tr else self.pair[(tp, tr)][col]

    def scenario(self, scn: str):
        """(error pairs [(tagP, tagR)], clipping points) of scenario C or G."""
        errs, clips = [], []
        for c in self.combos:
            tg = {t: self.tag[(c, t)] for t in TEMPS}
            if scn == "C":
                errs += [(tg[27], tg[t]) for t in TEMPS]
                clips.append(tg[27])
            elif scn == "G":
                errs += [(tg[a], tg[b]) for a in TEMPS for b in TEMPS]
                clips += [tg[t] for t in TEMPS]
            else:
                raise ValueError(scn)
        return errs, clips


# --------------------------------------------------------------------------------------------- R2t
def check_r2t(sp: RawSpaces, pc: dict):
    grid = [float(s) for s in pc["sigma_Ea_meV"]]
    win = pc["window_uS"]
    # (a) table at 1 meV and closed-form check of the level mean
    table, closed_ok, closed_dev = [], True, {}
    for n in (15, 16):
        num = float(np.mean(levels_g_over_dg(n, win) ** 2))
        cf = mean_sq_closed(n, win)
        # a second closed form: mean of (2.5 + 20 j/15)^2 / 400 written out in uS
        cf2 = sum((2.5 + 20.0 * j / 15.0) ** 2 for j in range(n)) / n / 400.0
        dev = max(abs(num - cf), abs(num - cf2)) / cf
        closed_dev[str(n)] = dev
        closed_ok &= dev <= TOL_R2
    for tp in TEMPS:
        for tr in TEMPS:
            row = {"pair": f"{tp}>{tr}"}
            for n in (15, 16):
                t1 = t_enc(1.0, tp, tr, n, pc)
                sz = sigma_zeta(1.0, tp, tr, pc["k_eV_per_K"], pc["kelvin_offset"])
                t_num = 15.0 * sz * math.sqrt(float(np.mean(levels_g_over_dg(n, win) ** 2)))
                row[f"T_per_meV_{n}lv"] = t1
                row[f"rel_dev_numeric_{n}lv"] = abs(t1 - t_num) / t1 if t1 else abs(t_num)
            table.append(row)
    tenc_ok = all(r[f"rel_dev_numeric_{n}lv"] <= TOL_R2 for r in table for n in (15, 16))
    same_zero = all(r[f"T_per_meV_{n}lv"] == 0.0 for r in table for n in (15, 16)
                    if r["pair"].split(">")[0] == r["pair"].split(">")[1])

    # comparison with the plan's analytic numbers (reported; rounded in the plan)
    pred = pc.get("_predictions", {})
    lsb = {"C_W14": t_enc(1.0, 27, -40, 15, pc), "C_W15": t_enc(1.0, 27, -40, 16, pc),
           "G_W14": t_enc(1.0, -40, 85, 15, pc), "G_W15": t_enc(1.0, -40, 85, 16, pc)}
    plan_cmp = {k: {"recomputed": v, "plan": pred.get("LSB_per_meV", {}).get(k)} for k, v in lsb.items()}
    crit = {}
    for key, p in pred.get("sigma_crit_meV_M_g1", {}).items():
        scn, enc, r = key.split("_")
        crit[key] = {"M_recomputed": float(r) / lsb[f"{scn}_{enc}"], "M_plan": p,
                     "U_recomputed": 1.10 * float(r) / lsb[f"{scn}_{enc}"],
                     "U_plan": pred.get("sigma_crit_meV_U", {}).get(key)}
    plan_match = all(abs(v["recomputed"] - v["plan"]) <= 5e-4 for v in plan_cmp.values() if v["plan"] is not None) \
        and all(abs(v["M_recomputed"] - v["M_plan"]) <= 5e-3 and abs(v["U_recomputed"] - v["U_plan"]) <= 5e-3
                for v in crit.values())

    # (b) samples
    rng = np.random.default_rng(SEED)
    pairs9 = [(a, b) for a in TEMPS for b in TEMPS]
    n_rows = len(sp.keys)
    samples, draws = [], 0
    while len(samples) < N_SAMPLES:
        draws += 1
        c = sp.combos[int(rng.integers(len(sp.combos)))]
        tp, tr = pairs9[int(rng.integers(9))]
        col = sp.cols[int(rng.integers(len(sp.cols)))]
        i = int(rng.integers(n_rows))
        e = float(sp.err(sp.tag[(c, tp)], sp.tag[(c, tr)], col)[i])
        if not math.isfinite(e):
            continue
        samples.append((c, tp, tr, col, i, e))
    max_rel, worst = 0.0, None
    n_cmp = 0
    for c, tp, tr, col, i, e in samples:
        n = 15 if col.startswith("e14") else 16
        for s in grid:
            a = e_prime_direct(e, s, tp, tr, n, pc)
            b = e_prime_per_level(e, s, tp, tr, n, pc)
            rel = abs(a - b) / max(abs(a), 1e-300)
            n_cmp += 1
            if s == 0.0 or tp == tr:
                rel = max(rel, abs(a - e) / max(abs(e), 1e-300))   # no term at sigma 0 or at the same temperature
            if rel > max_rel:
                max_rel, worst = rel, {"combo": c, "pair": f"{tp}>{tr}", "col": col, "row": sp.keys[i],
                                       "sigma": s, "direct": a, "per_level": b}
    n_diff = sum(1 for x in samples if x[1] != x[2])
    ok = bool(closed_ok and tenc_ok and same_zero and max_rel <= TOL_R2)
    return {"pass": ok, "closed_form_rel_dev": closed_dev, "T_enc_table_per_meV": table,
            "T_enc_numeric_vs_closed_ok": tenc_ok, "zero_at_same_temperature": same_zero,
            "plan_LSB_per_meV": plan_cmp, "plan_sigma_crit": crit, "plan_numbers_match_rounding": plan_match,
            "samples": len(samples), "draws": draws, "samples_with_different_temperatures": n_diff,
            "sigmas": grid, "comparisons": n_cmp, "max_rel_dev": max_rel, "worst": worst}


# --------------------------------------------------------------------------------------------- R3t
def check_r3t(sp: RawSpaces, sel: dict, pc: dict, qcfg: dict, guards: dict):
    cut = qcfg["clipping_signoff"]["cutoff"]
    clip_lim = qcfg["clipping_signoff"]["limit"]
    scen = {s: sp.scenario(s) for s in ("C", "G")}
    counts = {"selections_decided": 0, "roles_checked": 0, "roles_mc_rule": 0, "roles_model_only": 0}
    fails, notes = [], []
    max_err_rel, max_lim_rel, max_clip_rel = 0.0, 0.0, 0.0
    pair_mismatch = 0
    pcm_max_rel = 0.0
    for sg in sel["sigmas"]:
        s = float(sg["sigma_Ea_meV"])
        for x in sg["selections"]:
            if x.get("status") != "decided":
                continue
            counts["selections_decided"] += 1
            col, ccol, nlev, r = group_info(x["group"])
            errs, clips = scen[x["scenario"]]
            mo = bool(x["model_only"])
            for des in ("U", "M", "Mplus"):
                role = x.get(des)
                if role is None:
                    if des == "U":
                        fails.append({"sigma": s, "scenario": x["scenario"], "group": x["group"], "model_only": mo,
                                      "designer": des, "why": "decided without U"})
                    continue
                counts["roles_checked"] += 1
                counts["roles_model_only" if mo else "roles_mc_rule"] += 1
                ks = role["ks"]
                i = sp.index[ks]
                fam, node = ks.split("|")[0], ks.split("|")[1]
                lim = (1.10 if des == "U" else 1.0) * guards[node] * r
                tag = {"sigma": s, "scenario": x["scenario"], "group": x["group"], "model_only": mo,
                       "designer": des, "ks": ks}
                if des == "U" and fam != "U" or des == "M" and fam != "M":
                    fails.append({**tag, "why": f"family {fam} not allowed for {des}"})
                # errors at every pair of the scenario
                best, bpair = -math.inf, None
                for tp, tr in errs:
                    e = float(sp.err(tp, tr, col)[i])
                    if not math.isfinite(e):
                        best, bpair = math.inf, (tp, tr)
                        break
                    ep = e_prime_direct(e, s, sp.temp_of[tp][1], sp.temp_of[tr][1], nlev, pc)
                    if ep / lim > best:
                        best, bpair = ep / lim, (tp, tr)
                if not best <= 1.0 + TOL_R3:
                    fails.append({**tag, "why": "e' above limit", "e_over_limit": best, "pair": bpair})
                b = role.get("binding") or {}
                st = b.get("e_over_limit")
                if st is None:
                    fails.append({**tag, "why": "no stored binding e_over_limit"})
                else:
                    rel = abs(best - st) / abs(st)
                    max_err_rel = max(max_err_rel, rel)
                    if not rel <= TOL_R3:
                        fails.append({**tag, "why": "binding e_over_limit differs", "recomputed": best, "stored": st})
                    if b.get("pair") and tuple(b["pair"]) != bpair:
                        # ties between pairs (same value at two pairs) are not an error; count them
                        e_st = e_prime_direct(float(sp.err(b["pair"][0], b["pair"][1], col)[i]), s,
                                              sp.temp_of[b["pair"][0]][1], sp.temp_of[b["pair"][1]][1], nlev, pc)
                        if abs(e_st / lim - best) > TOL_R3 * best:
                            fails.append({**tag, "why": "stored binding pair is not the maximum",
                                          "stored_pair": b["pair"], "recomputed_pair": list(bpair)})
                        pair_mismatch += 1
                    if b.get("limit_lsb") is not None:
                        lr = abs(b["limit_lsb"] - lim) / lim
                        max_lim_rel = max(max_lim_rel, lr)
                        if lr > TOL_R3:
                            fails.append({**tag, "why": "limit differs", "recomputed": lim, "stored": b["limit_lsb"]})
                # PCM term at the stored binding pair (reported; field written by the main run)
                if role.get("pcm_term_lsb") is not None and b.get("pair"):
                    tp, tr = (sp.temp_of[t][1] for t in b["pair"])
                    tt = t_enc(s, tp, tr, nlev, pc)
                    d = abs(tt - role["pcm_term_lsb"]) / tt if tt else abs(role["pcm_term_lsb"])
                    pcm_max_rel = max(pcm_max_rel, d)
                    if d > TOL_R3:
                        fails.append({**tag, "why": "pcm_term_lsb differs", "recomputed": tt,
                                      "stored": role["pcm_term_lsb"]})
                # model clipping over the scenario's programming points
                cv = [float(sp.iso[tg][ccol][i]) for tg in clips]
                cmax = max(cv) if all(math.isfinite(v) for v in cv) else math.inf
                ccut = clip_lim if mo else float(cut[fam])
                if not cmax <= ccut:
                    fails.append({**tag, "why": "model clipping above cutoff", "clip_max": cmax, "cutoff": ccut})
                cst = b.get("clip_model_max", role.get("clip_model_max"))
                if cst is not None:
                    cr = abs(cmax - cst) / max(abs(cst), 1e-300)
                    max_clip_rel = max(max_clip_rel, cr)
                    if cr > TOL_R3:
                        fails.append({**tag, "why": "clip_model_max differs", "recomputed": cmax, "stored": cst})
    if pair_mismatch:
        notes.append(f"{pair_mismatch} stored binding pairs differ from the recomputed argmax at equal value (ties)")
    return {"pass": not fails and counts["roles_checked"] > 0, "counts": counts, "failures": fails[:200],
            "n_failures": len(fails), "max_rel_dev_e_over_limit": max_err_rel, "max_rel_dev_limit": max_lim_rel,
            "max_rel_dev_clip_model_max": max_clip_rel, "max_rel_dev_pcm_term": pcm_max_rel, "notes": notes,
            "per_sigma": [{"sigma_Ea_meV": sg["sigma_Ea_meV"], "status": sg.get("status"),
                           "decided": sum(1 for x in sg["selections"] if x.get("status") == "decided"),
                           "selections": len(sg["selections"])} for sg in sel["sigmas"]]}


# --------------------------------------------------------------------------------------------- main
def newest_run() -> Path:
    runs = sorted(p for p in (ROOT / "results").glob("S4t_2026*_*") if p.is_dir() and "_smoke" not in p.name)
    if not runs:
        raise SystemExit("no S4t run found")
    return runs[-1]


def main() -> int:
    run = Path(sys.argv[1]) if len(sys.argv) > 1 else newest_run()
    if not run.is_absolute():
        run = ROOT / run
    tcfg, qcfg, guards = load_plan()
    pc = dict(tcfg["pcm_temperature"])
    pc["_predictions"] = tcfg["predictions"]
    sel = json.loads((run / "selections.json").read_text())
    sp = RawSpaces(ROOT / tcfg["reuse"]["s4q_run"])

    r2 = check_r2t(sp, pc)
    r3 = check_r3t(sp, sel, pc, qcfg, guards)

    print(f"S4t independent check of {run.name}")
    print("R2t (a): T_enc per meV (LSB)")
    print("  pair        15 levels   16 levels")
    for row in r2["T_enc_table_per_meV"]:
        print(f"  {row['pair']:<10}  {row['T_per_meV_15lv']:.6f}    {row['T_per_meV_16lv']:.6f}")
    print(f"  closed-form level mean rel. dev.: {r2['closed_form_rel_dev']}")
    for k, v in r2["plan_LSB_per_meV"].items():
        print(f"  {k}: {v['recomputed']:.5f} LSB/meV (plan {v['plan']})")
    for k, v in r2["plan_sigma_crit"].items():
        print(f"  sigma_crit {k}: M {v['M_recomputed']:.3f} (plan {v['M_plan']}), "
              f"U {v['U_recomputed']:.3f} (plan {v['U_plan']})")
    print(f"R2t (b): {r2['samples']} samples ({r2['samples_with_different_temperatures']} at different temperatures), "
          f"{r2['comparisons']} comparisons, max rel. dev. {r2['max_rel_dev']:.3e}")
    print(f"R2t: {'PASS' if r2['pass'] else 'FAIL'}")
    c = r3["counts"]
    print(f"R3t: {c['selections_decided']} decided selections, {c['roles_checked']} roles "
          f"({c['roles_mc_rule']} Monte Carlo rule, {c['roles_model_only']} model-only); "
          f"max rel. dev. e/limit {r3['max_rel_dev_e_over_limit']:.2e}, limit {r3['max_rel_dev_limit']:.2e}, "
          f"clipping {r3['max_rel_dev_clip_model_max']:.2e}, PCM term {r3['max_rel_dev_pcm_term']:.2e}")
    for n in r3["notes"]:
        print(f"  note: {n}")
    for f in r3["failures"][:20]:
        print(f"  FAIL: {f}")
    print(f"R3t: {'PASS' if r3['pass'] else 'FAIL'} ({r3['n_failures']} failures)")

    out = {"run": run.name, "R2t": r2["pass"], "R3t": r3["pass"], "R2t_details": r2, "R3t_details": r3,
           "script": "experiments/S4t_independent/s4t_independent_check.py", "seed": SEED}
    (run / "independent_check.json").write_text(json.dumps(out, indent=1, default=float))
    return 0 if r2["pass"] and r3["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
