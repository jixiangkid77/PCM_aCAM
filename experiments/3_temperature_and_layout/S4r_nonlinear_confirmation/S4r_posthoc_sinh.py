"""S4r after the run: the nonlinear-read cells evaluated on their device pools with the PCM read of their own group.

S4r tested the cells of the nonlinear-read groups with linear-PCM pools, on the grounds that the input-remap error does
not depend on the PCM read (E3a). That holds when programming and read happen at one point. With threshold verify at P
and the read at R, the PCM voltage at the switching point moves from D - delta_P to D - delta_R, and the read current
scales by s(D - delta_R) / s(D - delta_P) instead of (D - delta_R) / (D - delta_P) (S4q Record, implementation notes).

This script repeats the S4r evaluation with the sinh read of E3a, s(V) = V0 sinh(V / V0), V0 = V0_ref (G / 12.5 uS)^beta
at the level's target conductance, using the repository's own programming and read functions:
    linear verify at D - delta_P gives G_lin;  amplitude A = G_lin (D - delta_P) / s(D - delta_P);
    clipping on the chord conductance A s(D) / D > G_max (clipped bounds programmed to G_max);
    read current a A s(D - delta_R), passed to the read as the conductance a A s(D - delta_R) / (D - delta_R).
With P = R this equals the linear evaluation. Every cell of S4r (both rounds) and the three cells that S4q had covered
are evaluated for each read of their roles.

A U or M role that exceeds its limit under its own read, and that the frozen follow-up has not already replaced, gets
the S4r follow-up selection (SelectorR, resolve; energies stored here, no Monte Carlo). Its new cells are built as
2000-instance pools at their binding pairs (S4q pool builder) in <out>/pools and evaluated in the same way. Post hoc;
not part of the frozen decisions.

Usage (from the repository root):
    python3 experiments/S4r_posthoc_sinh.py --run results/S4r_20261204_1636 --out results/S4r_20261204_1636/posthoc_sinh
"""
import argparse
import json
import re
import shutil
import sys
import zlib
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "src"))

import S4r_nlconfirm as R  # noqa: E402
import S4q_noniso as Q  # noqa: E402

N, P = Q.N, Q.P
E4 = N.E4
G_REF = 12.5
READ_W14 = (1.0, 0.0)


def read_of(group: str):
    rd = group.split("|")[1]
    if rd == "nonlinear":
        return READ_W14
    m = re.fullmatch(r"v([0-9.]+)_b([+-][0-9.]+)", rd)
    return float(m.group(1)), float(m.group(2))


def s_of(v, v0):
    return v0 * np.sinh(v / v0)


def levels(inst_p, inst_r, cfg_c, n, a, read):
    """Per type (errors[16, n] in LSB, clipped[16, n]); read None = linear PCM (the S4r evaluation)."""
    cm_p = E4.CellModel(inst_p, cfg_c, P.DESIGN, "6T2M")
    cm_r = E4.CellModel(inst_r, cfg_c, P.DESIGN, "6T2M")
    idx = np.arange(1, n + 1)
    d = cm_p.d_v
    out = {}
    for kd, t in enumerate(P.TYPES):
        e = np.empty((16, n))
        cl = np.empty((16, n), dtype=bool)
        kind = np.full(n, kd)
        dp = cm_p.pool[kd].v_sp[idx] - cm_p.v_sp_nom[kd]
        dr = cm_r.pool[kd].v_sp[idx] - cm_r.v_sp_nom[kd]
        for lev in range(16):
            theta = np.full(n, lev / 15.0)
            if read is None:
                g_t, c_ = cm_p.targets(theta, kind, idx)
                g_now = a * g_t
            else:
                v0 = read[0] * ((cm_p.g_lo + lev / 15.0 * (cm_p.g_hi - cm_p.g_lo)) / G_REF) ** read[1]
                v_t = E4.map_voltage(cm_p.map_curve, theta, 1.0, d, cm_p.g_lo, cm_p.g_hi)
                with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                    g_lin = cm_p.pool[kd].i_at(idx, v_t) / (d - dp) * 1e6
                    amp = g_lin * (d - dp) / s_of(d - dp, v0)
                    g_ch = amp * s_of(d, v0) / d
                    c_ = (g_ch > cm_p.g_max) | ~np.isfinite(g_ch)
                    amp = np.clip(np.where(np.isfinite(g_ch), g_ch, cm_p.g_max), 0.0, cm_p.g_max) * d / s_of(d, v0)
                    g_now = a * amp * s_of(d - dr, v0) / (d - dr)
            e[lev] = P.LSB * (cm_r.theta_eff(g_now, kind, idx, "dac_remap", a) - theta)
            cl[lev] = c_
        out[t] = (e, cl)
    return out


def evaluate(ks, pair, pools_dir_p, pools_dir_r, roles, n, ctx, boot_above=0.99):
    cfg4, e3b = ctx["cfg4"], ctx["e3b"]
    key = Q.parse_ks(ks)
    fam, node, d, k, inv, w, l = key
    assert node == "dac_remap", ks
    hw = (k, inv, w, l)
    inst_p = N.load_pools(pools_dir_p / f"{N.hw_name(hw)}@{pair[0]}.npz")
    inst_r = N.load_pools(pools_dir_r / f"{N.hw_name(hw)}@{pair[1]}.npz")
    cfg_c = N.cell_cfg_of(cfg4, e3b, key, n)
    a = ctx["a"]
    rows = []
    cache = {}
    for ro in roles:
        enc = ro["group"].split("|")[0]
        top = Q.TOP[enc]
        rd = read_of(ro["group"])
        lim = ro["limit"]
        for name, read in (("linear", None), ("sinh", rd)):
            if (name, read) not in cache:
                cache[(name, read)] = levels(inst_p, inst_r, cfg_c, n, a, read)
            lv = cache[(name, read)]
            sm = P.summarize(lv, top)
            rec = {"e_sys_over_limit": sm["e_sys"] / lim, "enc": sm["enc"]}
            if name == "sinh" and sm["e_sys"] / lim > boot_above:
                b = P.summarize(lv, top, 2000, [20261208, zlib.crc32(ks.encode()), top])["bootstrap95"]["e_sys"]
                rec["boot95_over_limit"] = [v / lim for v in b]
            ro[name] = rec
        ro["read"] = list(rd)
        ro["rel_change"] = ro["sinh"]["e_sys_over_limit"] / ro["linear"]["e_sys_over_limit"] - 1.0
        rows.append(ro)
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    run, out = ROOT / args.run, ROOT / args.out
    (out / "pools").mkdir(parents=True, exist_ok=True)
    if not (out / "energy.json").exists() and (run / "energy.json").exists():
        shutil.copy(run / "energy.json", out / "energy.json")
    lines = []

    def log(msg):
        lines.append(str(msg))
        print(msg, flush=True)

    cfg = R.load_cfg()
    qrun = R.qrun_of(cfg)
    qcfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = Q.load_all()
    ctx = {"cfg4": cfg4, "e3b": e3b,
           "a": E4.a_uniform(float(cfg4["times_inference_s"]["1y"]), cfg4["pcm_model"]["t0"])}
    n = cfg["confirmation"]["n_instances"]
    cres = json.loads((run / "confirm_result.json").read_text())
    stored = {}
    for rnd in cres["rounds"]:
        for r_ in rnd["rows"]:
            stored[(rnd["round"], r_["scenario"], r_["group"], r_["designer"])] = r_["e_sys_over_limit"]
    cells = []
    for rnd in cres["rounds"]:
        for c in rnd["cells"]:
            cells.append(("S4r", rnd["round"], c, run / "pools", run / "pools"))
    for c in cres["round0_covered_by_s4q"]:
        qc = json.loads((qrun / "confirm" / f"{c['scenario']}__{c['ks'].replace('|', '_').replace('/', 'x')}.json")
                        .read_text())
        cells.append(("S4q", None, dict(c, pair=qc["pair"]), qrun / "pools", qrun / "pools"))
    res = {"note": "post hoc; not part of the frozen S4r decisions", "rows": [], "followups": {}}
    for src, rnd, c, pp, pr in cells:
        roles = []
        for ro in c["roles"]:
            if ro["designer"] == "Mplus":
                continue
            roles.append({"source": src, "round": rnd, "scenario": c["scenario"], "ks": c["ks"], "pair": c["pair"],
                          "group": ro["group"], "designer": ro["designer"], "limit": ro["binding"]["limit_lsb"]})
        rows = evaluate(c["ks"], c["pair"], pp, pr, roles, n, ctx)
        for r_ in rows:
            if src == "S4r":
                s0 = stored[(rnd, r_["scenario"], r_["group"], r_["designer"])]
                assert abs(s0 - r_["linear"]["e_sys_over_limit"]) < 1e-9, (r_, s0)
            log(f"{src} r{rnd} {r_['scenario']} {r_['group']} {r_['designer']} {r_['ks']}: linear "
                f"{r_['linear']['e_sys_over_limit']:.4f}, own read {r_['sinh']['e_sys_over_limit']:.4f} "
                f"({100 * r_['rel_change']:+.3f} %)")
        res["rows"] += rows
    # roles that exceed under their own read and were not replaced by the frozen follow-up
    replaced = {(k_.split("|", 1)[0], k_.split("|", 1)[1]) for k_ in cres["followups"]}
    new_fail = [r_ for r_ in res["rows"] if r_["sinh"]["e_sys_over_limit"] > 1.0 and r_["round"] == 0
                and (r_["scenario"], r_["group"]) not in replaced]
    qcfg_, qplan, sp, store, sel, groups = R.models_and_sel(cfg, out)
    for r_ in new_fail:
        scn, gname, des = r_["scenario"], r_["group"], r_["designer"]
        g = groups[gname]
        sel.excl = {(scn, gname, des): {sp.index[Q.parse_ks(r_["ks"])]}}
        x = R.resolve(sel, store, sp, qplan, scn, g, 1, {"max_energy_rows": 300, "max_mc_cellpoints": 0}, log)
        fu = {"excluded": {des: r_["ks"]}, **{k_: v for k_, v in x.items() if not k_.startswith("need_")}}
        log(f"follow-up {scn} {gname} ({des} {r_['ks']} excluded): status {x['status']}, ratio {x.get('ratio_M')}")
        if x["status"] == "decided" and x.get("M"):
            new = x[des]
            b = Q.binding(sel, scn, g, new["ks"], 1.10 if des == "U" else 1.0)
            fam, node, d, k, inv, w, l = Q.parse_ks(new["ks"])
            jobs = [{"run": str(out), "hw": [k, inv, w, l], "tag": tg, "n": n} for tg in b["pair"]]
            Q.run_pool(Q.pool_job, jobs, args.workers,
                       lambda p_: log(f"pool {N.hw_name(tuple(p_['hw']))}@{p_['tag']}: nominal check "
                                      f"{p_['R1q']['pass']} ({p_['elapsed_s']} s)"))
            roles = [{"source": "post hoc", "round": "follow-up", "scenario": scn, "ks": new["ks"],
                      "pair": b["pair"], "group": gname, "designer": des, "limit": b["limit_lsb"],
                      "model_e_over_limit": b["e_over_limit"]}]
            fu["new_cell_rows"] = evaluate(new["ks"], b["pair"], out / "pools", out / "pools", roles, n, ctx, 0.0)
            for rr in fu["new_cell_rows"]:
                log(f"  new {des} {new['ks']} {b['pair']}: model {b['e_over_limit']:.4f}, linear "
                    f"{rr['linear']['e_sys_over_limit']:.4f}, own read {rr['sinh']['e_sys_over_limit']:.4f} "
                    f"(95 % {rr['sinh']['boot95_over_limit'][0]:.4f}-{rr['sinh']['boot95_over_limit'][1]:.4f})")
        res["followups"][f"{scn}|{gname}|{des}"] = fu
    ch = [r_["rel_change"] for r_ in res["rows"]]
    res["summary"] = {"roles": len(res["rows"]), "rel_change_min": min(ch), "rel_change_max": max(ch),
                      "exceed_own_read": [(r_["scenario"], r_["group"], r_["designer"], r_["round"],
                                           r_["sinh"]["e_sys_over_limit"]) for r_ in res["rows"]
                                          if r_["sinh"]["e_sys_over_limit"] > 1.0]}
    log(f"summary: {res['summary']}")
    (out / "sinh.json").write_text(json.dumps(res, indent=1, default=float))
    (out / "sinh.log").write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
