"""S5r: forest accuracy with the match-line leakage in the sensing (protocol: experiments/S5r_protocol.md).

S5j, S5o and S5q count bound violations only (ideal sensing). Here the cells of the chosen pairs of S5p (both forms)
and of the final S5i run are evaluated at the three conditions of the leakage condition of S5p, with these arms on
the same draws: `is`, the S5j reading (a row matches if no bound is violated); `xt`, the E4 sum rule (the matches of
`is` whose leakage adds up to the sensing threshold are removed); `xt_nu`, the rule with every analog upper bound at
w0; and `xt` with a scaled threshold. The leakage of a matched bound is the current of its pull-down at the divider
node, solved per instance at the read point, over the current at V_sw.

The programming at P, the PCM state and the input-referred bounds at R are those of S5j (functions imported
unchanged). The read-point instruments come from S5r_instrument.py.

    python experiments/S5r_row_leakage.py init [--smoke]                         # prints results/S5r_<stamp>
    python experiments/S5r_row_leakage.py run --run results/S5r_<stamp> --budget-min 70     # repeat until done
    python experiments/S5r_row_leakage.py decide --run results/S5r_<stamp>
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S5j_system as J  # noqa: E402
sys.argv = _ARGV

from pcm_acam.row_model import BranchState, Surface, crosstalk_match, map_voltage, violation_match  # noqa: E402
from pcm_acam.ml_transient import MLSpec, header, run_meas, tran_card  # noqa: E402
from pcm_acam.spice_iv import mm_string  # noqa: E402

N, E4, E5, Q = J.N, J.E4, J.E5, J.Q
s4 = N.s4
LSB, TYPES, DESIGN, X_DIGITAL = N.LSB, N.TYPES, N.DESIGN, N.X_DIGITAL


# ----------------------------------------------------------------------------------------------- leakage of a bound
def solve_nodes_sinh(surf: Surface, pool, idx: np.ndarray, amp: np.ndarray, v0: np.ndarray, v_sl: np.ndarray,
                     v_dl: np.ndarray, iters: int = 32) -> np.ndarray:
    """As row_model.solve_nodes, with the PCM current amp s(V_SL - V) (A), s(V) = V0 sinh(V / V0) (S4r, S5j)."""
    v_sp = pool.v_sp[idx]
    i1 = pool.i_at(idx, v_dl)
    vge = surf.gate_for_current(i1, v_sp, iters)
    i_ref = surf.current(vge, v_sp)
    v_sl = np.broadcast_to(np.asarray(v_sl, float), amp.shape)
    lo = np.zeros(amp.shape)
    hi = np.array(v_sl, float)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        pos = amp * J.SH.s_of(v_sl - mid, v0) - i1 * surf.current(vge, mid) / i_ref > 0
        lo = np.where(pos, mid, lo)
        hi = np.where(pos, hi, mid)
    return 0.5 * (lo + hi)


class Leak:
    """Leakage of the bounds of one kind (lower or upper) of a forest at the read point: linear PCM (E4 BranchState)
    or the sinh read; a digital bound (level above the top of the encoding) leaks w0."""

    def __init__(self, st: BranchState, digital: np.ndarray, w0: float, amp: Optional[np.ndarray] = None,
                 v0: Optional[np.ndarray] = None):
        self.st, self.digital, self.w0, self.amp, self.v0 = st, digital, w0, amp, v0

    def leak(self, k: np.ndarray, xv: np.ndarray, u: np.ndarray) -> np.ndarray:
        w = np.full(k.shape, self.w0)
        a = ~self.digital[k]
        if not a.any():
            return w
        if self.amp is None:
            w[a] = self.st.leak(k[a], xv[a], u[a])
            return w
        st, kk, xa, ua = self.st, k[a], xv[a], u[a]
        wa = np.empty(kk.shape)
        near = ua < st.u_cut
        if near.any():
            kn = kk[near]
            idx = st.idx[kn]
            v_dl = map_voltage(st.map_curve, xa[near], st.map_factor, st.d_v, st.g_lo, st.g_hi)
            node = solve_nodes_sinh(st.surf, st.pool, idx, self.amp[kn], self.v0[kn], np.full(kn.shape, st.v_sl), v_dl)
            wa[near] = st.chain.w(idx, st.chain.gate(idx, node))
        if (~near).any():
            wa[~near] = st.chain.w(st.idx[kk[~near]], np.zeros(int((~near).sum())))
        w[a] = wa
        return w


def leak_states(cm_r, g_now: np.ndarray, theta: np.ndarray, idx: np.ndarray, node: str, a_hat: float, read,
                analog: np.ndarray) -> Tuple[Leak, Leak, float]:
    """Leakage of the lower and the upper bounds of a forest at the read point (cell model of R), and w0."""
    lo, up = cm_r.branch_states(g_now, idx, node, a_hat)
    w0 = float(cm_r.chain[0].w0())
    amp = v0 = None
    if read is not None:
        d = cm_r.d_v
        v0 = J.v0_of(cm_r, theta, read)
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            amp = g_now * d / J.SH.s_of(d, v0) * 1e-6
    return Leak(lo, ~analog, w0, amp, v0), Leak(up, ~analog, w0, amp, v0), w0


def upper_off(s: np.ndarray, pair: np.ndarray, kk: np.ndarray, ww: np.ndarray, cons_kind: np.ndarray,
              analog: np.ndarray, w0: float) -> np.ndarray:
    """The leakage sums with every analog upper bound at w0."""
    up_ = (cons_kind[kk] == 1) & analog[kk]
    return s - np.bincount(pair[up_], weights=ww[up_] - w0, minlength=s.size)


def predict_match(b: dict, match: np.ndarray) -> np.ndarray:
    """S5j predict on a given match matrix (the same vote)."""
    score = match.astype(float) @ b["rows"].row_value
    return np.where(score.max(axis=1) > 0, b["classes"][score.argmax(axis=1)], -1)


# ----------------------------------------------------------------------------------------------- one condition
def evaluate(ctx: dict, cm_p, cm_r, units: List[tuple], top: int, node: str, read, n: int, times: List[str],
             noises: List[str], replicas: Optional[int], temps: Tuple[float, float],
             factors: Optional[Dict[str, float]] = None) -> dict:
    """Counts of correct and changed predictions of the arms for every unit, time and PCM setting; matches removed
    by the leakage; the largest leakage sum of a matched row. factors: further arms, as `xt` with the sensing
    threshold times a factor."""
    factors = factors or {}
    cfg4 = ctx["cfg4"]
    p, rep = E5.pcm_setup(cfg4)
    tl = list(cfg4["times_inference_s"])
    shape = (len(units), len(times), len(noises))
    res = {a: {"correct": np.zeros(shape, np.int64), "changed": np.zeros(shape, np.int64)}
           for a in ("is", "xt", "xt_nu") + tuple(factors)}
    matched, removed, removed_nu = (np.zeros(shape, np.int64) for _ in range(3))
    s_max = np.zeros(shape)
    a_hat_all = np.zeros(shape)
    n_test, c_ref, refs = [], [], {}
    for iu, (ds, split, seed) in enumerate(units):
        b = N.bundle(ds, split, cfg4["bits"])
        theta, kind, rows, x = b["theta"], b["kind"], b["rows"], b["x"]
        analog = np.round(theta * 15).astype(int) <= top
        if (ds, split) not in refs:
            refs[(ds, split)] = J.predict(b, np.where(analog, theta, X_DIGITAL))
        pred_ref = refs[(ds, split)]
        n_test.append(int(b["y"].size))
        c_ref.append(int(np.sum(pred_ref == b["y"])))
        draws, idx = J.unit_draws(ctx, ds, split, seed, theta.size, n, replicas)
        g_t, _clipped = J.program(cm_p, theta, kind, idx, read)
        for it, tlab in enumerate(times):
            t_idx, t_inf = tl.index(tlab), float(cfg4["times_inference_s"][tlab])
            for js, noise in enumerate(noises):
                g_now, a_hat = J.pcm_state(g_t, draws, noise, t_idx, t_inf, p, rep, temps)
                a_hat_all[iu, it, js] = a_hat
                th = np.where(analog, J.read_x(cm_r, g_now, theta, kind, idx, node, a_hat, read), X_DIGITAL)
                m_v = violation_match(x, rows, th)
                lo, up, w0 = leak_states(cm_r, g_now, theta, idx, node, a_hat, read, analog)
                m_x, s, (n_idx, r_idx), (pair, kk, ww) = crosstalk_match(x, rows, th, m_v, lo, up, x.shape[1], w0)
                thr = 1.0 + (2 * x.shape[1] - 1) * w0
                # xt_nu: the analog upper bounds weigh w0 (no leakage through the inverter-driven pull-downs)
                s_nu = upper_off(s, pair, kk, ww, rows.cons_kind, analog, w0)
                arms = [("is", m_v), ("xt", m_x)]
                for arm, fail in [("xt_nu", s_nu >= thr)] + [(a_, s >= f * thr) for a_, f in factors.items()]:
                    m_f = m_v.copy()
                    m_f[n_idx[fail], r_idx[fail]] = False
                    arms.append((arm, m_f))
                    if arm == "xt_nu":
                        removed_nu[iu, it, js] = int(fail.sum())
                for arm, m in arms:
                    pred = predict_match(b, m)
                    res[arm]["correct"][iu, it, js] = int(np.sum(pred == b["y"]))
                    res[arm]["changed"][iu, it, js] = int(np.sum(pred != pred_ref))
                matched[iu, it, js] = int(m_v.sum())
                removed[iu, it, js] = int(m_v.sum() - m_x.sum())
                s_max[iu, it, js] = float(np.max(s)) if s.size else 0.0
    return {"units": [list(u) for u in units], "n_test": n_test, "c_ref": c_ref,
            "correct": {a: v["correct"].tolist() for a, v in res.items()},
            "changed": {a: v["changed"].tolist() for a, v in res.items()},
            "matched": matched.tolist(), "removed": removed.tolist(), "removed_nu": removed_nu.tolist(),
            "s_max": s_max.tolist(),
            "a_hat": a_hat_all.tolist()}


def nominal_weight(cm_p, cm_r, node: str, a: float, read=None) -> float:
    """Leakage weight of the nominal instance one LSB inside both bounds (lower at j, upper at j + 2, input j + 1),
    the largest over j = 0..13, under uniform drift a with a_hat = a (R7r with the linear read)."""
    best = 0.0
    for jl in range(14):
        theta = np.array([jl / 15.0, (jl + 2) / 15.0])
        kind = np.array([0, 1])
        idx = np.array([0, 0])
        g_t, _ = J.program(cm_p, theta, kind, idx, read)
        g_now = a * g_t
        lo, up, _ = leak_states(cm_r, g_now, theta, idx, node, a, read, np.ones(2, bool))
        x = np.array([(jl + 1) / 15.0])
        u = np.array([1 / 15.0])
        w = lo.leak(np.array([0]), x, u)[0] + up.leak(np.array([1]), x, u)[0]
        best = max(best, float(w))
    return best


# ----------------------------------------------------------------------------------------------- full-row transients
def row_cases(ctx: dict, cm_p, cm_r, unit: tuple, top: int, node: str, read, n: int, tlab: str, noise: str,
              replicas: Optional[int], temps: Tuple[float, float], n_spread: int, s_range: Tuple[float, float],
              n_near: int, near: Tuple[float, float], n_upper: int, upper_part: float) -> List[dict]:
    """Violation-matched (sample, row) pairs of one forest at one time and PCM setting, with everything the circuit
    of the row needs: n_spread pairs whose leakage sum S lies in s_range, spread evenly over ln S (the choice of E4
    V1); n_near further pairs whose S over the sensing threshold lies in near, spread the same way; and n_upper
    further pairs of s_range in which the analog upper bounds hold at least upper_part of S."""
    cfg4 = ctx["cfg4"]
    p, rep = E5.pcm_setup(cfg4)
    ds, split, seed = unit
    b = N.bundle(ds, split, cfg4["bits"])
    theta, kind, rows, x = b["theta"], b["kind"], b["rows"], b["x"]
    analog = np.round(theta * 15).astype(int) <= top
    draws, idx = J.unit_draws(ctx, ds, split, seed, theta.size, n, replicas)
    g_t, _ = J.program(cm_p, theta, kind, idx, read)
    tl = list(cfg4["times_inference_s"])
    g_now, a_hat = J.pcm_state(g_t, draws, noise, tl.index(tlab), float(cfg4["times_inference_s"][tlab]), p, rep, temps)
    th = np.where(analog, J.read_x(cm_r, g_now, theta, kind, idx, node, a_hat, read), X_DIGITAL)
    m_v = violation_match(x, rows, th)
    lo, up, w0 = leak_states(cm_r, g_now, theta, idx, node, a_hat, read, analog)
    _, s, (n_idx, r_idx), (pair, kk_all, w_all) = crosstalk_match(x, rows, th, m_v, lo, up, x.shape[1], w0)
    thr = 1.0 + (2 * x.shape[1] - 1) * w0
    s_nu = upper_off(s, pair, kk_all, w_all, rows.cons_kind, analog, w0)

    def spread(sel: np.ndarray, k: int, taken: set) -> List[int]:
        sel = np.array([q for q in sel if int(q) not in taken], dtype=int)
        if sel.size == 0 or k == 0:
            return []
        order = sel[np.argsort(np.log(s[sel]), kind="stable")]
        return [int(q) for q in order[np.unique(np.round(np.linspace(0, order.size - 1, min(k, order.size))).astype(int))]]

    pick = spread(np.where((s >= s_range[0]) & (s <= s_range[1]))[0], n_spread, set())
    pick += spread(np.where((s >= near[0] * thr) & (s <= near[1] * thr))[0], n_near, set(pick))
    pick += spread(np.where((s >= s_range[0]) & (s <= s_range[1]) & (s - s_nu >= upper_part * s))[0], n_upper, set(pick))
    gdiv, d_eff, m = cm_r.node_setting(node, a_hat)
    cases = []
    for q in pick:
        bounds, digital = [], 0
        for kk, ww in zip(kk_all[pair == q], w_all[pair == q]):
            if not analog[kk]:
                digital += 1
                continue
            xv = float(x[n_idx[q], rows.cons_feat[kk]])
            kd = int(kind[kk])
            bd = {"kind": kd, "x": xv, "theta_eff": float(th[kk]), "idx": int(idx[kk]),
                  "v_dl": float(map_voltage(cm_r.map_curve, np.array([xv]), m, cm_r.d_v, cm_r.g_lo, cm_r.g_hi)[0]),
                  "w_model": float(ww)}
            if read is None:
                bd["g_us"] = float(g_now[kk] / gdiv)
            else:
                bd["amp"], bd["v0"] = float(lo.amp[kk]), float(lo.v0[kk])
            bounds.append(bd)
        cases.append({"unit": list(unit), "time": tlab, "noise": noise, "a_hat": float(a_hat), "sample": int(n_idx[q]),
                      "row": int(r_idx[q]), "S": float(s[q]), "S_nu": float(s_nu[q]), "threshold": float(thr),
                      "n_feat": int(x.shape[1]),
                      "w0": float(w0), "digital": digital, "bounds": bounds,
                      "v_sl": [cm_r.v_sp_nom[0] + d_eff, cm_r.v_sp_nom[1] + d_eff]})
    return cases


def _fet(dev: str, w: float, l: float) -> str:
    return f"sky130_fd_pr__{dev} w={w:.6g} l={l:.6g}"


def row_netlist(cfg_c: dict, lib: Path, temp: float, vdd: float, cases: List[dict], z: dict, spec, t_stop: float,
                vsw_nom: float) -> Tuple[List[str], int]:
    """Circuit 0: the reference row that defines the sense time (one nominal pull-down at V_sw,nom, the others
    off). Circuits 1..: the rows of the cases, every analog bound with its PCM (resistor, or a current source
    amp V0 sinh(V / V0)), its divider and pull-down with the mismatch of its instance, and its inverter on the
    upper branch; the other pull-downs of the row with the gate at 0 V."""
    c = cfg_c["circuit"]
    inv, pdc = c["inverter"], c["pulldown"]
    pd = _fet(pdc["device"], pdc["w_um"], pdc["l_um"])
    dv = _fet(c["divider_device"], cfg_c["designs"][0]["w_div_um"], cfg_c["designs"][0]["l_div_um"])
    n_feat = cases[0]["n_feat"]
    cml = spec.c_lumped(n_feat)
    lines = header(lib, "S5r full-row transients", temp) + [f"vdd vdd 0 {vdd:.9g}", f"vgc gc 0 {vsw_nom:.12g}",
                                                             f"cml0 ml0 0 {cml:.9g}", f"xpc ml0 gc 0 0 {pd}"]
    lines += [f"xpo0_{j} ml0 0 0 0 {pd}" for j in range(2 * n_feat - 1)]
    lines += [f".ic v(ml0)={spec.v_pre:.9g}", f".meas tran tc0 when v(ml0)={spec.v_ref:.9g} fall=1"]
    for i, cs in enumerate(cases, start=1):
        lines += [f"vsllo{i} sllo{i} 0 {cs['v_sl'][0]:.12g}", f"vslhi{i} slhi{i} 0 {cs['v_sl'][1]:.12g}",
                  f"cml{i} ml{i} 0 {cml:.9g}"]
        for j, b in enumerate(cs["bounds"]):
            q = b["idx"] - 1
            sl, nd = (f"sllo{i}", f"x{i}_{j}") if b["kind"] == 0 else (f"slhi{i}", f"y{i}_{j}")
            lines.append(f"vdl{i}_{j} dl{i}_{j} 0 {b['v_dl']:.12g}")
            if "g_us" in b:
                lines.append(f"rp{i}_{j} {sl} {nd} {1.0 / (max(b['g_us'], 1e-6) * 1e-6):.12g}")
            else:
                lines.append(f"bp{i}_{j} {sl} {nd} I = {b['amp'] * b['v0']:.12g} * sinh(v({sl},{nd}) / {b['v0']:.12g})")
            side = "lo" if b["kind"] == 0 else "hi"
            lines.append(f"xd{i}_{j} {nd} dl{i}_{j} 0 0 {dv}{mm_string(E4.mm_of(z[f'div_{side}'][q]))}")
            gate = nd
            if b["kind"] == 1:
                gate = f"z{i}_{j}"
                lines += [f"xip{i}_{j} {gate} {nd} vdd vdd {_fet(inv['p_dev'], inv['wp'], inv['lp'])}"
                          f"{mm_string(E4.mm_of(z['up'][q]))}",
                          f"xin{i}_{j} {gate} {nd} 0 0 {_fet(inv['n_dev'], inv['wn'], inv['ln'])}"
                          f"{mm_string(E4.mm_of(z['un'][q]))}"]
            lines += [f"xpd{i}_{j} ml{i} {gate} 0 0 {pd}{mm_string(E4.mm_of(z[f'pd_{side}'][q]))}",
                      f".meas tran g{i}_{j} find v({gate}) at=2e-9"]
        lines += [f"xpo{i}_{j} ml{i} 0 0 0 {pd}" for j in range(2 * n_feat - len(cs["bounds"]))]
        lines += [f".ic v(ml{i})={spec.v_pre:.9g}", f".meas tran tc{i} when v(ml{i})={spec.v_ref:.9g} fall=1"]
    return lines + [tran_card(spec, t_stop)], len(cases)


def row_check(ctx: dict, key: tuple, n: int, pool_p: Path, inst_r: Path, tags: Tuple[str, str], top: int, read,
              replicas: Optional[int], rc: dict) -> dict:
    """R4r for one cell and condition: the crossing time of the match line of every case in SPICE against the sum
    rule, t_c = t_s (1 + (2N - 1) w0) / S, with t_s from the reference row of the same netlist (one netlist per
    forest, since the reference row has the cells per row of that forest)."""
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = Q.load_all()
    fam, node, d, k, inv, w, l = key
    cfg_c = N.cell_cfg_of(ctx["cfg4"], ctx["e3b"], key, n)
    cm_p = E4.CellModel(N.load_pools(pool_p), cfg_c, DESIGN, "6T2M")
    cm_r = E4.CellModel(E4.Instrument.load(inst_r), cfg_c, DESIGN, "6T2M")
    temps = tuple(J.temp_of(tg) for tg in tags)
    corner, temp, _ = Q.J.parse_tag(tags[1])
    vdd = float(Q.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k_: None, tags[1]).vdd)
    lib = Q.J.lib_of(jcfg, corner)
    ml = cfg4["ml"]
    pdc = cfg_c["circuit"]["pulldown"]
    spec = MLSpec(v_pre=vdd, v_ref=0.5 * vdd, c_sa=ml["c_sa_f"], c_wire=ml["c_wire_per_cell_f"], pd_w=pdc["w_um"],
                  pd_l=pdc["l_um"])
    z = E4.pool_draws(cfg4, n)
    vsw_nom = float(cm_r.v_sp_nom[0])
    pd = _fet(pdc["device"], spec.pd_w, spec.pd_l)
    out, refs = [], {}
    for unit in rc["units"]:
        cases = []
        for tlab, noise in rc["points"]:
            cases += row_cases(ctx, cm_p, cm_r, tuple(unit), top, node, read, n, tlab, noise, replicas, temps,
                               rc["cases_spread"], tuple(rc["s_range"]), rc["cases_near"], tuple(rc["near"]),
                               rc["cases_upper"], rc["upper_part"])
        if not cases:
            continue
        n_feat = cases[0]["n_feat"]
        # the reference row alone, for the stop time; then it again with all the rows of this forest in one netlist
        lines0 = header(lib, "S5r reference row", temp) + [f"vgc gc 0 {vsw_nom:.12g}",
                                                            f"cml0 ml0 0 {spec.c_lumped(n_feat):.9g}",
                                                            f"xpc ml0 gc 0 0 {pd}"]
        lines0 += [f"xpo0_{j} ml0 0 0 0 {pd}" for j in range(2 * n_feat - 1)]
        lines0 += [f".ic v(ml0)={spec.v_pre:.9g}", f".meas tran tc0 when v(ml0)={spec.v_ref:.9g} fall=1",
                   tran_card(spec, rc["t_stop_reference_s"])]
        t_s0 = float(run_meas(lines0, ["tc0"])[0])
        # long enough for the slowest row by the rule with the upper bounds off, up to a cap
        t_stop = t_s0 * min(rc["t_stop_cap_over_ts"],
                            rc["t_stop_over_slowest"] * max(c["threshold"] / max(c["S_nu"], 1e-9) for c in cases))
        lines, k_cases = row_netlist(cfg_c, lib, temp, vdd, cases, z, spec, t_stop, vsw_nom)
        names = [f"tc{i}" for i in range(k_cases + 1)]
        gnames = [f"g{i}_{j}" for i, cs in enumerate(cases, start=1) for j in range(len(cs["bounds"]))]
        vals = run_meas(lines, names + gnames)
        t_s = float(vals[0])
        gv = iter(vals[len(names):])
        refs["|".join(str(u) for u in unit)] = {"t_s": t_s, "t_s_alone": t_s0, "n_feat": n_feat, "w0": cases[0]["w0"],
                                                 "t_stop": t_stop}
        for i, cs in enumerate(cases, start=1):
            t_pred = t_s * cs["threshold"] / cs["S"]
            t_sim = float(vals[i])
            crossed = bool(np.isfinite(t_sim) and t_sim > 0)
            gates = [float(next(gv)) for _ in cs["bounds"]]
            e = {k_: cs[k_] for k_ in ("unit", "time", "noise", "sample", "row", "S", "S_nu", "threshold", "digital",
                                       "n_feat")}
            e.update({"analog_bounds": len(cs["bounds"]), "t_pred": t_pred, "t_sim": t_sim if crossed else None,
                      "t_pred_nu": t_s * cs["threshold"] / max(cs["S_nu"], 1e-9), "t_stop": t_stop,
                      "ln_ratio": float(np.log(t_sim / t_pred)) if crossed else None,
                      # against the rule with the upper bounds off (the later prediction)
                      "ln_ratio_nu": float(np.log(t_sim * cs["S_nu"] / (t_s * cs["threshold"]))) if crossed else None,
                      # a row is read as a mismatch if its line crosses no later than the reference row
                      "mismatch_model": bool(cs["S"] >= cs["threshold"]),
                      "mismatch_spice": bool(crossed and t_sim <= t_s),
                      "gate_v": gates, "w_model": [b["w_model"] for b in cs["bounds"]],
                      "kinds": [b["kind"] for b in cs["bounds"]]})
            out.append(e)
    return {"cases": out, "n": len(out), "references": refs, "vdd": vdd, "temp": temp, "vsw_nom": vsw_nom}


# ----------------------------------------------------------------------------------------------- plan
import argparse  # noqa: E402
import multiprocessing  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402

import S5n_relaxed as RR  # noqa: E402
import S5p_leak_model as LM  # noqa: E402
import S5r_instrument as I  # noqa: E402
from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

CFG = json.loads((ROOT / "experiments" / "S5r_config.json").read_text())
S5J_CFG = json.loads((ROOT / "experiments" / "S5j_config.json").read_text())
FILES = ["experiments/S5r_config.json", "experiments/S5r_row_leakage.py", "experiments/S5r_instrument.py",
         "experiments/S5p_leak_model.py", "experiments/S5n_relaxed.py", "experiments/S5o_config.json"] + list(J.FILES)
# The S5j functions I call read the replicas, the PCM temperature and the random streams from the S5j plan (the module
# attribute J.CFG, untouched here); init checks that the keys of my plan listed in same_as_s5j are those of S5j.
CONDITIONS = {k: tuple(v) for k, v in CFG["conditions"].items()}
TAGS = list(dict.fromkeys(t for v in CONDITIONS.values() for t in v))
ARMS = ("is", "xt", "xt_nu")
XT = ("xt", "xt_nu")       # the two readings of the leakage: upper bounds with their static weights, and off


def is_smoke(run: Path) -> bool:
    return run.name.endswith("_smoke")


def file_hashes() -> Dict[str, str]:
    """SHA-256 of the plan and code files named in FILES and of every module of this repository that is loaded."""
    mods = {str(Path(m.__file__).resolve().relative_to(ROOT)) for m in list(sys.modules.values())
            if getattr(m, "__file__", None) and Path(m.__file__).suffix == ".py"
            and ROOT in Path(m.__file__).resolve().parents and Path(m.__file__).exists()}
    return {f: sha256_file(ROOT / f) for f in sorted(set(FILES) | mods)}


def target_of(group: str) -> str:
    return group.split("|")[-1]


def hw_of(ks: str) -> tuple:
    fam, node, d, k, inv, w, l = Q.parse_ks(ks)
    return (k, inv, w, l)


def cell_name(ks: str, col: str) -> str:
    return f"{ks.replace('|', '_')}__{col.replace('|', '_')}"


def source_pairs(name: str) -> List[dict]:
    """The chosen pairs of a source run (scenario, group, U node, M node: the array choices with the 8-bit table)
    with the cells, the error column and the read law of their slots in its last round."""
    src = ROOT / CFG["sources"][name]
    rows, _, _ = J.final_conditions(src, False)
    by = {(r["scenario"], s): r for r in rows for s in r["slots"]}
    kind = CFG["source_kind"][name]
    if kind == "s5p":
        dec = json.loads((src / "decision_s5p.json").read_text())
        if not dec["gate"]["pass"] or dec["form"] != name:
            raise SystemExit(f"{name}: the gate of the S5p run did not pass or its form is {dec['form']}")
        pairs = dec["part_b"]["s5p"]["pairs"]
    elif kind == "s5i":
        pairs = RR.part_b(src / "sel")["pairs"]
    else:
        return rejected_pairs(src, rows)
    out = []
    for p in pairs:
        m = by[(p["scenario"], f"{p['group']} M {p['U_node']}>{p['M_node']}")]
        u = by[(p["scenario"], f"{p['group']} U {p['U_node']}")]
        if m["ks"] != p["M"] or u["ks"] != p["U"] or m["col"] != u["col"] or m["read"] != u["read"]:
            raise SystemExit(f"{name}: pair {p} does not agree with the conditions of the last round")
        out.append({"scenario": p["scenario"], "group": p["group"], "U_node": p["U_node"], "M_node": p["M_node"],
                    "U": p["U"], "M": p["M"], "r_cell": p["r_cell"], "col": m["col"], "read": m["read"]})
    return out


def rejected_pairs(src: Path, rows: List[dict]) -> List[dict]:
    """The cell of check R10p of an S5p run (cells just above the screen limit, rejected on their post-layout
    weights) with the largest weight at any condition and drift end, paired with its baseline at every slot in which
    that baseline is final in the run."""
    w = record_weights()
    r10 = [x for x in json.loads((src / "r10p.json").read_text())["rows"]
           if x["status"] == "evaluated" and x["M"] in w and x["U"] in w]
    best = max(r10, key=lambda x: (max(max(v) for v in w[x["M"]].values()), x["M"]))
    out = []
    for r in rows:
        for s in r["slots"]:
            group, fam, node = s.split(" ")
            if r["ks"] == best["U"] and fam == "U":
                out.append({"scenario": r["scenario"], "group": group, "U_node": node,
                            "M_node": Q.parse_ks(best["M"])[1], "U": best["U"], "M": best["M"], "r_cell": None,
                            "col": r["col"], "read": r["read"]})
    return out


def record_weights() -> Dict[str, dict]:
    """Post-layout leakage weights of the delay records (S5a, S5e, S5i, S5p), per cell, condition and drift end."""
    delay = {}
    for rel in dict.fromkeys(CFG["sources"].values()):
        delay.update(json.loads((ROOT / rel / "sel" / "delay.json").read_text()))
    for rel in dict.fromkeys(CFG["sources"].values()):          # the records of check R10p, apart from the selections
        f = ROOT / rel / "screen_check" / "delay.json"
        if f.exists():
            delay.update({k: v for k, v in json.loads(f.read_text()).items() if k not in delay})
    stored = LM.stored_delay_records(json.loads((ROOT / "experiments" / "S5p_config.json").read_text())["r2p"]["records"])
    delay.update({k: v for k, v in stored.items() if k not in delay})
    return {k: LM.record_weights(v) for k, v in delay.items()
            if all(f"{c}|{e}" in v.get("metrics", {}) for c in LM.CONDITIONS for e in LM.ENDS)}


def find(kind: str, hw: tuple, tag: str, run: Optional[Path] = None) -> Optional[Path]:
    """The pool or instrument of a hardware at a grid point: in the run folder, then in the source folders of the plan."""
    name = f"{N.hw_name(hw)}@{tag}.npz"
    dirs = ([run / kind] if run else []) + [ROOT / p / kind for p in CFG[f"{kind[:-1]}_sources"]]
    for d in dirs:
        if (d / name).exists() and (d / name).with_suffix(".json").exists():
            return d / name
    return None


def pool_ok(path: Path) -> Tuple[bool, str]:
    rec = json.loads(path.with_suffix(".json").read_text())
    sha = sha256_file(path)
    return bool(rec.get("sha256") == sha and rec.get("n") == I.N_INSTANCES and rec["R1q"]["pass"]), sha


def instrument_ok(path: Path, sha_pool: str) -> Tuple[bool, str]:
    rec = json.loads(path.with_suffix(".json").read_text())
    sha = sha256_file(path)
    return bool(rec.get("sha256") == sha and rec.get("n") == I.N_INSTANCES and rec["R1r"]["pass"]
                and rec.get("sha256_pool") == sha_pool
                and rec.get("sha256_builder") == sha256_file(ROOT / "experiments" / "S5r_instrument.py")), sha


def unit_list(cfg4: dict, smoke: bool) -> List[tuple]:
    u, sm = CFG["units"], CFG["smoke"]
    if smoke:
        return [(ds, sp, sd) for ds in sm["datasets"] for sp in sm["split_seeds"] for sd in range(sm["device_seeds"])]
    return [(ds, sp, sd) for ds in cfg4["datasets"] for sp in u["split_seeds"] for sd in range(u["device_seeds"])]


# ----------------------------------------------------------------------------------------------- init
def phase_init(args) -> int:
    smoke = bool(args.smoke)
    ctx = J.load_ctx()
    sm = CFG["smoke"]
    keys = {k: CFG[k] == S5J_CFG[k] for k in CFG["same_as_s5j"]}
    if not all(keys.values()) or CONDITIONS != {k: tuple(v) for k, v in LM.CONDITIONS.items()}:
        raise SystemExit(f"the plan differs from S5j or from the conditions of S5p: {keys}")
    r1c = CFG["r1r"]
    if (r1c["instances"], r1c["tol_v"], r1c["chain_tol_ln_w"], r1c["n_instances"], CFG["v_mid_over_vdd"]) != (
            I.CHECK_INSTANCES, I.R1R_TOL_V, I.CHAIN_TOL_LN_W, I.N_INSTANCES, I.V_MID_OVER_VDD) \
            or r1c["upper_bound_cut_lsb"] != ctx["cfg4"]["chains"]["u_cut_lsb"]["UINV"]:
        raise SystemExit("the plan differs from the constants of S5r_instrument.py or of the E4 plan")
    # R0r: every source run is confirmed and passed its own checks
    r0 = {}
    for name, rel in CFG["sources"].items():
        st = json.loads((ROOT / rel / "state.json").read_text())["status"]
        chk = {}
        for k, f in CFG["source_checks"][CFG["source_kind"][name]].items():
            d_ = json.loads((ROOT / rel / f).read_text())
            chk[k] = bool(d_["gate"]["pass"] if k == "gate" else d_["pass"])
        r0[name] = {"status": st, "checks": chk, "pass": bool(st == "confirmed" and all(chk.values()))}
    if not all(v["pass"] for v in r0.values()):
        raise SystemExit(f"R0r fails: {json.dumps(r0)}")
    weights = record_weights()
    sources, cells = {}, {}
    for name in CFG["sources"]:
        pairs = source_pairs(name)
        if smoke and CFG["source_kind"][name] != "r10p":
            pairs = [p for p in pairs if p["group"] in sm["groups"][name] and p["scenario"] in sm["scenarios"]]
            if name in sm["only_pairs_of"]:           # of this source only the pairs that the named source also holds
                keep = {(q["U"], q["M"], q["col"]) for q in sources[sm["only_pairs_of"][name]]}
                pairs = [p for p in pairs if (p["U"], p["M"], p["col"]) in keep]
        for p in pairs:
            for fam in ("U", "M"):
                c = cells.setdefault(cell_name(p[fam], p["col"]), {"ks": p[fam], "col": p["col"], "read": p["read"]})
                if (c["ks"], c["col"], c["read"]) != (p[fam], p["col"], p["read"]):
                    raise SystemExit(f"two read laws under one cell name: {c} and {p}")
            p["cells"] = {fam: cell_name(p[fam], p["col"]) for fam in ("U", "M")}
            p["record_weights"] = {fam: weights.get(p[fam]) for fam in ("U", "M")}
        sources[name] = pairs
    units = unit_list(ctx["cfg4"], smoke)
    r2_units = [u for u in units if u[1] == CFG["r2r"]["split"] and u[2] < CFG["r2r"]["device_seeds"]]
    run = make_run_dir(ROOT / "results", "S5r", smoke)
    for d in ("jobs", "pools", "instruments", "rows", "rebuild"):
        (run / d).mkdir()
    hws = {N.hw_name(hw_of(c["ks"])): hw_of(c["ks"]) for c in cells.values()}
    pools, insts, bad = {}, {}, []
    for hn, hw in sorted(hws.items()):
        for tag in TAGS:
            f = find("pools", hw, tag)
            e = pools[f"{hn}@{tag}"] = {"hw": list(hw), "tag": tag, "file": None, "sha256": None}
            if f is not None:
                ok, sha = pool_ok(f)
                e.update(file=str(f.relative_to(ROOT)), sha256=sha)
                if not ok:
                    bad.append(e["file"])
        for cond, (tp, tr) in CONDITIONS.items():
            f = find("instruments", hw, tr)
            e = insts[f"{hn}@{tr}"] = {"hw": list(hw), "tag": tr, "file": None, "sha256": None}
            if f is not None:
                ok, sha = instrument_ok(f, pools[f"{hn}@{tr}"]["sha256"])
                e.update(file=str(f.relative_to(ROOT)), sha256=sha)
                if not ok:
                    bad.append(e["file"])
    if bad:
        raise SystemExit(f"pools or instruments that fail their record: {bad}")
    jobs = []
    for cn, c in sorted(cells.items()):
        key = Q.parse_ks(c["ks"])
        hn = N.hw_name(hw_of(c["ks"]))
        for cond, (tp, tr) in CONDITIONS.items():
            jobs.append({"name": f"{cond}__{cn}", "cell": cn, "condition": cond, "ks": c["ks"], "key": list(key),
                         "node": key[1], "col": c["col"], "read": c["read"],
                         "top": J.TOP["W14"] if c["col"].startswith("e14") else J.TOP["W15"], "n": I.N_INSTANCES,
                         "pair": [tp, tr], "pool_p": f"{hn}@{tp}", "instrument": f"{hn}@{tr}",
                         "units": [list(u) for u in units], "r2r_units": [list(u) for u in r2_units],
                         "replicas": CFG["replicas"], "grid": CFG["grid"], "threshold_arms": CFG["threshold_arms"],
                         "out": str((run / "jobs" / f"{cond}__{cn}.json").relative_to(ROOT))})
    # R4r: full-row transients on a seeded choice of jobs per condition, read law and family
    rng = np.random.default_rng(CFG["row_check"]["seed"])
    classes: Dict[tuple, list] = {}
    for j in jobs:
        classes.setdefault((j["condition"], "linear" if j["read"] is None else "nonlinear", j["key"][0]), []).append(j)
    per = sm["row_check_per_class"] if smoke else CFG["row_check"]["jobs_per_class"]
    rows = []
    for cl, js in sorted(classes.items()):
        for i in sorted(rng.choice(len(js), size=min(per, len(js)), replace=False).tolist()):
            rows.append({"job": js[i]["name"], "class": list(cl), "why": "seeded choice",
                         "out": str((run / "rows" / f"{js[i]['name']}.json").relative_to(ROOT))})
    # always: the co-design cell of the source r10p at the condition of its largest weight
    al = CFG["row_check"]["always"]
    forced = {p["cells"][al["family"]] for p in sources.get(al["source"], [])}
    for j in jobs:
        if j["cell"] in forced and j["condition"] == al["condition"] and all(r["job"] != j["name"] for r in rows):
            rows.append({"job": j["name"], "why": f"always ({al['source']})",
                         "class": [j["condition"], "linear" if j["read"] is None else "nonlinear", j["key"][0]],
                         "out": str((run / "rows" / f"{j['name']}.json").relative_to(ROOT))})
    # R6r: some of the pools and instruments that exist already are built again in this run
    have_p = sorted(k for k, v in pools.items() if v["file"])
    have_i = sorted(k for k, v in insts.items() if v["file"])
    nreb = sm["rebuild"] if smoke else CFG["rebuild"]
    rebuild = {"pools": sorted(rng.choice(have_p, size=min(nreb["pools"], len(have_p)), replace=False).tolist()),
               "instruments": sorted(rng.choice(have_i, size=min(nreb["instruments"], len(have_i)),
                                                replace=False).tolist())}
    totals = {"pairs": {k: len(v) for k, v in sources.items()},
              "distinct": {k: len({(p["U"], p["M"], p["col"]) for p in v}) for k, v in sources.items()},
              "distinct_all": len({(p["U"], p["M"], p["col"]) for v in sources.values() for p in v}),
              "cells": len(cells), "jobs": len(jobs), "hardware": len(hws), "pools": len(pools),
              "instruments": len(insts)}
    if not smoke and totals != CFG["expected_totals"]:
        raise SystemExit(f"the totals differ from the plan: {json.dumps(totals)}")
    write_json(run / "plan.json", {"sources": sources, "cells": cells, "jobs": jobs, "pools": pools,
                                   "instruments": insts, "row_check": rows, "rebuild": rebuild, "totals": totals,
                                   "R0r": r0}, indent=1)
    write_json(run / "config_used.json", CFG, indent=1)
    write_json(run / "run_info_init.json", {
        "experiment": "S5r", "smoke": smoke, "units": len(units), "jobs": len(jobs), "cells": len(cells),
        "pairs": {k: len(v) for k, v in sources.items()}, "hardware": len(hws),
        "pools": {"planned": len(pools), "found": len(have_p)},
        "instruments": {"planned": len(insts), "found": len(have_i)}, "row_check_jobs": len(rows),
        "keys_as_s5j": keys, "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": file_hashes()},
        indent=1)
    print(run.relative_to(ROOT))
    return 0


# ----------------------------------------------------------------------------------------------- run
def load_cell(run: Path, job: dict, plan: dict) -> tuple:
    """Cell models of a job at its programming point (pool) and read point (instrument), after checking the records
    and, for files that existed at init, the hashes of the plan."""
    hw = hw_of(job["ks"])
    tp, tr = job["pair"]
    pp, pr, ip = find("pools", hw, tp, run), find("pools", hw, tr, run), find("instruments", hw, tr, run)
    ok_p, sha_p = pool_ok(pp)
    ok_r, sha_r = pool_ok(pr)
    ok_i, sha_i = instrument_ok(ip, sha_r)
    for name, sha in ((job["pool_p"], sha_p), (f"{N.hw_name(hw)}@{tr}", sha_r)):
        if plan["pools"][name]["sha256"] not in (None, sha):
            raise RuntimeError(f"pool {name} changed since init")
    if plan["instruments"][job["instrument"]]["sha256"] not in (None, sha_i):
        raise RuntimeError(f"instrument {job['instrument']} changed since init")
    if not (ok_p and ok_r and ok_i):
        raise RuntimeError(f"{job['name']}: a pool or the instrument fails its record")
    ctx = J.load_ctx()
    cfg_c = N.cell_cfg_of(ctx["cfg4"], ctx["e3b"], tuple(job["key"]), job["n"])
    cm_p = E4.CellModel(N.load_pools(pp), cfg_c, DESIGN, "6T2M")
    cm_r = E4.CellModel(E4.Instrument.load(ip), cfg_c, DESIGN, "6T2M")
    files = {"pool_p": str(pp.relative_to(ROOT)), "sha_p": sha_p, "instrument": str(ip.relative_to(ROOT)),
             "sha_instrument": sha_i, "sha_pool_r": sha_r}
    return ctx, cm_p, cm_r, files, pp, ip


_PLANS: Dict[str, dict] = {}


def plan_of(run: Path) -> dict:
    """The plan of a run, read once per process (the workers are forked after the parent has read it)."""
    if str(run) not in _PLANS:
        plan = json.loads((run / "plan.json").read_text())
        plan["job_of"] = {j["name"]: j for j in plan["jobs"]}
        _PLANS[str(run)] = plan
    return _PLANS[str(run)]


def job_fn(a: dict) -> dict:
    run = Path(a["run"])
    plan = plan_of(run)
    job = plan["job_of"][a["job"]]
    out = ROOT / job["out"]
    if out.exists():
        return {"name": job["name"], "elapsed_s": 0.0, "skipped": True}
    t0 = time.time()
    ctx, cm_p, cm_r, files, _, _ = load_cell(run, job, plan)
    read = None if job["read"] is None else tuple(job["read"])
    temps = tuple(J.temp_of(tg) for tg in job["pair"])
    units = [tuple(u) for u in job["units"]]
    g = job["grid"]
    res = {k: job[k] for k in ("name", "cell", "condition", "ks", "col", "read", "node", "pair", "top", "n", "grid")}
    res.update(files)
    res.update(evaluate(ctx, cm_p, cm_r, units, job["top"], job["node"], read, job["n"], g["times"], g["noise"],
                        job["replicas"], temps, job["threshold_arms"]))
    # R2r: the S5j evaluation (unchanged) of the cell itself gives the counts of the arm `is` on the check units
    r2u = [tuple(u) for u in job["r2r_units"]]
    ref = J.evaluate(ctx, (cm_p, cm_r, None, None), r2u, job["top"], job["node"], read, job["n"], g["times"],
                     g["noise"], [1.0], job["replicas"], None, temps)
    ix = [units.index(u) for u in r2u]
    differ = sum(int(np.sum(np.asarray(res[f]["is"])[ix] != np.asarray(ref[f])[..., 0])) for f in ("correct", "changed"))
    res["r2r"] = {"units": len(r2u), "values": int(2 * np.asarray(ref["correct"]).size), "differ": differ,
                  "pass": bool(r2u and differ == 0)}
    a1y = E4.a_uniform(float(ctx["cfg4"]["times_inference_s"]["1y"]), ctx["cfg4"]["pcm_model"]["t0"])
    # nominal instance one LSB inside both bounds: with the linear read (the definition of the S5p model, R7r) and
    # with the read law of the job
    res["nominal_weight_linear"] = [nominal_weight(cm_p, cm_r, job["node"], a_, None) for a_ in (1.0, a1y)]
    res["nominal_weight"] = [nominal_weight(cm_p, cm_r, job["node"], a_, read) for a_ in (1.0, a1y)]
    res["elapsed_s"] = round(time.time() - t0, 1)
    write_json(out.with_suffix(".tmp"), res, indent=None)
    os.replace(out.with_suffix(".tmp"), out)
    return {"name": job["name"], "elapsed_s": res["elapsed_s"], "skipped": False}


def row_fn(a: dict) -> dict:
    """R4r for one job of the plan (full-row transients in SPICE)."""
    run, task = Path(a["run"]), a["task"]
    plan = plan_of(run)
    out = ROOT / task["out"]
    if out.exists():
        return {"name": task["job"], "elapsed_s": 0.0, "skipped": True}
    t0 = time.time()
    job = plan["job_of"][task["job"]]
    ctx, _, _, files, pp, ip = load_cell(run, job, plan)
    res = row_check(ctx, tuple(job["key"]), job["n"], pp, ip, tuple(job["pair"]), job["top"],
                    None if job["read"] is None else tuple(job["read"]), job["replicas"], CFG["row_check"])
    res.update({"job": task["job"], "class": task["class"], "elapsed_s": round(time.time() - t0, 1)}, **files)
    write_json(out.with_suffix(".tmp"), res, indent=None)
    os.replace(out.with_suffix(".tmp"), out)
    return {"name": task["job"], "elapsed_s": res["elapsed_s"], "skipped": False}


def npz_equal(a: Path, b: Path) -> dict:
    x, y = np.load(a), np.load(b)
    keys = sorted(set(x.files) | set(y.files))
    diff = [k for k in keys if k not in x.files or k not in y.files or not np.array_equal(x[k], y[k])]
    return {"arrays": len(keys), "differ": diff, "equal": not diff}


def build_fn(a: dict) -> dict:
    """A pool or an instrument of the plan into the run folder, or (rebuild) again into <run>/rebuild for R6r."""
    run, kind, e, where = Path(a["run"]), a["kind"], a["entry"], a["where"]
    hw, tag = tuple(e["hw"]), e["tag"]
    dest = run if where == "run" else run / "rebuild"
    (dest / kind).mkdir(parents=True, exist_ok=True)
    if kind == "pools":
        r = I.pool_job({"out": str(dest), "hw": list(hw), "tag": tag})
        ok = r["R1q"]["pass"]
    else:
        r = I.instrument_job({"out": str(dest), "hw": list(hw), "tag": tag, "pool": str(find("pools", hw, tag, run))})
        ok = r["R1r"]["pass"]
    out = {"name": f"{N.hw_name(hw)}@{tag}", "kind": kind, "where": where, "pass": bool(ok),
           "elapsed_s": r.get("elapsed_s")}
    if where == "rebuild":
        cmp_ = npz_equal(ROOT / e["file"], dest / kind / f"{out['name']}.npz")
        write_json(dest / kind / f"{out['name']}.cmp.json", dict(out, against=e["file"], **cmp_), indent=1)
        out["equal"] = cmp_["equal"]
    return out


def stages_of(run: Path, plan: dict) -> List[tuple]:
    def missing(kind):
        return [{"run": str(run), "kind": kind, "entry": e, "where": "run"} for k, e in sorted(plan[kind].items())
                if find(kind, tuple(e["hw"]), e["tag"], run) is None]

    reb = [{"run": str(run), "kind": kind, "entry": plan[kind][k], "where": "rebuild"}
           for kind in ("pools", "instruments") for k in plan["rebuild"][kind]
           if not (run / "rebuild" / kind / f"{k}.cmp.json").exists()]
    rows = [{"run": str(run), "task": t} for t in plan["row_check"] if not (ROOT / t["out"]).exists()]
    jobs = [{"run": str(run), "job": j["name"]} for j in plan["jobs"] if not (ROOT / j["out"]).exists()]
    return [("pools", build_fn, missing("pools")), ("instruments", build_fn, missing("instruments")),
            ("rebuild", build_fn, reb), ("rows", row_fn, rows), ("jobs", job_fn, jobs)]


def phase_run(args) -> int:
    """Pools, instruments, rebuilds (R6r), row checks (R4r), jobs, in this order; a stage starts only when the one
    before is complete. No task starts after the budget; running tasks finish; the next segment resumes."""
    run = ROOT / args.run
    log = make_logger(run / "run.log")
    plan = plan_of(run)
    t0, budget = time.time(), args.budget_min * 60.0
    log(f"run: start (budget {args.budget_min} min)")
    for stage, fn, _ in stages_of(run, plan):
        todo = next(t for s, f, t in stages_of(run, plan) if s == stage)     # the stage list after the earlier stages
        if not todo:
            continue
        if time.time() - t0 >= budget:
            break
        log(f"run: {stage}: {len(todo)} to do")
        it = iter(todo)
        with ProcessPoolExecutor(max_workers=CFG["workers"], mp_context=multiprocessing.get_context("fork")) as ex:
            pending = set()
            while True:
                while len(pending) < CFG["workers"] and time.time() - t0 < budget:
                    t = next(it, None)
                    if t is None:
                        break
                    pending.add(ex.submit(fn, t))
                if not pending:
                    break
                fin, pending = wait(pending, return_when=FIRST_COMPLETED)
                for f in fin:
                    r = f.result()
                    log(f"  {stage} {r['name']}: {r.get('elapsed_s')} s"
                        + ("" if "pass" not in r else f", pass {r['pass']}")
                        + ("" if "equal" not in r else f", equal {r['equal']}"))
        if next(t for s, f, t in stages_of(run, plan) if s == stage):
            break
    left = {s: len(t) for s, f, t in stages_of(run, plan)}
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"left": left, "elapsed_s": round(time.time() - t0, 1),
                "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    log(f"run: {'complete' if not any(left.values()) else f'left {left}'} ({time.time() - t0:.0f} s)")
    return 0


# ----------------------------------------------------------------------------------------------- decide
def counts_of(vals: List[str], order: tuple) -> Dict[str, int]:
    return {k: sum(v == k for v in vals) for k in order}


def summary(xs: List[float]) -> dict:
    if not xs:
        return {"n": 0}
    a = np.sort(np.asarray(xs, float))
    return {"n": int(a.size), "min": float(a[0]), "median": float(np.median(a)), "max": float(a[-1])}


def combine(vals: List[str], good: str, bad: str) -> str:
    """One outcome from the outcomes at the label points: bad if any is bad, good if all are good, else open."""
    return bad if bad in vals else (good if all(v == good for v in vals) else "open")


def r4r(plan: dict) -> dict:
    """Full-row transients per class (condition, read law, family).
    Plain cases (the analog upper bounds hold less than upper_part of S): the share whose crossing time is within
    the tolerance of the sum rule, and the median of ln(t_sim / t_pred); a row that did not cross counts as outside.
    Upper cases: the crossing must lie between the rule (upper bounds with their static weights) and the rule with
    the upper bounds off, within the tolerance; a row that did not cross is inside if the later prediction lies
    beyond the simulated time. Reported: whether SPICE and the rule put a case on the same side of the threshold."""
    rc = CFG["row_check"]
    tol = rc["tol_ln"]
    acc: Dict[str, dict] = {}
    for t in plan["row_check"]:
        r = json.loads((ROOT / t["out"]).read_text())
        e = acc.setdefault("|".join(t["class"]), {"jobs": 0, "cases": 0, "ln": [], "plain": 0, "upper": 0,
                                                  "upper_inside": 0, "upper_ln": [], "same_side": 0, "near": 0,
                                                  "near_same_side": 0})
        e["jobs"] += 1
        for c in r["cases"]:
            e["cases"] += 1
            crossed = c["ln_ratio"] is not None
            if c["S"] - c["S_nu"] >= rc["upper_part"] * c["S"]:
                e["upper"] += 1
                if crossed:
                    e["upper_ln"].append(c["ln_ratio"])
                    e["upper_inside"] += int(c["ln_ratio"] >= -tol and c["ln_ratio_nu"] <= tol)
                else:
                    e["upper_inside"] += int(c["t_pred_nu"] * np.exp(tol) >= c["t_stop"])
            else:
                e["plain"] += 1
                if crossed:
                    e["ln"].append(c["ln_ratio"])
            same = c["mismatch_model"] == c["mismatch_spice"]
            e["same_side"] += int(same)
            if rc["near"][0] <= c["S"] / c["threshold"] <= rc["near"][1]:
                e["near"] += 1
                e["near_same_side"] += int(same)
    out = {}
    for k, e in sorted(acc.items()):
        ln, uln = np.asarray(e.pop("ln"), float), np.asarray(e.pop("upper_ln"), float)
        within = int(np.sum(np.abs(ln) <= tol))
        med = float(np.median(ln)) if ln.size else None
        e.update(plain_within=within, plain_share=within / e["plain"] if e["plain"] else None, plain_median_ln=med,
                 plain_largest_abs_ln=float(np.max(np.abs(ln))) if ln.size else None,
                 upper_share_inside=e["upper_inside"] / e["upper"] if e["upper"] else None,
                 upper_ln=summary(uln.tolist()))
        e["pass"] = bool(e["plain"] >= rc["min_plain_cases_per_class"] and e["plain_share"] >= rc["share"]
                         and med is not None and abs(med) <= rc["median_tol_ln"]
                         and (e["upper"] == 0 or e["upper_share_inside"] >= rc["share"]))
        out[k] = e
    needed = {"|".join([j["condition"], "linear" if j["read"] is None else "nonlinear", j["key"][0]])
              for j in plan["jobs"]}
    return {"per_class": out, "classes_of_the_jobs": len(needed), "tol_ln": tol, "share_needed": rc["share"],
            "median_tol_ln": rc["median_tol_ln"], "upper_part": rc["upper_part"],
            "pass": bool(out and set(out) == needed and all(e["pass"] for e in out.values()))}


def s5p_model_weights() -> Dict[str, dict]:
    """The nominal leakage weights of the S5p model, stored by the S5p runs (key: the cell without its family)."""
    out = {}
    for rel in dict.fromkeys(CFG["sources"][n] for n in CFG["sources"] if CFG["source_kind"][n] == "s5p"):
        out.update(json.loads((ROOT / rel / "leak_model.json").read_text())["weights"])
    return out


def phase_decide(args) -> int:
    from scipy.stats import spearmanr
    run = ROOT / args.run
    smoke = is_smoke(run)
    plan = plan_of(run)
    left = {s: len(t) for s, f, t in stages_of(run, plan)}
    if any(left.values()):
        raise SystemExit(f"not complete: {left}")
    res = {j["name"]: json.loads((ROOT / j["out"]).read_text()) for j in plan["jobs"]}
    units = next(iter(res.values()))["units"]
    reps = CFG["smoke"]["bootstrap_replicates"] if smoke else CFG["bootstrap"]["replicates"]
    stat = J.Stat(units, reps, [CFG["bootstrap"]["base_seed"], 1])
    stat_nt = J.Stat(units, reps, [CFG["bootstrap"]["base_seed"], 2], tuple(CFG["tie_dataset"]))
    g, cr, lab = CFG["grid"], CFG["criteria"], CFG["label"]
    arms = ARMS + tuple(CFG["threshold_arms"])
    loss = {nm: {arm: J.loss_arrays(r["n_test"], r["c_ref"], r["correct"][arm], r["changed"][arm])[0] for arm in arms}
            for nm, r in res.items()}
    points = [(tl, nz) for tl in g["times"] for nz in g["noise"]]
    label_points = [(cond, tl, lab["noise"]) for cond in CONDITIONS for tl in lab["times"]]

    def at(nm: str, arm: str, tl: str, nz: str) -> np.ndarray:
        return loss[nm][arm][:, g["times"].index(tl), g["noise"].index(nz)]

    def full(v: np.ndarray) -> dict:
        return {**stat.both(v), "per_dataset": stat.per_dataset(v), "without_tie_dataset": stat_nt.both(v)}

    # every job: the losses of the arms and the cost of the leakage (xt - is)
    cells = {}
    for nm, r in res.items():
        e = cells[nm] = {"cell": r["cell"], "condition": r["condition"], "ks": r["ks"], "col": r["col"],
                         "nominal_weight": r["nominal_weight"], "nominal_weight_linear": r["nominal_weight_linear"],
                         "points": {}}
        for tl, nz in points:
            it, js = g["times"].index(tl), g["noise"].index(nz)
            m = np.asarray(r["matched"])[:, it, js].sum()
            cost = {arm: full(at(nm, arm, tl, nz) - at(nm, "is", tl, nz)) for arm in XT}
            e["points"][f"{tl}|{nz}"] = {
                "loss_pp": {arm: stat.mean(at(nm, arm, tl, nz)) for arm in arms}, "cost_pp": cost,
                "cost_at_most": {arm: J.at_most(cost[arm]["ci95"], cr["cost_tol_pp"]) for arm in XT},
                "cost_above_large": {arm: bool(cost[arm]["ci95"][0] > cr["cost_large_pp"]) for arm in XT},
                "removed_share": {"xt": float(np.asarray(r["removed"])[:, it, js].sum() / max(m, 1)),
                                  "xt_nu": float(np.asarray(r["removed_nu"])[:, it, js].sum() / max(m, 1))},
                "s_max": float(np.max(np.asarray(r["s_max"])[:, it, js]))}
    # every pair of every source at every condition and point
    end_of = {"t0": 0, "1y": 1}                      # drift ends a1, a1y of the weight records
    sources, labels = {}, {}
    for sname, pairs in plan["sources"].items():
        rows = []
        for p in pairs:
            row = {k: p[k] for k in ("scenario", "group", "U_node", "M_node", "U", "M", "col", "r_cell")}
            row["conditions"] = {}
            for cond in CONDITIONS:
                nu, nm_ = f"{cond}__{p['cells']['U']}", f"{cond}__{p['cells']['M']}"
                wu, wm = (p["record_weights"][f] for f in ("U", "M"))
                c = row["conditions"][cond] = {
                    "points": {},
                    "record_weight_ratio": None if not (wu and wm) else [wm[cond][i] / wu[cond][i] for i in (0, 1)],
                    "model_weight_ratio_linear": [res[nm_]["nominal_weight_linear"][i]
                                                  / res[nu]["nominal_weight_linear"][i] for i in (0, 1)],
                    "model_weight_ratio": [res[nm_]["nominal_weight"][i] / res[nu]["nominal_weight"][i]
                                           for i in (0, 1)]}
                for tl, nz in points:
                    d_is = at(nm_, "is", tl, nz) - at(nu, "is", tl, nz)
                    e = {"diff_is_pp": full(d_is), "arms": {}}
                    e["q1_ideal_sensing"] = J.equal_within(e["diff_is_pp"]["ci95"], cr["q1_margin_pp"])
                    for arm in XT:
                        d = at(nm_, arm, tl, nz) - at(nu, arm, tl, nz)
                        a = {"diff_pp": full(d), "cost_diff_pp": full(d - d_is)}
                        a["q1"] = J.equal_within(a["diff_pp"]["ci95"], cr["q1_margin_pp"])
                        a["q1_reported"] = J.equal_within(a["diff_pp"]["ci95"], cr["q1_reported_margin_pp"])
                        a["q2"] = J.at_most(a["cost_diff_pp"]["ci95"], cr["q2_tol_pp"])
                        a["q1_without_tie_dataset"] = J.equal_within(a["diff_pp"]["without_tie_dataset"]["ci95"],
                                                                     cr["q1_margin_pp"])
                        a["q2_without_tie_dataset"] = J.at_most(a["cost_diff_pp"]["without_tie_dataset"]["ci95"],
                                                                cr["q2_tol_pp"])
                        # what a failing point is put down to
                        cause = None
                        if a["q2"] == "above":
                            cause = "leakage"
                        elif a["q1"] == "different":
                            if a["diff_pp"]["mean"] < 0:
                                cause = "M_better"
                            elif e["q1_ideal_sensing"] == "different" and e["diff_is_pp"]["mean"] > 0:
                                cause = "ideal_sensing"
                            else:
                                cause = "leakage"
                        a["cause"] = cause
                        e["arms"][arm] = a
                    both = list(e["arms"].values())
                    e["q1"] = combine([a["q1"] for a in both], "equal", "different")
                    e["q1_reported"] = combine([a["q1_reported"] for a in both], "equal", "different")
                    e["q2"] = combine([a["q2"] for a in both], "at_most", "above")
                    e["q1_without_tie_dataset"] = combine([a["q1_without_tie_dataset"] for a in both], "equal",
                                                          "different")
                    e["q2_without_tie_dataset"] = combine([a["q2_without_tie_dataset"] for a in both], "at_most",
                                                          "above")
                    causes = [a["cause"] for a in both]
                    e["cause"] = next((c_ for c_ in ("leakage", "ideal_sensing", "M_better") if c_ in causes), None)
                    e["cost_diff_pp_threshold_arms"] = {
                        arm: stat.mean((at(nm_, arm, tl, nz) - at(nu, arm, tl, nz)) - d_is)
                        for arm in CFG["threshold_arms"]}
                    c["points"][f"{tl}|{nz}"] = e
            at_label = {f"{cond}|{tl}": row["conditions"][cond]["points"][f"{tl}|{nz}"] for cond, tl, nz in label_points}
            vals = list(at_label.values())
            row["Q1r"] = combine([e["q1"] for e in vals], "equal", "different")
            row["Q1r_reported_margin"] = combine([e["q1_reported"] for e in vals], "equal", "different")
            row["Q1_ideal_sensing"] = combine([e["q1_ideal_sensing"] for e in vals], "equal", "different")
            row["Q2r"] = combine([e["q2"] for e in vals], "at_most", "above")
            row["Q1r_without_tie_dataset"] = combine([e["q1_without_tie_dataset"] for e in vals], "equal", "different")
            row["Q2r_without_tie_dataset"] = combine([e["q2_without_tie_dataset"] for e in vals], "at_most", "above")
            row["failing_points"] = {k: e["cause"] for k, e in at_label.items() if e["cause"]}
            row["fails_by_leakage"] = "leakage" in row["failing_points"].values()
            row["largest_cost_diff_pp"] = max(a["cost_diff_pp"]["mean"] for e in vals for a in e["arms"].values())
            big = max(((v, ds, k, arm) for k, e in at_label.items() for arm, a in e["arms"].items()
                       for ds, v in a["cost_diff_pp"]["per_dataset"].items()))
            row["largest_dataset_cost_diff"] = {"pp": big[0], "dataset": big[1], "point": big[2], "arm": big[3],
                                                "flag": bool(big[0] > cr["dataset_flag_pp"])}
            rw = [row["conditions"][cond]["record_weight_ratio"] for cond in CONDITIONS]
            row["record_weight_ratio_each"] = None if None in rw else max(v for r_ in rw for v in r_)
            rows.append(row)
        per: Dict[str, list] = {}
        for row in rows:
            per.setdefault(f"{row['scenario']}|{target_of(row['group'])}", []).append(row)
        out_s = {}
        for k, rs in sorted(per.items()):
            distinct = list({(r_["U"], r_["M"], r_["col"]): r_ for r_ in rs}.values())
            q1 = counts_of([r_["Q1r"] for r_ in rs], ("equal", "open", "different"))
            q2 = counts_of([r_["Q2r"] for r_ in rs], ("at_most", "open", "above"))
            cell_jobs = sorted({f"{cond}__{p['cells'][f]}" for p in pairs for f in ("U", "M") for cond in CONDITIONS
                                if f"{p['scenario']}|{target_of(p['group'])}" == k})
            cost = {}
            for cond, tl, nz in label_points:
                cs = [cells[nm]["points"][f"{tl}|{nz}"] for nm in cell_jobs if cells[nm]["condition"] == cond]
                cost[f"{cond}|{tl}"] = {"cells": len(cs)}
                for arm in XT:
                    cost[f"{cond}|{tl}"][arm] = {
                        "cost_pp": summary([c_["cost_pp"][arm]["mean"] for c_ in cs]),
                        "cost": counts_of([c_["cost_at_most"][arm] for c_ in cs], ("at_most", "open", "above")),
                        "above_large": sum(c_["cost_above_large"][arm] for c_ in cs),
                        "removed_share": summary([c_["removed_share"][arm] for c_ in cs])}
            out_s[k] = {
                "pairs": len(rs), "distinct": len(distinct), "Q1r": q1, "Q2r": q2,
                "Q1r_distinct": counts_of([r_["Q1r"] for r_ in distinct], ("equal", "open", "different")),
                "Q2r_distinct": counts_of([r_["Q2r"] for r_ in distinct], ("at_most", "open", "above")),
                "Q1r_reported_margin": counts_of([r_["Q1r_reported_margin"] for r_ in rs],
                                                 ("equal", "open", "different")),
                "Q1_ideal_sensing": counts_of([r_["Q1_ideal_sensing"] for r_ in rs], ("equal", "open", "different")),
                "Q1r_without_tie_dataset": counts_of([r_["Q1r_without_tie_dataset"] for r_ in rs],
                                                     ("equal", "open", "different")),
                "Q2r_without_tie_dataset": counts_of([r_["Q2r_without_tie_dataset"] for r_ in rs],
                                                     ("at_most", "open", "above")),
                "largest_cost_diff_pp": summary([r_["largest_cost_diff_pp"] for r_ in rs]),
                "dataset_flags": [[r_["group"], r_["U_node"], r_["M_node"], r_["largest_dataset_cost_diff"]]
                                  for r_ in rs if r_["largest_dataset_cost_diff"]["flag"]],
                "failing": [[r_["group"], r_["U_node"], r_["M_node"], r_["failing_points"]] for r_ in rs
                            if r_["failing_points"]],
                "fail_by_leakage": sum(r_["fails_by_leakage"] for r_ in rs),
                "verdict": "PASS" if q1["different"] == 0 and q2["above"] == 0 else "FAIL",
                "cost_of_the_leakage": cost}
            labels[f"S5r|{sname}|{k}"] = (
                f"{out_s[k]['verdict']}: Q1r different {q1['different']} of {len(rs)} pairs (equal {q1['equal']}, "
                f"open {q1['open']}), Q2r above {q2['above']} (at most {q2['at_most']}, open {q2['open']}); "
                f"{out_s[k]['fail_by_leakage']} pairs fail by the leakage")
        sources[sname] = {"per_scenario_target": out_s, "pairs": rows}
    # the cost difference against the weight ratios, over the distinct (U, M, error column) of all sources
    relation = {}
    for cond in CONDITIONS:
        for tl in lab["times"]:
            seen, ys, xs = set(), [], {"record": [], "model_linear": [], "model": []}
            for s_ in sources.values():
                for row in s_["pairs"]:
                    key = (row["U"], row["M"], row["col"])
                    c = row["conditions"][cond]
                    if key in seen or c["record_weight_ratio"] is None:
                        continue
                    seen.add(key)
                    i = end_of[tl]
                    xs["record"].append(c["record_weight_ratio"][i])
                    xs["model_linear"].append(c["model_weight_ratio_linear"][i])
                    xs["model"].append(c["model_weight_ratio"][i])
                    ys.append(c["points"][f"{tl}|{lab['noise']}"]["arms"]["xt"]["cost_diff_pp"]["mean"])
            e = relation[f"{cond}|{tl}"] = {"distinct": len(ys), "cost_diff_pp": summary(ys)}
            for k, x in xs.items():
                rho = spearmanr(x, ys) if len(ys) >= 3 and len(set(x)) > 1 and len(set(ys)) > 1 else None
                e[k] = {"ratio": summary(x), "spearman_rho": None if rho is None else float(rho[0]),
                        "p_value": None if rho is None else float(rho[1])}
    # gate
    recs = {"pools": [], "instruments": []}
    for kind in recs:
        for k, e in plan[kind].items():
            f = find(kind, tuple(e["hw"]), e["tag"], run)
            ok, sha = pool_ok(f) if kind == "pools" else instrument_ok(
                f, pool_ok(find("pools", tuple(e["hw"]), e["tag"], run))[1])
            if not ok or e["sha256"] not in (None, sha):
                recs[kind].append(k)
    r1 = {"pools": len(plan["pools"]), "instruments": len(plan["instruments"]), "failed": recs,
          "pass": not (recs["pools"] or recs["instruments"])}
    r2 = {"jobs": len(res), "values": int(sum(r["r2r"]["values"] for r in res.values())),
          "failed": sorted(nm for nm, r in res.items() if not r["r2r"]["pass"])}
    r2["pass"] = not r2["failed"]
    reb = [json.loads((run / "rebuild" / kind / f"{k}.cmp.json").read_text())
           for kind in ("pools", "instruments") for k in plan["rebuild"][kind]]
    r6 = {"rebuilt": len(reb), "not_equal": [r["name"] for r in reb if not r["equal"] or not r["pass"]]}
    r6["planned"] = sum(len(plan["rebuild"][kind]) for kind in ("pools", "instruments"))
    r6["pass"] = bool(len(reb) == r6["planned"] and not r6["not_equal"])
    # R7r: the nominal weights of this model with the linear read against the stored weights of the S5p model
    mw = s5p_model_weights()
    dev = [(res[j["name"]]["nominal_weight_linear"][i] / mw["|".join(j["ks"].split("|")[1:])][j["condition"]][i] - 1.0,
            j["name"], LM.ENDS[i]) for j in plan["jobs"] for i in (0, 1)]
    r7 = {"values": len(dev), "min_dev": min(dev)[0], "max_dev": max(dev)[0], "tol": CFG["r7r"]["tol"],
          "worst": [list(x) for x in sorted(dev, key=lambda x: -abs(x[0]))[:5]]}
    r7["pass"] = bool(max(abs(r7["min_dev"]), abs(r7["max_dev"])) <= r7["tol"])
    gate = {"R0r": {"sources": plan["R0r"], "pass": all(v["pass"] for v in plan["R0r"].values())}, "R1r": r1,
            "R2r": r2, "R4r": r4r(plan), "R6r": r6, "R7r": r7}
    gate["pass"] = bool(all(v["pass"] for v in gate.values()))
    out = {"gate": gate, "labels": labels if gate["pass"] and not smoke else {}, "labels_if_gate_passed": labels,
           "label": lab, "criteria": cr, "sources": sources, "cells": cells, "relation_with_weight_ratio": relation,
           "end_jst": now_jst().isoformat(timespec="seconds")}
    write_json(run / "decision.json", out, indent=1)
    print(json.dumps({"gate": {k: (v["pass"] if isinstance(v, dict) else v) for k, v in gate.items()},
                      "labels_if_gate_passed": labels}, indent=1))
    return 0


def main() -> int:
    os.chdir(ROOT)
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("init")
    p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("run")
    p.add_argument("--run", required=True)
    p.add_argument("--budget-min", type=float, default=70.0)
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
