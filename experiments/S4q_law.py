"""First-order re-exposure laws for a cell programmed at one PVT point (P) and read at another (R).

The isothermal laws (law_predict, E3b_upper_branch, pcm_iv) assume that threshold verify and the read happen at the
same point. Here the verify absorbs each instance's state at P, and the read happens at R after a uniform drift a with
the references tracking the nominal devices at R (V_SL = V_sp,nom(R) + D_eff, input map from the nominal lower divider
at R). The mismatch draws are the same instance at both points, so every deviation is a linear function of the same
standard-normal PDK parameters z:

    divider:          eps_T(I) = sum_p s_p(I; T) z_p + lambda(I; T) delta_T
    switching point:  delta_T  = sum_q d_q(T) z_q          (pull-down for the lower branch; for the upper branch the
                                                              12 parameters of inverter and pull-down that set V_Y*)

Input remap (PCM read at D, read current a I):
    dx = (G/dG) [ eps_R(aI) - eps_P(I) - (delta_R - delta_P) / D ]                      (Gaussian, first order)
Supply node, linear PCM (V_SL = V_sp,nom(R) + D/a, read current I):
    lower:  dx = (G/dG) [ eps_R(I) - eps_P(I) + ln((D - a delta_R) / (D - delta_P)) ]
    upper:  dx = (G/dG) [ eps_R(I) - eps_P(I) + (D - a delta_R) / (D - delta_P) - 1 ]
Supply node, PCM read s(V) = V0 sinh(V/V0) (pcm_iv, linear supply rule V_t = D/a):
    dx = (G/dG) [ rho(delta_P, delta_R) - 1 + rho0 (eps_R(rho0 I) - eps_P(I)) ],
    rho = a s(V_t - delta_R) / s(D - delta_P), rho0 = rho(0, 0);
  as in the isothermal model, the nonlinear read enters as the difference of this expectation for s(V) and for a
  linear PCM, added to the mean square of the linear law.
Upper branch, nominal part: the input map is built from the lower divider while the upper divider sits at V_Y*.
Programmed at P and read at R, the nominal upper cell is off by the residual of the two-point map (for the input remap
at P = R this is the shared-data-line residual of the isothermal model; at the supply node it is zero at P = R). It
enters as a deterministic mean: E[(X + res)^2] = E[X^2] + 2 res E[X] + res^2.

With P = R every expression reduces to the isothermal one: the remap and divider terms algebraically, the supply-node
expectations through the same trapezoid rule in delta (4001 points on [-6 sigma, 6 sigma], points at or above 0.95 of
the limit dropped, weights renormalized). For P != R the expectation over (delta_P, delta_R) uses the trapezoid rule
in delta_P (801 points) and Gauss-Hermite nodes for the part of delta_R that is independent of delta_P.
"""

from __future__ import annotations

from collections import OrderedDict
from typing import Dict, Optional

import numpy as np

from pcm_acam.law_predict import eps_sensitivities
from pcm_acam.pcm_iv import rho as rho_pcm, s_of_v, v0_of_g
from pcm_acam.spice_iv import MM_KEYS

LSB = 15.0
THETA = np.arange(16) / 15.0
N_SAME = 4001           # trapezoid points in delta at P = R (as the isothermal laws)
N_PAIR = 801            # trapezoid points in delta_P for P != R
N_HERMITE = 12          # Gauss-Hermite nodes for the part of delta_R independent of delta_P

_GH_X, _GH_W = np.polynomial.hermite_e.hermegauss(N_HERMITE)
_GH_W = _GH_W / _GH_W.sum()


def dvec_lower(pd: dict) -> np.ndarray:
    """Pull-down switching-voltage sensitivities (V per standard deviation), order MM_KEYS."""
    return np.array([pd[f"dvsw_d{k}"] for k in MM_KEYS], float)


def dvec_upper(ys: dict) -> np.ndarray:
    """V_Y* sensitivities to the inverter nMOS, inverter pMOS and pull-down parameters (12)."""
    return np.array([ys[f"dvy_dinvn_{k}"] for k in MM_KEYS] + [ys[f"dvy_dinvp_{k}"] for k in MM_KEYS]
                    + [ys[f"dvy_dpd_{k}"] for k in MM_KEYS], float)


class Grid:
    """Quadrature nodes (delta_P, delta_R) and normalized weights for the joint Gaussian of the two deviations."""

    def __init__(self, d_p: np.ndarray, d_r: np.ndarray, limit: float, same: bool):
        sp2 = float(d_p @ d_p)
        sp = float(np.sqrt(sp2))
        n = N_SAME if same else N_PAIR
        dp = np.linspace(-6.0 * sp, 6.0 * sp, n)
        if same:
            dr = dp[:, None]
            wq = np.ones(1)
        else:
            c = float(d_p @ d_r)
            sr2 = float(d_r @ d_r)
            beta = c / sp2
            gam = float(np.sqrt(max(sr2 - c * c / sp2, 0.0)))
            dr = beta * dp[:, None] + gam * _GH_X[None, :]
            wq = _GH_W
        keep_p = dp < 0.95 * limit
        last = int(np.nonzero(keep_p)[0][-1])
        tw = np.zeros(n)
        tw[:last + 1] = 1.0
        tw[0] *= 0.5
        tw[last] *= 0.5
        w = (tw * np.exp(-0.5 * (dp / sp) ** 2))[:, None] * wq[None, :]
        w = np.where(dr < 0.95 * limit, w, 0.0)
        self.w = w / w.sum()
        self.dp = np.broadcast_to(dp[:, None], dr.shape)
        self.dr = dr
        self.e_pp = float(np.sum(self.w * self.dp * self.dp))
        self.e_rr = float(np.sum(self.w * self.dr * self.dr))
        self.e_pr = float(np.sum(self.w * self.dp * self.dr))

    def moments(self, f: np.ndarray):
        """E[f], E[f^2], E[delta_P f], E[delta_R f]."""
        f = np.where(self.w > 0, f, 0.0)
        wf = self.w * f
        return float(wf.sum()), float(np.sum(wf * f)), float(np.sum(wf * self.dp)), float(np.sum(wf * self.dr))

    def lam_terms(self, lam_r: np.ndarray, lam_p: np.ndarray, mp: float, mr: float):
        """E[L^2] and E[L f] for L = lam_r delta_R - lam_p delta_P (per level)."""
        e2 = lam_r * lam_r * self.e_rr + lam_p * lam_p * self.e_pp - 2.0 * lam_r * lam_p * self.e_pr
        ef = lam_r * mr - lam_p * mp
        return e2, ef


_GRIDS: "OrderedDict[tuple, Grid]" = OrderedDict()
_MOMENTS: "OrderedDict[tuple, tuple]" = OrderedDict()
_CACHE_MAX = 400


def grid_for(d_p: np.ndarray, d_r: np.ndarray, limit: float, same: bool) -> Grid:
    """Cached quadrature grid: it depends only on the switching-point sensitivities, the limit and P = R, so rows that
    share the pull-down (and inverter) share it."""
    key = (d_p.tobytes(), d_r.tobytes(), float(limit), bool(same))
    q = _GRIDS.get(key)
    if q is None:
        q = Grid(d_p, d_r, limit, same)
        q.key = key
        _GRIDS[key] = q
        if len(_GRIDS) > _CACHE_MAX:
            _GRIDS.popitem(last=False)
    else:
        _GRIDS.move_to_end(key)
    return q


def moments_of(q: Grid, tag: tuple, make_f) -> tuple:
    """Cached moments of one integrand on one grid (the integrands depend only on D, a and V0)."""
    key = (q.key, tag)
    m = _MOMENTS.get(key)
    if m is None:
        m = q.moments(make_f())
        _MOMENTS[key] = m
        if len(_MOMENTS) > 20 * _CACHE_MAX:
            _MOMENTS.popitem(last=False)
    return m


def remap_ms(curves_p, curves_r, dvp: np.ndarray, dvr: np.ndarray, g: np.ndarray, dg: float, d_v: float,
             a: float) -> np.ndarray:
    """Per-level mean square (x units^2), input remap, programmed at P and read at R."""
    i_t = g * 1e-6 * d_v
    sp = eps_sensitivities(curves_p, i_t)
    sr = eps_sensitivities(curves_r, a * i_t)
    var_div = sum((np.asarray(sr[k]) - np.asarray(sp[k])) ** 2 for k in MM_KEYS)
    c = (np.outer(np.asarray(sr["lambda"]), dvr) - np.outer(np.asarray(sp["lambda"]), dvp)
         - ((dvr - dvp) / d_v)[None, :])
    return (g / dg) ** 2 * (var_div + np.sum(c * c, axis=1))


def supply_linear_ms(curves_p, curves_r, dvp, dvr, g, dg, d_v, a, form: str, same: bool):
    """Per-level mean square and mean (x units), supply node, linear PCM; form 'ln' (lower) or 'r1' (upper)."""
    i_t = g * 1e-6 * d_v
    sp = eps_sensitivities(curves_p, i_t)
    sr = eps_sensitivities(curves_r, i_t)
    var_div = sum((np.asarray(sr[k]) - np.asarray(sp[k])) ** 2 for k in MM_KEYS)
    lp, lr = np.asarray(sp["lambda"]), np.asarray(sr["lambda"])
    q = grid_for(dvp, dvr, d_v, same)

    def make_f():
        with np.errstate(invalid="ignore", divide="ignore"):
            r = (d_v - a * q.dr) / (d_v - q.dp)
            return np.log(r) if form == "ln" else r - 1.0
    m1, m2, mp, mr = moments_of(q, ("lin", form, float(d_v), float(a)), make_f)
    e2, ef = q.lam_terms(lr, lp, mp, mr)
    ms = (g / dg) ** 2 * (var_div + e2 + 2.0 * ef + m2)
    return ms, (g / dg) * m1


def supply_nonlinear_ms(curves_p, curves_r, dvp, dvr, g, dg, d_v, a, vt, v0_theta, same: bool):
    """Per-level mean square and mean (x units), supply node, PCM read s(V) (pcm_iv form), linear supply rule."""
    i_t = g * 1e-6 * d_v
    rho0 = np.array([float(rho_pcm(0.0, vt, d_v, a, v0)) for v0 in v0_theta])
    sp = eps_sensitivities(curves_p, i_t)
    sr = eps_sensitivities(curves_r, rho0 * i_t)
    var_div = sum((np.asarray(sr[k]) - np.asarray(sp[k])) ** 2 for k in MM_KEYS)
    lp, lr = np.asarray(sp["lambda"]), np.asarray(sr["lambda"])
    q = grid_for(dvp, dvr, min(d_v, vt), same)
    ms, mean = np.empty_like(g), np.empty_like(g)
    for i, v0 in enumerate(v0_theta):
        def make_f(v0=v0):
            with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                return a * s_of_v(vt - q.dr, v0) / s_of_v(d_v - q.dp, v0) - 1.0
        m1, m2, mp, mr = moments_of(q, ("nl", float(d_v), float(a), float(vt), float(v0)), make_f)
        e2, ef = q.lam_terms(np.array([rho0[i] * lr[i]]), np.array([rho0[i] * lp[i]]), mp, mr)
        ms[i] = (g[i] / dg) ** 2 * (rho0[i] ** 2 * var_div[i] + float(e2[0]) + 2.0 * float(ef[0]) + m2)
        mean[i] = (g[i] / dg) * m1
    return ms, mean


def residual_two_point(lo_p, up_p, lo_r, up_r, g: np.ndarray, g_lo: float, dg: float, d_v: float, a: float,
                       node: str, same: bool) -> np.ndarray:
    """Nominal upper-branch error (LSB) programmed at P and read at R, from the nominal lower and upper curves."""
    if node == "supply" and same:
        return np.zeros_like(g)
    with np.errstate(invalid="ignore", divide="ignore"):
        m0 = lo_p.v_at(g * 1e-6 * d_v)
        i_prog = up_p.i_at(m0)
        if node == "dac_remap":
            v_star = up_r.v_at(a * i_prog)
            gx = lo_r.i_at(v_star) / (a * d_v) * 1e6
        else:
            v_star = up_r.v_at(i_prog)
            gx = lo_r.i_at(v_star) / d_v * 1e6
    return LSB * ((gx - g_lo) / dg - THETA)


def branch_levels(mp, mr, side: str, geo, inv: str, k: float, d_v: float, node: str, a: float,
                  nl: Optional[list] = None, g_ref_us: float = 12.5) -> Dict[object, np.ndarray]:
    """Per-level rms (LSB) of one branch of one row, programmed at model mp and read at model mr.

    Returns {'linear': levels} and, for the supply node and a nonlinear grid, {(v0_ref, beta): levels}."""
    w, l = geo
    g = mp.g_lo + THETA * mp.dg
    dg = mp.dg
    same = mp is mr
    if side == "L6T":
        cp, cr = mp.lo_curves(w, l, k), mr.lo_curves(w, l, k)
        dvp, dvr = dvec_lower(mp.pd(k)), dvec_lower(mr.pd(k))
        form = "ln"
    else:
        cp, cr = mp.up_curves(w, l, inv, k), mr.up_curves(w, l, inv, k)
        dvp, dvr = dvec_upper(mp.ys(inv, k)), dvec_upper(mr.ys(inv, k))
        form = "r1"
    if node == "dac_remap":
        ms = remap_ms(cp, cr, dvp, dvr, g, dg, d_v, a)
        mean = np.zeros_like(g)
    else:
        ms, mean = supply_linear_ms(cp, cr, dvp, dvr, g, dg, d_v, a, form, same)
    res = np.zeros_like(g)
    if side == "UINV":
        res = residual_two_point(mp.lo_curves(w, l, k)[0], cp[0], mr.lo_curves(w, l, k)[0], cr[0], g, mp.g_lo, dg,
                                 d_v, a, node, same) / LSB
    out: Dict[object, np.ndarray] = {
        "linear": LSB * np.sqrt(np.maximum(ms + res * res + 2.0 * res * mean, 0.0))}
    if node == "supply" and nl:
        vt = d_v / a
        lin_ms, lin_mean = supply_nonlinear_ms(cp, cr, dvp, dvr, g, dg, d_v, a, vt, np.full(g.size, np.inf), same)
        for v0r, beta in nl:
            nms, nmean = supply_nonlinear_ms(cp, cr, dvp, dvr, g, dg, d_v, a, vt, v0_of_g(g, v0r, beta, g_ref_us),
                                             same)
            base = ms + (nms - lin_ms)
            mean_t = mean + (nmean - lin_mean)
            out[(float(v0r), float(beta))] = LSB * np.sqrt(np.maximum(base + res * res + 2.0 * res * mean_t, 0.0))
    return out
