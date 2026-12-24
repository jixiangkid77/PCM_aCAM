"""My own device sweeps and my own form of the two-point law, for the check R3d of S6d.

Written from experiments/S6d_protocol.md, the docstrings of experiments/S4q_law.py (definition of the two-point law),
src/pcm_acam/law_predict.py (sensitivities) and src/pcm_acam/pcm_iv.py (read s(V), replica rule), and the S4 / S4b
docstrings for clipping, footprint and static energy. The arithmetic is mine: one netlist per point holds every device
of a batch, and the expectation over the two switching deviations is taken over the squared error itself, level by
level, not over separate moments.

Definitions used here (x: input in units of the 16-level range, 1 LSB = 1/15):
  - G(l) = g_lo + (l/15)(g_hi - g_lo), l = 0..15; I(l) = G(l) D.
  - V_sw(T): gate voltage at which the pull-down (V_DS = VDD) carries 100 nA W/L. V_Y*(T): input at which the unloaded
    inverter gives V_sw. s: +-1 sigma central differences for the parameters vth0, toxe, voff, nfactor.
  - divider at V_DS = V_sw (lower) or V_Y* (upper): s_p(I) = -d ln I / d z_p and lambda(I) = -d ln I / d V_DS (+-5 mV)
    at the nominal gate voltage of the current I.
  - delta_P, delta_R: joint Gaussian from the same parameters (4 of the pull-down; 12 for the upper branch).
  - supply node, read s(V) = V0 sinh(V/V0), V0(l) = v0_ref (G(l)/12.5 uS)^beta:
        dx = (G/dG) [ rho - 1 + rho0 (sum_p (s_p,R(rho0 I) - s_p,P(I)) z_p + lambda_R(rho0 I) delta_R
                                      - lambda_P(I) delta_P) ],
        rho = a s(V_t - delta_R) / s(D - delta_P), rho0 = rho(0, 0).
    V_t is the PCM voltage of the supply rule: 'replica': V* with a s(V*; v0_ref) = s(D; v0_ref); 'linear': D / a.
    The nonlinear mean square is that of the linear law plus the difference between this expectation for s(V) and for
    a linear PCM under its own rule D / a (S4q_law.py: 'the nonlinear read enters as the difference').
  - linear PCM at the supply node: rho = (D - a delta_R)/(D - delta_P); the lower branch takes ln rho, the upper
    branch rho - 1.
  - input remap: dx = (G/dG) [ sum_p (s_p,R(aI) - s_p,P(I)) z_p + (lambda_R(aI) - 1/D) delta_R
                               - (lambda_P(I) - 1/D) delta_P ].
  - upper branch: nominal two-point residual r (map on the lower divider, upper divider at V_Y*), E[(X + r)^2].
  - quadrature: P = R: 4001 points on +-6 sigma; P != R: 801 points in delta_P times 12 Gauss-Hermite nodes in the part
    of delta_R independent of delta_P; points at or above 0.95 min(D, V_t) dropped, weights renormalized.
"""

from __future__ import annotations

import math
import time

import numpy as np

from pcm_acam.spice_iv import run_netlist

PARAMS = ("vth0", "toxe", "voff", "nfactor")
LSB = 15.0
LV = np.arange(16) / 15.0
G_REF = 12.5
NU = 0.049
DVDS = 0.005
C_OX = 8.3                    # fF/um^2 on 1 V of data line (S4 energy)
T_SENSE_NS = 331.1            # S4: static energy over 331.1 ns
G_MAX = 25.0
READS = [(v, b) for v in (2.0, 1.0, 0.6) for b in (-0.5, 0.0, 0.5)]
TEMPS = (-40, 27, 85)


def label(v0: float, beta: float) -> str:
    return f"v{v0:g}_b{beta:+g}"


COLS_LINEAR = ("e15", "e14", "e15_L6T", "e15_UINV", "e14_L6T", "e14_UINV")
COLS_NL = tuple(["e14_nl"] + [f"e15|{label(*g)}" for g in READS])
COLS_ERR = ("e15", "e14") + COLS_NL                 # the error columns of the groups


def drift(t_s: float, t0: float = 20.0) -> float:
    return ((t_s + t0) / t0) ** (-NU)


def parse(ks: str) -> tuple:
    fam, node, d, k, inv, w, l = ks.split("|")
    return fam, node, float(d), float(k), inv, float(w), float(l)


def pd_size(k: float) -> tuple:
    return round(0.42 * math.sqrt(k), 4), round(0.15 * math.sqrt(k), 4)


def foot(w: float, l: float) -> float:
    return (l + 0.58) * (w + 0.26)


def cell_area(w: float, l: float, k: float, iv: dict) -> float:
    return (2 * foot(w, l) + 2 * foot(*pd_size(k)) + foot(iv["wn"], iv["ln"]) + foot(iv["wp"], iv["lp"]))


def static_energy(node: str, d: float, w: float, l: float, v_lo: float, v_up: float, a: float, g: np.ndarray) -> float:
    gm = float(np.mean(g)) * 1e-6
    tot = 0.0
    for v in (v_lo, v_up):
        i, vs = (a * gm * d, v + d) if node == "dac_remap" else (gm * d, v + d / a)
        tot += i * vs * T_SENSE_NS * 1e6
    return tot + 2 * C_OX * w * l


# --------------------------------------------------------------------------------------------- the read and the rule
def s_read(v, v0: float):
    return np.asarray(v, float) if math.isinf(v0) else v0 * np.sinh(np.asarray(v, float) / v0)


def v_star(d: float, a: float, v0: float) -> float:
    """a s(V*) = s(D), solved by bisection (not by the closed form of the library)."""
    if math.isinf(v0):
        return d / a
    want = float(s_read(d, v0)) / a
    lo, hi = d, d / a + 1e-9
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if float(s_read(m, v0)) < want:
            lo = m
        else:
            hi = m
        if hi - lo < 1e-16:
            break
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------------------------- device sweeps
class Curve:
    """ln I against the gate voltage, the increasing part only; linear interpolation in ln I."""

    def __init__(self, vg: np.ndarray, cur: np.ndarray):
        y = np.log(np.maximum(cur, 1e-30))
        drop = np.flatnonzero(np.diff(y) <= 0)
        s = 0 if drop.size == 0 else int(drop[-1]) + 1
        self.v, self.y = vg[s:], y[s:]

    def volt(self, i):
        y = np.log(np.asarray(i, float))
        out = np.interp(y, self.y, self.v)
        return np.where((y < self.y[0]) | (y > self.y[-1]), np.nan, out)

    def amp(self, v):
        v = np.asarray(v, float)
        out = np.exp(np.interp(v, self.v, self.y))
        return np.where((v < self.v[0]) | (v > self.v[-1]) | ~np.isfinite(v), np.nan, out)


def _mm(p, s) -> str:
    return "" if p is None else " " + " ".join(f"mm_{q}={(s if q == p else 0):g}" for q in PARAMS)


VARIANTS = [(None, 0)] + [(p, s) for p in PARAMS for s in (1, -1)]       # nominal, then +-1 per parameter


class Point:
    """Every device quantity at one corner, temperature and supply, in two netlists."""

    def __init__(self, lib, temp: float, vdd: float, inverters: dict, step: float = 0.0005):
        self.lib, self.temp, self.vdd, self.inv = lib, temp, vdd, inverters
        self.stop, self.step = max(1.8, vdd), step
        self.pd, self.ys, self.div = {}, {}, {}
        self.seconds, self.netlists = 0.0, 0

    def _run(self, body: list, save: list) -> dict:
        t = time.time()
        net = ["* S6d own sweep", f'.include "{self.lib}"', f".temp {self.temp:g}", "vg g 0 0"] + body
        net += [".save v(g) " + " ".join(save), f".dc vg 0 {self.stop:.6g} {self.step:.6g}", ".end"]
        vec = run_netlist("\n".join(net) + "\n")
        self.seconds += time.time() - t
        self.netlists += 1
        return vec

    def prepare(self, rows: list) -> None:
        """rows: (k, inverter, W, L); fills pd, ys and div."""
        ks = sorted({r[0] for r in rows} - set(self.pd))
        pairs = sorted({(r[1], r[0]) for r in rows} - set(self.ys))
        invs = sorted({p[0] for p in pairs})
        if ks or invs:
            body, save = [f"vdd vdd 0 {self.vdd:.9g}"], []
            for i, k in enumerate(ks):
                w, l = pd_size(k)
                for j, (p, s) in enumerate(VARIANTS):
                    body += [f"vp{i}_{j} p{i}_{j} 0 {self.vdd:.9g}",
                             f"xp{i}_{j} p{i}_{j} g 0 0 sky130_fd_pr__nfet_01v8_lvt w={w:.6g} l={l:.6g}{_mm(p, s)}"]
                    save.append(f"i(vp{i}_{j})")
            for i, nm in enumerate(invs):
                iv = self.inv[nm]
                cases = [(None, 0, None, 0)] + [(p, s, None, 0) for p, s in VARIANTS[1:]] \
                    + [(None, 0, p, s) for p, s in VARIANTS[1:]]
                for j, (pn, sn, pp, sp) in enumerate(cases):
                    body += [f"xip{i}_{j} z{i}_{j} g vdd vdd sky130_fd_pr__{iv['p_dev']} w={iv['wp']:.6g} "
                             f"l={iv['lp']:.6g}{_mm(pp, sp)}",
                             f"xin{i}_{j} z{i}_{j} g 0 0 sky130_fd_pr__{iv['n_dev']} w={iv['wn']:.6g} "
                             f"l={iv['ln']:.6g}{_mm(pn, sn)}"]
                    save.append(f"v(z{i}_{j})")
            vec = self._run(body, save)
            g = vec["v(g)"]
            for i, k in enumerate(ks):
                w, l = pd_size(k)
                v = [float(Curve(g, -vec[f"i(vp{i}_{j})"]).volt(100e-9 * w / l)) for j in range(9)]
                self.pd[k] = {"v": v[0], "all": v,
                              "s": np.array([(v[1 + 2 * m] - v[2 + 2 * m]) / 2 for m in range(4)])}
            self._z = getattr(self, "_z", {})
            for i, nm in enumerate(invs):
                self._z[nm] = (g, [vec[f"v(z{i}_{j})"] for j in range(17)])
            for nm, k in pairs:
                g_, z = self._z[nm]

                def at(j, out):
                    return float(np.interp(-out, -z[j], g_))
                v = self.pd[k]["all"]
                sn = [(at(1 + 2 * m, v[0]) - at(2 + 2 * m, v[0])) / 2 for m in range(4)]
                sp = [(at(9 + 2 * m, v[0]) - at(10 + 2 * m, v[0])) / 2 for m in range(4)]
                sd = [(at(0, v[1 + 2 * m]) - at(0, v[2 + 2 * m])) / 2 for m in range(4)]
                self.ys[(nm, k)] = {"v": at(0, v[0]), "s": np.array(sn + sp + sd)}
        want = sorted({("lo", r[2], r[3], r[0]) for r in rows} | {("up", r[2], r[3], r[1], r[0]) for r in rows},
                      key=str)
        want = [x for x in want if x not in self.div]
        for c0 in range(0, len(want), 24):
            part = want[c0:c0 + 24]
            body, save = [], []
            for i, x in enumerate(part):
                vds = self.pd[x[3]]["v"] if x[0] == "lo" else self.ys[(x[3], x[4])]["v"]
                cases = [(p, s, vds) for p, s in VARIANTS] + [(None, 0, vds + DVDS), (None, 0, vds - DVDS)]
                for j, (p, s, v) in enumerate(cases):
                    body += [f"vd{i}_{j} d{i}_{j} 0 {v:.12g}",
                             f"xd{i}_{j} d{i}_{j} g 0 0 sky130_fd_pr__nfet_01v8 w={x[1]:.6g} l={x[2]:.6g}{_mm(p, s)}"]
                    save.append(f"i(vd{i}_{j})")
            vec = self._run(body, save)
            for i, x in enumerate(part):
                self.div[x] = [Curve(vec["v(g)"], -vec[f"i(vd{i}_{j})"]) for j in range(11)]

    def branch(self, side: str, k: float, inv: str, w: float, l: float) -> dict:
        if side == "lo":
            return {"v": self.pd[k]["v"], "s": self.pd[k]["s"], "c": self.div[("lo", w, l, k)]}
        return {"v": self.ys[(inv, k)]["v"], "s": self.ys[(inv, k)]["s"], "c": self.div[("up", w, l, inv, k)]}


def eps_sens(curves: list, i: np.ndarray):
    """(s_p(I) [4, n], lambda(I) [n])."""
    v = curves[0].volt(i)
    ln = [np.log(c.amp(v)) for c in curves]
    return (np.array([(ln[2 + 2 * m] - ln[1 + 2 * m]) / 2 for m in range(4)]), (ln[10] - ln[9]) / (2 * DVDS))


# --------------------------------------------------------------------------------------------- the law
_HX, _HW = np.polynomial.hermite_e.hermegauss(12)
_HW = _HW / _HW.sum()


def quad(d_p: np.ndarray, d_r: np.ndarray, limit: float, same: bool):
    """(delta_P, delta_R, weight), flat arrays."""
    var = float(np.dot(d_p, d_p))
    sp = math.sqrt(var)
    n = 4001 if same else 801
    x = np.linspace(-6 * sp, 6 * sp, n)
    ok = x < 0.95 * limit
    w = np.exp(-0.5 * (x / sp) ** 2) * ok
    last = np.flatnonzero(ok)[-1]
    w[0] *= 0.5
    w[last] *= 0.5
    if same:
        return x, x, w / w.sum()
    cov = float(np.dot(d_p, d_r))
    rest = math.sqrt(max(float(np.dot(d_r, d_r)) - cov * cov / var, 0.0))
    dp = np.repeat(x, 12)
    dr = np.repeat(x * cov / var, 12) + np.tile(rest * _HX, n)
    ww = np.repeat(w, 12) * np.tile(_HW, n) * (dr < 0.95 * limit)
    return dp, dr, ww / ww.sum()


def residual(lo_p, up_p, lo_r, up_r, i: np.ndarray, d: float, a: float, node: str, g_lo: float, dg: float):
    """Nominal error of the upper bound (x units): programmed on the shared line at P, read at R."""
    i_up = up_p[0].amp(lo_p[0].volt(i))
    f = a if node == "dac_remap" else 1.0
    g_back = lo_r[0].amp(up_r[0].volt(f * i_up)) / (f * d) * 1e6
    return (g_back - g_lo) / dg - LV


def row_values(pp: Point, pr: Point, ks: str, a: float, g_lo: float, g_hi: float, rule: str = "replica",
               reads=READS) -> dict:
    """The error columns of one row programmed at pp and read at pr after the drift factor a."""
    fam, node, d, k, inv, w, l = parse(ks)
    same = pp is pr
    dg = g_hi - g_lo
    g = g_lo + LV * dg
    i = g * 1e-6 * d
    level = {}
    lo_p, lo_r = pp.branch("lo", k, inv, w, l), pr.branch("lo", k, inv, w, l)
    for side in ("lo", "up"):
        bp, br = pp.branch(side, k, inv, w, l), pr.branch(side, k, inv, w, l)
        sp, lp = eps_sens(bp["c"], i)
        res = np.zeros(16)
        if side == "up" and not (node == "supply" and same):
            res = residual(lo_p["c"], bp["c"], lo_r["c"], br["c"], i, d, a, node, g_lo, dg)
        if node == "dac_remap":
            sr, lr = eps_sens(br["c"], a * i)
            z = np.outer(lr - 1.0 / d, br["s"]) - np.outer(lp - 1.0 / d, bp["s"])
            ms = np.sum((sr - sp) ** 2, axis=0) + np.sum(z * z, axis=1)
            level[(side, None)] = LSB * np.sqrt((g / dg) ** 2 * ms + res ** 2)
            continue

        def expect(f_of_level, sr, lr, r0, limit):
            """E[X^2] and E[X] per level for X = f + r0 (eps_R - eps_P)."""
            dp, dr, ww = quad(bp["s"], br["s"], limit, same)
            m2, m1 = np.empty(16), np.empty(16)
            for j in range(16):
                x = f_of_level(j, dp, dr) + r0[j] * (lr[j] * dr - lp[j] * dp)
                x = np.where(ww > 0, x, 0.0)
                m1[j] = np.dot(ww, x)
                m2[j] = np.dot(ww, x * x) + r0[j] ** 2 * np.sum((sr[:, j] - sp[:, j]) ** 2)
            return m2, m1
        sr, lr = eps_sens(br["c"], i)
        one = np.ones(16)
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            def f_ratio(j, dp, dr):
                return (d - a * dr) / (d - dp) - 1.0

            def f_log(j, dp, dr):
                return np.log((d - a * dr) / (d - dp))
            m2_r, m1_r = expect(f_ratio, sr, lr, one, d)
            m2_l, m1_l = expect(f_log, sr, lr, one, d) if side == "lo" else (m2_r, m1_r)
            q = g / dg
            level[(side, None)] = LSB * np.sqrt(np.maximum(q * q * m2_l + res * res + 2 * res * q * m1_l, 0.0))
            for v0r, beta in reads:
                vt = v_star(d, a, v0r) if rule == "replica" else d / a
                v0 = v0r * (g / G_REF) ** beta
                r0 = np.array([a * float(s_read(vt, x)) / float(s_read(d, x)) for x in v0])
                srn, lrn = eps_sens(br["c"], r0 * i)

                def f_nl(j, dp, dr):
                    return a * s_read(vt - dr, v0[j]) / s_read(d - dp, v0[j]) - 1.0
                m2_n, m1_n = expect(f_nl, srn, lrn, r0, min(d, vt))
                m2, m1 = m2_l + (m2_n - m2_r), m1_l + (m1_n - m1_r)
                level[(side, (v0r, beta))] = LSB * np.sqrt(np.maximum(q * q * m2 + res * res + 2 * res * q * m1, 0.0))

    def enc(read, n):
        return [float(np.sqrt(np.mean(level[(s, read)][:n] ** 2))) for s in ("lo", "up")]
    e15, e14 = enc(None, 16), enc(None, 15)
    out = {"e15": max(e15), "e14": max(e14), "e15_L6T": e15[0], "e15_UINV": e15[1], "e14_L6T": e14[0],
           "e14_UINV": e14[1]}
    for r in reads:
        rr = r if node == "supply" else None
        out[f"e15|{label(*r)}"] = max(enc(rr, 16))
        if r == (1.0, 0.0):
            out["e14_nl"] = max(enc(rr, 15))
    return out


def no_operating_point(pt: Point, ks: str, a: float, margin: float = 0.05) -> list:
    """Why a row has no operating point at pt: the data-line voltage at 30 uS, and at the supply node the branch supply
    V_sp + D / a, must stay `margin` below VDD (the limits of S4j)."""
    _, node, d, k, inv, w, l = parse(ks)
    why, top = [], pt.vdd - margin
    for side in ("lo", "up"):
        b = pt.branch(side, k, inv, w, l)
        v = float(b["c"][0].volt(30e-6 * d))
        if not v <= top:
            why.append(f"{side}: 30 uS at {v:.3f} V")
        if node == "supply" and not b["v"] + d / a <= top:
            why.append(f"{side}: supply {b['v'] + d / a:.3f} V")
    return why


def top_clipping(pt: Point, ks: str, g_lo: float, g_hi: float) -> dict:
    """c15 and c14: share of cells whose verified conductance exceeds 25 uS at the top level (15 or 14), the larger
    branch; the upper branch is verified on the shared data line."""
    fam, node, d, k, inv, w, l = parse(ks)
    g = (g_lo + LV * (g_hi - g_lo))[[14, 15]]
    i = g * 1e-6 * d
    lo, up = pt.branch("lo", k, inv, w, l), pt.branch("up", k, inv, w, l)
    out = np.zeros(2)
    for b, i_b in ((lo, i), (up, up["c"][0].amp(lo["c"][0].volt(i)))):
        s, lam = eps_sens(b["c"], i_b)
        sd = np.sqrt(np.sum(s * s, axis=0))
        sig = float(np.sqrt(np.dot(b["s"], b["s"])))
        x = np.linspace(-6 * sig, 6 * sig, 2001)
        ww = np.exp(-0.5 * (x / sig) ** 2)
        ww /= ww.sum()
        for j in range(2):
            g0 = i_b[j] / d * 1e6                     # conductance of the nominal instance
            p = np.ones_like(x)
            ok = x < d
            arg = (math.log(G_MAX / g0) + lam[j] * x[ok] + np.log1p(-x[ok] / d)) / sd[j]
            p[ok] = 0.5 * np.array([math.erfc(t / math.sqrt(2)) for t in arg])
            out[j] = max(out[j], float(np.dot(ww, p)))
    return {"c14": float(out[0]), "c15": float(out[1])}
