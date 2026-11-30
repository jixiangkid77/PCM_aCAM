"""S4b post hoc (not part of the frozen S4b decision): the programmability model with the shared-data-line offset of
the upper branch, and the selections it implies.

The frozen model assumes that threshold verify sees the nominal divider current G(theta) D in both branches. E4
programs both bounds at the target voltage V_t = M0(theta) taken from the nominal curve of the lower branch
(E4 CellModel.targets, map_curve = lower pool nominal). The upper divider sits at V_DS = V_Y* instead of V_sw, so
its nominal current at V_t is I_up,0(V_t), not G D. The programmed conductance is then higher by the factor
I_up,0(V_t) / (G D), which shifts the clipping margin:

    P_clip,up(theta) = E_delta[1 - Phi((ln(g_max / G) - off + lambda delta + ln(1 - delta / D)) / sqrt(sum_p s_p^2))]
    off = ln(I_up,0(M0(theta)) / (G(theta) D)),

with s_p and lambda evaluated at the actual current I_up,0(V_t). The lower branch is unchanged (off = 0 by
construction). Energy, error and area are taken from the frozen S4b cell space and U sweep; only the upper-branch
clipping is recomputed. The selection rules are the frozen ones with the corrected upper clipping; in addition U is
reported under the same clipping limit (the frozen rule exempts U). Nothing here has been evaluated in the system.

    python experiments/S4b_posthoc_clip_offset.py --run results/S4b_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.special import ndtr

import S4b_cell_system as s4b  # noqa: E402  (sets up the import paths)
from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

ROOT = s4b.ROOT
THETA, G_MAX, CLIP_MAX = s4b.THETA, s4b.G_MAX, s4b.CLIP_MAX
TARGETS = (0.1, 0.2, 0.3)


class CellModelOffset(s4b.CellModelS4b):
    def __init__(self, *a):
        super().__init__(*a)
        self._clip_off = {}

    def clip_upper_offset(self, lo_g, up_g, inv: str, k: float, d: float):
        """Upper-branch P_clip per level with the shared-data-line offset; returns (p_clip, off)."""
        key = (tuple(lo_g), tuple(up_g), inv, k, d)
        if key in self._clip_off:
            return self._clip_off[key]
        lo = self.lo_curves(lo_g[0], lo_g[1], k)[0]
        curves = self.up_curves(up_g[0], up_g[1], inv, k)
        sig = self.ys(inv, k)["sigma_delta"]
        g = self.g_lo + THETA * self.dg
        with np.errstate(invalid="ignore", divide="ignore"):
            i_act = curves[0].i_at(lo.v_at(g * 1e-6 * d))
        off = np.log(i_act / (g * 1e-6 * d))
        s = s4b.eps_sensitivities(curves, i_act)
        sd = np.sqrt(sum(np.asarray(s[p]) ** 2 for p in s4b.MM_KEYS))
        lam = np.asarray(s["lambda"])
        delta = np.linspace(-6.0 * sig, 6.0 * sig, 2001)
        w = np.exp(-0.5 * (delta / sig) ** 2)
        w /= w.sum()
        out = np.empty(THETA.size)
        for i in range(THETA.size):
            if not np.isfinite(off[i]):
                out[i] = math.nan
                continue
            c = math.log(G_MAX / g[i]) - off[i]
            p = np.ones_like(delta)
            ok = delta < d
            arg = c + lam[i] * delta[ok] + np.log(1.0 - delta[ok] / d)
            p[ok] = 1.0 - ndtr(arg / sd[i]) if sd[i] > 1e-12 else (arg < 0).astype(float)
            out[i] = float(np.sum(w * p))
        self._clip_off[key] = (out, off)
        return out, off


def fnum(r, q):
    v = r.get(q, "")
    return float(v) if v not in ("", None) else math.nan


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    src = Path(a.run) if Path(a.run).is_absolute() else ROOT / a.run
    cfg, cfg4, cfg5, e3b, p0cfg, _ = s4b.load_cfgs()
    out = make_run_dir(ROOT / "results", "S4b_posthoc_clipoff", False)
    log = make_logger(out / "run.log")
    t0 = time.time()
    m = CellModelOffset(cfg4, e3b, p0cfg, log)
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    cj = json.loads((src / "cells.json").read_text())

    # 1. the S4b cells: frozen model, corrected model and the system measurement per level
    clip_meas = {(r["cell"], r["type"], int(r["level"])): r for r in csv.DictReader(open(src / "clip_levels.csv"))}
    rows_cells = []
    for c in cj["cells"]:
        pc, off = m.clip_upper_offset(c["lower"], c["upper"], c["inv"], float(c["k"]), float(c["d_v"]))
        for lev in (13, 14, 15):
            r = clip_meas[(c["id"], "UINV", lev)]
            rows_cells.append({"cell": c["id"], "level": lev, "offset_ln": float(off[lev]),
                               "frozen_model": float(r["predicted"]), "corrected_model": float(pc[lev]),
                               "measured": float(r["measured"]), "n_bounds": int(r["n_bounds"])})
    s4b.s4.write_csv(out / "upper_clip_cells.csv", rows_cells)

    def tol_ok(p, x):
        return abs(p - x) <= max(0.03, 0.25 * x)
    chk = {"frozen": sum(tol_ok(r["frozen_model"], r["measured"]) for r in rows_cells),
           "corrected": sum(tol_ok(r["corrected_model"], r["measured"]) for r in rows_cells),
           "n": len(rows_cells),
           "level15_frozen": sum(tol_ok(r["frozen_model"], r["measured"]) for r in rows_cells if r["level"] == 15),
           "level15_corrected": sum(tol_ok(r["corrected_model"], r["measured"]) for r in rows_cells if r["level"] == 15),
           "n15": sum(r["level"] == 15 for r in rows_cells)}
    log(f"upper clipping, model vs system (C_clip tolerance): {chk}")

    # 2. corrected upper clipping over the frozen cell space and U sweep
    space = list(csv.DictReader(open(src / "cell_space.csv")))
    for i, r in enumerate(space):
        lo_g = (float(r["lower_w"]), float(r["lower_l"]))
        up_g = (float(r["upper_w"]), float(r["upper_l"]))
        pc, off = m.clip_upper_offset(lo_g, up_g, r["inv"], float(r["k"]), float(r["d_v"]))
        r["p_clip_UINV_corr"] = float(pc[-1])
        r["off_top"] = float(off[-1])
        r["p_clip_top_corr"] = max(fnum(r, "p_clip_L6T"), r["p_clip_UINV_corr"])
        if i % 2000 == 0:
            log(f"cell space {i}/{len(space)} ({time.time() - t0:.0f} s)")
    usw = [r for r in csv.DictReader(open(src / "u_sweep.csv")) if r["feasible"] == "True"]
    for r in usw:
        geo = s4b.p0.pd_size(float(r["k"]))
        pc, off = m.clip_upper_offset(geo, geo, "INV_S", float(r["k"]), 0.2)
        r["p_clip_UINV_corr"] = float(pc[-1])
        r["p_clip_top_corr"] = max(fnum(r, "p_clip_L6T"), r["p_clip_UINV_corr"])

    def pick(rows, ok):
        c = [x for x in rows if ok(x)]
        return min(c, key=lambda x: (fnum(x, "area_um2"), fnum(x, "energy2_fJ"))) if c else None

    def select_u(r, limit=None):
        for k in sorted({float(x["k"]) for x in usw}):
            ok = [x for x in usw if float(x["k"]) == k and fnum(x, "e_cell") <= guard[x["node"]] * r
                  and (limit is None or x["p_clip_top_corr"] <= limit)]
            if ok:
                return min(ok, key=lambda x: fnum(x, "e_cell"))
        return None

    def desc(x, role, r, u):
        if x is None:
            return {"target_lsb": r, "role": role, "found": False}
        d = {"target_lsb": r, "role": role, "found": True, "node": x["node"], "d_v": fnum(x, "d_v"), "k": fnum(x, "k"),
             "inv": x.get("inv", "INV_S"), "e_cell": fnum(x, "e_cell"), "area_um2": fnum(x, "area_um2"),
             "energy2_fJ": fnum(x, "energy2_fJ"), "p_clip_L6T": fnum(x, "p_clip_L6T"),
             "p_clip_UINV_frozen": fnum(x, "p_clip_UINV"), "p_clip_UINV_corr": x["p_clip_UINV_corr"]}
        if "lower_w" in x:
            d.update({"lower": f"{x['lower_w']}/{x['lower_l']}", "upper": f"{x['upper_w']}/{x['upper_l']}"})
        if u is not None:
            d["area_ratio_to_U"] = d["area_um2"] / fnum(u, "area_um2")
        return d

    sel = []
    for r in TARGETS:
        u = select_u(r)                          # frozen U rule (no clipping limit)
        u_lim = select_u(r, CLIP_MAX)            # U held to the same corrected limit
        cap = fnum(u, "energy2_fJ") if u else math.inf
        err = lambda x, r=r: fnum(x, "e_cell") <= guard[x["node"]] * r  # noqa: E731
        m_frozen = pick(space, lambda x: err(x) and fnum(x, "p_clip_top") <= CLIP_MAX and fnum(x, "energy2_fJ") <= cap)
        m_corr = pick(space, lambda x: err(x) and x["p_clip_top_corr"] <= CLIP_MAX and fnum(x, "energy2_fJ") <= cap)
        m_corr_nocap = pick(space, lambda x: err(x) and x["p_clip_top_corr"] <= CLIP_MAX)
        cap_l = fnum(u_lim, "energy2_fJ") if u_lim else math.inf
        m_corr_ulim = pick(space, lambda x: err(x) and x["p_clip_top_corr"] <= CLIP_MAX and fnum(x, "energy2_fJ") <= cap_l)
        n_feas = sum(1 for x in space if err(x) and x["p_clip_top_corr"] <= CLIP_MAX and fnum(x, "energy2_fJ") <= cap)
        for role, x, ref in (("U (frozen rule)", u, None), ("U with clipping limit", u_lim, None),
                             ("M (frozen model)", m_frozen, u), ("M (corrected clipping)", m_corr, u),
                             ("M (corrected clipping, no energy cap)", m_corr_nocap, u),
                             ("M (corrected clipping) vs U with limit", m_corr_ulim, u_lim)):
            d = desc(x, role, r, ref)
            if role == "M (corrected clipping)":
                d["n_feasible"] = n_feas
            sel.append(d)
            log(f"r* {r}: {role}: {d}")
    s4b.s4.write_csv(out / "selections.csv", sel)
    write_json(out / "summary.json", {
        "source_run": str(src.relative_to(ROOT)), "clip_check": chk, "selections": sel,
        "script_sha256": sha256_file(Path(__file__).resolve()), "end_jst": now_jst().isoformat(timespec="seconds"),
        "elapsed_s": round(time.time() - t0, 1)})
    log(f"done ({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
