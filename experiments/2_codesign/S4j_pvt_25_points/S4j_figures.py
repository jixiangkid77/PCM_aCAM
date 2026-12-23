"""Figures of S4j (from the stored outputs only; nothing is recomputed).

    python experiments/S4j_figures.py --run results/S4j_<stamp> --s4h results/S4h_<stamp>

Writes figures/S4j_pvt_extended.{png,pdf}:
  (a) error / (guard x target) of the tt designs U* and M* at 0.1, 0.2 and 0.3 LSB at each of the 25 points
      (J2 limit 1.10 for both; crosses: J2 failures, by error or clipping); sf is fast nMOS / slow pMOS
      and fs slow nMOS / fast pMOS (SkyWater corner files);
  (b) cell area per target: tt designs, worst case over the 9 correlated points (S4h), worst case over the
      25 points (S4j main) and the joint selection with a nonlinear PCM (equal at every grid point);
  (c) Monte Carlo rms error against the law at tt/27 C and at the worst point of each cell (J1).
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED = "#333333", "#8a8a8a"
COL = {"U": "#999999", "M": "#0072B2"}
TCOL = {0.1: "#0072B2", 0.2: "#E69F00", 0.3: "#009E73"}
TARGETS = (0.1, 0.2, 0.3)


def tag(c: str, t: int) -> str:
    return f"{c}{'m' if t < 0 else ''}{abs(t)}"


def all_tags(cfg: dict) -> list:
    p = cfg["pvt"]
    out = [tag(c, t) for c in p["corners_correlated"] for t in p["temps_c"]]
    out += [tag(c, t) for c in p["corners_skewed"] for t in p["temps_c"]]
    out += [f"{b}_v{round(100 * v)}" for b in p["vdd_points"] for v in p["vdd_v"]]
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--s4h", required=True)
    a = ap.parse_args()
    run, s4h = ROOT / a.run, ROOT / a.s4h
    cfg = json.loads((run / "config_used.json").read_text())
    tags = all_tags(cfg)
    dec = json.loads((run / "decision.json").read_text())
    joint = json.loads((run / "joint_selection.json").read_text())
    hdec = json.loads((s4h / "decision.json").read_text())
    ttp = list(csv.DictReader(open(run / "tt_designs_pvt.csv", encoding="utf-8")))
    mc = list(csv.DictReader(open(run / "mc.csv", encoding="utf-8")))
    fails = {(float(t), r, p) for t, r, p in dec["J2_failures"]}

    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.color": INK, "ytick.color": INK})
    fig = plt.figure(figsize=(11.6, 6.4), dpi=200)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1], width_ratios=[1, 1])
    ax = fig.add_subplot(gs[0, :])
    bx = fig.add_subplot(gs[1, 0])
    cx = fig.add_subplot(gs[1, 1])

    # (a) tt designs over the 25 points
    x = np.arange(len(tags))
    for role, mk, dx in (("Ustar", "s", -0.15), ("Mstar", "o", 0.15)):
        for r_ in TARGETS:
            ys, fx, fy = [], [], []
            for i, tg in enumerate(tags):
                row = next((q for q in ttp if float(q["target_lsb"]) == r_ and q["role"] == role and q["pvt"] == tg), None)
                v = float(row["e_over_target"]) if row and row["e_over_target"] not in ("", "None") else np.nan
                ys.append(v)
                if (r_, role, tg) in fails:
                    fx.append(i + dx)
                    fy.append(v)
            lab = f"{'U*' if role == 'Ustar' else 'M*'}, {r_:g} LSB"
            ax.plot(x + dx, ys, mk, ms=3.6, mfc="none" if role == "Ustar" else TCOL[r_], mec=TCOL[r_], mew=0.9,
                    label=lab)
            ax.plot(fx, fy, "x", ms=6.5, color="#D55E00", mew=0.9)
    ax.plot([], [], "x", ms=6.5, color="#D55E00", mew=0.9, label="J2 failure (error or clipping)")
    for b in (8.5, 14.5):
        ax.axvline(b, color=MUTED, lw=0.6, ls=":")
    for xx, txt in ((4, "correlated corners, 1.8 V"), (11.5, "skewed corners, 1.8 V (sf: fast n / slow p)"), (19.5, "VDD 1.62 / 1.98 V")):
        ax.annotate(txt, (xx, 1.0), xycoords=("data", "axes fraction"), ha="center", va="bottom", fontsize=7,
                    color=MUTED)
    ax.axhline(1.10, color=MUTED, lw=0.7, ls="--")
    ax.annotate("J2 limit 1.10", (len(tags) - 0.45, 1.10), textcoords="offset points", xytext=(0, 2), ha="right",
                fontsize=6.3, color=MUTED)
    ax.set_xticks(x)
    ax.set_xticklabels([t.replace("_v", "\n") for t in tags], fontsize=6.3)
    ax.set_xlim(-0.6, len(tags) - 0.4)
    ax.set_ylim(0, 1.6)
    ax.set_ylabel("error / (guard x target)")
    ax.set_title("(a) designs signed off at tt, 27 C, 1.8 V, evaluated at the 25 points", fontsize=8.5, loc="left",
                 pad=12)
    ax.legend(frameon=False, fontsize=6.2, ncol=7, loc="upper left", bbox_to_anchor=(0, -0.2))

    # (b) area per target
    def area(b):
        return np.nan if b is None else b["area_um2"]
    groups = [("tt", lambda r_, k: area(dec["tt_selection"][f"{r_:g}"][k + "star"])),
              ("9 points (S4h)", lambda r_, k: area(next(q for q in hdec["H2_rows"] if q["target_lsb"] == r_)[k + "_wc"])),
              ("25 points", lambda r_, k: area(next(q for q in dec["J3"] if q["target_lsb"] == r_
                                                   and q["variant"] == "main")[k])),
              ("25 points,\nnonlinear PCM", lambda r_, k: area(next(q for q in joint if q["target_lsb"] == r_
                                                               and q["grid"] == "v1_b+0")[k]))]
    w = 0.38
    xt, xl = [], []
    for gi, (gname, fn) in enumerate(groups):
        for ti, r_ in enumerate(TARGETS):
            pos = gi * 4 + ti
            for k, off in (("U", -w / 2), ("M", w / 2)):
                v = fn(r_, k)
                bx.bar(pos + off, v, w, color=COL[k], edgecolor="white", lw=0.6,
                       label=("U (uniform upsizing)" if k == "U" else "M (equal-divider co-design)")
                       if gi == 0 and ti == 0 else None)
            xt.append(pos)
            xl.append(f"{r_:g}")
        bx.annotate(gname, (gi * 4 + 1, -0.2), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=7)
    bx.set_xticks(xt)
    bx.set_xticklabels(xl, fontsize=6.5)
    bx.set_ylabel("cell area (um$^2$)")
    bx.set_title("(b) cell area per target (LSB) and sign-off", fontsize=8.5, loc="left")
    bx.legend(frameon=False, fontsize=6.5, loc="upper left")

    # (c) Monte Carlo
    lo, hi = 0.05, 0.25
    xs = np.linspace(lo, hi, 10)
    cx.fill_between(xs, xs * 0.85, xs * 1.15, color="#eef3f8", lw=0, label="within 15 %")
    cx.plot(xs, xs, color=MUTED, lw=0.8, ls="--")
    for r in mc:
        tt_ = r["pvt"] == "tt27"
        mk = "o" if r["branch"] == "lower" else "^"
        cx.plot(float(r["pred_rms_lsb"]), float(r["sim_rms_lsb"]), mk, ms=4.2, mfc="none" if tt_ else "#0072B2",
                mec="#0072B2", mew=0.9)
    cx.plot([], [], "o", ms=4.2, color="#0072B2", label="lower branch")
    cx.plot([], [], "^", ms=4.2, color="#0072B2", label="upper branch")
    cx.plot([], [], "o", ms=4.2, mfc="none", mec=INK, label="open: tt, 27 C; filled: worst point")
    cx.set_xlim(lo, hi)
    cx.set_ylim(lo, hi)
    cx.set_xlabel("law (rms, LSB)")
    cx.set_ylabel("Monte Carlo, 1000 instances (rms, LSB)")
    cx.set_title(f"(c) error laws at PVT ({len(mc)} comparisons)", fontsize=8.5, loc="left")
    cx.legend(frameon=False, fontsize=6.3, loc="upper left")

    for z in (ax, bx, cx):
        for s_ in ("top", "right"):
            z.spines[s_].set_visible(False)
    fig.tight_layout(h_pad=2.2)
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"S4j_pvt_extended.{ext}", bbox_inches="tight")
    print("wrote", out / "S4j_pvt_extended.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
