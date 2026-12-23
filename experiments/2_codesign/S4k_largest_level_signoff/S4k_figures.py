"""Figures of S4k (from the stored outputs only; nothing is recomputed).

    python experiments/S4k_figures.py --run results/S4k_<stamp> --maxclip results/S4k_posthoc_maxclip_<stamp> \
        --trimnl results/S4k_posthoc_trim_nl_<stamp>

Writes figures/S4k_signoff_rules.{png,pdf}:
  (a) per-dataset system error against the law without and with the clipping term (K18, 155 pairs);
  (b) cell area of U and M at tt under three sign-off rules: uniform levels (U*, M*), largest per-level error (Umax,
      Mmax; K16) and largest per-level error with the clipping term (Uq, Mq; post hoc);
  (c) area ratio M_wc / U_wc over the 25 PVT points with the clipping constraint kept, removed for U only and removed
      for both (K19), for a linear PCM and (post hoc) a nonlinear PCM with V0_ref = 1 V.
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
from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED = "#333333", "#8a8a8a"
COL = {"U": "#999999", "M": "#0072B2"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--maxclip", required=True)
    ap.add_argument("--trimnl", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    k18 = list(csv.DictReader(open(run / "k18_clipping_term.csv", encoding="utf-8")))
    dv = json.loads((run / "cells.json").read_text())["design_values"]
    mq = json.loads((ROOT / a.maxclip / "selection.json").read_text())
    pvt = json.loads((run / "pvt_selection.json").read_text())["rows"]
    tnl = json.loads((ROOT / a.trimnl / "selection.json").read_text())

    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.color": INK, "ytick.color": INK})
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(11.6, 3.7), dpi=200, gridspec_kw={"width_ratios": [1, 1.1, 1]})

    lo, hi = 0.02, 0.5
    xs = np.geomspace(lo, hi, 20)
    ax.fill_between(xs, xs * 0.9, xs * 1.1, color="#eef3f8", lw=0, label="within 10 %")
    ax.plot(xs, xs, color=MUTED, lw=0.8, ls="--")
    dig = [r for r in k18 if r["dataset"] == "digits"]
    oth = [r for r in k18 if r["dataset"] != "digits"]
    for rows, mk, lab in ((oth, "o", "other datasets"), (dig, "s", "digits")):
        ax.plot([float(r["pred_noclip_lsb"]) for r in rows], [float(r["system_lsb"]) for r in rows], mk, ms=3.2,
                mfc="none", mec=MUTED, mew=0.6, label=f"{lab}, without clipping term")
        ax.plot([float(r["pred_clip_lsb"]) for r in rows], [float(r["system_lsb"]) for r in rows], mk, ms=3.2,
                color="#0072B2", mec="white", mew=0.3, label=f"{lab}, with clipping term")
    for axis in (ax.xaxis, ax.yaxis):
        tk = [0.02, 0.05, 0.1, 0.2, 0.5]
        axis.set_major_locator(FixedLocator(tk))
        axis.set_major_formatter(FixedFormatter([f"{t:g}" for t in tk]))
        axis.set_minor_formatter(NullFormatter())
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(FixedLocator([0.02, 0.05, 0.1, 0.2, 0.5]))
        axis.set_major_formatter(FixedFormatter(["0.02", "0.05", "0.1", "0.2", "0.5"]))
        axis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("law (LSB)")
    ax.set_ylabel("system error on the dataset (LSB)")
    ax.set_title(f"(a) clipping term in the laws ({len(k18)} pairs)", fontsize=8.5, loc="left")
    ax.legend(frameon=False, fontsize=5.8, loc="upper left")

    targets = (0.05, 0.1, 0.2, 0.3)
    tag = {0.05: "r005", 0.1: "r010", 0.2: "r020", 0.3: "r030"}
    rules = [("uniform", lambda r, f: dv.get(f"{tag[r]}|{f}star")),
             ("max level", lambda r, f: dv.get(f"{tag[r]}|{f}max")),
             ("max level\n+ clipping", lambda r, f: next(x for x in mq if x["target_lsb"] == r)[f"{f}q"])]
    w = 0.38
    xt, xl = [], []
    for gi, (rname, fn) in enumerate(rules):
        for ti, r in enumerate(targets):
            pos = gi * 5 + ti
            for f, off in (("U", -w / 2), ("M", w / 2)):
                b = fn(r, f)
                v = b["area_um2"] if b else 0.0
                bx.bar(pos + off, v, w, color=COL[f], edgecolor="white", lw=0.6,
                       label=("U (uniform upsizing)" if f == "U" else "M (equal-divider co-design)") if gi == 0 and ti == 0 else None)
                if b is None:
                    bx.annotate("no U", (pos + off, 0.8), ha="center", va="bottom", fontsize=5.5, color=MUTED, rotation=90)
            xt.append(pos)
            xl.append(f"{r:g}")
        bx.annotate(rname, (gi * 5 + 1.5, -0.2), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=7)
    bx.set_xticks(xt)
    bx.set_xticklabels(xl, fontsize=6.5)
    bx.set_ylabel("cell area (um$^2$)")
    bx.set_title("(b) tt sign-off rule and cell area, per target (LSB)", fontsize=8.5, loc="left")
    bx.legend(frameon=False, fontsize=6.3, loc="upper left")

    var = ("keep", "trim_U", "trim_both")
    vlab = {"keep": "clipping kept", "trim_U": "U trimmed (ideal)", "trim_both": "both trimmed"}
    xpos = np.arange(2)
    for vi, v in enumerate(var):
        lin = [next(x for x in pvt if x["variant"] == v and x["target_lsb"] == r)["area_ratio"] for r in (0.2, 0.3)]
        nl = [next(x for x in tnl if x["grid"] == "v1_b+0" and x["variant"] == v and x["target_lsb"] == r)["area_ratio"]
              for r in (0.2, 0.3)]
        c_ = ("#0072B2", "#E69F00", "#009E73")[vi]
        cx.bar(xpos * 3 + vi * 0.8 - 0.8, lin, 0.36, color=c_, label=f"{vlab[v]}, linear PCM")
        cx.bar(xpos * 3 + vi * 0.8 - 0.8 + 0.38, nl, 0.36, color=c_, alpha=0.45, hatch="///", edgecolor="white",
               label=f"{vlab[v]}, nonlinear (V0 1 V)")
    cx.axhline(0.80, color=MUTED, lw=0.8, ls=":")
    cx.axhline(1.0, color=MUTED, lw=0.6, ls="-")
    cx.annotate("0.80", (4.3, 0.80), textcoords="offset points", xytext=(0, 2), fontsize=6.5, color=MUTED)
    cx.set_xticks(xpos * 3 + 0.0)
    cx.set_xticklabels(["0.2 LSB", "0.3 LSB"])
    cx.set_ylabel("area M_wc / U_wc (25 PVT points)")
    cx.set_ylim(0, 1.6)
    cx.set_title("(c) baseline clipping remedy over PVT", fontsize=8.5, loc="left")
    cx.legend(frameon=False, fontsize=5.6, loc="upper left", ncol=1)

    for z in (ax, bx, cx):
        for s_ in ("top", "right"):
            z.spines[s_].set_visible(False)
    fig.tight_layout()
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"S4k_signoff_rules.{ext}", bbox_inches="tight")
    print("wrote", out / "S4k_signoff_rules.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
