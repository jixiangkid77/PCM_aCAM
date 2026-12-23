"""Figures of S4f (from the stored outputs only; nothing is recomputed).

    python experiments/S4f_figures.py --run results/S4f_<stamp>

Writes figures/S4f_attribution.{png,pdf}:
  (a) for every distinct selected M* and B* cell, the design-time predictions against the system bound error (all
      bounds, 1 y, uniform drift, worse type, at the cell's node): the law-based design error (uniform over levels, the
      sign-off metric), the same laws weighted by the measured level histogram (K1 prediction) and the residual-aware
      static-mismatch proxy calibrated on P1. The band is the K9 window of +-15 % around the law-based design error.
  (b) per target, the system error of M* and B* divided by the target, with the 1.10 limit used for M* and U*.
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
INK = "#333333"
MUTED = "#8a8a8a"
LAW = "#0072B2"
PROXY = "#D55E00"
LABEL_OFFSET = {"Mstare_r030": (4, -10), "Bstarf_r020": (4, -9), "Bstarf_r030": (-6, 4)}
ROLE = {"Mstar": ("M* (laws)", "#0072B2", "o"), "Bstar": ("B* (P1 proxy)", "#E69F00", "s")}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    cfg = json.loads((run / "config_used.json").read_text())
    cj = json.loads((run / "cells.json").read_text())
    rows = list(csv.DictReader(open(run / "attribution.csv", encoding="utf-8")))

    # level-weighted law prediction (K1 'pred', worse type at the chosen node) from the run that evaluated each cell
    src = {c["id"]: run for c in cj["cells"]}
    for cid, s in cj["reused"].items():
        src[cid] = ROOT / cfg["reuse"][f"{s.lower()}_run"]
    weighted = {}
    for d_ in set(src.values()):
        for r in json.loads((d_ / "decision.json").read_text())["K1"]["rows"]:
            if r["chosen"]:
                weighted[r["cell"]] = max(weighted.get(r["cell"], 0.0), float(r["pred_lsb"]))

    cells = {}
    for r in rows:
        cells.setdefault(r["cell"], r)
    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.color": INK, "ytick.color": INK})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.6, 3.6), dpi=200, gridspec_kw={"width_ratios": [1.15, 1]})

    lo, hi = 0.015, 0.5
    xs = np.geomspace(lo, hi, 50)
    ax.fill_between(xs, xs / 1.15, xs / 0.85, color="#e8eef5", lw=0, label="K9 window (law within 15 %)")
    ax.plot(xs, xs, color=MUTED, lw=0.8, ls="--")
    for i, (cid, r) in enumerate(sorted(cells.items(), key=lambda kv: float(kv[1]["system_lsb"]))):
        s = float(r["system_lsb"])
        ax.plot(s, float(r["law_lsb"]), "o", color=LAW, ms=5.5, mec="white", mew=0.6,
                label="laws, uniform over levels (sign-off)" if i == 0 else None)
        if cid in weighted:
            ax.plot(s, weighted[cid], "o", mfc="none", mec=LAW, ms=7, mew=0.9,
                    label="laws, weighted by level occupancy" if i == 0 else None)
        ax.plot(s, float(r["proxy_lsb"]), "^", color=PROXY, ms=5.5, mec="white", mew=0.6,
                label="static proxy calibrated on P1" if i == 0 else None)
        ax.annotate(cid + ("*" if r["new"] == "True" else ""), (s, float(r["proxy_lsb"])), textcoords="offset points",
                    xytext=LABEL_OFFSET.get(cid, (4, -9)), fontsize=6.5, color=MUTED,
                    ha="right" if LABEL_OFFSET.get(cid, (4, 0))[0] < 0 else "left")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ticks = [0.02, 0.05, 0.1, 0.2, 0.5]
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(FixedLocator(ticks))
        axis.set_major_formatter(FixedFormatter([f"{t:g}" for t in ticks]))
        axis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("system bound error (LSB)")
    ax.set_ylabel("design-time prediction (LSB)")
    ax.set_title("(a) prediction against system (* new in S4f)", fontsize=8.5, loc="left")
    ax.legend(frameon=False, fontsize=6.6, loc="upper left")
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)

    targets = sorted({float(r["target_lsb"]) for r in rows})
    xpos = np.arange(len(targets))
    for j, role in enumerate(("Mstar", "Bstar")):
        lab, col, mk = ROLE[role]
        v = [next(float(r["sys_over_target"]) for r in rows if float(r["target_lsb"]) == t and r["role"] == role)
             for t in targets]
        off = -0.12 if j == 0 else 0.12
        bx.vlines(xpos + off, 0, v, color=col, lw=2.0)
        bx.plot(xpos + off, v, mk, color=col, ms=6, mec="white", mew=0.6, label=lab)
        for x_, y_ in zip(xpos + off, v):
            bx.annotate(f"{y_:.2f}", (x_, y_), textcoords="offset points", xytext=(0, 4), ha="center", fontsize=6.6)
    bx.axhline(1.10, color=MUTED, lw=0.8, ls="--")
    bx.annotate("1.10 x target", (0.3, 1.10), textcoords="offset points", xytext=(0, 3), ha="left",
                fontsize=6.6, color=MUTED)
    bx.set_xticks(xpos)
    bx.set_xticklabels([f"{t:g}" for t in targets])
    bx.set_xlim(-0.5, len(targets) - 0.5)
    bx.set_ylim(0, 2.15)
    bx.set_xlabel("error target (LSB)")
    bx.set_ylabel("system error / target")
    bx.set_title("(b) signed-off cells in the system", fontsize=8.5, loc="left")
    bx.legend(frameon=False, fontsize=6.8, loc="upper right")
    for s_ in ("top", "right"):
        bx.spines[s_].set_visible(False)

    fig.tight_layout()
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"S4f_attribution.{ext}", bbox_inches="tight")
    print("wrote", out / "S4f_attribution.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
