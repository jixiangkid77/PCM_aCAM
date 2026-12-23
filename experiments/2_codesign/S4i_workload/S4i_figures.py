"""Figures of S4i (from the stored outputs only; nothing is recomputed).

    python experiments/S4i_figures.py --run results/S4i_<stamp>

Writes figures/S4i_workload.{png,pdf}:
  (a) threshold-level occupancy of each dataset (L6T bounds);
  (b) per-dataset system error against the law weighted with that dataset's occupancy, for 29 cells (K14);
  (c) system error / target on each dataset of M*, the own-workload sign-off and the leave-one-out sign-off,
      at 0.05 and 0.3 LSB (the targets where the designers differ).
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
DS = ["iris", "wine", "breast_cancer", "digits", "synthetic"]
DCOL = {"iris": "#E69F00", "wine": "#CC79A7", "breast_cancer": "#56B4E9", "digits": "#D55E00", "synthetic": "#009E73"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    occ = json.loads((run / "occupancy.json").read_text())["per_dataset"]
    k14 = list(csv.DictReader(open(run / "k14_per_dataset.csv", encoding="utf-8")))
    k15 = list(csv.DictReader(open(run / "k15_own.csv", encoding="utf-8")))
    k13 = list(csv.DictReader(open(run / "k13_loo.csv", encoding="utf-8")))
    rep = list(csv.DictReader(open(run / "reported_per_dataset.csv", encoding="utf-8")))

    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.color": INK, "ytick.color": INK})
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(11.6, 3.6), dpi=200, gridspec_kw={"width_ratios": [1, 1, 1.15]})

    for d in DS:
        h = np.asarray(occ[d]["L6T"], float)
        ax.plot(range(16), 100 * h / h.sum(), "o-", ms=3, lw=1.2, color=DCOL[d], label=d.replace("_", " "))
    ax.axvspan(11.5, 15.5, color="#f3f3f3", lw=0)
    ax.annotate("top levels", (13.5, 27), ha="center", fontsize=6.5, color=MUTED)
    ax.set_xticks([0, 3, 6, 9, 12, 15])
    ax.set_xlabel("threshold level")
    ax.set_ylabel("share of L6T bounds (%)")
    ax.set_title("(a) threshold occupancy per dataset", fontsize=8.5, loc="left")
    ax.legend(frameon=False, fontsize=6.3, loc="upper left")

    lo, hi = 0.02, 0.5
    xs = np.geomspace(lo, hi, 20)
    bx.fill_between(xs, xs * 0.9, xs * 1.1, color="#eef3f8", lw=0, label="within 10 %")
    bx.plot(xs, xs, color=MUTED, lw=0.8, ls="--")
    for d in DS:
        rows = [r for r in k14 if r["dataset"] == d]
        bx.plot([float(r["e_w_own_lsb"]) for r in rows], [float(r["system_lsb"]) for r in rows], "o", ms=3.2,
                color=DCOL[d], mec="white", mew=0.4, alpha=0.9)
    for r in k14:
        if r["pass"] != "True":
            bx.annotate(f"{r['cell']} ({r['dataset']})", (float(r["e_w_own_lsb"]), float(r["system_lsb"])),
                        textcoords="offset points", xytext=(-3, 2), ha="right", va="bottom", fontsize=6, color=MUTED)
    bx.set_xscale("log")
    bx.set_yscale("log")
    bx.set_xlim(lo, hi)
    bx.set_ylim(lo, hi)
    tk = [0.02, 0.05, 0.1, 0.2, 0.5]
    for axis in (bx.xaxis, bx.yaxis):
        axis.set_major_locator(FixedLocator(tk))
        axis.set_major_formatter(FixedFormatter([f"{t:g}" for t in tk]))
        axis.set_minor_formatter(NullFormatter())
    bx.set_xlabel("law weighted with the dataset's occupancy (LSB)")
    bx.set_ylabel("system error on the dataset (LSB)")
    bx.set_title(f"(b) per-workload accuracy ({len(k14)} pairs)", fontsize=8.5, loc="left")
    bx.legend(frameon=False, fontsize=6.3, loc="upper left")

    xpos = np.arange(len(DS))
    for r_, mk, off in ((0.05, "o", -0.1), (0.3, "s", 0.1)):
        def vals(rows, key=None):
            return [next((float(x["over_target"]) for x in rows if float(x["target_lsb"]) == r_ and x["dataset"] == d
                          and (key is None or x.get("role") == key)), np.nan) for d in DS]
        cx.plot(xpos + off, vals(rep, "Mstar"), mk, ms=5, mfc="none", mec=INK, mew=0.9,
                label=f"M* (uniform), {r_:g} LSB")
        cx.plot(xpos + off, vals(k15), mk, ms=5, color="#0072B2", label=f"own-workload sign-off, {r_:g} LSB")
        cx.plot(xpos + off, vals(k13), mk, ms=5, color="#D55E00", label=f"leave-one-out sign-off, {r_:g} LSB")
    cx.axhline(1.10, color=MUTED, lw=0.8, ls=":")
    cx.annotate("1.10", (len(DS) - 0.6, 1.10), textcoords="offset points", xytext=(0, 3), fontsize=6.5, color=MUTED)
    cx.set_xticks(xpos)
    cx.set_xticklabels([d.replace("breast_cancer", "breast c.") for d in DS], fontsize=7)
    cx.set_ylim(0.3, 1.8)
    cx.set_ylabel("system error / target")
    cx.set_title("(c) sign-off on each workload", fontsize=8.5, loc="left")
    cx.legend(frameon=False, fontsize=5.6, loc="upper left", ncol=2)

    for z in (ax, bx, cx):
        for s_ in ("top", "right"):
            z.spines[s_].set_visible(False)
    fig.tight_layout()
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"S4i_workload.{ext}", bbox_inches="tight")
    print("wrote", out / "S4i_workload.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
