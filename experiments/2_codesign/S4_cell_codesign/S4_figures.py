"""Figures of S4 (from the stored outputs only; nothing is recomputed).

    python experiments/S4_figures.py --run results/S4_<stamp>

Writes figures/S4_interval_area.{png,pdf}, figures/S4_rms_time.{png,pdf} and figures/S4_laws_system.{png,pdf}.
M_r020 and M_r030 are the same cell (the design phase selected it for both targets), so it is drawn once.
Every cell is drawn at its operating node: the chosen node for M and U (input remap), and for the E4 cells the node
with the longer interval (P1: supply, P3: input remap), as E5 compared them.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
YEAR = 31536000.0
DAY = 86400.0
# Okabe-Ito blue and vermillion for the two design families, a neutral grey for the E4 cells
COL = {"M": "#0072B2", "U": "#D55E00", "anchor": "#6B6B6B"}
# one entry per distinct cell: (cell id, label, line style)
CELLS = [("M_r010", "M, 0.1 LSB", "-"), ("M_r020", "M, 0.2 and 0.3 LSB", "--"),
         ("U_r020", "U, 0.2 LSB", "-"), ("U_r030", "U, 0.3 LSB", "--"),
         ("P1", "E4 cell P1", ":"), ("P3", "E4 cell P3", "-.")]
INK = "#333333"
NODE_OF = {"P1": "supply"}      # every other cell: dac_remap
MARK = {"dac_remap": "o", "supply": "s"}


def style(ax):
    ax.grid(True, which="major", color="#e3e3e3", lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#999999")
    ax.tick_params(colors=INK, labelsize=8)


def save(fig, out, name, rect=(0, 0, 1, 1)):
    fig.tight_layout(rect=rect)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"{name}.{ext}")
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--budget", type=float, default=1.5)
    a = ap.parse_args()
    run = Path(a.run) if Path(a.run).is_absolute() else ROOT / a.run
    cells = {c["id"]: c for c in json.loads((run / "cells.json").read_text())["cells"]}
    iv = list(csv.DictReader(open(run / "intervals.csv", encoding="utf-8")))
    curves = list(csv.DictReader(open(run / "system" / "e54_curves_all.csv", encoding="utf-8")))
    k1 = list(csv.DictReader(open(run / "K1_rows.csv", encoding="utf-8")))
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK})

    # 1. array interval at the budget versus cell area: input remap (filled) and ideal compensation (open)
    def interval(cid, node):
        r = next(x for x in iv if x["cell"] == cid and x["node"] == node
                 and abs(float(x["budget_lsb"]) - a.budget) < 1e-9)
        return float(r["area_um2"]), float(r["array_t_s"]) / YEAR

    # label placement per cell (offset in points, horizontal and vertical alignment), chosen to avoid overlaps
    place = {"M_r010": ((8, 6), "left", "bottom"), "M_r020": ((0, -9), "center", "top"),
             "U_r020": ((8, -3), "left", "top"), "U_r030": ((8, -3), "left", "top"),
             "P1": ((8, -3), "left", "top"), "P3": ((-8, 2), "right", "bottom")}
    fig, ax = plt.subplots(figsize=(5.6, 3.8), dpi=200)
    for cid, lab, _ in CELLS:
        role = cells[cid]["role"]
        node = NODE_OF.get(cid, "dac_remap")
        x, y_r = interval(cid, node)
        _, y_i = interval(cid, "ideal")
        ax.plot([x, x], [y_r, y_i], color=COL[role], lw=1.0, alpha=0.6, zorder=1)
        ax.plot(x, y_i, "o", ms=6.5, mfc="white", mec=COL[role], mew=1.4, zorder=2)
        ax.plot(x, y_r, MARK[node], ms=6.5, color=COL[role], mec="white", mew=1.0, zorder=3)
        off, ha, va = place[cid]
        txt = f"{lab}" + (" (supply)" if node == "supply" else "") + f"\n{y_r:.2g} y"
        ax.annotate(txt, (x, y_r), textcoords="offset points", xytext=off, fontsize=7.5, ha=ha, va=va, color=INK)
    ax.set_yscale("log")
    ax.set_ylim(0.03, 6)
    ax.yaxis.set_major_locator(FixedLocator([0.03, 0.1, 0.3, 1, 3]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlim(4, 23)
    ax.set_xlabel("Cell area, six transistors (layout proxy, µm²)")
    ax.set_ylabel(f"Array reprogramming interval at {a.budget:g} LSB (years)")
    style(ax)
    handles = [Line2D([], [], ls="", marker="o", ms=6.5, color="#555555", mec="white", label="input remap (dac_remap)"),
               Line2D([], [], ls="", marker="s", ms=6.0, color="#555555", mec="white", label="supply node"),
               Line2D([], [], ls="", marker="o", ms=6.5, mfc="white", mec="#555555", mew=1.4,
                      label="ideal compensation (limit)"),
               Line2D([], [], lw=6, color=COL["M"], label="co-design M"),
               Line2D([], [], lw=6, color=COL["U"], label="uniform upsizing U"),
               Line2D([], [], lw=6, color=COL["anchor"], label="E4 cells")]
    ax.legend(handles=handles, frameon=False, fontsize=7, loc="lower right")
    save(fig, out, "S4_interval_area")

    # 2. rms bound error with PCM noise versus time at the operating node; top: full range, bottom: near the budget
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), dpi=200, sharex="row")
    for col, typ in enumerate(("L6T", "UINV")):
        for row in (0, 1):
            ax = axes[row, col]
            for cid, lab, ls in CELLS:
                role = cells[cid]["role"]
                pts = sorted((float(r["t_s"]), float(r["rms_noext_lsb"])) for r in curves
                             if r["design"] == cid and r["type"] == typ and r["condition"] == "all"
                             and r["node"] == NODE_OF.get(cid, "dac_remap") and r["time"] != "t0")
                lab2 = lab + (" (supply)" if cid in NODE_OF else "")
                ax.plot([p[0] / DAY for p in pts], [p[1] for p in pts], ls, color=COL[role], lw=1.3, label=lab2)
            ax.axhline(a.budget, color="#999999", lw=0.8, ls=(0, (2, 2)))
            ax.set_xscale("log")
            style(ax)
            if row == 0:
                ax.set_title("lower bound (L6T)" if typ == "L6T" else "upper bound (UINV)", fontsize=9)
                ax.set_ylim(0.75, 2.0)
            else:
                ax.set_xlim(90, 3650)
                ax.set_ylim(1.30, 1.70)
                ax.set_xlabel("Time after programming (days)")
                ax.axvline(365, color="#bbbbbb", lw=0.6)
                ax.text(380, 1.305, "1 y", fontsize=7, color="#777777", va="bottom")
    axes[0, 0].text(1.2e-4, a.budget + 0.02, f"budget {a.budget:g} LSB", fontsize=7, color="#777777")
    axes[0, 0].set_ylabel("rms bound error, PCM noise (LSB)")
    axes[1, 0].set_ylabel("same, near the budget (LSB)")
    h, lab = axes[0, 1].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=6, frameon=False, fontsize=7, handlelength=2.6,
               bbox_to_anchor=(0.5, 0.0))
    save(fig, out, "S4_rms_time", rect=(0, 0.05, 1, 1))

    # 3. laws in the system (K1): system rms of the unclipped bounds versus the histogram-weighted prediction
    fig, ax = plt.subplots(figsize=(4.4, 4.0), dpi=200)
    lo, hi = 0.06, 1.0
    ax.fill_between([lo, hi], [lo * 0.85, hi * 0.85], [lo * 1.15, hi * 1.15], color="#eeeeee", lw=0)
    ax.plot([lo, hi], [lo, hi], color="#999999", lw=0.8)
    seen = set()
    for r in k1:
        if r["cell"] == "M_r030":     # the same cell as M_r020
            continue
        role = r["role"]
        mk = "o" if r["node"] == "dac_remap" else "s"
        key = (role, r["node"])
        lab = None
        if key not in seen:
            fam = {"M": "co-design M", "U": "uniform U", "anchor": "E4 cells"}[role]
            lab = f"{fam}, {'input remap' if r['node'] == 'dac_remap' else 'supply'}"
            seen.add(key)
        ax.plot(float(r["pred_lsb"]), float(r["sim_lsb"]), mk, ms=5.5 if r["type"] == "L6T" else 4.5,
                color=COL[role] if r["type"] == "L6T" else "white", mec=COL[role], mew=1.2, label=lab)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    for f in (ax.xaxis, ax.yaxis):
        f.set_major_locator(FixedLocator([0.1, 0.2, 0.5, 1.0]))
        f.set_minor_locator(NullLocator())
        f.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel("Law prediction, weighted by the cell's thresholds (LSB)")
    ax.set_ylabel("System rms, unclipped bounds, 1 y (LSB)")
    ax.text(0.065, 0.9, "grey band: ±15 %\nfilled: lower (L6T), open: upper (UINV)", fontsize=6.8, va="top",
            color="#666666")
    style(ax)
    ax.legend(frameon=False, fontsize=6.8, loc="lower right")
    save(fig, out, "S4_laws_system")
    print("figures written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
