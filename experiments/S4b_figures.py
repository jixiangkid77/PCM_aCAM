"""Figures of S4b (from the stored outputs only; nothing is recomputed).

    python experiments/S4b_figures.py --run results/S4b_<stamp> [--posthoc results/S4b_posthoc_clipoff_<stamp>]

Writes figures/S4b_area_error.{png,pdf}, figures/S4b_clipping.{png,pdf} and figures/S4b_laws_system.{png,pdf}.
A cell selected for several targets or roles (M_r020 at 0.2 and 0.3 LSB, M_r010 also as N at 0.1 LSB, N_r020 at
0.2 and 0.3 LSB) is one cell with one set of system results; it is drawn in every panel where it was selected.
Every selected cell is drawn at its chosen node (input remap); the E4 cells appear only in the law and clipping figures.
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
# Okabe-Ito colours; marker shapes repeat the role so that colour is never the only cue
COL = {"M": "#0072B2", "U": "#D55E00", "B4": "#009E73", "N": "#CC79A7", "anchor": "#6B6B6B"}
MRK = {"M": "o", "U": "s", "B4": "D", "N": "^", "anchor": "v"}
NAME = {"M": "co-design M", "U": "uniform upsizing U", "B4": "re-exposure-unaware B4", "N": "M without residual (N)",
        "anchor": "E4 cells"}
INK = "#333333"
# label placement in the area panels (offset in points, alignment), chosen so that no two labels overlap
PLACE = {("r020", "B4"): ((0, -7), "center", "top"), ("r020", "N"): ((0, 7), "center", "bottom"),
         ("r020", "M"): ((0, -7), "center", "top"),
         ("r030", "B4"): ((0, -7), "center", "top"), ("r030", "N"): ((0, 7), "center", "bottom")}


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


def log_axis(axis, ticks):
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--posthoc", default=None, help="results/S4b_posthoc_clipoff_<stamp> (optional)")
    a = ap.parse_args()
    run = Path(a.run) if Path(a.run).is_absolute() else ROOT / a.run
    cj = json.loads((run / "cells.json").read_text())
    cells = {c["id"]: c for c in cj["cells"]}
    sel = cj["selection"]
    curves = list(csv.DictReader(open(run / "system" / "e54_curves_all.csv", encoding="utf-8")))
    iv = list(csv.DictReader(open(run / "intervals.csv", encoding="utf-8")))
    k1 = list(csv.DictReader(open(run / "K1_rows.csv", encoding="utf-8")))
    clip = list(csv.DictReader(open(run / "clip_levels.csv", encoding="utf-8")))
    area = {r["cell"]: float(r["area_um2"]) for r in iv}
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK})

    def err_all(cid, typ):
        # system rms on all bounds, uniform drift, 1 y, at the chosen node (the K2 / K4 quantity)
        node = cells[cid]["node"] or "dac_remap"
        r = next(x for x in curves if x["design"] == cid and x["type"] == typ and x["condition"] == "unif"
                 and x["node"] == node and x["time"] == "1y")
        return float(r["rms_noext_lsb"])

    # 1. per target: cell area versus the worse of the two system bound errors, with the 1.10 r* limit
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 3.0), dpi=200, sharey=True)
    for ax, key in zip(axes, ("r010", "r020", "r030")):
        r_t = int(key[1:]) / 100
        roles = [("U", sel[key]["U"]), ("M", sel[key]["M"]), ("B4", sel[key]["B4"])]
        if sel[key]["N"] != sel[key]["M"]:
            roles.append(("N", sel[key]["N"]))
        ax.axhspan(0.04, 1.10 * r_t, color="#f0f0f0", lw=0, zorder=0)
        ax.axhline(1.10 * r_t, color="#999999", lw=0.8, ls=(0, (2, 2)))
        ax.text(150, 1.10 * r_t * 1.06, f"1.10 × {r_t:g} LSB", fontsize=7, color="#777777", va="bottom", ha="right")
        for role, cid in roles:
            y = max(err_all(cid, "L6T"), err_all(cid, "UINV"))
            x = area[cid]
            ax.plot(x, y, MRK[role], ms=7, color=COL[role], mec="white", mew=0.8, zorder=3)
            e = cells[cid]["energy2_fJ"]
            off, ha, va = PLACE.get((key, role), ((7, 0), "left", "center"))
            txt = f"{x:.1f} µm², {e:.0f} fJ" if ha == "center" else f"{x:.1f} µm²\n{e:.0f} fJ"
            ax.annotate(txt, (x, y), textcoords="offset points", xytext=off,
                        fontsize=6.6, ha=ha, va=va, color=INK)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(5, 160)
        ax.set_ylim(0.04, 1.6)
        log_axis(ax.xaxis, [5, 10, 20, 50, 100])
        log_axis(ax.yaxis, [0.05, 0.1, 0.2, 0.5, 1.0])
        ax.set_title(f"target {r_t:g} LSB", fontsize=9)
        ax.set_xlabel("Cell area (µm²)")
        style(ax)
    axes[0].set_ylabel("System rms, all bounds, 1 y,\nworse of L6T / UINV (LSB)")
    handles = [Line2D([], [], ls="", marker=MRK[r], ms=7, color=COL[r], mec="white", label=NAME[r])
               for r in ("M", "U", "B4", "N")]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=7.2,
               bbox_to_anchor=(0.5, 0.0))
    save(fig, out, "S4b_area_error", rect=(0, 0.07, 1, 1))

    # 2. programmability model: predicted versus measured clipped share at the three top threshold levels;
    #    right panel (with --posthoc): upper branch, frozen model and the model with the shared-data-line offset
    post = None
    if a.posthoc:
        pdir = Path(a.posthoc) if Path(a.posthoc).is_absolute() else ROOT / a.posthoc
        post = list(csv.DictReader(open(pdir / "upper_clip_cells.csv", encoding="utf-8")))
    fig, axs = plt.subplots(1, 2 if post else 1, figsize=(8.6 if post else 4.6, 4.1), dpi=200, squeeze=False)
    lo, hi = 0.0, 0.42
    xs = [i / 200 * hi for i in range(201)]

    def frame(ax, xlabel):
        ax.fill_between(xs, [x - max(0.03, 0.25 * x) for x in xs], [x + max(0.03, 0.25 * x) for x in xs],
                        color="#eeeeee", lw=0)
        ax.plot([lo, hi], [lo, hi], color="#999999", lw=0.8)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel(xlabel)
        style(ax)

    ax = axs[0, 0]
    frame(ax, "Predicted clipped share (frozen model)")
    seen = set()
    for r in clip:
        if int(r["level"]) < 13:
            continue
        cid = r["cell"]
        role = cells[cid]["role"]
        lab = None
        if role not in seen:
            lab = NAME[role]
            seen.add(role)
        filled = r["type"] == "L6T"
        ax.plot(float(r["predicted"]), float(r["measured"]), MRK[role], ms=5.0,
                color=COL[role] if filled else "white", mec=COL[role], mew=1.1, label=lab)
    ax.set_ylabel("Clipped share measured in the system")
    ax.text(0.01, 0.41, "levels 13-15, uniform drift\ngrey band: ±max(3 pp, 25 %)\n"
                        "filled: lower (L6T), open: upper (UINV)", fontsize=6.8, va="top", color="#666666")
    ax.legend(frameon=False, fontsize=6.8, loc="lower right")
    if post:
        ax.set_title("frozen model, both branches", fontsize=9)
        ax = axs[0, 1]
        frame(ax, "Predicted clipped share, upper branch")
        for r in post:
            role = cells[r["cell"]]["role"]
            ax.plot(float(r["frozen_model"]), float(r["measured"]), MRK[role], ms=5.0, color="white",
                    mec="#9a9a9a", mew=1.0)
            ax.plot(float(r["corrected_model"]), float(r["measured"]), MRK[role], ms=5.0, color=COL[role],
                    mec="white", mew=0.6)
        ax.set_title("upper branch, with the shared-data-line offset", fontsize=9)
        ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=5, color="white", mec="#9a9a9a", label="frozen model"),
                           Line2D([], [], ls="", marker="o", ms=5, color="#555555", mec="white",
                                  label="with offset (post hoc)")],
                  frameon=False, fontsize=6.8, loc="lower right")
    save(fig, out, "S4b_clipping")

    # 3. laws in the system (K1): system rms of the unclipped bounds versus the histogram-weighted prediction
    fig, ax = plt.subplots(figsize=(4.6, 4.1), dpi=200)
    lo, hi = 0.035, 1.1
    ax.fill_between([lo, hi], [lo * 0.85, hi * 0.85], [lo * 1.15, hi * 1.15], color="#eeeeee", lw=0)
    ax.plot([lo, hi], [lo, hi], color="#999999", lw=0.8)
    seen = set()
    for r in k1:
        role = r["role"]
        lab = None
        if role not in seen:
            lab = NAME[role]
            seen.add(role)
        filled = r["type"] == "L6T"
        mec = COL[role] if r["node"] == "dac_remap" else "#222222"
        ax.plot(float(r["pred_lsb"]), float(r["sim_lsb"]), MRK[role], ms=5.0,
                color=COL[role] if filled else "white", mec=mec, mew=1.1 if r["node"] == "dac_remap" else 0.7,
                label=lab)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    log_axis(ax.xaxis, [0.05, 0.1, 0.2, 0.5, 1.0])
    log_axis(ax.yaxis, [0.05, 0.1, 0.2, 0.5, 1.0])
    ax.set_xlabel("Law prediction, weighted by the cell's thresholds (LSB)")
    ax.set_ylabel("System rms, unclipped bounds, 1 y (LSB)")
    ax.text(0.038, 1.0, "grey band: ±15 %\nfilled: lower (L6T), open: upper (UINV)\n"
                        "dark edge: supply node", fontsize=6.8, va="top", color="#666666")
    style(ax)
    ax.legend(frameon=False, fontsize=6.8, loc="lower right")
    save(fig, out, "S4b_laws_system")
    print("figures written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
