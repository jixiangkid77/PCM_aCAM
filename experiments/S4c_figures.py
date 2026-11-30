"""Figures of S4c (from the stored outputs only; nothing is recomputed).

    python experiments/S4c_figures.py --run results/S4c_<stamp> --noise results/S4c_posthoc_noise_<stamp>

Writes figures/S4c_noise_offset.{png,pdf}: left, the upper-bound rms with PCM noise (1 y, ideal compensation)
relative to the equal-divider cells versus the scale of the programmed upper conductance (exp(off), weighted by the
cell's thresholds), for every S4b and S4c cell; right, the corrected programmability model on the new S4c cells
(levels 13-15, both branches), predicted versus measured clipped share, with the S4b model for comparison.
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
INK = "#333333"
COL = {"M": "#0072B2", "U": "#D55E00", "B4": "#009E73", "N": "#CC79A7"}
MRK = {"M": "o", "U": "s", "B4": "D", "N": "^"}
NAME = {"M": "co-design M", "U": "uniform upsizing U", "B4": "B4 baseline", "N": "M without residual (N)"}


def role_of(cid: str) -> str:
    return cid.split("_")[0].rstrip("c")


def style(ax):
    ax.grid(True, which="major", color="#e3e3e3", lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#999999")
    ax.tick_params(colors=INK, labelsize=8)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--noise", required=True)
    a = ap.parse_args()
    run, noise = ROOT / a.run, ROOT / a.noise
    nz = list(csv.DictReader(open(noise / "noise_offset.csv", encoding="utf-8")))
    fit = json.loads((noise / "summary.json").read_text())["fit_ln_ratio_vs_ln_gscale_through_origin"]
    k6 = list(csv.DictReader(open(run / "K6_rows.csv", encoding="utf-8")))
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.4, 3.9), dpi=200)

    xs = [0.3 + i * 0.008 for i in range(100)]
    ax.plot(xs, [x ** fit for x in xs], color="#999999", lw=0.9, ls=(0, (3, 2)))
    ax.text(0.32, 0.88, f"dashed: fit, ratio = scale$^{{{fit:.2f}}}$ (different dividers)", fontsize=7, color="#666666",
            va="bottom")
    seen = set()
    for r in nz:
        role = role_of(r["cell"])
        eq = r["equal_dividers"] == "True"
        lab = None
        key = (role, eq)
        if key not in seen:
            lab = f"{NAME[role]}, {'equal' if eq else 'different'} dividers"
            seen.add(key)
        ax.plot(float(r["g_scale_weighted"]), float(r["ratio_1y_ideal"]), MRK[role], ms=6,
                color=COL[role] if eq else "white", mec=COL[role], mew=1.3, label=lab)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.3, 1.2)
    ax.set_ylim(0.85, 2.5)
    for f_, t_ in ((ax.xaxis, [0.3, 0.5, 0.7, 1.0]), (ax.yaxis, [1.0, 1.5, 2.0])):
        f_.set_major_locator(FixedLocator(t_))
        f_.set_minor_locator(NullLocator())
        f_.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel("Programmed upper conductance / G (exp(off), weighted)")
    ax.set_ylabel("Upper-bound rms with PCM noise, 1 y, ideal\n(relative to equal-divider cells)")
    ax.set_title("different dividers lower G and raise the noise", fontsize=9)
    style(ax)
    ax.legend(frameon=False, fontsize=6.4, loc="upper right")

    lo, hi = 0.0, 0.14
    xs = [i / 200 * hi for i in range(201)]
    bx.fill_between(xs, [x - max(0.03, 0.25 * x) for x in xs], [x + max(0.03, 0.25 * x) for x in xs],
                    color="#eeeeee", lw=0)
    bx.plot([lo, hi], [lo, hi], color="#999999", lw=0.8)
    for r in k6:
        role = role_of(r["cell"])
        m = float(r["measured"])
        bx.plot(float(r["predicted_s4b"]), m, MRK[role], ms=5, color="white", mec="#9a9a9a", mew=1.0)
        bx.plot(float(r["predicted_c"]), m, MRK[role], ms=5, color=COL[role], mec="white", mew=0.6)
    bx.set_xlim(lo, hi)
    bx.set_ylim(lo, hi)
    bx.set_xlabel("Predicted clipped share")
    bx.set_ylabel("Measured clipped share (new S4c cells)")
    bx.set_title("corrected programmability model, independent test", fontsize=9)
    bx.text(0.004, 0.135, "levels 13-15, both branches\ngrey band: ±max(3 pp, 25 %)", fontsize=6.8, va="top",
            color="#666666")
    style(bx)
    bx.legend(handles=[Line2D([], [], ls="", marker="o", ms=5, color="white", mec="#9a9a9a", label="S4b model"),
                       Line2D([], [], ls="", marker="o", ms=5, color="#555555", mec="white", label="corrected model")],
              frameon=False, fontsize=6.8, loc="lower right")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"S4c_noise_offset.{ext}")
    plt.close(fig)
    print("figures written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
