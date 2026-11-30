"""Figures of S1 (from the stored outputs only; nothing is recomputed).

    python experiments/S1_figures.py --run results/S1_<stamp> --posthoc results/S1_posthoc_e5replica_<stamp>

Writes figures/S1_compensation_budget.{png,pdf}:
  (a) analytic compensation terms against the E5 measurements for the anchors P1 and P3 (R1s), with the replica law
      also evaluated with the regenerated E5 draws (post hoc);
  (b) error terms of the tt selections at the reference setting (transistor part, replica, data-line DAC, supply DAC);
  (c) area ratio M / U at tt for every budget setting and target.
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
TERM_COL = {"gain": "#999999", "replica": "#0072B2", "dl": "#E69F00", "sl": "#009E73"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--posthoc", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    r1 = list(csv.DictReader(open(run / "r1s_laws.csv", encoding="utf-8")))
    ph = list(csv.DictReader(open(ROOT / a.posthoc / "e5replica.csv", encoding="utf-8")))
    tt = json.loads((run / "tt_selection.json").read_text())["rows"]

    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.color": INK, "ytick.color": INK})
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(11.6, 3.8), dpi=200, gridspec_kw={"width_ratios": [1, 1.15, 1.15]})

    lo, hi = 0.005, 0.6
    xs = np.geomspace(lo, hi, 20)
    ax.fill_between(xs, xs * 0.85, xs * 1.15, color="#eef3f8", lw=0, label="within 15 %")
    ax.plot(xs, xs, color=MUTED, lw=0.8, ls="--")
    for term, lab in (("gain", "gain error"), ("replica", "replica (converged q(N))"), ("dl", "data-line DAC"),
                      ("sl", "supply-line DAC")):
        rows = [x for x in r1 if x["term"].split("_")[0] == term and x["compared"] == "True"]
        ax.plot([float(x["e5_lsb"]) for x in rows], [float(x["pred_lsb"]) for x in rows], "o", ms=3.0,
                color=TERM_COL[term], mec="white", mew=0.3, label=f"{lab} ({len(rows)})")
    ax.plot([float(x["e5_lsb"]) for x in ph], [float(x["pred_realized_lsb"]) for x in ph], "s", ms=3.6, mfc="none",
            mec="#0072B2", mew=0.7, label=f"replica, E5 draws (post hoc, {len(ph)})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("E5 measured added rms (LSB)")
    ax.set_ylabel("analytic term (LSB)")
    ax.set_title("(a) compensation terms against E5 (P1, P3)", fontsize=8.5, loc="left")
    ax.legend(frameon=False, fontsize=5.6, loc="upper left")

    ref = [x for x in tt if x["setting"] == "reference"]
    labels, parts = [], []
    for x in ref:
        for fam in ("U", "M"):
            d = x[fam]
            labels.append(f"{fam}\n{x['target_lsb']:g}")
            parts.append([d["e_cell"], d["e_rep"], d["e_dl"], d["e_sl"]])
    parts = np.asarray(parts)
    xpos = np.arange(len(labels))
    w = 0.2
    for i, (nm, col) in enumerate((("transistor (e_cell)", "#555555"), ("replica", TERM_COL["replica"]),
                                    ("data-line DAC", TERM_COL["dl"]), ("supply DAC", TERM_COL["sl"]))):
        bx.bar(xpos + (i - 1.5) * w, parts[:, i], w * 0.92, color=col, label=nm)
    tot = np.sqrt(np.sum(parts ** 2, axis=1))
    bx.plot(xpos, tot, "_", ms=14, mew=1.4, color="#c0392b", label="total (quadrature)")
    bx.set_xticks(xpos)
    bx.set_xticklabels(labels, fontsize=6.5)
    bx.set_ylabel("rms error, 1 y (LSB)")
    bx.set_title("(b) budget of the tt selections (reference setting)", fontsize=8.5, loc="left")
    bx.legend(frameon=False, fontsize=5.8, loc="upper left")

    sets = ["zero", "reference", "N256", "N4096", "DLfull8", "DLfull10", "SL8"]
    names = {"zero": "no terms", "reference": "reference", "N256": "256 replicas", "N4096": "4096 replicas",
             "DLfull8": "DL full scale 8 b", "DLfull10": "DL full scale 10 b", "SL8": "SL 8 b"}
    w = 0.26
    for k, (t, col) in enumerate(((0.1, "#9ecae1"), (0.2, "#4292c6"), (0.3, "#08519c"))):
        for i, s_ in enumerate(sets):
            x = next(r for r in tt if r["setting"] == s_ and abs(r["target_lsb"] - t) < 1e-9)
            v = x["area_ratio"]
            pos = i + (k - 1) * w
            if v is None:
                cx.text(pos, 0.03, "no U, no M" if not (x["U"] or x["M"]) else ("no U" if x["U"] is None else "no M"),
                        ha="center", va="bottom", fontsize=4.6, rotation=90, color="#c0392b")
            else:
                cx.bar(pos, v, w * 0.92, color=col, label=f"{t:g} LSB" if i == 1 else None)
    cx.axhline(0.80, color="#c0392b", lw=0.9, ls="--", label="criterion 0.80")
    cx.set_xticks(range(len(sets)))
    cx.set_xticklabels([names[s_] for s_ in sets], fontsize=6, rotation=30, ha="right")
    cx.set_ylabel("area ratio A(M*) / A(U*) at tt")
    cx.set_ylim(0, 1.0)
    cx.set_title("(c) tt area ratio per budget setting", fontsize=8.5, loc="left")
    cx.legend(frameon=False, fontsize=5.8, loc="upper right", ncol=2)

    for z in (ax, bx, cx):
        z.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    out = ROOT / "figures" / "S1_compensation_budget"
    fig.savefig(out.with_suffix(".png"))
    fig.savefig(out.with_suffix(".pdf"))
    print(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
