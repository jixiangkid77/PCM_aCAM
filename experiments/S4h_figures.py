"""Figures of S4h (from the stored outputs only; nothing is recomputed).

    python experiments/S4h_figures.py --run results/S4h_<stamp> --posthoc results/S4h_posthoc_remap_<stamp>

Writes figures/S4h_robustness.{png,pdf}:
  (a) design error / (guard x target) of the tt designs U* and M* at 0.1 and 0.2 LSB over the 9 PVT points;
  (b) cell area per target: tt designs, worst-case-over-PVT designs, and (post hoc) worst-case designs restricted to
      the input remap;
  (c) area ratio M_nl / U_nl against V0_ref (beta = 0) of the nonlinear PCM, tt, 27 C.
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
COL = {"U": "#999999", "M": "#0072B2", "Mw": "#009E73"}
TCOL = {0.1: "#0072B2", 0.2: "#E69F00", 0.3: "#009E73"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--posthoc", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    cfg = json.loads((run / "config_used.json").read_text())
    dec = json.loads((run / "decision.json").read_text())
    wc = json.loads((run / "wc_selection.json").read_text())
    nl = json.loads((run / "nl_selection.json").read_text())
    ph = json.loads((ROOT / a.posthoc / "summary.json").read_text())["rows"]
    pv = list(csv.DictReader(open(run / "tt_designs_pvt.csv", encoding="utf-8")))
    tags = [f"{c}{'m' if t < 0 else ''}{abs(t)}" for c in cfg["pvt"]["corners"] for t in cfg["pvt"]["temps_c"]]
    lab = [t.replace("m40", "/-40").replace("27", "/27").replace("85", "/85") for t in tags]

    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.color": INK, "ytick.color": INK})
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(11.6, 3.7), dpi=200, gridspec_kw={"width_ratios": [1.1, 1.3, 0.9]})

    # (a)
    for r, ls in ((0.1, "-"), (0.2, "--")):
        for role, col in (("Ustar", COL["U"]), ("Mstar", COL["M"])):
            v = [next((float(x["e_over_target"]) for x in pv if float(x["target_lsb"]) == r and x["role"] == role
                       and x["pvt"] == t and x["feasible"] == "True"), np.nan) for t in tags]
            ax.plot(range(len(tags)), v, ls, marker="o", ms=3.5, color=col, lw=1.2,
                    label=f"{'U*' if role == 'Ustar' else 'M*'} ({r:g} LSB)")
    ax.axhline(1.10, color=MUTED, lw=0.8, ls=":")
    ax.annotate("1.10", (len(tags) - 0.6, 1.10), textcoords="offset points", xytext=(0, 3), fontsize=6.5, color=MUTED)
    ax.set_xticks(range(len(tags)))
    ax.set_xticklabels(lab, rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("design error / (guard x target)")
    ax.set_ylim(0, 1.5)
    ax.set_title("(a) tt designs over corner / temperature", fontsize=8.5, loc="left")
    ax.legend(frameon=False, fontsize=6.4, loc="lower left", ncol=2)

    # (b)
    targets = [0.1, 0.2, 0.3]
    sel = dec["tt_selection"]
    bars = [("U* (tt)", lambda r: (sel[f"r{round(r * 100):03d}"]["Ustar"] or {}).get("area_um2"), COL["U"], None),
            ("M* (tt)", lambda r: (sel[f"r{round(r * 100):03d}"]["Mstar"] or {}).get("area_um2"), COL["M"], None),
            ("U_wc", lambda r: (next(w for w in wc if w["target_lsb"] == r)["U_wc"] or {}).get("area_um2"), COL["U"], "//"),
            ("M_wc", lambda r: (next(w for w in wc if w["target_lsb"] == r)["M_wc"] or {}).get("area_um2"), COL["M"], "//"),
            ("Mw_wc", lambda r: (next(w for w in wc if w["target_lsb"] == r)["Mw_wc"] or {}).get("area_um2"), COL["Mw"], "//"),
            ("U_wc remap*", lambda r: (next(w for w in ph if w["target_lsb"] == r)["U_wc_remap"] or {}).get("area_um2"),
             COL["U"], ".."),
            ("Mw_wc remap*", lambda r: (next(w for w in ph if w["target_lsb"] == r)["Mw_wc_remap"] or {}).get("area_um2"),
             COL["Mw"], "..")]
    wd = 0.11
    for j, (name, f, col, hatch) in enumerate(bars):
        for i, r in enumerate(targets):
            v = f(r)
            x = i + (j - 3) * wd
            if v is None:
                bx.annotate("none", (x, 1), rotation=90, fontsize=5.5, color=MUTED, ha="center")
                continue
            bx.bar(x, v, width=wd * 0.92, color=col, hatch=hatch, edgecolor="white", lw=0.3,
                   label=name if i == 0 else None)
    bx.set_xticks(range(len(targets)))
    bx.set_xticklabels([f"{t:g}" for t in targets])
    bx.set_xlabel("error target (LSB)")
    bx.set_ylabel("cell area (um$^2$)")
    bx.set_title("(b) area: tt, worst case over PVT, remap only (* post hoc)", fontsize=8.5, loc="left")
    bx.legend(frameon=False, fontsize=6.0, loc="upper right", ncol=2)

    # (c)
    v0s = cfg["pcm_nonlinearity"]["grid"]["v0_ref_v"]
    xs = list(range(len(v0s) + 1))
    for r in targets:
        tg = f"r{round(r * 100):03d}"
        u, m_ = sel[tg]["Ustar"], sel[tg]["Mstar"]
        y = [m_["area_um2"] / u["area_um2"]]
        y += [next(x["area_ratio"] for x in nl if x["target_lsb"] == r and abs(x["v0_ref"] - v) < 1e-9 and x["beta"] == 0)
              for v in v0s]
        cx.plot(xs, y, "o-", color=TCOL[r], ms=4, lw=1.3, label=f"{r:g} LSB")
    cx.axhline(0.80, color=MUTED, lw=0.8, ls=":")
    cx.annotate("0.80", (0, 0.80), textcoords="offset points", xytext=(2, 3), fontsize=6.5, color=MUTED)
    cx.set_xticks(xs)
    cx.set_xticklabels(["lin"] + [f"{v:g}" for v in v0s], fontsize=7)
    cx.set_xlabel("PCM V0_ref (V), beta = 0")
    cx.set_ylabel("area M_nl / U_nl")
    cx.set_ylim(0, 1.0)
    cx.set_title("(c) PCM nonlinearity (tt, 27 C)", fontsize=8.5, loc="left")
    cx.legend(frameon=False, fontsize=6.5, loc="lower right")

    for z in (ax, bx, cx):
        for s_ in ("top", "right"):
            z.spines[s_].set_visible(False)
    fig.tight_layout()
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"S4h_robustness.{ext}", bbox_inches="tight")
    print("wrote", out / "S4h_robustness.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
