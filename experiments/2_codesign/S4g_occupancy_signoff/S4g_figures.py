"""Figures of S4g (from the stored outputs only; nothing is recomputed).

    python experiments/S4g_figures.py --run results/S4g_<stamp>

Writes figures/S4g_signoff.{png,pdf}:
  (a) for every distinct cell selected in S4g, the law-based design error (uniform over the threshold levels, the
      sign-off of M*) and the same laws weighted by the workload's level occupancy (the sign-off of Mw*), against the
      system bound error (all bounds, 1 y, uniform drift, worse type, at the cell's node). The band is +-10 %.
  (b) area per target for D <= 0.3 V: U*, M*, Mw* and B'; the label is the system error over the target.
  (c) area of the equal-divider co-design over the uniform-upsizing cell, for D <= 0.3 V (M*/U*) and D <= 0.5 V
      (M5*/U5*).
"""

from __future__ import annotations

import argparse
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
ROLES = (("Ustar", "U* (uniform upsizing)", "#999999"), ("Mstar", "M* (uniform-level laws)", "#0072B2"),
         ("Mstarw", "Mw* (occupancy-weighted laws)", "#009E73"), ("Bprime", "B' (recalibrated proxy)", "#E69F00"))


def system_values(run: Path, cfg: dict, cj: dict) -> tuple[dict, dict]:
    """Worse-type system error and weighted prediction at the chosen node, from the run that evaluated each cell."""
    src = {c["id"]: run for c in cj["cells"]}
    for cid, s in cj["reused"].items():
        src[cid] = ROOT / cfg["reuse"][f"{s.lower()}_run"]
    sys_, pred = {}, {}
    for d_ in set(src.values()):
        for r in json.loads((d_ / "decision.json").read_text())["K1"]["rows"]:
            if r["chosen"] and src.get(r["cell"]) == d_:
                sys_[r["cell"]] = max(sys_.get(r["cell"], 0.0), float(r["sim_lsb"]))
                pred[r["cell"]] = max(pred.get(r["cell"], 0.0), float(r["pred_lsb"]))
    return sys_, pred


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    cfg = json.loads((run / "config_used.json").read_text())
    cj = json.loads((run / "cells.json").read_text())
    dec = json.loads((run / "decision.json").read_text())
    dv = cj["design_values"]
    sys_, _ = system_values(run, cfg, cj)
    targets = sorted({float(k.split("|")[0][1:]) / 100 for k in dv})

    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.color": INK, "ytick.color": INK})
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(11.4, 3.6), dpi=200, gridspec_kw={"width_ratios": [1.1, 1.25, 0.85]})

    # (a) sign-off error against system error
    lo, hi = 0.025, 0.4
    xs = np.geomspace(lo, hi, 50)
    ax.fill_between(xs, xs / 1.10, xs / 0.90, color="#e8f3ee", lw=0, label="within 10 % of the system")
    ax.plot(xs, xs, color=MUTED, lw=0.8, ls="--")
    seen = {}
    for v in dv.values():
        seen.setdefault(v["cell"], v)
    first = True
    for cid, v in sorted(seen.items(), key=lambda kv: sys_[kv[0]]):
        s = sys_[cid]
        ax.vlines(s, min(v["e_w"], v["e_cell"]), max(v["e_w"], v["e_cell"]), color="#cfcfcf", lw=0.8, zorder=1)
        ax.plot(s, v["e_cell"], "o", color=LAW, ms=5.0, mec="white", mew=0.6, zorder=2,
                label="laws, uniform over levels" if first else None)
        ax.plot(s, v["e_w"], "D", color="#009E73", ms=4.6, mec="white", mew=0.6, zorder=3,
                label="laws, weighted by level occupancy" if first else None)
        first = False
    big = max(seen.items(), key=lambda kv: kv[1]["e_cell"] / sys_[kv[0]])
    ax.annotate(f"{big[0]} (uniform {big[1]['e_cell'] / sys_[big[0]]:.2f} x system)",
                (sys_[big[0]], big[1]["e_cell"]), textcoords="axes fraction", xytext=(0.40, 0.14), fontsize=6.3, color=MUTED,
                arrowprops={"arrowstyle": "-", "color": MUTED, "lw": 0.6})
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ticks = [0.03, 0.05, 0.1, 0.2, 0.4]
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(FixedLocator(ticks))
        axis.set_major_formatter(FixedFormatter([f"{t:g}" for t in ticks]))
        axis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("system bound error (LSB)")
    ax.set_ylabel("design-time sign-off error (LSB)")
    ax.set_title(f"(a) sign-off against system ({len(seen)} cells)", fontsize=8.5, loc="left")
    ax.legend(frameon=False, fontsize=6.5, loc="upper left")

    # (b) area per target, D <= 0.3 V
    xpos = np.arange(len(targets))
    wd = 0.2
    for j, (role, lab, col) in enumerate(ROLES):
        for i, t in enumerate(targets):
            v = dv.get(f"r{round(t * 100):03d}|{role}")
            x = xpos[i] + (j - 1.5) * wd
            if v is None:
                bx.annotate("none", (x, 0.6), ha="center", va="bottom", fontsize=5.8, color=MUTED, rotation=90)
                continue
            bx.bar(x, v["area_um2"], width=wd * 0.9, color=col, label=lab if i == 1 else None)
            bx.annotate(f"{sys_[v['cell']] / t:.2f}", (x, v["area_um2"]), textcoords="offset points", xytext=(0, 2),
                        ha="center", fontsize=5.6, rotation=90, va="bottom")
    bx.set_xticks(xpos)
    bx.set_xticklabels([f"{t:g}" for t in targets])
    bx.set_ylim(0, 50)
    bx.set_xlabel("error target (LSB)")
    bx.set_ylabel("cell area (um$^2$)")
    bx.set_title("(b) area, D <= 0.3 V (label: system / target)", fontsize=8.5, loc="left")
    bx.legend(frameon=False, fontsize=6.3, loc="upper right")

    # (c) area ratio of the co-design over uniform upsizing
    r3, r5 = [], []
    for t in targets:
        u = dv.get(f"r{round(t * 100):03d}|Ustar")
        m = dv[f"r{round(t * 100):03d}|Mstar"]
        r3.append(m["area_um2"] / u["area_um2"] if u else np.nan)
        r5.append(dec["targets"][f"r{round(t * 100):03d}"]["area_ratio"])
    cx.axhline(1.0, color=MUTED, lw=0.8, ls="--")
    cx.plot(xpos, r3, "o-", color="#0072B2", ms=5, lw=1.4, label="D <= 0.3 V (M*/U*)")
    cx.plot(xpos, r5, "s-", color="#CC79A7", ms=5, lw=1.4, label="D <= 0.5 V (M5*/U5*)")
    for i, t in enumerate(targets):
        if np.isnan(r3[i]):
            cx.annotate("no U*", (xpos[i], 0.25), ha="center", fontsize=6.0, color=MUTED)
        hi3 = np.isfinite(r3[i]) and r3[i] >= r5[i]
        for y_, dy in ((r3[i], 5 if hi3 else -10), (r5[i], -10 if hi3 else 5)):
            if np.isfinite(y_):
                cx.annotate(f"{y_:.2f}", (xpos[i], y_), textcoords="offset points", xytext=(6, dy), fontsize=6.0)
    cx.set_xticks(xpos)
    cx.set_xticklabels([f"{t:g}" for t in targets])
    cx.set_xlim(-0.5, len(targets) - 0.5)
    cx.set_ylim(0, 1.3)
    cx.set_xlabel("error target (LSB)")
    cx.set_ylabel("area, co-design / uniform upsizing")
    cx.set_title("(c) D range (D > 0.3 V extrapolated)", fontsize=8.5, loc="left")
    cx.legend(frameon=False, fontsize=6.3, loc="lower right")

    for z in (ax, bx, cx):
        for s_ in ("top", "right"):
            z.spines[s_].set_visible(False)
    fig.tight_layout()
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"S4g_signoff.{ext}", bbox_inches="tight")
    print("wrote", out / "S4g_signoff.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
