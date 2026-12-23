"""Figures of S4l (from the stored outputs only; nothing is recomputed).

    python experiments/S4l_figures.py --run results/S4l_<stamp> --pershift results/S4l_posthoc_pershift_<stamp>

Writes figures/S4l_window_remedy.{png,pdf}:
  (a) tt cell area of the selected U and M per window shift at 0.2 and 0.3 LSB;
  (b) area ratio M / U with the window fixed (shift 0) and with the shift as a design parameter for both families,
      at tt and over the 25 PVT points (linear PCM and nonlinear PCM with V0_ref = 1 V), with the 0.80 criterion;
  (c) PCM-noise floor per level for each shift (AIHWKit model, ideal node, 1 y);
  (d) post hoc: area ratio over the 25 PVT points for each fixed shift (linear and nonlinear PCM, 0.2 and 0.3 LSB).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED = "#333333", "#8a8a8a"
COL = {"U": "#999999", "M": "#0072B2"}
SHIFT_COL = ["#08306b", "#2171b5", "#6baed6", "#9ecae1", "#c6dbef"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--pershift", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    cfg = json.loads((run / "config_used.json").read_text())
    shifts = cfg["window_shift_us"]
    tt = json.loads((run / "tt_selection.json").read_text())
    pvt = json.loads((run / "pvt_selection.json").read_text())["rows"]
    floor = json.loads((run / "pcm_floor.json").read_text())["floor"]
    ph = []
    for f in sorted((ROOT / a.pershift).glob("pershift_s*.json")):
        ph += json.loads(f.read_text())["rows"]

    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.color": INK, "ytick.color": INK})
    fig, ((ax, bx), (cx, dx)) = plt.subplots(2, 2, figsize=(10.4, 7.2), dpi=200, gridspec_kw={"width_ratios": [1, 1.35]})

    def scope_of(s):
        return "shift_0" if s == 0 else f"shift_{s:g}"

    for t, ls in ((0.2, "-"), (0.3, "--")):
        for fam in ("U", "M"):
            ys = []
            for s in shifts:
                r = [x for x in tt if x["scope"] == scope_of(s) and abs(x["target_lsb"] - t) < 1e-9]
                ys.append(r[0][fam]["area_um2"] if r and r[0][fam] else np.nan)
            ax.plot(shifts, ys, ls=ls, marker="o" if ls == "-" else "s", ms=3.5 if ls == "-" else 5, mfc="none" if ls == "--" else None,
                    color=COL[fam], lw=1.2,
                    label=f"{'U (uniform upsizing)' if fam == 'U' else 'M (equal divider)'}, {t:g} LSB")
    ax.set_xlabel("window shift s (\u00b5S)")
    ax.set_ylabel("cell area at tt (\u00b5m$^2$)")
    ax.set_xticks(shifts)
    ax.set_ylim(0, None)
    ax.set_title("(a) tt selections per window shift", fontsize=8.5, loc="left")
    ax.text(0.98, 0.97, "U is the same cell at 0.2 and 0.3 LSB", transform=ax.transAxes, ha="right", va="top",
            fontsize=6, color=MUTED)
    ax.legend(frameon=False, fontsize=6.2, loc="lower left")

    groups = []
    for t in (0.1, 0.2, 0.3):
        groups.append((f"tt\n{t:g}", [x for x in tt if abs(x["target_lsb"] - t) < 1e-9], None))
    for var, lab in (("linear", "PVT lin"), ("nonlinear", "PVT NL")):
        for t in (0.1, 0.2, 0.3):
            groups.append((f"{lab}\n{t:g}", [x for x in pvt if x["variant"] == var and abs(x["target_lsb"] - t) < 1e-9],
                           var))
    w = 0.36
    for i, (lab, rows, _) in enumerate(groups):
        for j, (scope, c, name) in enumerate((("shift_0", "#9ecae1", "window fixed (s = 0)"),
                                              ("all_shifts", "#08519c", "shift a design parameter for both"))):
            r = [x for x in rows if x["scope"] == scope]
            v = r[0]["area_ratio"] if r and r[0]["area_ratio"] is not None else np.nan
            bx.bar(i + (j - 0.5) * w, v, w * 0.92, color=c, label=name if i == 0 else None)
            if np.isfinite(v):
                bx.text(i + (j - 0.5) * w, v + 0.015, f"{v:.2f}", ha="center", va="bottom", fontsize=5.2, color=INK)
    bx.axhline(0.80, color="#c0392b", lw=0.9, ls="--", label="criterion 0.80")
    bx.axhline(1.0, color=MUTED, lw=0.6, ls=":")
    bx.set_xticks(range(len(groups)))
    bx.set_xticklabels([g[0] for g in groups], fontsize=6.2)
    bx.set_ylabel("area ratio A(M) / A(U)")
    bx.set_ylim(0, 1.4)
    bx.set_title("(b) area ratio with and without the window remedy (LSB target)", fontsize=8.5, loc="left")
    bx.legend(frameon=False, fontsize=6.2, loc="upper left")

    lv = np.arange(16)
    for k, f in enumerate(floor):
        cx.plot(lv, f["per_level_lsb"], marker="o", ms=2.5, lw=1.0, color=SHIFT_COL[k],
                label=f"s = {f['shift_us']:g} \u00b5S (rms {f['rms_lsb']:.2f})")
    cx.set_xlabel("level")
    cx.set_ylabel("PCM-noise bound error, 1 y (LSB)")
    cx.set_xticks([0, 5, 10, 15])
    cx.set_ylim(0, None)
    cx.set_title("(c) PCM-noise floor per shift (ideal node)", fontsize=8.5, loc="left")
    cx.legend(frameon=False, fontsize=6.2, loc="lower right")

    s0 = {(x["variant"], x["target_lsb"]): x["area_ratio"] for x in pvt if x["scope"] == "shift_0"}
    for var, mk in (("linear", "o"), ("nonlinear", "s")):
        for t, ls in ((0.2, "-"), (0.3, "--")):
            xs = [0.0] + sorted({x["shift_us"] for x in ph})
            ys = [s0[(var, t)]] + [next(x["area_ratio"] for x in ph if x["variant"] == var and x["shift_us"] == v
                                        and abs(x["target_lsb"] - t) < 1e-9) for v in xs[1:]]
            dx.plot(xs, ys, ls=ls, marker=mk, ms=4, mfc="none" if var == "nonlinear" else None, lw=1.1,
                    color="#0072B2" if var == "linear" else "#E69F00", label=f"{var} PCM, {t:g} LSB")
    dx.axhline(0.80, color="#c0392b", lw=0.9, ls="--", label="criterion 0.80")
    dx.set_xlabel("window shift s (\u00b5S); lowest level g_lo = 2.5 - s")
    dx.set_ylabel("A(M$_{wc}$) / A(U$_{wc}$), 25 PVT points")
    dx.set_xticks(xs)
    dx.set_ylim(0.4, 0.9)
    dx.set_title("(d) post hoc: PVT area ratio for each fixed shift", fontsize=8.5, loc="left")
    dx.legend(frameon=False, fontsize=6.2, loc="lower right", ncol=2)
    dx.text(0.02, 0.97, "at 0.3 LSB the linear and nonlinear selections coincide", transform=dx.transAxes, ha="left",
            va="top", fontsize=6, color=MUTED)

    for z in (ax, bx, cx, dx):
        z.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    out = ROOT / "figures" / "S4l_window_remedy"
    fig.savefig(out.with_suffix(".png"))
    fig.savefig(out.with_suffix(".pdf"))
    print(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
