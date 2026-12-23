"""Figures of S4e (from the stored outputs only; nothing is recomputed except the footprint split of the area proxy).

    python experiments/S4e_figures.py --run results/S4e_<stamp>

Writes figures/S4e_area_split.{png,pdf}: for each distinct (M*, U*) pair, the cell area proxy split into dividers,
pull-downs and inverter, with the system bound error (all bounds, 1 y, uniform drift, worse type), E' and the
measured top-level clipping (worse branch) next to each bar. Cells reused from S4d are read from the S4d run.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
import P0_codesign_probe as p0  # noqa: E402

INK = "#333333"
PART = {"dividers": "#0072B2", "pull-downs": "#56B4E9", "inverter": "#E69F00"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = ROOT / a.run
    cj = json.loads((run / "cells.json").read_text())
    cfg = json.loads((run / "config_used.json").read_text())
    cells = {c["id"]: c for c in cj["cells"]}
    src_run = {cid: run for cid in cells}
    for cid, src in cj["reused"].items():
        old = ROOT / cfg["reuse"][f"{src.lower()}_run"]
        cells[cid] = next(c for c in json.loads((old / "cells.json").read_text())["cells"] if c["id"] == cid)
        src_run[cid] = old
    e3b = json.loads((ROOT / "experiments" / "E3b_config.json").read_text())["circuit"]["inverters"]
    dec = json.loads((run / "decision.json").read_text())
    curves = {}
    for d_ in set(src_run.values()):
        curves.update({(r["design"], r["type"], r["condition"], r["node"], r["time"]): float(r["rms_noext_lsb"])
                       for r in csv.DictReader(open(d_ / "system" / "e54_curves_all.csv", encoding="utf-8"))})

    def inv_dims(name):
        if name in e3b:
            return e3b[name]
        m = float(name[6:])
        s = m ** 0.5
        b = e3b["INV_S"]
        if name.startswith("INV_Sn"):
            return {"wn": b["wn"] * s, "ln": b["ln"] * s, "wp": b["wp"], "lp": b["lp"]}
        return {"wn": b["wn"] * s, "ln": b["ln"] * s, "wp": b["wp"] * s, "lp": b["lp"] * s}

    def split(c):
        iv = inv_dims(c["inv"])
        wp, lp = p0.pd_size(c["k"])
        return {"dividers": p0.footprint(*c["lower"]) + p0.footprint(*c["upper"]),
                "pull-downs": 2 * p0.footprint(wp, lp),
                "inverter": p0.footprint(iv["wn"], iv["ln"]) + p0.footprint(iv["wp"], iv["lp"])}

    pairs, seen = [], set()
    for tg, v in dec["targets"].items():
        key = (v["Mstar"], v["Ustar"])
        if key in seen:
            continue
        seen.add(key)
        same = [t for t, w in dec["targets"].items() if (w["Mstar"], w["Ustar"]) == key]
        pairs.append((" and ".join(f"{int(t[1:]) / 100:g}" for t in same) + " LSB", v))
    plt.rcParams.update({"font.size": 8.5, "axes.labelcolor": INK, "text.color": INK})
    fig, axes = plt.subplots(1, len(pairs), figsize=(4.0 * len(pairs), 3.4), dpi=200, sharey=True)
    axes = list(axes) if len(pairs) > 1 else [axes]
    for ax, (lab, v) in zip(axes, pairs):
        for i, (who, cid) in enumerate((("M*", v["Mstar"]), ("U*", v["Ustar"]))):
            c = cells[cid]
            parts = split(c)
            bottom = 0.0
            for name, col in PART.items():
                ax.bar(i, parts[name], bottom=bottom, color=col, width=0.55, edgecolor="white", linewidth=1.0)
                bottom += parts[name]
            node = c["node"]
            err = max(curves[(cid, t, "unif", node, "1y")] for t in ("L6T", "UINV"))
            k5 = v["K5_values"]
            clip = max(k5[f"{who[0]}_{t}"]["share"] for t in ("L6T", "UINV"))
            e2 = v["energy2_M"] if who == "M*" else v["energy2_U"]
            ax.text(i, bottom + 0.8, f"{bottom:.1f} µm²\n{e2:.0f} fJ\nerror {err:.3f}\nclip {100 * clip:.1f} %",
                    ha="center", va="bottom", fontsize=6.8, color=INK)
            ax.text(i, -1.4, f"{who}\n{'remap' if node == 'dac_remap' else node}, D {c['d_v']:g}, pd x{c['k']:g}\n"
                             f"{c['inv']}, div {c['lower'][0]:.3g}/{c['lower'][1]:.3g}", ha="center", va="top", fontsize=6.4)
        ax.set_title(f"target {lab}: area ratio {v['area_ratio']:.2f}", fontsize=9)
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylim(0, 30)
        ax.set_xticks([])
        ax.grid(True, axis="y", color="#e3e3e3", lw=0.6)
        ax.set_axisbelow(True)
        for s in ("top", "right", "bottom"):
            ax.spines[s].set_visible(False)
        ax.spines["left"].set_color("#999999")
        ax.tick_params(colors=INK, labelsize=8)
    axes[0].set_ylabel("Cell area proxy (µm²)")
    fig.legend(handles=[Patch(color=col, label=name) for name, col in PART.items()], loc="lower center", ncol=3,
               frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"S4e_area_split.{ext}")
    print("figures written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
