"""Figures 1-8 of the manuscript, from the stored run records only (nothing is recomputed).

    python experiments/paper_figures.py            # all figures
    python experiments/paper_figures.py 1 3 7      # selected figures

Writes figures/paper/fig1_architecture.pdf, fig2_mechanism.pdf, fig3_validation.pdf, fig4_costmodel.pdf,
fig5_designspace.pdf, fig6_pvt.pdf, fig7_programmability.pdf and fig8_signoff_budget.pdf (and .png previews).
Fig. 1 is a drawing (schematic panel with schemdraw); Figs. 2-3 read the E1/E2/E3a/E3b records, Figs. 4-8 the
S4c-S4o and S1 records named below. Fig. 2 follows the figure script of the earlier manuscript version
(paper/figure_src/fig03_mechanism.py, same data and quantities).
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = ROOT / "figures" / "paper"
RUN = {
    "s4c": RES / "S4c_20261126_1703",
    "s4h": RES / "S4h_20261128_1154",
    "s4j": RES / "S4j_20261129_1033",
    "s4k": RES / "S4k_20261129_1702",
    "s4k_nl": RES / "S4k_posthoc_trim_nl_20261129_1744",
    "s4l": RES / "S4l_20261129_1833",
    "s4l_ph": RES / "S4l_posthoc_pershift_20261129_2058",
    "s1": RES / "S1_20261129_2215",
    "s4m": RES / "S4m_20261130_0437",
    "s4o": RES / "S4o_20261202_1744",
    "e1cal_pred": RES / "E2cal_E1_predict_20261014_0303",
    "e1cal_mc": RES / "E2cal_E1_20261014_0303",
    "e2": RES / "E2_20261014_0316",
    "e3a": RES / "E3a_20261014_0442",
    "e3b": RES / "E3b_20261014_0532",
}
W2, W1 = 7.14, 3.45
INK, MUTED, GRID = "#222222", "#8a8a8a", "#d9d9d9"
BLUE, ORANGE, GREEN, GRAY, RED = "#1f6fb4", "#e8772e", "#2a9d6f", "#9a9a9a", "#c0392b"
plt.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 7.5, "axes.labelsize": 7.5,
    "axes.titlesize": 7.5, "legend.fontsize": 6.4, "xtick.labelsize": 6.8, "ytick.labelsize": 6.8,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.labelcolor": INK,
    "text.color": INK, "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42,
})


def rows(path):
    return list(csv.DictReader(open(path, encoding="utf-8")))


def label(ax, s, title):
    ax.set_title(title, loc="left", fontsize=7.5, pad=4)
    ax.text(-0.02, 1.02, s, transform=ax.transAxes, ha="right", va="bottom", fontweight="bold", fontsize=8)


def clean(ax):
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(OUT / f"{name}.png", bbox_inches="tight", pad_inches=0.02, dpi=200)
    plt.close(fig)
    print("wrote", OUT / f"{name}.pdf")


VIOLET = "#7b5ea7"
NODE = {"dac_remap": (BLUE, "o", "input remap"), "supply": (ORANGE, "s", "divider supply")}
A_1Y = (365.25 * 86400.0 / 20.0) ** -0.049          # drift factor after one year, t0 = 20 s, nu = 0.049


def badge(ax, x, y, n, col, fs=6.5):
    ax.text(x, y, str(n), ha="center", va="center", fontsize=fs, color=col, zorder=6,
            bbox=dict(boxstyle="circle,pad=0.18", fc="white", ec=col, lw=0.8))


# ------------------------------------------------------------------------------------------------ Fig. 1
def fig1():
    from matplotlib.patches import FancyBboxPatch, Polygon
    import schemdraw
    import schemdraw.elements as elm
    from schemdraw import logic

    schemdraw.config(fontsize=7.5, font="STIXGeneral", lw=0.8, color=INK)

    def box(ax, x, y, w, h, text, ec=INK, fs=7):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12", fc="white", ec=ec,
                                    lw=0.8, zorder=3))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, zorder=4, linespacing=1.15)

    def arrow(ax, x0, y0, x1, y1, col=INK):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=5,
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=7))

    fig = plt.figure(figsize=(W2, 2.25))
    ax = fig.add_axes([0.0, 0.0, 0.36, 1.0])
    bx = fig.add_axes([0.38, 0.0, 0.62, 1.0])

    # (a) array: input map (node 1), replica cells, divider supplies (node 2), rows on match lines
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 7.2)
    ax.axis("off")
    cols_x = [3.6, 4.7, 5.8, 7.2]
    for xx, lab in zip(cols_x, ["$x_1$", "$x_2$", "", "$x_N$"]):
        if lab:
            ax.text(xx, 7.1, lab, ha="center", va="top", fontsize=7.5)
            arrow(ax, xx, 6.75, xx, 6.32)
    ax.text(6.5, 6.85, r"$\cdots$", ha="center", va="center", fontsize=7.5)
    box(ax, 3.05, 5.6, 4.85, 0.72, r"input map + DAC: $x_j \mapsto V_{\mathrm{DL},j}$", ec=BLUE)
    badge(ax, 3.05, 6.32, 1, BLUE)
    box(ax, 0.05, 5.45, 2.3, 1.2, "$N$ replica\nPCM cells\n$\\to\\hat a$", ec=MUTED, fs=6.8)
    arrow(ax, 2.35, 5.96, 3.05, 5.96, col=MUTED)
    arrow(ax, 1.2, 5.45, 1.2, 4.62, col=MUTED)
    box(ax, 0.05, 1.0, 1.75, 3.6, "divider\nsupplies\n$V_{\\mathrm{SL,lo}}$,\n$V_{\\mathrm{SL,hi}}$", ec=ORANGE)
    badge(ax, 0.05, 1.0, 2, ORANGE)
    rows_y = [4.15, 3.3, 2.45, 1.3]
    for yy in rows_y:
        ax.plot([1.8, 2.6], [yy, yy], color=ORANGE, lw=0.8, zorder=1)
        ax.plot([2.6, 8.15], [yy + 0.32, yy + 0.32], color=INK, lw=1.2, zorder=1)
        ax.add_patch(Polygon([[8.15, yy + 0.12], [8.15, yy + 0.52], [8.5, yy + 0.32]], closed=True, fc="white",
                             ec=INK, lw=0.7, zorder=3))
        ax.plot([8.5, 8.75], [yy + 0.32, yy + 0.32], color=INK, lw=0.8)
    ax.text(2.62, rows_y[0] + 0.48, "ML", fontsize=6.8, ha="left", va="bottom")
    for xx in cols_x:
        ax.plot([xx, xx], [5.6, 0.95], color=BLUE, lw=0.8, zorder=1)
    for yy in rows_y:
        for xx in cols_x:
            ax.add_patch(FancyBboxPatch((xx - 0.33, yy - 0.25), 0.66, 0.5, boxstyle="round,pad=0.0,rounding_size=0.08",
                                        fc="#efefef", ec=INK, lw=0.6, zorder=2))
        ax.text(6.5, yy, r"$\cdots$", ha="center", va="center", fontsize=7.5, zorder=4)
    for xx in cols_x:
        ax.text(xx, 1.9, r"$\vdots$", ha="center", va="center", fontsize=7.5, zorder=4)
    box(ax, 8.8, 1.3, 1.15, 3.2, "leaf\nvotes\n$\\downarrow$\nclass")
    ax.text(5.0, 0.42, r"cell: one feature interval $[\theta_{\mathrm{lo}},\theta_{\mathrm{hi}}]$", ha="center",
            fontsize=6.8)
    ax.text(5.0, 0.0, "row: one root-to-leaf path of a tree", ha="center", fontsize=6.8)
    ax.text(-0.1, 7.25, "(a)", fontweight="bold", fontsize=8, ha="left", va="bottom")

    # (b) 6T2M cell; element directions are set explicitly (schemdraw keeps the last direction otherwise)
    d = schemdraw.Drawing(canvas=bx)
    ml_y, dl_y, ox = 6.2, -1.15, 8.2
    d1 = d.add(elm.NFet().theta(0).reverse().anchor("drain").at((2.0, 1.5)))
    d.add(elm.Ground().theta(0).at(d1.source))
    g1 = d.add(elm.Memristor().at(d1.drain).up().length(3.0).label(r"$G_{\mathrm{lo}}$", loc="top", ofst=0.15))
    d.add(elm.Dot(open=True).at(g1.end))
    d.add(elm.Dot().at(d1.drain))
    p1 = d.add(elm.NFet().theta(0).reverse().anchor("drain").at((5.2, 4.8)))
    d.add(elm.Ground().theta(0).at(p1.source))
    d.add(elm.Line().at(p1.drain).toy(ml_y))
    d.add(elm.Dot().at((5.2, ml_y)))
    for a_, b_ in ((d1.drain, (3.2, d1.drain.y)), ((3.2, d1.drain.y), (3.2, p1.gate.y)), ((3.2, p1.gate.y), p1.gate)):
        d.add(elm.Line().at(a_).to(b_))
    d2 = d.add(elm.NFet().theta(0).reverse().anchor("drain").at((2.0 + ox, 1.5)))
    d.add(elm.Ground().theta(0).at(d2.source))
    g2 = d.add(elm.Memristor().at(d2.drain).up().length(3.0).label(r"$G_{\mathrm{hi}}$", loc="top", ofst=0.15))
    d.add(elm.Dot(open=True).at(g2.end))
    d.add(elm.Dot().at(d2.drain))
    inv = d.add(logic.Not().at((11.6, 4.05)).right())
    xw = inv.in1.x - 0.45
    for a_, b_ in ((d2.drain, (xw, d2.drain.y)), ((xw, d2.drain.y), (xw, inv.in1.y)), ((xw, inv.in1.y), inv.in1)):
        d.add(elm.Line().at(a_).to(b_))
    p2 = d.add(elm.NFet().theta(0).reverse().anchor("drain").at((15.2, 4.8)))
    d.add(elm.Ground().theta(0).at(p2.source))
    d.add(elm.Line().at(p2.drain).toy(ml_y))
    d.add(elm.Dot().at((15.2, ml_y)))
    d.add(elm.Line().at(inv.out).to(p2.gate))
    d.add(elm.Line().at((-0.4, ml_y)).to((16.6, ml_y)).linewidth(1.3))
    for dv in (d1, d2):
        d.add(elm.Wire("|-").at(dv.gate).to((dv.gate.x - 0.3, dl_y)))
    d.add(elm.Line().at((-0.4, dl_y)).to((d2.gate.x, dl_y)).color(BLUE))
    d.draw(show=False)
    bx.set_aspect("equal")
    bx.axis("off")
    t = dict(fontsize=7.2, color=INK)
    bx.text(-0.5, ml_y + 0.15, "ML", ha="left", va="bottom", **t)
    bx.text(16.6, ml_y + 0.15, "precharged, sensed at $t_s$", ha="right", va="bottom", **t)
    bx.text(-0.5, dl_y + 0.12, "DL", ha="left", va="bottom", color=BLUE, fontsize=7.2)
    badge(bx, 1.3, dl_y, 1, BLUE)
    for xo, name in ((0.0, "lo"), (ox, "hi")):
        bx.text(2.0 + xo, g1.end.y + 0.25, rf"$V_{{\mathrm{{SL,{name}}}}}$", ha="center", va="bottom", **t)
        badge(bx, 3.05 + xo, g1.end.y + 0.45, 2, ORANGE)
        bx.text(2.25 + xo, 0.72, "divider", ha="left", va="center", **t)
    bx.text(2.15, 1.62, "$X$", ha="left", va="bottom", **t)
    bx.text(2.15 + ox, 1.62, "$Y$", ha="left", va="bottom", **t)
    bx.text(inv.out.x + 0.15, inv.out.y + 0.12, "$Z$", ha="left", va="bottom", **t)
    bx.text((inv.in1.x + inv.out.x) / 2, inv.in1.y + 0.55, "inverter", ha="center", va="bottom", **t)
    bx.text(5.45, 4.05, "pull-down", ha="left", va="center", **t)
    bx.text(15.45, 4.05, "pull-down", ha="left", va="center", **t)
    bx.text(4.0, 0.45, "match if $V_X<V_{\\mathrm{sw}}$,\ni.e. $x>\\theta_{\\mathrm{lo}}$", ha="left", va="center",
            fontsize=6.8, linespacing=1.1)
    bx.text(4.0 + ox, 0.45, "match if $V_Y>V_Y^{*}$,\ni.e. $x\\leq\\theta_{\\mathrm{hi}}$", ha="left", va="center",
            fontsize=6.8, linespacing=1.1)
    badge(bx, 1.0, -2.25, 1, BLUE)
    bx.text(1.45, -2.25, r"input remap: $V_{\mathrm{DL}}=\mathcal{M}_{\hat a}(x)=I_0^{-1}\!\left(\hat a\,G(x)\,D\right)$",
            ha="left", va="center", fontsize=7.2)
    badge(bx, 1.0, -3.05, 2, ORANGE)
    bx.text(1.45, -3.05, r"divider supply: $V_{\mathrm{SL,lo}}=V_{\mathrm{sw,nom}}+D/\hat a$,  "
            r"$V_{\mathrm{SL,hi}}=V^{*}_{Y,\mathrm{nom}}+D/\hat a$", ha="left", va="center", fontsize=7.2)
    bx.set_xlim(-0.8, 17.0)
    bx.set_ylim(-3.5, 7.0)
    bx.text(-0.8, 7.0, "(b)", fontweight="bold", fontsize=8, ha="left", va="bottom")
    save(fig, "fig1_architecture")


# ------------------------------------------------------------------------------------------------ Fig. 2
def fig2():
    """In-sample calibration runs on the E1 design points P1 (L = 0.15 um) and P3 (L = 4 um), W = 0.42 um, D = 0.2 V,
    minimum pull-down, tt, 27 C: divider sensitivities of the frozen E2 predictor and per-threshold rms errors after one
    year (prediction against 300-instance Monte Carlo without clipping)."""
    preds = json.loads((RUN["e1cal_pred"] / "predictions.json").read_text())
    prof = rows(RUN["e1cal_mc"] / "profile.csv")
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.4), gridspec_kw={"width_ratios": [1.12, 1, 1]})
    ax = axs[0]
    i_t0 = (2.5 + 20.0 * np.arange(16) / 15.0) * 0.2          # uA, I = G(theta) D at D = 0.2 V
    par = {"vth0": (INK, "o"), "voff": (VIOLET, "^")}
    for dsg, ls in (("P1", "-"), ("P3", "--")):
        pr = preds[dsg]["predictions"]["1y"]
        for p_, (col, _) in par.items():
            if dsg == "P3" and p_ != "vth0":
                continue
            cur = np.concatenate([i_t0, A_1Y * i_t0])
            val = np.concatenate([pr["s_at_I"][p_], pr["s_at_aI"][p_]])
            o = np.argsort(cur)
            ax.plot(cur[o], val[o], ls, color=col, lw=1.0, zorder=2)
    pr1 = preds["P1"]["predictions"]["1y"]
    for p_, (col, mk) in par.items():
        x0, x1 = i_t0[-1], A_1Y * i_t0[-1]
        y0, y1 = pr1["s_at_I"][p_][-1], pr1["s_at_aI"][p_][-1]
        ax.plot([x0], [y0], mk, color=col, ms=4.2, zorder=4)
        ax.plot([x1], [y1], mk, ms=4.2, mfc="white", mec=col, mew=0.9, zorder=4)
        ax.annotate("", xy=(x1 * 1.04, y1 + 0.018), xytext=(x0 * 0.96, y0 + 0.018), zorder=3,
                    arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=6))
    ax.set_xscale("log")
    ax.set_xlim(0.2, 6.0)
    ax.set_xticks([0.25, 0.5, 1, 2, 4])
    ax.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
    ax.minorticks_off()
    ax.set_ylim(-0.01, 0.56)
    ax.set_xlabel(r"divider current ($\mu$A)")
    ax.set_ylabel(r"sensitivity $s_p=-\partial\ln I_D/\partial z_p$")
    yb = (0.535, 0.505)
    ax.plot([i_t0[0], i_t0[-1]], [yb[0]] * 2, "-", color="#555555", lw=2.0, solid_capstyle="butt")
    ax.text(i_t0[0] / 1.07, yb[0], "$I$", fontsize=7.2, color="#555555", va="center", ha="right")
    ax.plot([A_1Y * i_t0[0], A_1Y * i_t0[-1]], [yb[1]] * 2, "-", color=BLUE, lw=2.0, solid_capstyle="butt")
    ax.text(A_1Y * i_t0[-1] * 1.07, yb[1], "$aI$ (input remap, 1 y)", fontsize=6.8, color=BLUE, va="center")
    h = [plt.Line2D([], [], color=INK, lw=1.0, label=r"vth0, $L$ = 0.15 $\mu$m"),
         plt.Line2D([], [], color=VIOLET, lw=1.0, label=r"voff, $L$ = 0.15 $\mu$m"),
         plt.Line2D([], [], color=INK, lw=1.0, ls="--", label=r"vth0, $L$ = 4 $\mu$m"),
         plt.Line2D([], [], color="#555555", marker="o", ls="none", ms=4.2, label=r"$\theta$ = 1 at $I$"),
         plt.Line2D([], [], color="#555555", marker="o", mfc="white", ls="none", ms=4.2, label=r"$\theta$ = 1 at $aI$")]
    ax.legend(handles=h, loc="upper right", frameon=False, labelspacing=0.15, handlelength=1.6,
              bbox_to_anchor=(1.0, 0.9))
    label(ax, "(a)", r"divider sensitivity, $W$ = 0.42 $\mu$m")
    clean(ax)
    theta = np.arange(16) / 15.0
    for ax, dsg, title in ((axs[1], "P1", r"(b)|short divider, $L$ = 0.15 $\mu$m"),
                           (axs[2], "P3", r"(c)|long divider, $L$ = 4 $\mu$m")):
        pt = preds[dsg]["predictions"]["1y"]["per_theta_ms_x"]
        for node, (col, mk, name) in NODE.items():
            pr = 15.0 * np.sqrt(np.array(pt[f"pdk|{node}"]))
            sel = [r for r in prof if (r["condition"], r["setting"], r["node"], r["time"]) == (dsg, "pdk", node, "1y")]
            assert len(sel) == 16
            ax.plot(theta, pr, "-", color=col, lw=1.1, zorder=2)
            ax.plot([float(r["theta"]) for r in sel], [float(r["sim_rms"]) for r in sel], mk, color=col, ms=3.4,
                    mec="white", mew=0.5, zorder=3)
        ax.set_xlim(-0.03, 1.03)
        ax.set_ylim(0, 1.7)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
        ax.set_xlabel(r"threshold $\theta$")
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        lab, tit = title.split("|")
        label(ax, lab, tit)
        clean(ax)
    axs[1].set_ylabel("rms bound error after 1 y (LSB)")
    h = [plt.Line2D([], [], color=BLUE, marker="o", mec="white", mew=0.5, ms=3.4, label="input remap"),
         plt.Line2D([], [], color=ORANGE, marker="s", mec="white", mew=0.5, ms=3.4, label="divider supply"),
         plt.Line2D([], [], color="#555555", lw=1.1, label="first-order prediction"),
         plt.Line2D([], [], color="#555555", marker="o", ls="none", ms=3.4, label="Monte Carlo (300)")]
    axs[2].legend(handles=h, loc="upper left", frameon=False, labelspacing=0.18)
    fig.tight_layout(w_pad=1.2)
    save(fig, "fig2_mechanism")


# ------------------------------------------------------------------------------------------------ Fig. 3
def fig3():
    """Frozen predictions against Monte Carlo, rms bound error one year after programming, PDK mismatch: E2 (28 tests),
    E3b (10 tests), E3a (173 usable supply-node tests; the input-remap rows test its immunity to the read)."""
    e2 = [x for x in rows(RUN["e2"] / "compare.csv") if x["time"] == "1y" and x["setting"] == "pdk"]
    e3b = [x for x in rows(RUN["e3b"] / "compare.csv") if x["time"] == "1y" and x["setting"] == "pdk"]
    e3a = [x for x in rows(RUN["e3a"] / "compare.csv") if x["time"] == "1y"]
    inv = {c["id"]: c["inverter"] for c in json.loads((RUN["e3b"] / "config_used.json").read_text())["conditions"]}
    assert len(e2) == 28 and len(e3b) == 10
    sup = [x for x in e3a if x["node"] != "dac_remap" and float(x["invalid_frac"]) == 0.0]
    assert len(sup) == 173 and all(x["pass"] == "True" for x in e2 + e3b + sup)

    def band(ax, lo, hi):
        xs = np.geomspace(lo, hi, 200)
        tol = np.maximum(0.15 * xs, 0.02)
        ax.fill_between(xs, np.maximum(xs - tol, lo * 0.5), xs + tol, color="#eceae6", lw=0, zorder=0)
        ax.plot(xs, xs, color=MUTED, lw=0.7, zorder=1)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        fmt = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")
        ax.xaxis.set_major_formatter(fmt)
        ax.yaxis.set_major_formatter(fmt)
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

    def pct(v):
        return f"{100 * v:+.1f}%".replace("-", "\u2212")

    def worst(rs):
        x = max(rs, key=lambda r: abs(float(r["rel_diff"])))
        return x, float(x["rel_diff"])

    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.55))
    ax = axs[0]
    band(ax, 0.025, 1.6)
    for node, (col, mk, name) in NODE.items():
        r = [x for x in e2 if x["node"] == node]
        ax.plot([float(x["sim_rms_lsb"]) for x in r], [float(x["pred_rms_lsb"]) for x in r], mk, color=col, ms=3.6,
                mec="white", mew=0.4, label=name, zorder=3)
    w, rel = worst(e2)
    ax.annotate(f"{w['condition']}: {pct(rel)}", (float(w["sim_rms_lsb"]), float(w["pred_rms_lsb"])),
                xytext=(0.95, 0.38), textcoords="data", fontsize=6.6, ha="center",
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.5))
    ax.text(0.04, 0.96, f"{len(e2)}/{len(e2)} within tolerance", transform=ax.transAxes, va="top", fontsize=6.8)
    ax.legend(frameon=False, loc="lower right")
    ax.set_xlabel("Monte Carlo rms error (LSB)")
    ax.set_ylabel("predicted rms error (LSB)")
    label(ax, "(a)", "lower-bound branch, 14 new conditions")
    bx = axs[1]
    band(bx, 0.06, 1.6)
    for x in e3b:
        col, mk, _ = NODE[x["node"]]
        filled = inv[x["condition"]] == "INV_S"
        bx.plot(float(x["sim_rms_lsb"]), float(x["pred_rms_lsb"]), mk, ms=4.0, mfc=col if filled else "white", mec=col,
                mew=0.9, zorder=3)
    w, rel = worst(e3b)
    bx.text(0.04, 0.96, f"{len(e3b)}/{len(e3b)} within tolerance\nlargest deviation {pct(rel)}",
            transform=bx.transAxes, va="top", fontsize=6.8)
    bx.plot([], [], "o", color="#555555", ms=3.6, label="skewed inverter (INV_S)")
    bx.plot([], [], "o", mfc="white", mec="#555555", ms=3.6, label="minimum inverter (INV_M)")
    bx.legend(frameon=False, loc="lower right")
    bx.set_xlabel("Monte Carlo rms error (LSB)")
    label(bx, "(b)", "upper-bound branch (with inverter)")
    cx = axs[2]
    band(cx, 0.01, 120)
    cx.axvspan(15, 120, color="#f6f0f0", lw=0, zorder=0)
    cx.text(16.5, 0.012, "beyond the\ninput range", fontsize=6.0, color=MUTED, va="bottom")
    for nd, col, mk, name in (("supply_lin", ORANGE, "s", "supply, linear rule"),
                              ("supply_rep", GREEN, "D", "supply, replica rule")):
        r = [x for x in sup if x["node"] == nd]
        cx.plot([float(x["sim_rms_lsb"]) for x in r], [float(x["pred_rms_lsb"]) for x in r], mk, color=col,
                ms=3.0 if mk == "s" else 2.7, mec="white", mew=0.3, label=name, zorder=3)
    r = [x for x in e3a if x["node"] == "dac_remap"]
    cx.plot([float(x["sim_rms_lsb"]) for x in r], [float(x["pred_rms_lsb"]) for x in r], "o", color=BLUE, ms=3.0,
            mec="white", mew=0.3, label="input remap", zorder=4)
    w, rel = worst(sup)
    cx.text(0.04, 0.96, f"supply: {len(sup)}/{len(sup)} within tolerance\n(3 excluded by the frozen validity rule)\n"
            f"largest deviation {pct(rel)}", transform=cx.transAxes, va="top", fontsize=6.6)
    cx.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.1))
    cx.set_xlabel("Monte Carlo rms error (LSB)")
    label(cx, "(c)", "nonlinear PCM read characteristic")
    for a_ in axs:
        clean(a_)
    fig.tight_layout(w_pad=1.0)
    save(fig, "fig3_validation")


# ------------------------------------------------------------------------------------------------ Fig. 4
def fig4():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(W2, 2.45))
    clip = rows(RUN["s4c"] / "clip_check_s4b.csv") + rows(RUN["s4c"] / "K6_rows.csv")
    xs = np.linspace(0, 0.32, 50)
    ax.fill_between(xs, np.minimum(xs - np.maximum(0.03, 0.25 * xs), xs), xs + np.maximum(0.03, 0.25 * xs),
                    color="#eef2f6", lw=0, label=r"tolerance $\max(3$ pp$, 25\%)$")
    ax.plot(xs, xs, color=MUTED, lw=0.6, ls="--")
    n_pass = 0
    for r in clip:
        p, m = float(r["predicted_c"]), float(r["measured"])
        n_pass += r["pass"] == "True"
        col = BLUE if r["type"] == "L6T" else ORANGE
        ax.plot(p, m, "o" if r["type"] == "L6T" else "^", ms=3.2, mfc=col, mec="white", mew=0.3)
    ax.plot([], [], "o", ms=3.2, color=BLUE, label="lower bounds")
    ax.plot([], [], "^", ms=3.2, color=ORANGE, label="upper bounds")
    ax.set_xlim(-0.005, 0.32)
    ax.set_ylim(-0.005, 0.32)
    ax.set_xlabel("predicted clipped share (levels 13–15)")
    ax.set_ylabel("measured clipped share (2000 instances)")
    ax.text(0.97, 0.05, f"{n_pass}/{len(clip)} within tolerance", transform=ax.transAxes, ha="right", fontsize=6.6)
    ax.legend(frameon=False, loc="upper left")
    label(ax, "(a)", "programmability: top-level clipping")
    clean(ax)

    k18 = rows(RUN["s4k"] / "k18_clipping_term.csv")
    sysv = np.array([float(r["system_lsb"]) for r in k18])
    pc = np.array([float(r["pred_clip_lsb"]) for r in k18])
    pn = np.array([float(r["pred_noclip_lsb"]) for r in k18])
    lo, hi = 0.03, 1.2
    xs = np.geomspace(lo, hi, 30)
    bx.fill_between(xs, xs / 1.10, xs * 1.10, color="#eef2f6", lw=0, label=r"$\pm10\%$")
    bx.plot(xs, xs, color=MUTED, lw=0.6, ls="--")
    bx.plot(pn, sysv, "o", ms=3.0, mfc="none", mec=GRAY, mew=0.6, label="law without clipping term")
    bx.plot(pc, sysv, "o", ms=3.0, mfc=BLUE, mec="white", mew=0.3, label="law with clipping term")
    rc, rn = np.max(np.abs(sysv / pc - 1)), np.max(np.abs(sysv / pn - 1))
    bx.text(0.97, 0.05, f"{len(k18)} cell–dataset pairs\nlargest deviation {100 * rc:.2f}% (without term {100 * rn:.1f}%)",
            transform=bx.transAxes, ha="right", fontsize=6.6)
    bx.set_xscale("log")
    bx.set_yscale("log")
    bx.set_xlim(lo, hi)
    bx.set_ylim(lo, hi)
    bx.set_xlabel("occupancy-weighted law (rms, LSB)")
    bx.set_ylabel("forest system, 1 y (rms, LSB)")
    bx.legend(frameon=False, loc="upper left")
    label(bx, "(b)", "error laws in the forest system")
    clean(bx)
    fig.tight_layout(w_pad=2.5)
    save(fig, "fig4_costmodel")


# ------------------------------------------------------------------------------------------------ Fig. 5
def fig5():
    guard = json.loads((ROOT / "experiments" / "S4_config.json").read_text())["cell_model"]["guards"]
    sp = rows(RUN["s4l"] / "space_tt_s000.csv")
    sel = {x["target_lsb"]: x for x in json.loads((RUN["s4l"] / "tt_selection.json").read_text()) if x["scope"] == "shift_0"}
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.55), sharey=True)
    for ax, r_, tag in ((axs[0], 0.2, "(a)"), (axs[1], 0.3, "(b)")):
        for fam, col, lim in (("U", GRAY, 1.10), ("M", BLUE, 1.0)):
            x = np.array([float(q["e_cell"]) / (guard[q["node"]] * r_) for q in sp if q["family"] == fam])
            y = np.array([float(q["area_um2"]) for q in sp if q["family"] == fam])
            ok = np.array([float(q["p_clip_top_c"]) <= 0.05 for q in sp if q["family"] == fam])
            ax.plot(x[~ok], y[~ok], ".", ms=1.6, color=col, alpha=0.22, mew=0, rasterized=True)
            ax.plot(x[ok], y[ok], "o", ms=2.0, mfc=col, mec="none", alpha=0.75, rasterized=True)
        ax.axvline(1.10, color=GRAY, lw=0.7, ls="--")
        ax.axvline(1.0, color=BLUE, lw=0.7, ls="--")
        s = sel[r_]
        for fam, col, mk in (("U", "#555555", "s"), ("M", BLUE, "D")):
            d = s[fam]
            ax.plot(d["e_cell"] / (guard[d["node"]] * r_), d["area_um2"], mk, ms=6.5, mfc="none", mec=col, mew=1.3)
            ax.annotate(f"{fam}*: {d['area_um2']:.2f} µm²", (d["e_cell"] / (guard[d["node"]] * r_), d["area_um2"]),
                        textcoords="offset points", xytext=(8, 5) if fam == "U" else (-8, -4), ha="left" if fam == "U" else "right",
                        va="bottom" if fam == "U" else "top", fontsize=6.6, color=col,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9))
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.12, 12)
        ax.set_ylim(4, 300)
        ax.set_xlabel(f"law error / (guard × {r_:g} LSB)")
        label(ax, tag, f"design space at tt, 27 °C, target {r_:g} LSB (area ratio {s['area_ratio']:.3f})")
        clean(ax)
    axs[0].set_ylabel(r"cell area ($\mu$m$^2$)")
    axs[0].plot([], [], "o", ms=3, color=GRAY, label="U: uniform upsizing")
    axs[0].plot([], [], "o", ms=3, color=BLUE, label="M: equal-divider co-design")
    axs[0].plot([], [], "o", ms=3, color="k", alpha=0.75, label="programmable (top-level clipping $\\leq$ 5%)")
    axs[0].plot([], [], ".", ms=3, color="k", alpha=0.25, label="not programmable")
    axs[0].legend(frameon=False, loc="upper right")
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig5_designspace")


# ------------------------------------------------------------------------------------------------ Fig. 6
def fig6():
    cfg = json.loads((RUN["s4j"] / "config_used.json").read_text())
    p = cfg["pvt"]
    tag = lambda c, t: f"{c}{'m' if t < 0 else ''}{abs(t)}"  # noqa: E731
    tags = [tag(c, t) for c in p["corners_correlated"] for t in p["temps_c"]]
    tags += [tag(c, t) for c in p["corners_skewed"] for t in p["temps_c"]]
    tags += [f"{b}_v{round(100 * v)}" for b in p["vdd_points"] for v in p["vdd_v"]]
    dec = json.loads((RUN["s4j"] / "decision.json").read_text())
    hdec = json.loads((RUN["s4h"] / "decision.json").read_text())
    ttp = rows(RUN["s4j"] / "tt_designs_pvt.csv")
    # 25-point selections with the top-level clipping signed off by Monte Carlo near the limit (S4o groups; at 0.2
    # and 0.3 LSB they equal S4md and S4me)
    s4o = {x["group"]: x for x in json.loads((RUN["s4o"] / "decision.json").read_text())["selections"]}
    fails = {(float(t), r, q) for t, r, q in dec["J2_failures"]}
    fig = plt.figure(figsize=(W2, 3.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1])
    ax = fig.add_subplot(gs[0])
    x = np.arange(len(tags))
    tcol = {0.1: GREEN, 0.2: ORANGE, 0.3: BLUE}
    for role, mk, dx in (("Ustar", "s", -0.16), ("Mstar", "o", 0.16)):
        for r_ in (0.1, 0.2, 0.3):
            ys, fx, fy = [], [], []
            for i, tg in enumerate(tags):
                row = next((q for q in ttp if float(q["target_lsb"]) == r_ and q["role"] == role and q["pvt"] == tg), None)
                v = float(row["e_over_target"]) if row and row["e_over_target"] not in ("", "None") else np.nan
                ys.append(v)
                if (r_, role, tg) in fails:
                    fx.append(i + dx)
                    fy.append(v)
            ax.plot(x + dx, ys, mk, ms=3.0, mfc="none" if role == "Ustar" else tcol[r_], mec=tcol[r_], mew=0.7,
                    label=f"{'U*' if role == 'Ustar' else 'M*'}, {r_:g} LSB")
            ax.plot(fx, fy, "x", ms=5, color=RED, mew=0.8)
    ax.plot([], [], "x", ms=5, color=RED, mew=0.8, label="fails (error or clipping)")
    for b in (8.5, 14.5):
        ax.axvline(b, color=MUTED, lw=0.5, ls=":")
    for xx, txt in ((4, "correlated corners, 1.8 V"), (11.5, "skewed corners, 1.8 V"), (19.5, "VDD 1.62 / 1.98 V")):
        ax.text(xx, 1.66, txt, ha="center", va="bottom", fontsize=6.4, color=MUTED)
    ax.axhline(1.10, color=MUTED, lw=0.6, ls="--")
    ax.set_xticks(x)
    # The SkyWater files named sf hold nMOS-fast / pMOS-slow models and fs the reverse (drive currents checked in
    # S4j); the labels give the physical corner, nMOS first.
    phys = {"sf": "fs", "fs": "sf"}
    ax.set_xticklabels([(phys.get(t[:2], t[:2]) + t[2:]).replace("_v", "\n") for t in tags], fontsize=5.6)
    ax.set_xlim(-0.6, len(tags) - 0.4)
    ax.set_ylim(0, 1.8)
    ax.set_ylabel("law error / (guard × target)")
    ax.legend(frameon=False, ncol=7, loc="upper left", bbox_to_anchor=(0, -0.24), fontsize=5.9)
    label(ax, "(a)", "cells signed off at tt, 27 °C, 1.8 V, evaluated at the 25 points")
    clean(ax)

    bx = fig.add_subplot(gs[1])

    def area(b):
        return np.nan if b is None else b["area_um2"]
    groups = [("tt", lambda r_, k: area(dec["tt_selection"][f"{r_:g}"][k + "star"])),
              ("9 points", lambda r_, k: area(next(q for q in hdec["H2_rows"] if q["target_lsb"] == r_)[k + "_wc"])),
              ("25 points", lambda r_, k: s4o[f"W15|linear|{r_:g}"][k]["area"]),
              ("25 points, nonlinear PCM", lambda r_, k: s4o[f"W15|v1_b+0|{r_:g}"][k]["area"]),
              ("25 points, level 15\nnot programmed", lambda r_, k: s4o[f"W14|linear|{r_:g}"][k]["area"])]
    w = 0.36
    xt, xl = [], []
    for gi, (gname, fn) in enumerate(groups):
        for ti, r_ in enumerate((0.1, 0.2, 0.3)):
            pos = gi * 4 + ti
            vu, vm = fn(r_, "U"), fn(r_, "M")
            bx.bar(pos - w / 2, vu, w, color=GRAY, label="U (uniform upsizing)" if gi + ti == 0 else None)
            bx.bar(pos + w / 2, vm, w, color=BLUE, label="M (equal-divider co-design)" if gi + ti == 0 else None)
            if np.isfinite(vu) and np.isfinite(vm):
                bx.text(pos, max(vu, vm) + 1.5, f"{vm / vu:.2f}", ha="center", fontsize=5.8)
            xt.append(pos)
            xl.append(f"{r_:g}")
        bx.annotate(gname, (gi * 4 + 1, -0.21), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=6.4)
    bx.set_xticks(xt)
    bx.set_xticklabels(xl)
    bx.set_ylabel(r"cell area ($\mu$m$^2$)")
    bx.set_ylim(0, 75)
    bx.legend(frameon=False, loc="upper left")
    label(bx, "(b)", "selected cells per target (LSB) and sign-off (25 points: clipping near the limit by Monte Carlo); "
                     "numbers: area ratio M/U")
    clean(bx)
    fig.tight_layout(h_pad=2.0)
    save(fig, "fig6_pvt")


# ------------------------------------------------------------------------------------------------ Fig. 7
def fig7():
    k = json.loads((RUN["s4k"] / "pvt_selection.json").read_text())["rows"]
    nl = [x for x in json.loads((RUN["s4k_nl"] / "selection.json").read_text()) if x["grid"] == "v1_b+0"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(W2, 2.25), gridspec_kw={"width_ratios": [1.05, 1]})
    var = (("keep", "on both cells"), ("trim_U", "removed for U"), ("trim_both", "removed for both"))
    cols = (BLUE, ORANGE, GRAY)
    w = 0.26
    xt, xl = [], []
    for gi, (src, gname) in enumerate(((k, "linear PCM"), (nl, "nonlinear PCM ($V_0$ = 1 V)"))):
        for ti, r_ in enumerate((0.2, 0.3)):
            pos = gi * 3 + ti
            for vi, (v, vn) in enumerate(var):
                q = next(x for x in src if x["variant"] == v and abs(x["target_lsb"] - r_) < 1e-9)
                ax.bar(pos + (vi - 1) * w, q["area_ratio"], w * 0.92, color=cols[vi], label=vn if pos == 0 else None)
                ax.text(pos + (vi - 1) * w, q["area_ratio"] + 0.03, f"{q['area_ratio']:.2f}", ha="center", fontsize=5.4)
            xt.append(pos)
            xl.append(f"{r_:g}")
        ax.annotate(gname, (gi * 3 + 0.5, -0.2), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=6.6)
    ax.axhline(0.80, color=RED, lw=0.7, ls="--")
    ax.axhline(1.0, color=MUTED, lw=0.5, ls=":")
    ax.set_xticks(xt)
    ax.set_xticklabels(xl)
    ax.set_ylim(0, 2.05)
    ax.set_ylabel("area ratio M/U, 25 points")
    ax.legend(frameon=False, loc="upper center", ncol=3, title="top-level clipping limit (5%)", title_fontsize=6.4)
    label(ax, "(a)", "an ideal clipping remedy removes the advantage")
    clean(ax)

    s0 = {(x["variant"], x["target_lsb"]): x["area_ratio"] for x in json.loads((RUN["s4l"] / "pvt_selection.json").read_text())["rows"]
          if x["scope"] == "shift_0"}
    ph = []
    for f in sorted(RUN["s4l_ph"].glob("pershift_s*.json")):
        ph += json.loads(f.read_text())["rows"]
    shifts = [0.0] + sorted({x["shift_us"] for x in ph})
    margin = lambda g_top: np.log(25.0 / g_top)  # noqa: E731
    for vr, mk, col in (("linear", "o", BLUE), ("nonlinear", "s", ORANGE)):
        for r_, ls in ((0.2, "-"), (0.3, "--")):
            ys = [s0[(vr, r_)]] + [next(x["area_ratio"] for x in ph if x["variant"] == vr and x["shift_us"] == s
                                        and abs(x["target_lsb"] - r_) < 1e-9) for s in shifts[1:]]
            bx.plot([margin(22.5 - s) for s in shifts], ys, ls=ls, marker=mk, ms=3.4, lw=1.0, color=col,
                    mfc="none" if vr == "nonlinear" else col, label=f"window shift, {vr}, {r_:g} LSB")
    for vr, col in (("linear", BLUE), ("nonlinear", ORANGE)):
        f = RUN["s4m"] / f"pvt_{vr}.json"
        if f.is_file():
            for q in json.loads(f.read_text())["rows"]:
                if q["target_lsb"] in (0.2, 0.3) and q["area_ratio"] is not None:
                    bx.plot(margin(22.5 - 20.0 / 15.0), q["area_ratio"], "*", ms=8 if vr == "linear" else 6,
                            mfc=col if vr == "linear" else "none", mec=col, mew=0.8)
    bx.plot([], [], "*", ms=7, color="k", mfc="none", label="level 15 not programmed (0.2, 0.3 LSB)")
    for s, lab in ((0.0, "2.5"), (1.0, "1.5"), (2.0, "0.5")):
        bx.annotate(f"$g_{{\\mathrm{{lo}}}}$ {lab}", (margin(22.5 - s), 0.865), ha="center", fontsize=5.8, color=MUTED)
    bx.axhline(0.80, color=RED, lw=0.7, ls="--")
    bx.set_xlim(0.095, 0.21)
    bx.set_ylim(0.3, 0.9)
    bx.set_xlabel(r"top-level margin $\ln(G_{\max}/G_{\mathrm{top}})$")
    bx.set_ylabel("area ratio M/U, 25 points")
    bx.legend(frameon=False, loc="lower center", ncol=2, fontsize=5.6)
    label(bx, "(b)", "real remedies raise the top-level margin")
    clean(bx)
    fig.tight_layout(w_pad=2.0)
    save(fig, "fig7_programmability")


# ------------------------------------------------------------------------------------------------ Fig. 8
def fig8():
    k16 = rows(RUN["s4k"] / "k16a_maxlevel_safety.csv")
    k17 = rows(RUN["s4k"] / "k17_heldout.csv")
    tt = json.loads((RUN["s1"] / "tt_selection.json").read_text())["rows"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(W2, 2.4), gridspec_kw={"width_ratios": [1, 1.1]})
    rng = np.random.default_rng(1)
    for xi, (src, name, col) in enumerate(((k16, "workload-agnostic\n(largest level)", BLUE), (k17, "held-out\nforest", ORANGE))):
        for ti, r_ in enumerate((0.05, 0.1, 0.2, 0.3)):
            v = np.array([float(q["over_target"]) for q in src if abs(float(q["target_lsb"]) - r_) < 1e-9])
            if v.size == 0:
                continue
            pos = xi * 5 + ti
            ax.plot(pos + rng.uniform(-0.18, 0.18, v.size), v, "o", ms=2.2, mfc=col, mec="none", alpha=0.8)
            ax.text(pos, 1.17, f"{r_:g}", ha="center", fontsize=6.0, color=MUTED)
        ax.annotate(name, (xi * 5 + 1.5, -0.12), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=6.6)
    ax.axhline(1.10, color=RED, lw=0.7, ls="--")
    ax.axhline(1.0, color=MUTED, lw=0.5, ls=":")
    ax.set_xticks([])
    ax.set_ylim(0.3, 1.22)
    ax.set_ylabel("system error / target (per dataset and split)")
    label(ax, "(a)", "sign-off rules in the forest system (target in LSB above)")
    clean(ax)

    ref = [x for x in tt if x["setting"] == "reference"]
    labs, parts = [], []
    for x in ref:
        for fam in ("U", "M"):
            d = x[fam]
            labs.append(f"{fam}*\n{x['target_lsb']:g}")
            parts.append([d["e_cell"], d["e_rep"], d["e_dl"], d["e_sl"]])
    parts = np.asarray(parts)
    xp = np.arange(len(labs))
    w = 0.2
    for i, (nm, col) in enumerate((("transistors (law)", "#555555"), ("replica estimate, N = 1024", BLUE),
                                   ("data-line DAC, 8 b over the span", ORANGE), ("supply DAC, 10 b", GREEN))):
        bx.bar(xp + (i - 1.5) * w, parts[:, i], w * 0.92, color=col, label=nm)
    bx.plot(xp, np.sqrt((parts ** 2).sum(1)), "_", ms=11, mew=1.3, color=RED, label="total (quadrature)")
    bx.set_xticks(xp)
    bx.set_xticklabels(labs, fontsize=6.4)
    bx.set_ylabel("rms bound error, 1 y (LSB)")
    bx.legend(frameon=False, loc="upper left", fontsize=5.9)
    label(bx, "(b)", "complete error budget of the tt cells")
    clean(bx)
    fig.tight_layout(w_pad=2.0)
    save(fig, "fig8_signoff_budget")


if __name__ == "__main__":
    import sys

    figs = {1: fig1, 2: fig2, 3: fig3, 4: fig4, 5: fig5, 6: fig6, 7: fig7, 8: fig8}
    for n in ([int(a) for a in sys.argv[1:]] or sorted(figs)):
        figs[n]()
