"""Draw a cell's shapes with matplotlib (for inspection and the report)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

STYLE = {  # layer: (facecolor, alpha, zorder, hatch)
    "nwell": ("#d9c27a", 0.25, 0, None), "pwell": ("#ffffff", 0.0, 0, None),
    "ndiff": ("#3aa655", 0.55, 1, None), "pdiff": ("#b5832a", 0.55, 1, None),
    "nfet": ("#3aa655", 0.55, 1, None), "nfetlvt": ("#2f7d8c", 0.65, 1, None), "pfet": ("#b5832a", 0.55, 1, None),
    "poly": ("#d33b3b", 0.55, 2, None), "pc": ("#222222", 0.9, 5, None), "ndc": ("#222222", 0.9, 5, None),
    "pdc": ("#222222", 0.9, 5, None), "psd": ("#8fd18f", 0.6, 1, None), "nsd": ("#e0b860", 0.6, 1, None),
    "psc": ("#222222", 0.9, 5, None), "nsc": ("#222222", 0.9, 5, None),
    "locali": ("#7a4bc2", 0.40, 3, None), "mcon": ("#000000", 0.6, 6, None),
    "metal1": ("#2b6fd6", 0.30, 4, None), "via1": ("#000000", 0.4, 7, None),
    "metal2": ("#e08a1e", 0.30, 5, None), "metal3": ("#19a3a3", 0.18, 6, None),
}


def draw(shapes, w, h, path, title="", dpi=200):
    fig_w = 8.0
    fig_h = max(3.0, fig_w * (h + 600) / (w + 600))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    for s in shapes:
        if s.layer not in STYLE:
            continue
        fc, a, z, hatch = STYLE[s.layer]
        if a == 0:
            continue
        ax.add_patch(Rectangle((s.x0 / 1000, s.y0 / 1000), (s.x1 - s.x0) / 1000, (s.y1 - s.y0) / 1000,
                               facecolor=fc, alpha=a, edgecolor="none", zorder=z))
    ax.add_patch(Rectangle((0, 0), w / 1000, h / 1000, fill=False, edgecolor="black", lw=0.8, ls="--", zorder=10))
    ax.set_xlim(-0.3, w / 1000 + 0.3)
    ax.set_ylim(-0.3, h / 1000 + 0.3)
    ax.set_aspect("equal")
    ax.set_xlabel("x (um)")
    ax.set_ylabel("y (um)")
    if title:
        ax.set_title(title, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
