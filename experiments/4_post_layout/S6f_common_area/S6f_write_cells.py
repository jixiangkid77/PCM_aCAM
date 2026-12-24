"""Placement area of a cell with the transistors of its write path (S6f).

The two write transistors (drains X and Y, common ground, one gate line of their own) are a fourth block in the nMOS band
of the cell generator of S4s. Blocks and pMOS are placed with the rules of that generator, and the smallest cell box over
all orders and folds is returned; the routing is not repeated. In the generator every nMOS block stands on the ground rail.
With `above` the write transistors may also stand above other blocks, which a routed cell may not reach: the two
placements bound the area of a drawn cell.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path
from typing import Dict, Optional, Tuple

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.sky130_layout import cell as C  # noqa: E402
from pcm_acam.sky130_layout.geom import (DIFF_SP, NDIFF_LAYERS, NDIFF_NWELL, NWELL_PDIFF, PDIFF_LAYERS, bbox, d_block,  # noqa: E402
                                         fold, n_block, p_block, pmos_block)
from pcm_acam.sky130_layout.search import D_VARIANTS, N_FOLDS, P_FOLDS, PM_FLIP, PM_FOLDS, PM_POS  # noqa: E402

WRITE_KINDS = ("stack", "line1", "line2")


def _diffusion(block) -> Tuple[int, int]:
    """Width and height of the n+ diffusion of a block."""
    b = bbox([s for s in block.shapes if s.layer in NDIFF_LAYERS])
    return b[2] - b[0], b[3] - b[1]


def _pmos_boxes(sizes, band, nd_top):
    """Cell boxes (width, height) of a band with every fold and position of the pMOS."""
    well, bb = nd_top + NDIFF_NWELL + NWELL_PDIFF, bbox(band)
    for pmf, flip, pos in itertools.product(PM_FOLDS, PM_FLIP, PM_POS):
        base = pmos_block(pmf, sizes["wpp"], sizes["lpp"])
        if base is None:
            continue
        pb = bbox((base.mirrored() if flip else base).shapes)
        px = {"left": bb[0] - pb[0], "right": bb[2] - pb[2]}.get(pos)
        if px is None:
            px = (bb[0] + bb[2]) // 2 - (pb[0] + pb[2]) // 2
            px -= px % 5
        options = [base]
        if pmf == 1:                                   # the gate contact sits on a tab where the pMOS comes lowest
            gate = next(s for s in base.shapes if s.layer == "pfet")
            lo, hi, options = gate.x0 + 165, gate.x1 - 165, []
            for k in range(11):
                tx = lo + (hi - lo) * k // 10
                options.append(pmos_block(1, sizes["wpp"], sizes["lpp"], tab_x=tx - tx % 5))
        low = None
        for k, o in enumerate(options):
            o = (o.mirrored() if flip else o).placed(px, 0)
            dy = max(C.min_shift(band, o.shapes, 1), well)
            if low is None or (dy, abs(k - 5)) < low[0]:
                low = ((dy, abs(k - 5)), o)
        pm = low[1].placed(0, low[0][0])
        shapes = band + pm.shapes
        x0 = min(s.x0 - C.MARGIN.get(s.layer, 0) for s in shapes)
        x1 = max(s.x1 + C.MARGIN.get(s.layer, 0) for s in shapes)
        h = max(max(s.y1 + C.MARGIN.get(s.layer, 0) for s in shapes), max(s.y1 for s in pm.shapes if s.layer in PDIFF_LAYERS))
        x0, x1, h = x0 - x0 % 10, x1 + (-x1) % 10, h + (-h) % 20
        yield x1 - x0, h, f"PM={pmf} {pos}{'/flip' if flip else ''}"


def _bands(blocks: dict, above: bool):
    """Shapes of the nMOS band for every order of the blocks; with `above` the block W also on top of the others, at every
    x where it meets an edge or a neighbour of one of them."""
    for order in itertools.permutations([n for n in blocks if not (above and n == "W")]):
        band, placed = [], []
        for n in order:
            b = C.normalise(blocks[n])
            if band:
                b = b.placed(C.min_shift(band, b.shapes, 0), 0)
            band = band + b.shapes
            placed.append(b)
        if not above:
            yield "".join(order), band
            continue
        w = C.normalise(blocks["W"])
        x0, _, x1, _ = bbox(w.shapes)
        xs = set()
        for b in placed + [None]:
            e = bbox(b.shapes if b else band)
            xs |= {e[0] - x0, e[2] - x1}
            if b:
                xs |= {C.min_shift(b.shapes, w.shapes, 0), -C.min_shift(w.shapes, b.shapes, 0)}
        for x in sorted(xs):
            x -= x % 5
            o = w.placed(x, 0)
            up = max(0, C.min_shift(band, o.shapes, 1))
            yield f"{''.join(order)}+W({x},{up})", band + o.placed(0, up + (-up) % 5).shapes


def placed_area(sizes: Dict[str, int], w_write: Optional[int] = None, l_write: int = 150, above: bool = False) -> dict:
    """Smallest cell box with write transistors of width w_write (nm), or without them (None)."""
    pm_low = min(f for f in (fold(sizes["wpp"], k) for k in PM_FOLDS) if f is not None)
    todo = []
    for d, nf, pf, wk in itertools.product(D_VARIANTS, N_FOLDS, P_FOLDS, WRITE_KINDS if w_write else (None,)):
        blocks = {"D": d_block(d, sizes["wd"], sizes["ld"]), "N": n_block(nf, sizes["wn"], sizes["ln"]),
                  "P": p_block(pf, sizes["wp"], sizes["lp"])}
        if wk:
            blocks["W"] = d_block(wk, w_write, l_write)
        if None in blocks.values():
            continue
        dim = [_diffusion(b) for n, b in blocks.items() if not (above and n == "W")]
        low = (sum(w for w, _ in dim) + len(dim) * DIFF_SP) * (C.Y_B + max(h for _, h in dim) + NDIFF_NWELL + NWELL_PDIFF + pm_low)
        todo.append((low, f"D={d} N={nf} P={pf} W={wk}", blocks))
    best = None
    for low, name, blocks in sorted(todo, key=lambda t: t[:2]):
        if best is not None and low >= best["area_nm2"]:      # the diffusions alone fill a larger box
            break
        for order, band in _bands(blocks, above):
            nd_top = max(s.y1 for s in band if s.layer in NDIFF_LAYERS)
            wide = max(s.x1 + C.MARGIN.get(s.layer, 0) for s in band) - min(s.x0 - C.MARGIN.get(s.layer, 0) for s in band)
            if best is not None and wide * (nd_top + NDIFF_NWELL + NWELL_PDIFF + pm_low) >= best["area_nm2"]:
                continue
            for w, h, key in _pmos_boxes(sizes, band, nd_top):
                if best is None or w * h < best["area_nm2"]:
                    best = {"area_nm2": w * h, "w_nm": w, "h_nm": h, "variant": f"{name} order={order} {key}"}
    best["area_um2"] = best["area_nm2"] / 1e6
    return best
