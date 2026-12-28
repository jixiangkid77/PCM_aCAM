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

import numpy as np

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


def _needs(a_shapes, b_shapes, axis: int):
    """What the spacing rules ask when b moves along the axis: (lo, hi, need), the shift along the axis that is needed
    while the offset of b across it lies in the open interval (lo, hi). An interval inside another one with at least the
    same need is left out."""
    out = set()
    for la, lb, d in C.PAIR_RULES:
        for a in (s for s in a_shapes if s.layer in la):
            for b in (s for s in b_shapes if s.layer in lb):
                out.add((a.x0 - d - b.x1, a.x1 + d - b.x0, a.y1 + d - b.y0) if axis == 1 else (a.y0 - d - b.y1, a.y1 + d - b.y0, a.x1 + d - b.x0))
    keep = []
    for lo, hi, need in sorted(out, key=lambda t: (-t[2], t[0], -t[1])):
        if not any(l <= lo and h >= hi for l, h, _ in keep):
            keep.append((lo, hi, need))
    return keep


def _lift(pairs, dx: np.ndarray, base: np.ndarray, up=0) -> np.ndarray:
    """Largest of `base` and the shifts along y that the pairs need when b stands at the x offsets dx."""
    for lo, hi, need in pairs:
        base = np.where((dx > lo) & (dx < hi), np.maximum(base, need + up), base)
    return base


def _box_above(sizes, blocks: dict, best: Optional[int]) -> Optional[dict]:
    """Smallest cell box with the write transistors at any x of the 5 nm grid, on the rail or above the other blocks."""
    ext = lambda sh: (min(s.x0 - C.MARGIN.get(s.layer, 0) for s in sh), max(s.x1 + C.MARGIN.get(s.layer, 0) for s in sh),
                      max(s.y1 + C.MARGIN.get(s.layer, 0) for s in sh))
    pdiff = lambda sh: max(s.y1 for s in sh if s.layer in PDIFF_LAYERS)
    ndiff = lambda sh: max(s.y1 for s in sh if s.layer in NDIFF_LAYERS)
    wr, found = C.normalise(blocks["W"]), None
    we, wb = ext(wr.shapes), bbox(wr.shapes)
    pmos = []
    for pmf, flip in itertools.product(PM_FOLDS, PM_FLIP):
        o = pmos_block(pmf, sizes["wpp"], sizes["lpp"])
        if o is None:
            continue
        options = [o]
        if pmf == 1:
            gate = next(s for s in o.shapes if s.layer == "pfet")
            lo, hi = gate.x0 + 165, gate.x1 - 165
            tabs = sorted({lo + (hi - lo) * k // 10 - (lo + (hi - lo) * k // 10) % 5 for k in range(11)})
            options = [pmos_block(1, sizes["wpp"], sizes["lpp"], tab_x=x) for x in tabs]
        pmos += [(f"PM={pmf}{'/flip' if flip else ''}", (v.mirrored() if flip else v).shapes) for v in options]
    for order in itertools.permutations([n for n in blocks if n != "W"]):
        band = []
        for n in order:
            b = C.normalise(blocks[n])
            if band:
                b = b.placed(C.min_shift(band, b.shapes, 0), 0)
            band = band + b.shapes
        be, bb = ext(band), bbox(band)
        dx = np.arange(bb[0] - wb[2] - 1000, bb[2] - wb[0] + 1001, 5)      # with room beside the band
        up = _lift(_needs(band, wr.shapes, 1), dx, np.zeros(dx.size, int))
        up = up + (-up) % 5
        well = np.maximum(ndiff(band), ndiff(wr.shapes) + up) + NDIFF_NWELL + NWELL_PDIFF
        # the pMOS is aligned to the three other blocks or to all four
        aligned = [(np.full(dx.size, bb[0]), np.full(dx.size, bb[2])), (np.minimum(bb[0], wb[0] + dx), np.maximum(bb[2], wb[2] + dx))]
        w0, w1 = np.minimum(be[0], we[0] + dx), np.maximum(be[1], we[1] + dx)
        limit = found["area_nm2"] if found else best
        for name, pm in pmos:
            pb, pe, pd = bbox(pm), ext(pm), pdiff(pm)
            low = (w1 - w0) * (well + pd)                # the pMOS diffusion on the well rule, in the width of the band
            if limit is not None and low.min() >= limit:
                continue
            k = np.nonzero(low < limit)[0] if limit is not None else np.arange(dx.size)
            on_band, on_write = _needs(band, pm, 1), _needs(wr.shapes, pm, 1)
            for pos, (x0, x1) in itertools.product(PM_POS, aligned):
                px = {"left": x0 - pb[0], "right": x1 - pb[2]}.get(pos)
                if px is None:
                    px = (x0 + x1) // 2 - (pb[0] + pb[2]) // 2
                    px = px - px % 5
                px = px[k]
                dy = _lift(on_write, px - dx[k], _lift(on_band, px, well[k]), up[k])
                a0, a1 = np.minimum(w0[k], pe[0] + px), np.maximum(w1[k], pe[1] + px)
                h = np.maximum(np.maximum(np.maximum(be[2], we[2] + up[k]), pe[2] + dy), pd + dy)
                a0, a1, h = a0 - a0 % 10, a1 + (-a1) % 10, h + (-h) % 20
                area = (a1 - a0) * h
                j = int(np.argmin(area))
                if limit is None or area[j] < limit:
                    limit = int(area[j])
                    found = {"area_nm2": limit, "w_nm": int(a1[j] - a0[j]), "h_nm": int(h[j]),
                             "variant": f"order={''.join(order)}+W({int(dx[k][j])},{int(up[k][j])}) {name.split('/')[0]} {pos}{'/flip' if '/' in name else ''}"}
    return found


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
        if above:
            r = _box_above(sizes, blocks, best["area_nm2"] if best else None)
            best = dict(r, variant=f"{name} {r['variant']}") if r else best
            continue
        for order in itertools.permutations(blocks):
            band = []
            for n in order:
                b = C.normalise(blocks[n])
                if band:
                    b = b.placed(C.min_shift(band, b.shapes, 0), 0)
                band = band + b.shapes
            nd_top = max(s.y1 for s in band if s.layer in NDIFF_LAYERS)
            wide = max(s.x1 + C.MARGIN.get(s.layer, 0) for s in band) - min(s.x0 - C.MARGIN.get(s.layer, 0) for s in band)
            if best is not None and wide * (nd_top + NDIFF_NWELL + NWELL_PDIFF + pm_low) >= best["area_nm2"]:
                continue
            for w, h, key in _pmos_boxes(sizes, band, nd_top):
                if best is None or w * h < best["area_nm2"]:
                    best = {"area_nm2": w * h, "w_nm": w, "h_nm": h, "variant": f"{name} order={''.join(order)} {key}"}
    best["area_um2"] = best["area_nm2"] / 1e6
    return best
