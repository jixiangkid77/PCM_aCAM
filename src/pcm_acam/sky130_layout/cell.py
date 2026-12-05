"""Place, route and write one 6T2M cell.

Floorplan (array rows are mirrored about their ground and supply rails; cells abut along a row):
  - met1 ground rail centred on the bottom edge, met1 supply rail centred on the top edge;
  - the five nMOS in one band above the ground rail, as three blocks (dividers D, inverter nMOS N, pull-downs P),
    bottom-aligned, each with its source regions strapped down to the ground rail;
  - the pMOS in an n-well that runs along the top edge (shared with the mirrored row above);
  - the match line ML as a met1 rail across the cell over the pull-downs, the data line DL as a met2 rail down the
    cell over the divider gate contact, the two PCM search lines SL_lo and SL_hi as met3 lines across the cell over
    met2 landing pads of the PCM bottom electrodes at X and Y (sky130 has no PCM layer: the PCM devices are not
    drawn and do not set the cell size);
  - no taps in the cell (tap columns at the array level, checked in the DRC array).
"""
import functools

import numpy as np

from .geom import (BAR_H, DIFF_LAYERS, DIFF_SP, FET_LVTN, LI_SP, M3_W, NDIFF_LAYERS, NDIFF_NWELL, NWELL_PDIFF,
                  PC_DIFF, PC_PDIFF, PDIFF_LAYERS, PLANE, POLY_DIFF, POLY_LAYERS, POLY_SP, RAIL_HALF, Block, Rect,
                  bbox, d_block, n_block, p_block, pmos_block, shift)
from .router import Router, RouteError, fill_notches

Y_B = 235                      # diffusion bottom of the nMOS band (poly end caps keep half the poly spacing)
PCM_PAD = 400                  # met2 landing pad of a PCM bottom electrode under its search line
MARGIN = {}                    # half spacing to the cell edge per magic layer
for l in DIFF_LAYERS:
    MARGIN[l] = DIFF_SP // 2
for l in POLY_LAYERS:
    MARGIN[l] = max(MARGIN.get(l, 0), POLY_SP // 2)
for l in PLANE["li"]:
    MARGIN[l] = max(MARGIN.get(l, 0), LI_SP // 2)

PAIR_RULES = [
    (DIFF_LAYERS, DIFF_LAYERS, DIFF_SP),
    (POLY_LAYERS, POLY_LAYERS, POLY_SP),
    ({"poly"}, DIFF_LAYERS, POLY_DIFF), (DIFF_LAYERS, {"poly"}, POLY_DIFF),
    ({"pc"}, DIFF_LAYERS, PC_DIFF), (DIFF_LAYERS, {"pc"}, PC_DIFF),
    ({"pc"}, PDIFF_LAYERS, PC_PDIFF), (PDIFF_LAYERS, {"pc"}, PC_PDIFF),
    (PLANE["li"], PLANE["li"], LI_SP),
    ({"nfetlvt"}, {"nfet", "pfet"}, FET_LVTN), ({"nfet", "pfet"}, {"nfetlvt"}, FET_LVTN),
]


def min_shift(a_shapes, b_shapes, axis):
    """Smallest shift of b along x (axis 0) or y (axis 1) that keeps every pairwise rule with a."""
    need = -10 ** 9
    for la, lb, d in PAIR_RULES:
        A = [s for s in a_shapes if s.layer in la]
        B = [s for s in b_shapes if s.layer in lb]
        for a in A:
            for b in B:
                if axis == 0:
                    if a.y0 - d < b.y1 and b.y0 < a.y1 + d:
                        need = max(need, a.x1 + d - b.x0)
                else:
                    if a.x0 - d < b.x1 and b.x0 < a.x1 + d:
                        need = max(need, a.y1 + d - b.y0)
    return need


def normalise(block):
    b = bbox(block.shapes)
    return block.placed(-b[0], Y_B)


class Variant:
    def __init__(self, d, nf, pf, pmf, order, pm_pos, pm_flip, gap_extra=0, width_extra=0):
        self.d, self.nf, self.pf, self.pmf = d, nf, pf, pmf
        self.order, self.pm_pos, self.pm_flip = order, pm_pos, pm_flip
        self.gap_extra, self.width_extra = gap_extra, width_extra

    def key(self):
        return (f"D={self.d} N={self.nf} P={self.pf} PM={self.pmf} order={''.join(self.order)} "
                f"pm={self.pm_pos}{'/flip' if self.pm_flip else ''} gap+{self.gap_extra} w+{self.width_extra}")

    def as_dict(self):
        return {"d": self.d, "nf": self.nf, "pf": self.pf, "pmf": self.pmf, "order": list(self.order),
                "pm_pos": self.pm_pos, "pm_flip": self.pm_flip, "gap_extra": self.gap_extra,
                "width_extra": self.width_extra}


def floorplan(sizes, v):
    """Device placement without routing: placed blocks, the cell box and the n-well edge."""
    st = tuple(sorted(sizes.items()))
    band = _band(st, v.d, v.nf, v.pf, tuple(v.order))
    if band is None:
        return None
    pmp = _pmos(st, v.d, v.nf, v.pf, tuple(v.order), v.pmf, v.pm_pos, v.pm_flip)
    if pmp is None:
        return None
    placed, band_shapes, nd_top = band
    pm, dy = pmp
    dy += v.gap_extra
    pm = pm.placed(0, dy)
    shapes = list(band_shapes) + pm.shapes
    x_lo = min(s.x0 - MARGIN.get(s.layer, 0) for s in shapes)
    x_hi = max(s.x1 + MARGIN.get(s.layer, 0) for s in shapes) + v.width_extra
    x_lo -= x_lo % 10
    x_hi += (-x_hi) % 10
    pdiff_top = max(s.y1 for s in pm.shapes if s.layer in PDIFF_LAYERS)
    h = max(max(s.y1 + MARGIN.get(s.layer, 0) for s in shapes), pdiff_top)
    h += (-h) % 20
    blocks = [p.placed(-x_lo, 0) for p in placed] + [pm.placed(-x_lo, 0)]
    w = x_hi - x_lo
    pdiff_bot = min(s.y0 for s in blocks[-1].shapes if s.layer in PDIFF_LAYERS)
    return {"blocks": blocks, "w": w, "h": h, "nwell_y0": pdiff_bot - NWELL_PDIFF}


@functools.lru_cache(maxsize=4096)
def _band(st, d, nf, pf, order):
    sizes = dict(st)
    blocks = {"D": d_block(d, sizes["wd"], sizes["ld"]), "N": n_block(nf, sizes["wn"], sizes["ln"]),
              "P": p_block(pf, sizes["wp"], sizes["lp"])}
    if None in blocks.values():
        return None
    placed = []
    for name in order:
        b = normalise(blocks[name])
        if placed:
            dx = min_shift([s for p in placed for s in p.shapes], b.shapes, 0)
            b = b.placed(dx, 0)
        placed.append(b)
    band = [s for p in placed for s in p.shapes]
    nd_top = max(s.y1 for s in band if s.layer in NDIFF_LAYERS)
    return tuple(placed), tuple(band), nd_top


@functools.lru_cache(maxsize=16384)
def _pmos(st, d, nf, pf, order, pmf, pm_pos, pm_flip):
    sizes = dict(st)
    placed, band, nd_top = _band(st, d, nf, pf, order)
    band = list(band)
    pm = pmos_block(pmf, sizes["wpp"], sizes["lpp"])
    if pm is None:
        return None
    if pm_flip:
        pm = pm.mirrored()
    pb = bbox(pm.shapes)
    bb = bbox(band)
    if pm_pos == "left":
        px = bb[0] - pb[0]
    elif pm_pos == "right":
        px = bb[2] - pb[2]
    else:
        px = (bb[0] + bb[2]) // 2 - (pb[0] + pb[2]) // 2
        px -= px % 5
    well = nd_top + NDIFF_NWELL + NWELL_PDIFF                 # n-well keeps 0.34 um from n+ diffusion
    if pmf == 1:
        # single finger: put the gate contact on a narrow tab where it lets the pMOS sit lowest
        gate = next(s for s in pm.shapes if s.layer == "pfet")
        lo, hi = gate.x0 + 165, gate.x1 - 165
        best = None
        for k in range(0, 11):
            tx = lo + (hi - lo) * k // 10
            tx -= tx % 5
            cand = pmos_block(1, sizes["wpp"], sizes["lpp"], tab_x=tx)
            if pm_flip:
                cand = cand.mirrored()
            cand = cand.placed(px, 0)
            dy = max(min_shift(band, cand.shapes, 1), well)
            centre = abs(k - 5)
            if best is None or (dy, centre) < best[0]:
                best = ((dy, centre), cand, dy)
        return best[1], best[2]
    pm = pm.placed(px, 0)
    return pm, max(min_shift(band, pm.shapes, 1), well)


def assemble(sizes, v, g=20, net_orders=None):
    """Place and route a cell. Returns a dict with shapes, labels, box and device list, or raises RouteError."""
    fp = floorplan(sizes, v)
    if fp is None:
        raise RouteError("variant not drawable")
    blocks, w, h = fp["blocks"], fp["w"], fp["h"]
    shapes = [s for b in blocks for s in b.shapes]
    pins = {}
    for b in blocks:
        for p in b.pins:
            pins.setdefault(p.net, []).append(p.targets)
    pblock = next(b for b in blocks if b.name == "P")
    pb_diff = [s for s in pblock.shapes if s.layer in NDIFF_LAYERS]
    p_y0, p_y1 = min(s.y0 for s in pb_diff), max(s.y1 for s in pb_diff)
    y_ml = (p_y0 + p_y1) // 2
    y_ml -= y_ml % g
    dl_pin = next(t for b in blocks for p in b.pins if p.net == "DL" for t in p.targets)
    x_dl = (dl_pin[1][0] + dl_pin[1][2]) // 2
    x_dl -= x_dl % g
    rails = [Rect("metal1", 0, -RAIL_HALF, w, RAIL_HALF, "VGND"),
             Rect("metal1", 0, h - RAIL_HALF, w, h + RAIL_HALF, "VPWR"),
             Rect("metal1", 0, y_ml - 70, w, y_ml + 70, "ML"),
             Rect("metal2", x_dl - 70, 0, x_dl + 70, h, "DL")]
    shapes += rails
    rail_pin = {r.net: [({"metal1": "m1", "metal2": "m2"}[r.layer], (r.x0, r.y0, r.x1, r.y1))] for r in rails}
    shapes += straps(blocks, h)
    cx = [(r[0] + r[2]) // 10 * 5 for ts in pins.values() for t in ts for _, r in t]
    cy = [(r[1] + r[3]) // 10 * 5 for ts in pins.values() for t in ts for _, r in t]
    router = Router(shapes, (0, 0, w, h), g=g, shared={}, extra_x=cx, extra_y=cy)
    routed = []
    for net in ("ML", "DL"):
        routed += router.route_net(net, [rail_pin[net]] + pins.get(net, []))
    orders = net_orders or [("X", "Y", "Z"), ("Y", "Z", "X"), ("Z", "X", "Y"), ("X", "Z", "Y"), ("Y", "X", "Z"),
                            ("Z", "Y", "X")]
    base_shapes = list(router.shapes)
    last = None
    for order in orders:
        router.shapes = list(base_shapes)
        try:
            sig = []
            for net in order:
                sig += router.route_net(net, pins[net])
            pads, sls = pcm_pads(router, w, h, g)
            break
        except RouteError as e:
            last = e
            continue
    else:
        raise RouteError(f"signal nets: {last}")
    allr = router.shapes
    fills = fill_notches(allr)
    out = allr + fills + sls
    out.append(Rect("nwell", 0, fp["nwell_y0"], w, h, "VPB"))
    out.append(Rect("pwell", 0, 0, w, fp["nwell_y0"], "VNB"))
    devices = [d for b in blocks for d in b.devices]
    return {"shapes": out, "w": w, "h": h, "devices": devices, "rails": rails, "y_ml": y_ml, "x_dl": x_dl,
            "pads": pads, "variant": v.as_dict(), "nwell_y0": fp["nwell_y0"]}


def straps(blocks, h):
    """Source straps: every ground region's li runs straight down to an mcon on the centre line of the ground rail,
    every supply region's li straight up to the supply rail, so that the mirrored rows put the same strap on the same
    place. A ground region above another ground region (the stacked dividers) joins it on the way."""
    out = []
    for b in blocks:
        for p in b.pins:
            for plane, (x0, y0, x1, y1) in p.targets:
                if p.net == "VGND" and plane == "li" and p.name.startswith(("sd", "VGND")):
                    out.append(Rect("locali", x0, -85, x1, y1, "VGND"))
                    cx = (x0 + x1) // 2
                    out.append(Rect("mcon", x0, -85, x1, 85, "VGND"))
                    out.append(Rect("metal1", cx - 145, -145, cx + 145, 145, "VGND"))
                elif p.net == "VPWR" and plane == "li":
                    out.append(Rect("locali", x0, y0, x1, h + 85, "VPWR"))
                    cx = (x0 + x1) // 2
                    out.append(Rect("mcon", x0, h - 85, x1, h + 85, "VPWR"))
                    out.append(Rect("metal1", cx - 145, h - 145, cx + 145, h + 145, "VPWR"))
    return out


def pcm_pads(router, w, h, g):
    """Connect X and Y to met2 landing pads under two met3 search lines at least 0.6 um apart."""
    half = PCM_PAD // 2
    lo = M3_W // 2 + M3_W // 2                  # line centre >= 0.3 um from the edges (mirrored neighbour)
    rows = [y for y in router.yl if lo <= y <= h - lo]
    chosen = {}
    pads = []
    sls = []
    for net, sl in (("X", "SLLO"), ("Y", "SLHI")):
        avoid = [chosen[k] for k in chosen]

        def target(rt, legal, avoid=avoid):
            # m2 nodes where the whole pad is legal: the pad must keep met2 spacing from other nets and edges
            m = np.zeros((rt.nx, rt.ny), bool)
            for s in rt._plane_shapes("m2"):
                if s.net != net:
                    d = 140 + half
                    rt._mark(m, s.x0, s.y0, s.x1, s.y1, d, d)
            em = rt._edge_mask(net, "m2", half)
            ok = ~(m | em)
            nodes, ys = [], []
            for y in rows:
                if any(abs(y - a) < 2 * lo for a in avoid):
                    continue
                j = rt.yl.index(y)
                for i in range(rt.nx):
                    if ok[i, j]:
                        nodes.append(2 * rt.n + i * rt.ny + j)
            if not nodes:
                raise RouteError(f"no PCM pad site for {net}")
            return nodes, (0, rows[0], w, rows[-1]), finish

        def finish(rt, idx, net_, sl=sl, net=net):
            r = idx % rt.n
            x = rt.xl[r // rt.ny]
            y = rt.yl[r % rt.ny]
            chosen[net] = y
            pad = Rect("metal2", x - half, y - half, x + half, y + half, net)
            pads.append(pad)
            sls.append(Rect("metal3", 0, y - M3_W // 2, w, y + M3_W // 2, sl))
            return [pad]

        legal, vias = router.masks(net)
        tree = []
        for s in router.shapes:
            if s.net == net and s.layer in ("locali", "metal1", "metal2", "ndc", "pc", "mcon", "via1"):
                plane = {"locali": "li", "ndc": "li", "pc": "li", "mcon": "li", "metal1": "m1",
                         "via1": "m1", "metal2": "m2"}[s.layer]
                tree += router.nodes_in(plane, (s.x0, s.y0, s.x1, s.y1), legal, inside=True)
        nodes, bb, fin = target(router, legal)
        path = router.search(tree, nodes, legal, vias, bb)
        shp = router.path_shapes(path, net) + fin(router, path[-1], net)
        router.shapes += shp
    return pads, sls
