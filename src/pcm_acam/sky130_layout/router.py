"""A gridded maze router on li, met1 and met2 for one cell.

Wire centres lie on a square grid. A node of layer L is legal for net n when a square wire of the layer's minimum
width centred on it keeps the layer's minimum spacing from every shape of another net on that layer (Chebyshev
distance, which is at least as strict as the DRC check) and keeps half the spacing from the cell edges, except where
the net is shared with the neighbouring cell. A via is legal when its pads on both layers are legal and its cut keeps
the cut spacing from every other cut. Paths are found by A* with a cost per nm that prefers met1 for horizontal and
met2 for vertical runs, and a cost per via.
"""
import heapq

import numpy as np

from .geom import (GRID, LI_SP, M1_SP, M2_SP, MCON_PAD, MCON_SP, PLANE, V1, V1_PAD, V1_SP, Rect)

LAYERS = ("li", "m1", "m2")
HALF = {"li": 85, "m1": 70, "m2": 70}
SP = {"li": LI_SP, "m1": M1_SP, "m2": M2_SP}
STEP_COST = {"li": (2.0, 2.0), "m1": (1.0, 2.5), "m2": (2.5, 1.0)}   # (horizontal, vertical) per nm
VIA_COST = {0: 300.0, 1: 400.0}                                      # li-m1 (mcon), m1-m2 (via1)
BEND_COST = 300.0                                                    # per change of direction within a layer
NEAR = 50                                                            # uniform grid lines this close to a pin line go
MAGIC_WIRE = {"li": "locali", "m1": "metal1", "m2": "metal2"}


class RouteError(Exception):
    pass


class Router:
    def __init__(self, shapes, box, g=20, shared=None, extra_x=(), extra_y=()):
        """shapes: all shapes of the cell so far; box: (0, 0, W, H) cell boundary; shared: {net: set of edges
        ('bottom', 'top', 'left', 'right')} that the net may approach because it continues into the neighbour;
        extra_x, extra_y: grid lines added to the uniform grid of pitch g (pin centre lines), so that wires can
        leave a pin on its centre line."""
        self.box = box
        self.g = g
        ex = sorted({int(v) for v in extra_x})
        ey = sorted({int(v) for v in extra_y})
        xs = {v for v in range(box[0] - 200, box[2] + 201, g) if not _near(v, ex)} | set(ex)
        ys = {v for v in range(box[1] - 200, box[3] + 201, g) if not _near(v, ey)} | set(ey)
        self.xs = np.array(sorted(v for v in xs if box[0] - 200 <= v <= box[2] + 200))
        self.ys = np.array(sorted(v for v in ys if box[1] - 200 <= v <= box[3] + 200))
        self.nx, self.ny = len(self.xs), len(self.ys)
        self.shapes = list(shapes)
        self.shared = shared or {}
        self.n = self.nx * self.ny
        self.xl = [int(v) for v in self.xs]
        self.yl = [int(v) for v in self.ys]

    # -- masks ---------------------------------------------------------------------------------------------------
    def _mark(self, mask, x0, y0, x1, y1, infl_x, infl_y):
        """Block nodes whose centre lies strictly inside the rect grown by infl."""
        i0 = int(np.searchsorted(self.xs, x0 - infl_x, side="right"))
        i1 = int(np.searchsorted(self.xs, x1 + infl_x, side="left")) - 1
        j0 = int(np.searchsorted(self.ys, y0 - infl_y, side="right"))
        j1 = int(np.searchsorted(self.ys, y1 + infl_y, side="left")) - 1
        if i0 <= i1 and j0 <= j1:
            mask[i0:i1 + 1, j0:j1 + 1] = True

    def _plane_shapes(self, plane):
        return [s for s in self.shapes if s.layer in PLANE[plane]]

    def _edge_mask(self, net, plane, half):
        """Nodes too close to an edge the net does not share."""
        m = np.zeros((self.nx, self.ny), bool)
        lim = SP[plane] // 2 + half
        sh = self.shared.get(net, set())
        X, Y = np.meshgrid(self.xs, self.ys, indexing="ij")
        if "left" not in sh:
            m |= X < self.box[0] + lim
        if "right" not in sh:
            m |= X > self.box[2] - lim
        if "bottom" not in sh:
            m |= Y < self.box[1] + lim
        else:
            m |= Y < self.box[1]
        if "top" not in sh:
            m |= Y > self.box[3] - lim
        else:
            m |= Y > self.box[3]
        return m

    def masks(self, net):
        """Legal nodes for wires, mcons and via1s of a net (flat bytearrays, 1 = legal)."""
        ok = {}
        pad = {}
        for plane in LAYERS:
            blocked = self._edge_mask(net, plane, HALF[plane])
            for s in self._plane_shapes(plane):
                if s.net != net:
                    d = SP[plane] + HALF[plane]
                    self._mark(blocked, s.x0, s.y0, s.x1, s.y1, d, d)
            ok[plane] = ~blocked
        for plane, half in (("m1", MCON_PAD // 2), ("m1v", V1_PAD // 2), ("m2v", V1_PAD // 2)):
            p = plane[:2]
            blocked = self._edge_mask(net, p, half)
            for s in self._plane_shapes(p):
                if s.net != net:
                    d = SP[p] + half
                    self._mark(blocked, s.x0, s.y0, s.x1, s.y1, d, d)
            pad[plane] = ~blocked
        cut_m = np.zeros((self.nx, self.ny), bool)
        cut_v = np.zeros((self.nx, self.ny), bool)
        for s in self.shapes:
            if s.layer == "mcon":
                self._mark(cut_m, s.x0, s.y0, s.x1, s.y1, MCON_SP + 85, MCON_SP + 85)
            elif s.layer == "via1":
                self._mark(cut_v, s.x0, s.y0, s.x1, s.y1, V1_SP + V1 // 2, V1_SP + V1 // 2)
        mcon_ok = ok["li"] & pad["m1"] & ~cut_m
        v1_ok = pad["m1v"] & pad["m2v"] & ~cut_v
        flat = lambda a: bytearray(a.astype(np.uint8).ravel().tobytes())
        return [flat(ok[p]) for p in LAYERS], [flat(mcon_ok), flat(v1_ok)]

    # -- targets -------------------------------------------------------------------------------------------------
    def nodes_in(self, plane, rect, legal, inside=True):
        """Flat node indices (layer-major) of legal nodes of a plane in rect: with inside=True only nodes whose wire
        square lies within the rect (a wire that leaves the pin on its centre line), else any node centre in it."""
        li = LAYERS.index(plane)
        x0, y0, x1, y1 = rect
        hw = HALF[plane] if inside else 0
        if inside and (x1 - x0 < 2 * hw or y1 - y0 < 2 * hw):
            hw = 0
        i0 = int(np.searchsorted(self.xs, x0 + hw, side="left"))
        i1 = int(np.searchsorted(self.xs, x1 - hw, side="right")) - 1
        j0 = int(np.searchsorted(self.ys, y0 + hw, side="left"))
        j1 = int(np.searchsorted(self.ys, y1 - hw, side="right")) - 1
        out = []
        lg = legal[li]
        for i in range(i0, i1 + 1):
            base = i * self.ny
            for j in range(j0, j1 + 1):
                if lg[base + j]:
                    out.append(li * self.n + base + j)
        return out

    # -- search --------------------------------------------------------------------------------------------------
    def search(self, sources, targets, legal, vias, target_bbox):
        g = self.g
        n, ny = self.n, self.ny
        tset = set(targets)
        if not tset:
            raise RouteError("no legal target node")
        tx0, ty0, tx1, ty1 = target_bbox

        xl, yl = self.xl, self.yl

        def h(idx):
            r = idx % n
            x = xl[r // ny]
            y = yl[r % ny]
            dx = tx0 - x if x < tx0 else (x - tx1 if x > tx1 else 0)
            dy = ty0 - y if y < ty0 else (y - ty1 if y > ty1 else 0)
            return dx + dy

        best = {}
        parent = {}
        came = {}
        heap = []
        for s in sources:
            best[s] = 0.0
            parent[s] = -1
            came[s] = -1
            heapq.heappush(heap, (h(s), 0.0, s))
        while heap:
            f, c, idx = heapq.heappop(heap)
            if c > best.get(idx, 1e30):
                continue
            if idx in tset:
                path = []
                while idx != -1:
                    path.append(idx)
                    idx = parent[idx]
                return path[::-1]
            layer, r = divmod(idx, n)
            i, j = divmod(r, ny)
            plane = LAYERS[layer]
            ch, cv = STEP_COST[plane]
            lg = legal[layer]
            prev = came[idx]
            for d, (di, dj, cst) in enumerate(((1, 0, ch), (-1, 0, ch), (0, 1, cv), (0, -1, cv))):
                ii, jj = i + di, j + dj
                if 0 <= ii < self.nx and 0 <= jj < ny:
                    rr = ii * ny + jj
                    if lg[rr]:
                        nidx = layer * n + rr
                        nc = c + cst * (abs(xl[ii] - xl[i]) + abs(yl[jj] - yl[j]))
                        if prev >= 0 and prev != d:
                            nc += BEND_COST
                        if nc < best.get(nidx, 1e30):
                            best[nidx] = nc
                            parent[nidx] = idx
                            came[nidx] = d
                            heapq.heappush(heap, (nc + h(nidx), nc, nidx))
            for up, vi in ((1, layer), (-1, layer - 1)):
                nl = layer + up
                if 0 <= nl < 3 and 0 <= vi < 2 and vias[vi][r] and legal[nl][r]:
                    nidx = nl * n + r
                    nc = c + VIA_COST[vi]
                    if nc < best.get(nidx, 1e30):
                        best[nidx] = nc
                        parent[nidx] = idx
                        came[nidx] = -1
                        heapq.heappush(heap, (nc + h(nidx), nc, nidx))
        raise RouteError("no path")

    def path_shapes(self, path, net):
        """Rectangles of a path: wire segments of minimum width, and via pads and cuts."""
        n, ny = self.n, self.ny
        pts = []
        for idx in path:
            layer, r = divmod(idx, n)
            pts.append((layer, self.xl[r // ny], self.yl[r % ny]))
        out = []
        k = 0
        while k < len(pts):
            layer, x, y = pts[k]
            m = k
            while m + 1 < len(pts) and pts[m + 1][0] == layer:
                m += 1
            # split the run of this layer into straight segments
            seg_start = k
            for q in range(k + 1, m + 1):
                if q + 1 <= m:
                    a, b, c = pts[q - 1], pts[q], pts[q + 1]
                    straight = (a[1] == b[1] == c[1]) or (a[2] == b[2] == c[2])
                    if straight:
                        continue
                out.append(self._seg(pts[seg_start], pts[q], net))
                seg_start = q
            if m == k:
                out.append(self._seg(pts[k], pts[k], net))
            if m + 1 < len(pts):
                l2 = pts[m + 1][0]
                lo = min(layer, l2)
                out += self._via(lo, pts[m][1], pts[m][2], net)
            k = m + 1
        return out

    def _seg(self, a, b, net):
        layer = a[0]
        h = HALF[LAYERS[layer]]
        return Rect(MAGIC_WIRE[LAYERS[layer]], min(a[1], b[1]) - h, min(a[2], b[2]) - h,
                    max(a[1], b[1]) + h, max(a[2], b[2]) + h, net)

    @staticmethod
    def _via(lo, x, y, net):
        if lo == 0:
            p = MCON_PAD // 2
            return [Rect("mcon", x - 85, y - 85, x + 85, y + 85, net), Rect("locali", x - 85, y - 85, x + 85, y + 85, net),
                    Rect("metal1", x - p, y - p, x + p, y + p, net)]
        p, c = V1_PAD // 2, V1 // 2
        return [Rect("via1", x - c, y - c, x + c, y + c, net), Rect("metal1", x - p, y - p, x + p, y + p, net),
                Rect("metal2", x - p, y - p, x + p, y + p, net)]

    # -- nets ----------------------------------------------------------------------------------------------------
    def route_net(self, net, pins):
        """Connect all pins of a net (each a list of (plane, rect)), pin by pin from the pin nearest to the tree.
        Returns the new shapes."""
        legal, vias = self.masks(net)
        groups = []
        for p in pins:
            nodes = []
            for plane, rect in p:
                nodes += self.nodes_in(plane, rect, legal)
            if not nodes:
                for plane, rect in p:
                    nodes += self.nodes_in(plane, rect, legal, inside=False)
            if not nodes:
                raise RouteError(f"{net}: pin without legal node {p}")
            groups.append((nodes, p))
        tree = set(groups[0][0])
        tree_rects = [r for _, r in groups[0][1]]
        rest = groups[1:]
        new = []
        while rest:
            def dist(gp):
                _, p = gp
                return min(_rect_dist(a, b) for _, a in p for b in tree_rects)
            rest.sort(key=dist)
            nodes, p = rest.pop(0)
            bb = _bbox([r for _, r in p])
            path = self.search(list(tree), nodes, legal, vias, bb)
            shp = self.path_shapes(path, net)
            new += shp
            self.shapes += shp
            tree.update(path)
            tree.update(nodes)
            tree_rects += [r for _, r in p] + [(s.x0, s.y0, s.x1, s.y1) for s in shp]
            legal, vias = self.masks(net)          # cut spacing changes with the new vias
        return new


def _near(v, lines):
    import bisect
    k = bisect.bisect_left(lines, v)
    return any(0 < abs(v - lines[q]) < NEAR for q in (k - 1, k) if 0 <= q < len(lines))


def _bbox(rects):
    return (min(r[0] for r in rects), min(r[1] for r in rects), max(r[2] for r in rects), max(r[3] for r in rects))


def _rect_dist(a, b):
    dx = max(b[0] - a[2], a[0] - b[2], 0)
    dy = max(b[1] - a[3], a[1] - b[3], 0)
    return dx + dy


def fill_notches(shapes, nets=None):
    """Same-net, same-layer gaps narrower than the spacing rule are filled (the DRC check does not see nets).
    Returns the fill rectangles."""
    from .geom import SPACING
    out = []
    wire = {"locali": "li", "metal1": "m1", "metal2": "m2"}
    by = {}
    for s in shapes:
        if s.layer in wire and s.net is not None and (nets is None or s.net in nets):
            by.setdefault((s.layer, s.net), []).append(s)
    for (layer, net), rs in by.items():
        sp = SPACING[wire[layer]]
        for a_i in range(len(rs)):
            a = rs[a_i]
            for b in rs[a_i + 1:]:
                dx = max(b.x0 - a.x1, a.x0 - b.x1)
                dy = max(b.y0 - a.y1, a.y0 - b.y1)
                if dx >= sp or dy >= sp:
                    continue
                if dx <= 0 and dy <= 0:
                    continue                          # overlap or abut along an edge
                if dx <= 0 < dy:                      # vertical gap, overlapping in x
                    x0, x1 = max(a.x0, b.x0), min(a.x1, b.x1)
                    y0, y1 = (a.y1, b.y0) if a.y1 <= b.y0 else (b.y1, a.y0)
                    out.append(Rect(layer, x0, y0, x1, y1, net))
                elif dy <= 0 < dx:
                    y0, y1 = max(a.y0, b.y0), min(a.y1, b.y1)
                    x0, x1 = (a.x1, b.x0) if a.x1 <= b.x0 else (b.x1, a.x0)
                    out.append(Rect(layer, x0, y0, x1, y1, net))
                else:                                 # diagonal: fill the corner box
                    x0, x1 = (a.x1, b.x0) if a.x1 <= b.x0 else (b.x1, a.x0)
                    y0, y1 = (a.y1, b.y0) if a.y1 <= b.y0 else (b.y1, a.y0)
                    out.append(Rect(layer, x0, y0, x1, y1, net))
    return out
