"""Placement of a 6T2M cell with or without two write transistors, for the check R3f of S6f.

Written from experiments/S4s_protocol.md, the layout part of experiments/S4s_config.json and experiments/S6f_protocol.md.
The device drawings (strips with gates, contacts and li) are those of src/pcm_acam/sky130_layout/geom.py. The spacing
rules, the position of the blocks, the box of the cell and the search are written here; the placement and the search of
the generator (cell.py, search.py) and S6f_write_cells.py are not used.

Floorplan: the blocks of the nMOS band (dividers D, inverter nMOS N, pull-downs P, write transistors W) left to right at the
smallest shift that keeps every rule, diffusion bottoms 0.235 um above the ground rail; the pMOS above them at the
smallest height that keeps the same rules and the n-well 0.34 um from n+ diffusion; cell edges at half the spacing of each
layer; the box on a grid of 10 nm in width and 20 nm in height.

Free place of the write transistors (`above`): the three other blocks stand as before, and the block W may take every place
along the row on the 5 nm grid, at the lowest height that keeps every rule with the blocks below it; where nothing is below,
it stands on the rail. The pMOS follows as before. The search covers all folds and orders and all places.
"""

from __future__ import annotations

import itertools
import re

import numpy as np

from pcm_acam.sky130_layout import geom as G

N_DIFF, P_DIFF = {"ndiff", "nfet", "nfetlvt", "ndc"}, {"pdiff", "pfet", "pdc"}
DIFF, POLY = N_DIFF | P_DIFF, {"poly", "pc", "nfet", "nfetlvt", "pfet"}
LI = {"locali", "ndc", "pdc", "pc"}
RULES = [(DIFF, DIFF, 270), (POLY, POLY, 210), ({"poly"}, DIFF, 75), (DIFF, {"poly"}, 75), ({"pc"}, DIFF, 190),
         (DIFF, {"pc"}, 190), ({"pc"}, P_DIFF, 235), (P_DIFF, {"pc"}, 235), (LI, LI, 170), ({"nfetlvt"}, {"nfet", "pfet"}, 360),
         ({"nfet", "pfet"}, {"nfetlvt"}, 360)]                                      # nm, S4s_config.json `spacing`
BOTTOM, WELL = 235, 340 + 180                                                     # n-well: 0.34 to n+, 0.18 around p+
D_KINDS, N_FOLDS, P_FOLDS, PM_FOLDS = ("line1", "line2", "line3", "line4", "stack"), range(1, 7), range(1, 5), (1, 2)
W_KINDS = ("stack", "line1", "line2")
L_WRITE = 150


def edge(layer: str) -> int:
    """Half the largest spacing of the planes that a layer belongs to."""
    return max((s for ls, s in ((DIFF, 270), (POLY, 210), (LI, 170)) if layer in ls), default=0) // 2


class Part:
    """Shapes of a block as arrays, left end at x = 0 and diffusion bottom at y = 0 (nMOS) or as drawn (pMOS)."""

    def __init__(self, block, left: bool = True):
        s = block.shapes
        x0 = min(r.x0 for r in s) if left else 0
        self.layer = [r.layer for r in s]
        self.box = np.array([[r.x0 - x0, r.y0, r.x1 - x0, r.y1] for r in s])
        m = np.array([edge(k) for k in self.layer])
        self.x0, self.x1 = int(self.box[:, 0].min()), int(self.box[:, 2].max())
        self.lo, self.hi = int((self.box[:, 0] - m).min()), int((self.box[:, 2] + m).max())
        self.top = int((self.box[:, 3] + m).max())                                 # with half a spacing
        self.of = {k: np.array([v in ls for v in self.layer]) for k, ls in (("n", N_DIFF), ("p", P_DIFF))}
        self.n_top = int(self.box[self.of["n"], 3].max()) if self.of["n"].any() else None
        self.p_top = int(self.box[self.of["p"], 3].max()) if self.of["p"].any() else None
        self.sel = [(self.box[[v in a for v in self.layer]], self.box[[v in b for v in self.layer]]) for a, b, _ in RULES]


def push(a: Part, b: Part, axis: int, at: tuple = (0, 0)) -> int:
    """Smallest shift of b (standing at `at`) along the axis that keeps every rule with a."""
    need, o = -10 ** 9, 1 - axis
    for (sa, _), (_, sb), (_, _, d) in zip(a.sel, b.sel, RULES):
        if len(sa) and len(sb):
            lo, hi = sb[:, o] + at[o], sb[:, o + 2] + at[o]
            meet = (sa[:, None, o] - d < hi[None]) & (lo[None] < sa[:, None, o + 2] + d)
            if meet.any():
                need = max(need, int((sa[:, None, axis + 2] + d - sb[None, :, axis] - at[axis])[meet].max()))
    return need


FAR = -10 ** 7
STEP = 5
ROOM = 1000                                        # places beside the band (nm); 400 missed four boxes on the rail


def profile(a: Part, b: Part) -> tuple:
    """Lowest height of b over a for every shift of b along x: (first shift, heights on the 5 nm grid); FAR where the two do
    not meet."""
    lo, hi = a.x0 - b.x1 - 400, a.x1 - b.x0 + 400
    lo -= lo % STEP
    out = np.full((hi - lo) // STEP + 1, FAR)
    for (sa, _), (_, sb), (_, _, d) in zip(a.sel, b.sel, RULES):
        for x0, _, x1, y1 in sa:
            for u0, v0, u1, _ in sb:
                i, k = (x0 - d - u1 - lo) // STEP + 1, -((lo - (x1 + d - u0)) // STEP)      # strictly between the two
                np.maximum(out[max(i, 0):max(k, 0)], y1 + d - v0, out=out[max(i, 0):max(k, 0)])
    return lo, out


def read(p: tuple, at: np.ndarray) -> np.ndarray:
    """A profile at the shifts `at` (nm)."""
    i = (at - p[0]) // STEP
    ok = (i >= 0) & (i < len(p[1]))
    return np.where(ok, p[1][np.clip(i, 0, len(p[1]) - 1)], FAR)


def clear(a: Part, b: Part, at: tuple) -> bool:
    """No rule broken between a and b standing at `at`."""
    for (sa, _), (_, sb), (_, _, d) in zip(a.sel, b.sel, RULES):
        if len(sa) and len(sb):
            q = sb + np.array([at[0], at[1], at[0], at[1]])
            if np.any((sa[:, None, 0] - d < q[None, :, 2]) & (q[None, :, 0] < sa[:, None, 2] + d)
                      & (sa[:, None, 1] - d < q[None, :, 3]) & (q[None, :, 1] < sa[:, None, 3] + d)):
                return False
    return True


class Placer:
    """All placements of one cell; sizes in nm as in cells.json (`sizes_nm`)."""

    def __init__(self, sizes: dict):
        self.z = sizes
        s = sizes
        self.parts = {}
        for k in D_KINDS:
            self._add("D", k, G.d_block(k, s["wd"], s["ld"]))
        for f in N_FOLDS:
            self._add("N", str(f), G.n_block(f, s["wn"], s["ln"]))
        for f in P_FOLDS:
            self._add("P", str(f), G.p_block(f, s["wp"], s["lp"]))
        self.pm = {f: self._pmos(f) for f in PM_FOLDS if G.pmos_block(f, s["wpp"], s["lpp"]) is not None}
        self.side, self.rise, self.solved, self.free, self.over = {}, {}, {}, {}, {}

    def _add(self, role: str, kind: str, block) -> None:
        if block is not None:
            self.parts[(role, kind)] = Part(block)

    def _pmos(self, f: int) -> dict:
        """Per mirror image: the block with its possible places of the gate contact."""
        z, out = self.z, {}
        plain = G.pmos_block(f, z["wpp"], z["lpp"])
        tabs = [plain]
        if f == 1:                                                                # contact on a tab, 11 places along the gate
            g = next(r for r in plain.shapes if r.layer == "pfet")
            lo, hi = g.x0 + 165, g.x1 - 165
            tabs = [G.pmos_block(1, z["wpp"], z["lpp"], tab_x=t - t % 5) for t in (lo + (hi - lo) * k // 10 for k in range(11))]
        for flip in (False, True):
            p = Part(plain.mirrored() if flip else plain, left=False)
            out[flip] = (p.x0, p.x1, [Part(t.mirrored() if flip else t, left=False) for t in tabs])
        return out

    def _next(self, a: tuple, b: tuple) -> int:
        if (a, b) not in self.side:
            self.side[(a, b)] = push(self.parts[a], self.parts[b], 0)
        return self.side[(a, b)]

    def band(self, keys: tuple) -> list:
        x = []
        for i, k in enumerate(keys):
            x.append(0 if i == 0 else max(x[j] + self._next(keys[j], k) for j in range(i)))
        return x

    def height(self, keys: tuple, x: list, f: int, flip: bool, px: int, well: int) -> tuple:
        """Lowest place of the pMOS over its gate contacts: (dy, block)."""
        best = None
        for n, t in enumerate(self.pm[f][flip][2]):
            dy = well
            for k, xk in zip(keys, x):
                q = (k, f, flip, n, px - xk)
                if q not in self.rise:
                    self.rise[q] = push(self.parts[k], t, 1, (px - xk, 0)) + BOTTOM
                dy = max(dy, self.rise[q])
            if best is None or (dy, abs(n - 5)) < best[0]:
                best = ((dy, abs(n - 5)), t)
        return best[0][0], best[1]

    def frame(self, keys: tuple, x: list) -> tuple:
        p = [self.parts[k] for k in keys]
        return (min(q.x0 + v for q, v in zip(p, x)), max(q.x1 + v for q, v in zip(p, x)), min(q.lo + v for q, v in zip(p, x)),
                max(q.hi + v for q, v in zip(p, x)), max(q.top for q in p) + BOTTOM, max(q.n_top for q in p) + BOTTOM + WELL)

    @staticmethod
    def place_x(pos: str, b0: int, b1: int, p0: int, p1: int) -> int:
        if pos == "left":
            return b0 - p0
        if pos == "right":
            return b1 - p1
        c = (b0 + b1) // 2 - (p0 + p1) // 2
        return c - c % 5

    @staticmethod
    def box(lo: int, hi: int, top: int) -> tuple:
        lo -= lo % 10
        hi += (-hi) % 10
        return hi - lo, top + (-top) % 20

    def one(self, keys: tuple, f: int, pos: str, flip: bool) -> tuple:
        """(width, height) of one placement."""
        x = self.band(keys)
        b0, b1, lo, hi, top, well = self.frame(keys, x)
        px = self.place_x(pos, b0, b1, *self.pm[f][flip][:2])
        dy, t = self.height(keys, x, f, flip, px, well)
        return self.box(min(lo, t.lo + px), max(hi, t.hi + px), max(top, t.top + dy, t.p_top + dy))

    def smallest(self, w_write=None) -> dict:
        """The smallest box over all folds, orders and places, best bound first."""
        if w_write in self.solved:
            return self.solved[w_write]
        kinds = [[k for k in self.parts if k[0] == r] for r in "DNP"]
        if w_write is not None:
            new = []
            for k in W_KINDS:
                key = ("W", f"{k}_{w_write}")
                if key not in self.parts:
                    self._add("W", key[1], G.d_block(k, w_write, L_WRITE))
                new += [key] if key in self.parts else []
            kinds.append(new)
        todo = []
        for combo in itertools.product(*kinds):
            for keys in itertools.permutations(combo):
                x = self.band(keys)
                b0, b1, lo, hi, top, well = self.frame(keys, x)
                for f, flips in self.pm.items():
                    for flip, (p0, p1, tabs) in flips.items():
                        for pos in ("left", "center", "right"):
                            px = self.place_x(pos, b0, b1, p0, p1)
                            t = tabs[0]
                            w, h = self.box(min(lo, t.lo + px), max(hi, t.hi + px), max(top, t.top + well, t.p_top + well))
                            todo.append((w * h, keys, f, pos, flip))
        todo.sort(key=lambda q: q[0])
        best = None
        for bound, keys, f, pos, flip in todo:
            if best is not None and bound >= best[0]:
                break
            w, h = self.one(keys, f, pos, flip)
            if best is None or w * h < best[0]:
                best = (w * h, w, h, keys, f, pos, flip)
        out = {"area_um2": best[0] / 1e6, "w_nm": best[1], "h_nm": best[2],
               "variant": f"{' '.join('='.join(k) for k in best[3])} PM={best[4]} {best[5]}{' flip' if best[6] else ''}"}
        self.solved[w_write] = out
        return out

    def _write(self, kind: str, w: int):
        key = ("W", f"{kind}_{w}")
        if key not in self.parts:
            self._add("W", key[1], G.d_block(kind, w, L_WRITE))
        return key if key in self.parts else None

    def _profile(self, k: tuple, t: tuple) -> tuple:
        """Of a block over a block, or of a pMOS (fold, mirror image, gate contact) over a block."""
        if (k, t) not in self.over:
            self.over[(k, t)] = profile(self.parts[k], self.parts[t] if isinstance(t[0], str) else self.pm[t[0]][t[1]][2][t[2]])
        return self.over[(k, t)]

    def above(self, w: int) -> dict:
        """The smallest box with the write transistors at any place over or beside the other blocks."""
        if w in self.free:
            return self.free[w]
        row = self.smallest(w)
        best = (int(round(row["area_um2"] * 1e6)), row["w_nm"], row["h_nm"], row["variant"])
        ws = [k for k in (self._write(q, w) for q in W_KINDS) if k]
        bands = []
        for combo in itertools.product(*[[k for k in self.parts if k[0] == r] for r in "DNP"]):
            for keys in itertools.permutations(combo):
                x = self.band(keys)
                fr = self.frame(keys, x)
                for f, flips in self.pm.items():
                    t = flips[False][2][0]
                    a, h = self.box(0, max(fr[3] - fr[2], t.hi - t.lo), max(fr[4], t.top + fr[5], t.p_top + fr[5]))
                    bands.append((a * h, keys, x, fr, f))
        bands.sort(key=lambda q: q[0])
        for bound, keys, x, (b0, b1, lo, hi, top, well), f in bands:
            if bound >= best[0]:
                break
            for wk in ws:
                q = self.parts[wk]
                at = np.arange(b0 - q.x1 - ROOM - (b0 - q.x1 - ROOM) % STEP, b1 + ROOM, STEP)
                y = np.maximum.reduce([np.zeros(len(at), int), *(read(self._profile(k, wk), at - xk) for k, xk in zip(keys, x))])
                lo_, hi_ = np.minimum(lo, at + q.lo), np.maximum(hi, at + q.hi)
                top_, well_ = np.maximum(top, y + q.top + BOTTOM), np.maximum(well, y + q.n_top + BOTTOM + WELL)
                for flip, (p0, p1, tabs) in self.pm[f].items():
                    for pos in ("left", "center", "right"):
                        for whole in (False, True):                                # pMOS aligned to three or to all four blocks
                            c0, c1 = (np.minimum(b0, at), np.maximum(b1, at + q.x1)) if whole else (np.full(len(at), b0), np.full(len(at), b1))
                            px = c0 - p0 if pos == "left" else c1 - p1 if pos == "right" else (c0 + c1) // 2 - (p0 + p1) // 2
                            px = px - px % 5
                            least = self._boxes(lo_, hi_, top_, well_, tabs[0], px)[2]
                            use = np.flatnonzero(least < best[0])
                            if not len(use):
                                continue
                            for n, t in enumerate(tabs):
                                dy = well_[use]
                                for k, xk in zip(keys, x):
                                    dy = np.maximum(dy, read(self._profile(k, (f, flip, n)), px[use] - xk) + BOTTOM)
                                dy = np.maximum(dy, read(self._profile(wk, (f, flip, n)), px[use] - at[use]) + y[use] + BOTTOM)
                                a, h, area = self._boxes(lo_[use], hi_[use], top_[use], dy, t, px[use])
                                i = int(np.argmin(area))
                                if area[i] < best[0]:
                                    best = (int(area[i]), int(a[i]), int(h[i]), f"{' '.join('='.join(k) for k in keys)} "
                                            f"{wk[1]} at ({at[use][i]}, {y[use][i]}) PM={f} {pos}{' flip' if flip else ''}")
        self.free[w] = {"area_um2": best[0] / 1e6, "w_nm": best[1], "h_nm": best[2], "variant": best[3]}
        return self.free[w]

    @staticmethod
    def _boxes(lo, hi, top, dy, t: Part, px) -> tuple:
        lo, hi = np.minimum(lo, t.lo + px), np.maximum(hi, t.hi + px)
        a = hi + (-hi) % 10 - (lo - lo % 10)
        h = np.maximum(top, np.maximum(t.top, t.p_top) + dy)
        h = h + (-h) % 20
        return a, h, a * h

    def named_above(self, text: str, w: int):
        """(width, height, rules kept) of a recorded placement such as `D=stack N=1 P=1 W=line1 order=DPN+W(4800,1940) PM=1
        left`: the write transistors stand at the named place, counted from the left end and the bottom of the first block."""
        v = dict(re.findall(r"\b(D|N|P|W|PM)=(\S+)", text))
        m = re.search(r"order=([DNP]{3})\+W\((-?\d+),\s*(-?\d+)\)", text)
        keys = tuple(("D", v["D"]) if c == "D" else (c, v[c]) for c in m.group(1))
        wk, wx, wy = self._write(v["W"], w), int(m.group(2)), int(m.group(3))
        q, x = self.parts[wk], self.band(keys)
        ok = wy >= 0 and all(clear(self.parts[k], q, (wx - xk, wy)) for k, xk in zip(keys, x))
        b0, b1, lo, hi, top, well = self.frame(keys, x)
        lo, hi, top, well = min(lo, wx + q.lo), max(hi, wx + q.hi), max(top, wy + q.top + BOTTOM), max(well, wy + q.n_top + BOTTOM + WELL)
        f, flip = int(v["PM"]), "flip" in text
        pos = re.search(r"\b(left|center|right)\b", text).group(1)
        out = []
        for c0, c1 in ((min(b0, wx), max(b1, wx + q.x1)), (b0, b1)):
            p0, p1, tabs = self.pm[f][flip]
            px = self.place_x(pos, c0, c1, p0, p1)
            for n, t in enumerate(tabs):
                dy = max([well, *(push(self.parts[k], t, 1, (px - xk, 0)) + BOTTOM for k, xk in zip(keys, x)),
                          push(q, t, 1, (px - wx, 0)) + wy + BOTTOM])
                w_, h_ = self.box(min(lo, t.lo + px), max(hi, t.hi + px), max(top, t.top + dy, t.p_top + dy))
                out.append((w_, h_, ok))
        return out

    def named(self, text: str, w_write=None):
        """(width, height) of the placement that a record names, such as `D=stack N=1 P=1 W=line1 order=DPNW PM=1 left`."""
        v = dict(re.findall(r"(D|N|P|W|PM|order)=(\S+)", text))
        key = {"D": ("D", v["D"]), "N": ("N", v["N"]), "P": ("P", v["P"])}
        if w_write is not None:
            key["W"] = ("W", f"{v['W']}_{w_write}")
            if key["W"] not in self.parts:
                self._add("W", key["W"][1], G.d_block(v["W"], w_write, L_WRITE))
        pos = re.search(r"\b(left|center|right)\b", text).group(1)
        return self.one(tuple(key[c] for c in v["order"]), int(v["PM"]), pos, "flip" in text)
