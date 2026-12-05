"""Geometry, design rules and device primitives for the 6T2M cell layouts in sky130.

All coordinates are integer nanometres on the 5 nm manufacturing grid. Layer names are the magic layer names of the
sky130A technology file. The rule values are those of the magic DRC deck of that technology file (rule names in the
comments); the deck itself checks every layout.
"""
from collections import namedtuple

GRID = 5

# Design rules (nm)
DIFF_SP = 270          # difftap.3
SD_END = 265           # end source/drain: licon.11 0.055 + licon.1 0.17 + licon.5a 0.04 (>= poly.7 0.25)
SD_IN = 280            # shared source/drain between two gates: 0.055 + 0.17 + 0.055
SD_MIXED = 415         # shared region between an nfet_01v8 and an nfet_01v8_lvt gate (lvtn.3b in the deck)
GATE_CONT = 55         # licon.11
CONT = 170             # licon.1, mcon.1
DIFF_ENC = 40          # licon.5a
DIFF_ENC_DIR = 60      # licon.5c
ENDCAP = 130           # poly.8
POLY_SP = 210          # poly.2
POLY_DIFF = 75         # poly.4
PC_DIFF = 190          # licon.14
PC_PDIFF = 235         # licon.9 + psdm.5a
PC_POLY_ENC = 50       # licon.8
PC_POLY_ENC_DIR = 80   # licon.8a
LI_W, LI_SP, LI_ENC_DIR = 170, 170, 80          # li.1, li.3, li.5
MCON_SP = 190          # mcon.2
M1_MCON_ENC, M1_MCON_ENC_DIR = 30, 60           # met1.4, met1.5
M1_W, M1_SP, M1_AREA = 140, 140, 83000          # met1.1, met1.2, met1.6 (nm^2)
V1 = 260               # via1 as drawn in magic: via.1a 0.15 + 2 x via.4a 0.055
V1_SP = 60             # between drawn via1 areas (via.2 - 2 x via.4a)
V1_DIR = 30            # extra met1 and met2 overlap in one direction (via.5a, met2.5)
M2_W, M2_SP, M2_AREA = 140, 140, 67600          # met2.1, met2.2, met2.6
M3_W, M3_SP = 300, 300                          # met3.1, met3.2
NWELL_W = 840          # nwell.1
NDIFF_NWELL = 340      # difftap.9
NWELL_PDIFF = 180      # difftap.8
NWELL_NTAP = 180       # difftap.10
PTAP_NWELL = 130       # difftap.11
FET_LVTN = 360         # lvtn.3a
W_MIN = 420            # difftap.2

# Pads used by the router and the generators
MCON_PAD = 290         # square met1 pad around an mcon: 0.03 + 0.06 enclosure on all sides, 0.0841 um^2 >= met1.6
V1_PAD = 320           # square met1 and met2 pad around a via1: 0.26 + 0.03 on all sides
PC_LI = (330, 170)     # li over a poly contact, extended 0.08 um in x (li.5)
BAR_H = 270            # poly bar holding a poly contact: 0.17 + 2 x 0.05
RAIL_HALF = 150        # half width of the ground and supply rails at the cell edges (a 0.29 um pad fits)

Rect = namedtuple("Rect", "layer x0 y0 x1 y1 net")

DIFF_LAYERS = {"ndiff", "pdiff", "nfet", "nfetlvt", "pfet", "ndc", "pdc", "psd", "nsd", "psc", "nsc"}
NDIFF_LAYERS = {"ndiff", "nfet", "nfetlvt", "ndc"}
PDIFF_LAYERS = {"pdiff", "pfet", "pdc"}
POLY_LAYERS = {"poly", "pc", "nfet", "nfetlvt", "pfet"}
FET_LAYERS = {"nfet", "nfetlvt", "pfet"}
PLANE = {  # magic layers that carry each routing layer
    "li": {"locali", "ndc", "pdc", "pc", "psc", "nsc", "mcon"},
    "m1": {"metal1", "mcon", "via1"},
    "m2": {"metal2", "via1"},
    "m3": {"metal3"},
}
SPACING = {"li": LI_SP, "m1": M1_SP, "m2": M2_SP, "m3": M3_SP}


def snap(v_um: float) -> int:
    """Nearest point of the 5 nm grid, in nm."""
    return int(round(v_um * 1000.0 / GRID)) * GRID


def shift(shapes, dx, dy):
    return [Rect(s.layer, s.x0 + dx, s.y0 + dy, s.x1 + dx, s.y1 + dy, s.net) for s in shapes]


def mirror_x(shapes, total):
    """Mirror about the vertical line x = total / 2 (total = x0 + x1 of the mirrored extent)."""
    return [Rect(s.layer, total - s.x1, s.y0, total - s.x0, s.y1, s.net) for s in shapes]


def bbox(shapes, layers=None):
    sel = [s for s in shapes if layers is None or s.layer in layers]
    if not sel:
        return None
    return (min(s.x0 for s in sel), min(s.y0 for s in sel), max(s.x1 for s in sel), max(s.y1 for s in sel))


class Pin:
    """A terminal to be routed: a net and one or more (routing layer, rect) targets."""
    def __init__(self, net, targets, name=""):
        self.net, self.targets, self.name = net, targets, name

    def shifted(self, dx, dy):
        return Pin(self.net, [(l, (x0 + dx, y0 + dy, x1 + dx, y1 + dy)) for l, (x0, y0, x1, y1) in self.targets],
                   self.name)

    def mirrored(self, total):
        return Pin(self.net, [(l, (total - x1, y0, total - x0, y1)) for l, (x0, y0, x1, y1) in self.targets],
                   self.name)


class Block:
    """Shapes and pins of a device group, in local coordinates (diffusion bottom at y = 0)."""
    def __init__(self, name, shapes, pins, devices):
        self.name, self.shapes, self.pins, self.devices = name, shapes, pins, devices

    def placed(self, dx, dy):
        return Block(self.name, shift(self.shapes, dx, dy), [p.shifted(dx, dy) for p in self.pins], self.devices)

    def mirrored(self):
        """Mirror left-right within its own extent."""
        b = bbox(self.shapes)
        t = b[0] + b[2]
        return Block(self.name, mirror_x(self.shapes, t), [p.mirrored(t) for p in self.pins], self.devices)


def strip(sd_nets, gates, w, bars, ndev="n"):
    """A diffusion strip with vertical gates, bottom-left diffusion corner at (0, 0).

    sd_nets: nets of the source/drain regions (len(gates) + 1); gates: (net, L, magic fet type) per gate; w: width;
    bars: list of (gate indices, x of the poly contact as ('sd', j) or ('gate', i)) for the gate connections, each a poly
    bar above the strip (nMOS) or below it (pMOS, ndev='p') holding one poly contact.
    Returns shapes, pins and the devices (net of drain/source, gate, W, L, type) of every gate.
    """
    assert len(sd_nets) == len(gates) + 1 and w >= W_MIN
    diff = "ndiff" if ndev == "n" else "pdiff"
    dc = "ndc" if ndev == "n" else "pdc"
    shapes, pins, devs = [], [], []
    x = 0
    sd_x = []                      # (x0, x1) of each source/drain region
    gx = []                        # (x0, x1) of each gate
    for i, (net, l, typ) in enumerate(gates):
        if i == 0:
            width = SD_END
        else:
            lvt_change = (gates[i - 1][2] == "nfetlvt") != (typ == "nfetlvt")
            width = SD_MIXED if lvt_change else SD_IN
        sd_x.append((x, x + width))
        x += width
        gx.append((x, x + l))
        x += l
    sd_x.append((x, x + SD_END))
    x_end = x + SD_END
    for j, (a, b) in enumerate(sd_x):
        shapes.append(Rect(diff, a, 0, b, w, sd_nets[j]))
        if j == 0:
            cx0 = a + DIFF_ENC
        elif j == len(sd_x) - 1:
            cx0 = b - DIFF_ENC - CONT
        else:
            cx0 = (a + b) // 2 - CONT // 2
            cx0 -= cx0 % GRID
        shapes.append(Rect(dc, cx0, DIFF_ENC_DIR, cx0 + CONT, w - DIFF_ENC_DIR, sd_nets[j]))
        li = Rect("locali", cx0, -20, cx0 + CONT, w + 20, sd_nets[j])
        shapes.append(li)
        pins.append(Pin(sd_nets[j], [("li", (li.x0, li.y0, li.x1, li.y1))], f"sd{j}"))
    for i, ((a, b), (net, l, typ)) in enumerate(zip(gx, gates)):
        shapes.append(Rect(typ, a, 0, b, w, None))
        devs.append({"d": sd_nets[i + 1], "g": net, "s": sd_nets[i], "w": w, "l": l, "type": typ})

    def sd_center(j):
        a, b = sd_x[j]
        if j == 0:
            return a + DIFF_ENC + CONT // 2
        if j == len(sd_x) - 1:
            return b - DIFF_ENC - CONT // 2
        c = (a + b) // 2 - CONT // 2
        c -= c % GRID
        return c + CONT // 2

    used = set()
    for idx, where in bars:
        net = gates[idx[0]][0]
        assert all(gates[i][0] == net for i in idx)
        used.update(idx)
        tab = False
        if where[0] == "sd":
            pcx = sd_center(where[1])
        elif where[0] == "tab":                      # a narrow tab at x = where[1] under a single gate
            pcx = where[1]
            tab = True
        else:
            a, b = gx[where[1]]
            pcx = (a + b) // 2
            pcx -= pcx % GRID
        bx0 = min(min(gx[i][0] for i in idx), pcx - CONT // 2 - PC_POLY_ENC_DIR)
        bx1 = max(max(gx[i][1] for i in idx), pcx + CONT // 2 + PC_POLY_ENC_DIR)
        if tab:
            assert len(idx) == 1 and gx[idx[0]][0] <= pcx - 165 and pcx + 165 <= gx[idx[0]][1]
            bx0, bx1 = pcx - CONT // 2 - PC_POLY_ENC_DIR, pcx + CONT // 2 + PC_POLY_ENC_DIR
        if ndev == "n":
            by0 = w + PC_DIFF - PC_POLY_ENC          # pc keeps licon.14 from the diffusion
            pc_y0 = by0 + PC_POLY_ENC
        else:
            pc_y1 = -PC_PDIFF                        # pc keeps 0.235 um from p+ diffusion
            pc_y0 = pc_y1 - CONT
            by0 = pc_y0 - PC_POLY_ENC
        by1 = by0 + BAR_H
        shapes.append(Rect("poly", bx0, by0, bx1, by1, net))
        for i in idx:                                # gate poly from the diffusion to the bar
            a, b = gx[i]
            if ndev == "n":
                shapes.append(Rect("poly", a, w, b, by0, net))
            else:
                shapes.append(Rect("poly", a, by1, b, 0, net))
        pc = Rect("pc", pcx - CONT // 2, pc_y0, pcx + CONT // 2, pc_y0 + CONT, net)
        shapes.append(pc)
        li = Rect("locali", pc.x0 - LI_ENC_DIR, pc.y0, pc.x1 + LI_ENC_DIR, pc.y1, net)
        shapes.append(li)
        pins.append(Pin(net, [("li", (li.x0, li.y0, li.x1, li.y1))], f"pc{idx[0]}"))
    for i, (a, b) in enumerate(gx):                   # end caps on the far side (and near side when no bar)
        if ndev == "n":
            shapes.append(Rect("poly", a, -ENDCAP, b, 0, gates[i][0]))
            if i not in used:
                shapes.append(Rect("poly", a, w, b, w + ENDCAP, gates[i][0]))
        else:
            shapes.append(Rect("poly", a, w, b, w + ENDCAP, gates[i][0]))
            if i not in used:
                shapes.append(Rect("poly", a, -ENDCAP, b, 0, gates[i][0]))
    return shapes, pins, devs, x_end


def dstack(w, l, typ="nfet"):
    """The two dividers stacked: two strips (ground | DL | X below, ground | DL | Y above) under one gate poly, with
    the DL poly contact above the gate of the upper strip."""
    shapes, pins, devs = [], [], []
    x_g0 = SD_END
    x_g1 = x_g0 + l
    x_end = x_g1 + SD_END
    y_up = w + DIFF_SP
    for y0, dnet in ((0, "X"), (y_up, "Y")):
        shapes.append(Rect("ndiff", 0, y0, x_g0, y0 + w, "VGND"))
        shapes.append(Rect(typ, x_g0, y0, x_g1, y0 + w, None))
        shapes.append(Rect("ndiff", x_g1, y0, x_end, y0 + w, dnet))
        for (cx0, net) in ((DIFF_ENC, "VGND"), (x_end - DIFF_ENC - CONT, dnet)):
            shapes.append(Rect("ndc", cx0, y0 + DIFF_ENC_DIR, cx0 + CONT, y0 + w - DIFF_ENC_DIR, net))
            li = Rect("locali", cx0, y0 - 20, cx0 + CONT, y0 + w + 20, net)
            shapes.append(li)
            pins.append(Pin(net, [("li", (li.x0, li.y0, li.x1, li.y1))], f"{net}{y0}"))
        devs.append({"d": dnet, "g": "DL", "s": "VGND", "w": w, "l": l, "type": typ})
    top = y_up + w
    by0 = top + PC_DIFF - PC_POLY_ENC
    pcx = (x_g0 + x_g1) // 2
    pcx -= pcx % GRID
    shapes.append(Rect("poly", x_g0, -ENDCAP, x_g1, by0, "DL"))         # one gate poly over both strips
    bx0 = min(x_g0, pcx - CONT // 2 - PC_POLY_ENC_DIR)
    bx1 = max(x_g1, pcx + CONT // 2 + PC_POLY_ENC_DIR)
    shapes.append(Rect("poly", bx0, by0, bx1, by0 + BAR_H, "DL"))
    pc = Rect("pc", pcx - CONT // 2, by0 + PC_POLY_ENC, pcx + CONT // 2, by0 + PC_POLY_ENC + CONT, "DL")
    shapes.append(pc)
    li = Rect("locali", pc.x0 - LI_ENC_DIR, pc.y0, pc.x1 + LI_ENC_DIR, pc.y1, "DL")
    shapes.append(li)
    pins.append(Pin("DL", [("li", (li.x0, li.y0, li.x1, li.y1))], "pcDL"))
    return shapes, pins, devs, x_end


def fold(w, f):
    """Finger width of a device of width w (nm) split into f fingers, on the 5 nm grid; None below the minimum."""
    wf = int(round(w / f / GRID)) * GRID
    return wf if wf >= W_MIN else None


def regions(drain, f, start, source="VGND"):
    """Source/drain nets of one device with f fingers, starting with 'start'."""
    other = {source: drain, drain: source}
    seq = [start]
    for _ in range(f):
        seq.append(other[seq[-1]])
    return seq


def join(a, b):
    """Two region lists that share the region where they meet."""
    assert a[-1] == b[0], (a, b)
    return a + b[1:]


def d_block(variant, w, l):
    """The two dividers (drains X and Y, gates DL): 'line<f>' puts both in one strip with f fingers each and a shared
    ground; 'stack' puts one strip above the other under one gate poly."""
    if variant == "stack":
        s, p, d, _ = dstack(w, l)
        return Block("D", s, p, d)
    f = int(variant[4:])
    wf = fold(w, f)
    if wf is None:
        return None
    sd = join(regions("X", f, "X" if f % 2 else "VGND"), regions("Y", f, "VGND"))
    gates = [("DL", l, "nfet")] * (2 * f)
    grounds = [j for j, n in enumerate(sd) if n == "VGND"]
    mid = min(grounds, key=lambda j: abs(j - len(sd) // 2))
    s, p, d, _ = strip(sd, gates, wf, [(list(range(2 * f)), ("sd", mid))])
    return Block("D", s, p, d)


def n_block(f, w, l):
    """The inverter nMOS (drain Z, gate Y) with f fingers, ground first."""
    wf = fold(w, f)
    if wf is None:
        return None
    sd = regions("Z", f, "VGND")
    s, p, d, _ = strip(sd, [("Y", l, "nfet")] * f, wf, [(list(range(f)), ("sd", 0))])
    return Block("N", s, p, d)


def p_block(f, w, l):
    """The two pull-downs (drains at ML, gates X and Z) with f fingers each, ground at both ends."""
    wf = fold(w, f)
    if wf is None:
        return None
    if f % 2:
        sd = join(regions("ML", f, "VGND"), regions("ML", f, "ML"))
    else:
        sd = join(regions("ML", f, "VGND"), regions("ML", f, "VGND"))
    gates = [("X", l, "nfetlvt")] * f + [("Z", l, "nfetlvt")] * f
    if f == 1:
        bars = [([0], ("sd", 0)), ([1], ("sd", 2))]
    else:
        bars = [(list(range(f)), ("sd", 1)), (list(range(f, 2 * f)), ("sd", 2 * f - 1))]
    s, p, d, _ = strip(sd, gates, wf, bars)
    return Block("P", s, p, d)


def pmos_block(f, w, l, tab_x=None):
    """The inverter pMOS (drain Z, gate Y, source VPWR) with f fingers; its gate contact lies below the diffusion,
    on a narrow tab at tab_x (local x, single finger) or on a bar joining the fingers."""
    wf = fold(w, f)
    if wf is None:
        return None
    sd = regions("Z", f, "VPWR", source="VPWR")
    if f == 1 and tab_x is not None:
        bars = [([0], ("tab", tab_x))]
    elif f == 1:
        bars = [([0], ("gate", 0))]
    else:
        vp = [j for j, n in enumerate(sd) if n == "VPWR"]
        bars = [(list(range(f)), ("sd", vp[len(vp) // 2]))]
    s, p, d, _ = strip(sd, [("Y", l, "pfet")] * f, wf, bars, ndev="p")
    return Block("PM", s, p, d)
