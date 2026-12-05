"""Magic and netgen runs for the cell layouts: paint, DRC in a mirrored array with tap columns, extraction, LVS."""
import os
import re
import subprocess
from pathlib import Path

from .geom import Rect

PAINT_ORDER = ["pwell", "nwell", "ndiff", "pdiff", "psd", "nsd", "nfet", "nfetlvt", "pfet", "poly", "ndc", "pdc", "pc",
               "psc", "nsc", "locali", "mcon", "metal1", "via1", "metal2", "metal3"]
PORTS = ["DL", "ML", "VGND", "VPWR", "VPB", "VNB", "X", "Y", "SLLO", "SLHI"]
SPICE_DEV = {"nfet": "sky130_fd_pr__nfet_01v8", "nfetlvt": "sky130_fd_pr__nfet_01v8_lvt",
             "pfet": "sky130_fd_pr__pfet_01v8"}
TAP_W = 700


def run_magic(tech, workdir, script, timeout=600):
    p = subprocess.run(["magic", "-dnull", "-noconsole", "-T", str(tech), script], cwd=workdir,
                       capture_output=True, text=True, timeout=timeout,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    return p.returncode, p.stdout + p.stderr


def paint_lines(shapes):
    out = []
    for layer in PAINT_ORDER:
        for s in shapes:
            if s.layer == layer:
                for v in (s.x0, s.y0, s.x1, s.y1):
                    assert v % 5 == 0, s
                out.append(f"r {layer} {s.x0 // 5} {s.y0 // 5} {s.x1 // 5} {s.y1 // 5}")
    unknown = {s.layer for s in shapes} - set(PAINT_ORDER)
    assert not unknown, unknown
    return out


def label_lines(labels):
    """labels: (text, magic layer, rect, port)"""
    out = []
    for text, layer, (x0, y0, x1, y1), port in labels:
        cx, cy = (x0 + x1) // 10, (y0 + y1) // 10
        out.append(f"box {cx - 1} {cy - 1} {cx + 1} {cy + 1}")
        out.append(f"label {text} c {layer}")
        if port:
            out.append(f"port make")
    return out


def write_cell(tech, workdir, name, shapes, labels):
    workdir = Path(workdir)
    for stale in (workdir / f"{name}.mag", workdir / f"{name}.ext", workdir / f"{name}.spice"):
        if stale.exists():
            stale.unlink()                         # never paint over an earlier version of the cell
    lines = ["drc off", "snap internal", "scalegrid 1 2", f"load {name}",
             "proc r {l x0 y0 x1 y1} { box $x0 $y0 $x1 $y1; paint $l }"]
    lines += paint_lines(shapes) + label_lines(labels)
    lines += [f"save {name}", "quit -noprompt"]
    (workdir / f"paint_{name}.tcl").write_text("\n".join(lines) + "\n")
    rc, log = run_magic(tech, workdir, f"paint_{name}.tcl")
    if not (workdir / f"{name}.mag").exists():
        raise RuntimeError(f"magic did not save {name}: {log[-2000:]}")
    return log


def tap_shapes(h, nwell_y0, y_ml, sl_rects):
    """A tap column cell of width TAP_W: substrate tap on the ground rail, n-well tap under the supply rail."""
    w, cx = TAP_W, TAP_W // 2
    s = [Rect("metal1", 0, -150, w, 150, "VGND"), Rect("metal1", 0, h - 150, w, h + 150, "VPWR"),
         Rect("metal1", 0, y_ml - 70, w, y_ml + 70, "ML"),
         Rect("pwell", 0, 0, w, nwell_y0, "VNB"), Rect("nwell", 0, nwell_y0, w, h, "VPB"),
         Rect("psd", cx - 125, -205, cx + 125, 205, "VGND"), Rect("psc", cx - 85, -85, cx + 85, 85, "VGND"),
         Rect("locali", cx - 85, -165, cx + 85, 165, "VGND"), Rect("mcon", cx - 85, -85, cx + 85, 85, "VGND"),
         Rect("metal1", cx - 145, -145, cx + 145, 145, "VGND"),
         Rect("nsd", cx - 125, h - 590, cx + 125, h - 180, "VPWR"),
         Rect("nsc", cx - 85, h - 470, cx + 85, h - 300, "VPWR"),
         Rect("locali", cx - 85, h - 550, cx + 85, h + 85, "VPWR"),
         Rect("mcon", cx - 85, h - 85, cx + 85, h + 85, "VPWR"),
         Rect("metal1", cx - 145, h - 145, cx + 145, h + 145, "VPWR")]
    for r in sl_rects:
        s.append(Rect("metal3", 0, r.y0, w, r.y1, r.net))
    return s


def mag_bbox(shapes):
    return (min(s.x0 for s in shapes) // 5, min(s.y0 for s in shapes) // 5,
            max(s.x1 for s in shapes) // 5, max(s.y1 for s in shapes) // 5)


def write_array(workdir, name, cell, cell_w, cell_h, cell_bb, tap, tap_bb, taps_between=False):
    """Four rows (normal, mirrored about the supply rail, normal, mirrored), so that both outer edges are ground
    rails and both rail interfaces are inside. Columns: tap, cell, cell, tap (abutment) or tap, cell, tap, cell, tap
    (every cell next to a tap column, for the tap and latch-up rules)."""
    w5, h5, t5 = cell_w // 5, cell_h // 5, TAP_W // 5
    if taps_between:
        cols = [(tap, tap_bb, 0), (cell, cell_bb, t5), (tap, tap_bb, t5 + w5), (cell, cell_bb, 2 * t5 + w5),
                (tap, tap_bb, 2 * t5 + 2 * w5)]
    else:
        cols = [(tap, tap_bb, 0), (cell, cell_bb, t5), (cell, cell_bb, t5 + w5), (tap, tap_bb, t5 + 2 * w5)]
    rows = [(1, 0), (-1, 2 * h5), (1, 2 * h5), (-1, 4 * h5)]
    lines = ["magic", "tech sky130A", "magscale 1 2", "timestamp 0"]
    k = 0
    for (e, f) in rows:
        for (cname, bb, c) in cols:
            lines += [f"use {cname} i{k}", "timestamp 0", f"transform 1 0 {c} 0 {e} {f}",
                      f"box {bb[0]} {bb[1]} {bb[2]} {bb[3]}"]
            k += 1
    lines += ["<< properties >>", "<< end >>"]
    Path(workdir, f"{name}.mag").write_text("\n".join(lines) + "\n")


DRC_SCRIPT = """drc off
snap internal
scalegrid 1 2
load {array}
select top cell
expand
flatten {flat}
load {flat}
drc style drc({style})
drc on
drc check
drc catchup
select top cell
set e [drc listall why]
set n 0
foreach {{msg boxes}} $e {{ incr n [llength $boxes]; puts "DRCERR [llength $boxes] :: $msg :: [lindex $boxes 0]" }}
puts "DRCTOTAL $n"
quit -noprompt
"""


def run_drc(tech, workdir, array, style="full"):
    flat = array + "_flat"
    Path(workdir, f"drc_{array}.tcl").write_text(DRC_SCRIPT.format(array=array, flat=flat, style=style))
    rc, log = run_magic(tech, workdir, f"drc_{array}.tcl", timeout=1800)
    Path(workdir, f"drc_{array}.log").write_text(log)
    m = re.search(r"DRCTOTAL (\d+)", log)
    if not m:
        raise RuntimeError("DRC did not finish: " + log[-3000:])
    errs = re.findall(r"DRCERR (\d+) :: (.*?) :: (.*)", log)
    return int(m.group(1)), [(int(a), b, c) for a, b, c in errs], log


EXT_SCRIPT = """drc off
snap internal
scalegrid 1 2
load {name}
select top cell
extract no all
extract do local
extract all
ext2spice lvs
ext2spice -o {name}.spice
quit -noprompt
"""


def run_extract(tech, workdir, name):
    Path(workdir, "ext.tcl").write_text(EXT_SCRIPT.format(name=name))
    rc, log = run_magic(tech, workdir, "ext.tcl")
    Path(workdir, "ext.log").write_text(log)
    sp = Path(workdir, f"{name}.spice")
    if not sp.exists():
        raise RuntimeError("extraction failed: " + log[-2000:])
    return sp.read_text(), log


def reference_netlist(name, devices):
    """One instance per drawn finger, terminals (drain, gate, source, bulk)."""
    lines = [f".subckt {name} " + " ".join(PORTS)]
    for k, d in enumerate(devices):
        s, dr = d["s"], d["d"]
        if dr in ("VGND", "VPWR"):
            s, dr = dr, s
        bulk = "VPB" if d["type"] == "pfet" else "VNB"
        lines.append(f"XM{k} {dr} {d['g']} {s} {bulk} {SPICE_DEV[d['type']]} w={d['w'] * 1000}u l={d['l'] * 1000}u")
    lines.append(".ends")
    return "\n".join(lines) + "\n"


NETGEN_SETUP = """# LVS setup for the 6T2M cell: the three MOSFET subcircuits are leaf devices whose source and drain may be
# swapped; width and length must agree within netgen's tolerance, which is relative (0.1 %). The exact sizes are
# compared outside netgen (devices_equal).
set cells1 [cells list -all -circuit1]
set cells2 [cells list -all -circuit2]
foreach dev {sky130_fd_pr__nfet_01v8 sky130_fd_pr__nfet_01v8_lvt sky130_fd_pr__pfet_01v8} {
    foreach {c cells} [list -circuit1 $cells1 -circuit2 $cells2] {
        if {[lsearch $cells $dev] >= 0} {
            permute "$c $dev" 1 3
            property "$c $dev" tolerance {w 0.001} {l 0.001}
            property "$c $dev" parallel disable
        }
    }
}
"""


def run_lvs(workdir, name, layout_sp, ref_sp):
    Path(workdir, "lvs_setup.tcl").write_text(NETGEN_SETUP)
    out = Path(workdir, "lvs_report.txt")
    p = subprocess.run(["netgen-lvs", "-batch", "lvs", f"{layout_sp} {name}", f"{ref_sp} {name}", "lvs_setup.tcl",
                        str(out)], cwd=workdir, capture_output=True, text=True, timeout=600)
    log = p.stdout + p.stderr
    rep = out.read_text() if out.exists() else ""
    return lvs_pass(rep), log, rep


def lvs_pass(rep):
    """A unique match without property errors and without repaired pin lists: netgen's report ends with "Circuits match
    uniquely.", reports no property error (netgen prints the match line also when it finds property errors) and says
    "Cell pin lists are equivalent." (netgen also matches after it has altered the pin lists)."""
    lines = [ln.strip() for ln in rep.splitlines() if ln.strip()]
    return (bool(lines) and lines[-1] == "Circuits match uniquely." and "property error" not in rep.lower()
            and "Cell pin lists are equivalent." in rep)


def spice_devices(text):
    """(model, W nm, L nm) of every subcircuit instance of a netlist, sorted; continuation lines joined. Both the
    extracted and the reference netlist write sizes as 420000u for 0.42 um."""
    lines = []
    for ln in text.splitlines():
        if ln.startswith("+") and lines:
            lines[-1] += " " + ln[1:]
        else:
            lines.append(ln)
    devs = []
    for ln in lines:
        if not ln.upper().startswith("X"):
            continue
        tok = ln.split()
        model = next(t for t in tok[1:] if t.startswith("sky130_fd_pr__"))
        par = dict(t.split("=", 1) for t in tok if "=" in t)
        devs.append((model, int(round(float(par["w"].rstrip("u")) / 1000)),
                     int(round(float(par["l"].rstrip("u")) / 1000))))
    return sorted(devs)
