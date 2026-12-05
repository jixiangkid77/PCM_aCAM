"""S4s after the run of record: two checks of the stored layouts that the checks of the run leave open.

The review of amendment 3 found:
1. Pins. netgen 1.5.133 prints "Cell pin lists are equivalent." also when it pairs pins of different names through
   the topology of their nets; the rows of its pin table are then marked "**Mismatch**" and the report still ends with
   "Circuits match uniquely.". A layout whose X and Y labels sat on each other's nets would pass the LVS test of the
   run, and the comparison of the extracted devices (model, W, L) cannot see connectivity.
2. Contact cuts. magic draws the contact cuts (licon, mcon, via) inside each drawn contact area when it writes GDS,
   and writes none, without a warning, where an area cannot hold one. The DRC, the extraction and LVS work on the
   drawn contact areas, so such an open would pass them; derived.py covers it only for source/drain regions and taps
   (licon.16).

Per stored layout (cells/<name>/ and cells/<name>/S2/):
- pins: every row of the pin table of the stored LVS report pairs a pin with the pin of the same name, and the report
  contains neither "**Mismatch**" nor "(no matching pin)" nor "altered to match";
- cuts: magic writes the GDS of both arrays, hierarchical and flattened, from copies of the stored .mag files. Every
  connected drawn contact area of an array (read from the .mag files and placed with the array's transforms) must
  contain at least one whole cut of its layer, and every cut must lie inside a contact area of its layer.

Two controls run first, on copies of the first layout, and must fail where the checks above must catch an error:
- pins: the extracted netlist with X and Y swapped (each name on the other's net) goes through netgen with the setup
  of the run; the LVS test of the run accepts it, the pin check must not;
- cuts: one drawn mcon area (viali) of the cell is cut down to 0.15 x 0.15 um, which cannot hold a 0.17 um cut; the
  cut check must report areas without a cut in both GDS of the abutment array.

This script changes no file of the run except the folder it writes and makes no decision.

Usage (from the repository root):
    python3 experiments/S4s_posthoc_pins_cuts.py --run results/S4s_20261206_0117 [--work DIR] [--jobs 2]
Writes <run>/posthoc_pins_cuts/: checks.json, checks.log, run_info.json.
"""
import argparse
import json
import os
import re
import shutil
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import klayout.db as kdb

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pcm_acam.io_utils import environment_info, make_logger, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.sky130_layout import derived, magic_io  # noqa: E402

CFG = json.loads((ROOT / "experiments" / "S4s_config.json").read_text())
TECH = ROOT / CFG["tools"]["tech"]

MAG_NM = 5  # magscale 1 2: one unit of a .mag file is 5 nm
# Drawn contact types of these layouts and the cut layer magic writes for each
CUT_LAYER = {"ndiffc": "licon", "pdiffc": "licon", "polycont": "licon", "nsubdiffcont": "licon",
             "psubdiffcont": "licon", "viali": "mcon", "via1": "via"}
OTHER_TYPES = {"nwell", "pwell", "ndiff", "pdiff", "nsubdiff", "psubdiff", "nmos", "pmos", "nmoslvt", "poly", "locali",
               "metal1", "metal2", "metal3"}
SECTIONS = {"labels", "properties", "end"}


# ---------------------------------------------------------------------------------------------------- pins
def pin_rows(rep: str):
    """Rows (left, right) of every pin table ("Subcircuit pins:") of a netgen report."""
    rows, lines, i = [], rep.splitlines(), 0
    while i < len(lines):
        if lines[i].strip() == "Subcircuit pins:":
            i += 3  # header line and the line of dashes
            while i < len(lines) and not lines[i].startswith("-----"):
                if "|" in lines[i]:
                    left, right = lines[i].split("|", 1)
                    rows.append((left.strip(), right.strip()))
                i += 1
        i += 1
    return rows


def pin_check(cdir: Path) -> dict:
    rep = (cdir / "lvs_report.txt").read_text()
    rows = pin_rows(rep)
    differ = [r for r in rows if r[0] != r[1]]
    flags = {s: s in rep for s in ("**Mismatch**", "(no matching pin)", "altered to match")}
    return {"pin_rows": len(rows), "rows_with_different_names": differ, "flags": flags,
            "pass": bool(rows) and not differ and not any(flags.values())}


# ---------------------------------------------------------------------------------------------------- cuts
def mag_contacts(path: Path):
    """(cut layer, box in nm) of every drawn contact rectangle of a .mag file. Unknown layer types stop the script."""
    out, cur = [], None
    for ln in path.read_text().splitlines():
        m = re.match(r"<< (\S+) >>", ln)
        if m:
            cur = m.group(1)
            if cur not in CUT_LAYER and cur not in OTHER_TYPES and cur not in SECTIONS:
                raise RuntimeError(f"{path.name}: unknown layer type {cur}")
            continue
        if ln.startswith("rect ") and cur in CUT_LAYER:
            x1, y1, x2, y2 = (int(v) * MAG_NM for v in ln.split()[1:5])
            out.append((CUT_LAYER[cur], (x1, y1, x2, y2)))
    return out


def mag_uses(path: Path):
    """(cell, transform (a, b, c, d, e, f) with c and f in nm) of every instance of an array .mag file: magic maps
    (x, y) to (a x + b y + c, d x + e y + f)."""
    out, cell = [], None
    for ln in path.read_text().splitlines():
        if ln.startswith("use "):
            cell = ln.split()[1]
        elif ln.startswith("transform ") and cell:
            a, b, c, d, e, f = (int(v) for v in ln.split()[1:7])
            out.append((cell, (a, b, c * MAG_NM, d, e, f * MAG_NM)))
            cell = None
    return out


def place(box, t):
    a, b, c, d, e, f = t
    pts = [(a * x + b * y + c, d * x + e * y + f) for x in (box[0], box[2]) for y in (box[1], box[3])]
    return min(p[0] for p in pts), min(p[1] for p in pts), max(p[0] for p in pts), max(p[1] for p in pts)


def cut_check(wd: Path, array: str, gds: Path) -> dict:
    ly = kdb.Layout()
    ly.read(str(gds))
    top = ly.top_cell()
    to_dbu = lambda v: int(round(v * 0.001 / ly.dbu))  # noqa: E731  nm to database units
    areas = {k: kdb.Region() for k in ("licon", "mcon", "via")}
    for cell, t in mag_uses(wd / f"{array}.mag"):
        for layer, box in mag_contacts(wd / f"{cell}.mag"):
            areas[layer].insert(kdb.Box(*[to_dbu(v) for v in place(box, t)]))
    res = {}
    for layer, reg in areas.items():
        reg = reg.merged(True, 0)  # areas that touch only at a corner stay separate
        li = ly.find_layer(*derived.LAYERS[layer])
        cuts = kdb.Region(top.begin_shapes_rec(li)) if li is not None else kdb.Region()
        cuts.merged_semantics = False
        missing = reg.not_covering(cuts)
        stray = cuts.not_inside(reg)
        res[layer] = {"areas": reg.count(), "cuts": cuts.count(),
                      "areas_without_cut": [[round(v * ly.dbu, 4) for v in (b.left, b.bottom, b.right, b.top)]
                                            for b in (p.bbox() for p in missing.each())],
                      "cuts_outside_areas": stray.count()}
    return res


def cuts_pass(res: dict) -> bool:
    """Every array has contact areas of each layer, every area holds a cut and every cut lies in an area."""
    return all(v["areas"] > 0 and not v["areas_without_cut"] and v["cuts_outside_areas"] == 0
               for x in res.values() for v in x.values())


# ---------------------------------------------------------------------------------------------------- controls
def swap_xy(text: str) -> str:
    """The netlist with the net names X and Y exchanged everywhere."""
    return re.sub(r"(?<![\w.])(X|Y)(?![\w.])", lambda m: "Y" if m.group(1) == "X" else "X", text)


def controls(name: str, cdir: Path, work: Path) -> dict:
    out = {}
    wd = work / "control_pins"
    wd.mkdir(parents=True)
    (wd / "lay.spice").write_text(swap_xy((cdir / f"{name}.spice").read_text()))
    shutil.copy(cdir / f"{name}_ref.spice", wd / "ref.spice")
    run_pass, _, _ = magic_io.run_lvs(wd, name, "lay.spice", "ref.spice")
    pins = pin_check(wd)
    out["pins"] = {"layout": f"{name} with X and Y swapped", "lvs_test_of_the_run": run_pass,
                   "pin_check": pins["pass"], "rows_with_different_names": pins["rows_with_different_names"],
                   "control_pass": not pins["pass"]}
    wd = work / "control_cuts"
    wd.mkdir(parents=True)
    for f in (f"{name}_tap.mag", f"{name}_arr.mag", f"{name}_tarr.mag"):
        shutil.copy(cdir / f, wd / f)
    lines, cur, done = (cdir / f"{name}.mag").read_text().splitlines(), None, None
    for i, ln in enumerate(lines):
        m = re.match(r"<< (\S+) >>", ln)
        if m:
            cur = m.group(1)
        elif ln.startswith("rect ") and cur == "viali" and done is None:
            x1, y1 = (int(v) for v in ln.split()[1:3])
            lines[i] = f"rect {x1} {y1} {x1 + 30} {y1 + 30}"
            done = [x1 * MAG_NM, y1 * MAG_NM, (x1 + 30) * MAG_NM, (y1 + 30) * MAG_NM]
    (wd / f"{name}.mag").write_text("\n".join(lines) + "\n")
    res = {}
    for flat in (False, True):
        gds = derived.write_gds(TECH, wd, f"{name}_arr", flat)
        res[f"{name}_arr:{'flat' if flat else 'hier'}"] = cut_check(wd, f"{name}_arr", gds)
    out["cuts"] = {"layout": f"{name} with the viali rectangle at {done} nm cut to 150 x 150 nm",
                   "areas_without_cut": {k: len(v["mcon"]["areas_without_cut"]) for k, v in res.items()},
                   "control_pass": bool(done) and all(v["mcon"]["areas_without_cut"] for v in res.values())}
    return out


# ---------------------------------------------------------------------------------------------------- jobs
def layout_job(args):
    label, name, cdir, work = args
    os.environ["OMP_NUM_THREADS"] = "1"
    t0 = time.time()
    cdir, wd = Path(cdir), Path(work) / label.replace("/", "_")
    if wd.exists():
        shutil.rmtree(wd)
    wd.mkdir(parents=True)
    for f in (f"{name}.mag", f"{name}_tap.mag", f"{name}_arr.mag", f"{name}_tarr.mag"):
        shutil.copy(cdir / f, wd / f)
    rec = {"pins": pin_check(cdir), "cuts": {}}
    for array in (f"{name}_arr", f"{name}_tarr"):
        for flat in (False, True):
            gds = derived.write_gds(TECH, wd, array, flat)
            rec["cuts"][f"{array}:{'flat' if flat else 'hier'}"] = cut_check(wd, array, gds)
    rec["cuts_pass"] = cuts_pass(rec["cuts"])
    rec["seconds"] = round(time.time() - t0, 1)
    return label, rec


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--work", default=None)
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    run = ROOT / a.run
    out = run / "posthoc_pins_cuts"
    if out.exists():
        print(f"{out} exists; refusing to overwrite")
        return 2
    out.mkdir()
    work = Path(a.work) if a.work else Path(tempfile.mkdtemp(prefix="S4s_pins_cuts_"))
    work.mkdir(parents=True, exist_ok=True)
    log = make_logger(out / "checks.log")
    me = Path(__file__).resolve()
    files = [me, TECH, ROOT / "src" / "pcm_acam" / "sky130_layout" / "derived.py",
             ROOT / "src" / "pcm_acam" / "sky130_layout" / "magic_io.py"]
    info = {"script": str(me.relative_to(ROOT)), "run": a.run, "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "klayout": getattr(kdb, "__version__", None),
            "sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in files}, "work_dir_name": work.name}
    write_json(out / "run_info.json", info)

    first = sorted(p for p in (run / "cells").iterdir() if p.is_dir())[0]
    ctl = controls(first.name, first, work)
    log(f"control pins: {ctl['pins']['layout']}: LVS test of the run {ctl['pins']['lvs_test_of_the_run']}, pin check "
        f"{ctl['pins']['pin_check']} {ctl['pins']['rows_with_different_names']} -> "
        f"{'ok' if ctl['pins']['control_pass'] else 'FAILED'}")
    log(f"control cuts: {ctl['cuts']['layout']}: areas without cut {ctl['cuts']['areas_without_cut']} -> "
        f"{'ok' if ctl['cuts']['control_pass'] else 'FAILED'}")
    jobs = []
    for cdir in sorted(p for p in (run / "cells").iterdir() if p.is_dir()):
        jobs.append((cdir.name, cdir.name, str(cdir), str(work)))
        if (cdir / "S2").is_dir():
            jobs.append((f"{cdir.name}/S2", cdir.name, str(cdir / "S2"), str(work)))
    log(f"{len(jobs)} layouts, {a.jobs} jobs")
    res = {}
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for label, rec in ex.map(layout_job, jobs):
            res[label] = rec
            cuts = {k: {kk: (v["areas"], v["cuts"], len(v["areas_without_cut"]), v["cuts_outside_areas"])
                        for kk, v in x.items()} for k, x in rec["cuts"].items()}
            log(f"{label}: pins {'ok' if rec['pins']['pass'] else 'FAILED'} ({rec['pins']['pin_rows']} rows); "
                f"cuts {'ok' if rec['cuts_pass'] else 'FAILED'} (areas, cuts, areas without cut, cuts outside) "
                f"{json.dumps(cuts)} ({rec['seconds']} s)")
    summary = {"layouts": len(res), "pins_pass": sum(r["pins"]["pass"] for r in res.values()),
               "cuts_pass": sum(r["cuts_pass"] for r in res.values()),
               "pins_failed": sorted(k for k, r in res.items() if not r["pins"]["pass"]),
               "cuts_failed": sorted(k for k, r in res.items() if not r["cuts_pass"]),
               "gds_checked": sum(len(r["cuts"]) for r in res.values()),
               "controls_pass": ctl["pins"]["control_pass"] and ctl["cuts"]["control_pass"]}
    write_json(out / "checks.json", {"summary": summary, "controls": ctl, "layouts": res})
    log(f"controls {'pass' if summary['controls_pass'] else 'FAILED'}; "
        f"pins: {summary['pins_pass']} of {summary['layouts']} pass; cuts: {summary['cuts_pass']} of "
        f"{summary['layouts']} pass ({summary['gds_checked']} GDS); failed: {summary['pins_failed']} "
        f"{summary['cuts_failed']}")
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(out / "run_info.json", info)
    return 0


if __name__ == "__main__":
    sys.exit(main())
