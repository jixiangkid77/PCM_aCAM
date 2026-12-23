"""S4s after a run: checks of the stored layouts that go beyond the checks of that run.

Two independent reviews of the run S4s_20261205_2250 found three things its checks leave open:
1. LVS. The pass test looks for "Circuits match uniquely" in netgen's output, which netgen also prints when it reports
   property errors; and the W and L tolerance is relative (0.1 %), not 1 nm.
2. DRC. The abutment array was checked with the style drc(fast), which leaves out some rules of drc(full).
3. Generated layers. Magic makes NPC, NSDM, PSDM, LVTN and the contact cuts only when it writes GDS, and its deck does
   not check NPC, NSDM, PSDM and LVTN.

This script reads the stored layouts and reports of a run, changes no file of the run and makes no decision. Per cell:
- LVS: the stored report ends with "Circuits match uniquely." and has no property error, and the extracted devices
  (model, W, L) equal the reference devices one for one;
- DRC: magic's drc(full) on the abutment array (the tap array was checked with drc(full) in the run);
- generated layers and cuts: sky130_layout.derived on both arrays, in hierarchical and in flattened GDS.

Usage (from the repository root):
    python3 experiments/S4s_posthoc_checks.py --run results/S4s_20261205_2250 [--work DIR] [--jobs 2]
Writes <run>/posthoc_checks/: checks.json, checks.log, run_info.json.
"""
import argparse
import json
import os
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


def spice_devices(text: str):
    """(model, W nm, L nm) of every subcircuit instance of a netlist; continuation lines joined."""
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
        nm = lambda v: int(round(float(v.rstrip("u")) / 1000))  # noqa: E731  (both netlists write 420000u for 0.42 um)
        devs.append((model, nm(par["w"]), nm(par["l"])))
    return sorted(devs)


def lvs_check(cdir: Path, name: str) -> dict:
    rep = (cdir / "lvs_report.txt").read_text()
    last = [ln.strip() for ln in rep.splitlines() if ln.strip()][-1]
    ext = spice_devices((cdir / f"{name}.spice").read_text())
    ref = spice_devices((cdir / f"{name}_ref.spice").read_text())
    return {"last_line": last, "property_error": "property error" in rep.lower(),
            "strict_pass": last == "Circuits match uniquely." and "property error" not in rep.lower(),
            "devices": len(ext), "devices_equal": ext == ref}


def cell_job(args):
    name, cdir, work = args
    os.environ["OMP_NUM_THREADS"] = "1"
    t0 = time.time()
    cdir, wd = Path(cdir), Path(work) / name
    if wd.exists():
        shutil.rmtree(wd)
    wd.mkdir(parents=True)
    for f in (f"{name}.mag", f"{name}_tap.mag", f"{name}_arr.mag", f"{name}_tarr.mag"):
        shutil.copy(cdir / f, wd / f)
    rec = {"lvs": lvs_check(cdir, name)}
    n, errs, _ = magic_io.run_drc(TECH, wd, f"{name}_arr", style="full")
    rec["drc_abut_full"] = n
    rec["drc_abut_full_messages"] = sorted({e[1] for e in errs})
    n_der, res = derived.check_arrays(TECH, wd, [f"{name}_arr", f"{name}_tarr"])
    rec["derived_findings"] = n_der
    rec["derived"] = res
    rec["seconds"] = round(time.time() - t0, 1)
    return name, rec


def found(rec: dict) -> dict:
    return {k: sorted(v["findings"]) for k, v in rec["derived"].items() if v["findings"]}


def min_distance(rec: dict) -> dict:
    """Smallest distance found per rule over all GDS of a cell (findings that are distances)."""
    out = {}
    for x in rec["derived"].values():
        for k, v in x["findings"].items():
            if len(v[0]) == 5:
                out[k] = min(out.get(k, 1e9), min(i[-1] for i in v))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--work", default=None)
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    run = ROOT / a.run
    out = run / "posthoc_checks"
    if out.exists():
        print(f"{out} exists; refusing to overwrite")
        return 2
    out.mkdir()
    work = Path(a.work) if a.work else Path(tempfile.mkdtemp(prefix="S4s_posthoc_"))
    work.mkdir(parents=True, exist_ok=True)
    log = make_logger(out / "checks.log")
    me = Path(__file__).resolve()
    files = [me, TECH] + sorted((ROOT / "src" / "pcm_acam" / "sky130_layout").glob("*.py"))
    info = {"script": str(me.relative_to(ROOT)), "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "klayout": getattr(kdb, "__version__", None),
            "sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in files}, "work_dir_name": work.name}
    write_json(out / "run_info.json", info)
    cells = sorted(p for p in (run / "cells").iterdir() if p.is_dir())
    log(f"{len(cells)} cells of {a.run}, {a.jobs} jobs, work directory {work.name}")
    recs = {}
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for name, rec in ex.map(cell_job, [(p.name, str(p), str(work)) for p in cells]):
            recs[name] = rec
            log(f"{name}: LVS strict {rec['lvs']['strict_pass']}, devices equal {rec['lvs']['devices_equal']}; "
                f"DRC abutment drc(full) {rec['drc_abut_full']}; generated layers {found(rec)} ({rec['seconds']} s)")
    summary = {
        "cells": len(recs),
        "lvs_strict_fail": [n for n, r in recs.items() if not r["lvs"]["strict_pass"]],
        "lvs_devices_differ": [n for n, r in recs.items() if not r["lvs"]["devices_equal"]],
        "drc_abut_full_errors": {n: r["drc_abut_full"] for n, r in recs.items() if r["drc_abut_full"]},
        "derived_findings": {n: found(r) for n, r in recs.items() if r["derived_findings"]},
        "derived_min_distance_um": {n: min_distance(r) for n, r in recs.items() if r["derived_findings"]},
    }
    write_json(out / "checks.json", {"rules": derived.RULES, "summary": summary, "cells": recs})
    log(f"summary: {json.dumps(summary)}")
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    write_json(out / "run_info.json", info)
    return 0


if __name__ == "__main__":
    sys.exit(main())
