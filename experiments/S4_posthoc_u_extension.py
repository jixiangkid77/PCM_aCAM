"""S4 post hoc (not part of the frozen S4 decision): how large must the uniformly upsized cell U be to reach 0.1 LSB?

The frozen U grid stops at k = 64, where U reaches 0.138 LSB with the input remap and 0.289 LSB with the supply
node, so U(0.1) has no solution there. This script evaluates the same S4 design-time cost model (CellModelLaws,
unchanged) for U at k = 64 (check against u_sweep.csv), 96, 128, 192 and 256, D 0.2 V, INV_S, both nodes, and
reports the smallest k that meets 0.1 LSB with the P0d guards. Beyond k = 32 the laws are not checked in the
system (K1 covers U at k = 12 and 32), so the result is an extrapolation of the laws.

    python experiments/S4_posthoc_u_extension.py --run results/S4_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
import S4_cell_system as s4  # noqa: E402

K_EXT = (64.0, 96.0, 128.0, 192.0, 256.0)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = Path(a.run) if Path(a.run).is_absolute() else ROOT / a.run
    cfg, cfg4, cfg5, e3b, p0cfg, _ = s4.load_cfgs()
    guard = cfg["cell_model"]["guards"]
    out = s4.make_run_dir(ROOT / "results", "S4_posthoc_uext", False)
    log = s4.make_logger(out / "run.log")
    m = s4.CellModelLaws(cfg4, e3b, p0cfg, log)
    frozen = {(float(r["k"]), r["node"]): r for r in csv.DictReader(open(run / "u_sweep.csv", encoding="utf-8"))}
    rows = []
    for k in K_EXT:
        geo = s4.p0.pd_size(k)
        for node in s4.NODES2:
            ev = m.evaluate(node, 0.2, k, "INV_S", geo, geo)
            r = {"k": k, "node": node, "w_um": geo[0], "l_um": geo[1], "feasible": ev is not None}
            if ev is not None:
                r.update({q: ev[q] for q in ("e_lo", "e_up", "res_rms", "e_up_tot", "e_cell", "area_um2", "energy_fJ")})
                r["meets_0p1"] = bool(ev["e_cell"] <= guard[node] * 0.1)
                if (k, node) in frozen:
                    r["frozen_e_cell"] = float(frozen[(k, node)]["e_cell"])
            rows.append(r)
            log(f"U k {k:g} {node}: " + (f"cell {r['e_cell']:.4f} LSB, {r['area_um2']:.2f} um2, {r['energy_fJ']:.0f} fJ"
                                         if ev is not None else "infeasible"))
    keys = sorted({k_ for r in rows for k_ in r}, key=lambda s: list(rows[0]).index(s) if s in rows[0] else 99)
    with open(out / "u_extension.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    first = next((r for r in rows if r.get("meets_0p1")), None)
    chk = [abs(r["e_cell"] - r["frozen_e_cell"]) for r in rows if "frozen_e_cell" in r]
    summary = {"note": "post hoc; laws extrapolated beyond the frozen U grid; not part of the frozen S4 criteria",
               "check_k64_max_abs_diff_lsb": max(chk) if chk else None,
               "smallest_k_meeting_0p1": first["k"] if first else None,
               "node": first["node"] if first else None,
               "area_um2": first["area_um2"] if first else None,
               "energy_fJ": first["energy_fJ"] if first else None,
               "code_sha256": s4.sha256_file(Path(__file__).resolve()),
               "s4_code_sha256": s4.sha256_file(ROOT / "experiments" / "S4_cell_system.py")}
    s4.write_json(out / "summary.json", summary)
    log(json.dumps(summary))
    print(out.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
