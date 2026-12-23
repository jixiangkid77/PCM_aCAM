"""S4 post hoc (not part of the frozen S4 decision): static supply current of the upper-branch inverter.

The S4 energy model (taken from P0) counts the static current of the divider branches and the data-line charge,
but not the current that the upper-branch inverter draws from its 1.8 V supply while its input (the divider node
Y) sits between the two rails. In the 6T2M cell Y never reaches 1.8 V: it stays between 0 and V_SL_hi =
V_Y*,nom + D, so the inverter conducts statically for part of every search. The co-design replaced the E4
inverter INV_S (nMOS 2/0.15, pMOS 0.42/4) with the minimum-size INV_M (0.42/0.15 both), whose pMOS is about
27 times stronger. This script measures I_DD(Y) of both inverters (nominal devices, tt, 27 C, unloaded output, as
in the E3b transfer netlist) and converts it into energy per search (I_DD x 1.8 V x 331.1 ns) at Y = V_Y*,nom
(the switching point) and at Y = V_SL_hi (an input far inside the bound), for the S4 cells.

    python experiments/S4_posthoc_inverter_current.py --run results/S4_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pcm_acam.io_utils import make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import run_netlist  # noqa: E402

VDD = 1.8
T_SENSE = 331.1e-9


def idd_curve(lib: Path, inv: dict, y_stop: float = 1.4, step: float = 0.001):
    net = ["* inverter supply current", f'.include "{lib.resolve()}"', f"vdd vdd 0 {VDD}", "vy y 0 0",
           f"xp z y vdd vdd sky130_fd_pr__{inv['p_dev']} w={inv['wp']:.6g} l={inv['lp']:.6g}",
           f"xn z y 0 0 sky130_fd_pr__{inv['n_dev']} w={inv['wn']:.6g} l={inv['ln']:.6g}",
           f".dc vy 0 {y_stop} {step}", ".end"]
    vec = run_netlist("\n".join(net) + "\n")
    return vec["v(y)"], -vec["i(vdd)"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    run = Path(a.run) if Path(a.run).is_absolute() else ROOT / a.run
    cfg4 = json.loads((ROOT / "experiments" / "E4_config.json").read_text())
    e3b = json.loads((ROOT / "experiments" / "E3b_config.json").read_text())
    lib = ROOT / cfg4["models"]["lib"]
    invs = e3b["circuit"]["inverters"]
    cells = json.loads((run / "cells.json").read_text())["cells"]
    out = make_run_dir(ROOT / "results", "S4_posthoc_inv", False)
    curves = {}
    for name in ("INV_S", "INV_M"):
        y, i = idd_curve(lib, invs[name])
        curves[name] = (y, i)
    with open(out / "idd_curves.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["y_v", "idd_INV_S_uA", "idd_INV_M_uA"])
        for k in range(len(curves["INV_S"][0])):
            w.writerow([f"{curves['INV_S'][0][k]:.4f}", f"{curves['INV_S'][1][k] * 1e6:.6g}",
                        f"{curves['INV_M'][1][k] * 1e6:.6g}"])
    rows = []
    for c in cells:
        if c["id"] == "M_r030":
            continue
        inv = c["inv"]
        y, i = curves[inv]
        vy = c["v_sp"]["UINV"]
        vsl = vy + c["d_v"]
        at = lambda v: float(np.interp(v, y, i))     # noqa: E731
        node = c["node"] or "dac_remap"
        ev = c.get(f"eval_{node}", {})
        rows.append({"cell": c["id"], "inverter": inv, "d_v": c["d_v"], "v_y_star": vy, "v_sl_hi": vsl,
                     "idd_at_vy_star_uA": at(vy) * 1e6, "idd_at_vsl_hi_uA": at(vsl) * 1e6,
                     "e_inv_at_vy_star_fJ": at(vy) * VDD * T_SENSE * 1e15,
                     "e_inv_at_vsl_hi_fJ": at(vsl) * VDD * T_SENSE * 1e15,
                     "s4_energy_fJ": ev.get("energy_fJ")})
    with open(out / "inverter_energy.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    peak = {n: float(np.max(curves[n][1]) * 1e6) for n in curves}
    write_json(out / "summary.json", {"note": "post hoc; not part of the frozen S4 criteria",
                                      "peak_idd_uA": peak, "rows": rows,
                                      "script_sha256": sha256_file(Path(__file__).resolve()),
                                      "date_jst": now_jst().isoformat(timespec="seconds")})
    print(out.relative_to(ROOT))
    print("peak I_DD (uA):", peak)
    for r in rows:
        print(f"{r['cell']:7s} {r['inverter']} V_Y* {r['v_y_star']:.3f} V_SL_hi {r['v_sl_hi']:.3f}: "
              f"I {r['idd_at_vy_star_uA']:.2f} / {r['idd_at_vsl_hi_uA']:.2f} uA -> "
              f"{r['e_inv_at_vy_star_fJ']:.0f} / {r['e_inv_at_vsl_hi_fJ']:.0f} fJ (S4 energy {r['s4_energy_fJ']:.0f} fJ)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
