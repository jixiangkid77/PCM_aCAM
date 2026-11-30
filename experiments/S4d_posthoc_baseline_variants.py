"""S4d post hoc (not part of the frozen S4d decision): how the area ratio M*/U* depends on the baseline definition.

The frozen U* scales both INV_S devices by sqrt(m). The switching-point offset sigma_delta_Y of INV_S comes almost
entirely from the inverter nMOS (10.8 of 10.9 mV), so scaling the pMOS (0.42/4 um, the larger footprint) costs area
without reducing the offset. This script adds inverters INV_Sn<m> (nMOS scaled by sqrt(m) in W and L, pMOS kept),
m in {2, 4, 8, 12}, to both the U* and the M* search spaces, and repeats the S4d selections (design phase only) for:

  A. the frozen rule (error <= guard r*), inverters as in S4d;
  B. A with the INV_Sn inverters added to both spaces;
  C. B with the U* error limit relaxed to 1.10 guard r* (the system criterion K2), so that U* is not chosen with
     more margin than M* needs; M* keeps the frozen error limit.

Every other rule is the frozen one (corrected clipping <= 5 % for both branches, E'(M*) <= E'(U*), equal dividers for
M*). Selections are design-time only; none of the new cells is evaluated in the system.

    python experiments/S4d_posthoc_baseline_variants.py --run results/S4d_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import time
from pathlib import Path

import numpy as np

import S4d_cell_system as s4d  # noqa: E402  (sets up the import paths and the scaled-inverter resolver)
from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

ROOT = s4d.ROOT
s4c, s4, p0 = s4d.s4c, s4d.s4, s4d.p0
NODES2 = s4d.NODES2
CLIP_MAX = s4d.CLIP_MAX
NSCALES = (2, 4, 8, 12)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    src = ROOT / a.run
    cfg, cfg4, cfg5, e3b, p0cfg, _ = s4d.load_cfgs()
    base = e3b["circuit"]["inverters"]["INV_S"]
    for mm in NSCALES:
        s_ = math.sqrt(mm)
        base_n = dict(base)
        base_n.update({"wn": round(base["wn"] * s_, 4), "ln": round(base["ln"] * s_, 4),
                       "note": f"INV_S with the nMOS scaled by sqrt({mm})"})
        e3b["circuit"]["inverters"][f"INV_Sn{mm}"] = base_n
    out = make_run_dir(ROOT / "results", "S4d_posthoc_baseline", False)
    log = make_logger(out / "run.log")
    t0 = time.time()
    m = s4c.CellModelS4c(cfg4, e3b, p0cfg, log)
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    cs = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_space"]
    geoms = [(w, l) for w in p0cfg["co_design_space_M"]["w_div_um"] for l in p0cfg["co_design_space_M"]["l_div_um"]]
    ks_u = [float(v) for v in json.loads((ROOT / cfg["reuse"]["s4b_run"] / "config_used.json").read_text())["designs"]["U"]
            .split("k in {")[1].split("}")[0].split(",")]

    def row(node, d, k, inv, geo):
        ev = m.evaluate(node, d, k, inv, geo, geo)
        if ev is None:
            return None
        ev = dict(ev)
        ev["p_clip_L6T"] = float(m.clip_levels("L6T", geo, inv, k, d)[-1])
        pc, _ = m.clip_upper_offset(geo, geo, inv, k, d)
        ev["p_clip_top_c"] = max(ev["p_clip_L6T"], float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
        return ev

    def energy2(ev):
        if "energy2_fJ" not in ev:
            ev["energy2_fJ"] = ev["energy_fJ"] + m.inv_energy(ev["inv"], ev["k"], tuple(ev["upper"]), ev["d_v"], ev["node"])
        return ev["energy2_fJ"]

    inv_frozen = ["INV_S"] + [f"INV_Sx{s_}" for s_ in s4d.SCALES]
    inv_n = [f"INV_Sn{s_}" for s_ in NSCALES]
    u_rows = {"frozen": [], "n": []}
    for k in ks_u:
        geo = p0.pd_size(k)
        for inv in inv_frozen + inv_n:
            for d in cs["d_v"]:
                for node in NODES2:
                    ev = row(node, d, k, inv, geo)
                    if ev is not None:
                        u_rows["n" if inv in inv_n else "frozen"].append(ev)
    log(f"U rows {len(u_rows['frozen'])} + {len(u_rows['n'])} ({time.time() - t0:.0f} s)")
    m_rows = {"frozen": [], "n": []}
    for node in cs["node"]:
        for d in cs["d_v"]:
            for k in cs["pulldown_area_factor"]:
                for inv in inv_frozen + ["INV_M"] + inv_n:
                    for geo in geoms:
                        ev = row(node, d, float(k), inv, geo)
                        if ev is not None:
                            m_rows["n" if inv in inv_n else "frozen"].append(ev)
        log(f"M rows {node} ({time.time() - t0:.0f} s)")

    def smallest(rows, ok, cap=math.inf):
        c = sorted([x for x in rows if ok(x)], key=lambda x: x["area_um2"])
        i = 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = [x for x in same if energy2(x) <= cap]
            if good:
                return min(good, key=lambda x: x["energy2_fJ"])
            i += len(same)
        return None

    def desc(x):
        if x is None:
            return None
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "dividers": x["lower"],
                "e_cell": x["e_cell"], "area_um2": x["area_um2"], "energy2_fJ": x.get("energy2_fJ"),
                "p_clip_top_c": x["p_clip_top_c"]}

    res = []
    for variant, u_set, m_set, u_slack in (("A_frozen", ["frozen"], ["frozen"], 1.0),
                                          ("B_nmos_scaling", ["frozen", "n"], ["frozen", "n"], 1.0),
                                          ("C_nmos_scaling_iso_spec", ["frozen", "n"], ["frozen", "n"], 1.10)):
        ur = [x for s_ in u_set for x in u_rows[s_]]
        mr = [x for s_ in m_set for x in m_rows[s_]]
        for r in cfg["targets_lsb"]:
            u = smallest(ur, lambda x, r=r: x["e_cell"] <= u_slack * guard[x["node"]] * r and x["p_clip_top_c"] <= CLIP_MAX)
            cap = energy2(u) if u else math.inf
            mm = smallest(mr, lambda x, r=r: x["e_cell"] <= guard[x["node"]] * r and x["p_clip_top_c"] <= CLIP_MAX, cap)
            row_ = {"variant": variant, "target_lsb": r, "U": desc(u), "M": desc(mm),
                    "area_ratio": (mm["area_um2"] / u["area_um2"]) if (u and mm) else None}
            res.append(row_)
            log(f"{variant} r* {r}: ratio {row_['area_ratio']}; U {row_['U']}; M {row_['M']}")
    with open(out / "variants.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(["variant", "target_lsb", "U", "U_area", "U_energy", "M", "M_area", "M_energy", "area_ratio"])
        for x in res:
            fmt = lambda d: (f"{d['node']} D{d['d_v']:g} pd x{d['k']:g} {d['inv']} {d['dividers'][0]:g}/{d['dividers'][1]:g}"
                             if d else "none")  # noqa: E731
            wr.writerow([x["variant"], x["target_lsb"], fmt(x["U"]), x["U"]["area_um2"] if x["U"] else "",
                         x["U"]["energy2_fJ"] if x["U"] else "", fmt(x["M"]), x["M"]["area_um2"] if x["M"] else "",
                         x["M"]["energy2_fJ"] if x["M"] else "", x["area_ratio"]])
    write_json(out / "summary.json", s4.clean({"source_run": a.run, "variants": res,
                                               "script_sha256": sha256_file(Path(__file__).resolve()),
                                               "end_jst": now_jst().isoformat(timespec="seconds"),
                                               "elapsed_s": round(time.time() - t0, 1)}), indent=1)
    log(f"done ({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
