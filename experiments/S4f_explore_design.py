"""S4f exploration (design model only, before the S4f plan is frozen; no instrument or system result is computed).

Question: is there a part of the design space where the error target, not the programmability limit, decides the
selection, so that a designer who models re-exposure and one who does not (static-mismatch proxy calibrated on P1,
with the shared-data-line residual) select different cells?

Space: as S4e (U*: uniform upsizing, inverters set_u, both nodes; M*: equal dividers, inverters set_m, both nodes),
with D extended to {0.15, 0.2, 0.3, 0.4, 0.5} V (supply headroom and bound feasibility checked by the S4 model) and
targets {0.05, 0.1, 0.2, 0.3} LSB. For every target and D range it reports
  - the smallest equal-divider cell meeting error only, clipping only, and both (is the error target binding?);
  - the law-based selection M* and the proxy-based selection B* (same clipping limit and energy cap E'(U*)), and
    the law-predicted error of B* (would B* miss the target?);
  - an energy variant where the capacitive term also counts the pull-down and inverter gates.

    python experiments/S4f_explore_design.py
"""

from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path

import numpy as np

import S4e_cell_system as s4e  # noqa: E402  (import paths and scaled-inverter resolver)
from pcm_acam.io_utils import make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402

ROOT = s4e.ROOT
s4c, s4, p0 = s4e.s4c, s4e.s4, s4e.p0
NODES2, CLIP_MAX = s4e.NODES2, s4e.CLIP_MAX
D_SET = (0.15, 0.2, 0.3, 0.4, 0.5)
TARGETS = (0.05, 0.1, 0.2, 0.3)


def main() -> int:
    cfg, cfg4, cfg5, e3b, p0cfg, _ = s4e.load_cfgs()
    out = make_run_dir(ROOT / "results", "S4f_explore", False)
    log = make_logger(out / "run.log")
    t0 = time.time()
    m = s4c.CellModelS4c(cfg4, e3b, p0cfg, log)
    m.k_b4 = json.loads((ROOT / cfg["reuse"]["s4b_cells"]).read_text())["k_b4"]
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    cs = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_space"]
    geoms = [(w, l) for w in p0cfg["co_design_space_M"]["w_div_um"] for l in p0cfg["co_design_space_M"]["l_div_um"]]
    ks_u = [float(v) for v in json.loads((ROOT / cfg["reuse"]["s4b_run"] / "config_used.json").read_text())["designs"]["U"]
            .split("k in {")[1].split("}")[0].split(",")]

    def gate_cap_extra(c):
        iv = e3b["circuit"]["inverters"][c["inv"]]
        wp, lp = p0.pd_size(c["k"])
        return p0.C_OX_FF_PER_UM2 * (2 * wp * lp + iv["wn"] * iv["ln"] + iv["wp"] * iv["lp"])

    def row(node, d, k, inv, geo):
        ev = m.evaluate(node, d, k, inv, geo, geo)
        if ev is None:
            return None
        ev = dict(ev)
        ev["p_clip_L6T"] = float(m.clip_levels("L6T", geo, inv, k, d)[-1])
        pc, _ = m.clip_upper_offset(geo, geo, inv, k, d)
        ev["p_clip_top_c"] = max(ev["p_clip_L6T"], float(pc[-1])) if np.isfinite(pc[-1]) else math.inf
        el = m.k_b4[node]["L6T"] * m.proxy("L6T", geo, inv, k, d, node)
        eu = m.k_b4[node]["UINV"] * m.proxy("UINV", geo, inv, k, d, node)
        res = ev["res_rms"] if node == "dac_remap" else 0.0
        ev["e_proxy"] = max(el, math.sqrt(eu ** 2 + res ** 2))
        ev["gate_extra_fJ"] = gate_cap_extra(ev)
        return ev

    def energy2(ev, gates=False):
        if "energy2_fJ" not in ev:
            ev["energy2_fJ"] = ev["energy_fJ"] + m.inv_energy(ev["inv"], ev["k"], tuple(ev["upper"]), ev["d_v"], ev["node"])
        return ev["energy2_fJ"] + (ev["gate_extra_fJ"] if gates else 0.0)

    U, M = [], []
    for d in D_SET:
        for k in ks_u:
            geo = p0.pd_size(k)
            for inv in cfg["inverters"]["set_u"]:
                for node in NODES2:
                    ev = row(node, d, k, inv, geo)
                    if ev is not None:
                        U.append(ev)
        for node in NODES2:
            for k in cs["pulldown_area_factor"]:
                for inv in cfg["inverters"]["set_m"]:
                    for geo in geoms:
                        ev = row(node, d, float(k), inv, geo)
                        if ev is not None:
                            M.append(ev)
        log(f"D {d}: U {len(U)}, M {len(M)} rows ({time.time() - t0:.0f} s)")

    def smallest(rows, ok, cap=math.inf, gates=False):
        c = sorted([x for x in rows if ok(x)], key=lambda x: x["area_um2"])
        i = 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = [x for x in same if energy2(x, gates) <= cap]
            if good:
                return min(good, key=lambda x: energy2(x, gates))
            i += len(same)
        return None

    def brief(x):
        if x is None:
            return None
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": x["lower"],
                "area": round(x["area_um2"], 4), "e_law": round(x["e_cell"], 4), "e_proxy": round(x["e_proxy"], 4),
                "clip": round(x["p_clip_top_c"], 4), "E2": None if "energy2_fJ" not in x else round(x["energy2_fJ"], 1)}

    res = []
    for dmax in (0.3, 0.4, 0.5):
        for gates in (False, True):
            Ud = [x for x in U if x["d_v"] <= dmax + 1e-9]
            Md = [x for x in M if x["d_v"] <= dmax + 1e-9]
            for r in TARGETS:
                g = lambda x: guard[x["node"]] * r  # noqa: E731
                u = smallest(Ud, lambda x: x["e_cell"] <= 1.10 * g(x) and x["p_clip_top_c"] <= CLIP_MAX, gates=gates)
                cap = energy2(u, gates) if u else math.inf
                m_err = smallest(Md, lambda x: x["e_cell"] <= g(x))
                m_clip = smallest(Md, lambda x: x["p_clip_top_c"] <= CLIP_MAX)
                m_law = smallest(Md, lambda x: x["e_cell"] <= g(x) and x["p_clip_top_c"] <= CLIP_MAX, cap, gates)
                b_px = smallest(Md, lambda x: x["e_proxy"] <= g(x) and x["p_clip_top_c"] <= CLIP_MAX, cap, gates)
                row_ = {"d_max": dmax, "gate_energy": gates, "target": r, "U": brief(u),
                        "M_error_only": brief(m_err), "M_clip_only": brief(m_clip), "M_law": brief(m_law),
                        "B_proxy": brief(b_px),
                        "error_binding": bool(m_law is not None and m_clip is not None
                                              and m_law["area_um2"] > m_clip["area_um2"] + 1e-9),
                        "B_differs": bool(m_law is not None and b_px is not None
                                          and not s4e.same_design(m_law, b_px)),
                        "B_law_error_over_target": (None if b_px is None else b_px["e_cell"] / g(b_px)),
                        "ratio_M_U": (m_law["area_um2"] / u["area_um2"]) if (m_law and u) else None}
                res.append(row_)
                log(f"Dmax {dmax} gates {gates} r* {r}: binding {row_['error_binding']}, B differs {row_['B_differs']}, "
                    f"B law/target {row_['B_law_error_over_target']}, ratio {row_['ratio_M_U']}; U {row_['U']}; "
                    f"M {row_['M_law']}; B {row_['B_proxy']}")
    write_json(out / "summary.json", s4.clean({"rows": res, "script_sha256": sha256_file(Path(__file__).resolve()),
                                               "end_jst": now_jst().isoformat(timespec="seconds"),
                                               "elapsed_s": round(time.time() - t0, 1)}), indent=1)
    log(f"done ({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
