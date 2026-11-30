"""S4k post hoc (after the decisions; not part of the frozen plan): a clipping-aware workload-agnostic sign-off.

    python experiments/S4k_posthoc_maxclip.py --run results/S4k_<stamp>

Both S4k audits found that the largest-per-level-error rule (Umax, Mmax) ignores clipped bounds, so Mmax(0.05) and
Mmax(0.1), which sit near the 5 % clipping limit, exceed r* for an occupancy at the top level. This selects Uq and Mq
with the largest per-level error including the clipping term, max_l sqrt(e_l^2 + q_l) over both branches (q_l of
S4k_signoff.clip_q), with the S4k rules otherwise (U <= 1.10 guard r*, M <= guard r*, top-level clipping <= 0.05,
M with E' <= E'(Uq), smallest area, ties by E'), at tt, 27 C. Rows are taken from the S4j tt27 space (equal to the
S4g/S4k space) in order of area; a row is evaluated only if its uniform error and clipping already meet the rule
(necessary conditions). Writes results/S4k_posthoc_maxclip_<stamp>/{selection.json, run.log}.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4j_pvt_extended as j  # noqa: E402
import S4k_signoff as k  # noqa: E402
from pcm_acam.io_utils import make_logger, make_run_dir, write_json  # noqa: E402

h = k.h


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    a = ap.parse_args()
    cfg = k.load_cfg()
    out_dir = make_run_dir(ROOT / "results", "S4k_posthoc_maxclip", False)
    log = make_logger(out_dir / "run.log")
    _, cfg4, e3b, p0cfg, gcfg = h.load_cfgs()
    hcfg = json.loads((ROOT / cfg["reuse"]["s4h_config"]).read_text())
    m = h.CellModelPVT(cfg4, e3b, p0cfg, log, h.lib_of(hcfg, "tt"), 27)
    guard = json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    rows = list(j.read_space(ROOT / cfg["reuse"]["s4j_run"] / "space_tt27.csv").values())
    cache = {}

    def emq(x):
        kk = j.key_of(x)
        if kk not in cache:
            geo = (x["w"], x["l"])
            lo_p, up_p = h.per_level(m, x["node"], x["d_v"], x["k"], x["inv"], geo)
            q_lo, _ = k.clip_q(m, "L6T", geo, geo, x["inv"], x["k"], x["d_v"])
            q_up, _ = k.clip_q(m, "UINV", geo, geo, x["inv"], x["k"], x["d_v"])
            tot = max(float(np.max(np.sqrt(lo_p ** 2 + np.nan_to_num(q_lo)))), float(np.max(np.sqrt(up_p ** 2 + np.nan_to_num(q_up)))))
            cache[kk] = {"e_maxq": tot, "e_max": float(max(np.max(lo_p), np.max(up_p)))}
        return cache[kk]

    def e2(x):
        if "_e2" not in x:
            x["_e2"] = x["energy_fJ"] + m.inv_energy(x["inv"], x["k"], (x["w"], x["l"]), x["d_v"], x["node"])
        return x["_e2"]

    def smallest(fam, lim, cap):
        c = sorted([x for x in rows if x["family"] == fam and x["p_clip_top_c"] <= k.CLIP_MAX
                    and x["e_cell"] <= lim * guard[x["node"]]], key=lambda x: x["area_um2"])
        i, n = 0, 0
        while i < len(c):
            a0 = c[i]["area_um2"]
            same = [x for x in c[i:] if abs(x["area_um2"] - a0) <= 1e-12]
            good = []
            for x in same:
                n += 1
                if emq(x)["e_maxq"] <= lim * guard[x["node"]] and e2(x) <= cap:
                    good.append(x)
            if good:
                return min(good, key=e2), n
            i += len(same)
        return None, n

    def brief(x):
        if x is None:
            return None
        return {"node": x["node"], "d_v": x["d_v"], "k": x["k"], "inv": x["inv"], "div": [x["w"], x["l"]],
                "area_um2": x["area_um2"], "energy2_fJ": e2(x), "p_clip_top_c": x["p_clip_top_c"], **emq(x)}

    out = []
    for r in cfg["targets_lsb"]:
        u, nu = smallest("U", 1.10 * r, math.inf)
        mm, nm = smallest("M", r, e2(u) if u else math.inf)
        ratio = mm["area_um2"] / u["area_um2"] if (u and mm) else None
        out.append({"target_lsb": r, "Uq": brief(u), "Mq": brief(mm), "ratio": ratio, "rows_evaluated": [nu, nm]})
        log(f"{r:g}: Uq {brief(u)}; Mq {brief(mm)}; ratio {ratio}")
    write_json(out_dir / "selection.json", k.s4.clean(out), indent=1)
    print(out_dir.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
