"""S4mc post hoc: selections with the measured level-14 clipping in place of the model where it was measured.

Not part of the frozen S4mc plan. The Monte Carlo of S4mc measured the level-14 clipping of the selected cells and of
the largest smaller cells rejected only by clipping at their worst-clipping points. The model overestimated the
clipping of every baseline (U) cell and gave both signs for the co-design (M) cells. This script asks how the
25-point selections change if, for the hardware cells and points that were simulated, the measured share (larger
branch) replaces the model; every other row and point keeps the model. Rules otherwise as S4m (W14), applied to the
evaluated candidates only (rows not larger than the S4m selections): if a substitution removes a selected M cell,
the new M lies above the evaluated rows and is reported as not determined.

    python experiments/S4mc_posthoc_measured_clip.py --run results/S4mc_20261201_0019
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import S4mc_check as C  # noqa: E402


def measured_c14(run: Path) -> dict:
    """(hardware tuple, point) -> measured level-14 share of the branch with the larger share."""
    out = {}
    for part in ("selected", "rejected"):
        for x in json.loads((run / f"mc_{part}.json").read_text())["rows"]:
            key = (tuple(x["hw"]), x["pvt"])
            out[key] = max(out.get(key, 0.0), x["share"][C.TOP])
    return out


def select(rows_by_group, ev_all, tags, guard, col, c14_of, r):
    """Frozen S4m rules (U first, then M under the energy cap of U) on the evaluated candidates."""
    sel = {}
    for fam, lf in (("U", 1.10), ("M", 1.0)):
        lim = lf * r
        cap = sel["U"]["e2_wc"] if fam == "M" and sel.get("U") else math.inf
        pool = []
        for ks in rows_by_group.get((fam, r), []):
            recs = [ev_all[tg][ks] for tg in tags]
            if not all(x["feasible"] for x in recs):
                continue
            e = [x[col] for x in recs]
            c = [c14_of(ks, recs[0], tg, x["c14"]) for tg, x in zip(tags, recs)]
            pool.append({"key": ks, "area": recs[0]["area_um2"], "ok_err": max(e) <= lim * guard[recs[0]["node"]],
                         "ok_clip": max(c) <= C.CLIP_MAX, "clip_max": max(c), "worst_clip": tags[c.index(max(c))],
                         "e2_wc": max(x["e2_fJ"] for x in recs)})
        pool.sort(key=lambda t: t["area"])
        best, i = None, 0
        while i < len(pool):
            same = [t for t in pool[i:] if abs(t["area"] - pool[i]["area"]) <= 1e-12]
            good = [t for t in same if t["ok_err"] and t["ok_clip"] and t["e2_wc"] <= cap]
            if good:
                best = min(good, key=lambda t: t["e2_wc"])
                break
            i += len(same)
        sel[fam] = best
    return sel


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = ROOT / args.run
    cfg = C.load_cfg()
    tags = C.j.all_tags(C.j.load_cfgs()[0])
    guard = C.guard_of(cfg)
    cands = json.loads((run / "candidates.json").read_text())
    ev_all = C.read_eval(run, tags)
    meas = measured_c14(run)
    groups = {}
    for e in cands["rows"]:
        for g in e["groups"]:
            v, r, fam = g.split("|")
            groups.setdefault(v, {}).setdefault((fam, float(r)), []).append(C.key_str(tuple(e["key"])))
    ref = C.s4m_rows(cfg)

    def c14_fn(which):
        def f(ks, rec0, tg, model):
            hw = C.hw_of(C.key_of(rec0))
            if which != "none" and (which == "all" or hw[0] == which) and (hw, tg) in meas:
                return meas[(hw, tg)]
            return model
        return f

    out = {"note": "post hoc; measured level-14 clipping (larger branch, 2000 instances) replaces the model only for "
                   "the simulated cells and points; selections restricted to the evaluated candidates",
           "substituted": [{"hw": list(k[0]), "pvt": k[1], "measured_c14": v} for k, v in sorted(meas.items())],
           "cases": {}}
    for which in ("none", "U", "M", "all"):
        res = {}
        for v, col in C.VARIANTS.items():
            for r_ref in ref[v]:
                r = r_ref["target_lsb"]
                sel = select(groups[v], ev_all, tags, guard, col, c14_fn(which), r)
                u, m = sel["U"], sel["M"]
                m_ref_area = r_ref["M"]["area_um2"]
                note = ""
                if m is None:
                    note = "M not among the evaluated rows (above %.3f um2): not determined" % m_ref_area
                res[f"{v}|{r:g}"] = {
                    "U": None if u is None else {k_: u[k_] for k_ in ("key", "area", "clip_max", "worst_clip", "e2_wc")},
                    "M": None if m is None else {k_: m[k_] for k_ in ("key", "area", "clip_max", "worst_clip", "e2_wc")},
                    "ratio": (m["area"] / u["area"]) if (u and m) else None,
                    "ratio_frozen": r_ref["area_ratio"], "note": note}
        out["cases"][which] = res
    C.write_json(run / "posthoc_measured_clip.json", out, indent=1)
    for which, res in out["cases"].items():
        print(f"substitution: {which}")
        for g, x in res.items():
            u = x["U"]["area"] if x["U"] else None
            m = x["M"]["area"] if x["M"] else None
            print(f"  {g:14s} U {u} M {m} ratio {x['ratio']} (frozen {x['ratio_frozen']:.4f}) {x['note']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
