"""S4md post hoc analysis (outside the frozen plan): clipping-model bias over all Monte Carlo records of S4mc and
S4md, the model decision against the Monte Carlo decision at every simulated cell and point, and the selections
when one of the two near-limit Monte Carlo decisions is reversed.

The near-limit decisions are the 12.26 um2 baseline at ff85_v198 (4.86 % of 8000, pass) and the 9.59 um2 co-design
cell at ffm40 (5.03 % of 8000, fail). For a reversal, points without a decided Monte Carlo are taken either from the
model (as in S4m) or from the first 2000 instances where S4mc simulated them; both are reported. Two interval rules
(pass only if the Wilson 95 % upper bound is below 5 %; fail only if the lower bound is above 5 %) use all instances
of a simulated point and the model elsewhere.

Usage: python experiments/S4md_posthoc.py --run results/S4md_20261201_2330
Writes <run>/posthoc.json (or --out).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import S4md_mc_signoff as D  # noqa: E402

ROOT = D.ROOT
LIMIT = D.LIMIT
TOP = D.TOP


def pooled(rec_b: dict):
    nc = sum(v["n_clipped"][TOP] for ch in rec_b.values() for v in ch.values())
    nv = sum(v["n_valid"][TOP] for ch in rec_b.values() for v in ch.values())
    return nc, nv


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", default=None, help="output file (default <run>/posthoc.json)")
    args = ap.parse_args()
    run = ROOT / args.run
    cfg = D.load_cfg()
    jcfg, *_ = D.j.load_cfgs()
    tags = D.j.all_tags(jcfg)
    guard = D.C.guard_of(D.C.load_cfg())
    groups = json.loads((run / "groups.json").read_text())["groups"]
    store = D.Store(cfg, run, tags)
    mcfg = cfg["monte_carlo"]
    n0, n1, ps = mcfg["n_first"], mcfg["n_extension"], mcfg["part_size"]
    family = {}
    for g in groups:
        for fam in ("U", "M"):
            for e in g[fam + "_pool"]:
                family[D.hw_key(tuple(e["key"]))] = fam

    # 1. model against Monte Carlo, per branch (pooled over chunks) and per cell and point
    branches, points = [], []
    for (hw, tg), rec in sorted(store.mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
        for b in sorted(rec):
            nc, nv = pooled(rec[b])
            model = next(iter(rec[b][0].values()))["model"][TOP]
            src = sorted({v.get("source", "S4md") for ch in rec[b].values() for v in ch.values()})
            branches.append({"family": family.get(hw), "cell": D.cell_name(hw), "pvt": tg, "branch": b, "n": nv,
                             "n_clipped": nc, "mc": nc / nv, "model": model, "model_minus_mc_pp": 100 * (model - nc / nv),
                             "wilson95": D.C.wilson(nc, nv), "source": "+".join(src)})
        st, _ = D.mc_point(store, cfg, hw, tg, n0, n1, ps)
        model = max(next(iter(rec[b][0].values()))["model"][TOP] for b in rec)
        points.append({"family": family.get(hw), "cell": D.cell_name(hw), "pvt": tg, "model_c14": model,
                       "model_decision": "pass" if model <= LIMIT else "fail",
                       "mc_decision": "undecided" if st == "pending" else st})
    bias = {}
    for fam in ("U", "M"):
        d = [x["model_minus_mc_pp"] for x in branches if x["family"] == fam]
        bias[fam] = {"n": len(d), "min_pp": min(d), "max_pp": max(d), "model_above": sum(v > 0 for v in d)}
    decided = [x for x in points if x["mc_decision"] != "undecided"]
    agree = sum(x["model_decision"] == x["mc_decision"] for x in decided)

    # 2. reversals of the near-limit decisions
    u_near = ((0.3, 10.0, "INV_Sn2", 1.3282, 0.4743), "ff85_v198")
    m_near = ((0.2, 2.0, "INV_S", 0.84, 1.0), "ffm40")
    orig_row_clip = D.row_clip

    def interval_rule(rec: dict, rule: str) -> str:
        """Decision at a simulated point from all its instances: 'strict' passes only if every branch's Wilson upper
        bound is below the limit, 'lenient' fails only if a branch's Wilson lower bound is above it."""
        w = [D.C.wilson(*pooled(rec[b])) for b in rec]
        if rule == "strict":
            return "pass" if all(x[1] < LIMIT for x in w) else "fail"
        return "fail" if any(x[0] > LIMIT for x in w) else "pass"

    def make_row_clip(override: dict, fallback: str, rule: str = "frozen"):
        def row_clip(store_, cfg_, fam, key, recs, tags_, n0_, n1_, ps_, model_only=False):
            c = [x["c14"] for x in recs]
            if max(c) > cfg_["cutoff"][fam]:
                return "fail", []
            band = sorted(((cv, tg) for cv, tg in zip(c, tags_) if cv > cfg_["band"][fam]), key=lambda t: (-t[0], t[1]))
            for cv, tg in band:
                hw = D.hw_key(key)
                rec = store_.mc.get((hw, tg), {})
                if rule != "frozen":
                    st = interval_rule(rec, rule) if len(rec) == len(D.BRANCHES) else ("pass" if cv <= LIMIT else "fail")
                elif (hw, tg) in override:
                    st = override[(hw, tg)]
                else:
                    st, _ = D.mc_point(store_, cfg_, hw, tg, n0_, n1_, ps_)
                    if st == "pending":
                        rec = store_.mc.get((hw, tg), {})
                        first = [pooled({0: rec[b][0]}) for b in rec if 0 in rec[b]]
                        if fallback == "first_chunk" and len(first) == len(D.BRANCHES):
                            st = "pass" if max(nc / nv for nc, nv in first) <= LIMIT else "fail"
                        else:
                            st = "pass" if cv <= LIMIT else "fail"
                if st != "pass":
                    return st, []
            return "pass", []
        return row_clip

    scenarios = {"frozen": ({}, "model"),
                 "co-design 9.59 um2 passes at ffm40": ({m_near: "pass"}, "model"),
                 "baseline 12.26 um2 fails at ff85_v198, model elsewhere": ({u_near: "fail"}, "model"),
                 "baseline 12.26 um2 fails at ff85_v198, first S4mc chunk elsewhere": ({u_near: "fail"}, "first_chunk"),
                 "rule: pass only if the Wilson upper bound is below 5 %": ({}, "strict"),
                 "rule: fail only if the Wilson lower bound is above 5 %": ({}, "lenient")}
    whatif = {}
    for name, (override, fallback) in scenarios.items():
        rule = fallback if fallback in ("strict", "lenient") else "frozen"
        D.row_clip = make_row_clip(override, fallback, rule) if name != "frozen" else orig_row_clip
        out = []
        for g in groups:
            x = D.select_group(store, cfg, g, tags, guard, n0, n1, ps)
            out.append({"group": g["name"], "status": x["status"],
                        "U": (x["U"]["ks"], x["U"]["area"], x["U"]["e2_wc"]) if x.get("U") else None,
                        "M": (x["M"]["ks"], x["M"]["area"], x["M"]["e2_wc"]) if x.get("M") else None,
                        "ratio": x.get("ratio"), "need_eval": len(x.get("need_eval", [])),
                        "need_mc": len(x.get("need_mc", []))})
        whatif[name] = out
    D.row_clip = orig_row_clip

    # area changes against S4m (frozen selections)
    change = []
    for g, x in zip(groups, whatif["frozen"]):
        u0 = store.ev[g["s4m"]["U"]][0]["area_um2"]
        m0 = store.ev[g["s4m"]["M"]][0]["area_um2"]
        change.append({"group": g["name"], "U_s4m": u0, "U": x["U"][1], "U_change": x["U"][1] / u0 - 1,
                       "M_s4m": m0, "M": x["M"][1], "M_change": x["M"][1] / m0 - 1,
                       "ratio_s4m": g["s4m"]["ratio"], "ratio": x["ratio"]})
    res = {"note": "post hoc, outside the frozen plan", "bias_by_family": bias,
           "points_decided": len(decided), "points_agree": agree, "points": points, "branches": branches,
           "whatif": whatif, "change_against_s4m": change}
    D.write_json(Path(args.out) if args.out else run / "posthoc.json", D.C.s4.clean(res), indent=1)
    for fam, v in bias.items():
        print(f"{fam}: {v['n']} branch comparisons, model - Monte Carlo {v['min_pp']:+.2f} to {v['max_pp']:+.2f} pp, "
              f"model above in {v['model_above']}")
    print(f"cell-points decided under the S4md rule: {len(decided)}, model agrees in {agree}; undecided: "
          + ", ".join(f"{x['cell']} {x['pvt']}" for x in points if x["mc_decision"] == "undecided"))
    for x in change:
        print(f"{x['group']:<14} U {x['U_s4m']:.3f} -> {x['U']:.3f} ({100 * x['U_change']:+.2f} %), "
              f"M {x['M_s4m']:.3f} -> {x['M']:.3f} ({100 * x['M_change']:+.2f} %), "
              f"ratio {x['ratio_s4m']:.4f} -> {x['ratio']:.4f}")
    for name, out in whatif.items():
        print(name)
        for x in out:
            print(f"   {x['group']:<14} {x['status']:<8} U {x['U'][1] if x['U'] else None!s:<20} "
                  f"M {x['M'][1] if x['M'] else None!s:<20} ratio {x['ratio']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
