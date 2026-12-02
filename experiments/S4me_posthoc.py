"""S4me post hoc analysis (outside the frozen plan): clipping-model bias at level 15 over the S4me Monte Carlo records,
and the selections when one of the near-limit Monte Carlo decisions is reversed or an interval rule replaces the point
estimate.

The near-limit decisions are the baseline U D 0.3 V k24 INV_Sn8 at ff85_v198 (4.84 % of 8000, pass) and U k28
INV_Sn4 at ff85_v198 (5.45 % of 8000, fail). For a reversal, band points without a decided Monte Carlo are taken from
the model; the energies of rows not yet evaluated are computed with the S4me energy code.

Usage: python experiments/S4me_posthoc.py --run results/S4me_20261202_0214 [--out file]
Writes <run>/posthoc.json (or --out).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import S4me_mc_signoff as E  # noqa: E402

LIMIT, TOP = E.LIMIT, E.TOP


def pooled(rec_b: dict):
    nc = sum(v["n_clipped"][TOP] for ch in rec_b.values() for v in ch.values())
    nv = sum(v["n_valid"][TOP] for ch in rec_b.values() for v in ch.values())
    return nc, nv


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    run = E.ROOT / args.run
    cfg = E.load_cfg()
    jcfg, *_ = E.j.load_cfgs()
    tags = E.j.all_tags(jcfg)
    guard = E.guard_of()
    groups = json.loads((run / "groups.json").read_text())["groups"]
    store = E.Store(cfg, run, tags)
    e2_run = dict(store.e2)
    store.e2_path = Path(args.out).with_suffix(".energy.json") if args.out else run / "posthoc_energy.json"
    mcfg = cfg["monte_carlo"]
    n0, n1, ps = mcfg["n_first"], mcfg["n_extension"], mcfg["part_size"]
    family = {}
    for g in groups:
        for fam in ("U", "M"):
            for e in g[fam + "_pool"]:
                family[E.hw_key(tuple(e["key"]))] = fam

    # 1. model against Monte Carlo per branch (pooled over chunks)
    branches = []
    for (hw, tg), rec in sorted(store.mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
        for b in sorted(rec):
            nc, nv = pooled(rec[b])
            model = next(iter(rec[b][0].values()))["model"][TOP]
            branches.append({"family": family.get(hw), "cell": E.cell_name(hw), "pvt": tg, "branch": b, "n": nv,
                             "n_clipped": nc, "mc": nc / nv, "model": model,
                             "model_minus_mc_pp": 100 * (model - nc / nv), "wilson95": E.C.wilson(nc, nv)})
    bias = {}
    for fam in ("U", "M"):
        d = [x["model_minus_mc_pp"] for x in branches if x["family"] == fam]
        bias[fam] = {"n": len(d), "min_pp": min(d), "max_pp": max(d), "model_above": sum(v > 0 for v in d)}

    # 2. reversals and interval rules (model at band points without a decided Monte Carlo)
    near = {"U k24 INV_Sn8 fails at ff85_v198": (((0.3, 24.0, "INV_Sn8", 2.0576, 0.7348), "ff85_v198"), "fail"),
            "U k28 INV_Sn4 passes at ff85_v198": (((0.3, 28.0, "INV_Sn4", 2.2224, 0.7937), "ff85_v198"), "pass")}
    orig = E.row_clip

    def make(override: dict, rule: str):
        def row_clip(store_, cfg_, fam, key, recs, n0_, n1_, ps_, model_only=False):
            if E.clip_cut(cfg_, fam, recs, False):
                return "fail", []
            c = [x["p_clip_top_c"] for x in recs]
            band = sorted(((cv, tg) for cv, tg in zip(c, store_.tags) if cv > cfg_["band"][fam]),
                          key=lambda t: (-t[0], t[1]))
            for cv, tg in band:
                hw = E.hw_key(key)
                rec = store_.mc.get((hw, tg), {})
                if (hw, tg) in override:
                    st = override[(hw, tg)]
                elif rule in ("strict", "lenient") and len(rec) == len(E.BRANCHES):
                    w = [E.C.wilson(*pooled(rec[b])) for b in rec]
                    st = ("pass" if all(x[1] < LIMIT for x in w) else "fail") if rule == "strict" else \
                        ("fail" if any(x[0] > LIMIT for x in w) else "pass")
                else:
                    st, _ = E.mc_point(store_, hw, tg, n0_, n1_, ps_)
                    if st == "pending":
                        st = "pass" if cv <= LIMIT else "fail"
                if st != "pass":
                    return st, []
            return "pass", []
        return row_clip

    scen = {"frozen": ({}, "frozen")}
    scen.update({name: ({k: v}, "frozen") for name, (k, v) in near.items()})
    scen["rule: pass only if the Wilson upper bound is below 5 %"] = ({}, "strict")
    scen["rule: fail only if the Wilson lower bound is above 5 %"] = ({}, "lenient")
    lin = [g for g in groups if g["kind"] == "linear"]
    whatif = {}
    for name, (ov, rule) in scen.items():
        E.row_clip = orig if name == "frozen" else make(ov, rule)
        while True:
            res = [E.select_group(store, cfg, g, guard, n0, n1, ps) for g in lin]
            need = list(dict.fromkeys(ks for x in res for ks in x.get("need_e2", []) if ks not in store.e2))
            if not need:
                break
            E.compute_energy(store, need, tags, args.workers, lambda s: print(s, flush=True))
        whatif[name] = [{"group": x["group"], "status": x["status"],
                         "U": [x["U"]["ks"], x["U"]["area"], x["U"]["e2_wc"]] if x.get("U") else None,
                         "M": [x["M"]["ks"], x["M"]["area"], x["M"]["e2_wc"]] if x.get("M") else None,
                         "ratio": x.get("ratio"), "need_mc": len(x.get("need_mc", []))} for x in res]
    E.row_clip = orig
    res = {"note": "post hoc, outside the frozen plan", "bias_by_family_level15": bias, "branches": branches,
           "whatif_linear": whatif, "energy_rows_added": sorted(set(store.e2) - set(e2_run))}
    out = Path(args.out) if args.out else run / "posthoc.json"
    E.write_json(out, E.C.s4.clean(res), indent=1)
    for fam, v in bias.items():
        print(f"{fam}: {v['n']} branch comparisons at level 15, model - Monte Carlo {v['min_pp']:+.2f} to "
              f"{v['max_pp']:+.2f} pp, model above in {v['model_above']}")
    for name, rows in whatif.items():
        print(name)
        for x in rows:
            print(f"   {x['group']:<12} {x['status']:<8} U {x['U'][1] if x['U'] else None!s:<20} "
                  f"M {x['M'][1] if x['M'] else None!s:<20} ratio {x['ratio']} need_mc {x['need_mc']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
