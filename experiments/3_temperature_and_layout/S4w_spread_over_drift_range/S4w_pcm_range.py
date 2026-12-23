"""S4w: the S4t selections (PCM activation-energy spread) with the S4v drift-range condition.

    python experiments/S4w_pcm_range.py init [--smoke]
    python experiments/S4w_pcm_range.py run --run results/S4w_<stamp> [--workers 2]
    python experiments/S4w_pcm_range.py decide --run results/S4w_<stamp>

Plan: experiments/S4w_config.json; written description: experiments/S4w_protocol.md.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402
import S4t_pcm_temperature as T  # noqa: E402
import S4v_drift_range as V  # noqa: E402

from pcm_acam.io_utils import environment_info, make_run_dir, now_jst, write_json  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S4w_config.json"
PROTOCOL = ROOT / "experiments" / "S4w_protocol.md"
CODE = Path(__file__).resolve()
DESIGNERS = (("U", 1.10), ("M", 1.0), ("Mplus", 1.0))


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text())


def hashes(cfg_q: dict) -> Dict[str, str]:
    out = {str(p.relative_to(ROOT)): S.sha256_file(p) for p in
           (CFG_PATH, PROTOCOL, CODE, ROOT / "experiments" / "S4v_config.json", ROOT / "experiments" / "S4v_protocol.md",
            ROOT / "experiments" / "S4v_drift_range.py", ROOT / "experiments" / "S4t_config.json",
            ROOT / "experiments" / "S4t_pcm_temperature.py")}
    out.update(S.hashes(cfg_q))
    return out


class RangePCM(V.Range):
    """S4v range values (read only) and this run's new ones; role values with the PCM term of the current sigma."""

    def __init__(self, run: Path, base: S.Spaces, cfg_q: dict, plan: dict, v_run: Path):
        super().__init__(run, base, cfg_q, plan)
        self.own_vals, self.own_a = self.vals, self.a
        d = json.loads((v_run / "range.json").read_text())
        merged = {ks: dict(v) for ks, v in d["vals"].items()}
        for ks, v in self.own_vals.items():
            merged.setdefault(ks, {}).update(v)
        self.vals = merged
        self.a = dict(d["a"], **self.own_a)
        self.sp = None

    def save(self) -> None:
        tmp = self.path.with_suffix(".tmp")
        write_json(tmp, S.s4.clean({"vals": self.own_vals, "a": self.own_a}))
        tmp.replace(self.path)

    def add(self, r: dict) -> None:
        name = S.combo_name(*r["combo"])
        self.a[name] = self.own_a[name] = r["a"]
        for ks, res in r["rows"].items():
            self.vals.setdefault(ks, {}).update(res)
            self.own_vals.setdefault(ks, {}).update(res)

    def role_max(self, ks: str, ent: List[tuple], col: str, idx: int = 0):
        v = self.vals.get(ks)
        if v is None:
            return None
        best = (-math.inf, None, None)
        for tp, tr in ent:
            r = v.get(f"{tp}>{tr}")
            if r is None:
                return None
            x = r[col][idx]
            if not math.isfinite(x):
                return (math.inf, (tp, tr), r[col][1])
            t = self.sp.term(tp, tr, col) if self.sp is not None else 0.0
            x = math.sqrt(x * x + t * t)
            if x > best[0]:
                best = (x, (tp, tr), r[col][1])
        return best


class Store(T.Store):
    """S4q Store of this run, plus the energies and Monte Carlo records of S4q, S4t, S4u and S4v (in this order)."""

    def __init__(self, cfg_q: dict, run: Path, tags25: List[str], q_run: Path, more: List[Path]):
        super().__init__(cfg_q, run, tags25, q_run)
        for p in more:
            if (p / "energy.json").exists():
                for ks, d in json.loads((p / "energy.json").read_text()).items():
                    for tg, v in d.items():
                        k_ = (S.parse_ks(ks), tg)
                        if k_ in self.e2 and abs(self.e2[k_] - float(v)) > 1e-9:
                            self.e2_conflicts.append(f"{ks} {tg} {p.name}")
                        self.e2.setdefault(k_, float(v))
            if (p / "mc.json").exists():
                self.mc_old += [dict(x) for x in json.loads((p / "mc.json").read_text())["rows"]]
        self.index()


def phase_init(args) -> int:
    cfg = load_cfg()
    cfg_q = json.loads((ROOT / cfg["reuse"]["s4q_config"]).read_text())
    run = make_run_dir(ROOT / "results", "S4w", args.smoke)
    write_json(run / "run_info_init.json", {"experiment": "S4w", "phase": "init", "smoke": args.smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "sha256": hashes(cfg_q), "environment": environment_info()})
    write_json(run / "config_used.json", cfg)
    print(run.relative_to(ROOT))
    return 0


def phase_run(args) -> int:
    cfg = load_cfg()
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    pt = json.loads((ROOT / cfg["reuse"]["s4t_config"]).read_text())["pcm_temperature"]
    run = ROOT / args.run
    smoke = run.name.endswith("_smoke")
    q_run = ROOT / cfg["reuse"]["s4q_run"]
    plan = json.loads((q_run / "plan.json").read_text())
    log = S.make_logger(run / "run.log")
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"experiment": "S4w", "phase": "run", "start_jst": now_jst().isoformat(timespec="seconds"),
                "sha256": hashes(cfg_q), "workers": args.workers})
    log("run: start")
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    more = [ROOT / cfg["reuse"][k] for k in ("s4t_run", "s4u_run", "s4v_run")]
    store = Store(cfg_q, run, tags25, q_run, more)
    rng = RangePCM(run, base, cfg_q, plan, ROOT / cfg["reuse"]["s4v_run"])
    groups = [g for g in S.group_defs(cfg_q, jcfg) if not smoke or g["name"] in cfg["smoke"]["groups"]]
    sigmas = cfg["smoke"]["sigma_Ea_meV"] if smoke else cfg["selection"]["sigma_Ea_meV"]
    max_cp = cfg["smoke"]["max_new_mc_cellpoints"] if smoke else cfg["selection"]["max_new_mc_cellpoints"]
    max_e2 = cfg["smoke"]["max_new_energy_rows"] if smoke else cfg["selection"]["max_new_energy_rows"]
    mcfg = cfg_q["monte_carlo"]
    ex = ProcessPoolExecutor(max_workers=args.workers)

    def eval_range(need: Dict[str, set], what: str) -> None:
        jobs = rng.jobs_for(need)
        t1 = time.time()
        futs = [ex.submit(V.range_job, j) for j in jobs]
        for f in as_completed(futs):
            r_ = f.result()
            rng.add(r_)
            rng.save()
            log(f"{what}: range of {len(r_['rows'])} rows at {S.combo_name(*r_['combo'])} ({r_['elapsed_s']} s)")
        log(f"{what}: {sum(len(p) for p in need.values())} row-pairs of {len(need)} rows ({time.time() - t1:.0f} s)")

    # R1w: without the range condition, the S4t selections
    t_sel = json.loads((ROOT / cfg["reuse"]["s4t_run"] / "selections.json").read_text())
    r1 = {"compared": 0, "mismatch": [], "pending": []}
    for s in t_sel["sigmas"]:
        sig = s["sigma_Ea_meV"]
        if sig not in sigmas:
            continue
        sp = T.PCMSpaces(base, float(sig), pt)
        sel = S.Selector(cfg_q, plan, sp, store, tags25, guard, False)
        for y in s["selections"]:
            if y.get("model_only") or y.get("status") != "decided" or y["scenario"] not in ("C", "G"):
                continue
            g = next((gg for gg in groups if gg["name"] == y["group"]), None)
            if g is None:
                continue
            x = V.select_range(sel, rng, y["scenario"], g, False)
            r1["compared"] += 1
            if x["status"] == "pending":
                r1["pending"].append(f"{sig}|{y['scenario']}|{y['group']}")
                continue
            for des, _ in DESIGNERS:
                a_, b_ = (x.get(des) or {}).get("ks"), (y.get(des) or {}).get("ks")
                if a_ != b_ or x["status"] != y["status"]:
                    r1["mismatch"].append(f"{sig}|{y['scenario']}|{y['group']}|{des}: {a_} vs {b_}")
    r1["pass"] = r1["compared"] > 0 and not r1["mismatch"] and not r1["pending"]
    write_json(run / "r1w.json", r1)
    log(f"R1w: {'pass' if r1['pass'] else 'FAIL'} ({r1['compared']} selections, {len(r1['mismatch'])} mismatches, "
        f"{len(r1['pending'])} pending)")

    out = {"sigmas": []}
    stopped = False
    for sig in sigmas:
        if stopped:
            break
        sp = T.PCMSpaces(base, float(sig), pt)
        rng.sp = sp
        sel = S.Selector(cfg_q, plan, sp, store, tags25, guard, False)
        status, rounds, t1 = "decided", 0, time.time()
        while True:
            res = [V.select_range(sel, rng, scn, g, True) for scn in cfg["selection"]["scenarios"] for g in groups]
            need_rng: Dict[str, set] = {}
            need_e2: Dict[int, set] = {}
            need_mc: Dict[tuple, int] = {}
            for x in res:
                for ks, p in x.get("need_rng", {}).items():
                    need_rng.setdefault(ks, set()).update(p)
                for i, tgs in x.get("need_e2", []):
                    need_e2.setdefault(i, set()).update(tgs)
                for hw, tg, b, ch, p, n in x.get("need_mc", []):
                    need_mc[(tuple(hw), tg, b, ch, p)] = n
            rounds += 1
            if need_rng:
                eval_range(need_rng, f"sigma {sig} round {rounds}")
                continue
            if need_e2:
                if len(store.e2_new) + len(need_e2) > max_e2:
                    status = "budget_exceeded"
                    log(f"sigma {sig}: {len(store.e2_new) + len(need_e2)} energy rows would exceed {max_e2}")
                    break
                jobs = []
                for i, tgs in sorted(need_e2.items()):
                    fam, node, d, k, inv, w, l = base.key_t[i]
                    recs = {tg: {"inv": inv, "k": k, "w": w, "l": l, "d_v": d, "node": node,
                                 "energy_fJ": float(base.iso[tg]["energy_fJ"][i]),
                                 "v_sp_UINV": float(base.iso[tg]["v_sp_UINV"][i])} for tg in sorted(tgs)}
                    jobs.append({"ks": base.keys[i], "recs": recs})

                def on_e(r_):
                    store.e2_new.setdefault(r_["ks"], {}).update(r_["e2"])
                    for tg, v in r_["e2"].items():
                        store.e2[(S.parse_ks(r_["ks"]), tg)] = float(v)
                    store.save_e2()
                S.run_pool(S.energy_job, jobs, args.workers, on_e)
                log(f"sigma {sig} round {rounds}: energies of {len(jobs)} rows")
                continue
            if not need_mc:
                break
            simulated = {(tuple(x["hw"]), x["pvt"]) for x in store.mc_new} | {(k_[0], k_[1]) for k_ in need_mc}
            if len(simulated) > max_cp:
                status = "budget_exceeded"
                log(f"sigma {sig}: {len(simulated)} new Monte Carlo cell-points would exceed {max_cp}")
                break
            jobs = []
            for (hw, tg, b, ch, p), n in sorted(need_mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2],
                                                                                 kv[0][3], kv[0][4])):
                seed = [mcfg["base_seed"], zlib.crc32(S.cell_name(hw).encode()), plan["tags"].index(tg),
                        S.BRANCHES.index(b), ch, p]
                jobs.append({"hw": list(hw), "pvt": tg, "branch": b, "chunk": ch, "part": p, "n": n, "seed": seed})
            jobs.sort(key=lambda x: (x["branch"] != "upper", -x["n"]))
            log(f"sigma {sig} round {rounds}: {len(jobs)} Monte Carlo jobs")

            def on_mc(r_):
                store.add_mc(r_)
                log(f"{r_['cell']} {r_['pvt']} {r_['branch']} chunk {r_['chunk']} part {r_['part']}: c14 "
                    f"{r_['share'][14]:.4f} c15 {r_['share'][15]:.4f} ({r_['elapsed_s']} s)")
            S.run_pool(S.mc_job, jobs, args.workers, on_mc)
        sels = [{k_: v for k_, v in x.items() if not k_.startswith("need_")} for x in res]
        for y in sels:
            for des, _ in DESIGNERS:
                d_ = y.get(des)
                if d_ and d_.get("range_pair"):
                    d_["pcm_term_lsb"] = sp.term(d_["range_pair"][0], d_["range_pair"][1],
                                                 next(g["col"] for g in groups if g["name"] == y["group"]))
        out["sigmas"].append({"sigma_Ea_meV": sig, "status": status, "rounds": rounds,
                              "elapsed_s": round(time.time() - t1, 1), "selections": sels})
        write_json(run / "selections.json", S.s4.clean(dict(out, partial=True)), indent=1)
        log(f"sigma {sig}: {status}; {sum(x.get('status') == 'decided' for x in res)} of {len(res)} decided")
        if status != "decided":
            stopped = True
    ex.shutdown()
    out.update({"e2_conflicts": store.e2_conflicts, "mc_duplicates": store.duplicates,
                "n_e2_rows_new": len(store.e2_new), "n_mc_new": len(store.mc_new), "partial": False})
    write_json(run / "selections.json", S.s4.clean(out), indent=1)
    return 0


def _ratio(x):
    return x.get("ratio_M") if x.get("status") == "decided" and x.get("U") and x.get("M") else None


def phase_decide(args) -> int:
    cfg = load_cfg()
    cfg_q = json.loads((ROOT / cfg["reuse"]["s4q_config"]).read_text())
    run = ROOT / args.run
    write_json(run / "run_info_decide.json", {"experiment": "S4w", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg_q)})
    sel = json.loads((run / "selections.json").read_text())
    r1 = json.loads((run / "r1w.json").read_text())
    vb = {(x["scenario"], x["group"]): x for x in
          json.loads((ROOT / cfg["reuse"]["s4v_run"] / "part_b.json").read_text())["selections"]}
    s0 = next((s for s in sel["sigmas"] if s["sigma_Ea_meV"] == 0), None)
    diffs = []
    for x in (s0 or {"selections": []})["selections"]:
        y = vb[(x["scenario"], x["group"])]
        if x.get("status") != y.get("status"):
            diffs.append(f"{x['scenario']}|{x['group']} status {x.get('status')} vs {y.get('status')}")
        for des, _ in DESIGNERS:
            a_, b_ = (x.get(des) or {}).get("ks"), (y.get(des) or {}).get("ks")
            if a_ != b_:
                diffs.append(f"{x['scenario']}|{x['group']}|{des}: {a_} vs {b_}")
    r2 = {"pass": s0 is not None and not diffs, "compared": len((s0 or {"selections": []})["selections"]),
          "differences": diffs}
    gate = r1["pass"] and r2["pass"]
    cr = cfg["criteria"]
    targets = cr["targets_lsb"]

    def gsel(s, scn):
        return [x for x in s["selections"] if x["scenario"] == scn and float(x["group"].split("|")[-1]) in targets]
    t_tab = {(r["sigma_Ea_meV"], r["scenario"], r["group"]): r for r in
             json.loads((ROOT / cfg["reuse"]["s4t_run"] / "table.json").read_text())["rows"] if not r["model_only"]}
    labels, table = {}, []
    for scn in cfg["selection"]["scenarios"]:
        base_fail = {x["group"] for x in gsel(s0, scn) if _ratio(x) is not None and _ratio(x) > cr["ratio_max"]} \
            if s0 else set()
        exist_up_to, adv_fails = None, []
        for s in sorted(sel["sigmas"], key=lambda s_: s_["sigma_Ea_meV"]):
            xs = gsel(s, scn)
            if s["status"] != "decided":
                break
            if not (xs and all(x.get("status") == "decided" and x.get("U") and x.get("M") for x in xs)):
                break
            exist_up_to = s["sigma_Ea_meV"]
            for x in xs:
                r_ = _ratio(x)
                if x["group"] not in base_fail and r_ is not None and r_ > cr["ratio_max"]:
                    adv_fails.append(f"{s['sigma_Ea_meV']}:{x['group']}:{r_:.3f}")
        labels[f"Q1w_{scn}"] = (f"NO_DESIGN_AT_0_{scn}" if exist_up_to is None
                                else f"DESIGNS_EXIST_UP_TO_{exist_up_to:g}_{scn}")
        labels[f"Q2w_{scn}"] = (f"ADVANTAGE_HOLDS_WHILE_DESIGNS_EXIST_{scn}" if not adv_fails
                                else f"ADVANTAGE_FAILS_{scn}_" + ",".join(adv_fails))
        s15 = next((s for s in sel["sigmas"] if s["sigma_Ea_meV"] == 15.0), None)
        if s15 is not None and s15["status"] == "decided":
            ok = [x["group"] for x in gsel(s15, scn) if x.get("status") == "decided" and x.get("U") and x.get("M")]
            labels[f"Q3w_{scn}"] = (f"NO_DESIGN_AT_LITERATURE_SPREAD_{scn}" if not ok
                                    else f"DESIGNS_AT_LITERATURE_SPREAD_{scn}_" + ",".join(ok))
        for s in sel["sigmas"]:
            for x in [y for y in s["selections"] if y["scenario"] == scn]:
                row = {"sigma_Ea_meV": s["sigma_Ea_meV"], "scenario": scn, "group": x["group"],
                       "status": x.get("status"), "sigma_status": s["status"],
                       "ratio_M": x.get("ratio_M"), "ratio_Mplus": x.get("ratio_Mplus")}
                for des, _ in DESIGNERS:
                    d_ = x.get(des)
                    if d_:
                        row[des] = {k_: d_.get(k_) for k_ in ("ks", "area", "e2_wc", "range_over_limit", "range_pair",
                                                              "range_a", "limit_lsb", "pcm_term_lsb")}
                tr = t_tab.get((s["sigma_Ea_meV"], scn, x["group"]))
                if tr is not None:
                    row["s4t"] = {"status": tr["status"], "ratio_M": tr.get("ratio_M"),
                                  **{des: (tr.get(des) or {}).get("ks") for des, _ in DESIGNERS}}
                table.append(row)
    s75 = next((s for s in sel["sigmas"] if s["sigma_Ea_meV"] == 0.75), None)
    if s75 is not None and s75["status"] == "decided":
        xs = gsel(s75, "C") + gsel(s75, "G")
        n_ok = sum(1 for x in xs if _ratio(x) is not None and _ratio(x) <= cr["ratio_max"])
        labels["Q4w"] = f"AREA_ADVANTAGE_AT_0.75_{n_ok}/{len(xs)}"
    q4 = {}
    for s in sel["sigmas"]:
        if s["status"] != "decided":
            continue
        for x in s["selections"]:
            k_ = f"{x['scenario']}|{x['group']}"
            if x.get("status") == "decided" and x.get("U") and x.get("M"):
                q4[k_] = max(q4.get(k_, -1.0), s["sigma_Ea_meV"])
            else:
                q4.setdefault(k_, -1.0)
    dec = {"gate": {"R1w": {k_: r1[k_] for k_ in ("pass", "compared")}, "R2w": r2},
           "labels": labels if gate else {}, "labels_if_gate_passed": labels,
           "largest_sigma_with_U_and_M": q4, "statuses": {str(s["sigma_Ea_meV"]): s["status"] for s in sel["sigmas"]},
           "n_e2_rows_new": sel.get("n_e2_rows_new"), "n_mc_new": sel.get("n_mc_new"),
           "e2_conflicts": sel.get("e2_conflicts"),
           "mc_duplicates_different": [d for d in sel.get("mc_duplicates", []) if "different" in d]}
    write_json(run / "decision.json", S.s4.clean(dec), indent=1)
    write_json(run / "table.json", S.s4.clean({"rows": table}), indent=1)
    print(json.dumps({"R1w": r1["pass"], "R2w": r2["pass"], "labels": labels}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    for name in ("run", "decide"):
        b = sub.add_parser(name)
        b.add_argument("--run", required=True)
        b.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
