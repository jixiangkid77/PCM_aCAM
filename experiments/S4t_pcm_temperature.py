"""S4t: temperature sign-off with the device-to-device spread of the PCM activation energy as an untracked error.

S4q treats the PCM conductance and drift as temperature independent. A PCM device follows an Arrhenius law whose
activation energy varies from device to device; the replica estimate removes the common factor, nothing removes
the spread. This experiment adds the spread to every S4q error at a pair with different programming and read
temperatures,
    e' = sqrt(e^2 + T_enc^2),  T_enc = 15 sigma_zeta rms_levels(G/dG),  sigma_zeta = (sigma_Ea / k) |1/T_R - 1/T_P|,
and repeats the S4q selections of the scenarios C and G for a grid of sigma_Ea, with the S4q Selector, Store and
jobs unchanged (experiments/S4q_noniso.py).

Phases:
    python experiments/S4t_pcm_temperature.py init [--smoke]
    python experiments/S4t_pcm_temperature.py select --run results/S4t_<stamp> [--workers 2]
    python experiments/S4t_pcm_temperature.py decide --run results/S4t_<stamp>

Plan: experiments/S4t_config.json; written description: experiments/S4t_protocol.md.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import zlib
from pathlib import Path
from typing import Dict, List

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import S4q_noniso as S  # noqa: E402

from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, write_json  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S4t_config.json"
PROTOCOL = ROOT / "experiments" / "S4t_protocol.md"
CODE = Path(__file__).resolve()


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text())


def hashes(cfg: dict, cfg_q: dict) -> Dict[str, str]:
    out = {str(p.relative_to(ROOT)): S.sha256_file(p) for p in (CFG_PATH, PROTOCOL, CODE)}
    out.update(S.hashes(cfg_q))
    return out


def rms_levels(n: int, g_lo: float, g_hi: float) -> float:
    theta = np.arange(16) / 15.0
    g = g_lo + theta[:n] * (g_hi - g_lo)
    return float(np.sqrt(np.mean((g / (g_hi - g_lo)) ** 2)))


class PCMSpaces:
    """The S4q spaces with the PCM term added at every pair whose temperatures differ."""

    def __init__(self, base: S.Spaces, sigma_meV: float, pt: dict):
        self.base, self.sigma = base, sigma_meV
        lo, hi = pt["window_uS"]
        self.r = {15: rms_levels(15, lo, hi), 16: rms_levels(16, lo, hi)}
        self.k, self.off = pt["k_eV_per_K"], pt["kelvin_offset"]
        self._cache: Dict[tuple, np.ndarray] = {}

    def __getattr__(self, name):
        return getattr(self.base, name)

    def temp(self, tag: str) -> int:
        return self.base.combo_of_tag[tag][1]

    def term(self, tp: str, tr: str, col: str) -> float:
        t_p, t_r = self.temp(tp), self.temp(tr)
        if t_p == t_r or self.sigma == 0:
            return 0.0
        s_zeta = self.sigma * 1e-3 / self.k * abs(1.0 / (t_r + self.off) - 1.0 / (t_p + self.off))
        n = 15 if col.startswith("e14") else 16
        return S.LSB * s_zeta * self.r[n]

    def err(self, tp: str, tr: str, col: str) -> np.ndarray:
        ck = (tp, tr, col)
        if ck not in self._cache:
            e = self.base.err(tp, tr, col)
            t = self.term(tp, tr, col)
            self._cache[ck] = e if t == 0.0 else np.sqrt(e * e + t * t)
        return self._cache[ck]


class Store(S.Store):
    """S4q Store of this run, plus the energies and Monte Carlo records of the S4q run."""

    def __init__(self, cfg_q: dict, run: Path, tags25: List[str], q_run: Path):
        super().__init__(cfg_q, run, tags25)
        e_q = json.loads((q_run / "energy.json").read_text())
        for ks, d in e_q.items():
            for tg, v in d.items():
                k_ = (S.parse_ks(ks), tg)
                if k_ in self.e2 and abs(self.e2[k_] - float(v)) > 1e-9:
                    self.e2_conflicts.append(f"{ks} {tg} s4q")
                self.e2.setdefault(k_, float(v))
        self.mc_old += [dict(x) for x in json.loads((q_run / "mc.json").read_text())["rows"]]
        self.index()


def phase_init(args) -> int:
    cfg = load_cfg()
    cfg_q = json.loads((ROOT / cfg["reuse"]["s4q_config"]).read_text())
    run = make_run_dir(ROOT / "results", "S4t", args.smoke)
    write_json(run / "run_info_init.json", {
        "experiment": "S4t", "phase": "init", "start_jst": now_jst().isoformat(timespec="seconds"),
        "smoke": args.smoke, "sha256": hashes(cfg, cfg_q), "environment": environment_info()})
    write_json(run / "config_used.json", cfg)
    print(run.relative_to(ROOT))
    return 0


def phase_select(args) -> int:
    cfg = load_cfg()
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    run = ROOT / args.run
    smoke = run.name.endswith("_smoke")
    q_run = ROOT / cfg["reuse"]["s4q_run"]
    plan = json.loads((q_run / "plan.json").read_text())
    log = S.make_logger(run / "run.log")
    write_json(run / f"run_info_select_{now_jst().strftime('%H%M%S')}.json",
               {"experiment": "S4t", "phase": "select", "start_jst": now_jst().isoformat(timespec="seconds"),
                "sha256": hashes(cfg, cfg_q), "workers": args.workers})
    tags25 = S.J.all_tags(jcfg)
    guard = json.loads((ROOT / cfg_q["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]
    t0 = time.time()
    base = S.Spaces(q_run, plan, S.J.nl_grid(jcfg))
    log(f"spaces of {base.n} rows loaded from {q_run.name} ({time.time() - t0:.0f} s)")
    store = Store(cfg_q, run, tags25, q_run)
    sel_cfg = cfg["selection"]
    sigmas = cfg["smoke"]["sigma_Ea_meV"] if smoke else cfg["pcm_temperature"]["sigma_Ea_meV"]
    groups = [g for g in S.group_defs(cfg_q, jcfg) if not smoke or g["name"] in cfg["smoke"]["groups"]]
    max_cp = cfg["smoke"]["max_new_mc_cellpoints"] if smoke else sel_cfg["max_new_mc_cellpoints"]
    max_e2 = cfg["smoke"]["max_new_energy_rows"] if smoke else sel_cfg["max_new_energy_rows"]
    mcfg = cfg_q["monte_carlo"]
    runs = [(s, False) for s in sel_cfg["scenarios"]] + [(s, True) for s in sel_cfg["scenarios"]]
    out = {"sigmas": []}
    for sig in sigmas:
        sp = PCMSpaces(base, float(sig), cfg["pcm_temperature"])
        sel = S.Selector(cfg_q, plan, sp, store, tags25, guard, False)
        status, rounds, t1 = "decided", 0, time.time()
        while True:
            res = []
            for scn, mo in runs:
                for g in groups:
                    x = sel.select(scn, g, model_only=mo)
                    x["model_only"] = mo
                    res.append(x)
            need_e2: Dict[int, set] = {}
            need_mc: Dict[tuple, int] = {}
            for x in res:
                for i, tgs in x.get("need_e2", []):
                    need_e2.setdefault(i, set()).update(tgs)
                for hw, tg, b, ch, p, n in x.get("need_mc", []):
                    need_mc[(tuple(hw), tg, b, ch, p)] = n
            if need_e2:
                if len(store.e2_new) + len(need_e2) > max_e2:
                    log(f"sigma {sig}: {len(store.e2_new) + len(need_e2)} new energy rows would exceed {max_e2}")
                    status = "budget_exceeded"
                    break
                jobs = []
                for i, tgs in sorted(need_e2.items()):
                    fam, node, d, k, inv, w, l = sp.key_t[i]
                    recs = {tg: {"inv": inv, "k": k, "w": w, "l": l, "d_v": d, "node": node,
                                 "energy_fJ": float(sp.iso[tg]["energy_fJ"][i]),
                                 "v_sp_UINV": float(sp.iso[tg]["v_sp_UINV"][i])} for tg in sorted(tgs)}
                    jobs.append({"ks": sp.keys[i], "recs": recs})

                def on_e(r_):
                    store.e2_new.setdefault(r_["ks"], {}).update(r_["e2"])
                    for tg, v in r_["e2"].items():
                        store.e2[(S.parse_ks(r_["ks"]), tg)] = float(v)
                    store.save_e2()
                t2 = time.time()
                S.run_pool(S.energy_job, jobs, args.workers, on_e)
                log(f"sigma {sig}: energies of {len(jobs)} rows ({time.time() - t2:.0f} s)")
                continue
            if not need_mc:
                break
            simulated = {(tuple(x["hw"]), x["pvt"]) for x in store.mc_new} | {(k_[0], k_[1]) for k_ in need_mc}
            if len(simulated) > max_cp:
                log(f"sigma {sig}: {len(simulated)} new Monte Carlo cell-points would exceed {max_cp}")
                status = "budget_exceeded"
                break
            rounds += 1
            jobs = []
            for (hw, tg, b, ch, p), n in sorted(need_mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2],
                                                                                 kv[0][3], kv[0][4])):
                seed = [mcfg["base_seed"], zlib.crc32(S.cell_name(hw).encode()), plan["tags"].index(tg),
                        S.BRANCHES.index(b), ch, p]
                jobs.append({"hw": list(hw), "pvt": tg, "branch": b, "chunk": ch, "part": p, "n": n, "seed": seed})
            jobs.sort(key=lambda x: (x["branch"] != "upper", -x["n"]))
            log(f"sigma {sig}, round {rounds}: {len(jobs)} Monte Carlo jobs: " + "; ".join(
                f"{S.cell_name(tuple(x['hw']))} {x['pvt']} {x['branch']} chunk {x['chunk']} part {x['part']}"
                for x in jobs))

            def on_mc(r_):
                store.add_mc(r_)
                log(f"{r_['cell']} {r_['pvt']} {r_['branch']} chunk {r_['chunk']} part {r_['part']}: c14 "
                    f"{r_['share'][14]:.4f} c15 {r_['share'][15]:.4f} ({r_['elapsed_s']} s)")
            S.run_pool(S.mc_job, jobs, args.workers, on_mc)
        sels = []
        for x in res:
            y = {k_: v for k_, v in x.items() if not k_.startswith("need_")}
            if x.get("status") == "decided":
                g = next(gg for gg in groups if gg["name"] == x["group"])
                for des, fac in (("U", 1.10), ("M", 1.0), ("Mplus", 1.0)):
                    if x.get(des):
                        y[des]["binding"] = S.binding(sel, x["scenario"], g, x[des]["ks"], fac)
                        b = y[des]["binding"]
                        y[des]["pcm_term_lsb"] = sp.term(b["pair"][0], b["pair"][1], g["col"])
            sels.append(y)
        out["sigmas"].append({"sigma_Ea_meV": sig, "status": status, "rounds": rounds,
                              "elapsed_s": round(time.time() - t1, 1), "selections": sels})
        n_dec = sum(x.get("status") == "decided" for x in res)
        log(f"sigma {sig}: {status}; {n_dec} of {len(res)} selections decided ({time.time() - t1:.0f} s)")
    out.update({"e2_conflicts": store.e2_conflicts, "mc_duplicates": store.duplicates,
                "n_e2_rows_new": len(store.e2_new), "n_mc_new": len(store.mc_new),
                "elapsed_s": round(time.time() - t0, 1)})
    write_json(run / "selections.json", S.s4.clean(out), indent=1)
    return 0


def _ratio(x):
    return x.get("ratio_M") if x.get("status") == "decided" and x.get("U") and x.get("M") else None


def phase_decide(args) -> int:
    cfg = load_cfg()
    cfg_q = json.loads((ROOT / cfg["reuse"]["s4q_config"]).read_text())
    run = ROOT / args.run
    q_run = ROOT / cfg["reuse"]["s4q_run"]
    write_json(run / "run_info_decide.json", {"experiment": "S4t", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg, cfg_q)})
    sel = json.loads((run / "selections.json").read_text())
    q = json.loads((q_run / "selections.json").read_text())["selections"]
    cr = cfg["criteria"]
    targets = cr["targets_lsb"]

    def key(x):
        return (x["scenario"], x["group"], x.get("model_only", False))
    # R1t
    s0 = next(s for s in sel["sigmas"] if s["sigma_Ea_meV"] == 0)
    qd = {key(x): x for x in q if x["scenario"] in ("C", "G") and not x.get("model_only", False)}
    diffs = []
    for x in s0["selections"]:
        if x.get("model_only"):
            continue
        y = qd.get(key(x))
        if y is None:
            diffs.append(f"{key(x)} missing in S4q")
            continue
        for f in ("status",):
            if x.get(f) != y.get(f):
                diffs.append(f"{key(x)} {f} {x.get(f)} vs {y.get(f)}")
        for des in ("U", "M", "Mplus"):
            a_, b_ = (x.get(des) or {}).get("ks"), (y.get(des) or {}).get("ks")
            if a_ != b_:
                diffs.append(f"{key(x)} {des} {a_} vs {b_}")
    n_cmp = sum(1 for x in s0["selections"] if not x.get("model_only"))
    r1 = {"pass": not diffs and n_cmp > 0, "compared": n_cmp, "differences": diffs}

    def gsel(s, scn, mo=False):
        return [x for x in s["selections"] if x["scenario"] == scn and x.get("model_only", False) == mo
                and float(x["group"].split("|")[-1]) in targets]
    labels, table = {}, []
    for scn in cfg["selection"]["scenarios"]:
        base_fail = {x["group"] for x in gsel(s0, scn) if _ratio(x) is not None and _ratio(x) > cr["ratio_max"]}
        exist_up_to, adv_fails = None, []
        for s in sorted(sel["sigmas"], key=lambda s_: s_["sigma_Ea_meV"]):
            xs = gsel(s, scn)
            all_exist = bool(xs) and all(x.get("status") == "decided" and x.get("U") and x.get("M") for x in xs)
            if not all_exist:
                break
            exist_up_to = s["sigma_Ea_meV"]
            for x in xs:
                r_ = _ratio(x)
                if x["group"] not in base_fail and r_ is not None and r_ > cr["ratio_max"]:
                    adv_fails.append(f"{s['sigma_Ea_meV']}:{x['group']}:{r_:.3f}")
        if exist_up_to is None:
            labels[f"Q1t_{scn}"] = f"NO_DESIGN_AT_0_{scn}"
        else:
            labels[f"Q1t_{scn}"] = f"DESIGNS_EXIST_UP_TO_{exist_up_to:g}_{scn}"
        labels[f"Q2t_{scn}"] = (f"ADVANTAGE_HOLDS_WHILE_DESIGNS_EXIST_{scn}" if not adv_fails
                                else f"ADVANTAGE_FAILS_{scn}_" + ",".join(adv_fails))
        s15 = next((s for s in sel["sigmas"] if s["sigma_Ea_meV"] == 15.0), None)
        if s15 is not None:
            ok = [x["group"] for x in gsel(s15, scn) if x.get("status") == "decided" and x.get("U") and x.get("M")]
            labels[f"Q3t_{scn}"] = (f"NO_DESIGN_AT_LITERATURE_SPREAD_{scn}" if not ok
                                    else f"DESIGNS_AT_LITERATURE_SPREAD_{scn}_" + ",".join(ok))
        for s in sel["sigmas"]:
            for mo in (False, True):
                for x in [y for y in s["selections"] if y["scenario"] == scn and y.get("model_only", False) == mo]:
                    row = {"sigma_Ea_meV": s["sigma_Ea_meV"], "scenario": scn, "model_only": mo,
                           "group": x["group"], "status": x.get("status"), "sigma_status": s["status"]}
                    for des in ("U", "M", "Mplus"):
                        d_ = x.get(des)
                        if d_:
                            row[des] = {"ks": d_["ks"], "area": d_["area"],
                                        "e_over_limit": d_["binding"]["e_over_limit"],
                                        "pair": d_["binding"]["pair"], "pcm_term_lsb": d_.get("pcm_term_lsb"),
                                        "limit_lsb": d_["binding"]["limit_lsb"]}
                    row["ratio_M"] = x.get("ratio_M")
                    row["ratio_Mplus"] = x.get("ratio_Mplus")
                    table.append(row)
    # Q4t: largest sigma with U and M per group (Monte Carlo rule)
    q4 = {}
    for scn in cfg["selection"]["scenarios"]:
        for s in sel["sigmas"]:
            for x in gsel(s, scn) + [y for y in s["selections"] if y["scenario"] == scn
                                     and not y.get("model_only", False)
                                     and float(y["group"].split("|")[-1]) not in targets]:
                k_ = f"{scn}|{x['group']}"
                if x.get("status") == "decided" and x.get("U") and x.get("M"):
                    q4[k_] = max(q4.get(k_, -1.0), s["sigma_Ea_meV"])
                else:
                    q4.setdefault(k_, -1.0)
    dec = {"gate": {"R1t": r1}, "labels": labels if r1["pass"] else {},
           "labels_if_gate_passed": labels, "largest_sigma_with_U_and_M": q4,
           "statuses": {str(s["sigma_Ea_meV"]): s["status"] for s in sel["sigmas"]},
           "n_e2_rows_new": sel.get("n_e2_rows_new"), "n_mc_new": sel.get("n_mc_new")}
    write_json(run / "decision.json", S.s4.clean(dec), indent=1)
    write_json(run / "table.json", S.s4.clean({"rows": table}), indent=1)
    print(json.dumps({"R1t": r1["pass"], "labels": labels}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("init")
    a.add_argument("--smoke", action="store_true")
    for name in ("select", "decide"):
        b = sub.add_parser(name)
        b.add_argument("--run", required=True)
        b.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    return {"init": phase_init, "select": phase_select, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    sys.exit(main())
