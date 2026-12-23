"""S4md: Monte Carlo sign-off of the level-14 clipping for the 0.2 and 0.3 LSB selections.

S4mc showed that the clipping model is conservative for the uniformly upsized cells (U: model above the measured share
in 14 of 14 comparisons) and unbiased within about 1 pp for the co-design cells (M), and that two cells lie on the
other side of the 5 % limit as point estimates. Here I apply the S4m (W14) selection rules with the measured clipping
wherever the model is close to the limit:
  - U: at every point where the model c14 exceeds 5 %; M: at every point where it exceeds 4 %;
  - threshold-verify Monte Carlo of both branches (S4mc procedure), 2000 instances per branch; a branch whose Wilson
    95 % interval contains 5 % is extended by 6000 instances; the cell passes the point if the larger branch share
    (pooled where extended) is at most 5 %;
  - rows far above the limit in the model are not simulated (U above 8 %, M above 6 %) and fail;
  - everything else (error limits, feasibility, energy cap and ties on the worst-case E') as in S4m.
The search is adaptive: rows are evaluated at the 25 points when first needed, and Monte Carlo runs in rounds until
every selection is decided. Monte Carlo already run in S4mc counts as the first 2000 instances of its cell and point.

    python experiments/S4md_mc_signoff.py init [--smoke]
    python experiments/S4md_mc_signoff.py run --run results/S4md_<stamp> [--workers 2]
    python experiments/S4md_mc_signoff.py decide --run results/S4md_<stamp>
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4mc_check as C  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

M, j, h = C.M, C.j, C.h
CFG_PATH = ROOT / "experiments" / "S4md_config.json"
PROTOCOL = ROOT / "experiments" / "S4md_protocol.md"
TOP = C.TOP
LIMIT = C.CLIP_MAX
BRANCHES = ("lower", "upper")
EV_FIELDS = ["area_um2", "energy_fJ", "e2_fJ", "e_cell", "e14", "e_cell_nl", "e14_nl", "c13", "c14", "c15"]


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), PROTOCOL]
    out = {str(p.relative_to(ROOT)): sha256_file(p) for p in files}
    out.update(C.hashes(C.load_cfg()))
    s4mc = ROOT / cfg["reuse"]["s4mc_run"]
    for name in ("candidates.json", "mc_selected.json", "mc_rejected.json", "decision.json"):
        out[str((s4mc / name).relative_to(ROOT))] = sha256_file(s4mc / name)
    return out


def hw_key(key) -> tuple:
    """Clipping depends on the hardware only (D, pull-down, inverter, divider), not on the node or the family label."""
    fam, node, d, k, inv, w, l = key
    return (float(d), float(k), inv, float(w), float(l))


def cell_name(hw: tuple) -> str:
    d, k, inv, w, l = hw
    return f"D{d:g}|k{k:g}|{inv}|{w:g}/{l:g}"


def tt_space(cfg: dict) -> Dict[str, dict]:
    out = {}
    for x in csv.DictReader(open(ROOT / cfg["reuse"]["s4m_run"] / "space_tt.csv", encoding="utf-8")):
        for q in M.NUMS:
            x[q] = float(x[q])
        out[C.key_str(C.key_of(x))] = x
    return out


# --------------------------------------------------------------------------------------------- caches
class Store:
    """Evaluations at the 25 points (S4mc CSVs plus rows evaluated here) and Monte Carlo records (S4mc plus here)."""

    def __init__(self, cfg: dict, run: Path, tags: List[str]):
        self.cfg, self.run, self.tags = cfg, run, tags
        s4mc = ROOT / cfg["reuse"]["s4mc_run"]
        ev = C.read_eval(s4mc, tags)
        self.ev: Dict[str, List[dict]] = {}
        for ks in ev[tags[0]]:
            self.ev[ks] = [ev[tg][ks] for tg in tags]
        self.ev_new_path = run / "eval_new.json"
        self.ev_new = json.loads(self.ev_new_path.read_text()) if self.ev_new_path.exists() else {}
        for ks, recs in self.ev_new.items():
            self.ev[ks] = recs
        self.mc_path = run / "mc.json"
        self.mc_new = json.loads(self.mc_path.read_text())["rows"] if self.mc_path.exists() else []
        self.mc_s4mc = []
        for part in ("selected", "rejected"):
            for x in json.loads((s4mc / f"mc_{part}.json").read_text())["rows"]:
                hw = tuple(x["hw"][1:3]) + (x["hw"][3],) + tuple(x["hw"][4:6])
                hw = (float(hw[0]), float(hw[1]), hw[2], float(hw[3]), float(hw[4]))
                self.mc_s4mc.append({"hw": list(hw), "pvt": x["pvt"], "branch": x["branch"], "chunk": 0,
                                     "n": x["n"], "n_valid": x["n_valid"], "n_clipped": x["n_clipped"],
                                     "model": x["model"], "invalid_frac": x["invalid_frac"],
                                     "nominal_vsp_diff_V": x["nominal_vsp_diff_V"], "source": "S4mc"})
        self.index()

    def index(self) -> None:
        """(hw, point) -> branch -> chunk -> part -> record. An S4mc record is part 0 of chunk 0 and holds the whole
        chunk (2000 instances); new chunks are split into parts so that both processes stay busy."""
        self.mc: Dict[tuple, Dict[str, Dict[int, Dict[int, dict]]]] = {}
        for x in self.mc_s4mc + self.mc_new:
            hw = tuple(x["hw"][:2]) + (x["hw"][2],) + tuple(x["hw"][3:5])
            hw = (float(hw[0]), float(hw[1]), hw[2], float(hw[3]), float(hw[4]))
            self.mc.setdefault((hw, x["pvt"]), {}).setdefault(x["branch"], {}).setdefault(
                int(x["chunk"]), {})[int(x.get("part", 0))] = x

    def save_eval(self) -> None:
        write_json(self.ev_new_path, self.ev_new)

    def add_mc(self, rec: dict) -> None:
        self.mc_new.append(rec)
        write_json(self.mc_path, C.s4.clean({"rows": self.mc_new}), indent=1)
        self.index()


def eval_row(evr, tags: List[str], key: tuple) -> List[dict]:
    """The S4mc evaluation of one row at the 25 points (same quantities as eval_<point>.csv)."""
    out = []
    for tg in tags:
        m = evr.model(tg, 0.0)
        fam, node, d, k, inv, w, l = key
        rec = dict(zip(C.KEYF, key))
        y = evr.row(tg, 0.0, key)
        if y is None:
            rec["feasible"] = False
            out.append(rec)
            continue
        geo = (w, l)
        cl = np.asarray(m.clip_levels("L6T", geo, inv, k, d), float)
        pc = np.asarray(m.clip_upper_offset(geo, geo, inv, k, d)[0], float)
        clv = np.where(np.isfinite(pc), np.maximum(cl, pc), np.inf)
        rec.update({"feasible": True, "area_um2": y["area_um2"], "energy_fJ": y["energy_fJ"],
                    "e2_fJ": evr.e2(tg, 0.0, key), "e_cell": y["e_cell"], "e14": y["e14"], "e_cell_nl": y["e_cell_nl"],
                    "e14_nl": y["e14_nl"], "c13": float(clv[13]), "c14": y["c14"], "c15": y["p_clip_top_c"]})
        out.append(rec)
    return out


# --------------------------------------------------------------------------------------------- decisions
def chunk_state(rec_b: dict, chunk: int, n: int, part_size: int):
    """(complete, n_clipped, n_valid, missing parts) of one chunk of one branch at level 14."""
    parts = rec_b.get(chunk, {})
    if chunk == 0 and 0 in parts and int(parts[0]["n"]) == n:
        x = parts[0]
        return True, x["n_clipped"][TOP], x["n_valid"][TOP], []
    sizes = [min(part_size, n - i * part_size) for i in range(math.ceil(n / part_size))]
    missing = [(p, s) for p, s in enumerate(sizes) if p not in parts]
    if missing:
        return False, 0, 0, missing
    return True, sum(parts[p]["n_clipped"][TOP] for p in range(len(sizes))), \
        sum(parts[p]["n_valid"][TOP] for p in range(len(sizes))), []


def mc_point(store: Store, cfg: dict, hw: tuple, tg: str, n0: int, n1: int, part_size: int):
    """Returns ('pass' | 'fail' | 'pending', jobs needed). Larger branch decides; see the module docstring."""
    rec = store.mc.get((hw, tg), {})
    jobs, c0 = [], {}
    for b in BRANCHES:
        done, nc, nv, missing = chunk_state(rec.get(b, {}), 0, n0, part_size)
        jobs += [(hw, tg, b, 0, p, s) for p, s in missing]
        c0[b] = (nc, nv)
    if jobs:
        return "pending", jobs
    w0 = {b: C.wilson(*c0[b]) for b in BRANCHES}
    if any(w[0] > LIMIT for w in w0.values()):
        return "fail", []
    if all(w[1] < LIMIT for w in w0.values()):
        return "pass", []
    ext = [b for b in BRANCHES if w0[b][0] <= LIMIT <= w0[b][1]]
    shares = []
    for b in BRANCHES:
        nc, nv = c0[b]
        if b in ext:
            done, nc1, nv1, missing = chunk_state(rec[b], 1, n1, part_size)
            jobs += [(hw, tg, b, 1, p, s) for p, s in missing]
            nc, nv = nc + nc1, nv + nv1
        shares.append(nc / max(nv, 1))
    if jobs:
        return "pending", jobs
    return ("pass" if max(shares) <= LIMIT else "fail"), []


def row_clip(store: Store, cfg: dict, fam: str, key: tuple, recs: List[dict], tags: List[str], n0: int, n1: int,
             part_size: int, model_only: bool = False):
    c = [x["c14"] for x in recs]
    if model_only:
        return ("pass" if max(c) <= LIMIT else "fail"), []
    if max(c) > cfg["cutoff"][fam]:
        return "fail", []
    band = sorted(((cv, tg) for cv, tg in zip(c, tags) if cv > cfg["band"][fam]), key=lambda t: (-t[0], t[1]))
    for cv, tg in band:
        st, jobs = mc_point(store, cfg, hw_key(key), tg, n0, n1, part_size)
        if st != "pass":
            return st, jobs
    return "pass", []


def select_group(store: Store, cfg: dict, g: dict, tags: List[str], guard: dict, n0: int, n1: int, part_size: int,
                 model_only: bool = False) -> dict:
    """One group (variant, target): U first, then M under the energy cap of U. Returns the selections or what is
    still needed (row evaluations or Monte Carlo jobs)."""
    col = C.VARIANTS[g["variant"]]
    r = g["target_lsb"]
    need_eval, need_mc = [], []
    out = {"group": g["name"], "U": None, "M": None, "status": "pending"}

    def search(fam, pool, lim, cap, area_max, batch):
        i = 0
        while i < len(pool):
            a0 = pool[i]["area_um2"]
            if a0 > area_max + 1e-12:
                return "none"
            level = [e for e in pool[i:] if abs(e["area_um2"] - a0) <= 1e-12]
            i += len(level)
            missing = [e["ks"] for e in level if e["ks"] not in store.ev]
            if missing:
                ahead = [e["ks"] for e in pool[i - len(level):] if e["ks"] not in store.ev
                         and e["area_um2"] <= area_max + 1e-12][:batch]
                need_eval.extend(ahead)
                return "pending"
            passing, pending = [], False
            for e in level:
                recs = store.ev[e["ks"]]
                if not all(x["feasible"] for x in recs):
                    continue
                if max(x[col] for x in recs) > lim * guard[recs[0]["node"]]:
                    continue
                e2 = max(x["e2_fJ"] for x in recs)
                if e2 > cap:
                    continue
                st, jobs = row_clip(store, cfg, fam, tuple(e["key"]), recs, tags, n0, n1, part_size, model_only)
                if st == "pass":
                    passing.append({"ks": e["ks"], "area": recs[0]["area_um2"], "e2_wc": e2,
                                    "clip_model_max": max(x["c14"] for x in recs)})
                elif st == "pending":
                    pending = True
                    need_mc.extend(jobs)
            if pending:
                return "pending"
            if passing:
                return min(passing, key=lambda t: t["e2_wc"])
        return "none"

    u = search("U", g["U_pool"], 1.10 * r, math.inf, g["U_area_max"], 8)
    if u in ("pending",):
        out.update({"need_eval": need_eval, "need_mc": need_mc})
        return out
    out["U"] = None if u == "none" else u
    if out["U"] is None:
        out.update({"status": "no_U", "need_eval": [], "need_mc": []})
        return out
    m_ = search("M", g["M_pool"], r, out["U"]["e2_wc"], out["U"]["area"], 12)
    if m_ == "pending":
        out.update({"need_eval": need_eval, "need_mc": need_mc})
        return out
    out["M"] = None if m_ == "none" else m_
    out["ratio"] = (out["M"]["area"] / out["U"]["area"]) if out["M"] else None
    out.update({"status": "decided", "need_eval": [], "need_mc": []})
    return out


# --------------------------------------------------------------------------------------------- Monte Carlo worker
def mc_job(job: dict) -> dict:
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    m = j.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, job["pvt"])
    d, k, inv, w, l = job["hw"]
    t0 = time.time()
    r = C.mc_clip(m, job["branch"], {"d_v": d, "k": k, "inv": inv, "w": w, "l": l}, job["n"], job["seed"])
    r.update({"hw": list(job["hw"]), "cell": cell_name(tuple(job["hw"])), "pvt": job["pvt"], "chunk": job["chunk"],
              "part": job["part"], "seed": job["seed"], "source": "S4md", "elapsed_s": round(time.time() - t0, 1)})
    return r


# --------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    tt = tt_space(cfg)
    guard = C.guard_of(C.load_cfg())
    ref = C.s4m_rows(C.load_cfg())
    groups = []
    for v, r in cfg["groups"]:
        if args.smoke and (v, r) != tuple(cfg["smoke"]["group"]):
            continue
        col = C.VARIANTS[v]
        r_ = next(x for x in ref[v] if abs(x["target_lsb"] - r) < 1e-12)
        pools = {}
        for fam, lf in (("U", 1.10), ("M", 1.0)):
            pool = [x for x in tt.values() if x["family"] == fam and x[col] <= lf * r * guard[x["node"]]
                    and x["c14"] <= cfg["pool_tt_c14_max"][fam]]
            if fam == "U":
                pool = [x for x in pool if x["area_um2"] <= r_["U"]["area_um2"] + 1e-12]
            pool.sort(key=lambda x: (x["area_um2"], C.key_str(C.key_of(x))))
            pools[fam] = [{"ks": C.key_str(C.key_of(x)), "key": list(C.key_of(x)), "area_um2": x["area_um2"]}
                          for x in pool]
        sel = {fam: C.key_str((fam, r_[fam]["node"], float(r_[fam]["d_v"]), float(r_[fam]["k"]), r_[fam]["inv"],
                                float(r_[fam]["div"][0]), float(r_[fam]["div"][1]))) for fam in ("U", "M")}
        groups.append({"name": f"{v}|{r:g}", "variant": v, "target_lsb": r, "U_pool": pools["U"], "M_pool": pools["M"],
                       "U_area_max": r_["U"]["area_um2"], "s4m": {"U": sel["U"], "M": sel["M"],
                                                                  "ratio": r_["area_ratio"]}})
    write_json(run / "groups.json", {"groups": groups}, indent=1)
    write_json(run / "config_used.json", cfg)
    write_json(run / "run_info_init.json", {"experiment": "S4md", "phase": "init", "smoke": bool(args.smoke),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg),
                                            "pool_sizes": {g["name"]: [len(g["U_pool"]), len(g["M_pool"])]
                                                           for g in groups}})
    print(run.relative_to(ROOT))
    return 0


def phase_run(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    smoke = "_smoke" in run.name
    log = make_logger(run / "run.log")
    info = {"experiment": "S4md", "phase": "run", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg), "workers": args.workers}
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    tags = j.all_tags(jcfg)
    guard = C.guard_of(C.load_cfg())
    groups = json.loads((run / "groups.json").read_text())["groups"]
    store = Store(cfg, run, tags)
    mcfg = cfg["monte_carlo"]
    n0, n1 = (cfg["smoke"]["n_first"], cfg["smoke"]["n_extension"]) if smoke else (mcfg["n_first"], mcfg["n_extension"])
    part_size = cfg["smoke"]["part_size"] if smoke else mcfg["part_size"]
    max_cp = cfg["smoke"]["max_cellpoints"] if smoke else cfg["max_mc_cellpoints"]
    evr = None
    # rows the model-only replay (check R1d) needs: the whole U pool and the M pool up to the S4m M selection
    first = []
    for g in groups:
        m_area = store.ev[g["s4m"]["M"]][0]["area_um2"] if g["s4m"]["M"] in store.ev else math.inf
        first += [e["ks"] for e in g["U_pool"]] + [e["ks"] for e in g["M_pool"] if e["area_um2"] <= m_area + 1e-12]
    pending_eval = [ks for ks in dict.fromkeys(first) if ks not in store.ev]
    if smoke:
        pending_eval = pending_eval[:cfg["smoke"]["max_eval_rows"]]
    rounds = 0
    t0 = time.time()
    status = "decided"
    while True:
        if pending_eval:
            if evr is None:
                evr = M.Evaluator(jcfg, cfg4, e3b, p0cfg, log, h.occupancy(gcfg))
            for ks in pending_eval:
                key = tuple(ks.split("|"))
                key = (key[0], key[1], float(key[2]), float(key[3]), key[4], float(key[5]), float(key[6]))
                t1 = time.time()
                recs = eval_row(evr, tags, key)
                store.ev_new[ks] = recs
                store.ev[ks] = recs
                store.save_eval()
                feas = all(x["feasible"] for x in recs)
                cmax = max(x["c14"] for x in recs) if feas else math.nan
                log(f"eval {ks}: feasible {feas}, c14 max {cmax:.4f} ({time.time() - t1:.0f} s)")
            pending_eval = []
        res = [select_group(store, cfg, g, tags, guard, n0, n1, part_size) for g in groups]
        need_eval = [ks for x in res for ks in x.get("need_eval", []) if ks not in store.ev]
        need_mc = {}
        for x in res:
            for hw, tg, b, ch, p, n in x.get("need_mc", []):
                need_mc[(hw, tg, b, ch, p)] = n
        if smoke and len(store.ev_new) >= cfg["smoke"]["max_eval_rows"]:
            need_eval = []
        if need_eval:
            pending_eval = list(dict.fromkeys(need_eval))
            continue
        if not need_mc:
            status = "decided" if all(x["status"] in ("decided", "no_U") for x in res) else "stopped"
            break
        simulated = {(tuple(x["hw"]), x["pvt"]) for x in store.mc_new} | {(k_[0], k_[1]) for k_ in need_mc}
        n_new_cp = len(simulated)
        if n_new_cp > max_cp:
            log(f"budget: {n_new_cp} simulated cell-points would exceed {max_cp}; stopping")
            status = "budget_exceeded"
            break
        rounds += 1
        jobs = []
        for (hw, tg, b, ch, p), n in sorted(need_mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2],
                                                                             kv[0][3], kv[0][4])):
            seed = [mcfg["base_seed"], zlib.crc32(cell_name(hw).encode()), tags.index(tg), BRANCHES.index(b), ch, p]
            jobs.append({"hw": list(hw), "pvt": tg, "branch": b, "chunk": ch, "part": p, "n": n, "seed": seed})
        # longest jobs first (upper branch, larger parts) so that the two processes finish together
        jobs.sort(key=lambda x: (x["branch"] != "upper", -x["n"]))
        log(f"round {rounds}: {len(jobs)} Monte Carlo jobs: " +
            "; ".join(f"{cell_name(tuple(x['hw']))} {x['pvt']} {x['branch']} chunk {x['chunk']} part {x['part']} "
                      f"n {x['n']}" for x in jobs))
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(mc_job, x): x for x in jobs}
            for f in as_completed(futs):
                r = f.result()
                store.add_mc(r)
                w = C.wilson(r["n_clipped"][TOP], r["n_valid"][TOP])
                log(f"{r['cell']} {r['pvt']} {r['branch']} chunk {r['chunk']} part {r['part']}: c14 MC {r['share'][TOP]:.4f} "
                    f"[{w[0]:.4f}, {w[1]:.4f}] model {r['model'][TOP]:.4f}; invalid {r['invalid_frac']:.4f}; "
                    f"nominal {r['nominal_vsp_diff_V']:.1e} V ({r['elapsed_s']} s)")
    for x in res:
        if x["status"] == "decided":
            log(f"{x['group']}: U {x['U']['ks']} {x['U']['area']:.3f}; M "
                f"{x['M']['ks'] + ' %.3f' % x['M']['area'] if x['M'] else 'none'}; ratio {x.get('ratio')}")
        else:
            log(f"{x['group']}: {x['status']}")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "status": status, "rounds": rounds, "rows_evaluated": len(store.ev_new),
                 "mc_records_new": len(store.mc_new)})
    write_json(run / "run_info_run.json", info)
    return 0


def phase_decide(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    smoke = "_smoke" in run.name
    log = make_logger(run / "decide.log")
    jcfg, *_ = j.load_cfgs()
    tags = j.all_tags(jcfg)
    guard = C.guard_of(C.load_cfg())
    groups = json.loads((run / "groups.json").read_text())["groups"]
    store = Store(cfg, run, tags)
    mcfg = cfg["monte_carlo"]
    n0, n1 = (cfg["smoke"]["n_first"], cfg["smoke"]["n_extension"]) if smoke else (mcfg["n_first"], mcfg["n_extension"])
    part_size = cfg["smoke"]["part_size"] if smoke else mcfg["part_size"]
    tt = tt_space(cfg)
    checks = {}
    # R1d: the same selection code with the model only reproduces the S4m selections
    r1 = []
    for g in groups:
        x = select_group(store, cfg, g, tags, guard, n0, n1, part_size, model_only=True)
        ok = x["status"] == "decided" and x["U"] and x["M"] and x["U"]["ks"] == g["s4m"]["U"] and \
            x["M"]["ks"] == g["s4m"]["M"]
        r1.append({"group": g["name"], "status": x["status"], "U": x["U"]["ks"] if x.get("U") else None,
                   "M": x["M"]["ks"] if x.get("M") else None, "s4m": g["s4m"], "pass": bool(ok)})
    checks["R1d"] = all(x["pass"] for x in r1)
    # R2d: every new Monte Carlo record
    r2 = [x for x in store.mc_new if x["nominal_vsp_diff_V"] > 1e-6 or x["invalid_frac"] > 0.01]
    checks["R2d"] = not r2
    # R3d: rows evaluated here reproduce the S4m tt space at tt27; all S4mc Monte Carlo rows present
    worst = 0.0
    pairs = (("area_um2", "area_um2"), ("energy_fJ", "energy_fJ"), ("e_cell", "e_cell"), ("c15", "p_clip_top_c"),
             ("e14", "e14"), ("c14", "c14"), ("e_cell_nl", "e_cell_nl"), ("e14_nl", "e14_nl"))
    it = tags.index(j.TT)
    for ks, recs in store.ev_new.items():
        x, y = recs[it], tt[ks]
        if not x["feasible"]:
            worst = math.inf
            continue
        worst = max([worst] + [abs(float(x[a]) - float(y[b])) for a, b in pairs])
    checks["R3d"] = worst <= 1e-12 and len(store.mc_s4mc) == 26
    # selections with the Monte Carlo sign-off
    res = [select_group(store, cfg, g, tags, guard, n0, n1, part_size) for g in groups]
    complete = all(x["status"] == "decided" for x in res)
    rows = []
    for g, x in zip(groups, res):
        rows.append({"group": g["name"], "status": x["status"], "U": x.get("U"), "M": x.get("M"),
                     "ratio": x.get("ratio"), "ratio_s4m": g["s4m"]["ratio"]})
    fails = [x["group"] for x in rows if x["status"] != "decided" or x["ratio"] is None or x["ratio"] > cfg["ratio_max"]]
    if not (checks["R1d"] and checks["R2d"] and checks["R3d"]):
        d1 = "CHECKS_FAILED"
    elif not complete:
        d1 = "INCOMPLETE"
    else:
        d1 = "ADVANTAGE_HOLDS_UNDER_MC_SIGNOFF" if not fails else \
            "ADVANTAGE_FAILS_UNDER_MC_SIGNOFF_" + "_".join(f.replace("|", "_") for f in fails)
    # report: every simulated cell-point, model decision against Monte Carlo decision
    agree = []
    for (hw, tg), rec in sorted(store.mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
        st, _ = mc_point(store, cfg, hw, tg, n0, n1, part_size)
        if st == "pending":
            continue
        model = max(next(iter(rec[b][0].values()))["model"][TOP] for b in rec if 0 in rec[b])
        share = {}
        for b in rec:
            nc = sum(v["n_clipped"][TOP] for ch in rec[b].values() for v in ch.values())
            nv = sum(v["n_valid"][TOP] for ch in rec[b].values() for v in ch.values())
            share[b] = {"n": nv, "share": nc / max(nv, 1), "wilson95": C.wilson(nc, nv)}
        agree.append({"cell": cell_name(hw), "pvt": tg, "model_c14": model, "model_pass": model <= LIMIT,
                      "mc_decision": st, "branches": share})
    out = {"checks": checks, "R1d": r1, "R2d_failures": r2[:20], "R3d_max_diff": worst, "selections": rows,
           "decision": d1, "model_vs_mc": agree,
           "n_rows_evaluated_here": len(store.ev_new), "n_mc_records_here": len(store.mc_new)}
    write_json(run / "decision.json", C.s4.clean(out), indent=1)
    log(f"checks {checks}; {d1}")
    for x in rows:
        log(f"{x['group']}: {x['status']}; U {x['U']['ks'] if x['U'] else None}; "
            f"M {x['M']['ks'] if x['M'] else None}; ratio {x['ratio']} (S4m {x['ratio_s4m']:.4f})")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    p = sub.add_parser("init")
    p.add_argument("--smoke", action="store_true")
    p = sub.add_parser("run")
    p.add_argument("--run", required=True)
    p.add_argument("--workers", type=int, default=2)
    p = sub.add_parser("decide")
    p.add_argument("--run", required=True)
    args = ap.parse_args()
    return {"init": phase_init, "run": phase_run, "decide": phase_decide}[args.phase](args)


if __name__ == "__main__":
    raise SystemExit(main())
