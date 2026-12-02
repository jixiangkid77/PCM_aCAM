"""S4me: Monte Carlo sign-off of the level-15 clipping for the 25-point selections with all 16 levels programmed.

S4j selected, over 25 PVT points with level 15 programmed, a uniformly upsized baseline of 21.925 um2 and an
equal-divider co-design of 13.185 um2 at 0.2 and 0.3 LSB (ratio 0.601), with the clipping of the top level (c15)
taken from the clipping model. S4mc and S4md showed that this model overestimates the baseline's clipping. Here the
S4md sign-off is applied to the S4j selections at level 15:
  - U: Monte Carlo at every point where the model c15 exceeds 5 %; M: where it exceeds 4 %; rows above 8 % (U) or
    6 % (M) at any point fail without simulation;
  - threshold-verify Monte Carlo of both branches (S4mc procedure), counted at level 15; 2000 instances per branch,
    extended by 6000 where the Wilson 95 % interval contains 5 %; the larger branch share decides;
  - otherwise the S4j rules: error e_cell (linear read) or e_cell|<grid> (nonlinear grid, joint selection),
    feasibility at all 25 points, U limit 1.10 r guard, M limit r guard, energy cap E'(M) <= E'(U), ties on the
    worst-case E' (inverter energy at every point as in the S4j decide phase).
Row values come from the S4j spaces; the worst-case energy of a row is computed when first needed.

    python experiments/S4me_mc_signoff.py init [--smoke]
    python experiments/S4me_mc_signoff.py run --run results/S4me_<stamp> [--workers 2]
    python experiments/S4me_mc_signoff.py decide --run results/S4me_<stamp>
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4mc_check as C  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

j, h = C.j, C.h
CFG_PATH = ROOT / "experiments" / "S4me_config.json"
PROTOCOL = ROOT / "experiments" / "S4me_protocol.md"
LIMIT = C.CLIP_MAX
BRANCHES = ("lower", "upper")
TT = j.TT


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


TOP = load_cfg()["top_level"]


def hashes(cfg: dict, tags: List[str]) -> Dict[str, str]:
    files = [CFG_PATH, Path(__file__).resolve(), PROTOCOL, ROOT / "experiments" / "S4mc_check.py",
             ROOT / "experiments" / "S4md_mc_signoff.py", ROOT / cfg["reuse"]["s4j_script"],
             ROOT / cfg["reuse"]["s4j_config"], ROOT / "experiments" / "S4h_pvt_pcm.py",
             ROOT / "experiments" / "S4_config.json", ROOT / "experiments" / "S4b_cell_system.py"]
    out = {str(p.relative_to(ROOT)): sha256_file(p) for p in files}
    s4j = ROOT / cfg["reuse"]["s4j_run"]
    for name in [f"space_{tg}.csv" for tg in tags] + ["wc_selection.json", "joint_selection.json",
                                                     "decision_design.json"]:
        out[str((s4j / name).relative_to(ROOT))] = sha256_file(s4j / name)
    return out


def key_str(key) -> str:
    return "|".join(f"{v:g}" if isinstance(v, float) else str(v) for v in key)


def hw_key(key) -> tuple:
    """Clipping depends on the hardware only (D, pull-down, inverter, divider), not on the node or the family."""
    fam, node, d, k, inv, w, l = key
    return (float(d), float(k), inv, float(w), float(l))


def cell_name(hw: tuple) -> str:
    d, k, inv, w, l = hw
    return f"D{d:g}|k{k:g}|{inv}|{w:g}/{l:g}"


def guard_of() -> dict:
    return json.loads((ROOT / "experiments" / "S4_config.json").read_text())["cell_model"]["guards"]


def group_defs(cfg: dict, jcfg: dict) -> List[dict]:
    out = [{"name": f"linear|{r:g}", "kind": "linear", "ecol": "e_cell", "target_lsb": r}
           for r in cfg["groups"]["linear"]]
    for g in j.nl_grid(jcfg):
        lab = h.nl_label(*g)
        out += [{"name": f"{lab}|{r:g}", "kind": "joint", "grid": lab, "ecol": f"e_cell|{lab}", "target_lsb": r}
                for r in cfg["groups"]["joint_grid_targets"]]
    return out


# --------------------------------------------------------------------------------------------- caches
class Store:
    """Row values at the 25 points (S4j spaces), worst-case energies computed here, Monte Carlo records here."""

    def __init__(self, cfg: dict, run: Path, tags: List[str]):
        self.cfg, self.run, self.tags = cfg, run, tags
        s4j = ROOT / cfg["reuse"]["s4j_run"]
        sp = {tg: j.read_space(s4j / f"space_{tg}.csv") for tg in tags}
        keys = set.intersection(*[set(v) for v in sp.values()])
        self.rows: Dict[str, List[dict]] = {key_str(k): [sp[tg][k] for tg in tags] for k in keys}
        self.tt = {key_str(k): x for k, x in sp[TT].items()}
        self.e2_path = run / "energy.json"
        self.e2: Dict[str, List[float]] = json.loads(self.e2_path.read_text()) if self.e2_path.exists() else {}
        self.mc_path = run / "mc.json"
        self.mc_new = json.loads(self.mc_path.read_text())["rows"] if self.mc_path.exists() else []
        self.index()

    def index(self) -> None:
        """(hw, point) -> branch -> chunk -> part -> record."""
        self.mc: Dict[tuple, Dict[str, Dict[int, Dict[int, dict]]]] = {}
        for x in self.mc_new:
            hw = (float(x["hw"][0]), float(x["hw"][1]), x["hw"][2], float(x["hw"][3]), float(x["hw"][4]))
            self.mc.setdefault((hw, x["pvt"]), {}).setdefault(x["branch"], {}).setdefault(
                int(x["chunk"]), {})[int(x["part"])] = x

    def save_e2(self) -> None:
        tmp = self.e2_path.with_suffix(".tmp")
        write_json(tmp, self.e2)
        tmp.replace(self.e2_path)

    def add_mc(self, rec: dict) -> None:
        self.mc_new.append(rec)
        tmp = self.mc_path.with_suffix(".tmp")
        write_json(tmp, C.s4.clean({"rows": self.mc_new}), indent=1)
        tmp.replace(self.mc_path)
        self.index()


# --------------------------------------------------------------------------------------------- workers
_MODELS: Dict[tuple, object] = {}


def _model(tag: str, use: str):
    """One model per point and use: the energy models hold only the stored V_Y* of the inverters, so the Monte Carlo
    keeps models of its own."""
    if (tag, use) not in _MODELS:
        jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
        _MODELS[(tag, use)] = j.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, tag)
    return _MODELS[(tag, use)]


def energy_job(job: dict) -> dict:
    """Energy with the inverter energy at every point (S4j decide phase: stored V_Y* of the row at that point)."""
    out = []
    for tg, y in zip(job["tags"], job["rows"]):
        m = _model(tg, "energy")
        m._ys.setdefault((y["inv"], y["k"]), {"vy_star_nom": y["v_sp_UINV"]})
        out.append(y["energy_fJ"] + m.inv_energy(y["inv"], y["k"], (y["w"], y["l"]), y["d_v"], y["node"]))
    return {"ks": job["ks"], "e2": out}


def mc_job(job: dict) -> dict:
    m = _model(job["pvt"], "mc")
    d, k, inv, w, l = job["hw"]
    t0 = time.time()
    r = C.mc_clip(m, job["branch"], {"d_v": d, "k": k, "inv": inv, "w": w, "l": l}, job["n"], job["seed"])
    r.update({"hw": list(job["hw"]), "cell": cell_name(tuple(job["hw"])), "pvt": job["pvt"], "chunk": job["chunk"],
              "part": job["part"], "seed": job["seed"], "source": "S4me", "elapsed_s": round(time.time() - t0, 1)})
    return r


# --------------------------------------------------------------------------------------------- decisions
def chunk_state(rec_b: dict, chunk: int, n: int, part_size: int):
    """(complete, n_clipped, n_valid, missing parts) of one chunk of one branch at the top level."""
    parts = rec_b.get(chunk, {})
    sizes = [min(part_size, n - i * part_size) for i in range(math.ceil(n / part_size))]
    missing = [(p, s) for p, s in enumerate(sizes) if p not in parts]
    if missing:
        return False, 0, 0, missing
    return True, sum(parts[p]["n_clipped"][TOP] for p in range(len(sizes))), \
        sum(parts[p]["n_valid"][TOP] for p in range(len(sizes))), []


def mc_point(store: Store, hw: tuple, tg: str, n0: int, n1: int, part_size: int):
    """('pass' | 'fail' | 'pending', jobs needed); the larger branch decides."""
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


def clip_cut(cfg: dict, fam: str, recs: List[dict], model_only: bool) -> bool:
    """True if the row fails clipping without Monte Carlo."""
    c = max(x["p_clip_top_c"] for x in recs)
    return c > (LIMIT if model_only else cfg["cutoff"][fam])


def row_clip(store: Store, cfg: dict, fam: str, key: tuple, recs: List[dict], n0: int, n1: int, part_size: int,
             model_only: bool = False):
    if clip_cut(cfg, fam, recs, model_only):
        return "fail", []
    if model_only:
        return "pass", []
    c = [x["p_clip_top_c"] for x in recs]
    band = sorted(((cv, tg) for cv, tg in zip(c, store.tags) if cv > cfg["band"][fam]), key=lambda t: (-t[0], t[1]))
    for cv, tg in band:
        st, jobs = mc_point(store, hw_key(key), tg, n0, n1, part_size)
        if st != "pass":
            return st, jobs
    return "pass", []


def select_group(store: Store, cfg: dict, g: dict, guard: dict, n0: int, n1: int, part_size: int,
                 model_only: bool = False) -> dict:
    """One group: U first, then M under the energy cap of U. Returns the selections or what is still needed
    (worst-case energies or Monte Carlo jobs)."""
    col, r = g["ecol"], g["target_lsb"]
    need_e2, need_mc = [], []
    out = {"group": g["name"], "U": None, "M": None, "status": "pending"}

    def usable(e, fam, lim):
        recs = store.rows.get(e["ks"])
        if recs is None:  # infeasible at some point
            return None
        if max(x[col] for x in recs) > lim * guard[recs[0]["node"]]:
            return None
        if clip_cut(cfg, fam, recs, model_only):
            return None
        return recs

    def search(fam, pool, lim, cap, area_max, batch):
        i = 0
        while i < len(pool):
            a0 = pool[i]["area_um2"]
            if a0 > area_max + 1e-12:
                return "none"
            level = [e for e in pool[i:] if abs(e["area_um2"] - a0) <= 1e-12]
            i += len(level)
            cand = [(e, recs) for e in level for recs in [usable(e, fam, lim)] if recs is not None]
            if any(e["ks"] not in store.e2 for e, _ in cand):
                ahead = []
                for e in pool[i - len(level):]:
                    if e["area_um2"] > area_max + 1e-12 or len(ahead) >= batch:
                        break
                    if e["ks"] not in store.e2 and usable(e, fam, lim) is not None:
                        ahead.append(e["ks"])
                need_e2.extend(ahead)
                return "pending"
            passing, pending = [], False
            for e, recs in cand:
                e2 = max(store.e2[e["ks"]])
                if e2 > cap:
                    continue
                st, jobs = row_clip(store, cfg, fam, tuple(e["key"]), recs, n0, n1, part_size, model_only)
                if st == "pass":
                    passing.append({"ks": e["ks"], "area": recs[0]["area_um2"], "e2_wc": e2,
                                    "clip_model_max": max(x["p_clip_top_c"] for x in recs)})
                elif st == "pending":
                    pending = True
                    need_mc.extend(jobs)
            if pending:
                return "pending"
            if passing:
                return min(passing, key=lambda t: t["e2_wc"])
        return "none"

    u = search("U", g["U_pool"], 1.10 * r, math.inf, g["U_area_max"], 8)
    if u == "pending":
        out.update({"need_e2": need_e2, "need_mc": need_mc})
        return out
    out["U"] = None if u == "none" else u
    if out["U"] is None:
        out.update({"status": "no_U", "need_e2": [], "need_mc": []})
        return out
    m_ = search("M", g["M_pool"], r, out["U"]["e2_wc"], out["U"]["area"], 12)
    if m_ == "pending":
        out.update({"need_e2": need_e2, "need_mc": need_mc})
        return out
    out["M"] = None if m_ == "none" else m_
    out["ratio"] = (out["M"]["area"] / out["U"]["area"]) if out["M"] else None
    out.update({"status": "decided", "need_e2": [], "need_mc": []})
    return out


# --------------------------------------------------------------------------------------------- phases
def s4j_selection(cfg: dict) -> Dict[str, dict]:
    """The S4j selections per group name: main (J3) for the linear read, joint (J4) per grid label."""
    s4j = ROOT / cfg["reuse"]["s4j_run"]
    out = {}
    for x in json.loads((s4j / "wc_selection.json").read_text()):
        if x["variant"] == "main":
            out[f"linear|{x['target_lsb']:g}"] = x
    for x in json.loads((s4j / "joint_selection.json").read_text()):
        out[f"{x['grid']}|{x['target_lsb']:g}"] = x
    return out


def brief_key(fam: str, b: dict) -> str:
    return key_str((fam, b["node"], float(b["d_v"]), float(b["k"]), b["inv"], float(b["div"][0]), float(b["div"][1])))


def phase_init(args) -> int:
    cfg = load_cfg()
    jcfg, *_ = j.load_cfgs()
    tags = j.all_tags(jcfg)
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    guard = guard_of()
    s4j = ROOT / cfg["reuse"]["s4j_run"]
    tt = {key_str(k): x for k, x in j.read_space(s4j / f"space_{TT}.csv").items()}
    ref = s4j_selection(cfg)
    groups = []
    for g in group_defs(cfg, jcfg):
        if args.smoke and g["name"] not in cfg["smoke"]["groups"]:
            continue
        r, col = g["target_lsb"], g["ecol"]
        sel = ref[g["name"]]
        u_area = sel["U"]["area_um2"]
        pools = {}
        for fam, lf in (("U", 1.10), ("M", 1.0)):
            pool = [x for x in tt.values() if x["family"] == fam and x[col] <= lf * r * guard[x["node"]]
                    and x["p_clip_top_c"] <= cfg["pool_tt_c15_max"][fam]]
            if fam == "U":
                pool = [x for x in pool if x["area_um2"] <= u_area + 1e-12]
            pool.sort(key=lambda x: (x["area_um2"], key_str(j.key_of(x))))
            pools[fam] = [{"ks": key_str(j.key_of(x)), "key": list(j.key_of(x)), "area_um2": x["area_um2"]}
                          for x in pool]
        groups.append(dict(g, U_pool=pools["U"], M_pool=pools["M"], U_area_max=u_area,
                           s4j={"U": brief_key("U", sel["U"]), "M": brief_key("M", sel["M"]),
                                "U_e2_wc": sel["U"]["energy2_wc_fJ"], "M_e2_wc": sel["M"]["energy2_wc_fJ"],
                                "ratio": sel["area_ratio"]}))
    write_json(run / "groups.json", {"groups": groups}, indent=1)
    write_json(run / "config_used.json", cfg)
    write_json(run / "run_info_init.json", {"experiment": "S4me", "phase": "init", "smoke": bool(args.smoke),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg, tags),
                                            "pool_sizes": {g["name"]: [len(g["U_pool"]), len(g["M_pool"])]
                                                           for g in groups}})
    print(run.relative_to(ROOT))
    return 0


def run_pool(fn, jobs: List[dict], workers: int, on_result) -> None:
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(fn, x) for x in jobs]
        for f in as_completed(futs):
            on_result(f.result())


def phase_run(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    smoke = "_smoke" in run.name
    log = make_logger(run / "run.log")
    jcfg, *_ = j.load_cfgs()
    tags = j.all_tags(jcfg)
    info = {"experiment": "S4me", "phase": "run", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg, tags), "workers": args.workers}
    guard = guard_of()
    groups = json.loads((run / "groups.json").read_text())["groups"]
    store = Store(cfg, run, tags)
    mcfg = cfg["monte_carlo"]
    n0, n1 = (cfg["smoke"]["n_first"], cfg["smoke"]["n_extension"]) if smoke else (mcfg["n_first"], mcfg["n_extension"])
    part_size = cfg["smoke"]["part_size"] if smoke else mcfg["part_size"]
    max_cp = cfg["smoke"]["max_cellpoints"] if smoke else cfg["max_mc_cellpoints"]
    rounds, t0, status = 0, time.time(), "decided"
    # the model-only replay (check R1e) needs the energies of its rows first (skipped in a smoke run, whose row limit
    # is meant for the search with Monte Carlo)
    while not smoke:
        rep = [select_group(store, cfg, g, guard, n0, n1, part_size, model_only=True) for g in groups]
        need = list(dict.fromkeys(ks for x in rep for ks in x.get("need_e2", []) if ks not in store.e2))
        if not need:
            break
        compute_energy(store, need, tags, args.workers, log)
    res = []
    while True:
        res = [select_group(store, cfg, g, guard, n0, n1, part_size) for g in groups]
        need_e2 = list(dict.fromkeys(ks for x in res for ks in x.get("need_e2", []) if ks not in store.e2))
        need_mc = {}
        for x in res:
            for hw, tg, b, ch, p, n in x.get("need_mc", []):
                need_mc[(tuple(hw), tg, b, ch, p)] = n
        if smoke and len(store.e2) >= cfg["smoke"]["max_energy_rows"]:
            need_e2 = []
        if need_e2:
            compute_energy(store, need_e2, tags, args.workers, log)
            continue
        if not need_mc:
            status = "decided" if all(x["status"] in ("decided", "no_U") for x in res) else "stopped"
            break
        simulated = {(tuple(x["hw"]), x["pvt"]) for x in store.mc_new} | {(k_[0], k_[1]) for k_ in need_mc}
        if len(simulated) > max_cp:
            log(f"budget: {len(simulated)} simulated cell-points would exceed {max_cp}; stopping")
            status = "budget_exceeded"
            break
        rounds += 1
        jobs = []
        for (hw, tg, b, ch, p), n in sorted(need_mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2],
                                                                             kv[0][3], kv[0][4])):
            seed = [mcfg["base_seed"], zlib.crc32(cell_name(hw).encode()), tags.index(tg), BRANCHES.index(b), ch, p]
            jobs.append({"hw": list(hw), "pvt": tg, "branch": b, "chunk": ch, "part": p, "n": n, "seed": seed})
        jobs.sort(key=lambda x: (x["branch"] != "upper", -x["n"]))
        log(f"round {rounds}: {len(jobs)} Monte Carlo jobs: " +
            "; ".join(f"{cell_name(tuple(x['hw']))} {x['pvt']} {x['branch']} chunk {x['chunk']} part {x['part']} "
                      f"n {x['n']}" for x in jobs))

        def on_mc(r):
            store.add_mc(r)
            w = C.wilson(r["n_clipped"][TOP], r["n_valid"][TOP])
            log(f"{r['cell']} {r['pvt']} {r['branch']} chunk {r['chunk']} part {r['part']}: c15 MC "
                f"{r['share'][TOP]:.4f} [{w[0]:.4f}, {w[1]:.4f}] model {r['model'][TOP]:.4f}; invalid "
                f"{r['invalid_frac']:.4f}; nominal {r['nominal_vsp_diff_V']:.1e} V ({r['elapsed_s']} s)")
        run_pool(mc_job, jobs, args.workers, on_mc)
    for x in res:
        if x["status"] == "decided":
            log(f"{x['group']}: U {x['U']['ks']} {x['U']['area']:.3f}; M "
                f"{x['M']['ks'] + ' %.3f' % x['M']['area'] if x['M'] else 'none'}; ratio {x.get('ratio')}")
        else:
            log(f"{x['group']}: {x['status']}")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "status": status, "rounds": rounds, "rows_with_energy": len(store.e2),
                 "mc_records": len(store.mc_new)})
    write_json(run / "run_info_run.json", info)
    return 0


def compute_energy(store: Store, need: List[str], tags: List[str], workers: int, log) -> None:
    t1 = time.time()
    jobs = [{"ks": ks, "tags": tags, "rows": store.rows[ks]} for ks in need]

    def on_e(r):
        store.e2[r["ks"]] = r["e2"]
        store.save_e2()
    run_pool(energy_job, jobs, workers, on_e)
    log(f"energy of {len(need)} rows at the 25 points ({time.time() - t1:.0f} s); {len(store.e2)} rows so far")


def phase_decide(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    smoke = "_smoke" in run.name
    log = make_logger(run / "decide.log")
    jcfg, *_ = j.load_cfgs()
    tags = j.all_tags(jcfg)
    info = {"experiment": "S4me", "phase": "decide", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg, tags)}
    guard = guard_of()
    groups = json.loads((run / "groups.json").read_text())["groups"]
    store = Store(cfg, run, tags)
    mcfg = cfg["monte_carlo"]
    n0, n1 = (cfg["smoke"]["n_first"], cfg["smoke"]["n_extension"]) if smoke else (mcfg["n_first"], mcfg["n_extension"])
    part_size = cfg["smoke"]["part_size"] if smoke else mcfg["part_size"]
    checks = {}
    # R1e: the model-only replay reproduces the S4j selections
    r1 = []
    for g in groups:
        x = select_group(store, cfg, g, guard, n0, n1, part_size, model_only=True)
        ok = x["status"] == "decided" and x["U"] and x["M"] and x["U"]["ks"] == g["s4j"]["U"] and \
            x["M"]["ks"] == g["s4j"]["M"]
        r1.append({"group": g["name"], "status": x["status"], "U": x["U"]["ks"] if x.get("U") else None,
                   "M": x["M"]["ks"] if x.get("M") else None, "s4j": g["s4j"], "pass": bool(ok)})
    checks["R1e"] = all(x["pass"] for x in r1)
    # R2e: every Monte Carlo record
    r2 = [x for x in store.mc_new if x["nominal_vsp_diff_V"] > 1e-6 or x["invalid_frac"] > 0.01]
    checks["R2e"] = not r2
    # R3e: worst-case E' of the S4j selections; model c15 of every simulated cell-point against the S4j spaces
    e_diff, c_diff = 0.0, 0.0
    for g in groups:
        for fam in ("U", "M"):
            ks = g["s4j"][fam]
            if ks in store.e2:
                e_diff = max(e_diff, abs(max(store.e2[ks]) - g["s4j"][f"{fam}_e2_wc"]))
            else:
                e_diff = math.inf
    by_hw: Dict[tuple, List[str]] = {}
    for ks in store.rows:
        by_hw.setdefault(hw_key(tuple(ks.split("|"))), []).append(ks)
    for (hw, tg), rec in store.mc.items():
        model = max(next(iter(rec[b][0].values()))["model"][TOP] for b in rec if 0 in rec[b])
        rows = [store.rows[ks][tags.index(tg)] for ks in by_hw.get(hw, [])]
        if not rows:
            c_diff = math.inf
        for y in rows:
            c_diff = max(c_diff, abs(model - y["p_clip_top_c"]))
    checks["R3e"] = e_diff <= 1e-6 and c_diff <= 1e-9
    # selections with the Monte Carlo sign-off
    res = [select_group(store, cfg, g, guard, n0, n1, part_size) for g in groups]
    rows = []
    for g, x in zip(groups, res):
        rows.append({"group": g["name"], "kind": g["kind"], "target_lsb": g["target_lsb"], "status": x["status"],
                     "U": x.get("U"), "M": x.get("M"), "ratio": x.get("ratio"), "ratio_s4j": g["s4j"]["ratio"]})

    def verdict(sel: List[dict], ok_name: str, fail_name: str) -> str:
        if not (checks["R1e"] and checks["R2e"] and checks["R3e"]):
            return "CHECKS_FAILED"
        if any(x["status"] not in ("decided", "no_U") for x in sel):
            return "INCOMPLETE"
        bad = [x for x in sel if x["status"] != "decided" or x["ratio"] is None or x["ratio"] > cfg["ratio_max"]]
        if not bad:
            return ok_name
        return fail_name + ("_" + "_".join(f"{x['target_lsb']:g}" for x in bad) if ok_name.startswith("W15_ADV") else "")
    d1 = verdict([x for x in rows if x["kind"] == "linear"], "W15_ADVANTAGE_HOLDS_UNDER_MC_SIGNOFF",
                 "W15_ADVANTAGE_FAILS_UNDER_MC_SIGNOFF")
    d2 = verdict([x for x in rows if x["kind"] == "joint"], "W15_JOINT_HOLDS_UNDER_MC_SIGNOFF",
                 "W15_JOINT_FAILS_UNDER_MC_SIGNOFF") if any(x["kind"] == "joint" for x in rows) else "NOT_RUN"
    # report: every simulated cell-point, model decision against Monte Carlo decision
    agree = []
    for (hw, tg), rec in sorted(store.mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
        st, _ = mc_point(store, hw, tg, n0, n1, part_size)
        model = max(next(iter(rec[b][0].values()))["model"][TOP] for b in rec if 0 in rec[b])
        share = {}
        for b in rec:
            nc = sum(v["n_clipped"][TOP] for ch in rec[b].values() for v in ch.values())
            nv = sum(v["n_valid"][TOP] for ch in rec[b].values() for v in ch.values())
            share[b] = {"n": nv, "n_clipped": nc, "share": nc / max(nv, 1), "wilson95": C.wilson(nc, nv),
                        "model": next(iter(rec[b][0].values()))["model"][TOP]}
        agree.append({"cell": cell_name(hw), "pvt": tg, "model_c15": model, "model_pass": model <= LIMIT,
                      "mc_decision": "undecided" if st == "pending" else st, "branches": share})
    out = {"checks": checks, "R1e": r1, "R2e_failures": r2[:20], "R3e_max_energy_diff_fJ": e_diff,
           "R3e_max_c15_diff": c_diff, "selections": rows, "decision_D1": d1, "decision_D2": d2,
           "model_vs_mc": agree, "n_rows_with_energy": len(store.e2), "n_mc_records": len(store.mc_new)}
    write_json(run / "decision.json", C.s4.clean(out), indent=1)
    info.update({"end_jst": now_jst().isoformat(timespec="seconds")})
    write_json(run / "run_info_decide.json", info)
    log(f"checks {checks}; D1 {d1}; D2 {d2}")
    for x in rows:
        log(f"{x['group']}: {x['status']}; U {x['U']['ks'] if x['U'] else None}; "
            f"M {x['M']['ks'] if x['M'] else None}; ratio {x['ratio']} (S4j {x['ratio_s4j']:.4f})")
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
