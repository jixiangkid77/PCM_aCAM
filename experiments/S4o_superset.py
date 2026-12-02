"""S4o: superset comparison - the co-design space extended by every baseline device.

S4md (level 15 not programmed, W14) and S4me (all 16 levels, W15) compared over 25 PVT points the smallest uniformly
upsized baseline (U) with the smallest equal-divider co-design (M) at 0.2 and 0.3 LSB, with the top-level clipping
signed off by Monte Carlo near the limit. M is drawn from a grid that does not contain the baseline's devices. Here the
co-design designer may also take every baseline device (Mplus = M rows and U rows under the co-design rules), and the
selections are made at 0.1, 0.2 and 0.3 LSB for both encodings and all reads with the same sign-off:
  - U: U rows, limit 1.10 r guard; M: M rows, limit r guard, energy cap E'(M) <= E'(U); Mplus: M and U rows under the
    M rules; smallest area, ties by the lowest worst-case E'; M and Mplus are searched without an area cap;
  - clipping: Monte Carlo of threshold-verify programming (S4mc procedure) at the points where the model top-level
    clipping lies in the band of the row's family (U above 5 %, M above 4 %), 2000 instances per branch and 6000 more
    where the Wilson interval contains 5 %; rows above the cutoff (U 8 %, M 6 %) fail; S4mc, S4md and S4me records of
    the same hardware and point are reused (a record holds all 16 levels and serves both encodings).
W14 rows are evaluated when first needed with the S4md evaluation, in two stages: first at four screening points (a row
that misses its error limit or the clipping cutoff at any evaluated point is out, as it would be after all 25), then at
the remaining points; a usable row is always evaluated at all 25 points. W15 rows come from the S4j spaces and their
worst-case energies are computed when first needed (S4me energy code).

    python experiments/S4o_superset.py init [--smoke]
    python experiments/S4o_superset.py run --run results/S4o_<stamp> [--workers 2]
    python experiments/S4o_superset.py decide --run results/S4o_<stamp>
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
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "passive")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4mc_check as C  # noqa: E402
import S4md_mc_signoff as MD  # noqa: E402
import S4me_mc_signoff as ME  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version  # noqa: E402

M, j, h = C.M, C.j, C.h
CFG_PATH = ROOT / "experiments" / "S4o_config.json"
PROTOCOL = ROOT / "experiments" / "S4o_protocol.md"
BRANCHES = ("lower", "upper")
TOP = {"W14": 14, "W15": 15}
CCOL = {"W14": "c14", "W15": "p_clip_top_c"}
TT = j.TT


def load_cfg() -> dict:
    return json.loads(CFG_PATH.read_text(encoding="utf-8"))


def hashes(cfg: dict, tags: List[str]) -> Dict[str, str]:
    r = cfg["reuse"]
    files = [CFG_PATH, Path(__file__).resolve(), PROTOCOL]
    files += [ROOT / v for k, v in r.items() if k != "note" and (ROOT / v).is_file()]
    files += [ROOT / "experiments" / f for f in ("S4l_window.py", "S4h_pvt_pcm.py", "S4e_cell_system.py",
                                                 "S4c_cell_system.py", "S4b_cell_system.py", "S4_cell_system.py",
                                                 "P0_codesign_probe.py", "E3b_upper_branch.py", "S4m_config.json",
                                                 "S4mc_config.json", "S4h_config.json", "S4g_config.json")]
    files += [ROOT / f"src/pcm_acam/{m}.py" for m in ("law_predict", "inverter", "branch_post", "spice_iv", "pcm_iv",
                                                       "sky130_models", "pcm_model", "io_utils")]
    files += [ROOT / r["s4m_run"] / f for f in ("space_tt.csv", "pvt_linear.json", "pvt_nonlinear.json")]
    files += [ROOT / r["s4mc_run"] / f for f in ("mc_selected.json", "mc_rejected.json")]
    files += [ROOT / r["s4mc_run"] / f"eval_{tg}.csv" for tg in tags]
    files += [ROOT / r["s4md_run"] / f for f in ("eval_new.json", "mc.json", "decision.json")]
    files += [ROOT / r["s4me_run"] / f for f in ("energy.json", "mc.json", "decision.json")]
    files += [ROOT / r["s4j_run"] / f for f in ["wc_selection.json", "joint_selection.json"]
              + [f"space_{tg}.csv" for tg in tags]]
    jcfg, *_ = j.load_cfgs()
    sub = ROOT / jcfg["models"]["subset_dir"]
    files += sorted(p for p in sub.iterdir() if p.is_file())
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in dict.fromkeys(files) if p.is_file()}


def guard_of(cfg: dict) -> dict:
    return json.loads((ROOT / cfg["reuse"]["s4_config"]).read_text())["cell_model"]["guards"]


# --------------------------------------------------------------------------------------------- keys
def norm(key) -> tuple:
    fam, node, d, k, inv, w, l = key
    return (fam, node, round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6))


def ks_of(key) -> str:
    return "|".join(f"{v:g}" if isinstance(v, float) else str(v) for v in key)


def parse_ks(ks: str) -> tuple:
    return norm(ks.split("|"))


def hw_of(key) -> tuple:
    fam, node, d, k, inv, w, l = key
    return (d, k, inv, w, l)


def norm_hw(hw) -> tuple:
    d, k, inv, w, l = hw
    return (round(float(d), 6), round(float(k), 6), inv, round(float(w), 6), round(float(l), 6))


def cell_name(hw: tuple) -> str:
    d, k, inv, w, l = hw
    return f"D{d:g}|k{k:g}|{inv}|{w:g}/{l:g}"


def brief_key(fam: str, b: dict) -> tuple:
    return norm((fam, b["node"], b["d_v"], b["k"], b["inv"], b["div"][0], b["div"][1]))


# --------------------------------------------------------------------------------------------- groups and pools
def group_defs(cfg: dict, jcfg: dict) -> List[dict]:
    out = []
    for r in cfg["groups"]["targets_lsb"]:
        out.append({"name": f"W14|linear|{r:g}", "enc": "W14", "read": "linear", "col": "e14", "target_lsb": r})
        out.append({"name": f"W14|nonlinear|{r:g}", "enc": "W14", "read": "nonlinear", "col": "e14_nl",
                    "target_lsb": r})
        out.append({"name": f"W15|linear|{r:g}", "enc": "W15", "read": "linear", "col": "e_cell", "target_lsb": r})
        for g in j.nl_grid(jcfg):
            lab = h.nl_label(*g)
            out.append({"name": f"W15|{lab}|{r:g}", "enc": "W15", "read": lab, "col": f"e_cell|{lab}",
                        "target_lsb": r})
    return out


def tt_rows(cfg: dict, enc: str) -> Dict[tuple, dict]:
    if enc == "W14":
        out = {}
        for x in csv.DictReader(open(ROOT / cfg["reuse"]["s4m_run"] / "space_tt.csv", encoding="utf-8")):
            for q in M.NUMS:
                x[q] = float(x[q])
            out[norm(C.key_of(x))] = x
        return out
    return {norm(k): x for k, x in j.read_space(ROOT / cfg["reuse"]["s4j_run"] / f"space_{TT}.csv").items()}


def make_pools(cfg: dict, g: dict, tt: Dict[tuple, dict], guard: dict) -> Dict[str, List[dict]]:
    col, ccol, r = g["col"], CCOL[g["enc"]], g["target_lsb"]
    cut = cfg["clipping_signoff"]["cutoff"]

    def entries(rows):
        rows = sorted(rows, key=lambda kx: (kx[1]["area_um2"], ks_of(kx[0])))
        return [{"ks": ks_of(k), "key": list(k), "area_um2": x["area_um2"], "family": k[0]} for k, x in rows]

    u = [(k, x) for k, x in tt.items() if k[0] == "U" and x[col] <= 1.10 * r * guard[k[1]] and x[ccol] <= cut["U"]]
    m = [(k, x) for k, x in tt.items() if k[0] == "M" and x[col] <= r * guard[k[1]] and x[ccol] <= cut["M"]]
    up = [(k, x) for k, x in tt.items() if k[0] == "U" and x[col] <= r * guard[k[1]] and x[ccol] <= cut["U"]]
    return {"U": entries(u), "M": entries(m), "Mplus": entries(m + up)}


# --------------------------------------------------------------------------------------------- store
class Store:
    """W14 evaluations, W15 rows and energies, Monte Carlo records (reused and new)."""

    def __init__(self, cfg: dict, run: Path, tags: List[str]):
        self.cfg, self.run, self.tags = cfg, run, tags
        r = cfg["reuse"]
        self.ev: Dict[tuple, Dict[str, dict]] = {}           # W14: key -> point -> evaluation (partial or complete)
        ev = C.read_eval(ROOT / r["s4mc_run"], tags)
        for ks in ev[tags[0]]:
            recs = [ev[tg][ks] for tg in tags]
            self.ev[norm(C.key_of(recs[0]))] = dict(zip(tags, recs))
        for recs in json.loads((ROOT / r["s4md_run"] / "eval_new.json").read_text()).values():
            self.ev.setdefault(norm(C.key_of(recs[0])), dict(zip(tags, recs)))
        self.ev_new_path = run / "eval_new.json"
        self.ev_new: Dict[str, Dict[str, dict]] = json.loads(self.ev_new_path.read_text()) \
            if self.ev_new_path.exists() else {}
        for ks, recs in self.ev_new.items():
            self.ev[parse_ks(ks)] = dict(recs)
        sp = {tg: j.read_space(ROOT / r["s4j_run"] / f"space_{tg}.csv") for tg in tags}
        keys = set.intersection(*[set(v) for v in sp.values()])
        self.w15: Dict[tuple, List[dict]] = {norm(k): [sp[tg][k] for tg in tags] for k in keys}
        self.e2: Dict[tuple, List[float]] = {parse_ks(ks): v for ks, v in
                                            json.loads((ROOT / r["s4me_run"] / "energy.json").read_text()).items()}
        self.e2_path = run / "energy.json"
        self.e2_new: Dict[str, List[float]] = json.loads(self.e2_path.read_text()) if self.e2_path.exists() else {}
        for ks, v in self.e2_new.items():
            self.e2[parse_ks(ks)] = v
        self.mc_path = run / "mc.json"
        self.mc_new: List[dict] = json.loads(self.mc_path.read_text())["rows"] if self.mc_path.exists() else []
        self.mc_old: List[dict] = []
        for part in ("selected", "rejected"):
            for x in json.loads((ROOT / r["s4mc_run"] / f"mc_{part}.json").read_text())["rows"]:
                self.mc_old.append(dict(x, hw=list(norm_hw(x["hw"][1:])), chunk=0, part=0, source="S4mc"))
        for name, src in (("s4md_run", "S4md"), ("s4me_run", "S4me")):
            for x in json.loads((ROOT / r[name] / "mc.json").read_text())["rows"]:
                self.mc_old.append(dict(x, hw=list(norm_hw(x["hw"])), source=src))
        self.duplicates: List[str] = []
        self.index()

    def index(self) -> None:
        self.mc: Dict[tuple, Dict[str, Dict[int, Dict[int, dict]]]] = {}
        self.duplicates = []
        for x in self.mc_old + self.mc_new:
            hw = norm_hw(x["hw"])
            slot = self.mc.setdefault((hw, x["pvt"]), {}).setdefault(x["branch"], {}).setdefault(int(x["chunk"]), {})
            p = int(x.get("part", 0))
            if p in slot:
                self.duplicates.append(f"{cell_name(hw)} {x['pvt']} {x['branch']} chunk {x['chunk']} part {p}")
            slot[p] = x

    def save_eval(self) -> None:
        tmp = self.ev_new_path.with_suffix(".tmp")
        write_json(tmp, self.ev_new)
        tmp.replace(self.ev_new_path)

    def save_e2(self) -> None:
        tmp = self.e2_path.with_suffix(".tmp")
        write_json(tmp, self.e2_new)
        tmp.replace(self.e2_path)

    def add_mc(self, rec: dict) -> None:
        self.mc_new.append(rec)
        tmp = self.mc_path.with_suffix(".tmp")
        write_json(tmp, C.s4.clean({"rows": self.mc_new}), indent=1)
        tmp.replace(self.mc_path)
        self.index()


# --------------------------------------------------------------------------------------------- Monte Carlo decisions
def chunk_state(rec_b: dict, chunk: int, n: int, part_size: int, top: int):
    """(complete, n_clipped, n_valid, missing parts, part sizes used) of one chunk of one branch at level `top`."""
    parts = rec_b.get(chunk, {})
    if 0 in parts and len(parts) == 1 and int(parts[0]["n"]) == n:          # an S4mc record holds a whole chunk
        x = parts[0]
        return True, int(x["n_clipped"][top]), int(x["n_valid"][top]), [], [int(x["n"])]
    sizes = [min(part_size, n - i * part_size) for i in range(math.ceil(n / part_size))]
    missing = [(p, s) for p, s in enumerate(sizes) if p not in parts]
    if missing:
        return False, 0, 0, missing, []
    used = [int(parts[p]["n"]) for p in range(len(sizes))]
    return True, sum(int(parts[p]["n_clipped"][top]) for p in range(len(sizes))), \
        sum(int(parts[p]["n_valid"][top]) for p in range(len(sizes))), [], used


def mc_point(store: Store, hw: tuple, tg: str, top: int, n0: int, n1: int, part_size: int):
    """('pass' | 'fail' | 'pending', jobs); the larger branch decides (S4md / S4me rule)."""
    lim = store.cfg["clipping_signoff"]["limit"]
    rec = store.mc.get((hw, tg), {})
    jobs, c0 = [], {}
    for b in BRANCHES:
        done, nc, nv, missing, _ = chunk_state(rec.get(b, {}), 0, n0, part_size, top)
        jobs += [(hw, tg, b, 0, p, s) for p, s in missing]
        c0[b] = (nc, nv)
    if jobs:
        return "pending", jobs
    w0 = {b: C.wilson(*c0[b]) for b in BRANCHES}
    if any(w[0] > lim for w in w0.values()):
        return "fail", []
    if all(w[1] < lim for w in w0.values()):
        return "pass", []
    ext = [b for b in BRANCHES if w0[b][0] <= lim <= w0[b][1]]
    shares = []
    for b in BRANCHES:
        nc, nv = c0[b]
        if b in ext:
            done, nc1, nv1, missing, _ = chunk_state(rec[b], 1, n1, part_size, top)
            jobs += [(hw, tg, b, 1, p, s) for p, s in missing]
            nc, nv = nc + nc1, nv + nv1
        shares.append(nc / max(nv, 1))
    if jobs:
        return "pending", jobs
    return ("pass" if max(shares) <= lim else "fail"), []


def row_clip(store: Store, enc: str, fam: str, key: tuple, ctop: List[float], n0: int, n1: int, part_size: int,
             model_only: bool):
    cs = store.cfg["clipping_signoff"]
    if model_only:
        return ("pass" if max(ctop) <= cs["limit"] else "fail"), []
    if max(ctop) > cs["cutoff"][fam]:
        return "fail", []
    band = sorted(((cv, tg) for cv, tg in zip(ctop, store.tags) if cv > cs["band"][fam]), key=lambda t: (-t[0], t[1]))
    for cv, tg in band:
        st, jobs = mc_point(store, norm_hw(hw_of(key)), tg, TOP[enc], n0, n1, part_size)
        if st != "pass":
            return st, jobs
    return "pass", []


# --------------------------------------------------------------------------------------------- selection
def select_group(store: Store, g: dict, guard: dict, n0: int, n1: int, part_size: int, model_only: bool = False) -> dict:
    """One group: U first, then M and Mplus under the energy cap of U. Returns the selections or what is still needed
    (W14 evaluations, W15 energies or Monte Carlo jobs)."""
    cfg = store.cfg
    enc, col, r = g["enc"], g["col"], g["target_lsb"]
    ccol = CCOL[enc]
    cut = cfg["clipping_signoff"]["cutoff"]
    lim_model = cfg["clipping_signoff"]["limit"]
    need_eval, need_e2, need_mc = [], [], []
    out = {"group": g["name"], "U": None, "M": None, "Mplus": None, "status": "pending"}

    def check(e, lim):
        """('ok', 25 records) | ('out', None) | ('need', points to evaluate) for one pool entry."""
        key = tuple(e["key"])
        ccut = lim_model if model_only else cut[key[0]]
        if enc == "W15":
            recs = store.w15.get(key)
            if recs is None:
                return "out", None
            if max(float(x[col]) for x in recs) > lim * guard[key[1]] or max(float(x[ccol]) for x in recs) > ccut:
                return "out", None
            return "ok", recs
        have = store.ev.get(key, {})
        for x in have.values():
            if not x["feasible"] or float(x[col]) > lim * guard[key[1]] or float(x[ccol]) > ccut:
                return "out", None
        if len(have) < len(store.tags):
            pts = [tg for tg in (cfg["screen_points"] if not have else store.tags) if tg not in have]
            return "need", pts
        return "ok", [have[tg] for tg in store.tags]

    def e2_of(key, recs):
        if enc == "W14":
            return max(float(x["e2_fJ"]) for x in recs)
        v = store.e2.get(key)
        return max(v) if v is not None else None

    def usable(e, lim):
        st, recs = check(e, lim)
        return recs if st == "ok" else None

    def search(pool, lim, cap, batch):
        i = 0
        while i < len(pool):
            a0 = pool[i]["area_um2"]
            level = [e for e in pool[i:] if abs(e["area_um2"] - a0) <= 1e-12]
            i += len(level)
            if enc == "W14":
                req = [(e["ks"], pts) for e in level for st, pts in [check(e, lim)] if st == "need"]
                if req:
                    for e in pool[i:]:                       # look ahead: the next rows that need an evaluation
                        if len(req) >= batch:
                            break
                        st, pts = check(e, lim)
                        if st == "need":
                            req.append((e["ks"], pts))
                    need_eval.extend(req)
                    return "pending"
            cand = [(e, recs) for e in level for recs in [usable(e, lim)] if recs is not None]
            if enc == "W15" and any(tuple(e["key"]) not in store.e2 for e, _ in cand):
                ahead = []
                for e in pool[i - len(level):]:
                    if len(ahead) >= batch:
                        break
                    if tuple(e["key"]) not in store.e2 and usable(e, lim) is not None:
                        ahead.append(e["ks"])
                need_e2.extend(ahead)
                return "pending"
            passing, pending = [], False
            for e, recs in cand:
                key = tuple(e["key"])
                e2 = e2_of(key, recs)
                if e2 > cap:
                    continue
                st, jobs = row_clip(store, enc, key[0], key, [float(x[ccol]) for x in recs], n0, n1, part_size,
                                    model_only)
                if st == "pass":
                    passing.append({"ks": e["ks"], "family": key[0], "area": float(recs[0]["area_um2"]),
                                    "e2_wc": e2, "clip_model_max": max(float(x[ccol]) for x in recs),
                                    "e_max_over_limit": max(float(x[col]) for x in recs) / (lim * guard[key[1]])})
                elif st == "pending":
                    pending = True
                    need_mc.extend(jobs)
            if pending:
                return "pending"
            if passing:
                return min(passing, key=lambda t: t["e2_wc"])
        return "none"

    u = search(g["pools"]["U"], 1.10 * r, math.inf, 8)
    if u == "pending":
        out.update({"need_eval": need_eval, "need_e2": need_e2, "need_mc": need_mc})
        return out
    if u == "none":
        out.update({"status": "no_U", "need_eval": [], "need_e2": [], "need_mc": []})
        return out
    out["U"] = u
    m_ = search(g["pools"]["M"], r, u["e2_wc"], 12)
    mp = search(g["pools"]["Mplus"], r, u["e2_wc"], 12)
    if "pending" in (m_, mp):
        out.update({"need_eval": need_eval, "need_e2": need_e2, "need_mc": need_mc})
        return out
    out["M"] = None if m_ == "none" else m_
    out["Mplus"] = None if mp == "none" else mp
    out["ratio_M"] = out["M"]["area"] / u["area"] if out["M"] else None
    out["ratio_Mplus"] = out["Mplus"]["area"] / u["area"] if out["Mplus"] else None
    out.update({"status": "decided", "need_eval": [], "need_e2": [], "need_mc": []})
    return out


# --------------------------------------------------------------------------------------------- workers
_EVR: Dict[str, object] = {}


def eval_job(job: dict) -> dict:
    """The S4md evaluation of one W14 row at the given points (MD.eval_row point by point; one S4m evaluator per
    process)."""
    jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = j.load_cfgs()
    if "ev" not in _EVR:
        _EVR["ev"] = M.Evaluator(jcfg, cfg4, e3b, p0cfg, lambda *a, **k: None, h.occupancy(gcfg))
    t0 = time.time()
    key = parse_ks(job["ks"])
    recs = {tg: MD.eval_row(_EVR["ev"], [tg], key)[0] for tg in job["points"]}
    return {"ks": job["ks"], "recs": recs, "elapsed_s": round(time.time() - t0, 1)}


def mc_job(job: dict) -> dict:
    m = ME._model(job["pvt"], "mc")
    d, k, inv, w, l = job["hw"]
    t0 = time.time()
    r = C.mc_clip(m, job["branch"], {"d_v": d, "k": k, "inv": inv, "w": w, "l": l}, job["n"], job["seed"])
    r.update({"hw": list(job["hw"]), "cell": cell_name(tuple(job["hw"])), "pvt": job["pvt"], "chunk": job["chunk"],
              "part": job["part"], "seed": job["seed"], "source": "S4o", "elapsed_s": round(time.time() - t0, 1)})
    return r


def run_pool(fn, jobs: list, workers: int, on_result) -> None:
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(fn, x) for x in jobs]
        for f in as_completed(futs):
            on_result(f.result())


# --------------------------------------------------------------------------------------------- phases
def phase_init(args) -> int:
    cfg = load_cfg()
    jcfg, *_ = j.load_cfgs()
    tags = j.all_tags(jcfg)
    run = make_run_dir(ROOT / "results", cfg["run_prefix"], args.smoke)
    guard = guard_of(cfg)
    tt = {enc: tt_rows(cfg, enc) for enc in ("W14", "W15")}
    groups = []
    for g in group_defs(cfg, jcfg):
        if args.smoke and g["name"] not in cfg["smoke"]["groups"]:
            continue
        groups.append(dict(g, pools=make_pools(cfg, g, tt[g["enc"]], guard)))
    write_json(run / "groups.json", {"groups": groups}, indent=1)
    write_json(run / "config_used.json", cfg)
    write_json(run / "run_info_init.json", {"experiment": "S4o", "phase": "init", "smoke": bool(args.smoke),
                                            "start_jst": now_jst().isoformat(timespec="seconds"),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "sha256": hashes(cfg, tags),
                                            "pool_sizes": {g["name"]: {p: len(v) for p, v in g["pools"].items()}
                                                           for g in groups}})
    print(run.relative_to(ROOT))
    return 0


def settings(cfg: dict, smoke: bool) -> Tuple[int, int, int]:
    mc = cfg["monte_carlo"]
    if smoke:
        return cfg["smoke"]["n_first"], cfg["smoke"]["n_extension"], cfg["smoke"]["part_size"]
    return mc["n_first"], mc["n_extension"], mc["part_size"]


def phase_run(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    smoke = "_smoke" in run.name
    log = make_logger(run / "run.log")
    jcfg, *_ = j.load_cfgs()
    tags = j.all_tags(jcfg)
    info = {"experiment": "S4o", "phase": "run", "start_jst": now_jst().isoformat(timespec="seconds"),
            "sha256": hashes(cfg, tags), "workers": args.workers}
    write_json(run / "run_info_run.json", info)
    guard = guard_of(cfg)
    groups = json.loads((run / "groups.json").read_text())["groups"]
    store = Store(cfg, run, tags)
    n0, n1, part_size = settings(cfg, smoke)
    max_cp = cfg["smoke"]["max_cellpoints"] if smoke else cfg["max_mc_cellpoints"]
    max_ev = cfg["smoke"]["max_eval_points"] if smoke else cfg["max_eval_points"]
    max_e2 = cfg["smoke"]["max_energy_rows"] if smoke else math.inf
    mcfg = cfg["monte_carlo"]
    t0, rounds, status = time.time(), 0, "decided"
    n_e2_new = 0

    def n_points_new():
        return sum(len(v) for v in store.ev_new.values())

    def needs(res):
        ev_: Dict[str, set] = {}
        for x in res:
            for ks, pts in x.get("need_eval", []):
                have = store.ev.get(parse_ks(ks), {})
                ev_.setdefault(ks, set()).update(tg for tg in pts if tg not in have)
        ev_ = {ks: [tg for tg in tags if tg in v] for ks, v in ev_.items() if v}
        e2_ = list(dict.fromkeys(ks for x in res for ks in x.get("need_e2", []) if parse_ks(ks) not in store.e2))
        mc_ = {}
        for x in res:
            for hw, tg, b, ch, p, n in x.get("need_mc", []):
                mc_[(tuple(hw), tg, b, ch, p)] = n
        return ev_, e2_, mc_

    def do_eval(req: Dict[str, List[str]]):
        def on_ev(r_):
            cur = store.ev_new.setdefault(r_["ks"], {})
            cur.update(r_["recs"])
            store.ev[parse_ks(r_["ks"])] = dict(store.ev.get(parse_ks(r_["ks"]), {}), **r_["recs"])
            store.save_eval()
            vals = list(r_["recs"].values())
            feas = all(x["feasible"] for x in vals)
            cm = max(x["c14"] for x in vals) if feas else math.nan
            log(f"eval {r_['ks']} at {len(vals)} points ({len(store.ev[parse_ks(r_['ks'])])} of {len(tags)} done): "
                f"feasible {feas}, c14 max {cm:.4f} ({r_['elapsed_s']} s)")
        jobs = sorted(({"ks": ks, "points": pts} for ks, pts in req.items()), key=lambda x: -len(x["points"]))
        run_pool(eval_job, jobs, args.workers, on_ev)

    def do_e2(ks_list):
        jobs = [{"ks": ks, "tags": tags, "rows": store.w15[parse_ks(ks)]} for ks in ks_list]
        t1 = time.time()

        def on_e(r_):
            store.e2_new[r_["ks"]] = r_["e2"]
            store.e2[parse_ks(r_["ks"])] = r_["e2"]
            store.save_e2()
        run_pool(ME.energy_job, jobs, args.workers, on_e)
        log(f"energy of {len(ks_list)} W15 rows ({time.time() - t1:.0f} s); {len(store.e2_new)} new rows so far")

    # model-only replay first (check R1o): its evaluations and energies (skipped in a smoke run)
    while not smoke:
        rep = [select_group(store, g, guard, n0, n1, part_size, model_only=True) for g in groups]
        ev_, e2_, _ = needs(rep)
        if not ev_ and not e2_:
            break
        add = sum(len(v) for v in ev_.values())
        if n_points_new() + add > max_ev:
            log(f"budget: {n_points_new() + add} evaluated row-points would exceed {max_ev}; stopping the replay")
            status = "budget_exceeded"
            break
        if ev_:
            do_eval(ev_)
        if e2_:
            do_e2(e2_)
    res = []
    while status != "budget_exceeded":
        res = [select_group(store, g, guard, n0, n1, part_size) for g in groups]
        ev_, e2_, mc_ = needs(res)
        if smoke and n_e2_new >= max_e2:
            e2_ = []
        if smoke and n_points_new() >= max_ev:
            ev_ = {}
        if ev_ and smoke:                          # a smoke run evaluates up to its budget, then goes on without
            room, trimmed = max_ev - n_points_new(), {}
            for ks, pts in ev_.items():
                if room <= 0:
                    break
                trimmed[ks] = pts[:room]
                room -= len(trimmed[ks])
            ev_ = trimmed
        if ev_:
            add = sum(len(v) for v in ev_.values())
            if n_points_new() + add > max_ev:
                log(f"budget: {n_points_new() + add} evaluated row-points would exceed {max_ev}; stopping")
                status = "budget_exceeded"
                break
            do_eval(ev_)
            continue
        if e2_:
            n_e2_new += len(e2_)
            do_e2(e2_)
            continue
        if not mc_:
            status = "decided" if all(x["status"] in ("decided", "no_U") for x in res) else "stopped"
            break
        simulated = {(tuple(x["hw"]), x["pvt"]) for x in store.mc_new} | {(k_[0], k_[1]) for k_ in mc_}
        if len(simulated) > max_cp:
            log(f"budget: {len(simulated)} simulated cell-points would exceed {max_cp}; stopping")
            status = "budget_exceeded"
            break
        rounds += 1
        jobs = []
        for (hw, tg, b, ch, p), n in sorted(mc_.items(), key=lambda kv: (str(kv[0][0]), kv[0][1], kv[0][2], kv[0][3],
                                                                         kv[0][4])):
            seed = [mcfg["base_seed"], zlib.crc32(cell_name(hw).encode()), tags.index(tg), BRANCHES.index(b), ch, p]
            jobs.append({"hw": list(hw), "pvt": tg, "branch": b, "chunk": ch, "part": p, "n": n, "seed": seed})
        jobs.sort(key=lambda x: (x["branch"] != "upper", -x["n"]))
        log(f"round {rounds}: {len(jobs)} Monte Carlo jobs: " +
            "; ".join(f"{cell_name(tuple(x['hw']))} {x['pvt']} {x['branch']} chunk {x['chunk']} part {x['part']} "
                      f"n {x['n']}" for x in jobs))

        def on_mc(r_):
            store.add_mc(r_)
            log(f"{r_['cell']} {r_['pvt']} {r_['branch']} chunk {r_['chunk']} part {r_['part']}: c14 "
                f"{r_['share'][14]:.4f} c15 {r_['share'][15]:.4f} (model {r_['model'][14]:.4f} / {r_['model'][15]:.4f});"
                f" invalid {r_['invalid_frac']:.4f}; nominal {r_['nominal_vsp_diff_V']:.1e} V ({r_['elapsed_s']} s)")
        run_pool(mc_job, jobs, args.workers, on_mc)
    for x in res:
        if x["status"] == "decided":
            log(f"{x['group']}: U {x['U']['ks']} {x['U']['area']:.3f}; M "
                f"{x['M']['ks'] + ' %.3f' % x['M']['area'] if x['M'] else 'none'}; Mplus "
                f"{x['Mplus']['ks'] + ' %.3f' % x['Mplus']['area'] if x['Mplus'] else 'none'}; ratios "
                f"{x['ratio_M']} / {x['ratio_Mplus']}")
        else:
            log(f"{x['group']}: {x['status']}")
    info.update({"end_jst": now_jst().isoformat(timespec="seconds"), "elapsed_s": round(time.time() - t0, 1),
                 "status": status, "rounds": rounds, "rows_evaluated": len(store.ev_new),
                 "energy_rows_new": len(store.e2_new), "mc_records_new": len(store.mc_new)})
    write_json(run / "run_info_run.json", info)
    log(f"run {status} ({info['elapsed_s']} s)")
    return 0


def reference(cfg: dict) -> Dict[str, dict]:
    """Stored selections per group name: model-clipping selections (S4m, S4j) and Monte Carlo ones (S4md, S4me)."""
    r = cfg["reuse"]
    out: Dict[str, dict] = {}
    for v in ("linear", "nonlinear"):
        for x in json.loads((ROOT / r["s4m_run"] / f"pvt_{v}.json").read_text())["rows"]:
            out.setdefault(f"W14|{v}|{x['target_lsb']:g}", {})["model"] = {
                fam: brief_key(fam, x[fam]) if x.get(fam) else None for fam in ("U", "M")}
            out[f"W14|{v}|{x['target_lsb']:g}"]["model_e2"] = {
                fam: x[fam]["energy2_wc_fJ"] if x.get(fam) else None for fam in ("U", "M")}
    for x in json.loads((ROOT / r["s4j_run"] / "wc_selection.json").read_text()):
        if x["variant"] == "main":
            name = f"W15|linear|{x['target_lsb']:g}"
            out.setdefault(name, {})["model"] = {fam: brief_key(fam, x[fam]) if x.get(fam) else None
                                                 for fam in ("U", "M")}
            out[name]["model_e2"] = {fam: x[fam]["energy2_wc_fJ"] if x.get(fam) else None for fam in ("U", "M")}
    for x in json.loads((ROOT / r["s4j_run"] / "joint_selection.json").read_text()):
        name = f"W15|{x['grid']}|{x['target_lsb']:g}"
        out.setdefault(name, {})["model"] = {fam: brief_key(fam, x[fam]) if x.get(fam) else None for fam in ("U", "M")}
        out[name]["model_e2"] = {fam: x[fam]["energy2_wc_fJ"] if x.get(fam) else None for fam in ("U", "M")}
    for x in json.loads((ROOT / r["s4md_run"] / "decision.json").read_text())["selections"]:
        out.setdefault(f"W14|{x['group']}", {})["mc"] = {fam: parse_ks(x[fam]["ks"]) if x.get(fam) else None
                                                         for fam in ("U", "M")}
    for x in json.loads((ROOT / r["s4me_run"] / "decision.json").read_text())["selections"]:
        out.setdefault(f"W15|{x['group']}", {})["mc"] = {fam: parse_ks(x[fam]["ks"]) if x.get(fam) else None
                                                         for fam in ("U", "M")}
    return out


def phase_decide(args) -> int:
    cfg = load_cfg()
    run = ROOT / args.run
    smoke = "_smoke" in run.name
    log = make_logger(run / "decide.log")
    jcfg, *_ = j.load_cfgs()
    tags = j.all_tags(jcfg)
    write_json(run / "run_info_decide.json", {"experiment": "S4o", "phase": "decide",
                                              "start_jst": now_jst().isoformat(timespec="seconds"),
                                              "sha256": hashes(cfg, tags)})
    guard = guard_of(cfg)
    groups = json.loads((run / "groups.json").read_text())["groups"]
    store = Store(cfg, run, tags)
    n0, n1, part_size = settings(cfg, smoke)
    ref = reference(cfg)
    checks: Dict[str, object] = {}
    r1, r2 = [], []
    rows = []
    for g in groups:
        rep = select_group(store, g, guard, n0, n1, part_size, model_only=True)
        sel = select_group(store, g, guard, n0, n1, part_size)
        rf = ref.get(g["name"], {})
        if "model" in rf:
            ok = rep["status"] == "decided" and all(
                (rep[fam] is None and rf["model"][fam] is None) or
                (rep[fam] is not None and rf["model"][fam] is not None and parse_ks(rep[fam]["ks"]) == rf["model"][fam])
                for fam in ("U", "M"))
            e_ok = all(rf["model_e2"][fam] is None or (rep.get(fam) is not None and
                                                       abs(rep[fam]["e2_wc"] - rf["model_e2"][fam]) <= 1e-6)
                       for fam in ("U", "M")) if rep["status"] == "decided" else False
            r1.append({"group": g["name"], "status": rep["status"],
                       "U": rep["U"]["ks"] if rep.get("U") else None, "M": rep["M"]["ks"] if rep.get("M") else None,
                       "stored": {fam: ks_of(v) if v else None for fam, v in rf["model"].items()},
                       "energy_equal": e_ok, "pass": bool(ok and e_ok)})
        if "mc" in rf and g["target_lsb"] >= 0.15:
            ok = sel["status"] == "decided" and all(
                sel[fam] is not None and rf["mc"][fam] is not None and parse_ks(sel[fam]["ks"]) == rf["mc"][fam]
                for fam in ("U", "M"))
            r2.append({"group": g["name"], "status": sel["status"],
                       "U": sel["U"]["ks"] if sel.get("U") else None, "M": sel["M"]["ks"] if sel.get("M") else None,
                       "stored": {fam: ks_of(v) if v else None for fam, v in rf["mc"].items()}, "pass": bool(ok)})
        rows.append({"group": g["name"], "enc": g["enc"], "read": g["read"], "target_lsb": g["target_lsb"],
                     "status": sel["status"], "U": sel.get("U"), "M": sel.get("M"), "Mplus": sel.get("Mplus"),
                     "ratio_M": sel.get("ratio_M"), "ratio_Mplus": sel.get("ratio_Mplus"),
                     "model_only": {"U": rep.get("U"), "M": rep.get("M"), "Mplus": rep.get("Mplus"),
                                    "ratio_M": rep.get("ratio_M"), "ratio_Mplus": rep.get("ratio_Mplus"),
                                    "status": rep["status"]}})
    checks["R1o"] = bool(r1) and all(x["pass"] for x in r1)
    checks["R2o"] = bool(r2) and all(x["pass"] for x in r2) if not smoke else None
    bad_mc = [x for x in store.mc_new if x["nominal_vsp_diff_V"] > 1e-6 or x["invalid_frac"] > 0.01]
    checks["R3o"] = bool(not bad_mc and not store.duplicates)
    gate = checks["R1o"] and checks["R3o"] and (smoke or checks["R2o"])
    out: Dict[str, object] = {"checks": checks, "R1o": r1, "R2o": r2, "R3o_bad_records": bad_mc[:20],
                              "R3o_duplicates": store.duplicates, "selections": rows}
    hi = [x for x in rows if x["target_lsb"] >= 0.15]
    if not gate:
        out["decision_O1"] = out["decision_O2"] = "CHECKS_FAILED"
    else:
        if any(x["status"] != "decided" for x in hi):
            out["decision_O1"] = "INCOMPLETE"
        else:
            changed = [x for x in hi if x["M"] is None or x["Mplus"] is None
                       or abs(x["Mplus"]["area"] - x["M"]["area"]) > 1e-9]
            out["decision_O1"] = ("SUPERSET_LEAVES_0.2_0.3_UNCHANGED" if not changed else
                                  "SUPERSET_CHANGES_" + ",".join(x["group"] for x in changed))
        o2 = {}
        for enc in ("W14", "W15"):
            x = next((y for y in rows if y["enc"] == enc and y["read"] == "linear" and abs(y["target_lsb"] - 0.1) < 1e-9),
                     None)
            if x is None or x["status"] != "decided" or x["Mplus"] is None:
                o2[enc] = "INCOMPLETE"
            elif x["ratio_Mplus"] <= 1.0 + 1e-12:
                o2[enc] = f"CO_DESIGN_MATCHES_BASELINE_WITH_SUPERSET_{enc}"
            else:
                o2[enc] = f"BASELINE_STILL_WINS_{enc}"
        out["decision_O2"] = o2
    # every simulated cell and point (reused and new records), at both top levels
    agree = []
    for (hw, tg), rec in sorted(store.mc.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
        if not any(x.get("source") == "S4o" for b in rec.values() for ch in b.values() for x in ch.values()):
            continue
        item = {"cell": cell_name(hw), "pvt": tg, "branches": {}}
        for b, chs in rec.items():
            recs = [x for ch in chs.values() for x in ch.values()]
            item["branches"][b] = {lv: {"n": sum(int(x["n_valid"][lv]) for x in recs),
                                        "n_clipped": sum(int(x["n_clipped"][lv]) for x in recs),
                                        "model": float(recs[0]["model"][lv])} for lv in (14, 15)}
            for lv in (14, 15):
                v = item["branches"][b][lv]
                v["share"] = v["n_clipped"] / max(v["n"], 1)
                v["wilson95"] = C.wilson(v["n_clipped"], v["n"])
            item["branches"][b]["sources"] = sorted({x.get("source", "") for x in recs})
        agree.append(item)
    out["mc_cellpoints_with_new_records"] = agree
    out["n_rows_evaluated_here"] = len(store.ev_new)
    out["n_row_points_evaluated_here"] = sum(len(v) for v in store.ev_new.values())
    out["n_energy_rows_here"] = len(store.e2_new)
    out["n_mc_records_here"] = len(store.mc_new)
    write_json(run / "decision.json", C.s4.clean(out), indent=1)
    lines = ["# S4o tables", "", f"checks: {checks}", f"O1: {out['decision_O1']}", f"O2: {out['decision_O2']}", "",
             "| group | U | A(U) | M | A(M)/A(U) | Mplus | family | A(Mplus)/A(U) | model-only ratios |",
             "|---|---|---|---|---|---|---|---|---|"]
    for x in rows:
        if x["status"] != "decided":
            lines.append(f"| {x['group']} | {x['status']} | | | | | | | |")
            continue
        mo = x["model_only"]
        lines.append(f"| {x['group']} | {x['U']['ks']} | {x['U']['area']:.3f} | "
                     f"{x['M']['ks'] if x['M'] else 'none'} | {x['ratio_M'] if x['ratio_M'] is None else round(x['ratio_M'], 4)} | "
                     f"{x['Mplus']['ks'] if x['Mplus'] else 'none'} | {x['Mplus']['family'] if x['Mplus'] else ''} | "
                     f"{x['ratio_Mplus'] if x['ratio_Mplus'] is None else round(x['ratio_Mplus'], 4)} | "
                     f"{mo.get('ratio_M')} / {mo.get('ratio_Mplus')} |")
    (run / "tables.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    log(f"checks {checks}; O1 {out['decision_O1']}; O2 {out['decision_O2']}")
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
