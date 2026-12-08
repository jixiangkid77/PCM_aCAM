"""S5d: Monte Carlo of the extracted cells (threshold verify at P, read at R) against the two-point model, and the
match-line decision at the DC bound.

    python experiments/S5d_mc.py init [--smoke]
    python experiments/S5d_mc.py run --run results/S5d_<stamp> [--workers 2]
    python experiments/S5d_mc.py decide --run results/S5d_<stamp>

Plan: experiments/S5d_config.json; written description: experiments/S5d_protocol.md.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S5_pex as PEX  # noqa: E402
import S5a_postlayout_ppa as A  # noqa: E402
from pcm_acam.branch_post import IVCurve  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import ngspice_version, run_netlist  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S5d_config.json"
PROTOCOL = ROOT / "experiments" / "S5d_protocol.md"
CODE = Path(__file__).resolve()
CFG = json.loads(CFG_PATH.read_text())
ACFG = json.loads((ROOT / CFG["inputs"]["s5a_config"]).read_text())
L = ACFG["levels"]
LSB = 1.0 / (L - 1)
STEP_V = 0.0005
N_DL = 2001
WIN_LSB = 2.0


def hashes() -> Dict[str, str]:
    files = [CFG_PATH, PROTOCOL, CODE, ROOT / "experiments" / "S5_pex.py", ROOT / "experiments" / "S5a_postlayout_ppa.py",
             ROOT / CFG["inputs"]["s5a_config"], ROOT / CFG["inputs"]["s4v_run"] / "part_b.json"]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


# ----------------------------------------------------------------------------------------------- setup
def binding(ks: str) -> dict:
    sel = json.loads((ROOT / CFG["inputs"]["s4v_run"] / "part_b.json").read_text())["selections"]
    s = next(x for x in sel if x["scenario"] == CFG["group"]["scenario"] and x["group"] == CFG["group"]["group"])
    for r in ("U", "M"):
        if s[r]["ks"] == ks:
            return {"pair": s[r]["range_pair"], "a": s[r]["range_a"]}
    raise KeyError(ks)


def parse_tag(tag: str) -> dict:
    """'ff27_v162' -> corner ff, 27 C, 1.62 V; 'sfm40_v198' -> sf, -40 C, 1.98 V; no suffix: 1.8 V."""
    base, _, v = tag.partition("_v")
    corner = base[:2]
    t = base[2:]
    temp = -float(t[1:]) if t.startswith("m") else float(t)
    return {"tag": tag, "corner": corner, "temp": temp, "vdd": float(v) / 100 if v else 1.8}


def draws(n: int) -> np.ndarray:
    rng = np.random.default_rng(CFG["seed"])
    d = rng.standard_normal((n, len(PEX.ROLES), len(PEX.MM_KEYS)))
    return np.concatenate([np.zeros((1,) + d.shape[1:]), d])          # instance 0: nominal


def params(d: np.ndarray) -> str:
    return " ".join(f"m_{r}_{k}={d[a, b]:.9g}" for a, r in enumerate(PEX.ROLES) for b, k in enumerate(PEX.MM_KEYS))


def header(pt: dict, sub: Path, title: str) -> List[str]:
    return A.header(ACFG, pt["corner"], pt["temp"], sub, title)


def scale_vec(v: Dict[str, np.ndarray]) -> np.ndarray:
    for k in ("v(v-sweep)", "v-sweep", "sweep"):
        if k in v:
            return v[k]
    raise KeyError(f"no sweep vector in {list(v)[:5]}")


def crossing(x: np.ndarray, y: np.ndarray, level: float) -> float:
    """First x at which y crosses level (linear interpolation); NaN if it does not."""
    dy = y - level
    k = np.where((dy[:-1] * dy[1:] <= 0) & ((dy[:-1] != 0) | (dy[1:] != 0)))[0]
    if k.size == 0:
        return float("nan")
    i = int(k[0])
    if y[i + 1] == y[i]:
        return float(x[i])
    return float(x[i] + (level - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))


class Map:
    """Nominal input map and supplies at one point (as S5a / S4q): data line M(x) = V at which the nominal lower
    divider (V_DS = V_sw,nom) conducts a_map G(x) D; supplies V_sw,nom + D and V_Y*,nom + D (input remap) or + D / a
    (supply node). The divider curve keeps currents above 1 nA (the map uses G D >= 0.5 uA)."""

    def __init__(self, ch: dict, node: str, d: float, a: float):
        self.cx = IVCurve.from_arrays(np.array(ch["div_x"]["vg"]), np.array(ch["div_x"]["i"]), i_floor=1e-9)
        self.d, self.a_map = d, (a if node == "dac_remap" else 1.0)
        sl = d if node == "dac_remap" else d / a
        self.v_sl_lo, self.v_sl_hi = ch["vsw"] + sl, ch["vy"] + sl
        self.g_lo = ACFG["pcm"]["g_lo_us"] * 1e-6
        self.dg = (ACFG["pcm"]["g_hi_us"] - ACFG["pcm"]["g_lo_us"]) * 1e-6

    def v_dl(self, x) -> np.ndarray:
        return self.cx.v_at(self.a_map * (self.g_lo + np.asarray(x, float) * self.dg) * self.d)

    def x_of(self, v: float) -> float:
        g = float(self.cx.i_at(np.array([v]))[0]) / (self.a_map * self.d)
        return (g - self.g_lo) / self.dg


# ----------------------------------------------------------------------------------------------- phases of one point
def switching(cell: dict, pt: dict, dr: np.ndarray) -> dict:
    """V_sw,lo, V_sw,up and V_Y* of every instance at one point (one DC sweep of three copy sets)."""
    vdd = pt["vdd"]
    sub = Path(cell["sub_mm"])
    lines = header(pt, sub, f"S5d {cell['name']} {pt['tag']} switching")
    lines += ["vu u 0 0", f"vp vp 0 {vdd:.9g}", "vdl dl 0 0", "vsl sl 0 0"]
    n = dr.shape[0]
    for i in range(n):
        p = params(dr[i])
        # lower pull-down: X swept, Y at VDD
        lines += [f"vmla{i} mla{i} 0 {vdd:.9g}", f"exa{i} xa{i} 0 u 0 1", f"vya{i} ya{i} 0 {vdd:.9g}",
                  f"xia{i} dl mla{i} 0 vp vp 0 xa{i} ya{i} za{i} sl sl {cell['subname']} {p}"]
        # upper pull-down: Z swept, X at 0, Y at 0
        lines += [f"vmlb{i} mlb{i} 0 {vdd:.9g}", f"ezb{i} zb{i} 0 u 0 1", f"vxb{i} xb{i} 0 0", f"vyb{i} yb{i} 0 0",
                  f"xib{i} dl mlb{i} 0 vp vp 0 xb{i} yb{i} zb{i} sl sl {cell['subname']} {p}"]
        # inverter: Y swept, X at 0, Z free
        lines += [f"vmlc{i} mlc{i} 0 {vdd:.9g}", f"eyc{i} yc{i} 0 u 0 1", f"vxc{i} xc{i} 0 0",
                  f"xic{i} dl mlc{i} 0 vp vp 0 xc{i} yc{i} zc{i} sl sl {cell['subname']} {p}"]
    lines += [ACFG["settle"]["spice_options"], f".dc vu 0 {vdd:.9g} {STEP_V}", ".end"]
    v = run_netlist("\n".join(lines) + "\n", timeout=7200)
    u = scale_vec(v)
    sz = cell["sizes"]
    i_lo = 100e-9 * sz["pd_lo"]["w"] / sz["pd_lo"]["l"]
    i_up = 100e-9 * sz["pd_up"]["w"] / sz["pd_up"]["l"]
    out = {"vsw_lo": [], "vsw_up": [], "vy": []}
    for i in range(n):
        ia = -v[f"i(vmla{i})"]
        ib = -v[f"i(vmlb{i})"]
        out["vsw_lo"].append(crossing(u, ia - ia[0], i_lo))
        out["vsw_up"].append(crossing(u, ib - ib[0], i_up))
        out["vy"].append(crossing(u, v[f"v(zc{i})"], out["vsw_up"][-1]))
    return out


def verify(cell: dict, pt: dict, dr: np.ndarray, sw: dict, ch: dict) -> dict:
    """Threshold verify at P: G_lo and G_up per instance and level (data line at the nominal map of P)."""
    vdd, d = pt["vdd"], cell["d"]
    st = Map(ch, cell["node"], d, 1.0)
    v_t = st.v_dl(np.arange(L) * LSB)
    lo_dl, hi_dl = float(v_t.min()) - 0.02, float(v_t.max()) + 0.02
    sub = Path(cell["sub_mm"])
    lines = header(pt, sub, f"S5d {cell['name']} {pt['tag']} verify")
    lines += ["vu dl 0 0", f"vp vp 0 {vdd:.9g}", f"vml ml 0 {vdd:.9g}", "vsl sl 0 0"]
    n = dr.shape[0]
    for i in range(n):
        lines += [f"vx{i} x{i} 0 {sw['vsw_lo'][i]:.12g}", f"vy{i} y{i} 0 {sw['vy'][i]:.12g}",
                  f"xc{i} dl ml 0 vp vp 0 x{i} y{i} z{i} sl sl {cell['subname']} {params(dr[i])}"]
    lines += [ACFG["settle"]["spice_options"], f".dc vu {lo_dl:.9g} {hi_dl:.9g} 0.00025", ".end"]
    v = run_netlist("\n".join(lines) + "\n", timeout=7200)
    u = scale_vec(v)
    g_lo, g_up = [], []
    v_sl_lo, v_sl_hi = ch["vsw"] + d, ch["vy"] + d
    for i in range(n):
        il = -v[f"i(vx{i})"]
        iu = -v[f"i(vy{i})"]
        il_t = np.exp(np.interp(v_t, u, np.log(np.maximum(il, 1e-30))))
        iu_t = np.exp(np.interp(v_t, u, np.log(np.maximum(iu, 1e-30))))
        g_lo.append((il_t / (v_sl_lo - sw["vsw_lo"][i])).tolist())
        g_up.append((iu_t / (v_sl_hi - sw["vy"][i])).tolist())
    return {"g_lo": g_lo, "g_up": g_up, "v_dl_theta": v_t.tolist(), "v_sl_lo": v_sl_lo, "v_sl_hi": v_sl_hi}


def read(cell: dict, pt: dict, a: float, dr: np.ndarray, sw_r: dict, prog: dict, ch_r: dict,
         inst: List[int]) -> dict:
    """Read at R: bound of each branch per instance and level, in LSB from theta."""
    vdd, d = pt["vdd"], cell["d"]
    st = Map(ch_r, cell["node"], d, a)
    th = np.arange(L) * LSB
    c_j = st.v_dl(th)
    lo_ = st.v_dl(th - WIN_LSB * LSB)
    hi_ = st.v_dl(th + WIN_LSB * LSB)
    s_j = np.maximum(np.abs(hi_ - c_j), np.abs(c_j - lo_))
    if not np.all(np.isfinite(s_j)):
        s_j = np.where(np.isfinite(s_j), s_j, np.nanmax(s_j))
    sub = Path(cell["sub_mm"])
    lines = header(pt, sub, f"S5d {cell['name']} {pt['tag']} read a={a:.4f}")
    lines += ["vu u 0 0", f"vp vp 0 {vdd:.9g}", f"vml ml 0 {vdd:.9g}", f"vsllo slo 0 {st.v_sl_lo:.12g}",
              f"vslhi shi 0 {st.v_sl_hi:.12g}"]
    meta = []
    for i in inst:
        for j in range(L):
            c = len(meta)
            lines += [f"bdl{c} dl{c} 0 v={{{c_j[j]:.12g} + {s_j[j]:.12g} * v(u)}}",
                      f"rlo{c} slo x{c} {1.0 / (a * prog['g_lo'][i][j]):.12g}",
                      f"rhi{c} shi y{c} {1.0 / (a * prog['g_up'][i][j]):.12g}",
                      f"xc{c} dl{c} ml 0 vp vp 0 x{c} y{c} z{c} slo shi {cell['subname']} {params(dr[i])}"]
            meta.append((i, j))
    lines += [ACFG["settle"]["spice_options"], f".dc vu -1 1 {2.0 / (N_DL - 1):.9g}", ".end"]
    v = run_netlist("\n".join(lines) + "\n", timeout=7200)
    u = scale_vec(v)
    out = {"lo": {}, "up": {}}
    for c, (i, j) in enumerate(meta):
        for br, node, lev in (("lo", "x", sw_r["vsw_lo"][i]), ("up", "z", sw_r["vsw_up"][i])):
            uc = crossing(u, v[f"v({node}{c})"], lev)
            if math.isfinite(uc):
                e = (st.x_of(c_j[j] + s_j[j] * uc) - th[j]) / LSB
            else:
                e = float("nan")
            out[br].setdefault(str(i), [None] * L)[j] = e
    return out


def model_values(ks: str, pair: List[str], a: float) -> dict:
    import S4q_noniso as S
    cfgs = S.load_all()
    cfg_q, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = cfgs
    mp = S.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a_, **k_: None, pair[0])
    mr = S.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a_, **k_: None, pair[1])
    r, lo, up = S.pair_values(mp, mr, S.parse_ks(ks), a, S.J.nl_grid(jcfg))
    return {"lo": [float(x) for x in lo], "up": [float(x) for x in up], "e15_L6T": r["e15_L6T"],
            "e15_UINV": r["e15_UINV"]}


def ml_lump(cell: dict, pt: dict, ch_r: dict) -> dict:
    """C_ML,row, C_ML,cell (S5a precharge method) and the sense time of the nominal cell with the lumped line."""
    cond = {"name": pt["tag"], "corner": pt["corner"], "t_r": pt["temp"], "vdd": pt["vdd"]}
    r = A.ml_job({"cfg": ACFG, "cell": {"name": cell["name"], "sub": cell["subname_plain"]}, "cond": cond,
                  "ch_r": ch_r, "sub_path": cell["sub_plain"]})
    c_lump = r["c_ml_row_f"] - r["c_ml_cell_f"]
    return {"c_ml_row_f": r["c_ml_row_f"], "c_ml_cell_f": r["c_ml_cell_f"], "c_lump_f": c_lump,
            "t_s16_s": r["t_s_s"]}


def tran_decisions(cell: dict, pt: dict, a: float, dr: np.ndarray, sw_r: dict, prog: dict, ch_r: dict,
                   bounds: dict, ml: dict, i: int) -> dict:
    """Match-line decisions of instance i at its DC bounds +- delta (each branch alone); copy 0 of the netlist is
    the nominal cell at V_sw,nom(R) (sets t_s)."""
    vdd, d = pt["vdd"], cell["d"]
    st = Map(ch_r, cell["node"], d, a)
    sub = Path(cell["sub_mm"])
    tc = CFG["transient"]
    lines = header(pt, sub, f"S5d {cell['name']} {pt['tag']} tran inst {i}")
    lines += [f"vp vp 0 {vdd:.9g}", f"vsllo slo 0 {st.v_sl_lo:.12g}", f"vslhi shi 0 {st.v_sl_hi:.12g}"]
    ics, meta = [], []
    # nominal reference copy
    lines += ["vdlr dlr 0 0", f"vxr xr 0 {ch_r['vsw']:.12g}", f"vyr yr 0 {vdd:.9g}", f"clr mlr 0 {ml['c_lump_f']:.6g}",
              f"xr dlr mlr 0 vp vp 0 xr yr zr slo shi {cell['subname']} {params(np.zeros_like(dr[0]))}"]
    ics.append(f"v(mlr)={vdd:.9g}")
    c = 0
    for br in ("lo", "up"):
        for j in range(L):
            e = bounds[br][str(i)][j]
            if e is None or not math.isfinite(e):
                continue
            for dl_ in tc["delta_lsb"]:
                for side in ("out", "in"):
                    sgn = (-1 if side == "out" else 1) if br == "lo" else (1 if side == "out" else -1)
                    x = j * LSB + (e + sgn * dl_) * LSB
                    vdl = float(st.v_dl(np.array([x]))[0])
                    lines += [f"vdl{c} dl{c} 0 {vdl:.12g}", f"cl{c} ml{c} 0 {ml['c_lump_f']:.6g}",
                              f"rlo{c} slo x{c} {1.0 / (a * prog['g_lo'][i][j]):.12g}",
                              f"rhi{c} shi y{c} {1.0 / (a * prog['g_up'][i][j]):.12g}",
                              f"chl{c} x{c} 0 {ACFG['pcm']['c_electrode_f']:.6g}",
                              f"chh{c} y{c} 0 {ACFG['pcm']['c_electrode_f']:.6g}"]
                    lines.append(f"vyf{c} y{c} 0 {vdd:.9g}" if br == "lo" else f"vxf{c} x{c} 0 0")
                    lines.append(f"xc{c} dl{c} ml{c} 0 vp vp 0 x{c} y{c} z{c} slo shi {cell['subname']} "
                                 f"{params(dr[i])}")
                    ics.append(f"v(ml{c})={vdd:.9g}")
                    meta.append((br, j, dl_, side, c))
                    c += 1
    t_stop = 3.0 * ml["t_s16_s"]
    lines += [".ic " + " ".join(ics), ".save v(mlr) " + " ".join(f"v(ml{k})" for k in range(c)),
              ACFG["settle"]["spice_options"], f".tran {t_stop / 6000:.6g} {t_stop:.6g} 0 {t_stop / 6000:.6g}", ".end"]
    v = run_netlist("\n".join(lines) + "\n", timeout=7200)
    t = v["time"]
    vref = ACFG["ml"]["v_ref_frac"] * vdd
    t_s = crossing(t, v["v(mlr)"], vref)
    rows = []
    for br, j, dl_, side, cc in meta:
        vm = float(np.interp(t_s, t, v[f"v(ml{cc})"]))
        mism = vm < vref
        rows.append({"branch": br, "level": j, "delta": dl_, "side": side, "v_ml_at_ts": vm, "mismatch": bool(mism),
                     "agrees": bool(mism == (side == "out"))})
    return {"inst": i, "t_s_s": t_s, "rows": rows}


# ----------------------------------------------------------------------------------------------- jobs
def plain(cell: dict) -> dict:
    """The nominal extracted cell in the form S5a expects."""
    return {"name": cell["name"], "sub": cell["subname_plain"], "sub_path": cell["sub_plain"], "sizes": cell["sizes"]}


def case_job(arg: dict) -> dict:
    """One (cell, pair): switching at P and R, verify at P, read at R, model, nominal check."""
    t0 = time.time()
    cell, pair, a, n = arg["cell"], arg["pair"], arg["a"], arg["n"]
    dr = draws(CFG["instances"])[: n + 1]
    pp, pr = parse_tag(pair[0]), parse_tag(pair[1])
    ch_p = A.characterize(ACFG, plain(cell), pp["corner"], pp["temp"], pp["vdd"])
    ch_r = A.characterize(ACFG, plain(cell), pr["corner"], pr["temp"], pr["vdd"])
    sw_p = switching(cell, pp, dr)
    sw_r = switching(cell, pr, dr)
    prog = verify(cell, pp, dr, sw_p, ch_p)
    bounds = {"lo": {}, "up": {}}
    batch = arg["batch"]
    ids = list(range(1, n + 1))
    for b in range(0, len(ids), batch):
        r = read(cell, pr, a, dr, sw_r, prog, ch_r, ids[b:b + batch])
        for br in ("lo", "up"):
            bounds[br].update(r[br])
    # nominal instance read at P with a = 1 (R1d)
    nom = read(cell, pp, 1.0, dr, sw_p, prog, ch_p, [0])
    model = model_values(cell["key"], pair, a)
    ml = ml_lump(cell, pr, ch_r)
    return {"ml": ml, "cell": cell["name"], "key": cell["key"], "pair": pair, "a": a, "n": n,
            "char_p": {k: ch_p[k] for k in ("vsw", "vy", "vsw_up")}, "char_r": {k: ch_r[k] for k in ("vsw", "vy", "vsw_up")},
            "sw_p": sw_p, "sw_r": sw_r, "prog": prog, "bounds": bounds, "nominal_at_p": nom, "model": model,
            "elapsed_s": round(time.time() - t0, 1)}


def tran_job(arg: dict) -> dict:
    t0 = time.time()
    rec = arg["rec"]
    cell, pair, a = arg["cell"], rec["pair"], rec["a"]
    pr = parse_tag(pair[1])
    dr = draws(CFG["instances"])
    ch_r = A.characterize(ACFG, plain(cell), pr["corner"], pr["temp"], pr["vdd"])
    ml = rec["ml"]
    out = []
    for i in arg["inst"]:
        out.append(tran_decisions(cell, pr, a, dr, rec["sw_r"], rec["prog"], ch_r, rec["bounds"], ml, i))
    return {"cell": cell["name"], "key": cell["key"], "pair": pair, "ml": ml, "inst": out,
            "elapsed_s": round(time.time() - t0, 1)}


# ----------------------------------------------------------------------------------------------- phases
def cells_of(run: Path) -> List[dict]:
    idx = A.cell_index(ACFG)
    out = []
    for ks in CFG["cells"]:
        c = idx[ks]
        name = c["name"]
        p = PEX.extract(ROOT / c["mag"], ROOT / ACFG["tech"], run / "pex" / name)
        (run / "pex" / name / f"{name}_mm.spice").write_text(PEX.subckt_mm(p, f"cellmm_{name}"))
        (run / "pex" / name / f"{name}_sub.spice").write_text(PEX.subckt(p, f"cell_{name}"))
        f = A.key_fields(ks)
        out.append({"name": name, "key": ks, "node": f["node"], "d": f["d"], "sizes": PEX.device_sizes(p),
                    "subname": f"cellmm_{name}", "sub_mm": str(run / "pex" / name / f"{name}_mm.spice"),
                    "subname_plain": f"cell_{name}", "sub_plain": str(run / "pex" / name / f"{name}_sub.spice")})
    return out


def phase_init(args) -> int:
    run = make_run_dir(ROOT / "results", "S5d", args.smoke)
    write_json(run / "run_info_init.json", {"experiment": "S5d", "smoke": args.smoke,
                                            "start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(),
                                            "environment": environment_info(), "ngspice": ngspice_version(),
                                            "magic": PEX.magic_version()})
    write_json(run / "config_used.json", CFG)
    print(run.relative_to(ROOT))
    return 0


def phase_run(args) -> int:
    run = ROOT / args.run
    smoke = run.name.endswith("_smoke")
    log = make_logger(run / "run.log")
    write_json(run / f"run_info_run_{now_jst().strftime('%H%M%S')}.json",
               {"start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes(), "workers": args.workers})
    cells = cells_of(run)
    write_json(run / "cells.json", cells, indent=1)
    n = CFG["smoke"]["instances"] if smoke else CFG["instances"]
    n_tr = CFG["smoke"]["transient_instances"] if smoke else CFG["transient"]["instances"]
    pairs = []
    for c in cells:
        b = binding(c["key"])
        pairs.append((tuple(b["pair"]), b["a"]))
    cases = [(c, list(p), a) for c in cells for p, a in dict.fromkeys(pairs)]
    if smoke:
        cases = [(c, p, a) for c, p, a in cases if binding(c["key"])["pair"] == p]
    out_p = run / "cases.jsonl"
    done = set()
    if out_p.exists():
        for line in out_p.read_text().splitlines():
            r = json.loads(line)
            done.add((r["key"], tuple(r["pair"])))
    jobs = [{"cell": c, "pair": p, "a": a, "n": n, "batch": 25} for c, p, a in cases if (c["key"], tuple(p)) not in done]
    log(f"{len(cases)} cases, {len(jobs)} to run, {n} instances")
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for k, r in enumerate(ex.map(case_job, jobs)):
            with open(out_p, "a") as f:
                f.write(json.dumps(r) + "\n")
            log(f"case {r['cell']} {'>'.join(r['pair'])} done, {k + 1}/{len(jobs)} ({r['elapsed_s']} s)")
    recs = [json.loads(x) for x in out_p.read_text().splitlines()]
    tr_p = run / "tran.jsonl"
    tdone = set()
    if tr_p.exists():
        for line in tr_p.read_text().splitlines():
            r = json.loads(line)
            tdone.add((r["key"], tuple(r["pair"]), r["inst"][0]["inst"]))
    tjobs = []
    for rec in recs:
        cell = next(c for c in cells if c["key"] == rec["key"])
        for i in range(1, n_tr + 1):
            if (rec["key"], tuple(rec["pair"]), i) not in tdone:
                tjobs.append({"cell": cell, "rec": rec, "inst": [i]})
    log(f"{len(tjobs)} transient jobs")
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for k, r in enumerate(ex.map(tran_job, tjobs)):
            with open(tr_p, "a") as f:
                f.write(json.dumps(r) + "\n")
            log(f"tran {r['cell']} {'>'.join(r['pair'])} inst {r['inst'][0]['inst']} done, {k + 1}/{len(tjobs)}")
    log("run: done")
    return 0


def rms(x) -> float:
    x = np.asarray(x, float)
    return float(np.sqrt(np.mean(x * x)))


def phase_decide(args) -> int:
    run = ROOT / args.run
    write_json(run / "run_info_decide.json", {"start_jst": now_jst().isoformat(timespec="seconds"), "sha256": hashes()})
    recs = [json.loads(x) for x in (run / "cases.jsonl").read_text().splitlines()]
    trs = [json.loads(x) for x in (run / "tran.jsonl").read_text().splitlines()] if (run / "tran.jsonl").exists() else []
    r1, r2, comp = [], [], []
    n_agree, n_cons = 0, 0
    for rec in recs:
        cp, cr = rec["char_p"], rec["char_r"]
        r1.append({"case": f"{rec['cell']} {'>'.join(rec['pair'])}",
                   "vsw_p_dev_v": abs(rec["sw_p"]["vsw_lo"][0] - cp["vsw"]), "vy_p_dev_v": abs(rec["sw_p"]["vy"][0] - cp["vy"]),
                   "vsw_r_dev_v": abs(rec["sw_r"]["vsw_lo"][0] - cr["vsw"]), "vy_r_dev_v": abs(rec["sw_r"]["vy"][0] - cr["vy"]),
                   "nominal_at_p_max_lsb": max(abs(e) for br in ("lo", "up") for e in rec["nominal_at_p"][br]["0"])})
        for br, mk in (("lo", "e15_L6T"), ("up", "e15_UINV")):
            per_inst = rec["bounds"][br]
            arr = np.array([[np.nan if e is None else e for e in per_inst[str(i)]] for i in range(1, rec["n"] + 1)])
            found = np.isfinite(arr)
            r2.append({"case": f"{rec['cell']} {'>'.join(rec['pair'])} {br}", "found_share": float(found.mean()),
                       "missing": [[int(i) + 1, int(j)] for i, j in zip(*np.where(~found))]})
            per_level = [rms(arr[found[:, j], j]) for j in range(L)]
            mean_level = [float(np.mean(arr[found[:, j], j])) for j in range(L)]
            e_mc = rms(per_level)
            e_mod = rec["model"][mk]
            ok = abs(e_mc - e_mod) <= max(0.15 * e_mod, 0.02)
            n_agree += ok
            n_cons += e_mc - e_mod <= max(0.15 * e_mod, 0.02)
            comp.append({"cell": rec["cell"], "key": rec["key"], "pair": rec["pair"], "branch": br, "e_mc_lsb": e_mc,
                         "e_model_lsb": e_mod, "ratio": e_mc / e_mod, "agrees": ok, "per_level_mc": per_level,
                         "per_level_model": rec["model"][br], "mean_per_level_mc": mean_level})
    r1_ok = all(x["vsw_p_dev_v"] <= 1e-3 and x["vy_p_dev_v"] <= 1e-3 and x["vsw_r_dev_v"] <= 1e-3
                and x["vy_r_dev_v"] <= 1e-3 and x["nominal_at_p_max_lsb"] <= 1e-3 for x in r1)
    r2_ok = all(x["found_share"] >= 0.99 for x in r2)
    dec = {}
    for dl_ in CFG["transient"]["delta_lsb"]:
        rows = [r for t in trs for ins in t["inst"] for r in ins["rows"] if r["delta"] == dl_]
        dec[f"{dl_:g}"] = {"agree": sum(r["agrees"] for r in rows), "total": len(rows),
                           "by_case": {}}
        for t in trs:
            k = f"{t['cell']} {'>'.join(t['pair'])}"
            rr = [r for ins in t["inst"] for r in ins["rows"] if r["delta"] == dl_]
            b = dec[f"{dl_:g}"]["by_case"].setdefault(k, [0, 0])
            b[0] += sum(r["agrees"] for r in rr)
            b[1] += len(rr)
    labels = {"Q1d": f"MODEL_AGREES_{n_agree}/{len(comp)}", "Q3d": f"MODEL_CONSERVATIVE_{n_cons}/{len(comp)}"}
    for dl_, v in dec.items():
        labels[f"Q2d_{dl_}"] = f"DECISION_AGREES_AT_{dl_}_{v['agree']}/{v['total']}"
    gate = r1_ok and r2_ok
    write_json(run / "decision.json", {"gate": {"R1d": {"pass": r1_ok, "rows": r1}, "R2d": {"pass": r2_ok, "rows": r2}},
                                       "labels": labels if gate else {}, "labels_if_gate_passed": labels,
                                       "comparison": comp, "decisions": dec,
                                       "end_jst": now_jst().isoformat(timespec="seconds")}, indent=1)
    print(json.dumps({"gate": {"R1d": r1_ok, "R2d": r2_ok}, "labels": labels,
                      "ratios": [[c["cell"], "/".join(c["pair"]), c["branch"], round(c["e_mc_lsb"], 4),
                                  round(c["e_model_lsb"], 4)] for c in comp]}, indent=1))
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
