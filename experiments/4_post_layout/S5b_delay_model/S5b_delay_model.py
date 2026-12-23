"""S5b: first-order settling model (DC operating point and small-signal pole), validated against S5a.

    python experiments/S5b_delay_model.py predict --s5a results/S5a_<stamp> --out results/S5b_<stamp> [--workers 2]
    python experiments/S5b_delay_model.py validate --out results/S5b_<stamp>

The predictions are written (predict.jsonl, with a SHA-256 in predict_hash.json) before validate reads the S5a
settling results. Plan: experiments/S5b_config.json; written description: experiments/S5b_protocol.md.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S5a_postlayout_ppa as A  # noqa: E402
from pcm_acam.io_utils import environment_info, make_logger, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.spice_iv import SPICEINIT  # noqa: E402

CFG_PATH = ROOT / "experiments" / "S5b_config.json"
CFG = json.loads(CFG_PATH.read_text())
AC_CARD = [CFG["model"]["ac"]]       # replaced by amendment 1 (--amendment 1)
MODEL_UP = (lambda ty, tz: ty + tz) if CFG["model"]["upper"] == "sum" else (lambda ty, tz: max(ty, tz))


def hashes() -> dict:
    files = [CFG_PATH, ROOT / "experiments" / "S5b_protocol.md", Path(__file__).resolve(),
             ROOT / "experiments" / "S5a_postlayout_ppa.py", ROOT / "experiments" / "S5a_config.json"]
    return {str(p.relative_to(ROOT)): sha256_file(p) for p in files}


def ac_f3(lines: list, nodes: list) -> dict:
    """Run an AC sweep and return {node: (f3, gain_lf, flat_rel)}."""
    with tempfile.TemporaryDirectory(prefix="pcm_acam_s5b_") as td:
        (Path(td) / ".spiceinit").write_text(SPICEINIT)
        ctrl = [".control", AC_CARD[0], "wrdata ac.txt " + " ".join(f"vm({n})" for n in nodes),
                "quit", ".endc", ".end"]
        (Path(td) / "net.sp").write_text("\n".join(lines + ctrl) + "\n")
        res = subprocess.run(["ngspice", "-b", "net.sp"], cwd=td, capture_output=True, text=True, timeout=3600)
        low = (res.stdout + res.stderr).lower()
        for bad in ("singular matrix", "no convergence", "unknown subckt", "could not find"):
            if bad in low:
                raise RuntimeError(f"ngspice reported '{bad}':\n{res.stdout[-3000:]}")
        if not (Path(td) / "ac.txt").exists():
            raise RuntimeError(f"AC failed:\n{res.stdout[-3000:]}\n{res.stderr[-2000:]}")
        dat = np.loadtxt(Path(td) / "ac.txt")
    f = dat[:, 0]
    out = {}
    for k, n in enumerate(nodes):
        g = dat[:, 2 * k + 1]
        assert np.allclose(dat[:, 2 * k], f)
        g0 = g[0]
        dec1 = f <= f[0] * 10
        flat = float(np.max(np.abs(g[dec1] / g0 - 1)))
        below = np.where(g < g0 / math.sqrt(2))[0]
        if below.size == 0:
            out[n] = (float("nan"), float(g0), flat)
            continue
        i = below[0]
        # log-log interpolation between the bracketing points
        lf = np.interp(np.log(g0 / math.sqrt(2)), [np.log(g[i]), np.log(g[i - 1])], [np.log(f[i]), np.log(f[i - 1])])
        out[n] = (float(np.exp(lf)), float(g0), flat)
    return out


def predict_job(arg: dict) -> dict:
    cfg, cell, cond, a = arg["cfg"], arg["cell"], arg["cond"], arg["a"]
    t0 = time.time()
    sub = Path(arg["sub_path"])
    corner, tr, vdd = cond["corner"], cond["t_r"], cond["vdd"]
    st = A.Setting(cfg, cell["node"], cell["d"], arg["ch_p"], arg["ch_r"], a)
    L = cfg["levels"]
    lsb = 1.0 / (L - 1)
    tol = cfg["settle"]["tolerance_lsb"] * lsb
    c_pcm = cfg["pcm"]["c_electrode_f"]
    title = f"S5b {cell['name']} {cond['name']} a={a:.4f}"
    xps = cfg["settle"]["x_prev"]
    # DC: theta - tol, theta, theta + tol and every x_prev, bounds of level j
    lines = A.header(cfg, corner, tr, sub, title + " dc")
    meta, i = [], 0
    for j in range(L):
        g_lo, g_hi = st.g_prog(j)
        th = j * lsb
        for tag, x in [("m", th - tol), ("c", th), ("p", th + tol)] + [(f"x{xp:g}", xp) for xp in xps]:
            lines.append(f"vdl{i} dl{i} 0 {float(st.v_dl(np.array([x]))[0]):.12g}")
            lines += A.copy_lines(i, cell["sub"], vdd, st.v_sl_lo, st.v_sl_hi, a * g_lo, a * g_hi, f"dl{i}", c_pcm)
            meta.append((j, tag, i))
            i += 1
    lines += [cfg["settle"]["spice_options"], ".op", ".end"]
    dc = A.run_spice("\n".join(lines) + "\n")
    v = {}
    for j, tag, ii in meta:
        v[(j, tag)] = {n: float(dc[f"v({n}{ii})"][0]) for n in ("x", "y", "z")}
    # lower node at theta against V_sw(R) (R1b), in LSB through the band slope
    r1 = []
    for j in range(L):
        s = abs(v[(j, "p")]["x"] - v[(j, "m")]["x"]) / (2 * cfg["settle"]["tolerance_lsb"])
        r1.append(abs(v[(j, "c")]["x"] - st.vsw_r) / s if s > 0 else float("inf"))
    # driving-point impedance of each decision node at theta (AC current injected into the node, DL held)
    tau = {}
    for n in ("x", "y", "z"):
        lines = A.header(cfg, corner, tr, sub, title + f" ac {n}")
        for j in range(L):
            g_lo, g_hi = st.g_prog(j)
            lines.append(f"vdl{j} dl{j} 0 {float(st.v_dl(np.array([j * lsb]))[0]):.12g}")
            lines += A.copy_lines(j, cell["sub"], vdd, st.v_sl_lo, st.v_sl_hi, a * g_lo, a * g_hi, f"dl{j}", c_pcm)
            lines.append(f"iinj{j} 0 {n}{j} DC 0 AC 1")
        lines.append(cfg["settle"]["spice_options"])
        for nj, val in ac_f3(lines, [f"{n}{j}" for j in range(L)]).items():
            tau[nj] = val
    rows = []
    for j in range(L):
        for xp in xps:
            rec = {"level": j, "x_prev": xp}
            for n in ("x", "y", "z"):
                f3, g0, flat = tau[f"{n}{j}"]
                t_ = 1 / (2 * math.pi * f3) if math.isfinite(f3) else float("nan")
                h = abs(v[(j, "p")][n] - v[(j, "m")][n]) / 2
                dv0 = abs(v[(j, f"x{xp:g}")][n] - v[(j, "c")][n])
                rec[n] = {"tau_s": t_, "f3_hz": f3, "r_lf_ohm": g0, "flat_rel": flat, "h_v": h, "dv0_v": dv0,
                          "t_s": t_ * math.log(dv0 / h) if dv0 > h else 0.0}
            rec["t_lo_s"] = rec["x"]["t_s"]
            rec["t_up_s"] = MODEL_UP(rec["y"]["t_s"], rec["z"]["t_s"])
            rows.append(rec)
    return {"cell": cell["name"], "key": cell["key"], "cond": cond["name"], "a": a, "a_name": arg["a_name"],
            "r1_lsb_max": float(max(r1)), "rows": rows, "elapsed_s": round(time.time() - t0, 1)}


def phase_predict(args) -> int:
    s5a = ROOT / args.s5a
    out = ROOT / args.out
    if out.exists():
        print(f"{out} exists; refusing to overwrite")
        return 2
    out.mkdir(parents=True)
    log = make_logger(out / "run.log")
    cfg = json.loads((s5a / "config_used.json").read_text())
    write_json(out / "run_info.json", {"experiment": "S5b", "start_jst": now_jst().isoformat(timespec="seconds"),
                                       "s5a_run": args.s5a, "environment": environment_info(), "sha256": hashes()})
    write_json(out / "config_used.json", CFG)
    if args.amendment == 1:
        am = json.loads((ROOT / "experiments" / "S5b_amendment_1.json").read_text())
        AC_CARD[0] = am["ac"]
        write_json(out / "amendment_used.json", am)
        log(f"amendment 1: {am['ac']}")
    ext = json.loads((s5a / "extraction.json").read_text())["cells"]
    smoke = s5a.name.endswith("_smoke")
    conds = [c for c in cfg["conditions"] if not smoke or c["name"] in cfg["smoke"]["conditions"]]
    drifts = [("a1", 1.0), ("a1y", A.a_1y(cfg))]
    jobs = []
    chars = {}
    for c in ext:
        f = A.key_fields(c["key"])
        cell = {"name": c["cell"], "key": c["key"], "node": f["node"], "d": f["d"], "sub": f"cell_{c['cell']}",
                "sizes": c["sizes"], "sub_path": str(s5a / "pex" / c["cell"] / f"{c['cell']}_sub.spice")}
        for cond in conds:
            for pt, temp in (("P", cond["t_p"]), ("R", cond["t_r"])):
                k = (c["key"], cond["corner"], temp, cond["vdd"])
                if k not in chars:
                    chars[k] = A.characterize(cfg, cell, cond["corner"], temp, cond["vdd"])
            for an, a in drifts:
                jobs.append({"cfg": cfg, "cell": cell, "cond": cond, "a": a, "a_name": an, "sub_path": cell["sub_path"],
                             "ch_p": chars[(c["key"], cond["corner"], cond["t_p"], cond["vdd"])],
                             "ch_r": chars[(c["key"], cond["corner"], cond["t_r"], cond["vdd"])]})
    log(f"{len(jobs)} prediction jobs")
    with ProcessPoolExecutor(max_workers=args.workers) as ex, open(out / "predict.jsonl", "w") as fo:
        for k, r in enumerate(ex.map(predict_job, jobs)):
            fo.write(json.dumps(r) + "\n")
            log(f"{r['cell']} {r['cond']} {r['a_name']} predicted, {k + 1}/{len(jobs)}")
    h = hashlib.sha256((out / "predict.jsonl").read_bytes()).hexdigest()
    write_json(out / "predict_hash.json", {"sha256": h, "jst": now_jst().isoformat(timespec="seconds")})
    log(f"predictions written, sha256 {h}")
    return 0


def phase_validate(args) -> int:
    out = ROOT / args.out
    info = json.loads((out / "run_info.json").read_text())
    s5a = ROOT / info["s5a_run"]
    h = hashlib.sha256((out / "predict.jsonl").read_bytes()).hexdigest()
    assert h == json.loads((out / "predict_hash.json").read_text())["sha256"], "predictions changed"
    pred = {(r["key"], r["cond"], r["a_name"]): r for r in map(json.loads, (out / "predict.jsonl").read_text().splitlines())}
    meas = {}
    for r in map(json.loads, (s5a / "results.jsonl").read_text().splitlines()):
        if r["kind"] == "cell":
            meas[(r["key"], r["cond"], r["a_name"])] = r
    prs = json.loads((s5a / "pairs.json").read_text())
    r1 = {"pass": set(pred) == set(meas) and max(p["r1_lsb_max"] for p in pred.values()) <= 0.001,
          "max_lsb": max(p["r1_lsb_max"] for p in pred.values()), "same_jobs": set(pred) == set(meas)}
    flats = [x[n]["flat_rel"] for p in pred.values() for x in p["rows"] for n in ("x", "y", "z")]
    nan = sum(not math.isfinite(x[n]["tau_s"]) for p in pred.values() for x in p["rows"] for n in ("x", "y", "z"))
    r2 = {"pass": nan == 0 and max(flats) <= 0.01, "f3_missing": nan, "flat_max": max(flats)}
    fac = CFG["validation"]["factor"]
    per, cases = {}, []
    for k, p in pred.items():
        m = meas[k]
        mrow = {(x["level"], x["x_prev"]): x for x in m["rows"]}
        best_p, best_m = (0.0, None), (0.0, None)
        for x in p["rows"]:
            for br in ("lo", "up"):
                tm = mrow[(x["level"], x["x_prev"])][f"settle_{br}_s"]
                tp = x[f"t_{br}_s"]
                cases.append({"key": k[0], "cond": k[1], "a_name": k[2], "level": x["level"], "x_prev": x["x_prev"],
                              "branch": br, "t_pred_s": tp, "t_s5a_s": tm})
                if tp > best_p[0]:
                    best_p = (tp, (x["level"], x["x_prev"], br))
                if tm > best_m[0]:
                    best_m = (tm, (x["level"], x["x_prev"], br))
        per[k] = {"pred_s": best_p[0], "s5a_s": best_m[0], "ratio": best_p[0] / best_m[0],
                  "pred_case": best_p[1], "s5a_case": best_m[1]}
    n_in = sum(1 / fac <= v["ratio"] <= fac for v in per.values())
    conds = sorted({k[1] for k in per})
    pair_rows, n_rank, m_rank = [], 0, 0
    for p in prs:
        rm = max(per[(p["M"], c, an)]["s5a_s"] / per[(p["U"], c, an)]["s5a_s"] for c in conds for an in ("a1", "a1y"))
        rp = max(per[(p["M"], c, an)]["pred_s"] / per[(p["U"], c, an)]["pred_s"] for c in conds for an in ("a1", "a1y"))
        considered = abs(rm - 1) > CFG["validation"]["rank_margin"]
        agree = (rm > 1) == (rp > 1)
        m_rank += considered
        n_rank += considered and agree
        pair_rows.append({"pair": p["pair"], "ratio_s5a": rm, "ratio_pred": rp, "considered": considered,
                          "agree": agree})
    labels = {"Q1b": f"MODEL_WITHIN_FACTOR_{fac:g}_{n_in}/{len(per)}", "Q2b": f"RANK_AGREES_{n_rank}/{m_rank}"}
    ratios = [v["ratio"] for v in per.values()]
    gate = r1["pass"] and r2["pass"]
    write_json(out / "validation.json", {"gate": {"R1b": r1, "R2b": r2}, "labels": labels if gate else {},
                                         "labels_if_gate_passed": labels,
                                         "ratio_min": min(ratios), "ratio_max": max(ratios),
                                         "ratio_median": float(np.median(ratios)),
                                         "per_job": [dict(key=k[0], cond=k[1], a_name=k[2], **v) for k, v in per.items()],
                                         "pairs": pair_rows, "end_jst": now_jst().isoformat(timespec="seconds")},
               indent=1)
    write_json(out / "cases.json", cases)
    print(json.dumps({"gate": {"R1b": r1["pass"], "R2b": r2["pass"]}, "labels": labels,
                      "ratio": [min(ratios), float(np.median(ratios)), max(ratios)]}, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="phase", required=True)
    a = sub.add_parser("predict")
    a.add_argument("--s5a", required=True)
    a.add_argument("--out", required=True)
    a.add_argument("--workers", type=int, default=2)
    a.add_argument("--amendment", type=int, default=0)
    b = sub.add_parser("validate")
    b.add_argument("--out", required=True)
    args = ap.parse_args()
    return phase_predict(args) if args.phase == "predict" else phase_validate(args)


if __name__ == "__main__":
    sys.exit(main())
