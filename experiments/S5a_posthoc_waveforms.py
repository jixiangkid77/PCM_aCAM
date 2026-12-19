"""S5a post hoc: transient waveforms of one typical final pair, re-simulated with the S5a netlists and settings.

The pair is the one chosen in 10 of 12 groups in C at 0.2 LSB and in G at 0.3 LSB (results/S5p_posthoc_pairs_*):
U|dac_remap|0.3|48|INV_Sn2|2.9098|1.0392 (extracted as c41 in results/S5a_20261209_0021) and
M|dac_remap|0.3|8|INV_Sn2|0.84|2 (extracted as e002 in results/S5e_20261209_1410/s5a). I re-run, with the S5a code
(experiments/S5a_postlayout_ppa.py) and the stored extractions:
- the settling transient of each cell's worst case at ss 27 > -40 °C 1.62 V after one year (level 14, input stepping
  from x = 1, the case that sets the stored settling time of both cells), with the stop time and maximum step of the
  stored record (U: amendment 1, 60 us and 5 ns; M: 6 us and 0.1 ns), saving X, Z and the data line;
- the match-line discharge of the sense-time pass at ff 27 > 85 °C 1.98 V (16 cells, 50 fF, the cell under test at
  V_sw(R)), with the window and step of the stored fine pass, saving the match line.
I check that the settling and sense times computed from the saved waveforms equal the stored values within 1 %
(S5a simulated all 32 cases of a cell in one transient, so its time steps differ from those of one case).

    python experiments/S5a_posthoc_waveforms.py

Writes results/S5a_posthoc_waveforms_<YYYYMMDD_HHMM>/waveforms.npz and waveforms.json.
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
import S5a_postlayout_ppa as S5A  # noqa: E402

CELLS = {
    "U": {"key": "U|dac_remap|0.3|48|INV_Sn2|2.9098|1.0392", "run": ROOT / "results" / "S5a_20261209_0021",
          "t_stop": 6e-05, "t_max_step": 6e-05 / 12000},
    "M": {"key": "M|dac_remap|0.3|8|INV_Sn2|0.84|2", "run": ROOT / "results" / "S5e_20261209_1410" / "s5a",
          "t_stop": 6e-06, "t_max_step": 1e-10},
}
COND_SETTLE, COND_SENSE, LEVEL, X_PREV = "ss27_m40_v162", "ff27_85_v198", 14, 1.0


def cell_of(run: Path, ks: str) -> dict:
    e = next(c for c in json.loads((run / "extraction.json").read_text())["cells"] if c["key"] == ks)
    f = S5A.key_fields(ks)
    return {"name": e["cell"], "key": ks, "node": f["node"], "d": f["d"], "sub": f"cell_{e['cell']}",
            "sizes": e["sizes"], "sub_path": str(run / "pex" / e["cell"] / f"{e['cell']}_sub.spice")}


def stored(run: Path, name: str, cond: str, kind: str, a_name: str = None) -> dict:
    recs = [json.loads(x) for x in (run / "results.jsonl").read_text().splitlines() if x.strip()]
    recs = [r for r in recs if r["kind"] == kind and r["cell"] == name and r["cond"] == cond
            and (a_name is None or r.get("a_name") == a_name)]
    return recs[-1]


def settle_case(cfg, cell, cond, a, t_stop, t_max_step):
    """The S5a DC band and transient of one (level, x_prev) case; returns time, X, Z, DL and the settling times."""
    ch_p = S5A.characterize(cfg, cell, cond["corner"], cond["t_p"], cond["vdd"])
    ch_r = S5A.characterize(cfg, cell, cond["corner"], cond["t_r"], cond["vdd"])
    st = S5A.Setting(cfg, cell["node"], cell["d"], ch_p, ch_r, a)
    lsb = 1.0 / (cfg["levels"] - 1)
    stc = cfg["settle"]
    tol = stc["tolerance_lsb"] * lsb
    c_pcm = cfg["pcm"]["c_electrode_f"]
    vdd = cond["vdd"]
    g_lo, g_hi = st.g_prog(LEVEL)
    th = LEVEL * lsb
    lines = S5A.header(cfg, cond["corner"], cond["t_r"], Path(cell["sub_path"]), "waveform band")
    for i, x in enumerate((th - tol, th, th + tol)):
        v = float(st.v_dl(np.array([x]))[0])
        lines.append(f"vdl{i} dl{i} 0 {v:.12g}")
        lines += S5A.copy_lines(i, cell["sub"], vdd, st.v_sl_lo, st.v_sl_hi, a * g_lo, a * g_hi, f"dl{i}", c_pcm)
    lines += [stc["spice_options"], ".op", ".end"]
    dc = S5A.run_spice("\n".join(lines) + "\n")
    band = {s: (float(dc[f"v(x{i})"][0]), float(dc[f"v(z{i})"][0])) for i, s in ((0, -1), (1, 0), (2, 1))}
    t_e, t_r_ = stc["t_edge_s"], stc["t_rise_s"]
    v1 = float(st.v_dl(np.array([th]))[0])
    v0 = float(st.v_dl(np.array([X_PREV]))[0])
    lines = S5A.header(cfg, cond["corner"], cond["t_r"], Path(cell["sub_path"]), "waveform tran")
    lines.append(f"vdl0 dl0 0 PWL(0 {v0:.12g} {t_e:.6g} {v0:.12g} {t_e + t_r_:.6g} {v1:.12g} {t_stop:.6g} {v1:.12g})")
    lines += S5A.copy_lines(0, cell["sub"], vdd, st.v_sl_lo, st.v_sl_hi, a * g_lo, a * g_hi, "dl0", c_pcm)
    lines += [".save v(x0) v(z0) v(dl0)", stc["spice_options"],
              f".tran {stc['t_step_s']:.6g} {t_stop:.6g} 0 {t_max_step:.6g}", ".end"]
    tv = S5A.run_spice("\n".join(lines) + "\n")
    t = tv["time"]
    out = {"t": t, "x": tv["v(x0)"], "z": tv["v(z0)"], "dl": tv["v(dl0)"], "band": band}
    for br, node, idx in (("lo", "x", 0), ("up", "z", 1)):
        vals = [band[s][idx] for s in (-1, 1)]
        out[f"settle_{br}_s"] = S5A.settle_time(t, tv[f"v({node}0)"], min(vals), max(vals), t_e)
        out[f"slope_{br}_v_per_lsb"] = abs(vals[1] - vals[0]) / (2 * stc["tolerance_lsb"])
        out[f"final_{br}_v"] = band[0][idx]
    return out


def sense_case(cfg, cell, cond, t_coarse):
    """The S5a fine sense pass (window 1.5 t_coarse, step / 4000) with the match line saved."""
    ch_r = S5A.characterize(cfg, cell, cond["corner"], cond["t_r"], cond["vdd"])
    m, n, vdd = cfg["ml"], cfg["ml"]["n_cells"], cond["vdd"]
    lines = S5A.header(cfg, cond["corner"], cond["t_r"], Path(cell["sub_path"]), "waveform sense")
    lines += [f"csa ml 0 {m['c_sa_f']:.6g}", "vdl dl 0 0"]
    for i in range(n):
        lines += S5A.copy_lines(i, cell["sub"], vdd, 0.0, 0.0, 0.0, 0.0, "dl", 0.0, ml="ml",
                                x_force=(ch_r["vsw"] if i == 0 else 0.0), y_force=vdd)
    t_stop = 1.5 * t_coarse
    lines += [f".ic v(ml)={vdd:.9g}", ".save v(ml)", f".tran {t_stop / 4000:.6g} {t_stop:.6g} 0 {t_stop / 4000:.6g}",
              ".options numdgt=10", ".end"]
    tv = S5A.run_spice("\n".join(lines) + "\n")
    t, v = tv["time"], tv["v(ml)"]
    level = m["v_ref_frac"] * vdd
    k = int(np.argmax(v <= level))
    t_s = float(t[k - 1] + (level - v[k - 1]) * (t[k] - t[k - 1]) / (v[k] - v[k - 1]))
    return {"t": t, "ml": v, "t_s_s": t_s}


def main() -> int:
    cfg = S5A.load_cfg()
    conds = {c["name"]: c for c in cfg["conditions"]}
    a1y = S5A.a_1y(cfg)
    arrays, summary = {}, {"cells": {}, "settle_condition": COND_SETTLE, "sense_condition": COND_SENSE,
                           "level": LEVEL, "x_prev": X_PREV, "a": a1y}
    for fam, c in CELLS.items():
        cell = cell_of(c["run"], c["key"])
        rec = stored(c["run"], cell["name"], COND_SETTLE, "cell", "a1y")
        row = next(r for r in rec["rows"] if r["level"] == LEVEL and r["x_prev"] == X_PREV)
        s = settle_case(cfg, cell, conds[COND_SETTLE], a1y, c["t_stop"], c["t_max_step"])
        ml_rec = stored(c["run"], cell["name"], COND_SENSE, "ml")
        q = sense_case(cfg, cell, conds[COND_SENSE], ml_rec["t_s_coarse_s"])
        chk = {"settle_up_s": (s["settle_up_s"], row["settle_up_s"]), "settle_lo_s": (s["settle_lo_s"], row["settle_lo_s"]),
               "t_s_s": (q["t_s_s"], ml_rec["t_s_s"])}
        for k, (new, old) in chk.items():
            # one copy per transient here, 32 copies sharing one time grid in S5a: I allow 1 % for the time steps
            assert abs(new - old) <= 1e-2 * abs(old), (fam, k, new, old)
        summary["cells"][fam] = {"key": c["key"], "cell": cell["name"], "run": str(c["run"].relative_to(ROOT)),
                                 "check_new_vs_stored": chk, "slope_up_v_per_lsb": s["slope_up_v_per_lsb"],
                                 "final_up_v": s["final_up_v"], "slope_lo_v_per_lsb": s["slope_lo_v_per_lsb"],
                                 "final_lo_v": s["final_lo_v"], "vdd_sense": conds[COND_SENSE]["vdd"]}
        for k in ("t", "x", "z", "dl"):
            arrays[f"{fam}_settle_{k}"] = s[k]
        arrays[f"{fam}_sense_t"], arrays[f"{fam}_sense_ml"] = q["t"], q["ml"]
        print(fam, cell["name"], {k: f"{v[0]:.6g} (stored {v[1]:.6g})" for k, v in chk.items()})
    stamp = dt.datetime.now(dt.timezone(dt.timedelta(hours=9))).strftime("%Y%m%d_%H%M")
    od = ROOT / "results" / f"S5a_posthoc_waveforms_{stamp}"
    od.mkdir(parents=True, exist_ok=False)
    np.savez_compressed(od / "waveforms.npz", **arrays)
    (od / "waveforms.json").write_text(json.dumps(summary, indent=1) + "\n")
    print("wrote", od.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
