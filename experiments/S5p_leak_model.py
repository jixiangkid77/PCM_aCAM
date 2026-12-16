"""S5p: nominal leakage weight of a cell at a programming and read point.

The leakage weight is the match-line current of a matched cell one LSB inside both of its bounds (lower threshold at
level j, upper threshold at j + 2, input at j + 1), relative to the current of its lower pull-down at the switching
voltage; the largest value over j = 0..13 is used, as in S5a. I compute it for the nominal cell from three nominal
sweeps: the pull-down at V_DS = 0.75 VDD (the switching voltage is taken at V_DS = VDD, as everywhere), the divider's
I-V surface, and the inverter's transfer curve. The divider node of each branch is the load-line root of the row model
(pcm_acam.row_model.Surface). The upper bound is verified on the curves of the programming point and read on those of
the read point, so a temperature difference between the two moves the upper branch towards its boundary.

The post-layout record takes every current of the weight at V_DS = VDD; I take numerator and reference at
0.75 VDD. The check R2p measures what remains of this and of the layout parasitics.

    python experiments/S5p_leak_model.py --validate [--out <file>]
        compares the model with the stored post-layout records of S5a, S5e, S5f, S5i and S5n (check R2p)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import S4n_system_pvt as N  # noqa: E402
import E4_forest_system as E4  # noqa: E402
from pcm_acam.branch_post import switching_voltage  # noqa: E402
from pcm_acam.inverter import input_at_output, transfer  # noqa: E402
from pcm_acam.io_utils import write_json  # noqa: E402
from pcm_acam.row_model import Surface  # noqa: E402
from pcm_acam.spice_iv import iv_sweep  # noqa: E402

s4, j = N.s4, N.j
# stored condition of the delay records -> (programming tag, read tag)
CONDITIONS = {"tt27": ("tt27", "tt27"), "ss27_m40_v162": ("ss27_v162", "ssm40_v162"),
              "ff27_85_v198": ("ff27_v198", "ff85_v198")}
ENDS = ("a1", "a1y")
V_MID_OVER_VDD = 0.75          # mid-point between the precharge level and the reference of the match line (E4)
SURFACE = {"vds_stop": 1.2, "vds_step": 0.005, "vg_step": 0.001}


class LeakModel:
    def __init__(self):
        _cfg, self.jcfg, self.cfg4, self.e3b, _p0, _g = N.load_all()
        c = self.cfg4["circuit"]
        self.g_lo, self.dg = c["g_lo_us"], c["g_hi_us"] - c["g_lo_us"]
        self.a1y = E4.a_uniform(float(self.cfg4["times_inference_s"]["1y"]), self.cfg4["pcm_model"]["t0"])
        self.pd, self.sf, self.inv = {}, {}, {}

    def env(self, tag: str):
        corner, temp, v = j.parse_tag(tag)
        return j.lib_of(self.jcfg, corner), float(temp), float(v or 1.8)

    def pd_nom(self, k: float, tag: str):
        key = (round(float(k), 6), tag)
        if key not in self.pd:
            lib, temp, vdd = self.env(tag)
            pd = s4.pd_dict(k)
            vg, cur = iv_sweep(lib, pd["device"], pd["w_um"], pd["l_um"], [vdd, V_MID_OVER_VDD * vdd], [None, None],
                               0.0, vdd, 0.0005, temp=temp)
            vsw = float(switching_voltage(vg, cur[0], 100e-9 * pd["w_um"] / pd["l_um"]))
            ln = np.log(np.maximum(cur[1], 1e-30))
            self.pd[key] = (vsw, vg, ln, float(np.interp(vsw, vg, ln)))
        return self.pd[key]

    def surf_nom(self, w: float, l: float, tag: str) -> Surface:
        key = (round(float(w), 6), round(float(l), 6), tag)
        if key not in self.sf:
            lib, temp, vdd = self.env(tag)
            vds = np.round(np.arange(0.0, SURFACE["vds_stop"] + 1e-9, SURFACE["vds_step"]), 6)
            vg, cur = iv_sweep(lib, self.cfg4["circuit"]["divider_device"], w, l, list(vds), [None] * vds.size, 0.0,
                               vdd, SURFACE["vg_step"], temp=temp)
            self.sf[key] = Surface(vg, vds, np.log(np.maximum(cur, 1e-30)))
        return self.sf[key]

    def inv_nom(self, inv: str, tag: str):
        key = (inv, tag)
        if key not in self.inv:
            lib, temp, vdd = self.env(tag)
            sw = {"vg_start": 0.0, "vg_stop": vdd, "vg_step": self.cfg4["pools"]["sweep"]["inverter_step"]}
            y, z = transfer(lib, s4.inv_dict(self.e3b, inv), [None], [None], vdd, sw, temp=temp)
            self.inv[key] = (y, z[0])
        return self.inv[key]

    def weight(self, node: str, d: float, k: float, inv: str, w: float, l: float, tag_p: str, tag_r: str,
               parts: bool = False):
        """Weights at a = 1 and a = a(1 y). parts: (total, lower branch, upper branch) at the level of the maximum."""
        vsw, vg, ln, ln_ref = self.pd_nom(k, tag_r)
        sf = self.surf_nom(w, l, tag_r)
        y, z = self.inv_nom(inv, tag_r)
        vy = float(input_at_output(y, z, vsw))
        if tag_p == tag_r:
            sfp, vswp, vyp = sf, vsw, vy
        else:
            vswp = self.pd_nom(k, tag_p)[0]
            sfp = self.surf_nom(w, l, tag_p)
            yp, zp = self.inv_nom(inv, tag_p)
            vyp = float(input_at_output(yp, zp, vswp))
        jl = np.arange(14)
        one = np.ones(jl.shape)
        g_th = self.g_lo + self.dg * jl / 15.0            # lower bound: the nominal cell is programmed to G(theta)
        g_x = self.g_lo + self.dg * (jl + 1) / 15.0
        g_up = self.g_lo + self.dg * (jl + 2) / 15.0
        # upper bound, verified on the shared data line at the programming point: G = I_div(M0(theta), V_Y*) / D
        v_t = sfp.gate_for_current(g_up * 1e-6 * d, vswp * one, 40)
        g_u = sfp.current(v_t, vyp * one) / d * 1e6
        out = []
        for a in (1.0, self.a1y):
            dd, i_in = (d / a, g_x * 1e-6 * d) if node == "supply" else (d, a * g_x * 1e-6 * d)
            v_dl = sf.gate_for_current(i_in, vsw * one, 40)
            x = sf.node(a * g_th, (vsw + dd) * one, v_dl, 48)
            wl = np.exp(np.interp(x, vg, ln) - ln_ref)
            yn = sf.node(a * g_u, (vy + dd) * one, v_dl, 48)
            wu = np.exp(np.interp(np.interp(yn, y, z), vg, ln) - ln_ref)
            t = wl + wu
            i = int(np.argmax(t))
            out.append((float(t[i]), float(wl[i]), float(wu[i])) if parts else float(t[i]))
        return tuple(out)

    def cell(self, key_t) -> dict:
        """{condition: [weight at a = 1, weight at a(1 y)]} of a design-space key (family, node, D, k, inverter, W, L)."""
        _f, node, d, k, inv, w, l = key_t
        return {c: list(self.weight(node, float(d), float(k), inv, float(w), float(l), p, r))
                for c, (p, r) in CONDITIONS.items()}


def ratio(wm: dict, wu: dict, form: str) -> float:
    """Worst co-design / baseline weight ratio. each: over every condition and drift end; life: per condition, the
    larger of the two drift ends of each cell."""
    if form == "each":
        return max(wm[c][e] / wu[c][e] for c in CONDITIONS for e in (0, 1))
    return max(max(wm[c]) / max(wu[c]) for c in CONDITIONS)


def record_weights(rec: dict) -> dict:
    """The stored post-layout weights of a delay record in the layout of LeakModel.cell."""
    m = rec["metrics"]
    return {c: [m[f"{c}|{e}"]["leak_weight"] for e in ENDS] for c in CONDITIONS}


def validate(delay: dict, lm: "LeakModel | None" = None) -> dict:
    """Model against stored post-layout records: dev = model / record - 1 of every cell, condition and drift end.
    spread = (1 + max dev) / (1 + min dev) bounds the factor between the model ratio and the record ratio of any two
    of these cells."""
    lm, dev = lm or LeakModel(), []
    for ks, rec in sorted(delay.items()):
        if not isinstance(rec, dict) or rec.get("failed") or "metrics" not in rec \
                or any(f"{c}|{e}" not in rec["metrics"] for c in CONDITIONS for e in ENDS):
            continue
        f, node, d, k, inv, w, l = ks.split("|")
        mine, st = lm.cell((f, node, d, k, inv, w, l)), record_weights(rec)
        dev += [{"cell": ks, "condition": c, "end": ENDS[e], "model": mine[c][e], "record": st[c][e],
                 "dev": mine[c][e] / st[c][e] - 1.0} for c in CONDITIONS for e in (0, 1)]
    if not dev:
        return {"cells": 0, "values": 0}
    r = np.array([x["dev"] for x in dev])
    return {"cells": len({x["cell"] for x in dev}), "values": int(r.size), "min": float(r.min()),
            "median": float(np.median(r)), "max": float(r.max()),
            "spread": float((1.0 + r.max()) / (1.0 + r.min())),
            "worst": sorted(dev, key=lambda x: -abs(x["dev"]))[:10]}


def stored_delay_records(paths) -> dict:
    import S5e_reselect as E
    delay = dict(E.s5a_metrics())
    for p in paths:
        delay.update(json.loads((ROOT / p).read_text()))
    return delay


def main() -> int:
    cfg = json.loads((ROOT / "experiments" / "S5p_config.json").read_text())
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--records", nargs="*", default=list(cfg["r2p"]["records"]))
    ap.add_argument("--out")
    a = ap.parse_args()
    if a.validate:
        out = validate(stored_delay_records(a.records))
        out["records"] = list(a.records)
        out["spread_max"] = float(cfg["leak"]["prefilter"]) / float(cfg["leak"]["limit"])
        out["pass"] = bool(out["values"] > 0 and out["spread"] <= out["spread_max"])
        if a.out:
            write_json(ROOT / a.out, out, indent=1)
        print(json.dumps({k: v for k, v in out.items() if k != "worst"}, indent=1))
        return 0 if out["pass"] else 1
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
