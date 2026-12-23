"""S4r after the run: how the area ratios of the selected cells depend on the layout beyond the transistor footprint.

The cost model of every co-design step counts the area of a 6T2M cell as the sum of its six transistor footprints,
(L + 0.58)(W + 0.26) um^2 each: the gate, the contacted source and drain (0.29 um on each side) and the poly end caps
(0.13 um on each side). The six transistors are the two dividers (nfet_01v8), the two pull-downs (nfet_01v8_lvt) and
the nMOS (nfet_01v8) and pMOS (pfet_01v8) of the inverter. The five nMOS have their sources at ground; the pull-downs
share the match line (ML). A layout differs from the footprint sum: it needs spacing between devices, an n-well around
the pMOS, well and substrate taps, gate contacts, contacts to the two PCM devices and routing, and it can share source
and drain diffusion between neighbouring devices. This script asks how far the ratios M/U move under such
differences. It reads stored selections only, is not part of any plan and changes no decision.

Selected cells (all decided groups with a U and an M; S4q I45 at 0.2 and 0.3 LSB equals S4md and S4me and is left out):
  - S4md: 25 points, level 15 not programmed, near-limit clipping signed off by Monte Carlo (4 groups, 3 pairs);
  - S4me: 25 points, all 16 levels programmed, the same sign-off (20 groups, one pair);
  - I25 model: the 25-point selections with the clipping model (S4q I25 with model_only, which reproduces S4o and,
    at level 14, S4m), 0.2 and 0.3 LSB;
  - S4q scenario C (programmed at 27 C, read at -40, 27 or 85 C) and scenario G (programmed and read at any of the
    three temperatures), 0.2 and 0.3 LSB, with the frozen S4r follow-up for G W14|nonlinear|0.2;
  - the decided 0.1 LSB groups of C, G, I25 (both sign-offs) and I45, listed apart (several have ratios above 1).

Checks: R1, the footprint sum rebuilt from every cell key (dividers from the key, pull-downs from k as in P0,
inverter from E3b with the S4e scaling) equals the stored area within 1e-9 um^2; R2, the ratio from these areas equals
the stored ratio of every pair (S4md and S4me selections, S4r system check for C and G at 0.2 and 0.3 LSB, S4q ratio_M
otherwise) within 1e-12; R3, the device types (E3b divider and inverter devices, the pull-down device of the ML
netlist) are the ones assumed here; the S4r follow-up is decided and its last round passed. The script stops if a
check fails.

Models (each gives the ratio of every group and, where it is below 0.80, the common area x80 at which it reaches 0.80;
each isolates one layout effect, their combination can exceed either alone, and none is a layout):
  common    the same area x added to both cells (taps, gate and PCM contacts, routing): (M + x) / (U + x).
  boxes     device spacing: every nMOS footprint grows by m_n = 0.27 um in W and in L (sky130 difftap.3, diffusion
            spacing; the lvtn margins of the pull-downs, lvtn.3a and lvtn.4b, 0.18 um, fit inside it). The pMOS keeps
            0.52 um from n+ diffusion (n-well enclosure 0.18 um, difftap.8, plus n-well to n+ diffusion 0.34 um,
            difftap.9) less the half spacing m_n / 2 of the neighbouring nMOS box: in L it grows by 1.04 - m_n, in W
            (its footprint already holds the 0.13 um end caps) by 0.78 - m_n, plus what the n-well needs to reach its
            minimum width of 0.84 um (nwell.1). Listed for m_n = 0, 0.135 and 0.27 um.
  shared    diffusion sharing on the footprint: the arrangement of the five nMOS into strips that saves the most
            (at most three shared regions: two at ground, one at the ML). Two gates across a shared contact are
            0.28 um apart (licon.11 0.055 + licon.1 0.17 + 0.055), or 0.36 um between an nfet_01v8 and an
            nfet_01v8_lvt gate (lvtn.4b + lvtn.3a), so a shared region saves 0.30 or 0.22 um times the narrower
            device's W + 0.26 um.
  boxes+shared  the two together (m_n = 0.27 um): a shared region also removes the spacing between the two boxes,
            saving 0.57 or 0.49 um times the narrower W + 0.53 um.
  floor     a cell area set by wiring, max(device area, F): the ratio reaches 0.80 at F80 = 0.8 U.
The flag pmos_M_larger marks pairs where M's inverter pMOS has the larger gate area (INV_Sx<m>).

Usage (from the repository root):
    python3 experiments/S4r_posthoc_area.py --out results/S4r_20261204_1636/posthoc_area
"""
import argparse
import itertools
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pcm_acam.io_utils import environment_info, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.ml_transient import DIV_DEV, PD_DEV  # noqa: E402

RES = ROOT / "results"
SRC = {"S4md": RES / "S4md_20261201_2330" / "decision.json",
       "S4me": RES / "S4me_20261202_0214" / "decision.json",
       "S4q": RES / "S4q_20261202_2158" / "selections.json",
       "S4r_followups": RES / "S4r_20261204_1636" / "confirm_result.json",
       "S4r_decision": RES / "S4r_20261204_1636" / "decision.json",
       "E3b": ROOT / "experiments" / "E3b_config.json"}
DW_UM, DL_UM = 0.26, 0.58                    # footprint margins of P0_codesign_probe.py
GAP_SAME, GAP_MIXED = 0.28, 0.36             # gate to gate across a shared contact; nfet_01v8 next to nfet_01v8_lvt
NWELL_ENC, NWELL_NDIFF, NWELL_W = 0.18, 0.34, 0.84
M_N = 0.27                                   # difftap.3
M_N_SWEEP = (0.0, 0.135, 0.27)
X_LIST = (0.5, 1.0, 2.0, 3.0, 5.0, 10.0)
TOL_AREA, TOL_RATIO = 1e-9, 1e-12
SET_ORDER = ("S4md", "S4me", "I25 model", "C", "G", "C 0.1 LSB", "G 0.1 LSB", "I25 0.1 LSB", "I45 0.1 LSB")
MODELS = ("footprint", "boxes", "shared", "boxes+shared")


def inverters() -> dict:
    """INV_S and INV_M of E3b; INV_Sx<m> scales both devices and INV_Sn<m> the nMOS only by sqrt(m) (as in S4e)."""
    base = json.loads(SRC["E3b"].read_text())["circuit"]["inverters"]
    inv = {name: {k: base[name][k] for k in ("wn", "ln", "wp", "lp")} for name in base}
    b = base["INV_S"]
    for m in (2, 4, 8, 12):
        s = math.sqrt(m)
        inv[f"INV_Sx{m}"] = {"wn": round(b["wn"] * s, 4), "ln": round(b["ln"] * s, 4),
                             "wp": round(b["wp"] * s, 4), "lp": round(b["lp"] * s, 4)}
        inv[f"INV_Sn{m}"] = {"wn": round(b["wn"] * s, 4), "ln": round(b["ln"] * s, 4), "wp": b["wp"], "lp": b["lp"]}
    return inv


def device_types() -> list:
    """R3: the device types assumed by the models."""
    c = json.loads(SRC["E3b"].read_text())["circuit"]
    bad = []
    if c["divider_device"] != "nfet_01v8" or DIV_DEV != "sky130_fd_pr__nfet_01v8":
        bad.append(f"R3 divider device {c['divider_device']} / {DIV_DEV}")
    if PD_DEV != "sky130_fd_pr__nfet_01v8_lvt":
        bad.append(f"R3 pull-down device {PD_DEV}")
    for name, v in c["inverters"].items():
        if v["n_dev"] != "nfet_01v8" or v["p_dev"] != "pfet_01v8":
            bad.append(f"R3 inverter {name}: {v['n_dev']} / {v['p_dev']}")
    return bad


def devices(ks: str, inv: dict) -> dict:
    """The six transistors of a cell key family|node|D|k|inverter|W|L as (W, L, threshold flavour)."""
    _, _, _, k, name, w, l = ks.split("|")
    k, w, l = float(k), float(w), float(l)
    v = inv[name]
    return {"div": (w, l, "svt"), "pd": (round(0.42 * math.sqrt(k), 4), round(0.15 * math.sqrt(k), 4), "lvt"),
            "inv_n": (v["wn"], v["ln"], "svt"), "inv_p": (v["wp"], v["lp"])}


def area(d: dict, m_n: float = 0.0, boxes: bool = False) -> float:
    def nbox(w, l, _t):
        return (l + DL_UM + m_n) * (w + DW_UM + m_n)
    wp, lp = d["inv_p"]
    if boxes:
        mw = 2 * (NWELL_ENC + NWELL_NDIFF - DW_UM / 2 - m_n / 2) + max(0.0, NWELL_W - (wp + 2 * NWELL_ENC))
        ml = 2 * (NWELL_ENC + NWELL_NDIFF - m_n / 2)
    else:
        mw = ml = 0.0
    return 2 * nbox(*d["div"]) + 2 * nbox(*d["pd"]) + nbox(*d["inv_n"]) + (lp + DL_UM + ml) * (wp + DW_UM + mw)


def best_sharing(d: dict, m_n: float = 0.0) -> tuple:
    """Largest saving of shared source/drain regions and its arrangement: a matching of the five ground sides plus,
    optionally, the ML between the pull-downs (not together with a ground pair of the two pull-downs: a ring)."""
    dev = {"div_lo": d["div"], "div_up": d["div"], "pd_lo": d["pd"], "pd_up": d["pd"], "inv_n": d["inv_n"]}

    def saving(a, b):
        (wa, _, ta), (wb, _, tb) = dev[a], dev[b]
        gap = GAP_SAME if ta == tb else GAP_MIXED
        return (DL_UM + m_n - gap) * (min(wa, wb) + DW_UM + m_n)

    names = list(dev)
    pairs = list(itertools.combinations(names, 2))
    best = (0.0, ())
    for n in (0, 1, 2):
        for gnd in itertools.combinations(pairs, n):
            used = [x for p in gnd for x in p]
            if len(used) != len(set(used)):
                continue
            for ml in (False, True):
                if ml and ("pd_lo", "pd_up") in gnd:
                    continue
                s = sum(saving(a, b) for a, b in gnd) + (saving("pd_lo", "pd_up") if ml else 0.0)
                if s > best[0] + 1e-12:
                    best = (s, tuple(f"{a}|GND|{b}" for a, b in gnd) + (("pd_lo|ML|pd_up",) if ml else ()))
    return best


def final_cells() -> tuple:
    """(set, group, U, M, stored ratio, its source) for every selected pair, and failed checks."""
    out, bad = [], []
    for run in ("S4md", "S4me"):
        for s in json.loads(SRC[run].read_text())["selections"]:
            if s.get("status") == "decided" and isinstance(s.get("U"), dict) and isinstance(s.get("M"), dict):
                out.append((run, s["group"], s["U"], s["M"], s.get("ratio"), run))
    follow = json.loads(SRC["S4r_followups"].read_text())["followups"]
    checked = json.loads(SRC["S4r_decision"].read_text())["system_checked"]
    for s in json.loads(SRC["S4q"].read_text())["selections"]:
        scn, target = s["scenario"], s["group"].split("|")[-1]
        if s.get("status") != "decided":
            continue
        if scn == "I45" and target != "0.1":
            continue                    # equal to S4md and S4me
        if scn == "I25" and target != "0.1" and not s.get("model_only"):
            continue                    # equal to S4md and S4me
        key = f"{scn}|{s['group']}"
        ratio, src = s.get("ratio_M"), "S4q ratio_M"
        if key in follow:
            f = follow[key]
            if f["selection"].get("status") != "decided" or not f.get("last_round_pass"):
                bad.append(f"follow-up {key} is not decided or its last round did not pass")
            s = f["selection"]          # frozen S4r follow-up replaces the S4q selection
            ratio, src = s.get("ratio_M"), "S4r follow-up ratio_M"
        if key in checked:
            ratio, src = checked[key]["ratio"], "S4r system_checked"
        if not (isinstance(s.get("U"), dict) and isinstance(s.get("M"), dict)):
            bad.append(f"{key}: decided without a U and M pair")
            continue
        if scn in ("C", "G"):
            name = scn if target != "0.1" else f"{scn} 0.1 LSB"
        elif target == "0.1":
            name = f"{scn} 0.1 LSB"
        else:
            name = "I25 model"
        group = s["group"] + (" (model)" if scn == "I25" and s.get("model_only") and target == "0.1" else "")
        out.append((name, group, s["U"], s["M"], ratio, src))
    return out, bad


def x80(u: float, m: float):
    return 4.0 * u - 5.0 * m if m / u < 0.8 else None


def rng(values):
    v = [x for x in values if x is not None]
    return [min(v), max(v)] if v else None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    if out.exists():
        print(f"{out} exists; this script does not overwrite its results")
        return 1
    inv = inverters()
    cells, bad = final_cells()
    bad += device_types()
    rows, r2_sources = [], {}
    for name, group, u, m, r_stored, src in cells:
        du, dm = devices(u["ks"], inv), devices(m["ks"], inv)
        au, am = area(du), area(dm)
        for role, a, c in (("U", au, u), ("M", am, m)):
            if abs(a - c["area"]) > TOL_AREA:
                bad.append(f"R1 {name} {group} {role} {c['ks']}: rebuilt {a:.12f}, stored {c['area']:.12f}")
        r0 = am / au
        if r_stored is None:
            bad.append(f"R2 {name} {group}: no stored ratio")
        elif abs(r0 - r_stored) > TOL_RATIO:
            bad.append(f"R2 {name} {group}: ratio {r0:.15f}, stored {r_stored:.15f} ({src})")
        r2_sources[src] = r2_sources.get(src, 0) + 1
        su, arr_u = best_sharing(du)
        sm, arr_m = best_sharing(dm)
        bsu, _ = best_sharing(du, M_N)
        bsm, _ = best_sharing(dm, M_N)
        areas = {"footprint": (au, am), "boxes": (area(du, M_N, True), area(dm, M_N, True)),
                 "shared": (au - su, am - sm),
                 "boxes+shared": (area(du, M_N, True) - bsu, area(dm, M_N, True) - bsm)}
        row = {"set": name, "group": group, "U": u["ks"], "M": m["ks"], "ratio": r0,
               "ratio_at_x": {f"{x:g}": (am + x) / (au + x) for x in X_LIST}, "F80": 0.8 * au if r0 < 0.8 else None,
               "sharing_U": arr_u, "sharing_M": arr_m,
               "boxes_m_n": {f"{v:g}": area(dm, v, True) / area(du, v, True) for v in M_N_SWEEP},
               "pmos_M_larger": dm["inv_p"][0] * dm["inv_p"][1] > du["inv_p"][0] * du["inv_p"][1] + 1e-12}
        for mdl, (a_u, a_m) in areas.items():
            row[mdl] = {"area_U": a_u, "area_M": a_m, "ratio": a_m / a_u, "x80": x80(a_u, a_m)}
        rows.append(row)
    if bad:
        print("\n".join(bad))
        return 2

    summary = {}
    for name in SET_ORDER:
        g = [r for r in rows if r["set"] == name]
        if not g:
            continue
        s = {"groups": len(g), "distinct_pairs": len({(r["U"], r["M"]) for r in g}),
             "pmos_M_larger": sum(r["pmos_M_larger"] for r in g),
             "below_0.8_at_x": {f"{x:g}": sum(r["ratio_at_x"][f"{x:g}"] < 0.8 for r in g) for x in X_LIST},
             "ratio_at_x": {f"{x:g}": rng(r["ratio_at_x"][f"{x:g}"] for r in g) for x in X_LIST},
             "F80_min": min((r["F80"] for r in g if r["F80"] is not None), default=None),
             "boxes_m_n": {f"{v:g}": rng(r["boxes_m_n"][f"{v:g}"] for r in g) for v in M_N_SWEEP}}
        for mdl in MODELS:
            vals = [r[mdl] for r in g]
            t = {"ratio": rng(v["ratio"] for v in vals), "below_0.8": sum(v["ratio"] < 0.8 for v in vals),
                 "below_1": sum(v["ratio"] < 1.0 for v in vals)}
            fin = [(r["group"], r[mdl]["x80"]) for r in g if r[mdl]["x80"] is not None]
            if fin:
                x_min = min(x for _, x in fin)
                t.update({"x80_min": x_min, "x80_min_groups": [gr for gr, x in fin if x <= x_min + 1e-9],
                          "x80": rng(x for _, x in fin)})
            s[mdl] = t
        summary[name] = s

    out.mkdir(parents=True)
    inputs = {str(p.relative_to(ROOT)): sha256_file(p) for p in SRC.values()}
    inputs[str(Path(__file__).resolve().relative_to(ROOT))] = sha256_file(Path(__file__).resolve())
    write_json(out / "area.json", {
        "start_jst": now_jst().isoformat(timespec="seconds"), "environment": environment_info(), "sha256": inputs,
        "footprint": {"dW_um": DW_UM, "dL_um": DL_UM},
        "boxes": {"m_n_um": M_N, "pmos_L_um": 2 * (NWELL_ENC + NWELL_NDIFF - M_N / 2),
                  "pmos_W_um": 2 * (NWELL_ENC + NWELL_NDIFF - DW_UM / 2 - M_N / 2), "nwell_min_width_um": NWELL_W},
        "shared": {"gap_same_um": GAP_SAME, "gap_mixed_um": GAP_MIXED, "max_regions": 3},
        "x_list_um2": list(X_LIST), "m_n_sweep_um": list(M_N_SWEEP),
        "checks": {"R1": True, "R2": True, "R3": True, "cells": 2 * len(rows), "pairs": len(rows),
                   "R2_sources": r2_sources, "follow_up": "decided, last round passed"},
        "summary": summary, "groups": rows})

    f3 = lambda v: f"{v:.3f}" if v is not None else "-"  # noqa: E731
    rr = lambda r: f"{f3(r[0])}-{f3(r[1])}" if r else "-"  # noqa: E731
    lines = [f"Area beyond the transistor footprint: {len(rows)} selected pairs, {2 * len(rows)} cells. R1 passes for "
             f"every cell, R2 for every pair ({', '.join(f'{k} {n}' for k, n in r2_sources.items())}), R3 for the "
             f"device types.",
             f"Models: footprint (+ common area x); boxes (nMOS +{M_N:g} um; pMOS +{2 * (NWELL_ENC + NWELL_NDIFF - M_N / 2):.2f}"
             f" um in L, +{2 * (NWELL_ENC + NWELL_NDIFF - DW_UM / 2 - M_N / 2):.2f} um in W, n-well at least "
             f"{NWELL_W:g} um wide); shared (best of the strip arrangements, gate gaps {GAP_SAME:g} / {GAP_MIXED:g} um); "
             f"boxes+shared; floor (cell area max(device area, F)).", ""]
    for name, s in summary.items():
        lines.append(f"{name}: {s['groups']} groups ({s['distinct_pairs']} distinct pairs); M has the larger pMOS in "
                     f"{s['pmos_M_larger']}")
        for mdl in MODELS:
            t = s[mdl]
            lines.append(f"  {mdl:12s} ratio {rr(t['ratio'])}, below 0.80: {t['below_0.8']}, below 1: {t['below_1']}"
                         + (f"; 0.80 at a common area of {t['x80_min']:.2f} um^2 or more ({', '.join(t['x80_min_groups'])})"
                            if "x80_min" in t else ""))
        lines.append("  footprint + x: below 0.80 at x = " + ", ".join(f"{x}: {n}" for x, n in s["below_0.8_at_x"].items())
                     + "; ratio at x = 2: " + rr(s["ratio_at_x"]["2"]) + ", 5: " + rr(s["ratio_at_x"]["5"]))
        lines.append("  boxes with nMOS margin " + ", ".join(f"{v} um: {rr(r)}" for v, r in s["boxes_m_n"].items())
                     + (f"; floor 0.80 at F = {s['F80_min']:.2f} um^2" if s["F80_min"] is not None else ""))
    lines.append("")
    lines.append("set          group                          U um2    M um2  ratio    x80  boxes   shared  b+s     x80bs")
    for name in SET_ORDER:
        for r in sorted((r for r in rows if r["set"] == name), key=lambda r: -r["ratio"]):
            fx = lambda v: f"{v:6.2f}" if v is not None else "     -"  # noqa: E731
            lines.append(f"{r['set']:12s} {r['group']:28s} {r['footprint']['area_U']:8.3f} {r['footprint']['area_M']:8.3f}"
                         f" {r['ratio']:6.3f} {fx(r['footprint']['x80'])} {r['boxes']['ratio']:6.3f}"
                         f" {r['shared']['ratio']:6.3f} {r['boxes+shared']['ratio']:6.3f} {fx(r['boxes+shared']['x80'])}")
    (out / "area.log").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[:70]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
