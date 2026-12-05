"""S4s: test of every rule of the check of the generated layers and contact cuts (sky130_layout/derived.py).

For each of the 50 rules in derived.RULES, small fragments are built from rectangles:
- a passing fragment that meets the rule exactly at its value (or meets a rule without a value);
- one or more failing fragments with a single error of that rule: 5 nm below the value, an overlap the rule forbids,
  or a shape outside the layer that must enclose it.
derived.findings() runs on each fragment as it runs on a layout. The rule under test must report nothing for the
passing fragment and at least one finding for every failing fragment. Only the rule under test is compared: the
fragments lack the rest of a cell, so other rules may report findings in them. The rules with one value for NSDM and
PSDM are tested for both implants. The script stops with an error if a rule of derived.RULES has no test.

No magic run is needed; the fragments are checked with KLayout only. The script changes no file of a run and makes
no decision.

Usage (from the repository root):
    python3 experiments/S4s_rule_test.py [--out DIR]
Writes results/S4s_rule_test_<time>/ (or DIR): rule_test.json, rule_test.log, run_info.json.
"""
import argparse
import sys
from pathlib import Path

import klayout.db as kdb

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pcm_acam.io_utils import environment_info, make_logger, make_run_dir, now_jst, sha256_file, write_json  # noqa: E402
from pcm_acam.sky130_layout import derived  # noqa: E402

DBU = 0.001  # um, as in the GDS that magic writes


def frag(**layers):
    """Merged regions of every layer of derived.LAYERS. A layer is a list of boxes (x1, y1, x2, y2) in um; a box
    written as ("-", x1, y1, x2, y2) is cut out of the layer (a hole)."""
    r = {}
    for k in derived.LAYERS:
        add, cut = kdb.Region(), kdb.Region()
        for b in layers.get(k, []):
            tgt, b = (cut, b[1:]) if b[0] == "-" else (add, b)
            tgt.insert(kdb.Box(*[int(round(v / DBU)) for v in b]))
        reg = add - cut
        reg.merge()
        r[k] = reg
    unknown = set(layers) - set(derived.LAYERS)
    if unknown:
        raise ValueError(f"unknown layers {unknown}")
    return r


# Fragments used by several rules (um)
GATE_N = {"diff": [(0, 0, 1.0, 0.6)], "poly": [(0.4, -0.2, 0.55, 0.8)]}          # nfet, gate x 0.40-0.55
NWELL = [(-3, -3, 4, 4)]
POLY_LIC = {"poly": [(0, 0, 0.5, 0.5)], "licon": [(0.165, 0.165, 0.335, 0.335)]}  # poly contact, no diffusion


def ring(x1, y1, x2, y2, hx1, hy1, hx2, hy2):
    return [(x1, y1, x2, y2), ("-", hx1, hy1, hx2, hy2)]


def imp_cases(tag):
    """Fragments of the n/psd rules for one implant. NSDM goes with n-type diffusion (outside the n-well) and n-type
    tap (inside it); PSDM with p-type diffusion (inside) and p-type tap (outside)."""
    imp = tag.lower()
    own_diff_well = [] if tag == "NSDM" else NWELL      # n-well that makes the diffusion of this implant's type
    own_tap_well = NWELL if tag == "NSDM" else []       # n-well that makes the tap of this implant's type
    opp = ({"tap": [(0, 0, 0.6, 0.6)]} if tag == "NSDM"   # p-type tap (no n-well)
           else {"diff": [(0, 0, 0.6, 0.6)]})            # n-type diffusion (no n-well)
    enc = lambda left: [(left, -0.125, 0.725, 0.725)]  # noqa: E731  around a 0.6 x 0.6 shape at the origin
    # n/psd.10a: NSDM area >= 0.265 um^2; n/psd.10b: PSDM area >= 0.255 um^2
    area_ok, area_bad = (((0, 0, 0.38, 0.70), (0, 0, 0.38, 0.69)) if tag == "NSDM"
                         else ((0, 0, 0.38, 0.68), (0, 0, 0.38, 0.67)))
    area_rule = "n/psd.10a" if tag == "NSDM" else "n/psd.10b"
    return [
        ("n/psd.1", f"n/psd.1:{tag}", {imp: [(0, 0, 0.38, 1.0)]}, [{imp: [(0, 0, 0.375, 1.0)]}]),
        ("n/psd.2", f"n/psd.2:{tag}", {imp: [(0, 0, 0.5, 0.5), (0.88, 0, 1.38, 0.5)]},
         [{imp: [(0, 0, 0.5, 0.5), (0.875, 0, 1.375, 0.5)]}]),
        ("n/psd.5a", f"n/psd.5a:{tag}", {"diff": [(0, 0, 0.6, 0.6)], "nwell": own_diff_well, imp: enc(-0.125)},
         [{"diff": [(0, 0, 0.6, 0.6)], "nwell": own_diff_well, imp: enc(-0.12)}]),
        ("n/psd.5b", f"n/psd.5b:{tag}", {"tap": [(0, 0, 0.6, 0.6)], "nwell": own_tap_well, imp: enc(-0.125)},
         [{"tap": [(0, 0, 0.6, 0.6)], "nwell": own_tap_well, imp: enc(-0.12)}]),
        ("n/psd.7", f"n/psd.7:{tag}", {**opp, imp: [(0.73, 0, 1.5, 0.6)]}, [{**opp, imp: [(0.725, 0, 1.5, 0.6)]}]),
        ("n/psd.8", f"n/psd.8:{tag}", {**opp, imp: [(0.73, 0, 1.5, 0.6)]}, [{**opp, imp: [(0.5, 0, 1.5, 0.6)]}]),
        ("n/psd.9", f"n/psd.9:{tag}", {"diff": [(0, 0, 0.6, 0.6)], "nwell": own_diff_well, imp: enc(-0.125)},
         [{"diff": [(0, 0, 0.6, 0.6)], "nwell": own_diff_well, imp: [(-0.125, -0.125, 0.5, 0.725)]},
          {"tap": [(0, 0, 0.6, 0.6)], "nwell": own_tap_well, imp: [(0.1, -0.125, 0.725, 0.725)]}]),
        (area_rule, f"{area_rule}:{tag}", {imp: [area_ok]}, [{imp: [area_bad]}]),
        ("n/psd.11", f"n/psd.11:{tag}", {imp: ring(0, 0, 2, 2, 0.5, 0.5, 1.0, 1.04)},
         [{imp: ring(0, 0, 2, 2, 0.5, 0.5, 1.0, 1.02)}]),
    ]


def cases():
    """(rule, finding key, passing fragment, failing fragments), layers as lists of boxes in um."""
    c = [
        # NPC
        ("npc.1", "npc.1", {"npc": [(0, 0, 0.27, 1.0)]}, [{"npc": [(0, 0, 0.265, 1.0)]}]),
        ("npc.2", "npc.2", {"npc": [(0, 0, 0.5, 0.5), (0.77, 0, 1.27, 0.5)]},
         [{"npc": [(0, 0, 0.5, 0.5), (0.765, 0, 1.265, 0.5)]}]),
        ("npc.4", "npc.4", {**GATE_N, "npc": [(0.64, 0, 0.94, 0.6)]},
         [{**GATE_N, "npc": [(0.635, 0, 0.935, 0.6)]}, {**GATE_N, "npc": [(0.5, 0, 0.8, 0.6)]}]),
        ("licon.13", "licon.13", {"diff": [(0, 0, 1.0, 0.6)], "licon": [(0.1, 0.2, 0.27, 0.37)],
                                  "npc": [(0.36, 0.2, 0.66, 0.5)]},
         [{"diff": [(0, 0, 1.0, 0.6)], "licon": [(0.1, 0.2, 0.27, 0.37)], "npc": [(0.355, 0.2, 0.655, 0.5)]},
          {"diff": [(0, 0, 1.0, 0.6)], "licon": [(0.1, 0.2, 0.27, 0.37)], "npc": [(0.2, 0.2, 0.5, 0.5)]},
          {"tap": [(0, 0, 1.0, 0.6)], "licon": [(0.1, 0.2, 0.27, 0.37)], "npc": [(0.355, 0.2, 0.655, 0.5)]}]),
        ("licon.15", "licon.15", {**POLY_LIC, "npc": [(0.065, 0.065, 0.435, 0.435)]},
         [{**POLY_LIC, "npc": [(0.07, 0.065, 0.435, 0.435)]}, {**POLY_LIC}]),
        # NSDM and PSDM: the shared rules follow below; licon.9
        ("licon.9", "licon.9", {**POLY_LIC, "psdm": [(0.445, 0, 1.0, 0.5)]},
         [{**POLY_LIC, "psdm": [(0.44, 0, 1.0, 0.5)]}, {**POLY_LIC, "psdm": [(0.3, 0, 1.0, 0.5)]}]),
        # LVTN
        ("lvtn.1a", "lvtn.1a", {"lvtn": [(0, 0, 0.38, 1.0)]}, [{"lvtn": [(0, 0, 0.375, 1.0)]}]),
        ("lvtn.2", "lvtn.2", {"lvtn": [(0, 0, 0.5, 0.5), (0.88, 0, 1.38, 0.5)]},
         [{"lvtn": [(0, 0, 0.5, 0.5), (0.875, 0, 1.375, 0.5)]}]),
        ("lvtn.3a", "lvtn.3a", {**GATE_N, "lvtn": [(0.73, -0.5, 1.5, 1.1)]},
         [{**GATE_N, "lvtn": [(0.725, -0.5, 1.5, 1.1)]}]),
        ("lvtn.3b", "lvtn.3b", {**GATE_N, "nwell": NWELL, "lvtn": [(0.785, -0.5, 1.5, 1.1)]},
         [{**GATE_N, "nwell": NWELL, "lvtn": [(0.78, -0.5, 1.5, 1.1)]},
          {**GATE_N, "nwell": NWELL, "lvtn": [(0.4, 0.83, 0.55, 1.5)]}]),
        ("lvtn.4b", "lvtn.4b", {"diff": [(0, 0, 1.0, 0.6)], "poly": [(0.4, -0.3, 0.55, 0.9)],
                                "lvtn": [(0.22, -0.18, 0.73, 0.78)]},
         [{"diff": [(0, 0, 1.0, 0.6)], "poly": [(0.4, -0.3, 0.55, 0.9)], "lvtn": [(0.225, -0.18, 0.73, 0.78)]},
          {"diff": [(0, 0, 1.0, 0.6)], "poly": [(0.4, -0.3, 0.55, 0.9)], "lvtn": [(0.22, -0.175, 0.73, 0.78)]}]),
        ("lvtn.10", "lvtn.10", {"nwell": [(0, 0, 2, 2)], "lvtn": [(0.38, 0.38, 1.0, 1.0)]},
         [{"nwell": [(0, 0, 2, 2)], "lvtn": [(0.375, 0.38, 1.0, 1.0)]},
          {"nwell": [(0, 0, 2, 2)], "lvtn": [(-0.2, 0.38, 1.0, 1.0)]}]),
        ("lvtn.13", "lvtn.13", {"lvtn": [(0, 0, 0.38, 0.70)]}, [{"lvtn": [(0, 0, 0.38, 0.69)]}]),
        ("lvtn.14", "lvtn.14", {"lvtn": ring(0, 0, 2, 2, 0.5, 0.5, 1.0, 1.04)},
         [{"lvtn": ring(0, 0, 2, 2, 0.5, 0.5, 1.0, 1.02)}]),
        ("poly.1b", "poly.1b", {"nwell": NWELL, "diff": [(0, 0, 1.0, 0.6)], "poly": [(0.4, -0.2, 0.75, 0.8)],
                                "lvtn": [(-0.5, -0.5, 1.5, 1.1)]},
         [{"nwell": NWELL, "diff": [(0, 0, 1.0, 0.6)], "poly": [(0.4, -0.2, 0.745, 0.8)],
           "lvtn": [(-0.5, -0.5, 1.5, 1.1)]}]),
        # contact cuts: size and spacing
        ("licon.1", "licon.1", {"licon": [(0, 0, 0.17, 0.17)]}, [{"licon": [(0, 0, 0.175, 0.17)]},
                                                                  {"licon": [(0, 0, 0.17, 0.165)]}]),
        ("licon.2", "licon.2", {"licon": [(0, 0, 0.17, 0.17), (0.34, 0, 0.51, 0.17)]},
         [{"licon": [(0, 0, 0.17, 0.17), (0.335, 0, 0.505, 0.17)]}]),
        ("ct.1", "ct.1", {"mcon": [(0, 0, 0.17, 0.17)]}, [{"mcon": [(0, 0, 0.175, 0.17)]}]),
        ("ct.2", "ct.2", {"mcon": [(0, 0, 0.17, 0.17), (0.36, 0, 0.53, 0.17)]},
         [{"mcon": [(0, 0, 0.17, 0.17), (0.355, 0, 0.525, 0.17)]}]),
        ("via.1a", "via.1a", {"via": [(0, 0, 0.15, 0.15)]}, [{"via": [(0, 0, 0.155, 0.15)]}]),
        ("via.2", "via.2", {"via": [(0, 0, 0.15, 0.15), (0.32, 0, 0.47, 0.15)]},
         [{"via": [(0, 0, 0.15, 0.15), (0.315, 0, 0.465, 0.15)]}]),
        # licon
        ("licon.4", "licon.4", {**POLY_LIC, "li": [(0, 0, 0.5, 0.5)]},
         [{**POLY_LIC}, {"li": [(0, 0, 0.5, 0.5)], "licon": [(0.165, 0.165, 0.335, 0.335)]}]),
        ("licon.5a", "licon.5a", {"diff": [(0, 0, 0.25, 0.25)], "licon": [(0.04, 0.04, 0.21, 0.21)]},
         [{"diff": [(0.005, 0, 0.25, 0.25)], "licon": [(0.04, 0.04, 0.21, 0.21)]},
          {"diff": [(0.1, 0, 0.4, 0.25)], "licon": [(0.04, 0.04, 0.21, 0.21)]}]),
        ("licon.5c", "licon.5c", {"diff": [(0, 0, 0.29, 0.25)], "licon": [(0.06, 0.04, 0.23, 0.21)]},
         [{"diff": [(0, 0, 0.27, 0.27)], "licon": [(0.06, 0.06, 0.23, 0.23)]},
          {"diff": [(0, 0, 0.285, 0.25)], "licon": [(0.06, 0.04, 0.23, 0.21)]}]),
        ("licon.6", "licon.6", {"tap": [(0, 0, 0.5, 0.5)], "licon": [(0.165, 0.165, 0.335, 0.335)]},
         [{"tap": [(0, 0, 0.5, 0.5)], "licon": [(0.4, 0.165, 0.57, 0.335)]}]),
        ("licon.7", "licon.7", {"tap": [(0, 0, 0.41, 0.27)], "licon": [(0.12, 0.05, 0.29, 0.22)]},
         [{"tap": [(0, 0, 0.39, 0.39)], "licon": [(0.12, 0.12, 0.29, 0.29)]},
          {"tap": [(0, 0, 0.405, 0.27)], "licon": [(0.12, 0.05, 0.29, 0.22)]}]),
        ("licon.8", "licon.8", {"poly": [(0, 0, 0.27, 0.27)], "licon": [(0.05, 0.05, 0.22, 0.22)]},
         [{"poly": [(0.005, 0, 0.27, 0.27)], "licon": [(0.05, 0.05, 0.22, 0.22)]},
          {"poly": [(0.1, 0, 0.4, 0.27)], "licon": [(0.05, 0.05, 0.22, 0.22)]}]),
        ("licon.8a", "licon.8a", {"poly": [(0, 0, 0.33, 0.27)], "licon": [(0.08, 0.05, 0.25, 0.22)]},
         [{"poly": [(0, 0, 0.30, 0.30)], "licon": [(0.08, 0.08, 0.25, 0.25)]},
          {"poly": [(0, 0, 0.325, 0.27)], "licon": [(0.08, 0.05, 0.25, 0.22)]}]),
        ("licon.11", "licon.11", {**GATE_N, "licon": [(0.175, 0.2, 0.345, 0.37)]},
         [{**GATE_N, "licon": [(0.18, 0.2, 0.35, 0.37)]}, {**GATE_N, "licon": [(0.3, 0.2, 0.47, 0.37)]}]),
        ("licon.14", "licon.14", {"diff": [(0, 0, 0.6, 0.6)], "poly": [(0.7, 0, 1.2, 0.5)],
                                  "licon": [(0.79, 0.165, 0.96, 0.335)]},
         [{"diff": [(0, 0, 0.6, 0.6)], "poly": [(0.7, 0, 1.2, 0.5)], "licon": [(0.785, 0.165, 0.955, 0.335)]},
          {"tap": [(0, 0, 0.6, 0.6)], "poly": [(0.7, 0, 1.2, 0.5)], "licon": [(0.785, 0.165, 0.955, 0.335)]}]),
        ("licon.16", "licon.16", {**GATE_N, "licon": [(0.1, 0.2, 0.27, 0.37), (0.7, 0.2, 0.87, 0.37)]},
         [{**GATE_N, "licon": [(0.1, 0.2, 0.27, 0.37)]}, {"tap": [(0, 0, 0.5, 0.5)]}]),
        ("licon.17", "licon.17", {**POLY_LIC},
         [{**POLY_LIC, "diff": [(0.3, 0, 1.0, 0.5)]}, {**POLY_LIC, "tap": [(0.3, 0, 1.0, 0.5)]}]),
        ("li.5", "li.5", {"li": [(0, 0, 0.33, 0.17)], "licon": [(0.08, 0, 0.25, 0.17)]},
         [{"li": [(0, 0, 0.25, 0.25)], "licon": [(0.08, 0.08, 0.25, 0.25)]},
          {"li": [(0, 0, 0.325, 0.17)], "licon": [(0.08, 0, 0.25, 0.17)]},
          {"li": [(0.1, 0, 0.33, 0.17)], "licon": [(0.08, 0, 0.25, 0.17)]}]),
        # mcon and via
        ("ct.4", "ct.4", {"li": [(0, 0, 0.17, 0.17)], "mcon": [(0, 0, 0.17, 0.17)]},
         [{"li": [(0, 0, 0.17, 0.17)], "mcon": [(0.005, 0, 0.175, 0.17)]}]),
        ("m1.4", "m1.4", {"met1": [(-0.03, -0.03, 0.2, 0.2)], "mcon": [(0, 0, 0.17, 0.17)]},
         [{"met1": [(-0.025, -0.03, 0.2, 0.2)], "mcon": [(0, 0, 0.17, 0.17)]},
          {"met1": [(0.05, -0.03, 0.3, 0.2)], "mcon": [(0, 0, 0.17, 0.17)]}]),
        ("m1.5", "m1.5", {"met1": [(-0.06, -0.03, 0.23, 0.2)], "mcon": [(0, 0, 0.17, 0.17)]},
         [{"met1": [(-0.06, -0.06, 0.2, 0.2)], "mcon": [(0, 0, 0.17, 0.17)]},
          {"met1": [(-0.06, -0.03, 0.225, 0.2)], "mcon": [(0, 0, 0.17, 0.17)]}]),
        ("via.4a", "via.4a", {"met1": [(-0.055, -0.055, 0.205, 0.205)], "via": [(0, 0, 0.15, 0.15)]},
         [{"met1": [(-0.05, -0.055, 0.205, 0.205)], "via": [(0, 0, 0.15, 0.15)]},
          {"met1": [(0.05, -0.055, 0.3, 0.205)], "via": [(0, 0, 0.15, 0.15)]}]),
        ("via.5a", "via.5a", {"met1": [(-0.085, -0.055, 0.235, 0.205)], "via": [(0, 0, 0.15, 0.15)]},
         [{"met1": [(-0.085, -0.085, 0.205, 0.205)], "via": [(0, 0, 0.15, 0.15)]},
          {"met1": [(-0.085, -0.055, 0.23, 0.205)], "via": [(0, 0, 0.15, 0.15)]}]),
        ("m2.4", "m2.4", {"met2": [(-0.055, -0.055, 0.205, 0.205)], "via": [(0, 0, 0.15, 0.15)]},
         [{"met2": [(-0.05, -0.055, 0.205, 0.205)], "via": [(0, 0, 0.15, 0.15)]},
          {"met2": [(0.05, -0.055, 0.3, 0.205)], "via": [(0, 0, 0.15, 0.15)]}]),
        ("m2.5", "m2.5", {"met2": [(-0.085, -0.055, 0.235, 0.205)], "via": [(0, 0, 0.15, 0.15)]},
         [{"met2": [(-0.085, -0.085, 0.205, 0.205)], "via": [(0, 0, 0.15, 0.15)]},
          {"met2": [(-0.085, -0.055, 0.23, 0.205)], "via": [(0, 0, 0.15, 0.15)]}]),
    ]
    for tag in ("NSDM", "PSDM"):
        c += imp_cases(tag)
    # not a numbered rule: NSDM and PSDM must not overlap
    c.append((None, "NSDM and PSDM overlap", {"nsdm": [(0, 0, 0.5, 0.5)], "psdm": [(0.5, 0, 1.0, 0.5)]},
              [{"nsdm": [(0, 0, 0.5, 0.5)], "psdm": [(0.45, 0, 1.0, 0.5)]}]))
    return c


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=None, help="output folder (default results/S4s_rule_test_<time>)")
    a = ap.parse_args()
    out = Path(a.out) if a.out else make_run_dir(ROOT / "results", "S4s_rule_test", False)
    out.mkdir(parents=True, exist_ok=True)
    log = make_logger(out / "rule_test.log")
    me = Path(__file__).resolve()
    files = [me, ROOT / "src" / "pcm_acam" / "sky130_layout" / "derived.py"]
    info = {"script": str(me.relative_to(ROOT)), "start_jst": now_jst().isoformat(timespec="seconds"),
            "environment": environment_info(), "klayout": getattr(kdb, "__version__", None),
            "sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in files}}
    write_json(out / "run_info.json", info)

    rows, failed = [], []
    for rule, key, ok, bads in cases():
        res_ok = derived.findings(frag(**ok), DBU).get(key, [])
        res_bad = [derived.findings(frag(**b), DBU).get(key, []) for b in bads]
        passed = not res_ok and all(res_bad)
        rows.append({"rule": rule, "finding_key": key, "passing_fragment": ok, "findings_passing": res_ok,
                     "failing_fragments": bads, "findings_failing": res_bad, "test_passed": passed})
        log(f"{key:24s} passing fragment: {len(res_ok)} finding(s); failing fragments: "
            f"{[len(x) for x in res_bad]} finding(s) -> {'ok' if passed else 'FAILED'}")
        if not passed:
            failed.append(key)

    tested = {r["rule"] for r in rows if r["rule"]}
    missing = [r for r, _, _ in derived.RULES if r not in tested]
    summary = {"rules": len(derived.RULES), "rules_tested": len(tested), "rules_without_test": missing,
               "tests": len(rows), "failing_fragments": sum(len(r["failing_fragments"]) for r in rows),
               "tests_failed": failed, "all_passed": not failed and not missing}
    write_json(out / "rule_test.json", {"summary": summary, "tests": rows})
    log(f"{summary['rules_tested']} of {summary['rules']} rules tested, {summary['tests']} tests with "
        f"{summary['failing_fragments']} failing fragments; failed: {failed}; rules without test: {missing}")
    info["end_jst"] = now_jst().isoformat(timespec="seconds")
    info["all_passed"] = summary["all_passed"]
    write_json(out / "run_info.json", info)
    if missing:
        raise SystemExit(f"rules without a test: {missing}")
    if failed:
        raise SystemExit(f"tests failed: {failed}")


if __name__ == "__main__":
    main()
