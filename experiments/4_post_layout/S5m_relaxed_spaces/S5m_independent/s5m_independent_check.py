#!/usr/bin/env python3
"""Independent check R3m of S5m (the S4q candidate spaces extended to a relaxed prune limit).

I wrote this check from the S5m protocol and plan (experiments/S5m_protocol.md, experiments/S5m_config.json) and
from the S4q code and data (experiments/S4q_noniso.py space_job, experiments/S4q_config.json, the S4q run of
record). It does not use the S5m space code. It only reads stored files: no simulation, no ngspice.

For every combo of the run's plan.json I compare the S5m space file with the S4q space file of the same combo,
matching rows by key (a smoke run holds a subset of the rows of one combo):

  R1m  keys: every S5m key exists in the S4q file; outside a smoke run the two key lists are equal.
       27 C: every 27 C record equals the S4q record (same fields, relative difference <= 1e-12, null where S4q has
       null).
       kept rows: for every row S4q kept, the -40 C and 85 C records and the six pair records equal those of S4q.
       prune rule: I derive the reason of every row from the stored S4q 27 C values with the relaxed limit
       (prune_loosest_target_lsb of the S5m plan x loosest_factor of S4q x guard[node]) and the family cutoffs of
       S4q, and compare it with the stored reason. At a combo whose 27 C point is not an S4j point the reasons must
       equal those of S4q. I also confirm that the S4q reasons themselves follow from the same values with the S4q
       limit, and that my transition rule (S4q reason -> new reason) agrees with a derivation from scratch.
  R2m  the R2q values that the space job stored in each summary: largest relative difference <= 1e-12 and no
       non-finite mismatch.
  presence: -40 C and 85 C records only for kept rows; pair records exactly for the kept rows that are feasible
       (non-null record) at all three temperatures; record field sets as in the S4q format.
  summaries: rows, kept, feasible_all, the pruned counts per reason and R2q_rows against the file contents.

The result goes to <run>/independent_check.json; the exit status is 0 if every item passes, 1 otherwise.

Usage:
    python3 experiments/S5m_independent/s5m_independent_check.py --run results/S5m_<stamp>
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import platform
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")

ROOT = Path(__file__).resolve().parents[2]
S5M_PLAN = ROOT / "experiments" / "S5m_config.json"

REL_TOL = 1e-12          # R1m and R2m tolerance of the S5m protocol
TINY = 1e-300            # floor of the reference magnitude in a relative difference
MAX_EXAMPLES = 20        # examples kept per failing item and combo
REASONS = ("infeasible_27", "error_27", "clipping_27")   # the prune reasons written by the S4q space job

# Field sets of the S4q space records (S4q_noniso.iso_values and pair_values); the nine nonlinear columns
# "e15|<grid>" are added from the S4j grid below.
ISO_FIELDS_BASE = ("area_um2", "energy_fJ", "e15", "e14", "e14_nl", "c15", "c14", "e15_L6T", "e15_UINV",
                   "e14_L6T", "e14_UINV", "v_sp_L6T", "v_sp_UINV")
PAIR_FIELDS_BASE = ("e15", "e14", "e14_nl", "e15_L6T", "e15_UINV", "e14_L6T", "e14_UINV")
ERROR_BASE = ("e15", "e14", "e14_nl")                    # the error columns of the prune rule besides e15|<grid>


# --------------------------------------------------------------------------------------------- small helpers
def load_json(path: Path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def load_space(path: Path) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def sha256_of(path: Path) -> Optional[str]:
    try:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
        return h.hexdigest()
    except OSError:
        return None


def is_number(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def rel_diff(new, ref) -> float:
    """Relative difference |new - ref| / |ref|; 0 for identical non-finite values, inf for any other mismatch."""
    if not (is_number(new) and is_number(ref)):
        return 0.0 if (type(new) is type(ref) and new == ref) else math.inf
    a, b = float(new), float(ref)
    if math.isfinite(a) and math.isfinite(b):
        if a == b:
            return 0.0
        return abs(a - b) / max(abs(b), TINY)
    if math.isnan(a) and math.isnan(b):
        return 0.0
    return 0.0 if a == b else math.inf


def json_safe(obj):
    """Non-finite floats as strings, so that the output is strict JSON."""
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, float) and not math.isfinite(obj):
        return str(obj)
    return obj


def tag_of(corner: str, temp: int, vdd: float, vdd_nom: float) -> str:
    """Point tag as the S4j / S4q runs write it, e.g. tt27, ssm40, ff85_v162."""
    base = f"{corner}{'m' if temp < 0 else ''}{abs(temp)}"
    return base if abs(vdd - vdd_nom) < 1e-9 else f"{base}_v{round(100 * vdd)}"


def parse_combo(name: str) -> Tuple[str, float]:
    corner, v = name.rsplit("_v", 1)
    return corner, int(v) / 100.0


def resolve(arg: str) -> Path:
    p = Path(arg)
    if p.is_absolute():
        return p
    return ROOT / p if (ROOT / p).exists() else Path.cwd() / p


# --------------------------------------------------------------------------------------------- limits
def load_limits() -> dict:
    """All limit values from the S5m plan and the S4q configuration (and the S4 guards it names)."""
    plan5 = load_json(S5M_PLAN)
    cfg4_path = ROOT / plan5["s4q_config"]
    cfg4 = load_json(cfg4_path)
    pr = cfg4["prune"]
    s4_path = ROOT / cfg4["reuse"]["s4_config"]
    guards = {k: float(v) for k, v in load_json(s4_path)["cell_model"]["guards"].items() if is_number(v)}
    s4j_path = ROOT / cfg4["reuse"]["s4j_config"]
    jcfg = load_json(s4j_path)
    g = jcfg["pcm_nonlinearity"]["grid"]
    grid_cols = [f"e15|v{float(v0):g}_b{float(b):+g}" for v0 in g["v0_ref_v"] for b in g["beta"]]
    temps = [int(t) for t in cfg4["grid"]["temps_c"]]
    new_t, old_t, fac = float(plan5["prune_loosest_target_lsb"]), float(pr["loosest_target_lsb"]), \
        float(pr["loosest_factor"])
    # same order of the product as the protocol states it: target x factor x guard
    lim_new = {n: new_t * fac * gv for n, gv in guards.items()}
    lim_old = {n: old_t * fac * gv for n, gv in guards.items()}
    return {
        "plan5": plan5, "cfg4": cfg4,
        "paths": {"s5m_plan": S5M_PLAN, "s4q_config": cfg4_path, "s4_config": s4_path, "s4j_config": s4j_path},
        "s4q_run": ROOT / plan5["s4q_run"],
        "target_new": new_t, "target_s4q": old_t, "factor": fac, "guards": guards,
        "lim_new": lim_new, "lim_old": lim_old,
        "cutoff": {f: float(v) for f, v in pr["cutoff"].items()},
        "grid_cols": grid_cols, "temps": temps,
        "pair_labels": [f"{tp}>{tr}" for tp in temps for tr in temps if tp != tr],
        "vdd_nom": float(jcfg["pvt"]["vdd_nominal_v"]),
        "n_combos_s4q": len(cfg4["grid"]["combo_order"]),
    }


# --------------------------------------------------------------------------------------------- prune rule
def error_min(rec: dict, L: dict) -> float:
    """Smallest error column of a 27 C record: e15, e14, e14_nl and the nine e15|<grid> columns."""
    vals = [float(rec[c]) for c in ERROR_BASE] + [float(rec[c]) for c in L["grid_cols"]]
    if any(math.isnan(v) for v in vals):
        return math.nan
    return min(vals)


def clip_min(rec: dict) -> float:
    c14, c15 = float(rec["c14"]), float(rec["c15"])
    return math.nan if (math.isnan(c14) or math.isnan(c15)) else min(c14, c15)


def derive_reason(rec: Optional[dict], fam: str, node: str, lim: Dict[str, float], pruned_combo: bool,
                  L: dict) -> Optional[str]:
    """Prune reason from scratch: infeasible, then error above the limit, then both clippings above the cutoff."""
    if rec is None:
        return "infeasible_27"
    if not pruned_combo:
        return None
    e, c = error_min(rec, L), clip_min(rec)
    if math.isnan(e) or math.isnan(c):
        return "undefined_nan"
    if e > lim[node]:
        return "error_27"
    if c > L["cutoff"][fam]:
        return "clipping_27"
    return None


def transition_reason(r4: Optional[str], rec4: Optional[dict], fam: str, node: str, pruned_combo: bool,
                      L: dict) -> Optional[str]:
    """The new reason from the S4q reason, as the protocol states the rule."""
    if not pruned_combo or r4 in (None, "infeasible_27", "clipping_27"):
        return r4
    if r4 != "error_27" or rec4 is None:
        return "undefined_s4q_reason"
    e, c = error_min(rec4, L), clip_min(rec4)
    if math.isnan(e) or math.isnan(c):
        return "undefined_nan"
    if e <= L["lim_new"][node]:
        return None if c <= L["cutoff"][fam] else "clipping_27"
    return "error_27"


# --------------------------------------------------------------------------------------------- comparisons
class Deviation:
    """Accumulates record comparisons: presence, field sets and the largest relative difference."""

    def __init__(self) -> None:
        self.both_null = 0
        self.records = 0
        self.values = 0
        self.max_rel = 0.0
        self.max_at = None
        self.bad_values = 0
        self.presence = 0
        self.fields = 0
        self.examples: List[dict] = []

    def _example(self, ex: dict) -> None:
        if len(self.examples) < MAX_EXAMPLES:
            self.examples.append(ex)

    def add(self, new: Optional[dict], ref: Optional[dict], where: dict) -> None:
        if new is None or ref is None:
            if new is None and ref is None:
                self.both_null += 1
            else:
                self.presence += 1
                self._example({**where, "problem": "S5m null, S4q present" if new is None
                               else "S5m present, S4q null"})
            return
        self.records += 1
        if set(new) != set(ref):
            self.fields += 1
            self._example({**where, "problem": "field sets differ",
                           "only_s5m": sorted(set(new) - set(ref)), "only_s4q": sorted(set(ref) - set(new))})
        for f, rv in ref.items():
            if f not in new:
                continue
            r = rel_diff(new[f], rv)
            self.values += 1
            if r > self.max_rel:
                self.max_rel = r
                self.max_at = {**where, "field": f, "s5m": new[f], "s4q": rv}
            if not r <= REL_TOL:
                self.bad_values += 1
                self._example({**where, "problem": "value differs", "field": f, "s5m": new[f], "s4q": rv,
                               "rel": r})

    def ok(self) -> bool:
        return self.presence == 0 and self.fields == 0 and self.bad_values == 0

    def report(self) -> dict:
        return {"pass": self.ok(), "records_compared": self.records, "values_compared": self.values,
                "both_null": self.both_null, "max_rel": self.max_rel, "max_rel_at": self.max_at,
                "values_above_tol": self.bad_values, "presence_mismatches": self.presence,
                "field_mismatches": self.fields, "examples": self.examples}


# --------------------------------------------------------------------------------------------- one combo
def check_combo(name: str, run: Path, plan: dict, L: dict) -> Tuple[dict, List[dict]]:
    """All items for one combo; returns the combo report and its newly kept rows."""
    res: dict = {"combo": name, "pass": False}
    newly: List[dict] = []
    f5 = run / "space" / f"{name}.json.gz"
    f4 = L["s4q_run"] / "space" / f"{name}.json.gz"
    res["file"] = str(f5)
    res["file_s4q"] = str(f4)
    if not f5.is_file():
        res["error"], res["error_kind"] = "S5m space file missing", "missing"
        return res, newly
    res["error_kind"] = "unreadable"
    try:
        d5 = load_space(f5)
    except Exception as exc:                      # noqa: BLE001  (any read failure is a failure of the combo)
        res["error"] = f"S5m space file unreadable: {type(exc).__name__}: {exc}"
        return res, newly
    try:
        d4 = load_space(f4)
    except Exception as exc:                      # noqa: BLE001
        res["error"] = f"S4q space file unreadable: {type(exc).__name__}: {exc}"
        return res, newly
    del res["error_kind"]
    try:
        res["linked_to_s4q"] = os.path.samefile(f5, f4)
    except OSError:
        res["linked_to_s4q"] = False
    res["sha256"] = sha256_of(f5)

    temps, labels = L["temps"], L["pair_labels"]
    tk = [str(t) for t in temps]
    # structure of both files
    struct_err = []
    for who, d in (("S5m", d5), ("S4q", d4)):
        if not isinstance(d, dict) or not {"summary", "keys", "prune", "iso", "pairs"} <= set(d):
            struct_err.append(f"{who}: top-level sections missing")
            continue
        n = len(d["keys"])
        if len(d["prune"]) != n:
            struct_err.append(f"{who}: prune list length {len(d['prune'])} != {n} keys")
        if set(d["iso"]) != set(tk):
            struct_err.append(f"{who}: iso temperatures {sorted(d['iso'])} != {tk}")
        else:
            struct_err += [f"{who}: iso[{t}] length" for t in tk
                           if not isinstance(d["iso"][t], list) or len(d["iso"][t]) != n]
        if set(d["pairs"]) != set(labels):
            struct_err.append(f"{who}: pair labels {sorted(d['pairs'])} != {sorted(labels)}")
        else:
            struct_err += [f"{who}: pairs[{p}] length" for p in labels
                           if not isinstance(d["pairs"][p], list) or len(d["pairs"][p]) != n]
    if struct_err:
        res["error"], res["error_kind"] = "file structure: " + "; ".join(struct_err), "structure"
        return res, newly

    corner, vdd = parse_combo(name)
    tags = {str(t): tag_of(corner, t, vdd, L["vdd_nom"]) for t in temps}
    pruned_combo = tags["27"] in plan["s4j_tags"]
    res.update({"corner": corner, "vdd": vdd, "tags": tags, "pruned_combo": pruned_combo})

    keys5, keys4 = d5["keys"], d4["keys"]
    idx4: Dict[str, int] = {}
    dup4 = 0
    for i, k in enumerate(keys4):
        if k in idx4:
            dup4 += 1
        idx4[k] = i
    seen5 = Counter(keys5)
    dup5 = sum(v - 1 for v in seen5.values() if v > 1)
    missing = [k for k in keys5 if k not in idx4]
    smoke = bool(plan.get("smoke"))
    lists_equal = keys5 == keys4
    keys_ok = not missing and dup5 == 0 and dup4 == 0 and (smoke or lists_equal) and len(keys5) > 0
    item_keys = {"pass": keys_ok, "rows_s5m": len(keys5), "rows_s4q": len(keys4), "missing_in_s4q": len(missing),
                 "missing_examples": missing[:MAX_EXAMPLES], "duplicates_s5m": dup5, "duplicates_s4q": dup4,
                 "lists_equal": lists_equal, "smoke": smoke}

    iso5, iso4, pairs5, pairs4 = d5["iso"], d4["iso"], d5["pairs"], d4["pairs"]
    p5, p4 = d5["prune"], d4["prune"]
    dev27, dev_iso, dev_pair = Deviation(), Deviation(), Deviation()
    iso_fields = set(ISO_FIELDS_BASE) | set(L["grid_cols"])
    pair_fields = set(PAIR_FIELDS_BASE) | set(L["grid_cols"])

    rule = {"rule_mismatches": 0, "s4q_premise_mismatches": 0, "crosscheck_mismatches": 0, "unknown_family_node": 0,
            "nan_in_rule_columns": 0, "examples": []}
    pres = {"iso27_presence_vs_reason": 0, "iso_other_present_on_pruned": 0, "pairs_missing": 0,
            "pairs_unexpected": 0, "iso_field_mismatches": 0, "pair_field_mismatches": 0,
            "s4q_iso_field_mismatches": 0, "s4q_pair_field_mismatches": 0, "examples": []}
    nonfinite_new = Counter()       # non-finite values in records that S4q did not compute (information)
    transitions = Counter()         # S4q reason -> stored S5m reason
    expected_tr = Counter()         # S4q reason -> reason my rule derives
    margins = {"error_vs_new_limit": None, "clip_vs_cutoff": None}
    kept5 = feas5 = kept4_rows = r27_rows = 0
    reason_counts = Counter()
    unknown_reasons = Counter()

    def ex(store: dict, e: dict) -> None:
        if len(store["examples"]) < MAX_EXAMPLES:
            store["examples"].append(e)

    def margin(slot: str, value: float, limit: float, key: str) -> None:
        if not (math.isfinite(value) and limit > 0):
            return
        d = value / limit - 1.0
        cur = margins[slot]
        if cur is None or abs(d) < abs(cur["rel_distance"]):
            margins[slot] = {"rel_distance": d, "key": key, "value": value, "limit": limit}

    for j, key in enumerate(keys5):
        r5 = p5[j]
        reason_counts[r5] += 1
        if r5 is not None and r5 not in REASONS:
            unknown_reasons[str(r5)] += 1
        rec5 = {t: iso5[t][j] for t in tk}
        is_kept5 = r5 is None
        all3 = all(rec5[t] is not None for t in tk)
        kept5 += is_kept5
        feas5 += all3
        r27_rows += rec5["27"] is not None

        # presence and field sets, from the S5m file alone
        if (r5 == "infeasible_27") != (rec5["27"] is None):
            pres["iso27_presence_vs_reason"] += 1
            ex(pres, {"key": key, "problem": "27 C record presence does not match the reason", "reason": r5})
        for t in tk:
            if t != "27" and not is_kept5 and rec5[t] is not None:
                pres["iso_other_present_on_pruned"] += 1
                ex(pres, {"key": key, "problem": f"{t} C record on a pruned row", "reason": r5})
            if rec5[t] is not None and set(rec5[t]) != iso_fields:
                pres["iso_field_mismatches"] += 1
                ex(pres, {"key": key, "problem": f"{t} C record fields", "fields": sorted(rec5[t])})
        want_pairs = is_kept5 and all3
        for p in labels:
            pr = pairs5[p][j]
            if want_pairs and pr is None:
                pres["pairs_missing"] += 1
                ex(pres, {"key": key, "problem": f"pair {p} missing", "reason": r5})
            elif not want_pairs and pr is not None:
                pres["pairs_unexpected"] += 1
                ex(pres, {"key": key, "problem": f"pair {p} present", "reason": r5, "feasible_all": all3})
            if pr is not None and set(pr) != pair_fields:
                pres["pair_field_mismatches"] += 1
                ex(pres, {"key": key, "problem": f"pair {p} record fields", "fields": sorted(pr)})

        i = idx4.get(key)
        if i is None:
            continue
        parts = key.split("|")
        fam, node = parts[0], parts[1] if len(parts) > 1 else ""
        rec4 = iso4["27"][i]
        r4 = p4[i]
        kept4_rows += r4 is None
        transitions[f"{'kept' if r4 is None else r4} -> {'kept' if r5 is None else r5}"] += 1
        where = {"key": key}
        dev27.add(rec5["27"], rec4, {**where, "temp": "27"})
        for t in tk:
            if iso4[t][i] is not None and set(iso4[t][i]) != iso_fields:
                pres["s4q_iso_field_mismatches"] += 1
        for p in labels:
            if pairs4[p][i] is not None and set(pairs4[p][i]) != pair_fields:
                pres["s4q_pair_field_mismatches"] += 1

        # the prune rule
        if fam not in L["cutoff"] or node not in L["guards"]:
            rule["unknown_family_node"] += 1
            ex(rule, {"key": key, "problem": "family or node without a cutoff or guard"})
            continue
        if rec4 is not None and not iso_fields <= set(rec4):
            rule["unknown_family_node"] += 1      # cannot apply the rule without its columns
            ex(rule, {"key": key, "problem": "S4q 27 C record lacks rule columns"})
            continue
        if rec4 is not None and (math.isnan(error_min(rec4, L)) or math.isnan(clip_min(rec4))):
            rule["nan_in_rule_columns"] += 1
        expected = transition_reason(r4, rec4, fam, node, pruned_combo, L)
        expected_tr[f"{'kept' if r4 is None else r4} -> {'kept' if expected is None else expected}"] += 1
        scratch_new = derive_reason(rec4, fam, node, L["lim_new"], pruned_combo, L)
        scratch_old = derive_reason(rec4, fam, node, L["lim_old"], pruned_combo, L)
        if scratch_old != r4:
            rule["s4q_premise_mismatches"] += 1
            ex(rule, {"key": key, "problem": "S4q reason does not follow from its 27 C values and the S4q limit",
                      "s4q": r4, "derived": scratch_old})
        if scratch_new != expected:
            rule["crosscheck_mismatches"] += 1
            ex(rule, {"key": key, "problem": "transition rule and derivation from scratch disagree",
                      "transition": expected, "scratch": scratch_new})
        if r5 != expected:
            rule["rule_mismatches"] += 1
            e = {"key": key, "problem": "prune reason", "s4q": r4, "expected": expected, "s5m": r5}
            if rec4 is not None:
                e.update({"error_min": error_min(rec4, L), "limit": L["lim_new"][node], "clip_min": clip_min(rec4),
                          "cutoff": L["cutoff"][fam]})
            ex(rule, e)
        if pruned_combo and r4 == "error_27" and rec4 is not None:
            em = error_min(rec4, L)
            margin("error_vs_new_limit", em, L["lim_new"][node], key)
            if em <= L["lim_new"][node]:
                margin("clip_vs_cutoff", clip_min(rec4), L["cutoff"][fam], key)

        # rows S4q kept: -40 C, 85 C and the six pairs as S4q
        if r4 is None:
            for t in tk:
                if t != "27":
                    dev_iso.add(rec5[t], iso4[t][i], {**where, "temp": t})
            for p in labels:
                dev_pair.add(pairs5[p][j], pairs4[p][i], {**where, "pair": p})
        else:
            # records S4q did not compute: count non-finite values (information only)
            for t in tk:
                if t != "27" and rec5[t] is not None:
                    nonfinite_new["iso_" + t] += sum(1 for v in rec5[t].values() if is_number(v)
                                                     and not math.isfinite(float(v)))
            for p in labels:
                if pairs5[p][j] is not None:
                    nonfinite_new["pairs"] += sum(1 for v in pairs5[p][j].values() if is_number(v)
                                                  and not math.isfinite(float(v)))

        if r4 == "error_27" and r5 is None:
            newly.append({"combo": name, "key": key, "family": fam, "node": node, "feasible_all": all3,
                          "area_um2": rec5["27"]["area_um2"] if rec5["27"] is not None else None,
                          "error_min_27": error_min(rec4, L) if rec4 is not None else None,
                          "clip_min_27": clip_min(rec4) if rec4 is not None else None})

    rule_ok = (rule["rule_mismatches"] == 0 and rule["s4q_premise_mismatches"] == 0
               and rule["crosscheck_mismatches"] == 0 and rule["unknown_family_node"] == 0
               and rule["nan_in_rule_columns"] == 0 and not unknown_reasons)
    rule["unknown_reasons"] = dict(unknown_reasons)
    rule["pass"] = rule_ok
    pres_ok = all(v == 0 for k, v in pres.items() if k != "examples")
    pres["pass"] = pres_ok

    # summary against contents
    s = d5["summary"] if isinstance(d5["summary"], dict) else {}
    counted = {"rows": len(keys5), "kept": kept5, "feasible_all": feas5,
               "pruned": {r: reason_counts.get(r, 0) for r in REASONS}, "R2q_rows": r27_rows}
    stored = {"rows": s.get("rows"), "kept": s.get("kept"), "feasible_all": s.get("feasible_all"),
              "pruned": s.get("pruned"), "R2q_rows": s.get("R2q_rows")}
    diffs = {k: {"summary": stored[k], "counted": counted[k]} for k in counted if stored[k] != counted[k]}
    if s.get("combo") != name:
        diffs["combo"] = {"summary": s.get("combo"), "expected": name}
    if s.get("corner") != corner or not (is_number(s.get("vdd")) and abs(float(s["vdd"]) - vdd) < 1e-9):
        diffs["corner_vdd"] = {"summary": [s.get("corner"), s.get("vdd")], "expected": [corner, vdd]}
    if s.get("tags") != tags:
        diffs["tags"] = {"summary": s.get("tags"), "expected": tags}
    if plan.get("rows") != len(keys5):
        diffs["plan_rows"] = {"plan": plan.get("rows"), "counted": len(keys5)}
    item_summary = {"pass": not diffs, "counted": counted, "differences": diffs}

    # R2m from the stored summary
    r2 = s.get("R2q_max_rel")
    r2n = s.get("R2q_nonfinite_mismatches")
    r2_ok = is_number(r2) and math.isfinite(float(r2)) and float(r2) <= REL_TOL and is_number(r2n) and r2n == 0
    item_r2 = {"pass": bool(r2_ok), "R2q_max_rel": r2, "R2q_nonfinite_mismatches": r2n,
               "R2q_rows": s.get("R2q_rows")}

    items = {"keys": item_keys, "iso27": dev27.report(), "kept_rows_iso": dev_iso.report(),
             "kept_rows_pairs": dev_pair.report(), "prune_rule": rule, "R2m": item_r2, "presence": pres,
             "summary": item_summary}
    s4q_sum = d4["summary"]
    res.update({
        "rows": len(keys5), "rows_s4q": len(keys4),
        "kept": kept5, "kept_s4q_in_rows": kept4_rows, "kept_s4q_total": s4q_sum.get("kept"),
        "feasible_all": feas5,
        "newly_kept": len(newly), "newly_kept_feasible_all": sum(1 for x in newly if x["feasible_all"]),
        "error_to_clipping": transitions.get("error_27 -> clipping_27", 0),
        "transitions": dict(sorted(transitions.items())),
        "expected_transitions": dict(sorted(expected_tr.items())),
        "pruned": counted["pruned"],
        "R2q_max_rel": r2, "elapsed_s": s.get("elapsed_s"),
        "max_rel": {"iso27": dev27.max_rel, "kept_rows_iso": dev_iso.max_rel, "kept_rows_pairs": dev_pair.max_rel},
        "margins": margins, "nonfinite_in_new_records": dict(nonfinite_new),
        "items": items,
    })
    res["pass"] = all(v["pass"] for v in items.values())
    return res, newly


# --------------------------------------------------------------------------------------------- the run
def check_plan(run: Path, plan: dict, L: dict) -> dict:
    """The run's plan against the S4q plan, and its configuration copy against the S5m plan."""
    out: dict = {"problems": []}
    plan4 = load_json(L["s4q_run"] / "plan.json")
    if plan.get("s4j_tags") != plan4.get("s4j_tags"):
        out["problems"].append("s4j_tags differ from the S4q plan")
    combos = plan.get("combos") or []
    if not combos:
        out["problems"].append("plan has no combos")
    unknown = [c for c in combos if c not in plan4["combos"]]
    if unknown:
        out["problems"].append(f"combos not in the S4q plan: {unknown}")
    if not plan.get("smoke"):
        if sorted(combos) != sorted(plan4["combos"]) or len(combos) != L["n_combos_s4q"]:
            out["problems"].append("a full run must hold every S4q combo")
    if len(set(combos)) != len(combos):
        out["problems"].append("duplicate combos in the plan")
    if "tags" in plan:
        want = [tag_of(parse_combo(c)[0], t, parse_combo(c)[1], L["vdd_nom"]) for c in combos for t in L["temps"]]
        if plan["tags"] != want:
            out["problems"].append("plan tags differ from the tags of its combos")
    cu = run / "config_used.json"
    if cu.is_file():
        used = load_json(cu)
        out["config_used_equals_plan"] = used == L["plan5"]
        for k in ("prune_loosest_target_lsb", "s4q_run", "s4q_config"):
            if used.get(k) != L["plan5"].get(k):
                out["problems"].append(f"config_used.json {k} = {used.get(k)!r}, plan {L['plan5'].get(k)!r}")
    else:
        out["config_used_equals_plan"] = None
    out["smoke"] = bool(plan.get("smoke"))
    out["combos"] = combos
    out["pass"] = not out["problems"]
    return out


def aggregate(results: Dict[str, dict], names: List[str]) -> dict:
    """Per item: pass over all combos, failed combos, summed counts and the largest deviation."""
    items: dict = {}
    for item in ("keys", "iso27", "kept_rows_iso", "kept_rows_pairs", "prune_rule", "R2m", "presence", "summary"):
        failed, agg = [], {}
        mx, mx_at = 0.0, None
        for n in names:
            r = results.get(n, {})
            it = r.get("items", {}).get(item)
            if it is None:
                failed.append(n)
                continue
            if not it["pass"]:
                failed.append(n)
            for k, v in it.items():
                if k in ("pass", "examples", "max_rel", "max_rel_at", "missing_examples") or isinstance(v, bool):
                    continue
                if is_number(v) and k not in ("R2q_max_rel",):
                    agg[k] = agg.get(k, 0) + v
            if "max_rel" in it and it["max_rel"] >= mx:
                if it["max_rel"] > mx or mx_at is None:
                    mx, mx_at = it["max_rel"], {"combo": n, **(it.get("max_rel_at") or {})}
            if item == "R2m" and is_number(it.get("R2q_max_rel")) and float(it["R2q_max_rel"]) >= mx:
                mx, mx_at = float(it["R2q_max_rel"]), {"combo": n}
        entry = {"pass": not failed, "combos_failed": failed, "totals": agg}
        if item in ("iso27", "kept_rows_iso", "kept_rows_pairs", "R2m"):
            entry["max_rel"], entry["max_rel_at"] = mx, mx_at
        items[item] = entry
    return items


def overall_report(newly: List[dict]) -> dict:
    by_fn = Counter(f"{x['family']}|{x['node']}" for x in newly)
    by_fn_all3 = Counter(f"{x['family']}|{x['node']}" for x in newly if x["feasible_all"])
    by_f = Counter(x["family"] for x in newly)
    # the model area depends on the geometry only, so I group the qualifying rows by key and list their combos
    groups: Dict[str, dict] = {}
    for x in newly:
        if not x["feasible_all"] or x["area_um2"] is None:
            continue
        g = groups.setdefault(x["key"], {"key": x["key"], "area_um2": x["area_um2"], "combos": [],
                                         "area_spread_um2": 0.0})
        g["combos"].append(x["combo"])
        g["area_spread_um2"] = max(g["area_spread_um2"], abs(float(x["area_um2"]) - float(g["area_um2"])))
        g["area_um2"] = min(float(g["area_um2"]), float(x["area_um2"]))
    ranked = sorted(groups.values(), key=lambda g: (g["area_um2"], g["key"]))
    per_fam = defaultdict(list)
    for g in ranked:
        fam = g["key"].split("|")[0]
        if len(per_fam[fam]) < 5:
            per_fam[fam].append(g)
    return {"newly_kept": len(newly), "newly_kept_feasible_all": sum(1 for x in newly if x["feasible_all"]),
            "newly_kept_by_family": dict(sorted(by_f.items())),
            "newly_kept_by_family_node": dict(sorted(by_fn.items())),
            "newly_kept_feasible_all_by_family_node": dict(sorted(by_fn_all3.items())),
            "distinct_keys_newly_kept_feasible_all": len(groups),
            "smallest_area_newly_kept_feasible_all": ranked[:5],
            "smallest_area_per_family": dict(per_fam)}


def fmt(x) -> str:
    if x is None:
        return "-"
    if is_number(x):
        return f"{float(x):.1e}" if float(x) != 0 else "0"
    return str(x)


def main() -> int:
    ap = argparse.ArgumentParser(description="Independent check R3m of an S5m run (stored files only).")
    ap.add_argument("--run", required=True, help="results/S5m_<stamp>")
    args = ap.parse_args()
    t0 = time.time()
    run = resolve(args.run)
    L = load_limits()
    out: dict = {"check": "R3m", "script": str(Path(__file__).resolve().relative_to(ROOT)),
                 "script_sha256": sha256_of(Path(__file__).resolve()), "run": str(run),
                 "s4q_run": str(L["s4q_run"]), "start_unix": t0, "python": platform.python_version(),
                 "tolerance_rel": REL_TOL,
                 "inputs_sha256": {k: sha256_of(v) for k, v in L["paths"].items()},
                 "limits": {"loosest_target_lsb_s5m": L["target_new"], "loosest_target_lsb_s4q": L["target_s4q"],
                            "loosest_factor": L["factor"], "guards": L["guards"],
                            "limit_lsb_s5m": L["lim_new"], "limit_lsb_s4q": L["lim_old"],
                            "cutoff": L["cutoff"], "error_columns": list(ERROR_BASE) + L["grid_cols"]}}
    try:
        plan = load_json(run / "plan.json")
    except Exception as exc:                      # noqa: BLE001
        out["error"] = f"plan.json unreadable: {exc}"
        out["pass"] = False
        print(f"FAIL: {out['error']}")
        try:
            (run / "independent_check.json").write_text(json.dumps(json_safe(out), indent=1), encoding="utf-8")
        except OSError:
            pass
        return 1
    out["plan_sha256"] = sha256_of(run / "plan.json")
    out["plan_check"] = check_plan(run, plan, L)
    names = list(plan.get("combos") or [])
    results: Dict[str, dict] = {}
    newly_all: List[dict] = []
    files = {"missing": [], "unreadable": {}}
    for n in names:
        try:
            r, newly = check_combo(n, run, plan, L)
        except Exception as exc:                  # noqa: BLE001  (malformed contents fail the combo, not the run)
            r, newly = {"combo": n, "pass": False, "error_kind": "malformed",
                        "error": f"malformed contents: {type(exc).__name__}: {exc}"}, []
        results[n] = r
        newly_all += newly
        if "error" in r:
            if r.get("error_kind") == "missing":
                files["missing"].append(n)
            else:
                files["unreadable"][n] = r["error"]
    files["pass"] = bool(names) and not files["missing"] and not files["unreadable"]
    items = {"files": files, "plan": {"pass": out["plan_check"]["pass"], "problems": out["plan_check"]["problems"]}}
    items.update(aggregate(results, names))
    out["items"] = items
    out["combos"] = results
    out["overall"] = overall_report(newly_all)
    out["pass"] = all(v["pass"] for v in items.values())
    out["elapsed_s"] = round(time.time() - t0, 1)
    (run / "independent_check.json").write_text(json.dumps(json_safe(out), indent=1), encoding="utf-8")

    # printed summary
    lim = ", ".join(f"{k} {v:.4g}" for k, v in L["lim_new"].items())
    print(f"S5m independent check R3m: {run}")
    print(f"  against {L['s4q_run'].relative_to(ROOT)}; limit {L['target_new']:g} x {L['factor']:g} x guard "
          f"({lim} LSB; S4q {L['target_s4q']:g}); cutoff "
          + ", ".join(f"{k} {v:g}" for k, v in L["cutoff"].items()))
    print(f"  plan: {len(names)} combos, smoke {bool(plan.get('smoke'))}, rows {plan.get('rows')}; "
          f"plan check {'pass' if items['plan']['pass'] else 'FAIL ' + '; '.join(items['plan']['problems'])}")
    hdr = (f"  {'combo':9s} {'link':4s} {'prune':5s} {'rows':>5s} {'keptS4q':>7s} {'kept':>5s} {'new':>4s} "
           f"{'new3T':>5s} {'err>clip':>8s} {'dev27':>7s} {'devIso':>7s} {'devPair':>7s} {'R2q':>8s}  result")
    print(hdr)
    for n in names:
        r = results[n]
        if "error" in r:
            print(f"  {n:9s} FAIL: {r['error']}")
            continue
        mr = r["max_rel"]
        bad = [k for k, v in r["items"].items() if not v["pass"]]
        print(f"  {n:9s} {'yes' if r['linked_to_s4q'] else 'no':4s} {'yes' if r['pruned_combo'] else 'no':5s} "
              f"{r['rows']:5d} {r['kept_s4q_in_rows']:7d} {r['kept']:5d} {r['newly_kept']:4d} "
              f"{r['newly_kept_feasible_all']:5d} {r['error_to_clipping']:8d} {fmt(mr['iso27']):>7s} "
              f"{fmt(mr['kept_rows_iso']):>7s} {fmt(mr['kept_rows_pairs']):>7s} {fmt(r['R2q_max_rel']):>8s}  "
              f"{'pass' if not bad else 'FAIL ' + ','.join(bad)}")
    for n in names:
        r = results[n]
        if "error" in r:
            continue
        it = r["items"]
        print(f"  {n}: pruned {r['pruned']}; transitions {r['transitions']}")
        print(f"    compared: 27 C {it['iso27']['records_compared']} records / {it['iso27']['values_compared']} values"
              f" ({it['iso27']['both_null']} both null); kept rows -40/85 C {it['kept_rows_iso']['records_compared']}"
              f" records ({it['kept_rows_iso']['both_null']} both null); pairs "
              f"{it['kept_rows_pairs']['records_compared']} records ({it['kept_rows_pairs']['both_null']} both null)")
        m = r["margins"]
        if m["error_vs_new_limit"] is not None:
            print(f"    closest S4q error_27 row to the new limit: {m['error_vs_new_limit']['rel_distance']:+.2e} "
                  f"({m['error_vs_new_limit']['key']})")
        if m["clip_vs_cutoff"] is not None:
            print(f"    closest clipping to the cutoff among them: {m['clip_vs_cutoff']['rel_distance']:+.2e} "
                  f"({m['clip_vs_cutoff']['key']})")
        for k, v in it.items():
            if not v["pass"]:
                exs = v.get("examples") or []
                print(f"    {k} FAILS: " + json.dumps(json_safe({kk: vv for kk, vv in v.items()
                                                                  if kk not in ("examples", "pass")}))[:600])
                for e in exs[:5]:
                    print(f"      e.g. {json.dumps(json_safe(e))[:400]}")
    ov = out["overall"]
    print(f"  newly kept: {ov['newly_kept']} ({ov['newly_kept_feasible_all']} feasible at all three temperatures); "
          f"by family/node {ov['newly_kept_by_family_node']}; feasible at all three "
          f"{ov['newly_kept_feasible_all_by_family_node']}")
    print("  smallest model areas among newly kept rows feasible at all three temperatures:")
    for g in ov["smallest_area_newly_kept_feasible_all"]:
        print(f"    {g['area_um2']:.4f} um2  {g['key']}  ({len(g['combos'])} combos: {','.join(g['combos'])})")
    print("  items: " + ", ".join(f"{k} {'pass' if v['pass'] else 'FAIL'}" for k, v in items.items()))
    print(f"  R2q largest {fmt(items['R2m'].get('max_rel'))}; 27 C largest deviation {fmt(items['iso27']['max_rel'])};"
          f" kept rows {fmt(items['kept_rows_iso']['max_rel'])} (iso), {fmt(items['kept_rows_pairs']['max_rel'])} "
          f"(pairs)")
    print(f"  RESULT: {'PASS' if out['pass'] else 'FAIL'}  ({out['elapsed_s']} s) -> "
          f"{run / 'independent_check.json'}")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
