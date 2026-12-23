#!/usr/bin/env python3
"""S5u, check R12u: independent check of what S5u adds.

I wrote this from experiments/S5u_protocol.md, S5u_config.json, the S5p and
S5n protocols and plans and the stored files of the runs, without reading
S5u_relaxed_leakage.py, S5p_leakage.py or S5n_relaxed.py, and I import none
of them. Everything here is arithmetic on stored JSON files.

Parts:
  1. header: the form of the run (s5p.json), the smoke flag, the plan of the
     step (a stored copy where there is one, else the plan hash stored in
     decision_s5u.json), the unchanged S5p plan, and the targets of the
     selections of the run against those of the plan;
  2. the dry round (R1u): r1n.json and r1n_selections.json against the
     selections, counters and exclusions of the reference run;
  3. the starting exclusions: state.json "excluded" begins with the exclusion
     list of the reference run, in order, without duplicates;
  4. R9u: every baseline selection equals that of the reference run unless an
     exclusion added by this run removed the reference cell; my counts against
     decision_s5p.json gate.R9p;
  5. R6u: decision_s5p.json part_b.s5i_final against part_b.s5n of the
     reference decision_s5n.json (counts and strings equal, numbers within
     1e-12 relative); my result against gate.R6p;
  6. decision_s5u.json: the gate and the labels renamed from decision_s5p.json,
     and the reading against the reference run (against_s5n);
  7. the final conditions of the run and which of them are final conditions of
     the reference run, against decision_s5u.json final_conditions.

Usage:
  python3 experiments/S5u_independent/s5u_independent_check.py \
      --run results/S5u_each_<stamp>[_smoke] [--reference <run>] [--out FILE]

--reference defaults to the plan's "s5i_run". The selection folder is
sel_smoke in a smoke run (folder name ends in _smoke), else sel. The script
also runs on S5p-format runs of the earlier step (folder S5p_<form>_<stamp>);
it then takes the plan of S5p and skips the parts that need decision_s5u.json
or decision_s5n.json.

It writes <run>/independent_check_s5u.json (or FILE) with the values compared
and the mismatches per part and the first 100 mismatches, prints a summary,
and exits with 0 only if nothing differs. A part that I cannot evaluate counts
as a mismatch, except a part whose input files the run does not have (yet or
by design); such a part is reported as skipped with the reason.
"""
import argparse
import hashlib
import json
import math
import sys
import traceback
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PLAN_U = ROOT / "experiments" / "S5u_config.json"
PLAN_P = ROOT / "experiments" / "S5p_config.json"
REL = 1e-12
KEEP = 100
GATE_NAMES = {"R1p": "R1u", "R2p": "R2u", "R2p_new_records": "R2u_new_records", "R3p": "R3u",
              "R4p": "R4u", "R5p": "R5u", "R6p": "R6u", "R9p": "R9u", "status": "status", "pass": "pass"}
AGAINST_KEYS = ("s5n_label", "class_s5n", "class", "advantage_groups_s5n", "advantage_groups", "groups",
                "median_r_cell_s5n", "median_r_cell", "distinct_pairs_s5n", "distinct_pairs", "holds")
COUNTER_KEYS = ("n_e2_rows_new", "n_mc_new", "n_delay_new", "n_layouts_new", "n_exact_rows", "n_edl_rows")
# lists whose order I take as fixed and compare by position
POSITION_LISTS = [
    "state.json excluded: the starting part against the exclusion list of the reference run (order fixed by R12u)",
    "decision_s5u.json final_conditions.new_conditions (order of the rows of confirm_r<selected_round>.json)",
]


# ------------------------------------------------------------------ helpers

def load(path):
    with open(path) as fh:
        return json.load(fh)


def rp(p):
    p = Path(p)
    return p if p.is_absolute() else ROOT / p


def rel_name(p):
    p = Path(p).resolve()
    try:
        return str(p.relative_to(ROOT))
    except ValueError:
        return str(p)


def is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def num_eq(a, b):
    if isinstance(a, int) and isinstance(b, int):
        return a == b
    if math.isnan(a) or math.isnan(b):
        return False
    if math.isinf(a) or math.isinf(b):
        return a == b
    return abs(a - b) <= REL * max(abs(a), abs(b))


def rel_dev(a, b):
    m = max(abs(a), abs(b))
    return 0.0 if m == 0 else abs(a - b) / m


def leaves(x):
    if isinstance(x, dict):
        return sum(leaves(v) for v in x.values())
    if isinstance(x, list):
        return sum(leaves(v) for v in x)
    return 1


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def excl_key(e):
    """An exclusion entry as (scenario, ks, col, L rounded to 9 decimals)."""
    return (e[0], e[1], e[2], round(float(e[3]), 9))


def cond_key(r):
    """A condition as (scenario, ks, col, L rounded to 9 decimals, pair)."""
    return (r["scenario"], r["ks"], r["col"], round(float(r["L"]), 9), r["pair"])


def cond_name(r):
    return "%s %s %s %s %s" % (r["scenario"], r["ks"], r["col"], repr(float(r["L"])), r["pair"])


def target_of_group(group):
    return group.split("|")[-1]


def cell_view(x):
    """A chosen cell as ("ks", ks); anything else as ("status", status)."""
    if isinstance(x, dict):
        if "ks" in x and x.get("status") is None:
            return ("ks", x["ks"])
        return ("status", x.get("status"))
    return ("status", x)


def baseline_view(x):
    if isinstance(x, dict):
        return (x.get("ks"), x.get("status"))
    return (None, x)


def median_of(stat):
    """The median r_cell of a by_scenario_target entry: the "median" of its
    "r_cell" summary (the pairs, not the distinct cell pairs); None if none."""
    rc = stat.get("r_cell")
    return rc.get("median") if isinstance(rc, dict) else None


class Book:
    """My ledger of compared values and mismatches, per part."""

    def __init__(self):
        self.compared = {}
        self.mism = {}
        self.first = []
        self.skipped = {}
        self.notes = []

    def _part(self, part):
        self.compared.setdefault(part, 0)
        self.mism.setdefault(part, 0)

    def count(self, part, n=1):
        self._part(part)
        self.compared[part] += n

    def bad(self, part, path, stored, mine, why=None):
        self._part(part)
        self.mism[part] += 1
        if len(self.first) < KEEP:
            e = {"part": part, "path": path, "stored": stored, "mine": mine}
            if why:
                e["why"] = why
            self.first.append(e)

    def skip(self, part, why):
        self._part(part)
        self.skipped[part] = why

    def same(self, part, path, stored, mine):
        """Deep comparison: dicts by key, lists by position, numbers to 1e-12
        relative (integers exactly). I count the leaves of my side."""
        self.count(part, max(1, leaves(mine)))
        if not deep_eq(stored, mine):
            self.bad(part, path, stored, mine)
            return False
        return True


def deep_eq(a, b):
    if isinstance(a, bool) or isinstance(b, bool):
        return isinstance(a, bool) and isinstance(b, bool) and a is b
    if is_num(a) and is_num(b):
        if isinstance(a, int) != isinstance(b, int):
            return False
        return num_eq(a, b)
    if isinstance(a, dict) and isinstance(b, dict):
        return set(a) == set(b) and all(deep_eq(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(deep_eq(x, y) for x, y in zip(a, b))
    return type(a) is type(b) and a == b


# ------------------------------------------------------------------ context

class Run:
    def __init__(self, run, reference):
        self.dir = rp(run)
        self.name = self.dir.name
        self.smoke = self.name.endswith("_smoke")
        self.sel = self.dir / ("sel_smoke" if self.smoke else "sel")
        parts = self.name.split("_")
        self.step = parts[0]
        self.form = parts[1] if len(parts) > 1 else None
        self.is_u = self.step == "S5u"
        self.plan_path = PLAN_U if self.is_u else PLAN_P
        self.plan = load(self.plan_path)
        self.ref = rp(reference) if reference else rp(self.plan["s5i_run"])
        self.ref_name = rel_name(self.ref)

    def f(self, name):
        return self.dir / name

    def has(self, name):
        return (self.dir / name).exists()

    def j(self, name):
        return load(self.dir / name)


def ref_selection_map(ref):
    sel = load(ref / "sel" / "selections.json")
    return sel, {(g["scenario"], g["group"]): g for g in sel["selections"]}


def expected_groups(R, refmap):
    """The (scenario, group) keys of the run: all groups of the reference run,
    or in a smoke run those of the plan's smoke groups."""
    if R.smoke:
        gs = set(R.plan.get("smoke", {}).get("groups", []))
        return {k for k in refmap if k[1] in gs}
    return set(refmap)


# ------------------------------------------------------------------ parts

def part1(R, B, info):
    P = "1_header"
    s5p = R.j("s5p.json")
    if R.is_u:
        B.same(P, "s5p.json/form (plan form)", s5p.get("form"), R.plan.get("form"))
    B.same(P, "s5p.json/form (folder name)", s5p.get("form"), R.form)
    if R.has("run_info_init.json"):
        ri = R.j("run_info_init.json")
        B.same(P, "run_info_init.json/smoke (folder name)", ri.get("smoke"), R.smoke)
        if "copied_from" in ri:
            src = s5p.get("records_from") or R.ref_name
            B.same(P, "run_info_init.json/copied_from", ri.get("copied_from"), "%s/sel" % src)
    if R.is_u:
        if R.has("decision_s5u.json"):
            d = R.j("decision_s5u.json")
            B.same(P, "decision_s5u.json/smoke (folder name)", d.get("smoke"), R.smoke)
        if R.has("s5u.json"):
            B.same(P, "s5u.json/plan == experiments/S5u_config.json", R.j("s5u.json").get("plan"), R.plan)
        elif R.has("decision_s5u.json"):
            stored = R.j("decision_s5u.json").get("sha256", {}).get("experiments/S5u_config.json")
            B.same(P, "decision_s5u.json/sha256 of experiments/S5u_config.json", stored, sha256(R.plan_path))
        else:
            B.notes.append("header: the run has no s5u.json and no decision_s5u.json; no stored copy or hash "
                           "of the S5u plan to compare")
        B.same(P, "s5p_config_used.json == experiments/S5p_config.json (S5p plan unchanged)",
               R.j("s5p_config_used.json"), load(PLAN_P))
        if R.has("s5n_config_used.json"):
            sn = R.j("s5n_config_used.json")
            B.same(P, "s5n_config_used.json/targets_lsb", sn.get("targets_lsb"), R.plan["targets_lsb"])
            B.same(P, "s5n_config_used.json/r1n/targets_lsb", sn.get("r1n", {}).get("targets_lsb"),
                   R.plan["targets_lsb"])
            if R.smoke:
                B.same(P, "s5n_config_used.json/smoke/groups", sn.get("smoke", {}).get("groups"),
                       R.plan["smoke"]["groups"])
    plan_t = sorted(str(t) for t in R.plan["targets_lsb"])
    smoke_t = sorted({target_of_group(g) for g in R.plan.get("smoke", {}).get("groups", [])})
    want = smoke_t if R.smoke else plan_t
    for name in ("r1n_selections.json", R.sel.name + "/selections.json"):
        if R.has(name):
            got = sorted({target_of_group(g["group"]) for g in R.j(name)["selections"]})
            B.same(P, "%s targets of the groups" % name, got, want)
    info["plan"] = rel_name(R.plan_path)
    info["targets_of_plan"] = plan_t


def part2(R, B, info):
    P = "2_dry_round"
    have = [R.has("r1n.json"), R.has("r1n_selections.json")]
    if not any(have):
        B.skip(P, "the run has no r1n.json and no r1n_selections.json (dry round not run)")
        return
    if not all(have):
        B.bad(P, "r1n.json / r1n_selections.json", have, [True, True], "one of the two files is missing")
        return
    r1 = R.j("r1n.json")
    refsel, refmap = ref_selection_map(R.ref)
    want = expected_groups(R, refmap)
    got = {(g["scenario"], g["group"]): g for g in R.j("r1n_selections.json")["selections"]}
    B.same(P, "r1n_selections.json groups (scenario, group)", sorted(map(list, got)), sorted(map(list, want)))
    cells = 0
    for k in sorted(want & set(got)):
        a, b = got[k], refmap[k]
        B.same(P, "r1n_selections.json %s|%s/status" % k, a.get("status"), b.get("status"))
        for fam in ("U", "M"):
            names = sorted(set(a.get(fam, {})) | set(b.get(fam, {})))
            for n in names:
                cells += 1
                x = cell_view(a.get(fam, {}).get(n, "<absent>"))
                y = cell_view(b.get(fam, {}).get(n, "<absent>"))
                B.same(P, "r1n_selections.json %s|%s/%s/%s" % (k[0], k[1], fam, n), list(x), list(y))
    B.same(P, "r1n.json/pass", r1.get("pass"), True)
    B.same(P, "r1n.json/status", r1.get("status"), "decided")
    B.same(P, "r1n.json/selections_equal", r1.get("selections_equal"), True)
    B.same(P, "r1n.json/compared", r1.get("compared"), len(want))
    B.same(P, "r1n.json/mismatch", r1.get("mismatch"), [])
    B.same(P, "r1n.json/work_requested (sum)", sum(r1.get("work_requested", {}).values()), 0)
    # the counters of the records: the reference selections, or those of the
    # run whose records this run copied (s5p.json records_from, form life of S5p)
    src = R.j("s5p.json").get("records_from")
    if src:
        csel = load(rp(src) / "sel" / "selections.json")
        B.same(P, "r1n.json/counters_reference", r1.get("counters_reference"), src)
        B.notes.append("dry round: the run copied the records of %s (s5p.json records_from); I compare the "
                       "counters with that run's sel/selections.json" % src)
    else:
        csel = refsel
    cnt = r1.get("counters", {})
    B.same(P, "r1n.json/counters (keys)", sorted(cnt), sorted(COUNTER_KEYS))
    for key in COUNTER_KEYS:
        pair = cnt.get(key)
        B.same(P, "r1n.json/counters/%s" % key, pair, [csel.get(key), csel.get(key)])
    st = load(R.ref / "state.json")
    B.same(P, "r1n.json/exclusions", r1.get("exclusions"), len(st["excluded"]))
    info["dry_round"] = {"groups": len(want), "cells_compared": cells,
                         "counters_from": src or R.ref_name}


def starting(R):
    """The exclusion list of the reference run, the run's list and the
    exclusions added by this run."""
    ref_ex = [excl_key(e) for e in load(R.ref / "state.json")["excluded"]]
    run_ex = [excl_key(e) for e in R.j("state.json")["excluded"]]
    if run_ex[:len(ref_ex)] == ref_ex:
        added = run_ex[len(ref_ex):]
    else:
        rs = set(ref_ex)
        added = [e for e in run_ex if e not in rs]
    return ref_ex, run_ex, added


def part3(R, B, info):
    P = "3_starting_exclusions"
    st = R.j("state.json")
    if st.get("phase") == "r1p":
        B.skip(P, "state.json phase r1p: the run has not left the dry round")
        return
    ref_ex, run_ex, added = starting(R)
    B.same(P, "state.json/excluded (length >= reference)", len(run_ex) >= len(ref_ex), True)
    for i, e in enumerate(ref_ex):
        B.same(P, "state.json/excluded[%d]" % i, list(run_ex[i]) if i < len(run_ex) else None, list(e))
    dup = [list(k) for k, n in Counter(run_ex).items() if n > 1]
    B.same(P, "state.json/excluded duplicates", dup, [])
    info["exclusions"] = {"reference": len(ref_ex), "run": len(run_ex), "added_by_this_run": len(added)}


def my_r9(R):
    """My R9: baseline slots, equal, changed by an exclusion of this run,
    unexplained."""
    run_sel = load(R.sel / "selections.json")
    _, refmap = ref_selection_map(R.ref)
    if R.j("state.json").get("phase") == "r1p":
        added = []
    else:
        _, _, added = starting(R)
    added_cells = {(e[0], e[1]) for e in added}
    slots = equal = 0
    changed, unexplained, missing = [], [], []
    for g in run_sel["selections"]:
        k = (g["scenario"], g["group"])
        if k not in refmap:
            missing.append("|".join(k))
            continue
        rg = refmap[k]
        for n in sorted(set(g.get("U", {})) | set(rg.get("U", {}))):
            slots += 1
            a = baseline_view(g.get("U", {}).get(n))
            b = baseline_view(rg.get("U", {}).get(n))
            if a == b:
                equal += 1
            elif (k[0], b[0]) in added_cells:
                changed.append({"group": "%s|%s" % k, "node": n, "reference": list(b), "here": list(a)})
            else:
                unexplained.append({"group": "%s|%s" % k, "node": n, "reference": list(b), "here": list(a)})
    return {"baseline_slots": slots, "equal": equal, "changed": changed, "unexplained": unexplained,
            "groups_not_in_reference": missing, "groups": len(run_sel["selections"])}


def part4(R, B, info):
    P = "4_R9u"
    if not (R.sel / "selections.json").exists():
        B.skip(P, "the run has no %s/selections.json yet" % R.sel.name)
        return
    if R.j("state.json").get("phase") == "r1p":
        B.skip(P, "state.json phase r1p: %s/selections.json is still the copy of the reference selections"
               % R.sel.name)
        return
    m = my_r9(R)
    _, refmap = ref_selection_map(R.ref)
    B.same(P, "%s/selections.json groups not in the reference" % R.sel.name, m["groups_not_in_reference"], [])
    B.same(P, "%s/selections.json number of groups" % R.sel.name, m["groups"],
           len(expected_groups(R, refmap)))
    B.same(P, "my R9: unexplained baseline changes", m["unexplained"], [])
    info["R9"] = {"baseline_slots": m["baseline_slots"], "equal": m["equal"],
                  "changed_by_an_exclusion_of_this_run": len(m["changed"]),
                  "unexplained": len(m["unexplained"])}
    if not R.has("decision_s5p.json"):
        B.notes.append("R9: no decision_s5p.json yet; my counts are not compared with gate.R9p")
        return
    g = R.j("decision_s5p.json").get("gate", {}).get("R9p")
    if g is None:
        B.bad(P, "decision_s5p.json/gate/R9p", None, info["R9"], "missing")
        return
    B.same(P, "decision_s5p.json/gate/R9p/baseline_slots", g.get("baseline_slots"), m["baseline_slots"])
    B.same(P, "decision_s5p.json/gate/R9p/equal", g.get("equal"), m["equal"])
    B.same(P, "decision_s5p.json/gate/R9p/changed_by_an_exclusion_of_this_run (count)",
           len(g.get("changed_by_an_exclusion_of_this_run") or []), len(m["changed"]))
    B.same(P, "decision_s5p.json/gate/R9p/unexplained (count)", len(g.get("unexplained") or []),
           len(m["unexplained"]))
    B.same(P, "decision_s5p.json/gate/R9p/pass", g.get("pass"), not m["unexplained"])


def cmp_tree(B, P, path, stored, ref, acc):
    """R6 comparison of the run's value (stored) with the reference value:
    dicts by key, the list "pairs" by (scenario, group, U_node, M_node), other
    lists of scalars as sorted lists; integers and strings equal, floats within
    1e-12 relative. I count the leaves of the reference side."""
    if isinstance(ref, dict) and isinstance(stored, dict):
        for k in sorted(set(ref) | set(stored)):
            if k not in stored or k not in ref:
                B.count(P, leaves(ref.get(k, 0)))
                B.bad(P, path + "/" + k, stored.get(k, "<absent>"), ref.get(k, "<absent>"), "key")
                acc["mism"] += 1
                continue
            cmp_tree(B, P, path + "/" + k, stored[k], ref[k], acc)
        return
    if isinstance(ref, list) and isinstance(stored, list):
        if ref and all(isinstance(x, dict) for x in ref) and path.endswith("/pairs"):
            kf = lambda p: "|".join(str(p.get(f)) for f in ("scenario", "group", "U_node", "M_node"))
            a = {kf(x): x for x in stored}
            b = {kf(x): x for x in ref}
            if len(a) != len(stored) or len(b) != len(ref):
                B.bad(P, path, len(stored), len(ref), "duplicate pair keys")
                acc["mism"] += 1
            for k in sorted(set(a) | set(b)):
                if k not in a or k not in b:
                    B.count(P, leaves(b.get(k, 0)))
                    B.bad(P, path + "[" + k + "]", a.get(k, "<absent>"), b.get(k, "<absent>"), "pair")
                    acc["mism"] += 1
                else:
                    cmp_tree(B, P, path + "[" + k + "]", a[k], b[k], acc)
            return
        if all(not isinstance(x, (dict, list)) for x in ref + stored):
            sa = sorted(stored, key=repr)
            sb = sorted(ref, key=repr)
            if len(sa) != len(sb):
                B.count(P, len(sb))
                B.bad(P, path, stored, ref, "list length")
                acc["mism"] += 1
                return
            for i, (x, y) in enumerate(zip(sa, sb)):
                cmp_tree(B, P, "%s[%d]" % (path, i), x, y, acc)
            return
        # any other list: by position
        if len(stored) != len(ref):
            B.count(P, leaves(ref))
            B.bad(P, path, len(stored), len(ref), "list length")
            acc["mism"] += 1
            return
        for i, (x, y) in enumerate(zip(stored, ref)):
            cmp_tree(B, P, "%s[%d]" % (path, i), x, y, acc)
        return
    B.count(P, 1)
    acc["values"] += 1
    if is_num(stored) and is_num(ref) and not isinstance(stored, bool) and not isinstance(ref, bool):
        if isinstance(stored, float) or isinstance(ref, float):
            d = rel_dev(float(stored), float(ref))
            acc["max_rel_dev"] = max(acc["max_rel_dev"], d)
        if not deep_eq(stored, ref):
            B.bad(P, path, stored, ref)
            acc["mism"] += 1
        return
    if not deep_eq(stored, ref):
        B.bad(P, path, stored, ref)
        acc["mism"] += 1


def part5(R, B, info):
    P = "5_R6u"
    if not R.has("decision_s5p.json"):
        B.skip(P, "the run has no decision_s5p.json yet")
        return
    refd = R.ref / "decision_s5n.json"
    if not refd.exists():
        B.skip(P, "the reference %s has no decision_s5n.json (an S5p run against S5i): R6p of S5p compares "
                  "with S5l, which this check does not cover" % R.ref_name)
        return
    d = R.j("decision_s5p.json")
    stored = d.get("part_b", {}).get("s5i_final")
    ref = load(refd).get("part_b", {}).get("s5n")
    if stored is None or ref is None:
        B.bad(P, "part_b.s5i_final / part_b.s5n", stored is not None, ref is not None, "missing")
        return
    acc = {"values": 0, "mism": 0, "max_rel_dev": 0.0}
    cmp_tree(B, P, "decision_s5p.json/part_b/s5i_final", stored, ref, acc)
    info["R6"] = {"reference_leaves": leaves(ref), "values_compared": acc["values"],
                  "mismatches": acc["mism"], "max_rel_dev": acc["max_rel_dev"]}
    g = d.get("gate", {}).get("R6p")
    if g is None:
        B.bad(P, "decision_s5p.json/gate/R6p", None, info["R6"], "missing")
        return
    if "values" in g:
        B.same(P, "decision_s5p.json/gate/R6p/values", g["values"], leaves(ref))
    if "mismatches" in g:
        B.same(P, "decision_s5p.json/gate/R6p/mismatches", g["mismatches"], acc["mism"])
    if "reference" in g:
        B.same(P, "decision_s5p.json/gate/R6p/reference", g["reference"], rel_name(refd))
    if "max_rel_dev" in g:
        B.count(P)
        if not ((g["max_rel_dev"] <= REL) == (acc["max_rel_dev"] <= REL)
                and abs(g["max_rel_dev"] - acc["max_rel_dev"]) <= 1e-15 + REL * acc["max_rel_dev"]):
            B.bad(P, "decision_s5p.json/gate/R6p/max_rel_dev", g["max_rel_dev"], acc["max_rel_dev"])
    B.same(P, "decision_s5p.json/gate/R6p/pass", g.get("pass"), acc["mism"] == 0)


def part6(R, B, info):
    P = "6_decision_s5u"
    if not R.has("decision_s5u.json"):
        B.skip(P, "the run has no decision_s5u.json (%s)" %
               ("not decided yet" if R.is_u else "an S5p run, by design"))
        return
    if not R.has("decision_s5p.json"):
        B.bad(P, "decision_s5p.json", "<absent>", "needed", "decision_s5u.json without decision_s5p.json")
        return
    u = R.j("decision_s5u.json")
    p = R.j("decision_s5p.json")
    B.same(P, "decision_s5u.json/experiment", u.get("experiment"), "S5u")
    B.same(P, "decision_s5u.json/form", u.get("form"), R.plan.get("form"))
    B.same(P, "decision_s5u.json/reference_run", u.get("reference_run"), R.ref_name)
    # gate
    pg = p.get("gate", {})
    want_gate = {}
    for k, v in pg.items():
        if k not in GATE_NAMES:
            B.bad(P, "decision_s5p.json/gate/" + k, k, None, "a gate entry without an S5u name")
            continue
        want_gate[GATE_NAMES[k]] = v
    ug = u.get("gate", {})
    B.same(P, "decision_s5u.json/gate (keys)", sorted(ug), sorted(want_gate))
    for k in sorted(want_gate):
        B.same(P, "decision_s5u.json/gate/" + k, ug.get(k), want_gate[k])
    # gate.pass: R1u-R6u, R9u and R2u (b) pass, the rounds confirmed and every
    # group decided; never in a smoke (the labels are not read on a smoke)
    subs = ("R1u", "R2u", "R2u_new_records", "R3u", "R4u", "R5u", "R6u", "R9u")
    conj = (all(isinstance(ug.get(s), dict) and ug[s].get("pass") is True for s in subs)
            and ug.get("status") == "confirmed"
            and p.get("selection_statuses", {}).get("status") == "decided")
    B.same(P, "decision_s5u.json/gate/pass (my reading)", ug.get("pass"), False if R.smoke else conj)
    # labels
    pre = {}
    for k, v in (p.get("labels_if_gate_passed") or {}).items():
        if k.startswith("Q1p|each|"):
            pre["Q1u|" + k[len("Q1p|each|"):]] = v
        elif k.startswith("Q2p|each|"):
            pre["Q2u|" + k[len("Q2p|each|"):]] = v
        else:
            B.bad(P, "decision_s5p.json/labels_if_gate_passed/" + k, k, None, "a label without an S5u name")
    lif = u.get("labels_if_gate_passed") or {}
    B.same(P, "decision_s5u.json/labels_if_gate_passed (keys)", sorted(lif), sorted(pre))
    for k in sorted(pre):
        B.same(P, "decision_s5u.json/labels_if_gate_passed/" + k, lif.get(k), pre[k])
    B.same(P, "decision_s5u.json/labels", u.get("labels"), pre if ug.get("pass") is True else {})
    # against_s5n
    here = p.get("part_b", {}).get("s5p", {}).get("by_scenario_target", {})
    there = p.get("part_b", {}).get("s5i_final", {}).get("by_scenario_target", {})
    nlab = load(R.ref / "decision_s5n.json").get("labels", {})
    ag = u.get("against_s5n") or {}
    B.same(P, "decision_s5u.json/against_s5n (keys)", sorted(ag), sorted(here))
    for key in sorted(here):
        a, b = here[key], there.get(key, {})
        mine = {
            "s5n_label": nlab.get("Q1n|" + key),
            "class_s5n": b.get("class"), "class": a.get("class"),
            "advantage_groups_s5n": b.get("advantage_groups"), "advantage_groups": a.get("advantage_groups"),
            "groups": a.get("groups"),
            "median_r_cell_s5n": median_of(b), "median_r_cell": median_of(a),
            "distinct_pairs_s5n": b.get("distinct_pairs"), "distinct_pairs": a.get("distinct_pairs"),
            "holds": a.get("class") == "HOLDS",
        }
        st = ag.get(key, {})
        B.same(P, "decision_s5u.json/against_s5n/%s (keys)" % key, sorted(st), sorted(AGAINST_KEYS))
        for f in AGAINST_KEYS:
            B.same(P, "decision_s5u.json/against_s5n/%s/%s" % (key, f), st.get(f), mine[f])


def part7(R, B, info):
    P = "7_final_conditions"
    st = R.j("state.json")
    k = st.get("selected_round", -1)
    if st.get("status") != "confirmed" or k is None or k < 0:
        B.skip(P, "the run is not confirmed (state.json status %s, selected_round %s)" %
               (st.get("status"), k))
        return
    rows = R.j("confirm_r%d.json" % k)["rows"]
    rst = load(R.ref / "state.json")
    ref_rows = load(R.ref / ("confirm_r%d.json" % rst["selected_round"]))["rows"]
    ref_set = {cond_key(r) for r in ref_rows}
    keys = [cond_key(r) for r in rows]
    dup = [list(x) for x, n in Counter(keys).items() if n > 1]
    B.same(P, "confirm_r%d.json duplicate conditions" % k, dup, [])
    new_rows = [r for r in rows if cond_key(r) not in ref_set]
    by = Counter()
    for r in new_rows:
        slot = r["slots"][0]
        by["%s|%s" % (r["scenario"], target_of_group(slot.split(" ")[0]))] += 1
    mine = {"conditions": len(rows), "in_the_final_conditions_of_s5n": len(rows) - len(new_rows),
            "new": len(new_rows), "new_by_scenario_and_target": dict(sorted(by.items())),
            "new_conditions": [cond_name(r) for r in new_rows]}
    info["final_conditions"] = {x: mine[x] for x in ("conditions", "in_the_final_conditions_of_s5n", "new",
                                                     "new_by_scenario_and_target")}
    info["final_conditions"]["reference_conditions"] = len(ref_rows)
    info["final_conditions"]["selected_round"] = k
    if not R.has("decision_s5u.json"):
        B.count(P, 0)
        B.notes.append("final conditions: no decision_s5u.json; counts computed and printed only")
        return
    fc = R.j("decision_s5u.json").get("final_conditions") or {}
    B.same(P, "decision_s5u.json/final_conditions (keys)", sorted(fc), sorted(mine))
    for f in ("conditions", "in_the_final_conditions_of_s5n", "new", "new_by_scenario_and_target",
              "new_conditions"):
        B.same(P, "decision_s5u.json/final_conditions/" + f, fc.get(f), mine[f])


# ------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--reference", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    R = Run(a.run, a.reference)
    B = Book()
    info = {}
    for fn in (part1, part2, part3, part4, part5, part6, part7):
        part = {part1: "1_header", part2: "2_dry_round", part3: "3_starting_exclusions", part4: "4_R9u",
                part5: "5_R6u", part6: "6_decision_s5u", part7: "7_final_conditions"}[fn]
        try:
            fn(R, B, info)
        except Exception as e:  # a part that I cannot evaluate counts as a mismatch
            B.bad(part, "<part not evaluated>", None, None,
                  "%s: %s | %s" % (type(e).__name__, e, traceback.format_exc(limit=2).strip().splitlines()[-1]))
    total = sum(B.mism.values())
    out = {
        "check": "S5u R12u independent check",
        "run": rel_name(R.dir), "reference": R.ref_name, "plan": rel_name(R.plan_path),
        "smoke": R.smoke, "selection_folder": R.sel.name,
        "parts": {p: {"compared": B.compared.get(p, 0), "mismatches": B.mism.get(p, 0),
                      **({"skipped": B.skipped[p]} if p in B.skipped else {})}
                  for p in sorted(B.compared)},
        "lists_compared_by_position": POSITION_LISTS,
        "info": info, "notes": B.notes,
        "mismatches": total, "first_mismatches": B.first, "pass": total == 0,
    }
    path = Path(a.out) if a.out else R.dir / "independent_check_s5u.json"
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print("S5u R12u independent check: %s (reference %s, smoke %s)" % (out["run"], out["reference"], R.smoke))
    for p, v in out["parts"].items():
        s = "  %-24s compared %6d  mismatches %4d" % (p, v["compared"], v["mismatches"])
        if "skipped" in v:
            s += "  SKIPPED: " + v["skipped"]
        print(s)
    for k, v in info.items():
        print("  %s: %s" % (k, json.dumps(v)))
    for n in B.notes:
        print("  note: " + n)
    for m in B.first[:10]:
        print("  MISMATCH [%s] %s: stored %s, mine %s%s" % (
            m["part"], m["path"], json.dumps(m["stored"])[:200], json.dumps(m["mine"])[:200],
            (" (" + m["why"] + ")") if "why" in m else ""))
    print("PASS" if total == 0 else "FAIL (%d mismatches)" % total)
    print("written: %s" % rel_name(path))
    return 0 if total == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
