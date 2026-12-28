"""The pairs of the option `--pairs typical` of S6e, S6g, S6h and S6i, derived here from the stored files of a selection only
(written without the code of those steps).

Rule: the array choices of a selection fall into slots (scenario, target, node of the baseline). In every slot the two cells that
the largest number of choices has in common are taken, once, in the choice whose sign-off comes closest to a limit: the larger
of the two budgets over L decides. Ties of the count go to the smaller area ratio."""
import json
from collections import Counter
from pathlib import Path


def typical_ids(folder) -> set:
    """{(scenario, group, U_node, M_node)} of the pairs taken."""
    folder = Path(folder)
    choices = json.loads((folder / "decision_s5p.json").read_text())["part_b"]["s5p"]["pairs"]
    k = int(json.loads((folder / "state.json").read_text())["selected_round"])
    budget = {}
    for r in json.loads((folder / f"confirm_r{k}.json").read_text())["rows"]:
        for s in r["slots"]:                                       # "<group> U <node>" or "<group> M <node>><node>"
            key = (r["scenario"], s, r["ks"])
            assert key not in budget, f"two sign-off rows for {key}"
            budget[key] = r["budget_sys_over_L"]
    slot = lambda c: (c["scenario"], c["group"].rsplit("|", 1)[1], c["U_node"])
    taken = set()
    for s in {slot(c) for c in choices}:
        here = [c for c in choices if slot(c) == s]
        n = Counter((c["U"], c["M"]) for c in here)
        most = [c for c in here if n[(c["U"], c["M"])] == max(n.values())]
        r = min(c["r_cell"] for c in most)
        most = [c for c in most if c["r_cell"] == r]
        assert len({(c["U"], c["M"]) for c in most}) == 1, f"tie in {s}"
        worst = lambda c: max(budget[(c["scenario"], f"{c['group']} U {c['U_node']}", c["U"])],
                              budget[(c["scenario"], f"{c['group']} M {c['U_node']}>{c['M_node']}", c["M"])])
        top = max(worst(c) for c in most)
        first = min((c for c in most if worst(c) == top), key=lambda c: c["group"])
        taken.add(tuple(first[q] for q in ("scenario", "group", "U_node", "M_node")))
    return taken
