"""Final cells of a selection run (S5p or S6d): the chosen pairs, the sign-off condition of every cell, its layout and
the extracted subcircuit. Shared by the steps after the selection."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import S5_pex as PEX  # noqa: E402
import S5a_postlayout_ppa as A  # noqa: E402
sys.argv = _ARGV

from pcm_acam.io_utils import sha256_file  # noqa: E402

ACFG = json.loads((ROOT / "experiments" / "S5a_config.json").read_text())


def col_of(group: str) -> str:
    """Error column of a group '<encoding>|<read>|<target>'."""
    enc, read, _ = group.split("|")
    if enc == "W14":
        return "e14" if read == "linear" else "e14_nl"
    return "e15" if read == "linear" else f"e15|{read}"


def last_round(run: Path) -> dict:
    st = json.loads((run / "state.json").read_text())
    if st["status"] != "confirmed":
        raise SystemExit(f"{run.name}: the selection is not confirmed")
    return json.loads((run / f"confirm_r{st['selected_round']}.json").read_text())


PAIRS = {"rule": "all"}                                       # all, or typical (one pair per scenario, target and baseline node)


def final_pairs(run: Path) -> List[dict]:
    """The chosen pairs of the array choice, with the error column of their group."""
    ps = json.loads((run / "decision_s5p.json").read_text())["part_b"]["s5p"]["pairs"]
    out = [dict({k: p[k] for k in ("scenario", "group", "U_node", "M_node", "U", "M", "r_cell")}, col=col_of(p["group"]))
           for p in ps]
    return typical_pairs(run, out) if PAIRS["rule"] == "typical" else out


def target(p: dict) -> float:
    return float(p["group"].split("|")[-1])


def limit_target(r: dict) -> float:
    """Target of a sign-off row: the limit of a baseline is 1.1 of it."""
    return round(float(r["L"]) / (1.1 if r["ks"].startswith("U") else 1.0), 6)


def typical_pairs(run: Path, pairs: List[dict]) -> List[dict]:
    """Per scenario, target and node of the baseline: the two cells that most groups choose together, in the group where the
    larger of their two sign-off budgets is largest. Ties: the smaller area ratio, then the names."""
    bud: Dict[tuple, float] = {}
    for r in last_round(run)["rows"]:
        k = (r["scenario"], r["ks"], r["col"], limit_target(r))
        bud[k] = max(bud.get(k, 0.0), float(r["budget_sys_over_L"]))
    slots: Dict[tuple, Dict[tuple, List[dict]]] = {}
    for p in pairs:
        slots.setdefault((p["scenario"], target(p), p["U_node"]), {}).setdefault((p["U"], p["M"]), []).append(p)
    out = []
    for (scn, lsb, _), v in sorted(slots.items()):
        two = min(v, key=lambda k: (-len(v[k]), v[k][0]["r_cell"], k))
        b = lambda p: max(bud[(scn, p[f], p["col"], lsb)] for f in ("U", "M"))
        out.append(min(v[two], key=lambda p: (-b(p), p["group"])))
    return out


def conditions(run: Path, pairs: List[dict]) -> List[dict]:
    """The sign-off rows of the cells of the pairs, one per cell, column, scenario and limit."""
    want = {(p["scenario"], p[f], p["col"], target(p)) for p in pairs for f in ("U", "M")}
    use = lambda r: (r["scenario"], r["ks"], r["col"], limit_target(r))
    rows = [r for r in last_round(run)["rows"] if use(r) in want]
    if {use(r) for r in rows} != want:
        raise SystemExit("a final cell without its sign-off condition")
    return rows


def layout_index(runs: List[str]) -> Dict[str, dict]:
    """Clean layout of every cell in the runs, the first run that holds one."""
    out: Dict[str, dict] = {}
    for rel in runs:
        base = ROOT / rel
        if not (base / "cells.json").exists():
            continue
        for c in json.loads((base / "cells.json").read_text())["cells"]:
            if c.get("clean") and c["cell"] not in out:
                mag = base / "cells" / c["name"] / f"{c['name']}.mag"
                if mag.exists():
                    out[c["cell"]] = {"layout": str(mag.relative_to(ROOT)), "w_um": c["w_nm"] / 1e3, "h_um": c["h_nm"] / 1e3,
                                      "area_um2": c["area_um2"]}
    return out


def extract(ks: str, lay: dict, name: str, out: Path) -> dict:
    """Extracted cell: subcircuit without and with the mismatch parameters, device sizes."""
    p = PEX.extract(ROOT / lay["layout"], ROOT / ACFG["tech"], out / name)
    (out / name / f"{name}_mm.spice").write_text(PEX.subckt_mm(p, f"cellmm_{name}"))
    (out / name / f"{name}_sub.spice").write_text(PEX.subckt(p, f"cell_{name}"))
    f = A.key_fields(ks)
    return {"name": name, "key": ks, "node": f["node"], "d": f["d"], "sizes": PEX.device_sizes(p),
            "subname": f"cellmm_{name}", "subname_plain": f"cell_{name}", "sha256": sha256_file(ROOT / lay["layout"])} | lay


def with_paths(cell: dict, pex: Path) -> dict:
    return dict(cell, sub_mm=str(pex / cell["name"] / f"{cell['name']}_mm.spice"),
                sub_plain=str(pex / cell["name"] / f"{cell['name']}_sub.spice"),
                sub_path=str(pex / cell["name"] / f"{cell['name']}_sub.spice"), sub=f"cell_{cell['name']}")


def input_hashes(selections: List[str]) -> Dict[str, str]:
    """Hashes of the records that a step after the selection reads: decision, state and sign-off rounds."""
    return {str(f.relative_to(ROOT)): sha256_file(f) for rel in selections for f in
            [ROOT / rel / "decision_s5p.json", ROOT / rel / "state.json", *sorted((ROOT / rel).glob("confirm_r*.json"))]}


def split_pair(pair: str) -> Tuple[str, str]:
    tp, tr = pair.split(">")
    return tp, tr


def read_tag(read) -> str:
    return "linear" if not read else f"v{read[0]:g}_b{read[1]:+g}"
