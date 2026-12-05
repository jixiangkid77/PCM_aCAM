"""Variant enumeration and the smallest verified layout of a cell."""
import functools
import itertools
import time

from .cell import Variant, assemble, floorplan
from .verify import verify
from .router import RouteError

D_VARIANTS = ("line1", "line2", "line3", "line4", "stack")
N_FOLDS = (1, 2, 3, 4, 5, 6)
P_FOLDS = (1, 2, 3, 4)
PM_FOLDS = (1, 2)
ORDERS = tuple(itertools.permutations(("D", "N", "P")))
PM_POS = ("left", "center", "right")
PM_FLIP = (False, True)
GAP_STEPS = (0, 200, 400, 800, 1200)


def variants():
    for d, nf, pf, pmf, order, pos, flip in itertools.product(D_VARIANTS, N_FOLDS, P_FOLDS, PM_FOLDS, ORDERS, PM_POS,
                                                              PM_FLIP):
        yield Variant(d, nf, pf, pmf, order, pos, flip)


def lower_bounds(sizes):
    """Area of the device placement of every drawable variant (routing can only add to it)."""
    out = []
    for v in variants():
        fp = floorplan(sizes, v)
        if fp is not None:
            out.append((fp["w"] * fp["h"], v.key(), v))
    out.sort(key=lambda t: (t[0], t[1]))
    return out


def best_layout(sizes, tech, workdir, name, max_routed=40, log=None, hier=False):
    """Route and verify variants in order of their lower bound; return the smallest layout that passes the DRC, the
    check of the generated layers in the flattened GDS (with hier=True also in the hierarchical GDS) and LVS.
    Stops when the next lower bound is not below the best verified area or after max_routed variants."""
    t0 = time.time()
    lbs = lower_bounds(sizes)
    best = None
    tried = []
    for k, (lb, key, v) in enumerate(lbs):
        if best is not None and lb >= best["area"]:
            break
        if len(tried) >= max_routed:
            break
        rec = {"variant": key, "lower_bound_um2": lb / 1e6}
        for gap in GAP_STEPS:
            v.gap_extra = gap
            if best is not None:
                fp = floorplan(sizes, v)
                if fp["w"] * fp["h"] >= best["area"]:
                    rec["stopped"] = f"gap+{gap} not below the best"
                    break
            try:
                res = assemble(sizes, v)
            except RouteError as e:
                rec.setdefault("route_failures", []).append(f"gap+{gap}: {e}")
                continue
            area = res["w"] * res["h"]
            chk = verify(tech, res, name, f"{workdir}/{name}_v{len(tried)}")
            rec.update({"gap_extra": gap, "area_um2": area / 1e6, **{k2: chk[k2] for k2 in
                        ("drc_errors", "drc_abut", "drc_taps", "derived_flat", "derived_hier", "derived_flat_rules",
                         "derived_hier_rules", "lvs_unique_no_property_error", "devices_equal", "lvs_match")}})
            if (chk["drc_errors"] == 0 and chk["derived_flat"] == 0 and (chk["derived_hier"] == 0 or not hier)
                    and chk["lvs_match"]):
                if best is None or area < best["area"]:
                    best = {"area": area, "res": res, "variant": v.as_dict(), "key": v.key(),
                            "dir": f"{workdir}/{name}_v{len(tried)}", "check": chk}
                rec["clean"] = True
            else:
                rec["clean"] = False
                rec["drc_list"] = chk["drc_list"][:5]
            break
        tried.append(rec)
        if log:
            log(f"  {name} [{len(tried)}] {key} LB {lb / 1e6:.3f} -> {rec.get('area_um2', '-')} "
                f"clean={rec.get('clean')}")
    return best, tried, len(lbs), time.time() - t0
