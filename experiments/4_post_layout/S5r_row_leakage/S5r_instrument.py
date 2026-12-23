"""S5r read-point instruments: the sign-off pool of a cell hardware at a grid point with the pull-down chains and the
divider I-V surface of E4 added (protocol: experiments/S5r_protocol.md).

The pool is the 2000-instance pool of S4q (pool_job, unchanged). The chains and the surface are built from the same
instance draws at the library, temperature and VDD of the grid point: pull-down currents at V_DS = 0.75 VDD (the
match-line voltage of the E4 sum rule), the inverter transfer of every instance, the divider current over gate and
drain voltage. R1r: for some instances the switching points are computed again and must equal the stored pool.

    python experiments/S5r_instrument.py pool --out results/<folder> --hw K INV W L --tag <grid point>
    python experiments/S5r_instrument.py instrument --out results/<folder> --pool <pool.npz> --hw K INV W L --tag <grid point>
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import List

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
_ARGV = sys.argv
sys.argv = sys.argv[:1]
import E4_forest_system as E4  # noqa: E402
import S4n_system_pvt as N  # noqa: E402
import S4q_noniso as Q  # noqa: E402
sys.argv = _ARGV

from pcm_acam.branch_post import switching_voltage  # noqa: E402
from pcm_acam.inverter import input_at_output, transfer  # noqa: E402
from pcm_acam.io_utils import sha256_file, write_json  # noqa: E402
from pcm_acam.row_model import Chain, Surface  # noqa: E402
from pcm_acam.spice_iv import iv_sweep  # noqa: E402

s4 = N.s4
TYPES, DESIGN = N.TYPES, N.DESIGN
V_MID_OVER_VDD = 0.75      # the match-line voltage of the E4 sum rule (1.35 V at 1.8 V), at every VDD
R1R_TOL_V = 1e-9           # switching points computed again against the stored pool
CHAIN_TOL_LN_W = 0.002     # stored pull-down curves against the raw sweeps (C6 of E4)
N_INSTANCES = 2000
CHECK_INSTANCES = [0, 1, 1000, 2000]
SHA_BUILDER = sha256_file(Path(__file__).resolve())      # of this file as loaded, for the instrument records


# ----------------------------------------------------------------------------------------------- read-point instrument
def build_instrument(hw: tuple, tag: str, pool_path: Path, n: int, out: Path, check_idx: List[int]) -> dict:
    """The stored sign-off pool of the hardware hw = (k, inverter, W, L) at the grid point tag, with the pull-down
    chains and the divider I-V surface of E4 added from the same instance draws (n instances and the nominal one).
    R1r: for the instances check_idx, V_sw (pull-down at VDD) and V_Y* (inverter) are computed again and compared
    with the stored pool, which shows that the chains belong to the instances of the pool."""
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = Q.load_all()
    m = Q.J.model_at(jcfg, cfg4, e3b, p0cfg, lambda *a, **k_: None, tag)
    corner, temp, _ = Q.J.parse_tag(tag)
    lib, vdd = Q.J.lib_of(jcfg, corner), float(m.vdd)
    k, inv_name, w, l = hw
    inv = s4.inv_dict(e3b, inv_name)
    t0 = time.time()
    stored = N.load_pools(pool_path)
    pools = {t: stored.pools[(DESIGN, t)] for t in TYPES}
    if pools["L6T"].v_sp.size != n + 1:
        raise RuntimeError(f"{pool_path}: {pools['L6T'].v_sp.size - 1} instances, not {n}")
    c, pc = cfg4["circuit"], cfg4["pools"]
    sw = pc["sweep"]
    pd = s4.pd_dict(k)
    z = E4.pool_draws(cfg4, n)
    mm = {key: [None] + E4.mm_rows(v) for key, v in z.items()}
    # R1r: the switching points of some instances again, as the S4n pool builder takes them
    i_sw = 100e-9 * pd["w_um"] / pd["l_um"]
    vg_stop = max(float(sw["vg_stop"]), vdd)
    vsw = {}
    for side in ("lo", "hi"):
        vg, cur = iv_sweep(lib, pd["device"], pd["w_um"], pd["l_um"], [vdd] * len(check_idx),
                           [mm[f"pd_{side}"][i] for i in check_idx], sw["vg_start"], vg_stop, 0.0005, temp=temp)
        vsw[side] = np.array([switching_voltage(vg, cur[j], i_sw) for j in range(len(check_idx))])
    # chains: pull-downs at V_DS = 0.75 VDD, inverter transfer
    v_mid = V_MID_OVER_VDD * vdd
    pd_ln = {}
    for side in ("lo", "hi"):
        pd_vg, cur = iv_sweep(lib, pd["device"], pd["w_um"], pd["l_um"], [v_mid] * (n + 1), mm[f"pd_{side}"], 0.0,
                              vdd, 0.0005, temp=temp)
        pd_ln[side] = np.log(np.maximum(cur, 1e-30))
    vsw_nom = float(pools["L6T"].v_sp[0])
    ln_ref = float(np.interp(vsw_nom, pd_vg, pd_ln["lo"][0]))
    isw = {"vg_start": 0.0, "vg_stop": vdd, "vg_step": sw["inverter_step"]}
    y, zu = transfer(lib, inv, mm["un"], mm["up"], vdd, isw, temp=temp)
    v_y = pools["UINV"].v_sp
    r1 = {"instances": list(check_idx),
          "L6T": float(np.max(np.abs(vsw["lo"] - pools["L6T"].v_sp[check_idx]))),
          "UINV": float(np.max(np.abs(np.array([input_at_output(y, zu[i], vsw["hi"][j])
                                                for j, i in enumerate(check_idx)]) - v_y[check_idx])))}
    r1["pass"] = bool(r1["L6T"] <= R1R_TOL_V and r1["UINV"] <= R1R_TOL_V)
    rel = np.vstack([np.interp(v_y[i] + E4.REL_GRID, y, zu[i]) for i in range(n + 1)]).astype(np.float32)

    def dln(ln):
        return np.vstack([np.interp(E4.PD_GRID_C, pd_vg, ln[i]) - np.interp(E4.PD_GRID_C, pd_vg, ln[0])
                          for i in range(n + 1)]).astype(np.float32)

    base = {"pd_vg": pd_vg, "pd_ln_nom": pd_ln["lo"][0], "pd_vg_c": E4.PD_GRID_C, "ln_ref": ln_ref}
    inst = E4.Instrument()
    inst.vsw_nom = vsw_nom
    for t in TYPES:
        inst.pools[(DESIGN, t)] = pools[t]
    inst.chains["L6T"] = Chain(kind="L6T", v_sp=pools["L6T"].v_sp, pd_dln=dln(pd_ln["lo"]), **base)
    inst.chains["UINV"] = Chain(kind="UINV", v_sp=v_y, pd_dln=dln(pd_ln["hi"]), rel_grid=E4.REL_GRID, t_first=rel,
                                **base)
    sf = cfg4["surface"]
    vds = np.round(np.arange(sf["vds_start"], sf["vds_stop"] + 1e-9, sf["vds_step"]), 6)
    vgs, curs = iv_sweep(lib, c["divider_device"], w, l, list(vds), [None] * vds.size, sw["vg_start"], vg_stop,
                         sf["vg_step"], temp=temp)
    inst.surfaces[DESIGN] = Surface(vgs, vds, np.log(np.maximum(curs, 1e-30)).astype(np.float32).astype(float))
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.stem + ".tmp.npz")
    inst.save(tmp)
    os.replace(tmp, out)
    # storage of the chains (C6 of E4): the weights from the stored pull-down curves against the raw sweeps, for
    # every instance, at gate voltages from V_sw - 0.25 V to V_sw + 0.05 V
    sel = (pd_vg >= vsw_nom - 0.25) & (pd_vg <= vsw_nom + 0.05)
    idx_all = np.repeat(np.arange(n + 1), int(sel.sum()))
    gate_all = np.tile(pd_vg[sel], n + 1)
    r1["chain_storage_ln_w"] = float(max(
        np.max(np.abs(np.log(inst.chains[t].w(idx_all, gate_all)) - (pd_ln[side][:, sel].ravel() - ln_ref)))
        for t, side in (("L6T", "lo"), ("UINV", "hi"))))
    r1["pass"] = bool(r1["pass"] and r1["chain_storage_ln_w"] <= CHAIN_TOL_LN_W)
    # the pools read back from the instrument must be the stored pools, value for value
    back = E4.Instrument.load(out)
    r1["pools_equal"] = bool(all(
        np.array_equal(getattr(back.pools[(DESIGN, t)], f), getattr(pools[t], f)) for t in TYPES
        for f in ("v_sp", "vg_c", "dln"))
        and all(np.array_equal(getattr(back.pools[(DESIGN, t)].nominal, f), getattr(pools[t].nominal, f))
                for t in TYPES for f in ("vg", "ln_i")))
    r1["pass"] = bool(r1["pass"] and r1["pools_equal"])
    return {"hw": list(hw), "tag": tag, "n": n, "vdd": vdd, "v_mid": v_mid, "vsw_nom": vsw_nom,
            "vy_nom": float(v_y[0]), "pool": str(pool_path), "R1r": r1, "elapsed_s": round(time.time() - t0, 1)}


def instrument_name(hw: tuple, tag: str) -> str:
    return f"{N.hw_name(hw)}@{tag}"


def instrument_job(job: dict) -> dict:
    """One instrument into <out>/instruments; skipped if its record exists. The record holds the hashes of the pool, of
    the instrument and of this file."""
    hw, tag, pool = tuple(job["hw"]), job["tag"], Path(job["pool"])
    out = Path(job["out"]) / "instruments" / f"{instrument_name(hw, tag)}.npz"
    summ = out.with_suffix(".json")
    if summ.exists():
        return dict(json.loads(summ.read_text()), skipped=True)
    res = build_instrument(hw, tag, pool, N_INSTANCES, out, CHECK_INSTANCES)
    res.update({"pool": str(pool.resolve().relative_to(ROOT)), "sha256_pool": sha256_file(pool),
                "sha256": sha256_file(out), "sha256_builder": SHA_BUILDER})
    tmp = summ.with_suffix(".tmp")
    write_json(tmp, s4.clean(res), indent=1)
    os.replace(tmp, summ)
    return res


def pool_job(job: dict) -> dict:
    """One pool into <out>/pools with the S4q pool job (2000 instances; skipped if its record exists)."""
    return Q.pool_job({"run": str(job["out"]), "tag": job["tag"], "hw": list(job["hw"]), "n": N_INSTANCES})


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="what", required=True)
    for what in ("pool", "instrument"):
        a = sub.add_parser(what)
        a.add_argument("--out", required=True)
        a.add_argument("--hw", nargs=4, required=True, metavar=("K", "INV", "W", "L"))
        a.add_argument("--tag", required=True)
        if what == "instrument":
            a.add_argument("--pool", required=True)
    args = ap.parse_args()
    hw = (float(args.hw[0]), args.hw[1], float(args.hw[2]), float(args.hw[3]))
    job = {"out": str((ROOT / args.out).resolve()), "hw": list(hw), "tag": args.tag}
    if args.what == "pool":
        res = pool_job(job)
    else:
        res = instrument_job(dict(job, pool=str((ROOT / args.pool).resolve())))
    print(json.dumps({k: res[k] for k in ("hw", "tag", "R1q" if args.what == "pool" else "R1r", "elapsed_s")}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
