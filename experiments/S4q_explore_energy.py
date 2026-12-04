"""Worst-case energies of the explored rows that meet the C error limit and the clipping cutoff (scratch, post hoc).

E' is the largest energy over the 45 points, so a row whose energy at one point already exceeds the cap cannot meet
it: the energy is first computed at ff85_v198 (where the S4q energies bind) and at all 45 points only for the rows
below the cap there.

Usage: python3 -B explore_energy.py <src_root> <explore_dir> <cap_fJ> <workers>
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

src = Path(sys.argv[1])
sys.path.insert(0, str(src / "experiments"))
import S4q_noniso as S  # noqa: E402

d = Path(sys.argv[2])
CAP = float(sys.argv[3])
WORKERS = int(sys.argv[4])
LIMIT, CUT = 0.2, 0.06
FIRST = "ff85_v198"


def energy_one(arg):
    ks, recs = arg
    return S.energy_job({"ks": ks, "recs": recs})


def recs_of(r, ks, tags):
    fam, node, dv, k, inv, w, l = S.parse_ks(ks)
    return {tg: {"inv": inv, "k": k, "w": w, "l": l, "d_v": dv, "node": node, "energy_fJ": r["iso"][tg]["energy_fJ"],
                 "v_sp_UINV": r["iso"][tg]["v_sp_UINV"]} for tg in tags}


def run(jobs):
    res = {}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for f in as_completed([ex.submit(energy_one, j) for j in jobs]):
            r = f.result()
            res[r["ks"]] = r["e2"]
            if len(res) % 10 == 0:
                print(f"  {len(res)}/{len(jobs)} ({time.time() - t0:.0f} s)", flush=True)
    return res


def main():
    rec = {}
    for p in sorted(d.glob("pass1_w*.json")):
        rec.update(json.loads(p.read_text())["rec"])
    cand = []
    for ks, r in rec.items():
        if r["dropped"] is not None or len(r["iso"]) != 45:
            continue
        iso27 = [v for t, v in r["iso"].items() if t.split("_")[0].endswith("27")]
        e_c = max([v["e14"] for v in r["pairs"].values()] + [v["e14"] for v in iso27])
        clip = max(v["c14"] for v in iso27)
        if e_c <= LIMIT and clip <= CUT:
            cand.append(ks)
    print(f"{len(cand)} rows meet the C error limit and the cutoff", flush=True)
    first = run([(ks, recs_of(rec[ks], ks, [FIRST])) for ks in cand])
    below = [ks for ks in cand if first[ks][FIRST] <= CAP]
    print(f"{len(below)} rows at or below the cap at {FIRST}", flush=True)
    full = run([(ks, recs_of(rec[ks], ks, list(rec[ks]["iso"]))) for ks in below])
    (d / "energies.json").write_text(json.dumps(full, indent=1))
    (d / "energies_first_point.json").write_text(json.dumps(first, indent=1))


if __name__ == "__main__":
    main()
