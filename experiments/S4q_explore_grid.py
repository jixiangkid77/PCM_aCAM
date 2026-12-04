"""Design-model exploration (scratch, post hoc, not part of S4q): a finer co-design grid around the cell of the
failing group (C, W14, nonlinear read, 0.2 LSB). Same S4q code paths (iso_values, pair_values, energy_job).

Rows: co-design (equal dividers), input remap, D = 0.15 V, pull-down k in {3, 4, 6, 8}, inverters INV_Sn2, INV_Sn4,
INV_Sn8, INV_Sx2, divider W in 0.84-1.68 um (9 values) and L in 1.5-3.5 um (5 values), footprint up to the area of
the frozen co-design cell (19.719 um^2). Scenario C only (27 C programming, read at -40, 27 and 85 C): a row is
dropped at the first combo where its 27 C error, its C error or its 27 C top-level clipping exceeds the 0.2 LSB
co-design limit (0.2 LSB, guard 1.00) or cutoff (6 %); the combos are visited in the order where the D = 0.15 V
rows of the frozen grid bind (sf and ff, hot read).

pass1: python3 -B explore_grid.py <src_root> <out_dir> pass1 <workers>
pass2: python3 -B explore_grid.py <src_root> <out_dir> pass2 <workers>   (worst-case energy of the survivors)
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

src = Path(sys.argv[1])
sys.path.insert(0, str(src / "experiments"))
import S4q_noniso as S  # noqa: E402

OUT = Path(sys.argv[2])
MODE = sys.argv[3]
WORKERS = int(sys.argv[4])

K_SET = [3.0, 4.0, 6.0, 8.0]
INV_SET = ["INV_Sn2", "INV_Sn4", "INV_Sn8", "INV_Sx2"]
W_SET = [0.84, 0.95, 1.05, 1.16, 1.26, 1.37, 1.47, 1.58, 1.68]
L_SET = [1.5, 2.0, 2.5, 3.0, 3.5]
AREA_MAX = 19.7195
LIMIT = 0.2
CUT_M = 0.06
ORDER = ["sf@1.98", "sf@1.62", "sf@1.8", "ff@1.62", "ff@1.98", "ff@1.8", "tt@1.62", "tt@1.98", "tt@1.8",
         "fs@1.98", "fs@1.62", "fs@1.8", "ss@1.98", "ss@1.62", "ss@1.8"]
INV_DEV = {"INV_Sn2": [(2.0 * 2 ** 0.5, 0.15 * 2 ** 0.5), (0.42, 4.0)], "INV_Sn4": [(4.0, 0.3), (0.42, 4.0)],
           "INV_Sn8": [(2.0 * 8 ** 0.5, 0.15 * 8 ** 0.5), (0.42, 4.0)],
           "INV_Sx2": [(2.0 * 2 ** 0.5, 0.15 * 2 ** 0.5), (0.42 * 2 ** 0.5, 4.0 * 2 ** 0.5)]}


def footprint(k, inv, w, l):
    fp = lambda w_, l_: (l_ + 0.58) * (w_ + 0.26)  # noqa: E731
    pd = fp(0.42 * k ** 0.5, 0.15 * k ** 0.5)
    return 2 * fp(w, l) + 2 * pd + sum(fp(*d) for d in INV_DEV[inv])


def rows():
    out = []
    for k in K_SET:
        for inv in INV_SET:
            for w in W_SET:
                for l in L_SET:
                    if footprint(k, inv, w, l) <= AREA_MAX:
                        out.append(("M", "dac_remap", 0.15, k, inv, w, l))
    return out


def worker(arg):
    wid, keys = arg[0], arg[1]
    cfg, jcfg, cfg4, e3b, p0cfg, gcfg, hcfg = S.load_all()
    grid = S.J.nl_grid(jcfg)
    alive = list(range(len(keys)))
    rec = {S.ks_of(k): {"iso": {}, "pairs": {}, "dropped": None} for k in keys}
    start = 0
    if len(arg) > 2:                               # resume: earlier records, first combo still to do
        rec, start = arg[2], arg[3]
        alive = [j for j, k in enumerate(keys) if rec[S.ks_of(k)]["dropped"] is None]
    t0 = time.time()
    for cb in ORDER[start:]:
        corner, vdd = cb.split("@")
        vdd = float(vdd)
        tags = {t: S.tag_of(corner, t, vdd) for t in S.TEMPS}
        models = {t: S.J.model_at(jcfg, cfg4, e3b, p0cfg, S._nolog, tags[t]) for t in S.TEMPS}
        a = models[27].a["1y"]
        keep = []
        for j in alive:
            key, ks = keys[j], S.ks_of(keys[j])
            r = S.iso_values(models[27], None, key, grid)
            if r is None:
                rec[ks]["dropped"] = f"{cb} infeasible at 27 C"
                continue
            rec[ks]["iso"][tags[27]] = r[0]
            if r[0]["e14"] > LIMIT or r[0]["c14"] > CUT_M:
                rec[ks]["dropped"] = f"{cb} 27 C error {r[0]['e14'] / LIMIT:.4f} clip {r[0]['c14']:.4f}"
                continue
            bad = None
            for t in (-40, 85):
                r = S.iso_values(models[t], None, key, grid)
                if r is None:
                    bad = f"{cb} infeasible at {t} C"
                    break
                rec[ks]["iso"][tags[t]] = r[0]
                p = S.pair_values(models[27], models[t], key, a, grid)[0]
                rec[ks]["pairs"][f"{tags[27]}>{tags[t]}"] = p
                if p["e14"] > LIMIT:
                    bad = f"{cb} C error 27>{t} {p['e14'] / LIMIT:.4f}"
                    break
            if bad:
                rec[ks]["dropped"] = bad
                continue
            keep.append(j)
        alive = keep
        print(f"worker {wid}: {cb} done, {len(alive)} of {len(keys)} rows alive ({time.time() - t0:.0f} s)", flush=True)
        (OUT / f"pass1_w{wid}.json").write_text(json.dumps(S.s4.clean({"done": cb, "rec": rec}), default=str))
    return wid


def pass1():
    keys = rows()
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"{len(keys)} rows", flush=True)
    parts = [(w, keys[w::WORKERS]) for w in range(WORKERS)]
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for f in as_completed([ex.submit(worker, p) for p in parts]):
            print(f"worker {f.result()} finished", flush=True)


def resume():
    """Continue pass 1 from the saved records, keeping only the rows still alive with a footprint up to
    AREA_RESUME um^2; their records move to two new worker files."""
    area_cap = float(sys.argv[5])
    rec = {}
    done = set()
    for p in sorted(OUT.glob("pass1_w*.json")):
        d = json.loads(p.read_text())
        rec.update(d["rec"])
        done.add(d["done"])
    assert len(done) == 1
    start = ORDER.index(done.pop()) + 1
    keys = []
    for ks, r in rec.items():
        if r["dropped"] is None:
            a = next(iter(r["iso"].values()))["area_um2"]
            if a <= area_cap:
                keys.append(S.parse_ks(ks))
            else:
                r["dropped"] = f"resume: footprint {a:.3f} above {area_cap}"
    (OUT / "pass1_before_resume.json").write_text(json.dumps({"rec": rec}))
    for p in OUT.glob("pass1_w*.json"):
        p.rename(p.with_suffix(".pre_resume"))
    print(f"resume at {ORDER[start]} with {len(keys)} rows", flush=True)
    parts = []
    for w in range(WORKERS):
        ks_w = keys[w::WORKERS]
        parts.append((w + 10, ks_w, {S.ks_of(k): rec[S.ks_of(k)] for k in ks_w}, start))
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for f in as_completed([ex.submit(worker, p) for p in parts]):
            print(f"worker {f.result()} finished", flush=True)


def energy_one(arg):
    ks, recs = arg
    return S.energy_job({"ks": ks, "recs": recs})


def pass2():
    rec = {}
    for p in sorted(OUT.glob("pass1_w*.json")):
        rec.update(json.loads(p.read_text())["rec"])
    surv = [ks for ks, r in rec.items() if r["dropped"] is None and len(r["iso"]) == 45]
    if len(sys.argv) > 5:                          # only rows with a footprint up to this value
        surv = [ks for ks in surv if next(iter(rec[ks]["iso"].values()))["area_um2"] <= float(sys.argv[5])]
    jobs = []
    for ks in surv:
        fam, node, d, k, inv, w, l = S.parse_ks(ks)
        recs = {tg: {"inv": inv, "k": k, "w": w, "l": l, "d_v": d, "node": node,
                     "energy_fJ": v["energy_fJ"], "v_sp_UINV": v["v_sp_UINV"]} for tg, v in rec[ks]["iso"].items()}
        jobs.append((ks, recs))
    print(f"{len(jobs)} survivors", flush=True)
    res = {}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for f in as_completed([ex.submit(energy_one, j) for j in jobs]):
            r = f.result()
            res[r["ks"]] = r["e2"]
            print(f"energy {len(res)}/{len(jobs)} ({time.time() - t0:.0f} s)", flush=True)
    (OUT / "energies.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"pass1": pass1, "pass2": pass2, "resume": resume}[MODE]()
