"""Device-pool check of the smallest co-design cell of the explored finer grid for the failing group (scratch, post
hoc): 2000-instance pools (S4q pool_job) at the cell's binding C pair and the S4r evaluation (S4q computation).

Usage: python3 -B explore_confirm.py <src_root> <out_dir> <ks> <tagP> <tagR> <limit_lsb> <explore_dir>
"""
import json
import sys
from pathlib import Path

src = Path(sys.argv[1])
sys.path.insert(0, str(src / "experiments"))
import S4q_noniso as Q  # noqa: E402
import S4r_nlconfirm as R  # noqa: E402

out = Path(sys.argv[2])
ks, tp, tr, lim = sys.argv[3], sys.argv[4], sys.argv[5], float(sys.argv[6])
exp = Path(sys.argv[7])
(out / "pools").mkdir(parents=True, exist_ok=True)
(out / "confirm").mkdir(parents=True, exist_ok=True)
fam, node, d, k, inv, w, l = Q.parse_ks(ks)
hw = [k, inv, w, l]
jobs = [{"run": str(out), "hw": hw, "tag": tg, "n": 2000} for tg in (tp, tr)]
Q.run_pool(Q.pool_job, jobs, 2, lambda r_: print("pool", r_["tag"], r_["R1q"], r_["elapsed_s"], flush=True))
res = R.confirm_cell({"run": str(out), "qrun": str(R.qrun_of(R.load_cfg())), "scenario": "C", "ks": ks,
                      "pair": [tp, tr], "roles": [{"group": "W14|nonlinear|0.2", "designer": "M"}], "n": 2000,
                      "round": "post hoc"})
rec = {}
for p in sorted(exp.glob("pass1_w1*.json")):
    rec.update(json.loads(p.read_text())["rec"])
mod = rec[ks]["pairs"][f"{tp}>{tr}"]
s_ = res["system"]["W14"]
b95 = s_["bootstrap95"]["e_sys"]
summary = {"ks": ks, "pair": [tp, tr], "limit": lim, "e_sys": s_["e_sys"], "e_sys_over_limit": s_["e_sys"] / lim,
           "boot95_over_limit": [b95[0] / lim, b95[1] / lim],
           "model": {"L6T": mod["e14_L6T"], "UINV": mod["e14_UINV"]},
           "system": {"L6T": s_["enc"]["L6T"], "UINV": s_["enc"]["UINV"]},
           "model_over_system": {b: mod[f"e14_{b}"] / s_["enc"][b] for b in ("L6T", "UINV")}}
(out / "confirm_summary.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
