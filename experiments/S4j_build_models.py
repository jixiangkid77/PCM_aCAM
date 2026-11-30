"""Build the model subset of S4j: nfet_01v8, nfet_01v8_lvt and pfet_01v8 at the five corners tt, ss, ff, sf, fs,
with pcm_acam.sky130_models (same SkyWater commit and mismatch patch as all earlier subsets). The builder knows the
names of the correlated corners only, so the two skewed corners are named here.

    python experiments/S4j_build_models.py <fd_pr checkout> third_party/sky130_fd_pr_subset_skew
"""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pcm_acam import sky130_models as sm  # noqa: E402

sm.CORNER_NAMES.update({"sf": "slow nMOS, fast pMOS", "fs": "fast nMOS, slow pMOS"})

if __name__ == "__main__":
    m = sm.build(Path(sys.argv[1]), Path(sys.argv[2]), ("tt", "ss", "ff", "sf", "fs"),
                 ("nfet_01v8", "nfet_01v8_lvt", "pfet_01v8"))
    print(json.dumps(m["patch_counts"], indent=1))
