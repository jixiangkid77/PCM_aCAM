"""S5u check R8u: the S5i independent check on an S5u run, read with the starting exclusions.

The reading is that of S5p (experiments/S5p_independent/s5p_pool_check.py, unchanged). Only the plan from which it
takes the starting run is that of S5u: an S5u run starts from the exclusions of the final S5n run.

    python3 experiments/S5u_independent/s5u_pool_check.py --run results/S5u_each_<stamp> [--anchors 12]

It writes <run>/independent_check.json and <run>/independent_check_stdout.txt (the S5i check) and
<run>/independent_check_r8p.json (the reading, under the name and with the wording of the S5p script); exit code 0 if
the check passes.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "S5p_independent"))

import s5p_pool_check as C  # noqa: E402

C.PLAN = ROOT / "experiments" / "S5u_config.json"

if __name__ == "__main__":
    sys.exit(C.main())
