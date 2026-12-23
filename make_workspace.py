"""Build the workspace: the folder layout in which the scripts run and which the records name.

The repository groups experiments/, results/, logs/ and figures/ by stage and step, for example
results/4_post_layout/S5r_row_leakage/S5r_20261217_0952. The scripts, the plans and the stored records name the same
files without the two grouping folders (results/S5r_20261217_0952), and the records hold their SHA-256, so the files
are kept as they ran. This script links every file under that shorter path into workspace/, without a second copy on
the disk (it copies where the file system has no hard links). Run the commands of the README in that folder.

    python make_workspace.py                 # builds workspace/, or adds what is missing in it
    python make_workspace.py --update        # also replaces files that differ from the repository
    python make_workspace.py --out <folder>  # another place

New runs are written into the workspace; nothing in the repository is changed by building it.
"""
from __future__ import annotations

import argparse
import filecmp
import os
import re
import shutil
import sys
from pathlib import Path
from typing import Iterator, Tuple

ROOT = Path(__file__).resolve().parent
GROUPED = ("experiments", "results", "logs", "figures")
SKIP = {".git", "__pycache__", "docs", "paper", "workspace"}
STAGE = re.compile(r"^\d+_")


def pairs(out: Path) -> Iterator[Tuple[Path, Path]]:
    """(file in the repository, its path in the workspace)."""
    for folder, dirs, files in os.walk(ROOT):
        here = Path(folder)
        dirs[:] = sorted(d for d in dirs if d not in SKIP and (here / d) != out)
        for name in sorted(files):
            rel = (here / name).relative_to(ROOT)
            part = rel.parts
            if part[0] in GROUPED and len(part) > 1 and STAGE.match(part[1]):
                if len(part) < 5 and part[-1] == "README.md":
                    continue                                            # index of a stage
                rel = Path(part[0], *part[3:])
            yield here / name, rel


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default="workspace")
    ap.add_argument("--update", action="store_true", help="replace files that differ from the repository")
    a = ap.parse_args()
    out = (ROOT / a.out).resolve()
    seen, new, copied, same, differ = {}, 0, 0, 0, []
    for src, rel in pairs(out):
        if rel in seen:
            print(f"two files for {rel}: {seen[rel]} and {src}", file=sys.stderr)
            return 1
        seen[rel] = src
        dst = out / rel
        if dst.exists():
            if os.path.samefile(src, dst) or filecmp.cmp(src, dst, shallow=False):
                same += 1
                continue
            differ.append(str(rel))
            if not a.update:
                continue
            dst.unlink()
        dst.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.link(src, dst)
        except OSError:
            shutil.copy2(src, dst)
            copied += 1
        new += 1
    print(f"{out}: {len(seen)} files, {new} added ({copied} as copies), {same} already there")
    if differ:
        print(f"{len(differ)} files differ from the repository, {'replaced' if a.update else 'left as they are'}:")
        print("\n".join(f"  {d}" for d in differ[:20]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
