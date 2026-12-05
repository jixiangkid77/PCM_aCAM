"""The sky130A technology file of magic used for the layouts.

Source: open_pdks (https://github.com/RTimothyEdwards/open_pdks), file sky130/magic/sky130.tech at commit c9b68fa
(2020-12-30), the newest revision that the magic of the Ubuntu 24.04 package (8.3.105) accepts (the next revision,
26ab496 of 2021-01-03, asks for magic 8.3.107). The file has conditional blocks; they are resolved here for sky130A
(TECHNAME=sky130A, REVISION=1.0.98, METAL5, MIM, REDISTRIBUTION). The source is read as text: nothing of open_pdks
is executed. The result is stored in third_party/sky130A_magic_tech_c9b68fa/ with a manifest.

    python3 -m pcm_acam.sky130_layout.tech OPEN_PDKS_CHECKOUT OUT_FILE
"""
import hashlib
import re
import subprocess
import sys

COMMIT = "c9b68faba3e95462bb1da035cbb01de957f9cb5b"
SOURCE_PATH = "sky130/magic/sky130.tech"
DEFINES = ("TECHNAME=sky130A", "REVISION=1.0.98", "METAL5", "MIM", "REDISTRIBUTION")


def resolve(text: str, defines=DEFINES) -> str:
    """Resolve #ifdef/#ifndef/#else/#endif/#define/#undef and substitute TECHNAME and REVISION. Every other line that
    starts with '#' is a comment of the technology format and is kept."""
    macros = {}
    for d in defines:
        name, _, value = d.partition("=")
        macros[name] = value
    out, stack = [], []           # stack of (parent_active, this_branch_taken)
    active = True
    directive = re.compile(r"^#(ifdef|ifndef|else|endif|define|undef)\b\s*(.*)$")
    for line in text.splitlines(keepends=True):
        m = directive.match(line)
        if m:
            kind, arg = m.group(1), m.group(2).strip().strip("()").strip()
            if kind in ("ifdef", "ifndef"):
                cond = (arg in macros) if kind == "ifdef" else (arg not in macros)
                stack.append((active, cond))
                active = active and cond
            elif kind == "else":
                parent, cond = stack[-1]
                active = parent and not cond
            elif kind == "endif":
                parent, _ = stack.pop()
                active = parent
            elif active and kind == "define":
                name, _, value = arg.partition(" ")
                macros[name] = value.strip()
            elif active and kind == "undef":
                macros.pop(arg, None)
            continue
        if not active:
            continue
        for name in ("TECHNAME", "REVISION"):
            if name in macros:
                line = re.sub(rf"\b{name}\b", macros[name], line)
        out.append(line)
    if stack:
        raise ValueError(f"unbalanced conditionals: {len(stack)} open")
    return "".join(out)


def make(checkout: str, out_file: str) -> dict:
    """Read the source file at COMMIT from a git checkout of open_pdks and write the resolved file."""
    src = subprocess.run(["git", "-C", checkout, "show", f"{COMMIT}:{SOURCE_PATH}"], capture_output=True,
                         check=True).stdout
    text = resolve(src.decode("utf-8"))
    with open(out_file, "w", encoding="utf-8") as f:
        f.write(text)
    return {"source_sha256": hashlib.sha256(src).hexdigest(),
            "output_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest()}


if __name__ == "__main__":
    print(make(sys.argv[1], sys.argv[2]))
