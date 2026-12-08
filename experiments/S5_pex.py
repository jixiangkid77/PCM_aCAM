"""Parasitic extraction of the drawn 6T2M cells (S4s, S4x) with magic, and a SPICE subcircuit for ngspice.

Extraction: magic, technology file of S4s, style ngspice(orig), all coupling and substrate capacitances (no
threshold); no wire resistance (the largest extracted wire resistance of a test cell was below 0.5 kOhm, against
PCM resistances of at least 44 kOhm; check R5a of S5a). Source and drain areas and perimeters are taken from the
diffusion area and perimeter of each net in the .ext file, shared between the transistor terminals on that net in
proportion to their widths (magic writes no ad/as for these devices).

The subcircuit has the ports  DL ML VGND VPWR VPB VNB X Y Z SLLO SLHI ; Z is the inverter output (gate of the upper
pull-down), which the layout keeps internal. The body of every nMOS is VNB and of every pMOS VPB (the cell has no
taps; the array taps tie them).
"""
from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[1]
PORTS = ["DL", "ML", "VGND", "VPWR", "VPB", "VNB", "X", "Y", "Z", "SLLO", "SLHI"]
UNIT_UM = 0.005                       # magic internal unit after "scalegrid 1 2" (5 nm)
CLASS_NDIFF, CLASS_PDIFF = 4, 5       # resist classes of ndiff and pdiff in the sky130A technology file
PEX_SCRIPT = """drc off
snap internal
scalegrid 1 2
load {name}
select top cell
extract style ngspice(orig)
extract all
ext2spice default
ext2spice format ngspice
ext2spice cthresh 0
ext2spice -o {name}_pex.spice
quit -noprompt
"""
MODEL_OF = {"sky130_fd_pr__nfet_01v8": "nfet_01v8", "sky130_fd_pr__nfet_01v8_lvt": "nfet_01v8_lvt",
            "sky130_fd_pr__pfet_01v8": "pfet_01v8"}


def magic_version() -> str:
    return subprocess.run(["magic", "--version"], capture_output=True, text=True).stdout.strip()


def extract(mag: Path, tech: Path, workdir: Path) -> dict:
    """Run the extraction of one cell (its .mag copied into workdir) and parse the result."""
    workdir.mkdir(parents=True, exist_ok=True)
    name = mag.stem
    shutil.copy(mag, workdir / mag.name)
    (workdir / "pex.tcl").write_text(PEX_SCRIPT.format(name=name))
    p = subprocess.run(["magic", "-dnull", "-noconsole", "-T", str(Path(tech).resolve()), "pex.tcl"], cwd=workdir,
                       capture_output=True, text=True, timeout=600)
    log = p.stdout + p.stderr
    (workdir / "pex.log").write_text(log)
    if 'Extraction style is now "ngspice(orig)"' not in log or "Failed to load technology" in log:
        raise RuntimeError(f"extraction of {name}: technology or style not loaded")
    sp, ext = workdir / f"{name}_pex.spice", workdir / f"{name}.ext"
    if not sp.exists() or not ext.exists():
        raise RuntimeError(f"extraction of {name} failed")
    return parse(sp.read_text(), ext.read_text(), name)


PEX_R_SCRIPT = """drc off
snap internal
scalegrid 1 2
load {name}
select top cell
extract style ngspice(orig)
extract do resistance
extract all
ext2sim labels on
ext2sim
extresist tolerance 0
extresist all
ext2spice default
ext2spice format ngspice
ext2spice cthresh 0
ext2spice extresist on
ext2spice -o {name}_r.spice
quit -noprompt
"""


def extract_r(mag: Path, tech: Path, workdir: Path) -> dict:
    """Wire resistances of one cell (magic extresist, tolerance 0): count and largest value (ohm)."""
    workdir.mkdir(parents=True, exist_ok=True)
    name = mag.stem
    shutil.copy(mag, workdir / mag.name)
    (workdir / "pex_r.tcl").write_text(PEX_R_SCRIPT.format(name=name))
    p = subprocess.run(["magic", "-dnull", "-noconsole", "-T", str(Path(tech).resolve()), "pex_r.tcl"], cwd=workdir,
                       capture_output=True, text=True, timeout=600)
    log = p.stdout + p.stderr
    (workdir / "pex_r.log").write_text(log)
    if 'Extraction style is now "ngspice(orig)"' not in log or "Failed to load technology" in log:
        raise RuntimeError(f"resistance extraction of {name}: technology or style not loaded")
    rs = []
    for line in (workdir / f"{name}_r.spice").read_text().splitlines():
        t = line.split()
        if t and t[0].startswith("R"):
            rs.append(float(t[3]))
    if not rs:
        raise RuntimeError(f"resistance extraction of {name}: no resistors")
    return {"n_r": len(rs), "r_max_ohm": max(rs), "r_sum_ohm": sum(rs)}


def parse(spice: str, ext: str, name: str) -> dict:
    devs, caps = [], []
    for line in spice.splitlines():
        t = line.split()
        if not t:
            continue
        if t[0].startswith("M"):
            kv = dict(x.split("=") for x in t[6:])
            devs.append({"d": t[1], "g": t[2], "s": t[3], "b": t[4], "model": MODEL_OF[t[5]],
                         "w": float(kv["w"]) * UNIT_UM, "l": float(kv["l"]) * UNIT_UM})
        elif t[0].startswith("C"):
            v = t[3]
            assert v.endswith("fF"), line
            caps.append((t[1], t[2], float(v[:-2]) * 1e-15))
    diff = {}
    for line in ext.splitlines():
        if line.startswith("node "):
            m = re.match(r'node "([^"]+)" \S+ \S+ \S+ \S+ \S+ (.*)', line)
            vals = [int(x) for x in m.group(2).split()]
            pairs = list(zip(vals[0::2], vals[1::2]))
            diff[m.group(1)] = {"n": pairs[CLASS_NDIFF], "p": pairs[CLASS_PDIFF]}
    # share each net's diffusion between the terminals on it, in proportion to the widths
    for kind in ("n", "p"):
        users: Dict[str, List[tuple]] = {}
        for k, d in enumerate(devs):
            if (d["model"].startswith("pfet")) != (kind == "p"):
                continue
            for term in ("d", "s"):
                users.setdefault(d[term], []).append((k, term))
        for net, us in users.items():
            a, per = diff.get(net, {}).get(kind, (0, 0))
            wsum = sum(devs[k]["w"] for k, _ in us)
            for k, term in us:
                f = devs[k]["w"] / wsum
                devs[k]["a" + term] = a * UNIT_UM ** 2 * f
                devs[k]["p" + term] = per * UNIT_UM * f
    roles = assign_roles(devs)
    return {"name": name, "devices": devs, "caps": caps, "roles": roles, "z_net": roles["z_net"],
            "diff_raw": diff}


def assign_roles(devs: List[dict]) -> dict:
    """Divider X / Y (gate DL), lower pull-down (lvt, gate X), upper pull-down (lvt, other gate = Z),
    inverter nMOS / pMOS (gate Y)."""
    r = {"div_x": [], "div_y": [], "pd_lo": [], "pd_up": [], "inv_n": [], "inv_p": []}
    z_nets = set()
    for k, d in enumerate(devs):
        if d["model"] == "nfet_01v8" and d["g"] == "DL":
            r["div_x" if "X" in (d["d"], d["s"]) else "div_y"].append(k)
        elif d["model"] == "nfet_01v8_lvt":
            if d["g"] == "X":
                r["pd_lo"].append(k)
            else:
                r["pd_up"].append(k)
                z_nets.add(d["g"])
        elif d["model"] == "pfet_01v8":
            r["inv_p"].append(k)
        elif d["model"] == "nfet_01v8" and d["g"] == "Y":
            r["inv_n"].append(k)
    assert len(z_nets) == 1 and all(r[k] for k in r), (r, z_nets)
    r["z_net"] = z_nets.pop()
    return r


def subckt(p: dict, subname: str) -> str:
    """ngspice subcircuit with the ports PORTS; internal nets renamed n_<k>."""
    ren = {p["z_net"]: "Z"}
    internal = {}

    def net(n):
        if n in ren:
            return ren[n]
        if n in PORTS:
            return n
        if n not in internal:
            internal[n] = f"n_{len(internal)}"
        return internal[n]
    lines = [f".subckt {subname} " + " ".join(PORTS)]
    for k, d in enumerate(p["devices"]):
        b = "VPB" if d["model"].startswith("pfet") else "VNB"
        lines.append(f"x{k} {net(d['d'])} {net(d['g'])} {net(d['s'])} {b} sky130_fd_pr__{d['model']} "
                     f"w={d['w']:.6g} l={d['l']:.6g} ad={d.get('ad', 0):.6g} as={d.get('as', 0):.6g} "
                     f"pd={d.get('pd', 0):.6g} ps={d.get('ps', 0):.6g}")
    for k, (a, b, c) in enumerate(p["caps"]):
        na, nb = net(a), net(b)
        if na != nb:
            lines.append(f"c{k} {na} {nb} {c:.6g}")
    lines.append(".ends")
    return "\n".join(lines) + "\n"


MM_KEYS = ("vth0", "toxe", "voff", "nfactor")
ROLES = ("div_x", "div_y", "pd_lo", "pd_up", "inv_n", "inv_p")


def subckt_mm(p: dict, subname: str) -> str:
    """As subckt, with one standard-normal mismatch draw per role and parameter as subcircuit parameters
    (m_<role>_<key>, default 0). Every finger of a role gets the draw divided by sqrt(fingers), so that the PDK's
    slope / sqrt(l w) scaling gives the threshold shift of the merged device (fingers fully correlated)."""
    base = subckt(p, subname).splitlines()
    role_of = {k: r for r in ROLES for k in p["roles"][r]}
    nf = {r: len(p["roles"][r]) for r in ROLES}
    params = " ".join(f"m_{r}_{k}=0" for r in ROLES for k in MM_KEYS)
    out = [base[0] + " params: " + params]
    for line in base[1:]:
        if line.startswith("x"):
            k = int(line.split()[0][1:])
            r = role_of[k]
            line += " " + " ".join(f"mm_{q}={{m_{r}_{q}/{nf[r] ** 0.5:.12g}}}" for q in MM_KEYS)
        out.append(line)
    return "\n".join(out) + "\n"


def device_sizes(p: dict) -> dict:
    """Drawn sizes per role (um): total width over fingers and the length."""
    out = {}
    for role in ("div_x", "div_y", "pd_lo", "pd_up", "inv_n", "inv_p"):
        ds = [p["devices"][k] for k in p["roles"][role]]
        out[role] = {"w": sum(d["w"] for d in ds), "l": ds[0]["l"], "fingers": len(ds)}
    return out


def net_cap(p: dict, net_name: str) -> float:
    """Sum of the extracted capacitances attached to a net (F), any other terminal."""
    n = p["z_net"] if net_name == "Z" else net_name
    return sum(c for a, b, c in p["caps"] if (a == n) != (b == n))
