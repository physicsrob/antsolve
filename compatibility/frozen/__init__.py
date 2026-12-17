"""Fixed and free inputs for loading and bridging a saved dipole."""

from decimal import Decimal
from pathlib import Path

from compatibility.contracts.probes import record
from compatibility.fortran import driver
from compatibility.fortran.build import sha
from compatibility.lifetimes import CONTROL, GEOMETRY
from compatibility.lineage.cards import fixed_records

EVIDENCE = Path(__file__).with_name("results.tsv")
PROGRAMS = ("nec", "nec2dx-bz", "nec2dx", "nec2d")
# Keep the last active field short of column 80 in NEC2D.
A, B = [w.replace("      .001", "     .001") for w in GEOMETRY[1:3]]
FR = record("FR 0 1 0 0 299.8", True)
OLD = record("LD 4 1 4 4 9 0", True)
LOAD = {
    "broad": record("LD 4 0 0 0 5 0", True),
    "absolute": record("LD 4 0 8 14 5 0", True),
    "tagged": record("LD 4 2 1 7 5 0", True),
    "all": record("LD 4 0 1 14 5 0", True),
}
# Stored 9 ohm load on segment 4, later 5 ohm selector, and one two-port.
CASES = {
    "bare": (False, "", ""),
    "broad": (False, "broad", ""),
    "absolute": (False, "absolute", ""),
    "tagged": (False, "tagged", ""),
    "global": (False, "broad", ""),
    "saved": (True, "", ""),
    "saved_broad": (True, "broad", ""),
    "nt": (False, "", "NT"),
    "tl": (False, "", "TL"),
    "nt_loaded": (True, "broad", "NT"),
    "tl_loaded": (True, "broad", "TL"),
}


def encode(lines):
    return ("\n".join(["CE Two dipoles", *lines, "EN"]) + "\n").encode("ascii")


def writer(loaded):
    return encode([A, "GE", FR] + ([OLD] if loaded else []) + ["WG"])


def deck(name, direct=False):
    loaded, selector, group = CASES[name]
    lines = [A, B, "GE", FR] if direct or name == "global" else ["GF", B, "GE"]
    if loaded and direct:
        lines.append(OLD)
    if selector:
        target = "all" if name == "global" else "absolute"
        lines.append(LOAD[target if direct else selector])
    drive = 2 if group and loaded else 1
    lines.append(record(f"EX 0 {drive} 4 0 1", True))
    if group == "NT":
        args = "  0    4    0   11" if direct else "  1    4    2    4"
        lines.append("NT" + args + CONTROL["NT"][20:].rstrip("0"))
    if group == "TL":
        lines.append(CONTROL["TE" if direct else "TL"])
    return encode([*lines, "XQ"])


def preflight():
    data = [writer(False), writer(True)]
    for name in CASES:
        data.extend([deck(name), deck(name, True)])
        for profile in (driver.I3, driver.FREE):
            if driver.prepare(data[-1], profile) != (data[-1], None):
                raise driver.Guarded("direct case requires adaptation")
    if sha(b"".join(data)) != "c3c32483ebfa22efc4029d19d75a4a08d853db96e603824d54e6d977b86b605b":
        raise driver.Guarded("review changed frozen-wire inputs")
    for item in data:
        lines = item.decode().splitlines()[1:]
        for row, line in zip(fixed_records(item), lines, strict=True):
            key, *fields = line.split()
            free = (key, *map(Decimal, fields))
            if len(line) > 79 or row != free + (0,) * (len(row) - len(free)):
                raise driver.Guarded("reader mismatch")
