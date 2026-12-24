"""Loading and bridging a saved dipole in both NEC dialects."""

from .cards import record
from .lifetimes import CONTROL, GEOMETRY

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
