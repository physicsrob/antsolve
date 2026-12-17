"""Nominal, boundary and guarded cases for the normalized tables in NEC-2."""

from compatibility.contracts import probes
from compatibility.fortran import driver

PROFILES = {"nec": driver.I3, "nec2d": driver.FREE, "nec2dx": driver.DX, "nec81": driver.FIXED}
CAPACITY = {"nec": 1200, "nec2d": 4000, "nec2dx": 20000, "nec81": 1200}
WIRE = "GW 1 7 -0.25 0 0 0.25 0 0 0.001"
VOLTAGE = "EX 0 1 4 0 1"


def cases(program):
    yield "receive200", ["EX 1 200 1 0 60 0 0 -0.2", "PT 2 1 4 4", "XQ"]
    yield "receive201", ["EX 1 201 1 0 60 0 0 -0.2", "PT 2 1 4 4", "XQ"]
    yield "fractional", [VOLTAGE, "RP 0 21 1 1500 70 0 0.00075 90"]
    for n in (600, 601, 1200, 1201):
        yield f"rp{n}", [VOLTAGE, f"RP 0 {n} 1 1500 70 0 0.01 90"]
    size = CAPACITY[program]
    # A stronger second phi cut after the entire normalized buffer is filled.
    step = {1200: "0.01", 4000: "0.004", 20000: "0.00075"}[size]
    yield "two_cuts", [VOLTAGE, f"RP 0 {size} 2 1500 70 0 {step} 90"]
    yield "explicit_ohms", ["FR 0 40 0 0 250 1", "EX 0 1 4 1 1 0 50", "XQ"]
    for count, flag in [(40, 1), (41, 0), (41, 1)]:
        yield f"sweep{count}_{flag}", [f"FR 0 {count} 0 0 250 1", f"EX 0 1 4 {flag} 1", "XQ"]


def input_bytes(program, controls, ge="GE"):
    """driver.prepare consumes short geometry tags and widens them for the Sun port."""
    fixed = PROFILES[program].style == "fixed"
    cards = ["CE Normalized tables"]
    for text in (WIRE, ge, *controls, "EN"):
        line = probes.record(text, fixed)
        if fixed and line[:2] in ("GE", "GW") and len(line) > 2:
            if line[2] != " ":
                raise ValueError("expected an I3 tag")
            line = line[:2] + line[3:]
        cards.append(line)
    return ("\n".join(cards) + "\n").encode("ascii")
