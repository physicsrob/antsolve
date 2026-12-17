"""Small wire-only controls for transforms after Numerical Green's Function input."""

from pathlib import Path

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE / "results.tsv"
FR = "FR  0    1    0    0     299.8"
RP = "RP  0    3    2 1000       30.        0.       30.       45."


def card(key, i, j, *values):
    return f"{key}{i:3}{j:5}" + "".join(f"{v:10.6f}" for v in values)


def wire(tag, x, y, half=0.2, radius=0.0008):
    return card("GW", tag, 7, x, y, -half, x, y, half, radius)


# Controls below specify the expanded wires by hand. Their order matters to EX.
A = wire(1, 0.125, 0, 0.25, 0.001)
SAVED = {
    # symmetry flag, generating cards, independent full wire list
    "single": (0, [A], [A]),
    "mirror": (1, [A, "GX  1  100"], [A, wire(2, -0.125, 0, 0.25, 0.001)]),
    "radial": (
        -1,
        [A, "GR  1    4"],
        [
            A,
            wire(2, 0, 0.125, 0.25, 0.001),
            wire(3, -0.125, 0, 0.25, 0.001),
            wire(4, 0, -0.125, 0.25, 0.001),
        ],
    ),
}
B = wire(10, 0.5, 0.25)
C = wire(10, 0.25, 0)
SMALL = wire(10, 0.25, 0.125, 0.1, 0.0004)
SCALE = card("GS", 0, 0, 2)
ADDED = {
    # generating cards, independent full wire list
    "gs": ([SMALL, SCALE], [B]),
    "gm": ([C, card("GM", 10, 0, 0, 0, 0, 0.25, 0.25, 0, 1)], [wire(20, 0.5, 0.25)]),
    "copy": ([C, card("GM", 10, 1, 0, 0, 0, 0.25, 0.25, 0, 1)], [C, wire(20, 0.5, 0.25)]),
    "gx": ([B, "GX 10  100"], [B, wire(20, -0.5, 0.25)]),
    "gr": (
        [B, "GR 10    4"],
        [B, wire(20, -0.25, 0.5), wire(30, -0.5, -0.25), wire(40, 0.25, -0.5)],
    ),
}
CASES = [f"{base}_{op}" for base in SAVED for op in ADDED] + ["global_gs"]


def encode(lines):
    if any(len(line) > 80 for line in lines):
        raise ValueError("card too long")
    return ("\n".join(["CE Saved wire control", *lines, "EN"]) + "\n").encode("ascii")


def write_deck(base):
    return encode([*SAVED[base][1], "GE", FR, "WG"])


def geometry(name):
    base, op = name.split("_")
    if base == "global":
        return [wire(1, 0.25, 0, 0.5, 0.002), B]
    return SAVED[base][2] + ADDED[op][1]


def deck(name, variant="probe"):
    """Probe, explicit extension via GF or ordinary direct solve with only GW records."""
    base, op = name.split("_")
    full = geometry(name)
    excitation = f"EX  0{int(full[-1][2:5]):5}    4    0        1."
    if variant == "direct" or name == "global_gs":
        lines = [A, SMALL, SCALE] if variant == "probe" else full
        body = [*lines, "GE", FR]
    else:
        extension = ADDED[op][{"probe": 0, "explicit": 1}[variant]]
        body = ["GF  1", *extension, "GE"]
    return encode([*body, excitation, RP])
