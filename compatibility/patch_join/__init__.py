"""Reviewed wire-to-surface fixtures with a patch-only saved cube."""

from decimal import Decimal
from pathlib import Path
from compatibility.fortran.build import sha
from compatibility.fortran.driver import Guarded
from compatibility.lineage.cards import fixed_records

PROGRAMS = ("nec", "nec2dx-bz", "nec2dx")
CASES = ("up", "down", "extra", "gap")
EVIDENCE = Path(__file__).with_name("results.tsv")
FR = "FR  0    1    0    0     14.99"
# Three consecutive corners of each 2 m square, directed outwards.
CORNERS = (
    ((-1, -1, -1), (-1, 1, -1), (1, 1, -1)),
    ((-1, -1, 1), (1, -1, 1), (1, 1, 1)),
    ((-1, -1, -1), (1, -1, -1), (1, -1, 1)),
    ((1, -1, -1), (1, 1, -1), (1, 1, 1)),
    ((1, 1, -1), (-1, 1, -1), (-1, 1, 1)),
    ((-1, 1, -1), (-1, -1, -1), (-1, -1, 1)),
)


def cube(dx=0, dy=0):
    for face in CORNERS:
        a, b, c = ["".join(f"{v:10.1f}" for v in (x + dx, y + dy, z)) for x, y, z in face]
        yield "SP  0    1" + a + b
        yield "SC  0    1" + c


def encode(cards):
    return ("\n".join(["CE Closed cube", *cards, "EN"]) + "\n").encode("ascii")


WRITER = encode([*cube(), "GE", FR, "WG"])


def deck(name, direct=False):
    """Use the same nominal geometry and wire in separate GF and direct runs."""
    if name not in CASES:
        raise Guarded("unknown cube case")
    lines = list(cube()) if direct else ["GF"]
    if name in ("extra", "gap"):
        lines.extend(cube(5, 3))
    z1, z2 = {"down": (8, 1), "gap": (2, 9)}.get(name, (1, 8))
    lines.extend(
        [f"GW  1    7       0.0       0.0{z1:9}.       0.0       0.0{z2:9}.      .02", "GE"]
    )
    if direct:
        lines.append(FR)
    return encode([*lines, "EX  0    1    4    0        1.", "XQ"])


def preflight():
    data = [WRITER] + [deck(k, d) for k in CASES for d in (False, True)]
    if sha(b"".join(data)) != "4cec11b24a4ff76c48c8ba69a425bf3c13418bbdbc141c2cfecdec44cf50a006":
        raise Guarded("review cube input bytes")
    for item in data:
        if any(len(line) > 79 for line in item.splitlines()):
            raise Guarded("unexpected card width")
        for row, line in zip(fixed_records(item), item.decode().splitlines()[1:], strict=True):
            key, *fields = line.split()
            free = (key, *map(Decimal, fields))
            if row != free + (0,) * (len(row) - len(free)):
                raise Guarded("fixed and free fields disagree")

    for k in CASES:
        rows = list(fixed_records(deck(k, True)))
        supplied = sum(r[0] == "SP" for r in rows)
        (wire,) = [r for r in rows if r[0] == "GW"]
        n = int(wire[2])
        start, end = int(wire[5]), int(wire[8])
        # Face 2 of the first cube is the only center on the wire's half-axis.
        if (n, wire[3:5], wire[6:8], abs(end - start), wire[9]) != (
            7,
            (0, 0),
            (0, 0),
            7,
            Decimal(".02"),
        ):
            raise Guarded("invalid cube wire")
        joins = int(start == 1) + int(end == 1)
        if min(start, end) < 1 or joins != int(k != "gap"):
            raise Guarded("unreviewed wire contact")
        m = supplied + 4 * joins
        full = n + 2 * m + 2 * joins
        if supplied not in (6, 12) or n + m > 300 or n + 3 * m > 600 or full**2 > 4000:
            raise Guarded("unreviewed cube capacity")
