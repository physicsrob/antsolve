"""Reviewed wire-to-surface fixtures with a patch-only saved cube."""

from antsolve.cards import Card, _free_fields
from antsolve.model import Wire
from antsolve.surfaces import build_surfaces
from tests.fixtures import PUBLIC

CASES = ("up", "down", "extra", "gap")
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
        raise ValueError("unknown cube case")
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


STARS = "*" * 10
# Outward normal (also center on the original cube), T1, T2.
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
MX, MY, MZ = (-1, 0, 0), (0, -1, 0), (0, 0, -1)
FACES = [(MZ, Y, X), (Z, X, Y), (MY, X, Z), (X, Y, Z), (Y, MX, Z), (MX, MY, Z)]
CHILDREN = [
    (x, y, 1, *Z, 1, *X, *Y) for x, y in ((0.5, 0.5), (-0.5, 0.5), (-0.5, -0.5), (0.5, -0.5))
]


def faces(name, direct=False):
    """Expected rows by index, independent of the SP/SC corner specifications."""
    offsets = [(0, 0), (5, 3)] if name in ("extra", "gap") else [(0, 0)]
    rows = [
        (a + dx, b + dy, c, a, b, c, 4, *t1, *t2)
        for dx, dy in offsets
        for (a, b, c), t1, t2 in FACES
    ]
    if name not in ("gap", "writer"):
        if direct:
            rows[1:2] = CHILDREN
        else:
            rows[1] = (0, 0, STARS, *Z, 4, *X, *Y)
            rows.extend(CHILDREN)
    return rows


def geometry(text, fields=_free_fields):
    """Read just the geometry, including cases with an unsupported excitation."""
    cards, wires = [], []
    for i, line in enumerate(text.splitlines(), 1):
        if line.startswith(("CM", "CE")):
            continue
        if line.startswith("GE"):
            break
        c = Card(i, line[:2], line, *fields(line, 2))
        cards.append(c)
        if c.code == "GW":
            wires.append(Wire(*c.ints, c.reals[:3], c.reals[3:6], c.reals[6]))
        if c.code == "GS":
            s = c.reals[0]
            wires = [
                Wire(w.tag, w.n, tuple(s * x for x in w.a), tuple(s * x for x in w.b), s * w.radius)
                for w in wires
            ]
    return cards, build_surfaces(cards, wires)


def example(number):
    name = f"udel-patch{number:02}.nec"
    return (PUBLIC / name).read_text("ascii")
