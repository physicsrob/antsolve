"""Small two-port networks, wire systems and pivot diagnostics."""

from antsolve.kernels import Plan
from antsolve.program import parse_program

from . import FIXTURES
from .cards import card as c

BASE = FIXTURES / "networks"


def fixture(name="direct", style="fixed"):
    data = (BASE / style / (name + ".nec")).read_bytes()
    dialect = "fixed-bz" if style == "fixed" else style
    (task,) = parse_program(data, dialect=dialect).executions
    return task.model, task.networks


def prepare(model):
    p = Plan(model)
    g = p.geometry()
    basis = p.basis(g)
    return p, g, basis, p.assemble(g, basis)


def pivot_decks():
    def wire(tag, n, x, h):
        return c("GW", (tag, n), x, 0, -h, x, 0, h, 0.0005)

    drive = c("EX", (0, 1, 3, 0), 1)
    line = c("TL", (1, 3, 2, 2), 300, 0.25)
    single = [wire(2, 3, 0.15, 0.025)]
    pair = [*single, wire(3, 3, -0.15, 0.02)]
    inputs = {}
    for name, wires, cards in (
        ("small", single, [drive, line]),
        ("cut", single, [drive, line, c("FR", (0, 3, 0, 0), 249.8, 50)]),
        ("large", [wire(2, 3, 0.15, 0.2)], [drive, line]),
        ("asymmetric", single, [c("EX", (0, 1, 3, 10), 1), line]),
        ("pair", pair, [drive, c("NT", (2, 2, 3, 2), 0.0001, 0, -0.00004, 0, 0.0002, 0)]),
        ("swap", pair, [drive, c("NT", (2, 2, 3, 2), 0.0001, 0, -0.0005, 0, 0.004, 0)]),
    ):
        lines = [f"CE {name}", wire(1, 5, 0, 0.12), *wires, "GE", *cards, "XQ", "EN", ""]
        inputs[name] = "\n".join(lines).encode("ascii")
    return inputs


DIPOLES = """CE two unequal parallel dipoles
GW 1 11 0 0 -.25 0 0 .25 .001
GW 2 11 .22 0 -.23 .22 0 .23 .001
GE 0
FR 0 1 0 0 299.8
LD 0 2 6 6 14 5e-9
"""
# The 2nd feed is also a network endpoint. Three terminals float.
MIXED = (
    DIPOLES
    + """TL 1 6 2 6 50 0
NT 2 6 1 3 .012 .006 -.010 -.005 .016 .003
TL 2 6 2 3 -75 .13 .001 .002 .020 -.003
EX 0 2 9 0 .25 .7
EX 0 1 6 10 .8 -.3
RP 0 3 2 0 20 15 30 45
NE 0 1 1 1 .07 .04 .08
NH 0 1 1 1 .07 .04 .08
EN
"""
)
PORTS = (20, 6, 17, 3, 14)
SPLITS = {20: 2, 6: 2, 17: 3, 3: 4}
PARTS = tuple(SPLITS.get(i, 1) for i in range(1, 23))
