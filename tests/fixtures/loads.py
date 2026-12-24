"""Series components, original NEC load cards and their driven spans."""

from fractions import Fraction

import numpy as np
import torch

from antsolve.design import Point, Soil, Voltage, mesh_for, wire
from antsolve.design.physical import PerfectGround, SeriesLoad
from antsolve.solvers.problem import Conditions, Sampling, Wires

from . import FIXTURES, model
from .cards import record

# Space-separated fixed-column records are accepted by both profiles.
BASE = (
    "CE\nGW  1    7        0.        0.      -.25        0.        0.       .25      .001\n"
    "GE\nEX  0    1    4    0        1.\n"
)
WIRE = "LD 5 1 0 0 57471000"
FIXED = "LD 4 1 4 0 50 -5"
CANCEL = "LD -1 1 4 4 10 20 30 40 50 60"


def _load_cards(*cards):
    controls = "".join(record(card, True) + "\n" for card in cards)
    return (BASE + controls + "XQ\nEN\n").encode("ascii")


# First the minimal form, then the same controls with unused fields filled in.
CASES = {
    "wire": (_load_cards(WIRE), _load_cards(WIRE + " 1")),
    "wire_all": (_load_cards("LD 5 0 0 0 1100000"), _load_cards("LD 5 0 0 0 1100000 1 2 3 4 5")),
    "fixed": (_load_cards(FIXED), _load_cards(FIXED + " 3 4 5 6")),
    "cancel": (_load_cards(FIXED, "XQ", "LD -1"), _load_cards(FIXED, "XQ", CANCEL)),
    "replace": (
        _load_cards(FIXED, "XQ", "LD -1", WIRE),
        _load_cards(FIXED, "XQ", CANCEL, WIRE + " 1"),
    ),
}
for kind in range(4):
    rlc = f"LD {kind} 1 4 4 10 1.E-8 1.E-9"
    CASES[f"rlc_{kind}"] = (_load_cards(rlc), _load_cards(rlc + " 4 5 6"))


LOADED = model("loaded").read_text()
HALF = model("half").read_text()
V = -1.25 + 0.75j
F0 = 299_792_458
Z = 12 + 2j * np.pi * F0 * 5e-9
# Refine before either port, then split 7 into three pieces and 11 into two.
UNEQUAL = (2,) + (1,) * 5 + (3,) + (1,) * 3 + (2,) + (1,) * 10


SPLIT = """CE repeated tags
GW 1 7 0 0 -.25 0 0 -.08 .001
GW 2 7 0 0 -.08 0 0 .08 .001
GW 1 7 0 0 .08 0 0 .25 .001
GE
FR 0 1 0 0 299.792458
"""
FEED = "EX 0 0 11 0 -.8 .6\nXQ\nEN\n"
PAIR = "CE\nGW 1 7 .125 0 -.25 .125 0 .25 .001\n"
SYMMETRY = PAIR + "GX 10 100\nGE 0\n"
EXPLICIT = PAIR + "GW 11 7 -.125 0 -.25 -.125 0 .25 .001\nGE 0\n"
SECOND = "EX 0 11 4 0 1\nXQ\nEN\n"


def _same(first, second):
    np.testing.assert_allclose(first.impedances, second.impedances, rtol=1e-9)
    a, b = first.solution, second.solution
    np.testing.assert_allclose(a.currents, b.currents, rtol=1e-9, atol=1e-13)
    np.testing.assert_allclose([a.loss, a.accepted], [b.loss, b.accepted], rtol=1e-9)


SAMPLES = Sampling.from_counts((21,), (1,) * 6 + (1, 3, 2) + (1,) * 12)
START, END = Fraction(6, 21), Fraction(9, 21)
X = torch.tensor([0.5, F0 / 1e6, 1.0], dtype=torch.float64)


def _response(solver, x, drive, loads):
    length, mhz, radius_mm = x
    p = length * x.new_tensor([0, 0, 0.5])
    wires = Wires((-p, p), ((0, 1),), (radius_mm * 1e-3,))
    conditions = Conditions(loads=loads)
    return solver.prepare(wires, SAMPLES, mhz * 1e6, conditions=conditions).excite((drive,))


MODELS = FIXTURES / "free"
SOIL = Soil(13, 0.005)
F = 7_150_000
LOOK = dict(azimuth_deg=[0, 60], elevation_deg=[[10], [35]])


def loaded_dipole(height=4.0):
    # The physical terminals match the ends of segments 21 and 25 in the
    # horizontal reference deck. Tap points do not add another conductor.
    def p(boundary):
        return Point(20 * (boundary / 41 - 0.5), 0, height)

    a, b = p(20), p(21)
    c, d = p(24), p(25)
    wires = {
        "left": wire(p(0), a, radius=0.001),
        "right": wire(b, c, d, p(41), radius=0.001),
    }
    source = Voltage(a, b, peak_v=0.7 - 0.3j)
    loads = (SeriesLoad(a, b, 4.0, capacitance_f=1.8e-9), SeriesLoad(d, c, 12, inductance_h=5e-9))
    return wires, source, loads


def dipole_mesh(wires, source):
    return mesh_for(wires, source, counts={"left": (20,), "right": (3, 1, 16)})


def loaded_deck(ground):
    path = "horizontal_g1.nec" if isinstance(ground, PerfectGround) else "horizontal_g0.nec"
    deck = (MODELS / path).read_text().split("FR ")[0]
    if ground is None:
        deck = deck.split("GE ")[0] + "GE 0\n"
    return (
        deck
        + """LD 0 1 21 21 4 0 1.8e-9
LD 0 1 25 25 12 5e-9
FR 0 1 0 0 7.15
EX 0 1 21 0 .7 -.3
RP 0 5 6 0 0 10 20 60
EN
"""
    )
