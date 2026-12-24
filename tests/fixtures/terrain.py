"""Ground, screen and RP fixtures shared by deck and wire-solver checks."""

from antsolve import Model, Wire


def oblique():
    """EK pair at one metre wavelength, crossing the SFLDS branch boundary."""
    wires = (
        Wire(1, 11, (-0.19, -0.14, 0.13), (0.17, 0.13, 0.32), 0.004),
        Wire(2, 9, (-0.16, 0.28, 0.64), (0.19, 0.34, 0.95), 0.004),
    )
    return Model(wires, ((1, 6, 1.0),), 299.8, 2, ek=True)


DIPOLE = """CE Tilted dipole
GW 1 7 -.42 -.07 .3 .21 .27 1.24 .002
GE
GN 0 0 0 0 13 .005
FR 0 1 0 0 149.9 10
EX 0 1 4 0 1
"""
SCAN = "RP 1 3 2 0 1.25 15 .75 37.5 100\n"


ANTENNA = """CE Tilted dipole
GW 1 7 .11 .04 .08 .15 .04 .56 .001
GE 1
FR 0 1 0 0 299.8
"""
SOIL = "GN 0 0 0 0 13 .005"
SCREEN = "GN 0 32 0 0 13 .005 .3 .001"
STEP = "GD 0 0 0 0 4 .008 .26 .15"
DRIVE = "EX 0 1 4 0 1"


def rp(mode, option=1000):
    return f"RP {mode} 4 2 {option} 5 15 20 100"


def deck(*lines):
    return ANTENNA + "\n".join((*lines, "EN", ""))
