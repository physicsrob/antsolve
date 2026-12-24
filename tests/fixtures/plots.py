"""Wire and patch examples with PL requests."""

from .cube import deck as cube_deck

DIPOLE = "CE Plot control\nGW 1 7 0. 0. -0.25 0. 0. 0.25 0.001\nGE\nEX 0 1 4 0 1.\n"
GEOMETRY = DIPOLE.replace("GE\n", "GE 0 1\n")
RP = "RP 0 3 2 1000 15. 20. 30. 25.\n"
GAIN = "PL 3 1 0 3\n" + RP
CURRENT = "PL 1 1\nXQ\n"


def checked_inputs():
    cube = cube_deck("free").decode("ascii").split("RP")[0]
    return {
        "continued_ex": DIPOLE + "PL 1 1\nEX 0 1 3 0 0.1 0.2\nXQ\nEN\n",
        "NH_2_4": DIPOLE + "PL 2 2 4 0\nNH 0 2 2 2 .11 .22 .33 .23 .34 .45\nEN\n",
        "rp_2_1_3": DIPOLE + "PL 3 2 1 3\n" + RP.rstrip() + " 5.5\nEN\n",
        "patch_4": cube + "PL 1 1 4\nXQ\nEN\n",
    }
