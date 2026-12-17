"""Disambiguate later reference-impedance cards from NEC-2 voltage controls."""

from ..limits import input_bytes

CASES = {"plain": "", "ex75": "", "letter": "ZO", "digit": "Z0"}


def deck(case):
    prefix = [CASES[case] + " 75"] if CASES[case] else []
    drive = "EX 0 1 4 1 1 0 75" if case == "ex75" else "EX 0 1 4 0 1"
    return input_bytes("nec", prefix + ["FR 0 2 0 0 250 1", drive, "XQ"])
