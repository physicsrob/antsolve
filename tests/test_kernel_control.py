"""EK 1, blank EK and EK -1 in an ordinary voltage-driven dipole program."""

import unittest

from tests.reference.surfaces import read_report
from antsolve import DeckError, parse_program
from antsolve.compat import simulate

WIRE = "CE Dipole\nGW  1   11        0.        0.      -.25        0.        0.       .25      .003\nGE\n"
FEED = "EX  0    1    6    0        1.\n"
GRID = "RP  0    3    1 1000       15.        0.       30.\n"
EXTRA = "    2    3    4        5.        6.        7.        8.        9.       10."
CASES = {
    "standard": ("", (False,)),
    "blank": ("EK\n", (True,)),
    "one": ("EK  1\n", (True,)),
    "padded": ("EK  1" + EXTRA + "\n", (True,)),
    "other": ("EK  2\n", (True,)),
    "off": ("EK  1\nEK -1" + EXTRA + "\n", (False,)),
    "restart": ("EK -1\nXQ\nEK  1\nXQ\nEK -1\n", (False, True, False)),
}


def decks():
    return {
        name: (WIRE + FEED + cards + GRID + "EN\n").encode("ascii")
        for name, (cards, _) in CASES.items()
    }


class KernelControl(unittest.TestCase):
    def test_only_minus_one_disables_ek(self):
        for dialect in ("fixed-bz", "free"):
            results = {}
            for name, data in decks().items():
                run = simulate(data, dialect=dialect)
                states = tuple(r.execution.model.ek for r in run.results)
                self.assertEqual(states, CASES[name][1])
                # EK rebuilds the matrix but a restart omits the frequency banner.
                self.assertEqual(
                    run.listing.count("THE EXTENDED THIN WIRE KERNEL WILL BE USED"), int(states[0])
                )
                self.assertTrue(all(r.execution.matrix_setup for r in run.results))
                results[name] = tuple(r.impedances[0] for r in run.results)
                if name == "padded":
                    (echo,) = [r for r in read_report(run.listing).controls if r[2] == "EK"]
                    self.assertEqual(echo[3:], ((1, 2, 3, 4), (5, 6, 7, 8, 9, 10)))
            a, b = results["standard"], results["blank"]
            self.assertGreater(abs(a[0] - b[0]), 0.1)
            self.assertEqual(results["off"], a)
            for key in ("one", "other", "padded"):
                self.assertEqual(results[key], b)
            self.assertEqual(results["restart"], a + b + a)
        with self.assertRaises(DeckError):
            parse_program(WIRE + FEED + "EK 1 bad\nXQ\nEN\n")
