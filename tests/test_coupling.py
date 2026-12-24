"""Offline CP controls from the NEC-2 reference listing and diagnostic units."""

import unittest

from antsolve.coupling import compute
from antsolve.listing.solution import coupling_records as records

# Physical wire currents from diagnostic unit 95 divided by the complex
# voltages of unit 96. The two parallel dipoles have different lengths.
TARGETS = ((1, 6, 6), (2, 6, 17))
PAIR = (
    (0.005311250237244181 - 0.008039885917221842j, -0.00012390532977616975 + 0.00782514847284862j),
    (
        -0.00012474942826789075 + 0.007824923018188315j,
        0.010325746878324894 - 0.0068824154089017625j,
    ),
)
WEAK = (
    (0.009067376858820121 - 0.00504368808169184j, -0.0006997605941409172 - 0.000640595812721306j),
    (
        -0.0006998148659364331 - 0.0006406340594570484j,
        0.013253838726855623 - 0.0016310323342559718j,
    ),
)
# FORMAT 6 and 7, read independently from the 1981 pair listing.
BLOCK = """
                                    - - - ISOLATION DATA - - -

      - - COUPLING BETWEEN - -        MAXIMUM               - - - FOR MAXIMUM COUPLING - - -
            SEG.              SEG.   COUPLING    LOAD IMPEDANCE (2ND SEG.)       INPUT IMPEDANCE
  TAG/SEG.   NO.    TAG/SEG.   NO.      (DB)        REAL         IMAG.         REAL         IMAG.
    1    6     6      2    6    17     -7.320     5.55310E+01 -2.47681E+01   6.29026E+01  6.46927E+01"""


class CouplingTests(unittest.TestCase):
    def test_reciprocal_average_and_format(self):
        (pair,) = compute(TARGETS, PAIR)
        self.assertEqual((pair.first, pair.second), TARGETS)
        self.assertAlmostEqual(pair.coefficient, 0.35837502130191634, places=13)
        self.assertAlmostEqual(pair.db, -7.320238995970704, places=11)
        self.assertAlmostEqual(
            pair.load_impedance, 55.53099352187918 - 24.768118220416333j, places=10
        )
        self.assertAlmostEqual(
            pair.input_impedance, 62.902600442714274 + 64.69273074383669j, places=10
        )
        self.assertEqual("\n".join(records((pair,))), "\n\n" + BLOCK)
        self.assertEqual(list(records(())), [])
        self.assertEqual(compute(TARGETS, tuple(zip(*PAIR))), (pair,))

    def test_weak_coupling_series_and_power_floor(self):
        (weak,) = compute(TARGETS, WEAK)
        self.assertLess(weak.coefficient, 0.01)
        self.assertAlmostEqual(weak.db, -27.27452366127144, places=11)
        (tiny,) = compute(TARGETS, ((1, 1e-12j), (1e-12j, 1)))
        self.assertEqual(tiny.db, -999.99)

    def test_pair_order_and_direction(self):
        y = tuple(tuple(1 if i == j else 0.2j for j in range(3)) for i in range(3))
        a, b, c = (*TARGETS, (0, 28, 28))
        pairs = compute((a, c, b), y)
        self.assertEqual([(p.first, p.second) for p in pairs], [(a, c), (a, b), (c, b)])
        (first,) = compute(TARGETS, PAIR)
        (reverse,) = compute(TARGETS[::-1], tuple(row[::-1] for row in reversed(PAIR)))
        self.assertEqual(first.db, reverse.db)
        self.assertAlmostEqual(first.load_impedance, reverse.input_impedance.conjugate(), places=11)

    def test_invalid_or_degenerate(self):
        for targets, y in [
            (TARGETS, ((1, 2),)),
            (TARGETS, ((1, 0), (0, 1))),
            (TARGETS, ((1, 2), (2, 1))),
            (TARGETS, ((1, 1), (1, float("nan")))),
            ((TARGETS[0], (0, 6, 6)), PAIR),
            (((1, 1), TARGETS[1]), PAIR),
            (TARGETS[:1], ((1,),)),
        ]:
            with self.subTest(targets=targets, y=y), self.assertRaises(ValueError):
                compute(targets, y)
        with self.assertRaisesRegex(ArithmeticError, "singular"):
            compute(TARGETS, ((1, 1), (1, 1)))
