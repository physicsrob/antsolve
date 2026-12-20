"""Small live checks for the finite-pair research solver."""

import csv
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy import integrate, special

from ...galerkin import reference
from . import pair, study


class TestPair(unittest.TestCase):
    def test_ring_averages(self):
        """Check both mutual tangents and the analytic self logarithm."""
        m, p = np.triu_indices(5)
        x = 1.1
        angle = np.arange(192) * (2 * np.pi / 192)
        pos = np.exp(1j * angle)
        r = abs(2 * x - pos - pos[:, None])
        dot = -np.cos(angle[:, None] - angle)
        modes = np.outer(np.arange(5), angle)
        axial, hoop = np.cos(modes) / len(angle), np.sin(modes) / len(angle)
        for beta in (0.015j, 0.34, 7.0, 0.43 + 0.2j):
            g = special.kv(0, beta * r) / (2 * np.pi)
            _, _, a, b = pair.angular(np.array([beta]), x, m, p)
            np.testing.assert_allclose(a[0], (axial @ g @ axial.T)[m, p], atol=1e-13, rtol=0)
            np.testing.assert_allclose(b[0], (hoop @ (dot * g) @ hoop.T)[m, p], atol=1e-13, rtol=0)

        beta = 0.7
        a, b, _, _ = pair.angular(np.array([beta]), x, m, p)

        def moment(theta):
            weight = special.k0(2 * beta * np.sin(theta / 2)) / (2 * np.pi**2)
            return weight * np.cos(theta * np.arange(6))

        ring, _ = integrate.quad_vec(moment, 0, np.pi, epsabs=1e-13, epsrel=1e-12)
        diag = m == p
        np.testing.assert_allclose(a[0, diag], ring[:5] / [1, 2, 2, 2, 2], atol=1e-12, rtol=0)
        np.testing.assert_allclose(b[0, diag][1:], (ring[:4] + ring[2:]) / 4, atol=1e-12, rtol=0)

    def test_existing_pair(self):
        case = pair.Pair(5, 0.5, 0.001, 299792458)
        terms = [pair.moments(case, 64, 2, sign) for sign in (-1, 1)]

        def impedance(m):
            return 2 / sum(pair.solve(t, [0.5 / 21], angular=m)[0].y for t in terms)

        def recorded(source, **filters):
            root = Path(__file__).resolve().parents[2]
            with (root / source).open() as f:
                (row,) = (
                    r for r in csv.DictReader(f) if all(r[k] == str(v) for k, v in filters.items())
                )
            return complex(float(row["r_ohm"]), float(row["x_ohm"]))

        mean = recorded("galerkin/evidence/pair_reference.csv", study="basis", modes=64)
        self.assertLess(abs(impedance(0) - mean), 2e-6)

        # Compare the shift to the observed mesh sensitivity in the other
        # discretization. Its last change exceeds 20 microohms.
        def direct(count):
            z = [
                recorded("bends/evidence/straight.csv", case="pair", count=count, degree=2, m=m)
                for m in (0, 2)
            ]
            return z[1], z[1] - z[0]

        last, change = direct(96)
        earlier, previous = direct(64)
        self.assertLess(abs(impedance(2) - last), abs(last - earlier))
        self.assertLess(abs(impedance(2) - impedance(0) - change), abs(change - previous))

    def test_spacing_and_power(self):
        """Reproject before integration and perturb x in both directions."""
        case = pair.Pair()
        for sign in (-1, 1):

            def run(c, *, compress=False):
                kwargs = study.DUAL if compress else {}
                return pair.moments(c, 24, 12, sign, **kwargs)

            full = run(case)
            derivative = pair.moments(case, 24, 12, sign, derivative=True)
            pre = run(case, compress=True)
            dpre = pair.moments(case, 24, 12, sign, derivative=True, **study.DUAL)
            s = pair.solve(full, [study.DRIVE], derivative=derivative, **study.DUAL)[0]
            y = pair.solve(pre, [study.DRIVE], derivative=dpre)[0]
            self.assertLess(abs(y.y / s.y - 1), 1e-10)
            self.assertLess(abs(y.derivative / s.derivative - 1), 1e-10)
            self.assertLess(abs(pair.radiation(s) / s.y.real - 1), 1e-8)
            delta = 1e-5
            plus, minus = [run(replace(case, spacing=case.spacing + h)) for h in (delta, -delta)]
            for options in ({}, study.DUAL, dict(tail=2), dict(tail=2, common=True)):
                a, b = [pair.solve(t, [study.DRIVE], **options)[0] for t in (plus, minus)]
                target = pair.solve(full, [study.DRIVE], derivative=derivative, **options)[0]
                slope = (a.y - b.y) / (2 * delta)
                self.assertLess(abs(slope / target.derivative - 1), 2e-6)

    def test_common_images_and_moving_columns(self):
        for x in (1.1, 2.0, 5.0):
            # Kelvin images for equal charges, independent of the truncated
            # logarithmic projection used to build the second column.
            m = np.arange(1, 17)
            image = 0.0
            moments = np.zeros(len(m))
            for k in range(80):
                next_image = 1 / (2 * x - image)
                moments += (-1) ** k * (image**m - next_image**m)
                image = next_image
            coeff, _ = pair.common_shape(48, x)
            np.testing.assert_allclose(coeff[:16], moments, atol=1e-12, rtol=0)
            for first in (1, 2):
                t, dt = pair._maps(16, first, x, common=True)
                self.assertLess(np.linalg.cond(t), 2)
                h = x * 1e-5
                left, right = [pair._maps(16, first, v, common=True)[0] for v in (x - h, x + h)]
                self.assertLess(np.linalg.norm((right - left) / (2 * h) - dt), 5e-7)

    def test_unequal_drives(self):
        """Direct two-wire solve, reciprocity and exchange of driven widths."""
        case = pair.Pair()
        n, m = 14, 3
        plus, minus = [pair.moments(case, n, m, s) for s in (1, -1)]
        common, diff = plus.matrix(), minus.matrix()
        own, other = (common + diff) / 2, (common - diff) / 2
        matrix = np.block([[own, other], [other, own]])
        np.testing.assert_allclose(matrix, matrix.T, rtol=0, atol=1e-13)
        widths = [study.DRIVE, 2 * study.DRIVE]
        b = np.zeros((len(own), 2))
        for i, w in enumerate(widths):
            b[:n, i] = reference.excitation(n, fraction=w / case.length) / reference.orders(n)
        load = np.vstack((b, -b[:, ::-1]))
        current = np.linalg.solve(matrix, load)
        left, right = np.vsplit(current, 2)
        np.testing.assert_allclose(left[:, 0], -right[:, 1], atol=1e-11)
        input_power = (current[:, 0] @ load[:, 0]).real / 2
        expected = []
        for terms in (plus, minus):
            a, b = pair.solve(terms, widths)
            work, radiated = study.mixed(a, b)
            self.assertLess(abs(work / radiated - 1), 1e-8)
            expected.append(work)
        self.assertLess(abs(input_power / sum(expected) - 1), 1e-8)

    def test_contour_and_line_slope(self):
        """A second integration rule and centered differences of the inferred Z."""
        case = pair.Pair(length=10.0)

        def estimate(c, rule):
            ys = []
            for side in (-1, 1):
                fixed = study.shifted(c, side)
                terms = pair.moments(fixed, 48, 12, rule=rule, **study.DUAL)
                ys.append(pair.solve(terms, [study.DRIVE])[0].y.imag)
            return 2 * study.STEP * c.kappa / (ys[1] - ys[0])

        row = next(study.line(case, [48], 12, compressed=True))
        dense = pair.Rule(branch=48, panel=20, split=6, smooth=160, rotated=36)
        self.assertLess(abs(estimate(case, dense) / row["z_ohm"] - 1), 1e-7)
        h = 0.00005
        a, b = [estimate(replace(case, spacing=case.spacing + dx), dense) for dx in (h, -h)]
        self.assertLess(abs((a - b) / (2 * h * row["dz_dx_ohm"]) - 1), 2e-6)


if __name__ == "__main__":
    unittest.main()
