"""Outgoing fields from an analytic electric current element in vacuum."""

from dataclasses import replace
from math import pi
import unittest

import numpy as np
import torch

from antsolve.solvers.axial import _meridian, _radiation
from antsolve.solvers.axial._types import Field, Section
from antsolve.solvers.joint.types import ETA, K_PER_HZ

_MOMENT = 0.021 - 0.043j  # peak amperes times metres
_VIEW = np.array([[1.0, 0, 0], [0, 0.8, -0.6], [0.48, 0.64, 0.6], [0, 0, 1], [0, 0, -1]])


def _emit(offset=0.0, cells=16, k=6.25):
    """Two identical point dipoles, half the total moment at ±offset."""
    p = 4
    g = Section(0.8, 0.2, 0.04, inner=0.2, outer=0.3, end=0.4)

    def span(start, end, n):
        return np.linspace(start, end, 1 + p * n)

    r = np.r_[
        span(0, 0.2, cells // 4),
        span(0.2, 0.3, cells // 8)[:-1],
        span(0.3, 1.3, cells),
        span(1.3, 1.5, 2)[1:],
    ]
    z = np.r_[span(0, 0.4, cells // 2)[:-1], span(0.4, 1.4, cells), span(1.4, 1.6, 2)[1:]]
    q = np.zeros((len(r), len(z)), dtype=complex)
    for source in (-offset, offset):
        d = np.hypot(r[:, None], z - source)
        d[d == 0] = 1  # singularities lie entirely inside the excluded region
        q += _MOMENT / 4 * r[:, None] ** 2 * (1 + 1j * k * d) * np.exp(-1j * k * d) / d**3
    return Field(
        g, k, p, r, z, 1.3, 1.4, torch.from_numpy(q), torch.tensor(0j), torch.tensor(0.0), 0.0
    )


class Flux(unittest.TestCase):
    def test_open_tube_against_spectral_fields(self):
        # The independent 1024-mode, 285 MHz "reference" row in
        # experiments/galerkin/evidence/reference.csv is also a 1 V span.
        g = Section(0.5, 0.001, 0.5 / 21)
        f = _meridian.solve(
            g, K_PER_HZ * 285e6, torch.tensor(1.0, dtype=torch.complex128), 1, 1 << 30
        )
        s = 0.5**0.5
        field = _radiation.far(f, [[1, 0, 0], [s, 0, s]])
        theta = torch.stack((-field[0, 2], s * (field[1, 0] - field[1, 2])))
        np.testing.assert_allclose(
            theta, [0.072478978 + 0.819263932j, 0.043791825 + 0.516727471j], rtol=1e-3
        )
        self.assertAlmostEqual(_radiation.radiated(f).item() / 0.0068956636, 1.0, delta=1e-3)

    def test_dipole_phase_and_power(self):
        for d in (0.0, 0.17):
            with self.subTest(offset=d):
                f = _emit(d)
                amplitude = 1j * f.k * ETA * _MOMENT / (4 * pi)
                # The transverse projection of -z fixes both phase and direction.
                expected = amplitude * (_VIEW[:, 2:3] * _VIEW - [0, 0, 1])
                expected *= np.cos(f.k * d * _VIEW[:, 2:3])
                np.testing.assert_allclose(
                    _radiation.far(f, _VIEW), expected, rtol=2e-7, atol=1e-14
                )
                # Integrate (1-mu²) cos²(k d mu) analytically on 0..1.
                x = 2 * f.k * d
                weight = 1 / 3 + (np.sin(x) - x * np.cos(x)) / x**3 if d else 2 / 3
                power = f.k**2 * ETA * abs(_MOMENT) ** 2 * weight / (8 * pi)
                self.assertAlmostEqual(_radiation.radiated(f).item() / power, 1.0, delta=3e-7)

    def test_angular_resolution(self):
        self.assertGreater(_radiation.radiated(_emit(k=2.5), 2).item(), 0.0)
        with self.assertRaisesRegex(ValueError, "increase"):
            _radiation.radiated(_emit(k=85))
        with self.assertRaisesRegex(ValueError, "128"):
            _radiation.radiated(_emit(k=1000), 128)

    def test_vacuum_only(self):
        f = _emit(0.07)
        # The physical shell excludes the source interior and both
        # stretched coordinates. No impedance or power enters the map.
        inside = np.logical_and.outer(f.r < f.section.outer, f.z < f.section.length / 2)
        outside = np.logical_or.outer(f.r > f.air_r, f.z > f.air_z)
        q = f.q.clone()
        q[inside | outside] = 62 - 4j
        changed = replace(f, q=q, current=f.current + 5, heat=f.heat + 4)
        torch.testing.assert_close(_radiation.far(f, _VIEW), _radiation.far(changed, _VIEW))
        torch.testing.assert_close(_radiation.radiated(f), _radiation.radiated(changed))

    def test_field_derivatives_and_complex_phase(self):
        f = _emit(0.09, cells=8)

        def observe(x):
            driven = replace(f, q=f.q * x)
            return _radiation.far(driven, _VIEW), _radiation.radiated(driven)

        x = torch.tensor(1.2 - 0.3j, dtype=torch.complex128, requires_grad=True)
        dx = torch.tensor(-0.1 + 0.7j, dtype=x.dtype)
        field, power = observe(x)
        (gradient,) = torch.autograd.grad(power, x)
        torch.testing.assert_close(gradient, 2 * power / x.conj())
        _, (df, dp) = torch.func.jvp(observe, (x.detach(),), (dx,))
        torch.testing.assert_close(df, field * (dx / x))
        torch.testing.assert_close(dp, (gradient.conj() * dx).real)

    def test_chunked_directions(self):
        f = _emit()
        views = torch.from_numpy(_VIEW)
        repeated = views.repeat(256, 1)
        expected = _radiation.far(f, views).repeat(256, 1)
        torch.testing.assert_close(_radiation.far(f, repeated), expected)
        torch.testing.assert_close(_radiation.far(f, repeated.tolist()), expected)

    def test_invalid_requests(self):
        f = _emit(cells=8)
        live = torch.tensor([[1.0, 0, 0]], requires_grad=True)
        for n in (live, [1, 0, 0], [], [[np.nan, 0, 0]], [[1, 0, 0j]], [[0.9, 0, 0]]):
            with self.assertRaises(ValueError):
                _radiation.far(f, n)
        with self.assertRaises(ValueError):
            torch.func.jvp(
                lambda n: _radiation.far(f, n), (live.detach(),), (torch.ones_like(live),)
            )
        with self.assertRaises(MemoryError):
            _radiation.far(f, live.detach().expand(2**25, 3))
        with self.assertRaises(MemoryError):
            driven = replace(f, q=f.q.detach().requires_grad_())
            _radiation.far(driven, live.detach().expand(2**16, 3))
        for order in (True, 1, 2.5, 129):
            with self.assertRaises(ValueError):
                _radiation.radiated(f, order)
        with self.assertRaises(ValueError):
            _radiation.far(replace(f, q=f.q.real), _VIEW)
        with self.assertRaises(ArithmeticError):
            _radiation.far(replace(f, q=f.q * np.nan), _VIEW)


if __name__ == "__main__":
    unittest.main()
