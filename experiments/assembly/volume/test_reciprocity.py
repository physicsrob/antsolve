"""Illuminate both dielectric regions, the wire and the plate with one plane wave."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from ...physics.joint.interpolate import ETA, SIDE
from ...physics.offset_tube import tube
from ...physics.plate import model as plate
from ...physics.volume import wave
from ...physics.volume.vie import Cube
from .check import CENTERS
from .circular import AXIS, GAP, L, ORIGIN, Circular, axis_quadrature
from .green import Pair
from .system import POLAR, VIEW, Metal, Samples, System


def facets(metal, pol):
    """Test the incident electric field on each physical half-edge."""
    tri = metal.model.mesh.points[metal.model.mesh.triangles]
    rule = plate._quad(8)
    samples = rule[:, :3] @ tri
    phase = np.exp(1j * metal.k * (samples @ VIEW[0]))
    shape = (samples[:, :, None, :] - tri[:, None, :, :]) @ pol
    values = 0.5 * np.einsum("tq,q,tqa->ta", phase, rule[:, 3], shape)
    return metal.model.inc.T @ values.ravel()


def circular(metal, pol):
    """Project a plane wave onto the cylinder and all rectangular rooftop sectors."""
    n = metal.n
    xyz, tangent, theta, phi = tube.grid(n + 52, 18, AXIS, ORIGIN)
    phase = np.exp(1j * metal.k * L * (xyz @ VIEW[0]))
    u, b = tube.axial_basis(n, theta)
    wire = []
    for f, h in tube.azimuthal_basis(metal.m, phi):
        axial = (AXIS @ pol) * (u @ (phase @ f))
        hoop = b @ (phase @ (h * (tangent @ pol)))
        wire.append(np.r_[axial, hoop])
    wire = np.concatenate(wire) * (L / len(phi))

    knots, pulse, hat = axis_quadrature(metal.knots, 8)
    phase_y, phase_z = np.exp(1j * metal.k * L * VIEW[0, 1:, None] * knots)
    z = pol[2] * np.outer(pulse.T @ phase_y, hat.T @ phase_z)
    y = pol[1] * np.outer(hat.T @ phase_y, pulse.T @ phase_z)
    sheet = metal.projection.T @ np.r_[z.ravel(), y.ravel()]
    return np.r_[wire, L * np.exp(-1j * metal.k * VIEW[0, 0] * GAP) * sheet]


class TestReciprocity(unittest.TestCase):
    def check_illumination(self, metal, voltage):
        # A fractional displacement in all three directions challenges the cell averages.
        centers = np.array(CENTERS["nominal"])
        centers[1] += [0.009, -0.014, -0.003]
        cube = Cube(3, SIDE, metal.k)
        samples = Samples.compute(metal, centers, 5, 6)
        system = System(samples, Pair(cube, centers, 7))
        base = system.solve()
        fields = system.observations(base)[1:]
        slopes = []
        for name in ("deps_A_", "deps_B_"):
            tangent, _ = system.derivative(base, name)
            slopes.append(system.observations(tangent, base=base)[1:])
        factor = -1j * metal.k * ETA / (4 * np.pi)
        for p, pol in enumerate(POLAR):
            # Illumination from the transmission direction with 1 V/m peak
            # and zero source voltage. Use the same global phase origin.
            drive = voltage(metal, pol)
            wave_cells = wave.plane(cube, -VIEW[0], pol)
            phase = np.exp(1j * cube.k * (centers @ VIEW[0]))
            incoming = phase[:, None, None] * wave_cells
            field, _ = system.invert(system.incident(metal.solve(drive)) + incoming)
            induced = system.feedback(system.alpha * system.chi * field)
            current = metal.solve(drive + induced)
            assert_allclose(factor * (metal.v @ current), fields[p], rtol=1e-7, atol=1e-12)
            for i in (0, 1):
                reaction = factor * system.alpha * np.sum(field[i] * base.field[i])
                assert_allclose(reaction, slopes[i][p], rtol=1e-7, atol=1e-12)

    def test_facets(self):
        self.check_illumination(Metal(plate.assemble(level=1, around=4, plate=6, order=10)), facets)

    def test_circular(self):
        self.check_illumination(Circular(20, 1, 8), circular)


if __name__ == "__main__":
    unittest.main()
