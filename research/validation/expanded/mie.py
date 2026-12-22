"""Independent scale check for Fig. 3 using the paper's ideal point source."""

from math import pi

import numpy as np

from experiments.physics.mie import fields, sphere

from ..paired.native import emit
from .sphere import ANGLES, FREQUENCIES


def field(f, order):
    """Far E in the E-plane, normalized separately at each frequency."""
    k = 2 * pi * f / 299.792458
    radius, eta = 0.0095, 376.73
    a = np.deg2rad(np.arange(360))
    unit = np.stack((np.cos(a), 0 * a, np.sin(a)), axis=1)
    pol = np.stack((-np.sin(a), 0 * a, np.cos(a)), axis=1)
    # Source to the left of a sphere at the origin, moment along z.
    source = np.array([-0.0195, 0, 0])
    z = np.array([0.0, 0.0, 1.0])
    moments = sphere._features(k, radius, [source], [z], order, eta)
    angular = sphere._harmonics(unit, pol, order)
    total = -1j * eta * k / (4 * pi) * np.exp(1j * k * (unit @ source)) * (pol @ z)
    # Use the tangential component of fields.observe at these observation angles.
    x = factor = k * radius
    for n, (pair, (_, d, v)) in enumerate(zip(moments, angular, strict=True), 1):
        factor *= x * x / (4 * n * n - 1)
        scale = -1j * eta * k * k * np.sqrt((2 * n + 1) / factor) / (4 * pi)
        reflection, _ = fields._interface(n, x, np.sqrt(6))
        tm, te = scale * (reflection[:, None] * np.array(pair)[:, 0])
        total += 1j ** (n + 1) * (-1j * (d @ tm) + v @ te) / (k * np.sqrt(n * (n + 1)))
    return abs(total) / max(abs(total))


def samples():
    for f in FREQUENCIES:
        theory = field(f, 20)
        if max(abs(theory - field(f, 12))) > 1e-8:
            raise ValueError("unresolved spherical wave expansion")
        for angle in ANGLES:
            yield dict(MHz=f, angle=angle, normalized_E=theory[angle])


if __name__ == "__main__":
    emit(samples())
