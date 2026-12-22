"""Regenerate prescribed-current power and height-derivative measurements."""

import cmath
import json
import math

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import j0
import torch

from antsolve.solvers.joint import _sky, mesh, round
from antsolve.solvers.joint.types import Currents

from ...assembly.ground.panels import ETA, K, MEDIA, PANELS
from .replay import DATA, check

L = 0.040
RADIUS = 0.001
HEIGHT = 0.055
SCALE = ETA * K**2 / (16 * math.pi)


def analytic(eps, tolerance):
    """Scalar TM integration with exact triangle and circular transforms."""

    def rp(mu):
        v = cmath.sqrt(eps - 1 + mu**2)
        return (eps * mu - v) / (eps * mu + v)

    def propagating(mu):
        u = math.sqrt(1 - mu**2)
        angle = K * mu * L / 2
        b = -u * L * j0(K * RADIUS * u) * (math.sin(angle) / angle) ** 2
        up = b * cmath.exp(1j * K * mu * HEIGHT)
        down = rp(mu) * up.conjugate()
        sky = up + down
        derivative = 1j * K * mu * (up - down)
        return np.array(
            [abs(sky) ** 2, b**2 - abs(down) ** 2, 2 * (sky.conjugate() * derivative).real]
        )

    def evanescent(x):
        u = math.hypot(1, x)
        # Combine attenuation with the exponentially growing transform.
        # Remaining factors are bounded for all positive x.
        span = K * x * L
        profile = math.exp(-K * x * (HEIGHT - L)) * (math.expm1(-span) / span) ** 2
        b = -u * L * j0(K * RADIUS * u) * profile
        density = -2 * rp(-1j * x).imag * b**2
        return np.array([density, -2 * K * x * density])

    opts = {"epsabs": tolerance, "epsrel": tolerance, "full_output": True}
    branch = math.sqrt(eps.real - 1)
    a, _, pa = quad_vec(propagating, 0, 1, **opts)
    b, _, pb = quad_vec(
        evanescent, 0, branch if eps.imag == 0 else math.inf, points=[branch], **opts
    )
    if not pa.success or not pb.success:
        raise ArithmeticError("scalar integration did not converge")
    return (SCALE * np.array([[a[0], a[1], b[0]], [a[2], 0, b[1]]])).tolist()


def vertical(eps, order):
    tube = round.Path((0, 0, -L), (0, 0, 1)).line(2 * L, 2).tube(RADIUS, m=0)
    pulse = torch.tensor([1, 0, 0], dtype=torch.complex128)

    def evaluate(h):
        body = Currents(tube, torch.stack([0 * h, 0 * h, h]), pulse)
        return torch.stack(_sky.powers((body,), K, eps, order))

    height = torch.tensor(HEIGHT, dtype=torch.float64)
    values = torch.func.jvp(evaluate, (height,), (torch.ones_like(height),))
    return torch.stack(values).tolist()


def panels(eps, order):
    def conductor(o, a, b):
        patch = mesh.surface([0 * a, a, a + b, b], [[0, 1, 2], [0, 2, 3]])
        return patch, torch.from_numpy(o)

    bodies = [conductor(*panel) for panel in PANELS]
    rows = []
    dz = torch.tensor([0.0, 0.0, 1.0], dtype=torch.float64)
    origin = torch.zeros((), dtype=torch.float64)
    for c in ((1, 0), (0, 1), (1, 1), (1, 1j)):

        def evaluate(h):
            currents = tuple(
                Currents(s, shift + h * dz, torch.tensor([i], dtype=torch.complex128))
                for (s, shift), i in zip(bodies, c, strict=True)
            )
            return torch.stack(_sky.powers(currents, K, eps, order))

        pair = torch.func.jvp(evaluate, (origin,), (torch.ones_like(origin),))
        rows.append(torch.stack(pair).tolist())
    return rows


def main():
    data = {"panels": {}, "vertical": {}}
    for name, eps in MEDIA.items():
        data["panels"][name] = {"base": panels(eps, 8), "fine": panels(eps, 12)}
    for name in ("soil", "sea", "lossless"):
        eps = MEDIA.get(name, 4 + 0j)
        data["vertical"][name] = {
            "reference_base": analytic(eps, 1e-8),
            "reference": analytic(eps, 1e-11),
            "base": vertical(eps, 8),
            "fine": vertical(eps, 12),
        }
    DATA.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    check(data)


if __name__ == "__main__":
    main()
