"""Couple a detached conducting assembly to a homogeneous planar interface.

The interface lies at z=0. All incident and measured fields live above
it. Use the same TE and TM conventions in reactions and observations.
"""

from dataclasses import dataclass
from math import isfinite, pi

import numpy as np
import torch

from . import fields
from ._system import Operators
from .types import ETA


@dataclass(frozen=True)
class Earth:
    """An interface. None for eps denotes perfect reflection."""

    eps: complex | None
    order: int

    @classmethod
    def make(cls, ground, frequency_hz, order):
        from ...design.physical import PerfectGround, Soil

        if isinstance(ground, PerfectGround):
            return cls(None, order)
        if not isinstance(ground, Soil):
            raise ValueError("ground must be Soil, PerfectGround or None")
        # Same conductivity convention as the other NEC-Neo solvers.
        sigma = ground.conductivity_s_per_m
        scale = 59.96 * (299.8e6 / frequency_hz)
        eps = complex(ground.epsilon_r, -scale * sigma)
        if eps.real < 1 or not isfinite(eps.imag):
            raise ValueError("surface ground needs finite permittivity with real part at least 1")
        return cls(eps, order)

    def validate(self, bodies, k, shifts):
        from ._spectrum import validate

        placements = np.array([[x.item() for x in v] for v in shifts])
        validate(bodies, k, self.eps, placements, self.order)

    def apply(self, direct, bodies, k, shifts):
        """Add reflections to all self and mutual blocks, including passive metals."""
        from ._reflection import blocks

        image = blocks(bodies, k, self.eps, shifts, self.order, solids=direct.solids)
        return Operators(
            tuple(z + image[i, i] for i, z in enumerate(direct.diagonal)),
            {pair: z + image[pair] for pair, z in direct.lower.items()},
            direct.solids,
            tuple(image[i, i] for i in range(direct.metals, len(bodies))),
        )

    def reflect(self, wave):
        from ._sky import reflect

        return reflect(*wave, self.eps)

    def near(self, currents, k, points):
        """Forward diagnostic. Include probes in the spectral sampling bounds."""
        from ._equivalent import downward
        from ._ground_modes import transform
        from ._spectrum import batches, fresnel, validate

        obs = fields._vector(points, "points", batch=True)
        if (obs[:, 2] <= 0).any():
            raise ValueError("ground observations must be above z=0")
        if not len(obs):
            return fields.near(currents, k, obs)
        bodies = tuple(c.surface for c in currents)
        shifts = np.array([c.shift.detach().numpy() for c in currents])
        # An arbitrary map origin cannot affect the local field. Cancel
        # the common horizontal phase before evaluating the exponentials.
        origin = shifts[0].copy()
        origin[2] = 0
        shifts -= origin
        xyz = obs.detach().numpy() - origin
        validate(bodies, k, self.eps, shifts, self.order, points=xyz)
        direct_e, direct_h = fields.near(currents, k, obs)
        values = np.zeros((len(xyz), 6), dtype=np.complex128)
        for batch in batches(bodies, k, self.eps, shifts, self.order, points=xyz):
            reflection, _ = fresnel(self.eps, batch.mu)
            incoming = np.zeros_like(reflection)
            for current, shift in zip(currents, shifts, strict=True):
                projection = transform(current.surface, k, shift, batch, self.order)
                coefficients = current.j
                if current.m is not None:
                    projection = downward(projection)
                    coefficients = torch.cat((current.j, current.m))
                incoming += projection @ coefficients.numpy(force=True)
                del projection
            # Outgoing unit vector n = (u*d,mu); s = z cross d, p = s cross n.
            # For exp(+jwt), n cross s = -p and n cross p = s, also on
            # the evanescent branch. No conjugation in the continuation.
            d, u, mu = batch.d, batch.u, batch.mu
            n = np.column_stack((d * u[:, None], mu))
            s = np.column_stack((-d[:, 1], d[:, 0], np.zeros(len(mu))))
            p = np.column_stack((d * mu[:, None], -u))
            te, tm = (reflection * incoming).T
            electric = s * te[:, None] + p * tm[:, None]
            magnetic = (s * tm[:, None] - p * te[:, None]) / ETA
            scale = -ETA * k**2 / (4 * pi) * (1j if batch.evanescent else 1)
            amplitude = scale * batch.weights[:, None] * np.column_stack((electric, magnetic))
            for start in range(0, len(xyz), 1024):
                rows = slice(start, start + 1024)
                phase = np.exp((-1j * k) * (xyz[rows] @ n.T))
                values[rows] += phase @ amplitude

        total_e = direct_e + torch.from_numpy(values[:, :3])
        total_h = direct_h + torch.from_numpy(values[:, 3:])
        if not (torch.isfinite(total_e).all() and torch.isfinite(total_h).all()):
            raise FloatingPointError("nonfinite fields above ground")
        return total_e, total_h
