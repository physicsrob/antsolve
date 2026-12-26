"""Coherent fields of thin wires together with round conductors and solids.

Every term is a peak phasor with exp(+j omega t), referred to the global
origin in free space. Wire and surface currents come from one coupled solve,
so their fields add before any power is formed.
"""

from dataclasses import dataclass

import numpy as np
import torch

from ..problem import Response, far_field
from . import fields, power
from .types import Currents


def _live(x: torch.Tensor) -> bool:
    return x.requires_grad or torch.autograd.forward_ad.unpack_dual(x).tangent is not None


@dataclass(frozen=True, eq=False, slots=True)
class Fields:
    """Field projector for one coupled solve at a single frequency.

    wire is the solved wire response, or None without sinusoidal wires.
    bodies holds the round conductors followed by the dielectric solids.
    incident has one tested total incident vector per solid, in body order.
    k is the fixed free-space wave number in rad/m.
    """

    wire: Response | None
    bodies: tuple[Currents, ...]
    incident: tuple[torch.Tensor, ...]
    k: float
    names: tuple[str, ...] = ()  # one per solid, in body order
    batch_size = 128

    def __post_init__(self):
        if self.wire is None and not self.bodies:
            raise ValueError("expected a wire response or at least one surface")

    def far_field(
        self, theta_rad: torch.Tensor, phi_rad: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Complex rE_theta and rE_phi in volts for flat paired directions.

        Gradients reach the wire dimensions through the wire currents and
        the surface coefficients. With surfaces present the angles are fixed.
        """
        if theta_rad.ndim != 1 or not theta_rad.numel() or theta_rad.shape != phi_rad.shape:
            raise ValueError("expected a nonempty flat batch of paired directions")
        zero = theta_rad.new_zeros(theta_rad.shape, dtype=torch.complex128)
        et, ep = (zero, zero) if self.wire is None else far_field(self.wire, theta_rad, phi_rad)
        if self.bodies:
            if _live(theta_rad) or _live(phi_rad):
                raise ValueError("far fields of round or solid bodies require fixed angles")
            st, ct = theta_rad.sin(), theta_rad.cos()
            sp, cp = phi_rad.sin(), phi_rad.cos()
            ray = torch.stack((st * cp, st * sp, ct), -1)
            theta_hat = torch.stack((ct * cp, ct * sp, -st), -1)
            phi_hat = torch.stack((-sp, cp, torch.zeros_like(sp)), -1)
            surface = fields.far(self.bodies, self.k, ray)
            et = et + (surface * theta_hat).sum(-1)
            ep = ep + (surface * phi_hat).sum(-1)
        for component in (et, ep):
            if not torch.isfinite(component).all():
                raise ArithmeticError("nonfinite far field")
        return et, ep

    def exterior_fields(self, points_m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Total Cartesian E in V/m and H in A/m at fixed points outside every body."""
        if self.wire is None or not hasattr(self.wire, "exterior_fields"):
            return self.near_fields(points_m)
        return self._total(points_m, *self.wire.exterior_fields(points_m))

    def near_fields(self, points_m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Total Cartesian E in V/m and H in A/m at fixed points outside every body.

        A point on a surface or inside a solid is an error. A live solution
        needs torch.no_grad().
        """
        if self.wire is None:
            return self._total(points_m, 0.0, 0.0)
        e = self.wire.near_field(points_m, "E")
        return self._total(points_m, e, self.wire.near_field(points_m, "H"))

    def _total(self, points_m, e, h):
        """Add the surface fields to both wire fields, or fail for all of them."""
        if not self.bodies:
            return e, h
        points = np.asarray(points_m)
        if points.dtype != np.float64 or points.shape[-1:] != (3,):
            raise ValueError("expected float64 Cartesian points in metres")
        flat = torch.from_numpy(np.ascontiguousarray(points.reshape(-1, 3)))
        es, hs = fields.near(self.bodies, self.k, flat)
        return (
            e + es.numpy().reshape(points.shape),
            h + hs.numpy().reshape(points.shape),
        )

    def absorbed_power_w(self, order: int = 16) -> torch.Tensor:
        """Total heat in the dielectric solids in watts, zero without solids.

        Each solid's own scattered power is integrated with order nodes in
        cos(theta) and twice as many azimuths.
        """
        watts = power.absorbed_powers(self.bodies, self.k, order=order, incident=self.incident)
        return watts.sum()

    def absorbed_powers_w(self, order: int = 16) -> dict[str, torch.Tensor]:
        """Heat in watts in each named solid, in the mapping order of the dielectrics."""
        watts = power.absorbed_powers(self.bodies, self.k, order=order, incident=self.incident)
        return dict(zip(self.names, watts.unbind(), strict=True))

    def solid_bounds_m(self) -> dict[str, tuple[np.ndarray, np.ndarray]]:
        """Lowest and highest corner of each named solid from its frozen vertices."""
        solids = (body for body in self.bodies if body.m is not None)
        bounds = {}
        for name, body in zip(self.names, solids, strict=True):
            shift = [component.item() for component in body.shift]
            points = body.surface.points + shift
            bounds[name] = points.min(0), points.max(0)
        return bounds
