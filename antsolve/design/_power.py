"""Angular quadrature and the one-sided air-power test over homogeneous soil."""

import math
from dataclasses import dataclass

import numpy as np
import torch


def _finite(value: torch.Tensor, name: str) -> torch.Tensor:
    if not torch.isfinite(value).all():
        raise ArithmeticError(f"nonfinite {name}")
    return value


def integrated_power(project, order, eta, *, upper, detach=True):
    """Integrate both rE components over solid angle, preserving frequency axes."""
    u, weights = np.polynomial.legendre.leggauss(order)
    if upper:
        u, weights = (u + 1) / 2, weights / 2
    et, ep = project(np.arccos(u[:, None]), np.arange(2 * order) * (math.pi / order))
    intensity = (et.abs().square() + ep.abs().square()) / (2 * eta)
    watts = (intensity.sum(-1) @ torch.from_numpy(weights)) * (math.pi / order)
    return _finite(watts.detach() if detach else watts, "integrated far-field power")


def minimum_order(points_m, wavelength_m):
    """Screen for angular undersampling on the finer grid.

    A source and its image can be separated by the full diameter D of the
    image-completed layout. The phase in intensity then varies at up to kD
    radians per radian. Use a margin of 20 over that scale for the finer
    order, independently of agreement on two possibly aliased grids.
    """
    xyz = np.asarray(points_m, dtype=np.float64)
    extent = np.ptp(xyz, axis=0)
    extent[2] = 2 * xyz[:, 2].max()
    return (20 + 2 * math.pi * math.hypot(*extent) / wavelength_m).ceil()


@dataclass(frozen=True, eq=False, slots=True)
class AirPower:
    """One-sided passive power check over soil, in watts at each frequency.

    The missing power can enter the ground. A negative excess is allowed.
    A false exceeds_bound by itself cannot certify a solution. Inspect
    nonpositive_input, minimum_order and quadrature_change_w as well.
    minimum_order gives the suggested minimum finer order at each frequency,
    allowing for the electrical diameter of the layout with its image.
    tolerance_w uses the larger of 0.1% of available power, four times
    the observed quadrature change and a cancellation allowance.
    """

    orders: tuple[int, int]
    accepted_w: torch.Tensor
    load_loss_w: torch.Tensor
    coarse_upward_w: torch.Tensor
    upward_w: torch.Tensor
    minimum_order: torch.Tensor

    @property
    def available_w(self) -> torch.Tensor:
        """Signed input power less the power dissipated by components."""
        return _finite(self.accepted_w - self.load_loss_w, "available power")

    @property
    def excess_w(self) -> torch.Tensor:
        """Power radiated upward minus the available power, in watts."""
        return _finite(self.upward_w - self.available_w, "air-power excess")

    @property
    def quadrature_change_w(self) -> torch.Tensor:
        """Higher minus lower order in watts."""
        return self.upward_w - self.coarse_upward_w

    @property
    def nonpositive_input(self) -> torch.Tensor:
        """A passive voltage drive requires positive accepted power."""
        return self.accepted_w <= 0

    @property
    def tolerance_w(self) -> torch.Tensor:
        """Require a margin over observed angular change and numerical noise."""
        roundoff = 32 * torch.finfo(self.accepted_w.dtype).eps * self.accepted_w.abs()
        return torch.maximum(
            torch.maximum(roundoff, 1e-3 * self.available_w.abs()),
            4 * self.quadrature_change_w.abs(),
        )

    @property
    def exceeds_bound(self) -> torch.Tensor:
        """Resolved upward excess with positive input power at the finer order."""
        return (
            ~self.nonpositive_input
            & (self.orders[1] >= self.minimum_order)
            & (self.excess_w > self.tolerance_w)
        )
