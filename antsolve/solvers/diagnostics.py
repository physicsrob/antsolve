"""Check a solved antenna without changing its drive, mesh or currents.

Use power_balance for live solutions and pattern_power for a stored deck
pattern. Checks on PyTorch observables retain their gradients.
"""

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike
import torch

from ..design.diagnostics import AirPower, _orders, _wire_power
from ..design.solver import Solution as WireSolution, _finite
from ._conventions import _tensor
from ._pattern_power import PatternPower, pattern_power

__all__ = [
    "AirPower",
    "Difference",
    "PatternPower",
    "PowerBalance",
    "change",
    "minimum_conductance_s",
    "pattern_power",
    "power_balance",
    "reciprocity",
    "symmetry",
]


@dataclass(frozen=True, eq=False, slots=True)
class PowerBalance:
    """Real power in watts at each frequency, using the finer integration rule.

    Ground measures net power entering the lower medium. Dissipation includes
    the modeled components and bodies above it. The signed quadrature change
    is finer minus coarser total power. Component change sums the magnitudes
    of the separate changes, including each solid and both ground channels.
    orders gives the field integration pair. heat_orders records the
    dielectric integration pair only when it differs.
    """

    orders: tuple[int, int]
    accepted_w: torch.Tensor
    radiated_w: torch.Tensor
    ground_w: torch.Tensor
    dissipated_w: torch.Tensor
    quadrature_change_w: torch.Tensor
    component_change_w: torch.Tensor
    heat_orders: tuple[int, int] | None = None

    @property
    def residual_w(self) -> torch.Tensor:
        """Integrated outgoing power plus heat minus signed feed work, in watts."""
        accounted = self.radiated_w + self.ground_w + self.dissipated_w
        return _finite(accounted - self.accepted_w, "power residual")

    @property
    def nonpositive_input(self) -> torch.Tensor:
        """Check this separately, especially before normalizing by accepted power."""
        return self.accepted_w <= 0


def _surface_balance(solution, orders):
    if solution._plane_wave is not None:
        raise ValueError("a plane wave supplies external power. Use a voltage-driven solution")
    heat_orders = None
    if orders is None:
        from ..kernels.angular import balance_orders
        from .joint import power
        from .joint.solve import ImageSolution

        # Bonded PEC solutions store a plane but already include its image currents.
        image = isinstance(solution, ImageSolution)
        if image or solution._earth is None:
            sources = solution.currents if image else solution._sources
            orders = balance_orders(power.electrical_size(sources, solution.k))
        else:
            orders = (12, 24)
            # Each solid scatters independently in the heat integral.
            sizes = (
                power.electrical_size((body,), solution.k)
                for body in solution._sources
                if body.m is not None
            )
            heat_orders = balance_orders(max(sizes, default=0.0))
    low, high = orders
    heat_low, heat_high = heat_orders or orders
    coarse = solution.power_split(order=low)
    fine = solution.power_split(order=high)
    first = solution.absorbed_powers(order=heat_low)
    last = solution.absorbed_powers(order=heat_high)
    # A change in one channel can cancel a change in another. Metal and
    # jacket heat follow from the solved currents and do not depend on order.
    fields = torch.stack(
        (
            fine.radiated - coarse.radiated,
            fine.ground_propagating - coarse.ground_propagating,
            fine.ground_evanescent - coarse.ground_evanescent,
        )
    )
    changes = torch.cat((fields, last - first))
    heat = solution.conductor_losses.sum() + solution.jacket_losses.sum() + last.sum()
    return PowerBalance(
        orders,
        solution.accepted_power,
        fine.radiated,
        _finite(fine.ground, "ground power"),
        _finite(heat, "dissipation"),
        _finite(changes.sum(), "power change"),
        _finite(changes.abs().sum(), "component change"),
        heat_orders=heat_orders if heat_orders != orders else None,
    )


def power_balance(
    solution, *, orders: tuple[int, int] | None = None
) -> PowerBalance | AirPower:
    """Integrate the fields of a driven Python solution at two increasing orders.

    Wire designs over Soil return AirPower. Its excess_w is a one-sided
    check because ground flux is unknown. Other wire designs, driven
    surfaces and axial solutions return PowerBalance with a signed residual_w.
    For surfaces with a ground spectrum use orders from 6 through 24.
    For free-space surfaces and axial solutions use 2 through 128.

    By default, free-space and PEC wire designs, free-space surfaces and
    explicit images use the electrical size of the layout to select orders.
    Ground spectra keep (12, 24), with dielectric heat sampled according
    to the largest individual solid. Explicit orders apply to both.
    Axial solutions keep (12, 24). Agreement alone cannot establish accuracy.

    This projects the fields twice and retains live gradients. Use
    torch.no_grad() for a forward check on a large design.
    """
    if isinstance(solution, WireSolution):
        p = _wire_power(solution, orders, detach=False)
        if isinstance(p, AirPower):
            return p
        heat = p.load_loss_w
        if p.absorbed_w is not None:
            heat = _finite(heat + p.absorbed_w, "dissipation")
        # A change in the far field can cancel a change in the heat of a solid.
        changes = torch.stack((p.far_w - p.coarse_far_w, *p.absorbed_changes_w))
        return PowerBalance(
            p.orders,
            p.accepted_w,
            p.far_w,
            p.far_w * 0,
            heat,
            _finite(changes.sum(0), "power change"),
            _finite(changes.abs().sum(0), "component change"),
        )

    from .axial._solve import _Solution as AxialSolution

    if isinstance(solution, AxialSolution):
        low, high = (12, 24) if orders is None else _orders(orders)
        coarse = solution.radiated_power(order=low)
        fine = solution.radiated_power(order=high)
        delta = _finite(fine - coarse, "power change")
        return PowerBalance(
            (low, high),
            solution.accepted_power,
            fine,
            fine * 0,
            solution.absorbed_power(),
            delta,
            delta.abs(),
        )

    from .joint.solve import SurfaceSolution

    if isinstance(solution, SurfaceSolution):
        return _surface_balance(solution, None if orders is None else _orders(orders))
    raise TypeError(
        "expected a wire design, driven surface, dipole or monopole solution. "
        "Use pattern_power for a stored deck result"
    )


_Values = ArrayLike | torch.Tensor


def _observable(value, name):
    if isinstance(value, (list, tuple)) and value:
        # Stacking also keeps live tensors nested inside a Python sequence.
        parts = [_observable(x, name) for x in value]
        if any(x.shape != parts[0].shape for x in parts[1:]):
            raise ValueError(f"{name} needs a rectangular array")
        return torch.stack(parts)
    if np.ma.is_masked(value):
        raise ValueError(f"{name} contains masked samples")
    real = not value.is_complex() if isinstance(value, torch.Tensor) else np.isrealobj(value)
    x = _tensor(value, name, real=real)
    if not x.numel() or not torch.isfinite(x).all():
        raise ValueError(f"{name} needs nonempty, finite samples")
    return x


@dataclass(frozen=True, eq=False, slots=True)
class Difference:
    """Signed change per sample in the original units, retaining complex phase."""

    delta: torch.Tensor

    @property
    def max_abs(self) -> torch.Tensor:
        """Largest absolute difference across all samples in the same units."""
        return _finite(self.delta.abs().amax(), "peak difference")

    def relative_to(self, scale: _Values) -> torch.Tensor:
        """Absolute difference per sample divided by a positive reference magnitude.

        Choose one meaningful scale in the same units. A local field or
        transfer null is generally unsuitable as a denominator.
        """
        reference = _observable(scale, "scale")
        if reference.ndim or reference.is_complex() or reference <= 0:
            raise ValueError("scale must be a positive real scalar")
        return _finite(self.delta.abs() / reference, "relative difference")


def _difference(first, second, sign):
    if first.shape != second.shape:
        raise ValueError("compare samples with the same shape and ordering")
    return Difference(_finite(second - sign * first, "difference"))


def change(before: _Values, after: _Values) -> Difference:
    """After minus before, e.g. two impedances at the same frequencies in ohms.

    Supply the observable at matching physical sites on the two meshes.
    Matching shapes alone cannot establish equivalence of the experiments.
    """
    return _difference(_observable(before, "before"), _observable(after, "after"), 1)


def symmetry(first: _Values, reflected: _Values, *, parity: Literal["even", "odd"]) -> Difference:
    """Reflected samples minus the expected even (+) or odd (-) image of first.

    Choose parity from the geometry, drive and component orientation.
    Reflect sample sites and align coordinate frames before calling.
    """
    if not isinstance(parity, str) or parity not in ("even", "odd"):
        raise ValueError("parity must be 'even' or 'odd'")
    return _difference(
        _observable(first, "first"),
        _observable(reflected, "reflected"),
        1 if parity == "even" else -1,
    )


def _ports(value, name):
    matrix = _observable(value, name)
    if matrix.ndim < 2 or matrix.shape[-2] != matrix.shape[-1]:
        raise ValueError(f"{name} must be a square terminal matrix")
    return matrix


def reciprocity(matrix: _Values) -> Difference:
    """Y - transpose(Y) in siemens, or Z - transpose(Z) in ohms.

    Supply reciprocal port measurements in a consistent voltage and current
    convention. The last two dimensions index response and drive. Each
    diagonal entry has zero difference by construction. Keep complex phase.
    """
    m = _ports(matrix, "matrix")
    if m.shape[-1] < 2:
        raise ValueError("reciprocity requires at least two ports")
    return _difference(m.mT, m, 1)


def minimum_conductance_s(admittance_s: _Values) -> torch.Tensor:
    """Least eigenvalue of (Y + Yᴴ)/2 in siemens for each terminal admittance matrix.

    The minimum accepted power over all unit-norm peak voltage drives is
    half this value in watts. A negative value indicates a drive returning
    power. Consider roundoff and discretization before interpreting its size.
    The derivative of the minimum can fail to exist at a repeated eigenvalue.
    """
    y = _ports(admittance_s, "admittance_s")
    # Work uses the conjugated voltage. Scale first to avoid overflow in Y + Yᴴ.
    work = 0.5 * y + 0.5 * y.mH
    return _finite(torch.linalg.eigvalsh(work)[..., 0], "minimum conductance")
