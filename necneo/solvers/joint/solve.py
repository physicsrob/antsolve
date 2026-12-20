"""Dense reference solve for separated conductors and one penetrable body.

A preparation holds the mesh and frequency fixed. Only self interactions
are invariant under arbitrary translations. Unmoved metal pairs also
recur in block-placement problems. No autograd history goes into a cache.
"""

from copy import copy
from dataclasses import dataclass
from numbers import Integral

import numpy as np
import torch

from . import (
    budget,
    coupling,
    fields,
    gradients,
    mesh,
    metal,
    modes as angular,
    power,
    solid as material,
)
from ._system import Operators
from .types import K_PER_HZ, Currents, Port


def _tensor(value, name, *, real=False):
    """Accept sequences containing live torch scalars without detaching them."""
    dtype = torch.float64 if real else torch.complex128
    if isinstance(value, torch.Tensor):
        if value.device.type != "cpu" or value.layout != torch.strided:
            raise ValueError(f"{name} requires dense CPU tensors")
        if value.dtype == torch.bool or (real and value.is_complex()):
            raise ValueError(f"invalid numeric type for {name}")
        return value.to(dtype)
    if isinstance(value, (tuple, list)) and value:
        parts = [_tensor(t, name, real=real) for t in value]
        if any(p.shape != parts[0].shape for p in parts[1:]):
            raise ValueError(f"inconsistent dimensions in {name}")
        return torch.stack(parts)
    a = np.asarray(value)
    if a.dtype.kind not in ("fiu" if real else "fiuc"):
        raise ValueError(f"invalid numeric type for {name}")
    return torch.tensor(a.copy(), dtype=dtype, device="cpu")


def _scalar(value, name):
    x = _tensor(value, name)
    if x.ndim != 0 or not torch.isfinite(x):
        raise ValueError(f"{name} must be a finite scalar")
    return x


def _translations(shifts, count):
    if shifts is None:
        return tuple(torch.zeros(3, dtype=torch.float64, device="cpu") for _ in range(count))
    # Keep each row independent when only one placement is a live variable.
    if isinstance(shifts, (tuple, list)):
        rows = tuple(_tensor(t, "shifts", real=True) for t in shifts)
    else:
        x = _tensor(shifts, "shifts", real=True)
        rows = x.unbind() if x.ndim == 2 else ()
    if len(rows) != count or any(v.shape != (3,) or not torch.isfinite(v).all() for v in rows):
        raise ValueError(f"shifts must contain {count} finite Cartesian translations in metres")
    return rows


def _order(value, low, high, name):
    if not isinstance(value, Integral) or isinstance(value, bool) or not low <= value <= high:
        raise ValueError(f"{name} must be an integer between {low} and {high}")
    return int(value)


@dataclass(frozen=True, eq=False)
class SurfaceSolution:
    """One peak-phasor solution, referred to the global coordinate origin."""

    k: float
    currents: tuple[Currents, ...]
    voltage: torch.Tensor
    current: torch.Tensor
    relative_residual: float
    _incident: torch.Tensor | None
    _plane_wave: tuple[torch.Tensor, torch.Tensor] | None

    @property
    def impedance(self):
        """Feed impedance in ohms for a voltage drive."""
        if self.voltage == 0:
            raise ValueError("a receiving solution has no driven input impedance")
        if self.current == 0:
            raise ArithmeticError("the solved port current is zero")
        return self.voltage / self.current

    @property
    def accepted_power(self):
        """Real work in watts at the driven port. The receiving port is shorted."""
        return 0.5 * (self.voltage.conj() * self.current).real

    def far_field(self, directions):
        """Complex Cartesian r exp(+jkr) E in volts from the outgoing currents."""
        return fields.far(self.currents, self.k, directions)

    def near_field(self, points):
        """Exterior E and H of the induced and driven currents, at points in metres."""
        return fields.near(self.currents, self.k, points)

    def radiated_power(self, *, order=16):
        """Outgoing power in watts, integrated after summing complex fields."""
        return power.radiated(self.currents, self.k, order=order)

    def absorbed_power(self, *, order=16):
        """Dielectric heat in watts, using the field incident on the body."""
        return power.absorbed(self.currents, self.k, order=order, incident=self._incident)

    def inward_flux(self, center, half, *, order=8):
        """Net inward real power in watts across an axis-aligned cube in air."""
        return power.flux(
            self.currents, self.k, center, half, order=order, plane_wave=self._plane_wave
        )


class SurfaceSystem:
    """Prepared surface calculation. Reuse on fixed meshes at one frequency."""

    def __init__(
        self,
        port: Port,
        *,
        frequency_hz,
        sheets=(),
        solid=None,
        order=12,
        mutual_order=6,
        modes=None,
        limit_bytes=budget.DEFAULT_LIMIT_BYTES,
        max_matrix_bytes=None,
    ):
        f = mesh.coordinates(frequency_hz, name="frequency_hz")
        if f.ndim != 0 or f <= 0 or f.item() * K_PER_HZ == 0:
            raise ValueError("frequency_hz must be a fixed positive scalar")
        self._k = f.item() * K_PER_HZ
        self._order = _order(order, 4, 64, "order")
        self._mutual_order = _order(mutual_order, 5, 16, "mutual_order")
        if not isinstance(port, Port):
            raise TypeError("expected a Port on an open metal surface")
        self._metal = (mesh.snapshot(port.surface), *(mesh.snapshot(s) for s in sheets))
        self._solid = None if solid is None else mesh.snapshot(solid, closed=True)
        self._bodies = self._metal if solid is None else (*self._metal, self._solid)
        self._size = sum(s.n for s in self._metal) + (2 * solid.n if solid is not None else 0)
        self._limit = limit_bytes
        self._matrix_limit = max_matrix_bytes
        self._guard(False)
        self._drive = torch.from_numpy(metal.drive(Port(self._metal[0], port.drive))).to(
            torch.complex128
        )
        if not self._drive.abs().max() > 0:
            raise ValueError("the port drive has zero projection on the metal")
        self._lift = None
        if modes is not None:
            if not isinstance(modes, tuple) or len(modes) != 2:
                raise ValueError("modes must be (sides around the tube, highest angular order)")
            lift = angular.projection(self._metal[0], *modes)
            if lift.shape[1] < lift.shape[0]:
                self._lift = lift.to(torch.complex128)
        self._static_pairs = {}
        self._medium = None

    def _guard(self, live):
        return budget.guard(
            self._size,
            bodies=len(self._bodies),
            limit_bytes=self._limit,
            max_matrix_bytes=self._matrix_limit,
            order=max(self._order, self._mutual_order),
            gradients=live,
        )

    @property
    def unknowns(self):
        """Number of edge currents in the unrestricted system."""
        return self._size

    def without_solid(self):
        """Remove the dielectric, preserving the exact metal mesh and feed.

        The two preparations share their static metal operators. The
        returned arrangement takes only the metal rows of a shift array.
        There are no residual equivalent currents on an artificial boundary.
        """
        other = copy(self)
        other._solid = None
        other._bodies = self._metal
        other._size = sum(s.n for s in self._metal)
        other._medium = None
        return other

    @property
    def _self_blocks(self):
        for i, surface in enumerate(self._metal):
            if (i, i) not in self._static_pairs:
                self._static_pairs[i, i] = metal.matrix(surface, self._k, order=self._order)
        return tuple(self._static_pairs[i, i] for i in range(len(self._metal)))

    def _lower(self, shifts):
        lower = {}
        for i, target in enumerate(self._bodies):
            dielectric = i >= len(self._metal)
            for j, source in enumerate(self._metal[:i]):
                offset = shifts[i] - shifts[j]
                coords = [v.item() for v in offset]
                static = not any(coords) and not _live(offset)
                if static and (i, j) in self._static_pairs:
                    lower[i, j] = torch.from_numpy(self._static_pairs[i, j])
                    continue
                mesh.check_separation(source, target, coords, closed=dielectric)
                if static:
                    array = coupling.mutual(
                        target,
                        source,
                        self._k,
                        coords,
                        dielectric=dielectric,
                        order=self._mutual_order,
                    )
                    self._static_pairs[i, j] = array
                    lower[i, j] = torch.from_numpy(array)
                else:
                    lower[i, j] = gradients.mutual(
                        target,
                        source,
                        self._k,
                        offset,
                        dielectric=dielectric,
                        order=self._mutual_order,
                    )
        return lower

    def _dielectric(self, epsilon):
        # Keep only the most recent bulk material. Its self term is invariant
        # under rigid motion, even when the metal-to-solid coupling is live.
        if _live(epsilon):
            return gradients.dielectric(self._solid, self._k, epsilon, order=self._order)
        key = epsilon.item()
        entry = self._medium
        if entry is None or entry[0] != key:
            entry = key, material.matrix(self._solid, self._k, key, order=self._order)
            self._medium = entry
        return torch.from_numpy(entry[1])

    def _operators(self, shifts, epsilon):
        lower = self._lower(shifts)
        diagonal = tuple(torch.from_numpy(b) for b in self._self_blocks)
        if epsilon is not None:
            diagonal += (self._dielectric(epsilon),)
        return Operators(diagonal, lower, epsilon is not None)

    def _excitation(self, shifts, voltage, incident):
        if incident is not None:
            if voltage != 0:
                raise ValueError("set voltage=0 when illuminating the antenna with a plane wave")
            if not isinstance(incident, tuple) or len(incident) != 2:
                raise ValueError("incident must be a pair (direction, polarization)")
            return tuple(
                fields.incident(s, self._k, t, *incident, dielectric=i >= len(self._metal))
                for i, (s, t) in enumerate(zip(self._bodies, shifts, strict=True))
            )
        if voltage == 0:
            raise ValueError("a zero voltage needs an incident plane wave")
        rhs = [voltage * self._drive]
        rhs.extend(self._drive.new_zeros(s.n) for s in self._metal[1:])
        if self._solid is not None:
            rhs.append(self._drive.new_zeros(2 * self._solid.n))
        return tuple(rhs)

    def solve(self, *, epsilon_r=None, shifts=None, voltage=1.0, incident=None):
        """Solve for one drive, holding connectivity fixed.

        Give one translation per object in metres in port, sheets, solid
        order. For reception use voltage=0 and incident=(direction, E),
        where the wave comes from that unit direction and E is its
        transverse complex electric field at the origin. Under exp(+jωt)
        passive loss has negative imaginary relative permittivity.
        """
        shifts = _translations(shifts, len(self._bodies))
        voltage = _scalar(voltage, "voltage")
        if (self._solid is None) != (epsilon_r is None):
            raise ValueError("supply solid and epsilon_r together")
        epsilon = None if epsilon_r is None else _scalar(epsilon_r, "epsilon_r")
        if epsilon is not None and (epsilon.real <= 0 or epsilon.imag > 0):
            raise ValueError("epsilon_r requires positive real part and nonpositive imaginary part")
        rhs = self._excitation(shifts, voltage, incident)
        live = any(_live(x) for x in (*shifts, *rhs, epsilon) if x is not None)
        self._guard(live)
        ops = self._operators(shifts, epsilon)
        parts, excitation, residual = ops.solve(rhs, self._lift)
        current = self._drive @ parts[0]
        bodies = []
        for s, t, part in zip(self._bodies, shifts, parts, strict=True):
            bodies.append(Currents(s, t, part[: s.n], part[s.n :] if len(part) > s.n else None))
        wave = None if incident is None else fields.wave(*incident)
        return SurfaceSolution(self._k, tuple(bodies), voltage, current, residual, excitation, wave)


def _live(tensor):
    """Never cache a differentiable argument as a fixed number."""
    return tensor.requires_grad or torch.autograd.forward_ad.unpack_dual(tensor).tangent is not None
