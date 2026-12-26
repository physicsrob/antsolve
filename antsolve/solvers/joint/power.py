"""Independent power measurements using peak phasors.

Angular integration uses the coherent field of all supplied bodies.
Local flux is positive into the box, so a radiating source by itself gives
a negative reading. The two integrals use independent sampling surfaces.
Always check the effect of increasing the quadrature order.
"""

from dataclasses import replace
from math import hypot, pi
from numbers import Integral

import numpy as np
import torch

from ...kernels.angular import power_order
from . import fields, mesh, solid
from .integrals import _geometry
from .round import RoundTube
from .types import ETA, Currents, Surface


def _order(n):
    if isinstance(n, bool) or not isinstance(n, Integral) or not 2 <= n <= 128:
        raise ValueError("power quadrature needs an integer order from 2 through 128")
    return int(n)


def _finite(watts):
    if not torch.isfinite(watts):
        raise ArithmeticError("nonfinite integrated power")
    return watts


def electrical_size(currents: tuple[Currents, ...], k: float) -> float:
    """Return k times the bounding box diagonal of all sources, including images."""
    k = fields._wave_number(k)
    if not currents:
        raise ValueError("expected at least one surface")
    # Remove common translation before adding local dimensions to large shifts.
    anchor = None
    for body in currents:
        # Only the discrete order needs primal values under torch.func.
        shift = np.array([x.item() for x in fields._vector(body.shift, "shift")])
        if isinstance(body.surface, RoundTube):
            from ._spectrum import _tube_bounds

            low, high = _tube_bounds(body.surface)
        else:
            xyz, _, _ = _geometry(body.surface, body.m is not None)
            low = high = xyz.reshape(-1, 3)
        lo, hi = low.min(0), high.max(0)
        if anchor is None:
            anchor = shift
            origin = lo
            minimum, maximum = np.zeros(3), hi - origin
        else:
            offset = shift - anchor
            minimum = np.minimum(minimum, (lo - origin) + offset)
            maximum = np.maximum(maximum, (hi - origin) + offset)
    return k * hypot(*(maximum - minimum))


def radiated(
    currents: tuple[Currents, ...], k: float, *, order: int | None = None, upper=False
) -> torch.Tensor:
    """Outgoing power in W from the complete electric and magnetic sources.

    Use n Gauss nodes in cos(theta) and 2n equally spaced azimuths.
    By default estimate n from the electrical size of the full layout.
    For an explicit PEC image integrate only the upper hemisphere.
    A translation of one object changes its phase relative to the others.
    Summing their individual intensities would omit this interference.
    """
    n = power_order(electrical_size(currents, k)) if order is None else _order(order)
    z, w = np.polynomial.legendre.leggauss(n)
    if upper:
        z, w = (1 + z) / 2, w / 2
    z = np.repeat(z, 2 * n)
    phi = np.tile(np.arange(2 * n) * (pi / n), n)
    r = np.sqrt(1 - z * z)
    directions = np.column_stack([r * np.cos(phi), r * np.sin(phi), z])
    # A common phase cancels in intensity. Keep relative translations live.
    if not currents:
        raise ValueError("expected at least one surface")
    shifts = [fields._vector(body.shift, "shift") for body in currents]
    relative = tuple(
        replace(body, shift=shift - shifts[0])
        for body, shift in zip(currents, shifts, strict=True)
    )
    field = fields.far(relative, k, torch.from_numpy(directions))
    intensity = field.abs().square().sum(-1).reshape(n, 2 * n)
    return _finite((torch.from_numpy(w) @ intensity.sum(1)) * (pi / (2 * ETA * n)))


def absorbed_powers(
    currents: tuple[Currents, ...],
    k: float,
    *,
    order: int | None = None,
    incident: tuple[torch.Tensor, ...] = (),
) -> torch.Tensor:
    """Heat in watts in each dielectric, in the supplied solid order.

    Supply metals first. For each solid, incident contains the tested
    [E, ETA H] of the external wave and every other body, including other
    solids, and fields reflected back onto the same solid by the ground.
    With u = [J, M/ETA], local extinction is Re(u^H incident)/2.
    Subtract only that body's own scattered power. Interference with
    other bodies already enters through the local incident field.

    Keep signed residuals even for lossless and transparent interfaces.
    A system with no solids gives an empty real vector.
    """
    if order is not None:
        _order(order)
    solids = tuple(body for body in currents if body.m is not None)
    if not isinstance(incident, tuple) or len(incident) != len(solids):
        raise ValueError("supply a tuple of one tested incident vector per dielectric")
    if not solids:
        if not currents:
            return torch.empty(0, dtype=torch.float64, device="cpu")
        # Empty slices keep the zero differentiable in every metal current.
        return torch.cat([body.j.real[:0] for body in currents])
    if any(body.m is None for body in currents[-len(solids) :]):
        raise ValueError("supply all metal currents before the dielectric currents")
    watts = []
    for body, field in zip(solids, incident, strict=True):
        if (
            not isinstance(field, torch.Tensor)
            or field.shape != (2 * body.surface.n,)
            or field.dtype != torch.complex128
            or field.device.type != "cpu"
            or field.layout != torch.strided
            or not torch.isfinite(field).all()
        ):
            raise ValueError("supply each tested incident vector as finite complex128 on CPU")
        scattered = radiated((body,), k, order=order)
        u = torch.cat((body.j, body.m))
        extinction = torch.vdot(u, field).real / 2
        watts.append(_finite(extinction - scattered))
    return torch.stack(watts)


def absorbed(
    currents: tuple[Currents, ...],
    k: float,
    *,
    order: int | None = None,
    incident: tuple[torch.Tensor, ...] | torch.Tensor | None = None,
) -> torch.Tensor:
    """Sum dielectric heat in watts. A single solid also accepts a bare vector."""
    if incident is None:
        incident = ()
    elif isinstance(incident, torch.Tensor):
        if sum(body.m is not None for body in currents) != 1:
            raise ValueError("a single incident vector requires exactly one dielectric")
        incident = (incident,)
    return _finite(absorbed_powers(currents, k, order=order, incident=incident).sum())


def _box(currents, center, half):
    c = mesh.coordinates(center, name="flux center")
    h = mesh.coordinates(half, name="flux half-width")
    if c.shape != (3,) or h.shape != () or h <= 0:
        raise ValueError("give a Cartesian center and positive scalar half-width")
    h = h.item()
    with np.errstate(over="ignore"):
        lo, hi = c - h, c + h
    if not np.isfinite([lo, hi]).all() or not ((lo < c) & (c < hi)).all() or not 0 < h * h < np.inf:
        raise ValueError("flux box must be finite and resolvable")
    # Sampling only the Gauss nodes could miss a wire piercing a face.
    shell = None
    for body in currents:
        if fields._live(body.shift):
            raise ValueError("flux requires fixed shifts or torch.no_grad()")
        offset = body.shift.detach().numpy() - c
        if not isinstance(body.surface, Surface):
            from ._envelope import outer
            from .clearance import check_box

            check_box(outer(body.surface, body.jacket_radius), offset, h)
            continue
        xyz = body.surface.points + offset
        tol = 32 * np.finfo(float).eps * max(h, abs(c).max(), abs(xyz).max(), abs(offset).max())
        if (
            (np.abs(xyz) < h - tol).all()
            or (xyz.min(0) > h + tol).any()
            or (xyz.max(0) < -h - tol).any()
        ):
            continue
        if shell is None:
            shell = solid.cube((0, 0, 0), 2 * h, 1)
        mesh.check_separation(shell, body.surface, offset, closed=body.m is not None)
    return c, h


def flux(
    currents: tuple[Currents, ...],
    k: float,
    center,
    half: float,
    *,
    order: int = 8,
    plane_wave=None,
    earth=None,
) -> torch.Tensor:
    """Signed inward real power in W through a cube in air.

    Use n × n Gauss points per face. Give the center and half-width in
    metres. To measure heat in one solid, enclose only that solid and
    keep all six faces clear of every body. For reception, include
    the incident plane wave as (arrival direction, E at the origin).
    Use torch.no_grad() for this forward diagnostic with live currents.
    """
    n = _order(order)
    center, half = _box(currents, center, half)
    if earth is not None and center[2] - half <= 0:
        raise ValueError("a flux box must lie entirely above ground")
    x, weights = np.polynomial.legendre.leggauss(n)
    tile = np.stack(np.meshgrid([1.0], x, x, indexing="ij"), axis=-1).reshape(-1, 3)
    normals = np.eye(3)
    points, areas = [], []
    area = np.outer(weights, weights).reshape(-1, 1) * half**2
    for axis in range(3):
        for sign in (-1, 1):
            points.append(center + sign * half * np.roll(tile, axis, axis=1))
            areas.append(sign * area * normals[axis])
    xyz = torch.from_numpy(np.vstack(points))
    waves = ()
    if plane_wave is not None:
        direction, e0 = fields.wave(*plane_wave)
        if fields._live(direction) or fields._live(e0):
            raise ValueError("flux requires fixed wave inputs or torch.no_grad()")
        waves = ((direction, e0),)
        if earth is not None:
            waves += (earth.reflect(waves[0]),)
    near = fields.near if earth is None else earth.near
    electric, magnetic = near(currents, k, xyz)
    for direction, e0 in waves:
        h0 = torch.linalg.cross(-direction.to(e0.dtype), e0) / ETA
        phase = torch.exp(1j * k * (xyz @ direction))[:, None]
        electric = electric + phase * e0
        magnetic = magnetic + phase * h0
    poynting = torch.linalg.cross(electric, magnetic.conj(), dim=-1).real / 2
    return _finite(-(poynting * torch.from_numpy(np.vstack(areas))).sum())
