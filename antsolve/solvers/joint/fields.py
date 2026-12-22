"""Plane-wave testing and fields of currents on rigid surfaces.

With exp(+jωt), the source phase in a far direction n is exp(+jk n·x).
A plane wave arriving from n has the same phase and ηH = -n × E.
"""

from ctypes import c_double, c_int, c_size_t
from functools import lru_cache
from math import ceil, isfinite, pi

import numpy as np
import torch

from . import round_fields
from ._native import library
from .integrals import _geometry, smooth_rule
from .round import RoundTube
from .types import ETA, Currents, Surface, _shape, _tensor


def _live(x):
    return (torch.is_grad_enabled() and x.requires_grad) or (
        torch.autograd.forward_ad.unpack_dual(x).tangent is not None
    )


def _wave_number(k):
    if isinstance(k, torch.Tensor) and _live(k):
        raise ValueError("the surface reference requires a fixed wave number")
    if not isfinite(k) or k <= 0:
        raise ValueError("a positive finite wave number is required")
    return float(k)


def _vector(value, name, *, batch=False, complex_ok=False, unit=False):
    shape = _shape(value, name)
    if len(shape) != (2 if batch else 1) or shape[-1] != 3:
        raise ValueError(f"{name} must contain finite Cartesian vectors on the CPU")
    v = _tensor(value, name, real=not complex_ok)
    if not torch.isfinite(v).all():
        raise ValueError(f"{name} must contain finite Cartesian vectors on the CPU")
    if unit and ((v.square().sum(-1) - 1).abs() > 1e-9).any():
        raise ValueError(f"{name} must contain unit vectors")
    return v


def _coefficients(body, n):
    if isinstance(body.surface, RoundTube) and body.m is not None:
        raise ValueError("a round metal tube supports only electric current")
    columns = (body.j,) if body.m is None else (body.j, body.m)
    for x in columns:
        if (
            not isinstance(x, torch.Tensor)
            or x.device.type != "cpu"
            or x.layout != torch.strided
            or x.dtype != torch.complex128
            or x.shape != (n,)
            or not torch.isfinite(x).all()
        ):
            raise ValueError("each current needs one finite complex128 coefficient per unknown")
    return columns


def _local_flux(body, labels, n):
    """The zero label denotes a free edge. No current crosses it."""
    columns = _coefficients(body, n)
    labels = torch.tensor(labels, dtype=torch.int64, device="cpu")
    padded = torch.cat((body.j.new_zeros((1, len(columns))), torch.stack(columns, dim=1)))
    return padded[labels.abs()] * labels.sign().unsqueeze(-1)


def _rule(xyz, k, *, near=False):
    """Smooth normalized-area rule, with extra nodes on electrically long triangles."""
    longest = np.linalg.norm(xyz - np.roll(xyz, 1, axis=1), axis=2).max()
    extent = k * longest
    if extent <= 0.5:
        return smooth_rule(6)
    # Integrate in barycentric coordinates on a collapsed unit square.
    if not np.isfinite(extent) or extent > 100:
        raise ValueError("refine electrically long triangles before sampling the field")
    # The exterior field still contains powers of distance after singularity
    # extraction. Resolve those with two extra nodes per coordinate.
    order = (7 if near else 5) + ceil(extent / 2)
    x, w = np.polynomial.legendre.leggauss(order)
    a, v = np.meshgrid((x + 1) * 0.5, (x + 1) * 0.5, indexing="ij")
    b = (1 - a) * v
    q = np.stack((a, b, 1 - a - b, np.outer(w, w) * (1 - a) * 0.5), axis=-1).reshape(-1, 4)
    if not near:
        return q
    # The Gauss nodes already exchange the two base vertices. Average over
    # each possible apex so the local E and H do not depend on vertex order.
    rule = np.concatenate((q, q[:, [1, 2, 0, 3]], q[:, [2, 0, 1, 3]]))
    rule[:, 3] /= 3
    return rule


def _samples(xyz, k):
    """Sample local RWGs including physical area and quadrature weight."""
    q = _rule(xyz, k)
    points = q[:, :3] @ xyz
    # Shape (x - vertex)/(2A) times normalized sample area A*w.
    basis = points[:, :, None, :] - xyz[:, None, :, :]
    basis *= 0.5 * q[None, :, 3, None, None]
    return torch.from_numpy(points.reshape(-1, 3)), torch.from_numpy(basis).to(torch.complex128)


def _blocks(wavevectors, points):
    """Limit transient Fourier tables, including when autograd is recording."""
    step = max(1, 262144 // len(points))
    for rows in wavevectors.split(step):
        yield torch.exp(1j * (rows @ points.T))


class _Fourier(torch.autograd.Function):
    """Recompute phases in backward instead of keeping a table for every direction."""

    generate_vmap_rule = True

    @staticmethod
    def forward(wavevectors, points, moments):
        return torch.cat([phase @ moments for phase in _blocks(wavevectors, points)])

    @staticmethod
    def setup_context(ctx, inputs, output):
        ctx.set_materialize_grads(False)
        ctx.save_for_backward(*inputs)
        ctx.save_for_forward(*inputs)

    @staticmethod
    def jvp(ctx, d_wavevectors, d_points, d_moments):
        wavevectors, points, moments = ctx.saved_tensors
        if d_points is not None:
            raise ValueError("the quadrature points are fixed in the body's local frame")
        rows = []
        start = 0
        for phase in _blocks(wavevectors, points):
            change = phase @ d_moments if d_moments is not None else 0
            if d_wavevectors is not None:
                d_angle = d_wavevectors[start : start + len(phase)] @ points.T
                change = change + (1j * d_angle * phase) @ moments
            rows.append(change)
            start += len(phase)
        return torch.cat(rows)

    @staticmethod
    def backward(ctx, grad):
        if grad is None:
            return None, None, None
        wavevectors, points, moments = ctx.saved_tensors
        d_moments = torch.zeros_like(moments) if ctx.needs_input_grad[2] else None
        d_wavevectors = []
        start = 0
        for phase in _blocks(wavevectors, points):
            part = grad[start : start + len(phase)]
            if d_moments is not None:
                d_moments = torch.addmm(d_moments, phase.mH, part)
            if ctx.needs_input_grad[0]:
                d_angle = (phase.conj() * (part @ moments.mH)).imag
                d_wavevectors.append(d_angle @ points)
            start += len(phase)
        return torch.cat(d_wavevectors) if d_wavevectors else None, None, d_moments


def far(currents: tuple[Currents, ...], k: float, directions) -> torch.Tensor:
    """Complex Cartesian r exp(+jkr) E in volts referred to the global origin."""
    k = _wave_number(k)
    n = _vector(directions, "directions", batch=True, unit=True)
    wavevectors = k * n
    if not currents:
        raise ValueError("expected at least one surface")
    total = n.new_zeros(n.shape, dtype=torch.complex128)
    for body in currents:
        shift = _vector(body.shift, "shift")
        if isinstance(body.surface, RoundTube):
            (coeff,) = _coefficients(body, body.surface.n)
            waves = sum(
                _Fourier.apply(wavevectors, points, moments)
                for points, moments in round_fields.radiation(body.surface, k, coeff)
            )
        else:
            xyz, labels, count = _geometry(body.surface, body.m is not None)
            flux = _local_flux(body, labels, count)
            points, basis = _samples(xyz, k)
            moments = torch.einsum("fac,fqav->fqcv", flux, basis).reshape(len(points), -1)
            waves = _Fourier.apply(wavevectors, points, moments)
        j = waves[:, :3]
        field = j - n * (j * n).sum(-1, keepdim=True)
        if body.m is not None:
            field = field - torch.linalg.cross(n.to(j.dtype), waves[:, 3:])
        total = total + field * torch.exp(1j * (wavevectors @ shift))[:, None]
    return (-1j * k * ETA / (4 * pi)) * total


def wave(direction, polarization):
    """Arrival direction and transverse electric phasor at the origin."""
    n = _vector(direction, "direction", unit=True)
    p = _vector(polarization, "polarization", complex_ok=True)
    if (p * n).sum().abs() > 1e-9 * p.norm():
        raise ValueError("polarization must be transverse to the arrival direction")
    return n, p


def incident(
    surface: Surface | RoundTube, k: float, shift, direction, polarization, *, dielectric=False
):
    """Test a wave from direction, with the given complex E at the origin in V/m.

    The appended magnetic rows for a dielectric test ηH. The magnetic minus
    sign in a reciprocal reaction belongs to the caller's metric.
    """
    k = _wave_number(k)
    s = _vector(shift, "shift")
    n, p = wave(direction, polarization)
    if isinstance(surface, RoundTube):
        if dielectric:
            raise ValueError("a round tube is a conductor")
        return round_fields.incident(surface, k, s, n, p)
    xyz, mapping, count = _geometry(surface, dielectric)
    points, basis = _samples(xyz, k)
    phase = torch.exp(1j * k * ((points + s) @ n)).reshape(len(xyz), -1)
    labels = torch.tensor(mapping, dtype=torch.int64, device="cpu").ravel()
    weighted = torch.einsum("fq,fqav->fav", phase, basis).reshape(-1, 3)

    def test(v):
        pieces = (weighted @ v) * labels.sign()
        return p.new_zeros(count + 1).index_add(0, labels.abs(), pieces)[1:]

    e = test(p)
    if not dielectric:
        return e
    return torch.cat((e, test(torch.linalg.cross(-n.to(p.dtype), p))))


@lru_cache(maxsize=1)
def _exterior():
    fn = library("_fields").exterior

    def array(dtype, ndim):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    fn.argtypes = [
        c_size_t,
        array(np.float64, 3),
        c_size_t,
        array(np.int32, 2),
        c_double,
        c_int,
        array(np.float64, 2),
        array(np.complex128, 1),
        c_size_t,
        array(np.float64, 2),
        c_int,
        array(np.complex128, 3),
    ]
    fn.restype = c_int
    return fn


def near(currents: tuple[Currents, ...], k: float, points) -> tuple[torch.Tensor, torch.Tensor]:
    """Complex Cartesian E (V/m) and H (A/m) at points in the exterior.

    Use torch.no_grad() to evaluate this diagnostic on a live solution.
    Surface traces and the interior of a dielectric require other operators.
    """
    k = _wave_number(k)
    observations = _vector(points, "points", batch=True)
    if not currents:
        raise ValueError("expected at least one surface")
    result = np.zeros((len(observations), 2, 3), dtype=np.complex128)
    for body in currents:
        s = _vector(body.shift, "shift")
        if isinstance(body.surface, RoundTube):
            n = body.surface.n
        else:
            xyz, labels, n = _geometry(body.surface, body.m is not None)
        columns = _coefficients(body, n)
        if any(_live(t) for t in (observations, s, *columns)):
            raise ValueError("near fields require fixed inputs or torch.no_grad()")
        obs = (observations - s).contiguous().detach().numpy()
        if isinstance(body.surface, RoundTube):
            if body.jacket_radius is not None:
                from ._envelope import check_points

                check_points(body.surface, body.jacket_radius, obs)
            result += round_fields.exterior(body.surface, k, body.j, obs)
            continue
        if body.m is None:
            columns += (torch.zeros_like(body.j),)
        coeff = torch.cat(columns).detach().numpy()
        check_inside = body.m is not None and np.any(
            ((obs >= xyz.min((0, 1))) & (obs <= xyz.max((0, 1)))).all(axis=-1)
        )
        q = np.ascontiguousarray(_rule(xyz, k, near=True))
        out = np.empty_like(result)
        status = _exterior()(
            len(xyz), xyz, n, labels, k, len(q), q, coeff, len(obs), obs, int(check_inside), out
        )
        if status == 1:
            raise ValueError("observation on a source surface")
        if status == 2:
            raise ValueError("observation inside a dielectric")
        if status:
            raise RuntimeError("unable to allocate the exterior field kernel")
        result += out
    if not np.isfinite(result).all():
        raise FloatingPointError("nonfinite near field")
    fields = torch.from_numpy(result) / (4 * pi)
    return ETA * fields[:, 0], fields[:, 1]
