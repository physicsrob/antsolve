"""Fields of a metal tube with a parallel-transport frame.

The panel map gives I at both endpoints, aH for the hoop current and
one quadratic bubble in the mean of I. In coordinates s, phi the current
times area is (h t I + e_phi aH) ds dphi / (2 pi). Only the axial term
has the metric h. Plane-wave testing uses the transpose of this map.
"""

from ctypes import c_double, c_int, c_size_t
from functools import lru_cache
from math import ceil, pi

import numpy as np
import torch

from . import curved, round
from ._native import library


def _map(triples, size, coefficients, *, transpose=False):
    """Apply a fixed sparse map without materializing a dense matrix."""
    row, col, weight = (torch.from_numpy(x) for x in triples)
    if transpose:
        row, col = col, row
    values = coefficients.index_select(0, col) * weight
    return coefficients.new_zeros(size).index_add(0, row, values)


def _angles(m, ka):
    # Periodic quadrature aliases a phase harmonic of order N-m-1 into
    # the mean. |J_l(z)| <= (|z|/2)^l / l! bounds this and higher terms.
    if not 0 <= ka <= 100:
        raise ValueError("round field quadrature requires an electrically smaller radius")
    cutoff, tail = 0, 1.0
    while tail > 1e-16:
        cutoff += 1
        tail *= ka / (2 * cutoff)
    return max(2 * m + 3, m + 1 + cutoff)


def _rule(tube, k):
    # The derivative of position along s is h t, with h <= 1 + a |curvature|.
    turn = tube.length * np.linalg.norm(tube.curvature, axis=1)
    extent = k * (tube.length + tube.a * turn).max()
    if not extent <= 100:
        raise ValueError("round field quadrature requires electrically shorter panels")
    order = 7 + ceil(extent / 2) + ceil(4 * turn.max())
    x, w = np.polynomial.legendre.leggauss(order)
    count = _angles(tube.m, k * tube.a)
    phi = (2 * pi / count) * np.arange(count)
    basis = np.ones((count, 2 * tube.m + 1))
    angles = phi[:, None] * np.arange(1, tube.m + 1)
    basis[:, 1::2], basis[:, 2::2] = np.cos(angles), np.sin(angles)
    return (1 + x) / 2, w / (2 * count), phi, torch.from_numpy(basis).to(torch.complex128)


def _samples(tube, k):
    """Yield weighted axial and hoop directions in bounded panel groups."""
    x, w, phi, basis = _rule(tube, k)
    cs, sn = np.cos(phi)[:, None], np.sin(phi)[:, None]
    u = torch.from_numpy(x[None, :, None])
    bubble = 4 * u * (1 - u)
    step = max(1, 131072 // (len(x) * len(phi)))
    for start in range(0, tube.panels, step):
        stop = min(start + step, tube.panels)
        rows = slice(start, stop)
        center, t, e, f = tube.frame(np.arange(start, stop)[:, None], x[None, :])
        e, f = e[:, :, None, :], f[:, :, None, :]
        points = center[:, :, None, :] + tube.a * (cs * e + sn * f)
        h = 1 - tube.a * (tube.curvature[rows] @ np.stack((cs[:, 0], sn[:, 0])))
        weights = tube.length[rows, None] * w
        axial = t[:, :, None, :] * (weights[:, :, None] * h[:, None, :])[..., None]
        hoop = (cs * f - sn * e) * weights[:, :, None, None]
        yield rows, u, bubble, basis, *(torch.from_numpy(a) for a in (points, axial, hoop))


def radiation(tube, k, j):
    """Source points and integrated current samples for the Fourier integral."""
    round.validate(tube)
    vector, _ = round.triplets(tube, k)
    stride = 3 * (2 * tube.m + 1) + 1
    local = _map(vector, tube.panels * stride, j).reshape(tube.panels, stride)
    for rows, u, bubble, basis, points, axial, hoop in _samples(tube, k):
        coeff = local[rows]
        traces = coeff[:, :-1].reshape(len(coeff), 3, -1) @ basis.T
        current = (1 - u) * traces[:, 0:1] + u * traces[:, 1:2] + bubble * coeff[:, -1, None, None]
        weighted = axial * current[..., None] + hoop * traces[:, 2:3, :, None]
        yield points.reshape(-1, 3), weighted.reshape(-1, 3)


def incident(tube, k, shift, n, polarization):
    """Reaction with a wave arriving from n. The polarization is not conjugated."""
    round.validate(tube)
    vector, _ = round.triplets(tube, k)
    local = []
    for _, u, bubble, basis, points, axial, hoop in _samples(tube, k):
        phase = torch.exp(1j * k * ((points + shift) @ n))
        electric_s = phase * (axial * polarization).sum(-1)
        electric_phi = phase * (hoop * polarization).sum(-1)
        ends = torch.stack(((1 - u) * electric_s, u * electric_s, electric_phi), dim=1)
        modes = ends.sum(2) @ basis
        mean = (bubble * electric_s).sum((1, 2))
        local.append(torch.cat((modes.flatten(1), mean[:, None]), dim=1))
    return _map(vector, tube.n, torch.cat(local).flatten(), transpose=True)


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_round_fields").round_exterior
    array = np.ctypeslib.ndpointer
    flags = "C_CONTIGUOUS,ALIGNED"
    points = array(dtype=np.float64, ndim=2, flags=flags)
    coeff = array(dtype=np.complex128, ndim=1, flags=flags)
    fn.argtypes = [
        c_size_t,
        points,
        c_double,
        c_double,
        c_int,
        c_int,
        c_int,
        points,
        coeff,
        coeff,
        c_size_t,
        points,
        array(dtype=np.complex128, ndim=3, flags=flags),
    ]
    fn.restype = c_int
    return fn


def exterior(tube, k, j, points):
    """Return 4π E/η and 4π H at fixed off-sheet points in local coordinates."""
    mesh, *triples = curved.pack(tube, k)
    p = 2 * tube.m + 1

    def moments(entries, stride):
        values = _map(entries, len(mesh) * stride, j)
        return values.detach().numpy()

    vector = moments(triples[:3], 3 * p + 1)
    charge = moments(triples[3:], p + 1)
    if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
        raise ValueError("expected finite Cartesian observations")
    out = np.zeros((len(points), 2, 3), dtype=np.complex128)
    order = 12
    status = _kernel()(
        len(mesh),
        mesh,
        tube.a,
        k,
        tube.m,
        _angles(tube.m, k * tube.a) + 1,
        order,
        curved._gauss(order),
        vector,
        charge,
        len(points),
        points,
        out,
    )
    if status == 1:
        raise ValueError("observation on a round source surface")
    if status == 2:
        raise ArithmeticError(
            "cannot resolve this round near field at the given distance and frequency"
        )
    if status:
        raise MemoryError("round field quadrature allocation failed")
    return out
