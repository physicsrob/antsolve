"""Divergence-free polarization in a homogeneous, conformal annulus.

The two charge sheets use the divergence basis from round.triplets. In
the interior use coordinates s, phi, l=log(r/a) and h=1−r κ·n. Write

    2π r h (P_r, P_phi) = (F, H),        2π r P_s = a η_r w,
    F = f − a η w',      η = (r²−a²)/(b²−a²),   ∂_phi H = −∂_l f.

The mean of f is u. For higher harmonics f interpolates u and v on the
two cylinders with the exact transverse Laplace profiles. The derivative
of the continuous axial flux w transfers charge between rings. There is
no volume charge. The bound charges on the two cylinders, in ds dphi/(2π),
are −u and F(b).

Additional mean axial fluxes use the same construction with profiles
that vanish on both cylinders. They resolve the rapid radial variation
near rims and feeds without changing either sheet. With ends=True, retain
the mean axial flux of every profile at each rim. Its outward component
gives annular end charge. Otherwise the end fluxes vanish. A closed
tube has no rims and every axial profile is periodic. These spaces
give zero net charge on the whole tube. Minimize the material energy
over the interior extra fluxes before solving for the dielectric response.
"""

from math import acosh, ceil, pi

import numpy as np
import torch


# Each rational profile vanishes on both sheets. A positive pole
# concentrates variation near the metal, a negative one near the
# outer surface. See experiments/sleeve/radial for the radial limit.
_POLES = (0, 2, -3, 12, 64, -20)
_EXTRA = len(_POLES)
_RIM = 1 + _EXTRA


def sizes(tube, *, ends=False):
    """Number of charge shapes on one cylinder and retained polarization variables."""
    p, n = 2 * tube.m + 1, tube.panels
    count = 2 * p * n + tube.rings * p + n
    return (p + 1) * n, count + (2 * _RIM if ends and not tube.closed else 0)


def _rims(count):
    """Last two blocks, in physical flux order [w₀, ..., w₆] at start then end."""
    return np.arange(count - 2 * _RIM, count).reshape(2, _RIM)


def _nodes(tube, offset, width):
    """Both panel ends share axial fluxes at a joint, including at a periodic cut."""
    joint = tube.joint[:, :, None]
    nodes = offset + (joint - 1) * width + np.arange(width)
    return np.where(joint > 0, nodes, -1)


def _indices(tube):
    """Mean radial flux, symmetric and antisymmetric traces, mean slope, axial fluxes."""
    p, n = 2 * tube.m + 1, tube.panels
    offset = 2 * p * n
    nodes = _nodes(tube, offset, p)
    bubbles = offset + tube.rings * p + np.arange(n)
    return np.column_stack((np.arange(offset).reshape(n, 2 * p), nodes.reshape(n, 2 * p), bubbles))


def trace(tube, outer=None, *, ends=False):
    """Bound charge lift onto the two cylinders and optional annular ends."""
    ends = ends and not tube.closed
    if ends and outer is None:
        raise ValueError("the jacket outer radius is needed for the rim charge")
    d, count = sizes(tube, ends=ends)
    p = 2 * tube.m + 1
    rows = np.arange(d).reshape(-1, p + 1)
    col = _indices(tube)
    x = np.zeros((2 * d + (2 * _RIM if ends else 0), count), dtype=np.float64)
    x[rows[:, :p], col[:, :p]] = -1
    x[rows[:, 1:p], col[:, p : 2 * p - 1]] = 1
    x[rows[:, p], col[:, 2 * p - 1]] = -1
    x[d + rows[:, :p], col[:, :p]] = 1
    x[d + rows[:, 1:p], col[:, p : 2 * p - 1]] = 1
    x[d + rows[:, p], col[:, 2 * p - 1]] = 1
    factor = tube.a / tube.length
    for side, sign in ((0, 1), (1, -1)):
        keep = tube.joint[:, side] > 0
        start = (2 + side) * p
        x[d + rows[keep, :p], col[keep, start : start + p]] = sign * factor[keep, None]
    x[d + rows[:, p], col[:, -1]] = -4 * factor
    if not ends:
        return torch.from_numpy(x)

    # Only w₀ transfers mean charge to the outer cylinder. On a rim the
    # measure is a dt dphi/(2π), t=(r-a)/(b-a). The shapes are 1 and
    # dg_j/dt, with dg_1/dt = 1-2t. Thus dη/dt = 1-(b-a)/(b+a) dg_1/dt.
    rims = _rims(count)
    caps = _rims(len(x))
    x[d + rows[0, 0], rims[0, 0]] = factor[0]
    x[d + rows[-1, 0], rims[1, 0]] = -factor[-1]
    x[caps, rims] = np.array([[-1.0], [1.0]])
    b = torch.as_tensor(outer, dtype=torch.float64, device="cpu")
    ratio = (b - tube.a) / (b + tube.a)
    at = (torch.from_numpy(caps[:, 1]), torch.from_numpy(rims[:, 0]))
    return torch.from_numpy(x).index_put(at, torch.stack((ratio, -ratio)))


def _angles(m, curve, radius):
    # The trapezoidal error for 1/h decays as exp(−N acosh(1/(r |κ|))).
    bend = np.hypot(*curve) * radius
    if bend >= 1:
        raise ValueError("jacket outer radius must be smaller than the bend radius")
    extra = max(3, ceil(36 / acosh(1 / bend))) if bend else 3
    if extra > 256:
        raise ValueError("inside of the jacket bend is too tight to resolve")
    return 2 * m + extra


def _inner_rule(delta):
    # Resolve the first rational pole and the scale of the metal bore.
    # Subdivide on a logarithmic scale for very wide annuli.
    grade = max(64.0, delta)
    width = np.log1p(grade / 2)
    return grade, width, ceil(width / 3.5)


def workspace(tube, radius, order, matrix_limit, *, ends=False):
    """Allow for transverse tables retained by the radius derivative."""
    from .assembly import live

    p = 2 * tube.m + 1
    _, _, spans = _inner_rule((radius.item() - tube.a) / tube.a)
    radii = (1 + spans) * max(24, order + 8)
    groups = np.unique(tube.curvature, axis=0)
    counts = [_angles(tube.m, x, radius.item()) for x in groups]
    angular = sum(counts) if live(radius) else max(counts)
    sections = 8 * radii * angular * (3 * p - 1 + _EXTRA) * 8
    panels = 8 * (4 * p + 1 + 3 * _EXTRA) ** 2 * tube.panels * 16
    width = sizes(tube, ends=ends)[1] + _EXTRA * tube.rings
    matrix = 8 * width**2
    if matrix_limit is not None and matrix > matrix_limit:
        raise ValueError(
            f"jacket material matrix needs {matrix} bytes, exceeding max_matrix_bytes={matrix_limit}"
        )
    return sections + panels + matrix * (6 if live(radius) else 3)


def _fourier(m, curve, radius):
    """Angular basis and curvature projected on each unit radial direction."""
    n = _angles(m, curve, radius)
    angle = np.arange(n) * (2 * pi / n)
    phase = angle[:, None] * np.arange(1, m + 1)
    pairs = np.stack((np.cos(phase), np.sin(phase)), axis=2).reshape(n, 2 * m)
    harmonics = np.column_stack((np.ones(n), pairs))
    curvature = curve[0] * np.cos(angle) + curve[1] * np.sin(angle)
    return torch.from_numpy(harmonics), torch.from_numpy(curvature)


def _profiles(delta, order):
    """Integrate in log radius with a graded half-interval at each face."""
    x, w = np.polynomial.legendre.leggauss(max(24, order + 8))

    def half(thickness):
        grade, width, spans = _inner_rule(thickness)
        step = width / spans
        u = np.expm1(step * (np.arange(spans)[:, None] + (x + 1) / 2)) / grade
        weights = (u + 1 / grade) * (w * step / 2)
        return u.ravel(), weights.ravel()

    # The adaptive choice only selects the quadrature nodes. At fixed t
    # the geometry and all factors in the integral remain differentiable.
    inner, wi = half(delta.item())
    outer, wo = half(0)
    t = torch.from_numpy(np.r_[inner, 1 - outer])
    x = 1 + delta * t  # r/a
    # dr/r divided by 2π. The azimuthal average is applied separately.
    scale = torch.from_numpy(np.r_[wi, wo]) * delta / (2 * pi * x)
    eta = t * (1 + x) / (2 + delta)
    slope = 2 * x / (delta * (2 + delta))
    c = np.asarray(_POLES, dtype=float)
    h = 1 + t[:, None] * torch.from_numpy(c) - torch.from_numpy(np.minimum(c, 0))
    g = (t * (1 - t))[:, None] / h.square()
    dg = ((1 - 2 * t)[:, None] / h.square() - 2 * torch.from_numpy(c) * g / h) / delta
    return x, scale, eta, slope, g, dg


def _section(tube, outer, curve, order):
    """Grams for transverse traces and a w', then w at one axial station."""
    a, m = tube.a, tube.m
    basis, projected = _fourier(m, curve, outer.item())
    thickness = torch.log1p((outer - a) / a)
    radius, scale, eta, axial, extra, slopes = _profiles((outer - a) / a, order)
    rho = torch.log(radius)
    scale = scale / len(basis)
    h = 1 - (a * radius)[:, None] * projected

    # Construct columns giving the actual radial and hoop components at
    # every integration point. For cos(nφ) the primitive of -cos(nφ) is
    # -sin(nφ)/n. The missing n in the factors below cancels ∂_l.
    shape = (len(rho), len(basis), 1)
    one = outer.new_ones(shape)
    n = torch.from_numpy(np.repeat(np.arange(1, m + 1, dtype=float), 2))
    # Even and odd profiles in log radius have traces (1,1) and
    # (−1,1). Separate them before integration. The conventional
    # endpoint basis loses its smaller energy as O(log(b/a)²).
    half = n * thickness * 0.5
    x = n * rho[:, None] - half
    nonuniform = basis[None, :, 1:]
    primitive = torch.stack((-basis[:, 2::2], basis[:, 1::2]), -1).flatten(1)
    f = torch.cat(
        (
            one,
            nonuniform * (torch.cosh(x) / torch.cosh(half))[:, None, :],
            nonuniform * (torch.sinh(x) / torch.sinh(half))[:, None, :],
            -eta[:, None, None] * basis,
            -extra[:, None, :] * one,
        ),
        -1,
    )
    hoop = torch.cat(
        (
            torch.zeros_like(one),
            primitive * (torch.sinh(x) / torch.cosh(half))[:, None, :],
            primitive * (torch.cosh(x) / torch.sinh(half))[:, None, :],
            torch.zeros_like(f[:, :, : 2 * m + 1 + _EXTRA]),
        ),
        -1,
    )
    weight = scale[:, None, None] / h[:, :, None]

    def gram(values):
        return values.flatten(0, 1).T @ (weight * values).flatten(0, 1)

    velocity = torch.cat((axial[:, None, None] * basis, slopes[:, None, :] * one), -1)
    longitudinal = velocity.flatten(0, 1).T @ ((scale[:, None] * h)[:, :, None] * velocity).flatten(
        0, 1
    )
    return gram(f) + gram(hoop), longitudinal


def _station(p, scale, t):
    """Maps from panel coefficients at a fixed normalized axial coordinate."""
    size = 4 * p + 1
    cross = np.zeros((len(scale), 3 * p - 1 + _EXTRA, size + 3 * _EXTRA))
    cross[:, : 2 * p - 1, : 2 * p - 1] = np.eye(2 * p - 1)
    cross[:, 0, 2 * p - 1] = 1 - 2 * t
    change = scale[:, None, None] * np.eye(p)
    cross[:, 2 * p - 1 : 3 * p - 1, 2 * p : 3 * p] = -change
    cross[:, 2 * p - 1 : 3 * p - 1, 3 * p : 4 * p] = change
    cross[:, 2 * p - 1, 4 * p] = 4 * (1 - 2 * t) * scale
    axial = np.zeros((p + _EXTRA, size + 3 * _EXTRA))
    axial[:p, 2 * p : 3 * p] = (1 - t) * np.eye(p)
    axial[:p, 3 * p : 4 * p] = t * np.eye(p)
    axial[0, 4 * p] = 4 * t * (1 - t)
    for j, (value, slope) in enumerate(((1 - t, -1), (t, 1), (4 * t * (1 - t), 4 * (1 - 2 * t)))):
        cols = slice(size + j * _EXTRA, size + (j + 1) * _EXTRA)
        axial[p:, cols] = value * np.eye(_EXTRA)
        cross[:, -_EXTRA:, cols] = scale[:, None, None] * (slope * np.eye(_EXTRA))
    return torch.from_numpy(cross), torch.from_numpy(axial)


def _eliminate(gram, extra):
    """Minimize the positive quadratic form over its last variables."""
    if extra == 0:
        return gram
    block = gram[..., -extra:, -extra:]
    off = gram[..., -extra:, :-extra]
    scale = block.diagonal(dim1=-2, dim2=-1).rsqrt()
    factor = torch.linalg.cholesky(scale[..., :, None] * block * scale[..., None, :])
    response = torch.linalg.solve_triangular(factor, scale[..., :, None] * off, upper=False)
    return gram[..., :-extra, :-extra] - response.mT @ response


def material(tube, outer, *, order=10, ends=False):
    """Integral of P·P over jacket volume. The permittivity factor is separate."""
    _, count = sizes(tube, ends=ends)
    p = 2 * tube.m + 1
    curves, inverse = np.unique(tube.curvature, axis=0, return_inverse=True)
    sections = [_section(tube, outer, curve, order) for curve in curves]
    group = torch.from_numpy(inverse.reshape(-1))
    transverse, axial = (torch.stack(x)[group] for x in zip(*sections, strict=True))
    # Three points integrate the squared quadratic flux exactly.
    x, g = np.polynomial.legendre.leggauss(3)
    block = 0.0
    for t, weight in zip((1 + x) / 2, g / 2, strict=True):
        tr, ax = _station(p, tube.a / tube.length, t)
        block = block + weight * (tr.mT @ transverse @ tr + ax.T @ axial @ ax)
    block = block * torch.from_numpy(tube.length.copy())[:, None, None]
    # Eliminate each quadratic bubble before joining adjacent panels.
    # The interior extra nodes will be eliminated after assembly. The
    # mean end nodes, if retained, belong to the leading block instead.
    block = _eliminate(block, _EXTRA)
    extra = tube.rings * _EXTRA
    nodes = _nodes(tube, count, _EXTRA)
    main = _indices(tube)
    if ends and not tube.closed:
        rims = _rims(count)
        main[0, 2 * p], main[-1, 3 * p] = rims[:, 0]
        nodes[0, 0], nodes[-1, 1] = rims[:, 1:]
    col = np.column_stack((main, nodes.reshape(tube.panels, 2 * _EXTRA)))
    count += extra
    row, col = np.broadcast_arrays(col[:, :, None], col[:, None, :])
    inside = (row >= 0) & (col >= 0)
    indices = torch.from_numpy((row * count + col)[inside])
    values = block.flatten()[torch.from_numpy(np.flatnonzero(inside))]
    result = outer.new_zeros(count * count).index_add(0, indices, values)
    result = result.reshape(count, count)
    return _eliminate((result + result.T) * 0.5, extra)
