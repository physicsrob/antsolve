"""Galerkin reactions of triangles with a swept circular source.

Time convention exp(+i omega t). Outputs carry one leading plane per
translation direction when slopes are requested. Resolution failures
raise ValueError, inconsistent dimensions raise RuntimeError.
"""

from collections import namedtuple
from math import asinh, cos, hypot, pi, sin, sqrt

import numpy as np
from numba import njit

from . import kernel
from .caps import shapes
from .geometry import AXES, Frame, Panel, add, at, bend, cross, dot, mul, norm2, read, sub
from .geometry import unpack
from .projection import project_row, projection
from .radial import radial
from .rings import WIDTH, grids, ring_count, ring_grid

# Subdivision and angular resolution are shared by the wave reaction
# and the scalar charge moments. A nonzero inner radius selects the end
# annulus, sweeping in t=(r-inner)/(a-inner) in the fixed endpoint frame.
Pair = namedtuple("Pair", "panel a inner m k order")

# One stack row is a pending (triangle, axial interval) evaluation.
_S, _DS, _DEPTH, _MASS, _ROW = 9, 10, 11, 12, 13
_MAX_DEPTH = 48
_MAX_LEAVES = 32768
# A split leaves at most one sibling pending per depth level.
_STACK_ROWS = _MAX_DEPTH + 4

# Tested moments: G, then the vectors x G, grad G and grad G cross x.
_ELECTRIC, _GRADIENT, _CURL, _MOMENTS = 1, 4, 7, 10


@njit
def _frame(pair, s):
    return pair.panel.start if pair.inner > 0 else at(pair.panel, s)


@njit
def _radius(pair, s):
    return pair.inner + (pair.a - pair.inner) * s if pair.inner > 0 else pair.a


@njit
def _distance(x, ring, a):
    """Distance to a ring and the cylindrical radius of x in its frame.

    The closest point on a ring lies in the same meridian as x.
    """
    d = sub(x, ring.p)
    z = dot(d, ring.t)
    rho = sqrt(norm2(sub(d, mul(ring.t, z))))
    return hypot(rho - a, z), rho


@njit
def _ball(a, b, c):
    center = mul(add(add(a, b), c), 1 / 3)
    r2 = max(norm2(sub(a, center)), norm2(sub(b, center)), norm2(sub(c, center)))
    return center, sqrt(r2)


@njit
def _centered(triangle):
    """Vertices relative to the centroid, and the centroid."""
    a, b, c = read(triangle[0]), read(triangle[1]), read(triangle[2])
    center = mul(add(add(a, b), c), 1 / 3)
    return (sub(a, center), sub(b, center), sub(c, center)), center


@njit
def _local(row, center, offset):
    """Panel in the frame of a triangle centroid, translated back by offset.

    Subtract the centroid first. A large common origin then cancels
    before the translation, which keeps its small components.
    """
    panel = unpack(row)
    p, t, e, f = panel.start
    start = Frame(sub(sub(p, center), offset), t, e, f)
    return Panel(start, panel.u, panel.v, panel.length, panel.section)


@njit
def _push(stack, i, a, b, c, s, ds, depth, mass):
    row = stack[i]
    for l in range(3):
        row[l] = a[l]
        row[3 + l] = b[l]
        row[6 + l] = c[l]
    row[_S] = s
    row[_DS] = ds
    row[_DEPTH] = depth
    row[_MASS] = mass


@njit
def _leaf(stack, pending, leaves, pair, tri, nodes):
    """Split the top of the stack until one triangle and interval resolve.

    Fill nodes with the triangle points and weights. Return the remaining
    stack size, the enclosing ball and the interval s, ds. The size is -1
    when the stack is exhausted. Every subdivision stays relative to the
    original centroid, and children are visited first half first.
    """
    panel, a, inner, k = pair.panel, pair.a, pair.inner, pair.k
    annulus = inner > 0
    curvature = 0.0 if annulus else bend(panel)
    while pending > 0:
        row = stack[pending - 1]
        s, ds, depth, mass = row[_S], row[_DS], row[_DEPTH], row[_MASS]
        if depth > _MAX_DEPTH or leaves > _MAX_LEAVES:
            raise ValueError("unresolved face and tube pair")
        x, y, z = read(row[0:3]), read(row[3:6]), read(row[6:9])
        center, radius = _ball(x, y, z)
        mid = s + 0.5 * ds
        gap, _ = _distance(center, _frame(pair, mid), _radius(pair, mid))
        u = ds * (a - inner if annulus else 1 + a * curvature)
        # Keep each radial interval shorter than the distance to either
        # nearest profile pole, at -1/64 and 1+1/20 in the t coordinate.
        grade = annulus and ds > min(s + 1 / 64, 1 - s - ds + 1 / 20)
        curved = ds * curvature > 0.85
        if not (
            radius > 0.29 * gap
            or u > 0.78 * gap
            or k * radius > 0.75
            or k * u > 2.5
            or curved
            or grade
        ):
            for i in range(tri.shape[0]):
                f = tri[i]
                for l in range(3):
                    nodes[i, l] = x[l] * f[0] + y[l] * f[1] + z[l] * f[2]
                nodes[i, 3] = mass * f[3]
            return pending - 1, center, radius, s, ds
        if pending >= stack.shape[0]:
            raise ValueError("unresolved face and tube pair")
        if u > 2.7 * radius or curved or grade:
            _push(stack, pending, x, y, z, mid, 0.5 * ds, depth + 1, mass)
            _push(stack, pending - 1, x, y, z, s, 0.5 * ds, depth + 1, mass)
        else:
            # Bisect the longest edge, rotated to run from x to y.
            xy, yz, zx = norm2(sub(x, y)), norm2(sub(y, z)), norm2(sub(z, x))
            longest = max(xy, yz, zx) * (1 - 1e-12)
            if xy < longest:
                if yz >= longest:
                    x, y, z = y, z, x
                else:
                    x, y, z = z, x, y
            half = mul(add(x, y), 0.5)
            _push(stack, pending, half, y, z, s, ds, depth + 1, 0.5 * mass)
            _push(stack, pending - 1, x, half, z, s, ds, depth + 1, 0.5 * mass)
        pending += 1
    return -1, (0.0, 0.0, 0.0), 0.0, 0.0, 0.0


@njit
def _ring(pair, center, radius, s, cache):
    """Frame and periodic nodes resolving the ball of one triangle at s."""
    ring, r = _frame(pair, s), _radius(pair, s)
    gap, rho = _distance(center, ring, r)
    alpha = 2 * asinh((gap - radius) / (2 * sqrt(r * (rho + radius))))
    return ring, ring_grid(cache, ring_count(alpha, r, pair.m, pair.k, pair.order))


@njit
def _axpy(moments, start, v, w):
    for i in range(3):
        moments[start + i] += v[i] * w


@njit
def _dot(moments, start, v):
    return moments[start] * v[0] + moments[start + 1] * v[1] + moments[start + 2] * v[2]


@njit
def _add_row(v, p, f, u, axial, hoop):
    """Local axial left/right, hoop and mean bubble."""
    for i in range(p):
        v[i] += (1 - u) * f[i] * axial
        v[p + i] += u * f[i] * axial
        v[2 * p + i] += f[i] * hoop
    v[3 * p] += 4 * u * (1 - u) * axial


@njit
def _tube_sample(pair, corners, edges, nodes, ring, u, weight, grid, magnetic, moments, v, d):
    """Add one axial node of the current reaction on all three half edges.

    v and d are indexed [plane, electric or magnetic, half edge]. Two
    scalar shapes suffice for the charge term because its angular
    coefficients are independent.
    """
    panel, a, k = pair.panel, pair.a, pair.k
    n, p, count = grid.shape[0], 2 * pair.m + 1, moments.shape[0]
    derivative = count == 3
    for j in range(n):
        f = grid[j]
        source = add(ring.p, add(mul(ring.e, a * f[1]), mul(ring.f, a * f[2])))
        axial = mul(ring.t, 1 - a * (panel.u * f[1] + panel.v * f[2]))
        hoop = sub(mul(ring.f, f[1]), mul(ring.e, f[2]))
        # Each azimuthal sample is tested against all three half edges
        # together. Store moments of G, x G, grad G and grad G cross x
        # or their derivatives.
        moments[:] = 0
        for q in range(nodes.shape[0]):
            x = read(nodes[q])
            r = sub(x, source)
            w = weight * nodes[q, 3] / (4 * pi * n)
            g, h, hess = radial(k, w, norm2(r), magnetic, derivative)
            rx = cross(r, x)
            for l in range(count):
                t = moments[l]
                scalar = h * r[l] if derivative else g
                t[0] += scalar
                _axpy(t, _ELECTRIC, x, scalar)
                if magnetic:
                    coefficient = hess * r[l] if derivative else h
                    _axpy(t, _GRADIENT, r, coefficient)
                    _axpy(t, _CURL, rx, coefficient)
                    if derivative:
                        _axpy(t, _GRADIENT, AXES[l], h)
                        _axpy(t, _CURL, cross(AXES[l], x), h)
        for i in range(3):
            if edges[i] == 0:
                continue
            edge = corners[i]
            sign = 0.5 if edges[i] > 0 else -0.5
            for l in range(count):
                t = moments[l]
                _add_row(
                    v[l, 0, i],
                    p,
                    f,
                    u,
                    sign * (_dot(t, _ELECTRIC, axial) - t[0] * dot(edge, axial)),
                    sign * (_dot(t, _ELECTRIC, hoop) - t[0] * dot(edge, hoop)),
                )
                charge = 2 * sign * t[0] / k
                row = d[l, 0, i]
                for c in range(p):
                    row[c] += f[c] * charge
                row[p] += (1 - 2 * u) * charge
                # -H tested on (x-edge)/2 uses
                # j dot (grad G cross (x-edge))/2.
                if magnetic:
                    _add_row(
                        v[l, 1, i],
                        p,
                        f,
                        u,
                        sign * (_dot(t, _CURL, axial) - _dot(t, _GRADIENT, cross(edge, axial))),
                        sign * (_dot(t, _CURL, hoop) - _dot(t, _GRADIENT, cross(edge, hoop))),
                    )


@njit
def _spread(dest, g, annulus, shape, f, modes, u):
    if annulus:
        for l in range(7):
            dest[l] += shape[l] * g
    else:
        for l in range(modes):
            dest[l] += f[l] * g
        dest[modes] += (1 - 2 * u) * g


@njit
def _charge_sample(pair, nodes, ring, u, weight, grid, derivative, shape, dest):
    """Add one node in s (or t) of the charge moments or their slopes.

    At fixed s (or t) and phi the source moves along the unit radial by
    db on the cylinder and t db on an annulus. Neither measure depends on b.
    """
    k, annulus = pair.k, pair.inner > 0
    n, modes = grid.shape[0], 2 * pair.m + 1
    radius = _radius(pair, u)
    scale = weight / (4 * pi * n)
    if annulus:
        shapes(u, shape)
        scale *= pair.inner
    for j in range(n):
        f = grid[j]
        normal = add(mul(ring.e, f[1]), mul(ring.f, f[2]))
        source = add(ring.p, mul(normal, radius))
        value = 0.0
        gradient = (0.0, 0.0, 0.0)
        for q in range(nodes.shape[0]):
            x = sub(read(nodes[q]), source)
            r2 = norm2(x)
            if not r2 > 0:
                raise ValueError("coincident shell and triangle points")
            r = sqrt(r2)
            g = nodes[q, 3] / r
            if k > 0:
                phase = k * r
                factor = cos(phase)
                if derivative:
                    factor += phase * sin(phase)
                g *= factor
            if derivative:
                gradient = sub(gradient, mul(x, g / r2))
            else:
                value += g
        if derivative:
            for axis in range(3):
                _spread(dest[axis], gradient[axis] * scale, annulus, shape, f, modes, u)
            outward = -dot(gradient, normal) * (u if annulus else 1.0)
            _spread(dest[3], outward * scale, annulus, shape, f, modes, u)
        else:
            _spread(dest[0], value * scale, annulus, shape, f, modes, u)


@kernel
def faces(xyz, labels, tri, magnetic, tube, k, shift, order, gauss, derivative, out):
    """Add half-edge reactions with tube currents to out[plane, row, column].

    xyz holds the vertices of each triangle and labels its signed one-based
    edge numbers, zero for none. tube is (mesh, unknowns, a, m) followed by
    the six arrays of the vector and charge lifts. Magnetic rows follow the
    electric rows. tri has rows of three barycentric coordinates and a
    weight, gauss holds nodes then weights on [0, 1].
    """
    mesh, unknowns, a, m, rv, cv, vv, rd, cd, vd = tube
    count, parts = (3 if derivative else 1), (2 if magnetic else 1)
    nx, ny, p = xyz.shape[0], mesh.shape[0], 2 * m + 1
    nt = out.shape[1] // parts
    if not (
        nx >= 1
        and xyz.shape[1] == 3
        and xyz.shape[2] == 3
        and labels.shape[0] == nx
        and labels.shape[1] == 3
        and ny >= 1
        and mesh.shape[1] == 16
        and tri.shape[0] >= 1
        and tri.shape[1] == 4
        and gauss.shape[0] == 2
        and gauss.shape[1] >= 1
        and shift.shape[0] == 3
        and m >= 0
        and p + 2 <= WIDTH
        and a > 0
        and k > 0
        and nt >= 1
        and out.shape[0] == count
        and out.shape[1] == parts * nt
        and out.shape[2] == unknowns
    ):
        raise RuntimeError("round tube mutual assembly failed")
    lift = projection(ny, unknowns, m, rv, cv, vv, rd, cd, vd)
    offset = read(shift)
    cache = grids()
    stack = np.empty((_STACK_ROWS, _ROW))
    nodes = np.empty((tri.shape[0], 4))
    moments = np.empty((count, _MOMENTS), dtype=np.complex128)
    v = np.empty((count, parts, 3, 3 * p + 1), dtype=np.complex128)
    d = np.empty((count, parts, 3, p + 1), dtype=np.complex128)
    for i in range(nx):
        corners, center = _centered(xyz[i])
        edges = (int(labels[i, 0]), int(labels[i, 1]), int(labels[i, 2]))
        if max(abs(edges[0]), abs(edges[1]), abs(edges[2])) > nt:
            raise RuntimeError("round tube mutual assembly failed")
        for j in range(ny):
            panel = _local(mesh[j], center, offset)
            pair = Pair(panel, a, 0.0, m, k, order)
            v[:] = 0
            d[:] = 0
            _push(stack, 0, corners[0], corners[1], corners[2], 0.0, panel.length, 0.0, 1.0)
            pending, leaves = 1, 0
            while True:
                pending, ball, radius, s0, ds = _leaf(stack, pending, leaves, pair, tri, nodes)
                if pending < 0:
                    break
                leaves += 1
                for q in range(gauss.shape[1]):
                    s = s0 + ds * gauss[0, q]
                    ring, grid = _ring(pair, ball, radius, s, cache)
                    _tube_sample(
                        pair,
                        corners,
                        edges,
                        nodes,
                        ring,
                        s / panel.length,
                        ds * gauss[1, q],
                        grid,
                        magnetic,
                        moments,
                        v,
                        d,
                    )
            for r in range(3):
                if edges[r] == 0:
                    continue
                index = abs(edges[r]) - 1
                for l in range(count):
                    for part in range(parts):
                        dest = out[l, part * nt + index]
                        project_row(lift, j, v[l, part, r], d[l, part, r], dest)


@kernel
def charges(xyz, tri, mesh, b, m, inner, k, shift, order, gauss, derivative, out):
    """Add real Green moments of each triangle to out[plane, triangle, column].

    With inner=0 the source is the sheet of radius b, with 2m+2 columns
    per panel. Otherwise it is the annulus from inner to b at each end of
    the path, with seven columns per end. Slopes fill four planes, for
    the translation in x, y, z and the radius b.
    """
    annulus = inner > 0
    nx, ny = xyz.shape[0], mesh.shape[0]
    stride = 7 if annulus else 2 * m + 2
    ends = 2 if annulus else ny
    if not (
        nx >= 1
        and xyz.shape[1] == 3
        and xyz.shape[2] == 3
        and ny >= 1
        and mesh.shape[1] == 16
        and tri.shape[0] >= 1
        and tri.shape[1] == 4
        and gauss.shape[0] == 2
        and gauss.shape[1] >= 1
        and shift.shape[0] == 3
        and b > inner >= 0
        and m >= 0
        and 2 * m + 3 <= WIDTH
        and 0 <= k < np.inf
        and out.shape[0] == (4 if derivative else 1)
        and out.shape[1] == nx
        and out.shape[2] == ends * stride
    ):
        raise RuntimeError("sheet and triangle assembly failed")
    offset = read(shift)
    cache = grids()
    stack = np.empty((_STACK_ROWS, _ROW))
    nodes = np.empty((tri.shape[0], 4))
    shape = np.empty(7)
    for i in range(nx):
        corners, center = _centered(xyz[i])
        for j in range(ends):
            panel = _local(mesh[ny - 1 if annulus and j == 1 else j], center, offset)
            if annulus and j == 1:
                end = at(panel, panel.length)
                panel = Panel(end, panel.u, panel.v, panel.length, panel.section)
            pair = Pair(panel, b, inner, 0 if annulus else m, k, order)
            dest = out[:, i, j * stride : (j + 1) * stride]
            extent = 1.0 if annulus else panel.length
            _push(stack, 0, corners[0], corners[1], corners[2], 0.0, extent, 0.0, 1.0)
            pending, leaves = 1, 0
            while True:
                pending, ball, radius, s0, ds = _leaf(stack, pending, leaves, pair, tri, nodes)
                if pending < 0:
                    break
                leaves += 1
                for q in range(gauss.shape[1]):
                    s = s0 + ds * gauss[0, q]
                    ring, grid = _ring(pair, ball, radius, s, cache)
                    u = s if annulus else s / panel.length
                    w = ds * gauss[1, q]
                    _charge_sample(pair, nodes, ring, u, w, grid, derivative, shape, dest)
