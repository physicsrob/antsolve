"""Free-space reactions of disjoint surfaces, peak exp(+j omega t).

Each triangle uses normalized area and fluxes in amperes. Translation
differentiates only the kernel. The two current shapes move rigidly.
"""

import numpy as np
from numba import njit

from . import kernel
from .geometry import AXES, add, cross, dot, mul, norm, norm2, read, sub
from .radial import radial

_MAX_DEPTH = 40
_MAX_LEAVES = 16384
_UNRESOLVED = (
    "cannot resolve this surface pair. Check for contact and refine triangles "
    "near narrow gaps or at high frequency"
)

# acc[slot, real or imaginary part, field] holds one set of moments per
# translation axis (only slot 0 for values). Keep parts separate in quadrature.
_S, _XY, _X, _Y, _GRAD, _MOMENT, _FIELDS = 0, 1, 2, 5, 8, 11, 14
_EXTRA = 3  # Undifferentiated gradient for the moving free vertex.


@njit
def _add(acc, slot, part, weight, a, b):
    """Normalized double moments of G, G x, G y, G x.y."""
    acc[slot, part, _S] += weight
    acc[slot, part, _XY] += weight * dot(a, b)
    for i in range(3):
        acc[slot, part, _X + i] += a[i] * weight
        acc[slot, part, _Y + i] += b[i] * weight


@njit
def _curl(acc, slot, part, w, x, v):
    """Gradient in the test coordinate and x cross gradient."""
    m = cross(x, v)
    for i in range(3):
        acc[slot, part, _GRAD + i] += v[i] * w
        acc[slot, part, _MOMENT + i] += m[i] * w


@njit
def _field(acc, slot, start):
    re, im = acc[slot, 0], acc[slot, 1]
    return (
        complex(re[start], im[start]),
        complex(re[start + 1], im[start + 1]),
        complex(re[start + 2], im[start + 2]),
    )


@njit
def _faces(xyz):
    """Center once per face. Bisection changes the region, never the current basis."""
    faces = []
    for face in xyz:
        a, b, c = read(face[0]), read(face[1]), read(face[2])
        center = mul(add(add(a, b), c), 1.0 / 3)
        vertices = (sub(a, center), sub(b, center), sub(c, center))
        faces.append((center, (vertices, 1.0)))
    return faces


@njit
def _bound(panel):
    """Return the panel centroid and the radius of its vertices about it."""
    a, b, c = panel[0]
    center = mul(add(add(a, b), c), 1.0 / 3)
    radius = max(norm(sub(a, center)), norm(sub(b, center)), norm(sub(c, center)))
    return center, radius


@njit
def _split(panel):
    """Bisect the longest edge. The children are (p, mid, tip) and (mid, q, tip)."""
    (a, b, c), mass = panel
    p, q, tip = a, b, c
    ab = norm(sub(a, b))
    bc = norm(sub(b, c))
    ca = norm(sub(c, a))
    # A rigid rotation must not change which equal-length edge is split.
    longest = max(ab, bc, ca) * (1.0 - 1e-12)
    if ab < longest:
        if bc >= longest:
            p, q, tip = b, c, a
        else:
            p, q, tip = c, a, b
    mid = mul(add(p, q), 0.5)
    return ((p, mid, tip), 0.5 * mass), ((mid, q, tip), 0.5 * mass)


@njit
def _nodes(panel, quad, nodes):
    """Fill nodes[i] = (offset from the original centroid, weight)."""
    (a, b, c), mass = panel
    for i in range(quad.shape[0]):
        w0, w1, w2 = quad[i, 0], quad[i, 1], quad[i, 2]
        for m in range(3):
            nodes[i, m] = a[m] * w0 + b[m] * w1 + c[m] * w2
        nodes[i, 3] = mass * quad[i, 3]


@njit
def _leaf(dc, k, magnetic, derivative, tn, sn, acc):
    """Tensor quadrature of one resolved panel pair.

    With G = exp(-j k r)/r and d = x-y, grad G = h d and
    Hess G = h Id + q d d^T. Protect the small imaginary parts for kr << 1.
    """
    for i in range(tn.shape[0]):
        x = read(tn[i])
        wx = tn[i, 3]
        for j in range(sn.shape[0]):
            y = read(sn[j])
            d = add(dc, sub(x, y))
            g, h, q = radial(k, wx * sn[j, 3], norm2(d), magnetic, derivative)
            if not derivative:
                _add(acc, 0, 0, g.real, x, y)
                _add(acc, 0, 1, g.imag, x, y)
                if magnetic:
                    _curl(acc, 0, 0, h.real, x, d)
                    _curl(acc, 0, 1, h.imag, x, d)
            else:
                if magnetic:
                    _curl(acc, _EXTRA, 0, h.real, x, d)
                    _curl(acc, _EXTRA, 1, h.imag, x, d)
                for axis in range(3):
                    t = d[axis]
                    _add(acc, axis, 0, h.real * t, x, y)
                    _add(acc, axis, 1, h.imag * t, x, y)
                    if magnetic:
                        e = AXES[axis]
                        dr = add(mul(e, h.real), mul(d, q.real * t))
                        di = add(mul(e, h.imag), mul(d, q.imag * t))
                        _curl(acc, axis, 0, 1.0, x, dr)
                        _curl(acc, axis, 1, 1.0, x, di)


@njit
def _evaluate(dc, k, quad, magnetic, derivative, stack, tn, sn, acc):
    """Integrate the full pair in stack[0] by depth-first bisection."""
    top = 1
    leaves = 0
    while top:
        top -= 1
        target, source, depth = stack[top]
        tc, tr = _bound(target)
        sc, sr = _bound(source)

        # Control the variation of both 1/r and the phase. Check both
        # supports, including skinny tube facets and nearby sheet edges.
        delta = add(dc, sub(tc, sc))
        radius = max(tr, sr)
        if radius > 0.34 * norm(delta) or k * radius > 0.85:
            if depth >= _MAX_DEPTH or top + 4 > len(stack):
                raise ValueError(_UNRESOLVED)
            # Push children in reverse quadrature order.
            if abs(tr - sr) <= 1e-12 * radius:
                # Split both on a tie to preserve reciprocal exchange.
                t0, t1 = _split(target)
                s0, s1 = _split(source)
                stack[top] = (t1, s1, depth + 2)
                stack[top + 1] = (t1, s0, depth + 2)
                stack[top + 2] = (t0, s1, depth + 2)
                stack[top + 3] = (t0, s0, depth + 2)
                top += 4
            elif tr > sr:
                t0, t1 = _split(target)
                stack[top] = (t1, source, depth + 1)
                stack[top + 1] = (t0, source, depth + 1)
                top += 2
            else:
                s0, s1 = _split(source)
                stack[top] = (target, s1, depth + 1)
                stack[top + 1] = (target, s0, depth + 1)
                top += 2
            continue

        leaves += 1
        if leaves > _MAX_LEAVES:
            raise ValueError(_UNRESOLVED)
        _nodes(target, quad, tn)
        _nodes(source, quad, sn)
        _leaf(dc, k, magnetic, derivative, tn, sn, acc)


@njit
def _write(acc, dc, k, x, tmap, y, smap, nt, ns, out):
    """Apply the signed half-edge bases to the integrated moments."""
    target_dielectric = out.shape[1] > nt
    source_dielectric = out.shape[2] > ns
    magnetic = target_dielectric or source_dielectric
    derivative = out.shape[0] == 3
    for axis in range(out.shape[0]):
        re, im = acc[axis, 0], acc[axis, 1]
        scalar = complex(re[_S], im[_S])
        xy = complex(re[_XY], im[_XY])
        gx = _field(acc, axis, _X)
        gy = _field(acc, axis, _Y)
        if magnetic:
            grad = _field(acc, axis, _GRAD)
            moment = _field(acc, axis, _MOMENT)
        for i in range(3):
            r = tmap[i]
            if r == 0:
                continue  # no current crossing an open boundary
            row = abs(r) - 1
            a = x[i]
            if magnetic and derivative:
                # The free source vertex y[j]-dc moves in the test frame.
                correction = sub(_field(acc, _EXTRA, _MOMENT), cross(a, _field(acc, _EXTRA, _GRAD)))
            for j in range(3):
                c = smap[j]
                if c == 0:
                    continue
                col = abs(c) - 1
                sign = 1.0 if (r < 0) == (c < 0) else -1.0
                b = y[j]
                current = (xy - dot(gx, b) - dot(a, gy) + scalar * dot(a, b)) / 4
                # The weak electric test uses the surface divergence on
                # both sides. Each signed half edge has unit total divergence.
                electric = sign * complex(0.0, k) * (current - scalar / (k * k))
                out[axis, row, col] += electric
                if magnetic:
                    # grad G is parallel to x-y, so replace y by x in
                    # grad G cross (y-free). Both vertices use the test frame.
                    free = sub(b, dc)
                    curl = (dot(sub(a, free), moment) + dot(cross(free, a), grad)) / 4
                    if derivative:
                        curl += 0.25 * correction[axis]
                    # Air duality for [J, M/eta] tested by [-E, -eta H].
                    if target_dielectric:
                        out[axis, row + nt, col] -= sign * curl
                    if source_dielectric:
                        out[axis, row, col + ns] += sign * curl
                        if target_dielectric:
                            out[axis, row + nt, col + ns] += electric


@kernel
def assemble(xt, mt, nt, xs, ms, ns, k, shift, quad, dielectric, source_dielectric, derivative):
    """Assemble one value plane or three translation derivative planes."""
    # _geometry supplies nonempty (faces, 3, 3) coordinates and private
    # (faces, 3) labels bounded by nt and ns. _rule supplies four columns.
    targets = _faces(xt)
    sources = _faces(xs)
    offset = read(shift)
    magnetic = dielectric or source_dielectric
    rows = 2 * nt if dielectric else nt
    cols = 2 * ns if source_dielectric else ns
    out = np.zeros((3 if derivative else 1, rows, cols), dtype=np.complex128)

    # At most three pending siblings per two levels, plus the active pair.
    root = (targets[0][1], sources[0][1], 0)
    stack = [root for _ in range(2 * _MAX_DEPTH + 1)]
    tn = np.empty_like(quad)
    sn = np.empty_like(quad)
    acc = np.empty((4, 2, _FIELDS))
    for i, (tc, target) in enumerate(targets):
        for j, (sc, source) in enumerate(sources):
            dc = add(sub(tc, sc), offset)
            acc.fill(0.0)
            stack[0] = (target, source, 0)
            _evaluate(dc, k, quad, magnetic, derivative, stack, tn, sn, acc)
            _write(acc, dc, k, target[0], mt[i], source[0], ms[j], nt, ns, out)
    return out
