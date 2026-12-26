"""Self interactions and exterior fields of triangular meshes.

Piecewise linear triangle current moments, normalized by triangle area.
Each signed edge coefficient carries one ampere across the edge.

A moment record is a vector of 14 numbers, real for the static terms and
complex for the smooth remainder. S, XY, X, Y are normalized double moments
of G, G x·y, G x, G y, where x and y are relative to the respective triangle
centroids. GRAD is the gradient in the test coordinate and MOMENT is
x cross gradient.
"""

import cmath
from collections import namedtuple
from math import asinh, atan2, cos, pi, sin, sqrt

import numpy as np
from numba import njit

from . import kernel
from .geometry import add, cross, dot, mul, norm, read, sub

S, XY, X, Y, GRAD, MOMENT, FIELDS = 0, 1, 2, 5, 8, 11, 14

# Vertices are relative to the centroid. Edge i runs from vertex i to i+1,
# with a unit direction and an in-plane outward normal. first is the
# shortest side.
Triangle = namedtuple("Triangle", "center normal vertex edge outward length radius area first")

Wave = namedtuple("Wave", "k0 eps k kk p dp dk")


@njit
def _side(a, b, normal):
    e = sub(b, a)
    length = norm(e)
    edge = mul(e, 1 / length)
    return length, edge, cross(edge, normal)


@njit
def triangle(corners):
    a, b, c = read(corners[0]), read(corners[1]), read(corners[2])
    center = add(add(mul(a, 1 / 3), mul(b, 1 / 3)), mul(c, 1 / 3))
    n = cross(sub(b, a), sub(c, a))
    area = norm(n) / 2
    normal = mul(n, 0.5 / area)
    a, b, c = sub(a, center), sub(b, center), sub(c, center)
    l0, e0, n0 = _side(a, b, normal)
    l1, e1, n1 = _side(b, c, normal)
    l2, e2, n2 = _side(c, a, normal)
    length = (l0, l1, l2)
    first = 0
    if l1 < length[first]:
        first = 1
    if l2 < length[first]:
        first = 2
    radius = max(norm(a), norm(b), norm(c))
    return Triangle(
        center, normal, (a, b, c), (e0, e1, e2), (n0, n1, n2), length, radius, area, first
    )


@njit
def _check(xyz, labels, ne, rule):
    """Bound every index before the unchecked loops."""
    nt = xyz.shape[0]
    if nt < 1 or xyz.shape[1] != 3 or xyz.shape[2] != 3 or labels.shape != (nt, 3):
        raise ValueError("expected three vertices and three edge labels per triangle")
    if not 1 <= ne <= 3 * nt:
        raise ValueError("invalid edge count")
    for i in range(nt):
        for a in range(3):
            if abs(int(labels[i, a])) > ne:
                raise ValueError("invalid edge label")
    if rule.shape[0] < 1 or rule.shape[1] != 4:
        raise ValueError("expected barycentric quadrature rows with a weight")


@njit
def _sample(t, base, rule, q):
    """Offset from the centroid of barycentric node q, counted from vertex base."""
    return add(
        add(mul(t.vertex[base], rule[q, 0]), mul(t.vertex[(base + 1) % 3], rule[q, 1])),
        mul(t.vertex[(base + 2) % 3], rule[q, 2]),
    )


@njit
def _smooth_nodes(mesh, rule):
    """Centroid offsets of the smooth rule, 24 bytes per triangle and node.

    The smooth rule already includes all barycentric permutations.
    """
    nodes = np.empty((len(mesh), rule.shape[0], 3))
    for i in range(len(mesh)):
        t = mesh[i]
        for q in range(rule.shape[0]):
            x = _sample(t, t.first, rule, q)
            for c in range(3):
                nodes[i, q, c] = x[c]
    return nodes


@njit
def _vec(m, start):
    return (m[start], m[start + 1], m[start + 2])


@njit
def _moments(m, weight, x, y):
    m[S] += weight
    m[XY] += weight * dot(x, y)
    for c in range(3):
        m[X + c] += x[c] * weight
        m[Y + c] += y[c] * weight


@njit
def _curl(m, weight, x, v):
    moment = cross(x, v)
    for c in range(3):
        m[GRAD + c] += v[c] * weight
        m[MOMENT + c] += moment[c] * weight


@njit
def _current(m, a, b):
    """Moment of G (x-a)·(y-b)/4 for free vertices a and b."""
    return (m[XY] - dot(_vec(m, X), b) - dot(a, _vec(m, Y)) + m[S] * dot(a, b)) / 4


@njit
def _magnetic(m, a, b):
    # G' is parallel to x-y. Replace y-b with x-b in G' cross (y-b).
    # Both free vertices here are relative to the TEST centroid.
    return (dot(sub(a, b), _vec(m, MOMENT)) + dot(cross(b, a), _vec(m, GRAD))) / 4


@njit
def static_source(r, s, flat, offset, weight, out):
    """Add one test node to the three static moment records out[3, 14].

    Source-side analytic subtraction for 1/R, R and R^3. In-plane gradients
    are minus the edge-normal flux. Normal gradients follow from solid angle.
    The test node sits at r from the source centroid and at offset from its
    own centroid.
    """
    z = 0.0 if flat else dot(r, s.normal)
    d = (sub(s.vertex[0], r), sub(s.vertex[1], r), sub(s.vertex[2], r))
    dist = (norm(d[0]), norm(d[1]), norm(d[2]))
    a = b = c = 0.0
    f = h = u = v = (0.0, 0.0, 0.0)
    for i in range(3):
        n = s.outward[i]
        width = dot(d[i], n)
        lo = dot(d[i], s.edge[i])
        hi = lo + s.length[i]
        p2 = width * width + z * z
        e = 0.0
        if p2 > 0:
            p = sqrt(p2)
            e = asinh(hi / p) - asinh(lo / p)
        x, y = dist[i], dist[(i + 1) % 3]
        ax, by = lo * x, hi * y
        e1 = (by - ax + p2 * e) / 2
        ax *= x * x
        by *= y * y
        e3 = (by - ax + 3 * p2 * e1) / 4
        e5 = (by * y * y - ax * x * x + 5 * p2 * e3) / 6
        a += width * e
        b += width * e1
        c += width * e3
        f = add(f, mul(n, e))
        h = add(h, mul(n, e1))
        u = add(u, mul(n, e3))
        v = add(v, mul(n, e5))
    den = dist[0] * dist[1] * dist[2]
    for i in range(3):
        den += dist[i] * dot(d[(i + 1) % 3], d[(i + 2) % 3])
    angle = 0.0 if z == 0 else 2 * atan2(2 * s.area * z, den)
    a -= angle * z
    b = (b + z * z * a) / 3
    c = (c + 3 * z * z * b) / 5
    scalars = (a, b, c)
    vectors = (h, mul(u, 1 / 3), mul(v, 1 / 5))
    grads = (
        sub(mul(s.normal, -angle), f),
        sub(mul(s.normal, z * a), h),
        sub(mul(s.normal, 3 * z * b), u),
    )
    foot = sub(r, mul(s.normal, z))
    w = weight / s.area
    for i in range(3):
        m = out[i]
        first = add(vectors[i], mul(foot, scalars[i]))
        m[S] += w * scalars[i]
        m[XY] += w * dot(offset, first)
        for axis in range(3):
            m[X + axis] += offset[axis] * (w * scalars[i])
            m[Y + axis] += first[axis] * w
        _curl(m, w, offset, grads[i])


@njit
def short_range(k, r, epsilon):
    """Residual of G after removing the 1/R, R and R^3 terms.

    Returns the scalar, its radial factor (1/R) d(scalar)/dR and the
    derivatives of both with respect to epsilon.

    Stable for |kR| < 0.12, including R = 0. With a = -j k, the mth term
    of exp(aR)/R is a^m R^(m-1)/m!. Form the radial series first, without
    negative powers of R. Its first omitted term is below 2e-18 |k|^3.
    At fixed k0, k^2 = k0^2 epsilon, so d(k^m)/d(epsilon) = m k^m/(2 epsilon).
    """
    a = -1j * k
    scalar = dscalar = a
    radial = dradial = 0j
    term = a * a * a / 6
    for m in range(3, 13):
        if m != 4:
            part = term * (r * r)
            slope = term * (m - 1)
            scalar += part
            radial += slope
            dscalar += part * m
            dradial += slope * m
        term *= a * r / (m + 1)
    return scalar, radial, dscalar / (2 * epsilon), dradial / (2 * epsilon)


# ---- Galerkin interactions within a single surface ------------------------


@njit
def _reverse(m, dc):
    """Convert a reversed pair to test-first coordinates.

    Reversing the Green gradient changes its sign. Its moment also changes
    origin. The difference vector x-y is parallel to grad(G), so
    (x-y) cross grad(G) is zero.
    """
    grad = _vec(m, GRAD)
    moment = sub(cross(dc, grad), _vec(m, MOMENT))
    for c in range(3):
        m[X + c], m[Y + c] = m[Y + c], m[X + c]
        m[MOMENT + c] = moment[c]
        m[GRAD + c] = -grad[c]


@njit
def _direct(a, b, flat, quad, out):
    """Sample a with the collapsed rule and integrate b analytically."""
    d = sub(a.center, b.center)
    # Collapse toward the vertex opposite the shortest side. On a tie,
    # rotating the mesh can change which side is shortest by a few ulps.
    # Average the equivalent rules so rounding cannot select the nodes.
    limit = a.length[a.first] * (1.0 + 1.0e-12)
    ways = 0
    for side in range(3):
        if a.length[side] <= limit:
            ways += 1
    for side in range(3):
        if a.length[side] <= limit:
            for q in range(quad.shape[0]):
                x = _sample(a, side, quad, q)
                static_source(add(d, x), b, flat, x, quad[q, 3] / ways, out)


@njit
def _singular_terms(t, s, same, dc, flat, quad, terms, back):
    # Integrate the larger triangle analytically. For comparable radii
    # average the orientations to avoid dependence on triangle numbering.
    terms[:] = 0.0
    if s.radius >= 2 * t.radius:
        _direct(t, s, flat, quad, terms)
    elif t.radius >= 2 * s.radius:
        _direct(s, t, flat, quad, terms)
        for i in range(3):
            _reverse(terms[i], dc)
    else:
        _direct(t, s, flat, quad, terms)
        if same:
            back[:] = terms
        else:
            back[:] = 0.0
            _direct(s, t, flat, quad, back)
        for i in range(3):
            _reverse(back[i], dc)
            for c in range(FIELDS):
                terms[i, c] = (terms[i, c] + back[i, c]) * 0.5


@njit
def _smooth_terms(
    nodes, i, j, weights, dc, wave, close, dielectric, derivative, loops, value, slope
):
    """Smooth remainder of G in value and of dG/d(epsilon) in slope.

    The two analytic subtractions G and dG/d(epsilon) must be consistent.
    The latter has no 1/R singularity but still contains odd powers of R.
    Returns the gradient of 1/R summed over the nodes of a distant pair.
    """
    value[:] = 0.0
    slope[:] = 0.0
    scale = abs(wave.k)
    a = -1j * wave.k
    half = -0.5 * wave.k0 * wave.k0
    gradient = (0.0, 0.0, 0.0)
    for p in range(weights.shape[0]):
        x = _vec(nodes[i, p], 0)
        for q in range(weights.shape[0]):
            y = _vec(nodes[j, q], 0)
            d = add(dc, sub(x, y))
            r = norm(d)
            w = weights[p] * weights[q]
            if loops and not close:
                gradient = sub(gradient, mul(d, w / (r * r * r)))
            radial = dscalar = dradial = 0j
            if close and scale * r < 0.12:
                scalar, radial, dscalar, dradial = short_range(wave.k, r, wave.eps)
            else:
                z = a * r
                # Without a dielectric the wavenumber is real.
                e = cmath.exp(z) if dielectric else complex(cos(z.imag), sin(z.imag))
                scalar = e / r
                if dielectric:
                    radial = (z - 1) * scalar / (r * r)
                if derivative:
                    dscalar = wave.dk * e
                    dradial = half * scalar
                if close:
                    scalar -= 1 / r + r * (wave.p[1] + r * r * wave.p[2])
                    if dielectric:
                        radial -= (-1 / (r * r) + wave.p[1] + 3 * r * r * wave.p[2]) / r
                    if derivative:
                        dscalar -= r * (wave.dp[1] + r * r * wave.dp[2])
                        dradial -= (wave.dp[1] + 3 * r * r * wave.dp[2]) / r
            _moments(value, w * scalar, x, y)
            # Only the dielectric K block uses the gradient moments.
            if dielectric:
                _curl(value, w * radial, x, d)
            if derivative:
                _moments(slope, w * dscalar, x, y)
                _curl(slope, w * dradial, x, d)
    return gradient


@njit
def _pair_block(
    mesh, nodes, i, j, weights, quad, wave, cutoff, dielectric, derivative, loops,
    static, smooth, block,
):  # fmt: skip
    """Fill block[3, 9] with the local L, K, N entries of triangles i and j.

    The row 3*a+b pairs test vertex a with source vertex b. static[2, 3, 14]
    and smooth[2, 14] are scratch. Returns the static gradient moment.
    """
    t, s = mesh[i], mesh[j]
    dc = sub(t.center, s.center)
    close = norm(dc) < cutoff * (t.radius + s.radius)
    flat = norm(cross(t.normal, s.normal)) < 4e-15 and abs(dot(dc, s.normal)) < 4e-15 * (
        s.radius + t.radius
    )
    singular = static[0]
    value, slope = smooth[0], smooth[1]
    if close:
        _singular_terms(t, s, i == j, dc, flat, quad, singular, static[1])
    gradient = _smooth_terms(
        nodes, i, j, weights, dc, wave, close, dielectric, derivative, loops, value, slope
    )
    if close:
        gradient = _vec(singular[0], GRAD)
    if flat:
        gradient = (0.0, 0.0, 0.0)
    scalar, ds = value[S], slope[S]
    if close:
        for r in range(3):
            scalar += wave.p[r] * singular[r, S]
            if derivative:
                ds += wave.dp[r] * singular[r, S]
    curls = slope if derivative else value
    jk = complex(0.0, wave.k0)
    kk0 = wave.k0 * wave.k0
    for a in range(3):
        for b in range(3):
            va, vb = t.vertex[a], s.vertex[b]
            shifted = sub(vb, dc)
            v = _current(value, va, vb)
            dv = _current(slope, va, vb) if derivative else 0j
            curl = _magnetic(curls, va, shifted) if dielectric else 0j
            if close:
                for r in range(3):
                    part = _current(singular[r], va, vb)
                    v += wave.p[r] * part
                    if derivative:
                        dv += wave.dp[r] * part
                    if dielectric:
                        factor = wave.dp[r] if derivative else wave.p[r]
                        curl += factor * _magnetic(singular[r], va, shifted)

            # The common factor ETA/(4 pi) is applied in Python. L contains
            # the vector and charge contributions, N = epsilon * L. The
            # principal value curl is identically zero on coplanar panels.
            q = 3 * a + b
            # Differentiate the charge term in N analytically. Forming
            # L + eps*L' would subtract two large terms at low frequency.
            if derivative:
                block[0, q] = jk * (dv + (scalar / wave.eps - ds) / wave.kk)
                block[2, q] = jk * (v + wave.eps * dv - ds / kk0)
            else:
                block[0, q] = jk * (v - scalar / wave.kk)
                block[2, q] = jk * (wave.eps * v - scalar / kk0)
            block[1, q] = 0j if flat else curl
    return gradient


@njit
def _loop_moments(t, s, faces, i, j, grad, out):
    # A vertex hat generates n cross grad(hat). Multiplying by triangle
    # area gives minus half the opposite cyclic edge vector. Only the
    # zeroth gradient moment contributes to the two constant currents.
    for a in range(3):
        x = sub(t.vertex[(a + 2) % 3], t.vertex[(a + 1) % 3])
        for b in range(3):
            y = sub(s.vertex[(b + 2) % 3], s.vertex[(b + 1) % 3])
            entry = dot(grad, cross(y, x)) * 0.25
            row, col = faces[i, a], faces[j, b]
            out[row, col] += entry
            out[col, row] += entry


@njit
def _scatter(out, row, col, ne, sign, block, q, dielectric):
    out[row, col] += sign * block[0, q]
    if dielectric:
        out[row, col + ne] += sign * block[1, q]
        out[row + ne, col] -= sign * block[1, q]
        out[row + ne, col + ne] += sign * block[2, q]


@kernel
def assemble(xyz, labels, ne, k0, eps, cutoff, quad, rule, derivative, dielectric, faces, vertices):
    """Return the unscaled self matrix and static vertex-curl moments.

    xyz[nt, 3, 3] holds triangle corners and labels[nt, 3] the signed
    one-based edge unknowns, zero on a free edge. quad and rule are the
    collapsed and smooth barycentric rules with normalized weights. The
    matrix is [L] or [[L, K], [-K, N]] of width ne per block. A positive
    vertex count requests the moments from faces[nt, 3], for a dielectric
    without derivative.
    """
    _check(xyz, labels, ne, rule)
    nt = xyz.shape[0]
    if quad.shape[0] < 1 or quad.shape[1] != 4:
        raise ValueError("expected barycentric quadrature rows with a weight")
    loops = vertices > 0
    if loops:
        if not dielectric or derivative or vertices > 3 * nt or faces.shape != (nt, 3):
            raise ValueError("static loop moments require a closed dielectric surface")
        for i in range(nt):
            for a in range(3):
                if not 0 <= faces[i, a] < vertices:
                    raise ValueError("invalid vertex index")
    else:
        vertices = 0
    k = k0 * cmath.sqrt(eps)
    kk = k0 * k0 * eps
    wave = Wave(
        k0, eps, k, kk,
        (1.0 + 0j, -kk / 2, kk * kk / 24),
        (0j, complex(-k0 * k0 / 2), k0 * k0 * kk / 12),
        -0.5j * k0 * k0 / k,
    )  # fmt: skip
    mesh = [triangle(xyz[i]) for i in range(nt)]
    nodes = _smooth_nodes(mesh, rule)
    weights = np.ascontiguousarray(rule[:, 3])
    static = np.zeros((2, 3, FIELDS))
    smooth = np.zeros((2, FIELDS), dtype=np.complex128)
    block = np.zeros((3, 9), dtype=np.complex128)
    size = 2 * ne if dielectric else ne
    out = np.zeros((size, size), dtype=np.complex128)
    moments = np.zeros((vertices, vertices))

    # Transposition applies to each L, K, N block separately. Skip free
    # edges and symmetrize the diagonal pairs to roundoff.
    for i in range(nt):
        for j in range(i + 1):
            gradient = _pair_block(
                mesh, nodes, i, j, weights, quad, wave, cutoff, dielectric, derivative, loops,
                static, smooth, block,
            )  # fmt: skip
            if loops and i != j:
                _loop_moments(mesh[i], mesh[j], faces, i, j, gradient, moments)
            for a in range(3):
                for b in range(3):
                    x, y = int(labels[i, a]), int(labels[j, b])
                    if x == 0 or y == 0:
                        continue
                    row, col = abs(x) - 1, abs(y) - 1
                    sign = 1.0 if (x < 0) == (y < 0) else -1.0
                    if i == j:
                        sign *= 0.5
                    _scatter(out, row, col, ne, sign, block, 3 * a + b, dielectric)
                    _scatter(out, col, row, ne, sign, block, 3 * a + b, dielectric)
    return out, moments


# ---- Off-surface potentials in free space ---------------------------------
# Only one spatial derivative of G is needed because the electric divergence
# has been integrated by parts.


@njit
def _density(s, labels, index, coeff, start):
    """RWG current on one triangle, J(y) = (y*d-c)/(2*area)."""
    d = 0j
    c = (0j, 0j, 0j)
    for a in range(3):
        label = int(labels[index, a])
        if label == 0:  # Open rim
            continue
        flux = coeff[start + abs(label) - 1] * (1.0 if label > 0 else -1.0)
        d += flux
        c = add(c, mul(s.vertex[a], flux))
    return d, c


@njit
def _potential(s, nodes, index, weights, r, k, work):
    """Moments of G, G y and the gradient of G over one source triangle."""
    close = norm(r) < 5.0 * s.radius
    kk = k * k
    p1, p3 = -kk / 2, kk * kk / 24
    scalar = 0j
    first = grad = (0j, 0j, 0j)
    if close:
        work[:] = 0.0
        static_source(r, s, False, (0.0, 0.0, 0.0), 1.0, work)
        powers = (1.0, p1, p3)
        for i in range(3):
            scalar += powers[i] * work[i, S]
            first = add(first, mul(_vec(work[i], Y), powers[i]))
            grad = add(grad, mul(_vec(work[i], GRAD), powers[i]))
    for q in range(weights.shape[0]):
        y = _vec(nodes[index, q], 0)
        d = sub(r, y)
        u = norm(d)
        if close and k * u < 0.12:
            a, b, _, _ = short_range(complex(k), u, 1.0 + 0j)
        else:
            z = complex(0.0, -k * u)
            a = complex(cos(k * u), -sin(k * u)) / u
            b = (z - 1) * a / (u * u)
            if close:
                a -= 1 / u + u * (p1 + u * u * p3)
                b -= (-1 / (u * u) + p1 + 3 * u * u * p3) / u
        w = weights[q]
        scalar += w * a
        first = add(first, mul(y, w * a))
        grad = add(grad, mul(d, w * b))
    return scalar, first, grad


@njit
def _electric(scalar, first, grad, d, c, kk):
    return add(mul(sub(mul(first, d), mul(c, scalar)), 0.5), mul(grad, d / kk))


@njit
def _rotation(grad, d, c, r):
    # The gradient is parallel to r-y, so replacing y with r is exact.
    return mul(cross(grad, sub(mul(r, d), c)), 0.5)


@njit
def _on_surface(s, r):
    tol = 1e-12 * s.radius
    if abs(dot(r, s.normal)) > tol:
        return False
    for i in range(3):
        if dot(sub(r, s.vertex[i]), s.outward[i]) > tol:
            return False
    return True


@njit
def _half_solid_angle(s, r):
    a, b, c = sub(s.vertex[0], r), sub(s.vertex[1], r), sub(s.vertex[2], r)
    x, y, z = norm(a), norm(b), norm(c)
    den = x * y * z + z * dot(a, b) + x * dot(b, c) + y * dot(c, a)
    return atan2(2 * s.area * dot(r, s.normal), den)


@kernel
def exterior(xyz, labels, ne, k, rule, coeff, obs, check_inside):
    """Return 4πE/η and 4πH in out[point, 0 or 1, 3] for one body.

    coeff stacks the ne electric and ne normalized magnetic edge currents.
    The caller applies the normalization once after accumulating all
    bodies. The smooth nodes take 24 bytes per triangle and rule row.
    """
    _check(xyz, labels, ne, rule)
    nt = xyz.shape[0]
    if coeff.shape[0] != 2 * ne or obs.shape[1] != 3:
        raise ValueError("expected two currents per edge and Cartesian points")
    mesh = [triangle(xyz[i]) for i in range(nt)]
    nodes = _smooth_nodes(mesh, rule)
    weights = np.ascontiguousarray(rule[:, 3])
    flux = np.empty((2, nt), dtype=np.complex128)
    moment = np.empty((2, nt, 3), dtype=np.complex128)
    for i in range(nt):
        for part in range(2):
            d, c = _density(mesh[i], labels, i, coeff, part * ne)
            flux[part, i] = d
            for axis in range(3):
                moment[part, i, axis] = c[axis]
    work = np.zeros((3, FIELDS))
    out = np.empty((obs.shape[0], 2, 3), dtype=np.complex128)
    jk = complex(0.0, k)
    for p in range(obs.shape[0]):
        x = read(obs[p])
        e = h = (0j, 0j, 0j)
        angle = 0.0
        for i in range(nt):
            s = mesh[i]
            r = sub(x, s.center)
            if _on_surface(s, r):
                raise ValueError("observation on a source surface")
            if check_inside:
                angle += _half_solid_angle(s, r)
            scalar, first, grad = _potential(s, nodes, i, weights, r, k, work)
            jd, jc = flux[0, i], _vec(moment[0, i], 0)
            md, mc = flux[1, i], _vec(moment[1, i], 0)
            e = sub(e, mul(_electric(scalar, first, grad, jd, jc, k * k), jk))
            e = sub(e, _rotation(grad, md, mc, r))
            h = sub(h, mul(_electric(scalar, first, grad, md, mc, k * k), jk))
            h = add(h, _rotation(grad, jd, jc, r))
        # Half the signed solid angle totals ±2π inside and zero outside.
        if abs(angle) > pi:
            raise ValueError("observation inside a dielectric")
        for axis in range(3):
            out[p, 0, axis] = e[axis]
            out[p, 1, axis] = h[axis]
    return out
