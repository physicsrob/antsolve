"""Strong-form axial field checks between test locations. See probes.md."""

import numpy as np

from antsolve.kernels import NEC2

_K = NEC2.two_pi


def _array(x):
    return x.detach().cpu().numpy() if hasattr(x, "detach") else np.asarray(x)


def _dot(x, y):
    return np.einsum("ij,ij->i", x, y)


def _moments(z, h, rho, rule, slope=None):
    """Axial integrals of G and (t-z)G, endpoint G and G'/R, optional ∫I'G'/R."""
    x, w = rule
    lower = -h / 2 - z
    upper = h / 2 - z
    r0 = np.hypot(lower, rho)
    r1 = np.hypot(upper, rho)
    g0 = np.exp(-1j * _K * r0) / r0
    g1 = np.exp(-1j * _K * r1) / r1
    d0 = -(1 + 1j * _K * r0) * g0 / r0**2
    d1 = -(1 + 1j * _K * r1) * g1 / r1**2
    # (t-z) dt = R dR. Rationalize R1-R0 to retain accuracy near z=0.
    diff = -2 * h * z / (r1 + r0)
    odd = r0 * g0 * np.expm1(-1j * _K * diff) / (-1j * _K)

    # t=z+rho*sinh(u) absorbs 1/R into the integration measure. A constant
    # bound on panel width works even when the two rings almost coincide.
    lo = np.arcsinh(lower / rho)
    hi = np.arcsinh(upper / rho)
    count = np.maximum(1, np.ceil((hi - lo) / 1.5).astype(int))
    du = (hi - lo) / count
    scalar = np.empty_like(g0)
    radial = np.zeros_like(g0)
    for first in range(0, len(z), 8192):
        block = slice(first, first + 8192)
        start = np.cumsum(count[block]) - count[block]
        rows = np.repeat(np.arange(len(start)), count[block])
        local = np.arange(len(rows)) - start[rows]
        rows += first
        u = lo[rows, None] + du[rows, None] * (local[:, None] + x)
        r = rho[rows, None] * np.cosh(u)
        weight = du[rows, None] * w * np.exp(-1j * _K * r)
        scalar[block] = np.add.reduceat(weight.sum(-1), start)
        if slope is not None:
            t = z[rows, None] + rho[rows, None] * np.sinh(u)
            integrand = -weight * slope(rows, t) * (1 + 1j * _K * r) / r**2
            radial[block] = np.add.reduceat(integrand.sum(-1), start)
    return np.column_stack((scalar, odd, g0, g1, d0, d1, radial))


def _rings(z, h, distance, radius, rule):
    """Average the moments over both circular cross sections of parallel wires."""
    x, w = rule
    # Translation-invariant integrals repeat on aligned, regularly cut spans.
    triples, inverse = np.unique(np.column_stack((z, h, distance)), axis=0, return_inverse=True)
    z, h, distance = triples.T
    result = np.empty((len(z), 7), complex)
    for same in (True, False):
        indices = np.flatnonzero((distance == 0) == same)
        if not indices.size:
            continue
        if same:
            # theta = pi*u²/2. Subdivide near zero for a probe very close
            # to an end in units of radius. Endpoints themselves are excluded.
            gap = np.min(np.abs(abs(z[indices]) - h[indices] / 2))
            if not gap:
                raise ValueError("tube probes must avoid every segment endpoint")
            edges = [1.0]
            while np.pi * radius * edges[-1] ** 2 > gap:
                edges.append(edges[-1] / 2)
            edges = np.array([0.0, *reversed(edges)])
            width = np.diff(edges)[:, None]
            u = edges[:-1, None] + width * x
            weights = (2 * u * width * w).ravel()
            chord = 2 * radius * np.sin(np.pi / 2 * u**2).ravel()
        else:
            # The difference of two independent points on equal rings has
            # a random length and a uniform bearing independent of the length.
            def angles(n):
                return np.sin(np.pi / (2 * n) * (np.arange(n) + 0.5))

            # Scale both periodic rules using the ratio of axis spacing
            # to the maximum transverse chord. Check by raising order.
            ratio = distance[indices].min() / (2 * radius)
            count = max(int(np.ceil(len(x) / 4)), int(np.ceil(2 * len(x) / np.log2(ratio))))
            chord = 2 * radius * angles(max((count + 1) // 2, (len(x) + 3) // 4))
            bearing = angles(count)
            weights = np.full(len(chord) * len(bearing), 1 / (len(chord) * len(bearing)))
        size = max(1, 8192 // len(weights))
        for start in range(0, len(indices), size):
            i = indices[start : start + size]
            if same:
                rho = np.tile(chord, len(i))
            else:
                d = distance[i, None, None]
                r = chord[None, :, None]
                rho = np.sqrt((d - r) ** 2 + 4 * d * r * bearing**2).ravel()
            zz = np.repeat(z[i], len(weights))
            hh = np.repeat(h[i], len(weights))
            values = _moments(zz, hh, rho, rule)
            if same:
                # A probe inside the source span has a -2 log(rho/a)
                # singularity. Its exact angular mean is zero.
                inside = np.abs(zz) < hh / 2
                values[:, 0] += inside * 2 * np.log(rho / radius)
            result[i] = np.einsum("a,iak->ik", weights, values.reshape(len(i), -1, 7))
    return result[inverse]


def residual(plan, g, *, abc=None, endpoints=None, tube=False, fraction=0.25, order=16):
    """Return E_scattered + E_impressed at ±fraction*h in local directions, V/m."""
    if (abc is None) == (endpoints is None) or (tube and abc is not None):
        raise ValueError("supply abc or endpoints, with endpoints required for tube averaging")
    if plan.ground != -1 or plan.m.ge == 1 or plan.m.loads:
        raise ValueError("expected unloaded wires in free space")
    if not 0 <= fraction < 0.5:
        raise ValueError("choose a probe fraction in [0, 0.5)")
    n = plan.n
    c, u, h, a = map(_array, (g.center, g.direction, g.length, g.radius))
    if not n or h.shape != (n,) or a.shape != (n,) or not np.all(a == a[0]) or a[0] <= 0:
        raise ValueError("expected one geometry with a positive common radius")
    x, w = np.polynomial.legendre.leggauss(order)
    rule = ((x + 1) / 2, w / 2)
    i, side, j = np.indices((n, 2, n)).reshape(3, -1)
    delta = c[i] - c[j] + ((2 * side - 1) * fraction * h[i])[:, None] * u[i]
    z = _dot(delta, u[j])
    cross = np.cross(delta, u[j])
    distance = np.linalg.norm(cross, axis=1)
    axial = _dot(u[i], u[j])
    # This form vanishes exactly for identical or opposite local tangents.
    radial = _dot(np.cross(u[i], u[j]), cross)

    if abc is not None:
        values = np.array([_array(v) for v in abc], dtype=complex)
        if values.shape != (3, n):
            raise ValueError("expected three local coefficient arrays")
        constant, sine, cosine = values
        arg = _K * h[:, None] * np.array([-0.5, 0.5])
        ends = (constant + cosine)[:, None] + sine[:, None] * np.sin(arg)
        ends -= 2 * cosine[:, None] * np.sin(arg / 2) ** 2
        deriv = _K * (sine[:, None] * np.cos(arg) - cosine[:, None] * np.sin(arg))

        def slope(rows, t):
            source = j[rows, None]
            return _K * (sine[source] * np.cos(_K * t) - cosine[source] * np.sin(_K * t))

    else:
        ends = _array(endpoints).astype(complex, copy=False)
        if ends.shape != (n, 2):
            raise ValueError("expected two endpoint currents per segment")
        gradient = (ends[:, 1] - ends[:, 0]) / h
        deriv = np.column_stack((gradient, gradient))

        def slope(rows, t):
            return gradient[j[rows, None]]

    if tube:
        if np.any(np.linalg.norm(np.cross(u, u[0]), axis=-1) > 1e-12):
            raise ValueError("tube averaging requires parallel or collinear wires")
        distance[distance <= 1e-13 * max(1, abs(c).max())] = 0
        if np.any((distance > 0) & (distance < 4 * a[0] * (1 - 1e-12))):
            raise ValueError("parallel wire axes must be at least four radii apart")
        radial[:] = 0
        moments = _rings(z, h[j], distance, a[0], rule)
    else:
        moments = _moments(z, h[j], np.hypot(distance, a[0]), rule, slope if radial.any() else None)

    scalar, odd, g0, g1, d0, d1, transverse = moments.T
    # Integrate the axial Hessian by parts twice. I + I''/k² is the
    # constant coefficient for a sinusoidal segment and I for a linear one.
    if abc is not None:
        integral = constant[j] * scalar
    else:
        integral = (ends.mean(1)[j] + gradient[j] * z) * scalar + gradient[j] * odd
    value = axial * _K**2 * integral + radial * transverse
    for sign, edge, green, derivative in ((-1, 0, g0, d0), (1, 1, g1, d1)):
        offset = sign * h[j] / 2 - z
        value += sign * (
            ends[j, edge] * (axial * offset - radial) * derivative - axial * deriv[j, edge] * green
        )
    scattered = -1j * NEC2.eta / (4 * np.pi * _K) * value.reshape(n, 2, n).sum(-1)
    applied = _array(plan.voltage) / h
    return (scattered + applied[:, None]) / g.wavelength.item()
