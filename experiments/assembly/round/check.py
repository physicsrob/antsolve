"""Compare sparse current lifts and integrate a local surface continuity law."""

import json

import numpy as np
from scipy.sparse import csr_matrix

from experiments.bends import geometry, surface
from antsolve.solvers.joint import round as wire


def compare_lifts():
    """Hold geometry fixed and compare with the earlier bend calculation."""
    count = entries = 0
    worst = 0.0
    for tube in (geometry.straight(), geometry.bend(), geometry.doublet(exchange=1.0)):
        for m in (0, 2, 5, 9):
            fixed = wire.snapshot(
                wire.RoundTube(
                    tube.a,
                    m,
                    tube.origin,
                    tube.tangent,
                    tube.e1,
                    tube.e2,
                    tube.curvature,
                    tube.length,
                    tube.section,
                    tube.joint,
                )
            )
            reference = surface._maps(tube, m, True)
            for (i, j, x), expected in zip(wire.triplets(fixed, tube.k), reference, strict=True):
                assert expected.shape[1] == fixed.n
                actual = csr_matrix((x, (i, j)), shape=expected.shape)
                np.testing.assert_array_equal(actual.indptr, expected.indptr)
                np.testing.assert_array_equal(actual.indices, expected.indices)
                np.testing.assert_allclose(actual.data, expected.data, rtol=1e-14, atol=0)
                count += 1
                entries += actual.nnz
                worst = max(worst, float(np.max(abs(expected.data - actual.data))))
    return dict(matrices=count, entries=int(entries), maximum_absolute_difference=worst)


def _basis(phi, m):
    items = [np.ones_like(phi)]
    for i in range(1, m + 1):
        items.extend([np.cos(i * phi), np.sin(i * phi)])
    return np.stack(items, axis=-1)


def _gauss(a, b):
    x, w = np.polynomial.legendre.leggauss(18)
    return a + (b - a) * (1 + x) / 2, (b - a) * w / 2


def patch_balance():
    """Compare physical edge current and surface divergence on a bent patch."""
    k = 6.25
    path = wire.Path((0, 0, -0.03), (0, 0, 1), (1, 0, 0))
    path.line(0.03, 2).arc(0.008, (3, 4, -1), 3).line(0.03, 2)
    t = path.tube(0.001, m=9)
    rng = np.random.default_rng(574)
    j = rng.normal(size=t.n) + 1j * rng.normal(size=t.n)
    v, d = ((a @ j).reshape(t.panels, -1) for a in wire.maps(t, k))

    def geometry_at(i, u, phi):
        center, tangent, e, f = t.frame(i, u)
        n = e * np.cos(phi[..., None]) + f * np.sin(phi[..., None])
        return center + t.a * n, tangent, n

    def density(i, u, phi):
        u, phi = np.broadcast_arrays(u, phi)
        _, tangent, n = geometry_at(i, u, phi)
        # Differentiate positions independently to obtain oriented boundary
        # measures and area. The metric below belongs to the current density.
        step = 3e-4

        def diff(du, dp):
            def pos(h):
                return geometry_at(i, u + h * du, phi + h * dp)[0]

            return (pos(-2 * step) - 8 * pos(-step) + 8 * pos(step) - pos(2 * step)) / (12 * step)

        xu, xp = diff(1, 0), diff(0, 1)
        left, right, hoop = np.split(v[i, :-1], 3)
        basis = _basis(phi, t.m)
        h = 1 - t.a * (t.curvature[i, 0] * np.cos(phi) + t.curvature[i, 1] * np.sin(phi))
        axial = (1 - u) * (basis @ left) + u * (basis @ right) + 4 * u * (1 - u) * v[i, -1]
        current = (
            tangent * axial[..., None] + np.cross(tangent, n) * ((basis @ hoop) / h)[..., None]
        ) / (2 * np.pi * t.a)
        divergence = k * ((basis @ d[i, :-1]) + (1 - 2 * u) * d[i, -1]) / (2 * np.pi * t.a * h)
        return (
            np.sum(current * np.cross(n, xp), axis=-1),
            np.sum(current * np.cross(xu, n), axis=-1),
            divergence * np.linalg.norm(np.cross(xp, xu), axis=-1),
        )

    # The boundary follows two azimuths and two partial rings. It straddles
    # the seam between panels 2 and 3. No interior edge enters the line sum.
    a, b = 0.23, 1.95
    phi, wp = _gauss(a, b)
    axial = wp @ (density(3, 0.79, phi)[0] - density(2, 0.33, phi)[0])
    hoop = area = 0j
    for i, start, stop in ((2, 0.33, 1.0), (3, 0.0, 0.79)):
        u, wu = _gauss(start, stop)
        hoop += wu @ (density(i, u, b)[1] - density(i, u, a)[1])
        area += wu @ density(i, u[:, None], phi)[2] @ wp
    relative = abs(axial + hoop - area) / abs(area)
    omitted = abs(axial - area) / abs(area)
    assert relative < 1e-9 and omitted > 1e-3
    return dict(
        net_outward_current_A=[float(x) for x in ((axial + hoop).real, (axial + hoop).imag)],
        integrated_divergence_A=[float(area.real), float(area.imag)],
        relative_error=float(relative),
        relative_error_omitting_side_currents=float(omitted),
    )


if __name__ == "__main__":
    print(json.dumps(dict(lifts=compare_lifts(), patch=patch_balance()), indent=2))
