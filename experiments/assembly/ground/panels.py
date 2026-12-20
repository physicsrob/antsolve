"""Spatial test of two electric edge functions. All lengths in metres."""

import numpy as np
from scipy.special import roots_legendre

from ...physics.earth import kernel

K = 6.283185308 * (300 / 299.8)
ETA = 376.73
MEDIA = {
    "air": 1.0,
    "pec": None,
    "soil": 13 - 1j * 59.96 * (299.8 / 300) * 0.005,
    "sea": 81 - 1j * 59.96 * (299.8 / 300) * 5,
}
PANELS = (
    np.array(
        [
            [[-17, -12, 12], [15, 0, 0], [0, 15, 0]],
            [[5, -8, 12], [12, 4, 3], [-3, 11, 9]],
        ]
    )
    * 0.001
)


def samples(panel, order):
    """Position, current times area weight and divergence times area weight.

    The triangle area cancels the unit-flux normalization of the edge.
    Integrate from the opposite vertex to points along the shared diagonal.
    """
    o, a, b = panel
    edge = a + b
    x, w = roots_legendre(order)
    x = (x + 1) / 2
    weight = (np.outer(x * w, w) / 4).ravel()
    triangles = []
    for tip, sign in ((a, 1), (b, -1)):
        delta = (x[:, None, None] * (x[:, None] * edge - tip)).reshape(-1, 3)
        triangles.append((o + tip + delta, sign * weight[:, None] * delta, sign * 2 * weight))
    return tuple(np.concatenate(pair) for pair in zip(*triangles))


def weak(order, *, panels=PANELS):
    """Real free-space work operator, complex mirror reaction and height slope.

    Mirror the geometry and negate the transported electric current, including
    its divergence. The real part of the direct scalar kernel is regular.
    """
    samples_by_panel = [samples(panel, order) for panel in panels]
    n = len(panels)
    free = np.empty((n, n))
    image = np.empty((2, n, n), complex)
    mirror = np.array([1, 1, -1])
    for i, (p, f, df) in enumerate(samples_by_panel):
        for j, (q, g, dg) in enumerate(samples_by_panel):
            charge = np.outer(df, dg) / K**2
            r = np.linalg.norm(p[:, None] - q, axis=-1)
            work = (f @ g.T - charge) * np.sinc((K / np.pi) * r)
            free[i, j] = (ETA * K**2 / (4 * np.pi)) * work.sum()
            delta = p[:, None] - q * mirror
            r = np.linalg.norm(delta, axis=-1)
            reaction = 1j * ETA * K / (4 * np.pi) * (charge - f @ (g * mirror).T)
            reaction *= np.exp(-1j * K * r) / r
            dr = 2 * delta[..., 2] / r
            image[0, i, j] = reaction.sum()
            image[1, i, j] = (reaction * (-1j * K - 1 / r) * dr).sum()
    return free, image


def spatial(eps, order, radial, tail, *, panels=PANELS):
    """Contract the reflected point dyad in the radial frame, both pair orders."""
    basis = [samples(panel, order) for panel in panels]
    n = len(panels)
    z = np.empty((2, n, n), complex)
    for i, (p, f, _) in enumerate(basis):
        for j, (q, g, _) in enumerate(basis):
            delta = p[:, None, :2] - q[:, :2]
            rho = np.linalg.norm(delta, axis=-1)
            a = K * (p[:, None, 2] + q[:, 2])
            b = K * rho
            # At zero horizontal offset rr and phi-phi agree and rz vanishes.
            normal = delta / np.where(rho > 0, rho, 1)[..., None]
            fr = (normal * f[:, None, :2]).sum(axis=-1)
            gr = (normal * g[:, :2]).sum(axis=-1)
            dots = np.stack(
                [
                    fr * gr,
                    f[:, :2] @ g[:, :2].T - fr * gr,
                    np.outer(f[:, 2], g[:, 2]),
                    fr * g[:, 2] - f[:, None, 2] * gr,
                ],
                axis=-1,
            )
            dyad = kernel.image(a, b)
            if eps is not None:
                dyad *= (eps - 1) / (eps + 1)
                dyad += kernel.residual(
                    a,
                    b,
                    eps,
                    order=radial,
                    cutoff=tail / a.min(),
                    scale=min(1, 6 / np.sqrt(abs(eps))),
                )
            z[:, i, j] = np.einsum("pqdi,pqi->d", dyad[:, :, :2], dots)
    z[1] *= 2 * K
    return (ETA * K**2 / (4 * np.pi)) * z
