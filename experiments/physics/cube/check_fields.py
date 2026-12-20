"""Independent real-space and Cartesian quadratures for the cylinder prediction."""

import numpy as np
from scipy import fft, special
from .reference import CENTER_M, SIDE_M, Cylinder, tube


def direct(cylinder, points_m, around=12, axial_count=None):
    """Dyadic Green function of z-directed current elements on physical rings."""
    points = np.asarray(points_m)
    length, k, a = (cylinder.dipole.half_length_m, cylinder.dipole.k, cylinder.dipole.radius_m)
    count = len(cylinder.c)
    size = axial_count or (4 * count + 32)
    coeff = np.zeros(size, complex)
    coeff[: 2 * count : 2] = (-1) ** np.arange(count) * cylinder.c / 2
    v = (np.arange(size) + 0.5) * (np.pi / size)
    z = length * np.cos(v)
    dw = fft.dst(coeff, type=3) * (np.pi * length / (size * around)) * np.sin(v)
    field = np.zeros_like(points, dtype=complex)
    for phi in np.arange(around) * (2 * np.pi / around):
        origin = np.column_stack(
            (np.full_like(z, a * np.cos(phi)), np.full_like(z, a * np.sin(phi)), z)
        )
        d = points[:, None, :] - origin
        r = np.linalg.norm(d, axis=-1)
        phase = k * r
        alpha = phase**2 - 1 - 1j * phase
        beta = 3 + 3j * phase - phase**2
        g = dw * np.exp(-1j * phase) / r**3
        field[:, 2] += (g * alpha).sum(axis=1)
        field += np.einsum("iq,iqj->ij", g * beta * d[:, :, 2] / r**2, d)
    return -1j * tube.ETA / (4 * np.pi * k) * field


def cartesian(antenna, center_m=CENTER_M, side_m=SIDE_M, order=12, *, spatial=False):
    """Integrate (S,Tx,Tz) at Cartesian nodes and both sets of opposing faces."""

    def integrate(direction, sign):
        nodes, weights = special.roots_legendre(order)
        v = side_m * nodes / 2
        w = side_m * weights / 2
        axes, ws = [v] * 3, [w] * 3
        if direction is not None:
            axes[direction], ws[direction] = [sign * side_m / 2], [sign]
        points = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
        if spatial:
            e = direct(antenna, points + center_m, around=8)
        else:
            e = antenna.field(points + center_m)
        g = np.einsum("ij,ij->i", e, e)
        factors = np.einsum("i,j,k->ijk", *ws).ravel()
        return antenna.dipole.factor * (factors @ g)

    return np.array([integrate(None, None)] + [integrate(d, -1) + integrate(d, 1) for d in (0, 2)])


def errors(cylinder):
    points = np.array(
        [
            [-0.035, 0.0, 0.115],
            [-0.115, 0.065, 0.195],
            CENTER_M,
            [0.002, 0, 0.25],
            [0.0, 0.002, 0.249],
        ]
    )
    actual = cylinder.field(points)
    count = max(1024, 4 * len(cylinder.c) + 32)
    spatial = direct(cylinder, points, around=64, axial_count=count)
    return np.linalg.norm(actual - spatial, axis=1) / np.linalg.norm(spatial, axis=1)


if __name__ == "__main__":
    print("Relative E at five points, 1024 modes", errors(Cylinder(1024)))
    m = Cylinder(48, matrix_modes=1024)
    cart = cartesian(m, order=10, spatial=True)
    print("Relative S, Tx, Tz from spatial/Cartesian rule, 48 modes", abs(m.slopes() / cart - 1))
