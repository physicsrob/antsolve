"""Independent spectral open-tube and Mie solution of the six Rolly et al. patterns."""

from argparse import ArgumentParser
from itertools import product
from math import log10, pi

from ..paired.native import emit

FREQUENCIES = (8700, 9740)  # MHz
GAPS = (5, 10, 20)  # mm, center of feed to nearest surface
EPSILON = (5.7, 5.85, 6.0, 6.15, 6.3)
LOSSES = (0.0, 0.01, 0.02)
SHIFTS = (-0.5, 0.0, 0.5)
ANGLES = tuple(range(0, 181, 10))
L, RHO = 0.009, 0.5 / 9  # half length in metres, tube radius / half length
RADIUS = 0.0095


def tube(k, modes):
    """Even axial currents by reflection symmetry. Uniform voltage across the middle 2 mm."""
    import numpy as np
    from experiments.galerkin import reference as ref

    high = ref.high_integral(k * L, modes, 128 * modes, 16, rho=RHO)
    matrix = ref.operator(k * L, high, 48, rho=RHO)
    drive = ref.excitation(modes, fraction=1 / 9)
    # Average on each current ring and integrate in asin(z/L) by the midpoint rule.
    axial, rings = 4 * modes, 8
    a = pi * ((np.arange(axial) + 0.5) / axial - 0.5)
    phi = np.tile((2 * pi / rings) * np.arange(rings), axial)
    p = L * np.column_stack(
        (RHO * np.cos(phi), RHO * np.sin(phi), np.repeat(np.sin(a), rings))
    )
    weights = (pi * L / axial) * np.cos(a) * np.cos(np.outer(ref.orders(modes), a))
    return matrix, drive, p, weights


def axial_fields(k, p, sign, distance, order):
    """Exact electric-dipole and outgoing spherical waves at two axial receivers."""
    import numpy as np

    r = np.linalg.norm(
        p[:, None, :] - np.outer(distance * sign, [1.0, 0.0, 0.0]), axis=2
    )
    z2 = (p[:, 2, None] / r) ** 2
    direct = sign * (distance / r) * np.exp(-1j * k * (r - distance))
    direct *= 1 - z2 - (1j / (k * r) + 1 / (k * r) ** 2) * (1 - 3 * z2)

    # g_n = x exp(ix) h_n^(2)(x) / i^(n+1), tending to 1 at long range.
    x = k * distance
    g = [1, 1 - 1j / x]
    factors = []
    for n in range(1, order + 1):
        g.append(g[-2] - 1j * (2 * n + 1) * g[-1] / x)
        factors.append((g[-1] + 1j * (n + 1) * g[-2] / x, g[-2]))
    return direct, factors


def project(k, gap, model, order, ranges=None):
    """Factor out material from reaction and far E. Common factor −jηk/(4π) cancels."""
    import numpy as np
    from experiments.physics.mie import sphere
    from experiments.galerkin.reference import ETA

    matrix, drive, points, weights = model
    center = RADIUS + 0.001 * gap
    p = points - [center, 0, 0]

    def integrate(field):
        return weights @ field.reshape(weights.shape[1], -1, field.shape[1]).mean(
            axis=1
        )

    if ranges is None:
        angle = np.deg2rad(np.arange(181))
        unit = np.column_stack((np.cos(angle), 0 * angle, np.sin(angle)))
        pol = np.column_stack((-np.sin(angle), 0 * angle, np.cos(angle)))
        direct = integrate(np.exp(1j * k * (p @ unit.T))) * pol[:, 2]
        factors, spreading = [(1, 1)] * order, 1
    else:
        sign = np.tile([1.0, -1.0], len(ranges))
        unit = np.outer(sign, [1.0, 0.0, 0.0])
        pol = np.outer(sign, [0.0, 0.0, 1.0])
        arm = np.repeat(ranges, 2)
        distance = arm - sign * center
        raw, factors = axial_fields(k, p, sign, distance, order)
        direct = integrate(raw)
        spreading = arm / distance
    waves = sphere._features(
        k, RADIUS, p, np.broadcast_to([0.0, 0.0, 1.0], p.shape), order, ETA
    )
    angular = sphere._harmonics(unit, pol, order)
    x = f = k * RADIUS
    reaction, field = [], []
    for n, (pair, (_, d, v)) in enumerate(zip(waves, angular, strict=True), 1):
        f *= x * x / (4 * n * n - 1)
        scale = 1j**n * np.sqrt((2 * n + 1) * f / (n * (n + 1)))
        for feature, direction, correction in zip(
            pair, (-1j * d, v), factors[n - 1], strict=True
        ):
            b = integrate(feature)
            reaction.append((1j * ETA * k * k / (4 * pi)) * (b @ b.T))
            field.append(scale * (b @ direction.T) * correction)

    def solve(eps, loss):
        # Scaled reflection coefficients alternate TM, TE in the flattened arrays.
        c = sphere._coefficients(x, eps * (1 - 1j * loss), order)[0].T.ravel()
        z = matrix + np.einsum("n,nij->ij", c, reaction)
        current = np.linalg.solve(z, drive)
        far = current @ (direct + np.einsum("n,nij->ij", c, field))
        level = abs(far) * spreading
        return level / max(level)

    return solve


def receivers():
    for mhz in FREQUENCIES:
        k = 2 * pi * mhz / 299.792458
        model = tube(k, 16)
        for gap in GAPS:
            e = project(k, gap, model, 20, ranges=[2.0, 2000.0])(6.0, 0.0)
            yield dict(
                MHz=mhz,
                gap_mm=gap,
                dB_2m=f"{20 * log10(e[0] / e[1]):.7f}",
                dB_2km=f"{20 * log10(e[2] / e[3]):.7f}",
            )


def runs(smoke=False):
    for mhz in FREQUENCIES:
        k = 2 * pi * mhz / 299.792458
        for modes, order in ((16, 20), (32, 32)):
            model = tube(k, modes)
            for gap in GAPS:
                if smoke and gap != 5:
                    continue
                refine = modes == 32
                for shift in (0.0,) if refine or smoke else SHIFTS:
                    solve = project(k, gap + shift, model, order)
                    for eps, loss in (
                        [(6.0, 0.0)] if refine or smoke else product(EPSILON, LOSSES)
                    ):
                        e = solve(eps, loss)
                        yield dict(
                            MHz=mhz,
                            gap_mm=gap,
                            shift_mm=shift,
                            epsilon=eps,
                            loss=loss,
                            modes=modes,
                            order=order,
                            peak_deg=int(e.argmax()),
                            **{f"E{a}": f"{e[a]:.8f}" for a in ANGLES},
                        )
        if smoke:
            break


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--smoke", action="store_true")
    group.add_argument("--range", action="store_true")
    args = cli.parse_args()
    emit(receivers() if args.range else runs(args.smoke))
