"""Reproduce the wire, cross-section and synthetic loop studies."""

import argparse
from math import pi

import numpy as np
import torch

from .loop import loop
from .reference import measure, precise, radial, scaled, solid_ratio
from .section import annulus, differential_estimate, pair, volume_loss
from .solid import MU0, RADIUS, SIGMA, frequency, matched, physical, shipped


def branches(check):
    edges = (8, 32, 48, 110)
    u = np.logspace(-8, 6, 2001)
    z = measure(matched, u)[0]
    err = abs(z / scaled(u) - 1).max()
    print(f"Scaled Bessel relative error {err:.3g}")
    if check:
        np.testing.assert_array_less(err, 2e-14)
        np.testing.assert_array_less(0, z.real)
        np.testing.assert_array_less(0, z.imag)
        f = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
        dc = physical(f, RADIUS, SIGMA)
        slope = torch.autograd.grad(dc.imag, f)[0].item()
        np.testing.assert_allclose(dc.item(), 1 / (pi * RADIUS**2 * SIGMA), rtol=1e-14)
        np.testing.assert_allclose(slope, MU0 / 4, rtol=1e-14)

    near = [v * (1 + h) for v in edges for h in (-1e-10, 0.0, 1e-10)]
    samples = np.unique(np.r_[np.logspace(-8, 6, 81), near])
    ref = np.array([precise(v) for v in samples]).T
    print("Max absolute errors divided by |Z| in Z, f Z_f, a Z_a, sigma Z_sigma")
    for law in (shipped, matched):
        values = measure(law, samples)
        errors = (abs(values - ref) / abs(ref[0])).max(axis=1)
        print(law.__name__, *(f"{e:.5g}" for e in errors))
        if check and law is matched:
            np.testing.assert_array_less(errors, 2e-14)
    for edge in (8, 110):
        h = np.array([1e-5, 1e-8, 1e-12])
        u = edge * (1 + np.r_[-h, h])
        print(f"u {edge}    {frequency(edge):.8f} Hz")
        for law in (shipped, matched):
            values = measure(law, u)
            r = values[0].real
            reactance = values[0].imag
            jr = r[3:] / r[:3] - 1
            jx = reactance[3:] / reactance[:3] - 1
            print(law.__name__, "relative R step", *(f"{j:.9g}" for j in jr))
            print("relative X step", *(f"{j:.9g}" for j in jx))
            for side in (2, 5):
                elasticity = values[1:, side].real / r[side]
                print(f"R {r[side]:.10f} ohm/m, log slopes", *(f"{s:.9f}" for s in elasticity))
            if check and law is matched:
                np.testing.assert_array_less(abs(jr), 3 * h)
                np.testing.assert_array_less(abs(jx), 3 * h)
            elif check:
                target = -1.191e-7 if edge == 8 else -0.0064177646
                np.testing.assert_allclose(jr[-1], target, rtol=1e-4)
    f = torch.tensor(frequency(110), dtype=torch.float64)
    print("At the upper switch, matched and SI in ohm/m")
    print(*(law(f, RADIUS, SIGMA).item() for law in (matched, physical)))


def tubes(check):
    print("Tube b/a, DC resistance error, R and X over the solid values at u=110")
    errors = []
    for bore in (0.5, 0.9, 0.99):
        dc = annulus(0.01, bore).real * (1 - bore**2) - 1
        tube = annulus(110, bore)
        solid = solid_ratio(110)
        print(bore, f"{dc:.3g}", f"{tube.real/solid.real:.9g}", f"{tube.imag/solid.imag:.9g}")
        if check:
            np.testing.assert_array_less(abs(dc), 2e-10)
            np.testing.assert_array_less(0, [tube.real, tube.imag])
            thick = annulus(1e4, bore)
            np.testing.assert_allclose(thick, solid_ratio(1e4), rtol=1e-12)
            for u in (0.01, 1, 8, 110):
                errors.append(abs(annulus(u, bore) / radial(u, bore) - 1))
    if check:
        print(f"Largest relative annulus error vs radial integration {max(errors):.3g}")
        np.testing.assert_array_less(errors, 2e-12)


def pairs(check):
    print("u    x     L differential, dL/dx, L common, dL/dx")
    power_errors = []
    slopes = []
    for x in (1.01, 1.1, 2):
        for u in (1, 8, 10, 110, 1000, 1e6):
            d, c = (pair(u, x, sign) for sign in (-1, 1))
            print(u, x, *(f"{v:.9g}" for v in (d.multiplier, d.dx, c.multiplier, c.dx)))
            if check and x == 2 and u == 10:
                # Dwight (1923), section VIII worked example s/a = 4, b = 10.
                np.testing.assert_allclose([d.multiplier, c.multiplier], [1.129, 1.101], atol=0.002)
            if check and u <= 110:
                for sign, result in ((-1, d), (1, c)):
                    for value in (result.flux, volume_loss(u, result.electric, 64)):
                        power_errors.append(abs(value / result.multiplier - 1))
                    for relative in (1e-4, 5e-5):
                        h = (x - 1) * relative
                        plus = pair(u, x + h, sign).multiplier
                        minus = pair(u, x - h, sign).multiplier
                        slopes.append(abs((plus - minus) / (2 * h) / result.dx - 1))
        if check:
            # Last row is the high-conductivity control at u = 1e6.
            y = np.sqrt(x**2 - 1)
            np.testing.assert_allclose([d.multiplier, d.dx], [x / y, -1 / y**3], rtol=2e-4)
            # Smith (1972), Table I, two conductors, three printed decimals.
            smith = {1.1: 0.299, 2: 0.116}
            if x in smith:
                np.testing.assert_allclose(c.multiplier - 1, smith[x], atol=0.0005)
    if check:
        print(f"Largest relative power disagreement {max(power_errors):.3g}")
        np.testing.assert_array_less(power_errors, 1e-10)
        print(f"Largest relative dx disagreement vs differencing {max(slopes):.3g}")
        np.testing.assert_array_less(slopes, 3e-7)


def estimates(check):
    grid = (1.01, 1.015, 1.02, 1.05, 1.1, 1.25, 1.5, 2, 3, 5)
    depths = np.unique(np.r_[np.logspace(-1, 3, 41), 2, 3, 4, 8, 32, 110])
    rows = []
    for x in grid:
        for u in depths:
            full = pair(u, x, -1)
            coarse = pair(u, x, -1, 72)
            short = pair(u, x, -1, 8)
            values = np.array(
                [
                    [coarse.multiplier, coarse.dx],
                    differential_estimate(u, x, 1),
                    differential_estimate(u, x, 8),
                    differential_estimate(u, x, 24),
                    [short.multiplier, short.dx],
                ]
            )
            errors = abs(values / [full.multiplier, full.dx] - 1)
            rows.append((x, u, *errors.ravel()))
    a = np.array(rows)
    print(f"Max relative errors on {len(rows)} pairs, L and dL/dx, (x, u) at each maximum")
    for index, name in enumerate(("72 vs 96", "radius", "through 8", "through 24", "8 vs 96")):
        for j, quantity in enumerate(("L", "dL/dx")):
            column = 2 + 2 * index + j
            row = a[a[:, column].argmax()]
            print(f"{name}  {quantity}  {row[column]:.6g}  ({row[0]:g}, {row[1]:.6g})")
    if check:
        np.testing.assert_array_less(a[:, 2:4].max(axis=0), [1e-8, 2e-7])
        np.testing.assert_array_less(a[:, 6:8].max(axis=0), [3e-4, 6e-3])


def antenna(check):
    print("Loop cuts, law, +/- side, R and X (ohm), heat and radiation (uW), power residual")
    f0 = frequency(110)
    for cuts in (1, 2, 4):
        for law in (shipped, matched):
            resistance = []
            for side in (-1, 1):
                f = f0 * (1 + side * 1e-8)
                p = loop(f, law, cuts)
                resistance.append(p.impedance.real)
                print(
                    cuts,
                    law.__name__,
                    side,
                    f"{p.impedance.real:.10f}",
                    f"{p.impedance.imag:.8f}",
                    f"{1e6 * p.heat:.9f}",
                    f"{1e6 * p.radiation:.9f}",
                    f"{p.balance:.3g}",
                )
                if check:
                    np.testing.assert_array_less(abs(p.wire_error), 2e-10)
                    np.testing.assert_array_less(abs(p.balance), 1e-6)
                    np.testing.assert_array_less(0, [p.impedance.real, p.heat, p.radiation])
            change = resistance[1] / resistance[0] - 1
            print(f"Relative R change {change:.9g}")
            if check and law is shipped:
                np.testing.assert_allclose(change, -0.00595079, rtol=1e-4)
            elif check:
                np.testing.assert_array_less(abs(change), 1e-7)
    if check:
        # Only quadrature order changes from the last row.
        fine = loop(f, law, cuts, order=12)
        np.testing.assert_allclose([p.heat, p.radiation], [fine.heat, fine.radiation], rtol=1e-9)


if __name__ == "__main__":
    parts = {"wire": (branches, tubes), "pair": (pairs, estimates), "loop": (antenna,)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part", choices=parts, help="run only one part")
    parser.add_argument(
        "--check", action="store_true", help="verify controls and refine quadrature"
    )
    args = parser.parse_args()
    for part in (args.part,) if args.part else parts:
        for study in parts[part]:
            study(args.check)
