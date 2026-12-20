"""Print the homogeneous-medium evidence tables or run the focused checks."""

import argparse
from math import pi

import numpy as np

from .controls import FREQ, INNER, OUTER, centered, differentiate, scaling, shrink, zero_loss_step
from .cylinder import MU0, Medium, Tube, gauss, solve
from .spectral import spectral


def measurements(sheet):
    return (
        1 / sheet.admittance.item(),
        1e3 * sheet.accepted.item(),
        1e3 * sheet.flux(INNER, 40).item(),
        1e3 * sheet.flux(OUTER, 16).item(),
    )


def shell(sheet, surface, polar, radial):
    pin = sheet.flux(INNER, surface).item()
    pout = sheet.flux(OUTER, surface).item()
    heat = sheet.absorption(INNER, OUTER, polar, radial).item()
    return 1e3 * (pin - pout), 1e3 * heat, (pin - pout - heat) / heat


def far_excess(sheet):
    """Compare full power to the attenuated leading wave at fixed radii."""
    k = sheet.host.k.item()
    t, w = gauss(24)
    far = sheet.far(2 * t.numpy() - 1)
    prefactor = 2 * pi * (k / (sheet.host.omega * MU0)).real * (w.numpy() @ abs(far) ** 2)
    radii = np.array([INNER, OUTER, 12.8, 25.6])
    full = np.array([sheet.flux(r, 40).item() for r in radii])
    return full / (prefactor * np.exp(2 * k.imag * radii)) - 1


def checks():
    """Numerical regressions and independent controls, all on small systems."""
    for hz, er in [(FREQ, 4), (100e6, 10)]:
        if scaling(hz, er) > 1e-9:
            raise AssertionError("lossless similarity failed")
    # experiments/galerkin/evidence/reference.csv, reference row at 299792458 Hz
    vacuum = spectral(Medium(299792458, 1), 64)
    np.testing.assert_allclose(1 / vacuum.admittance.item(), 85.013336 + 49.357529j, atol=0.005)
    np.testing.assert_allclose(vacuum.far(0), 0.369569 + 0.547182j, atol=1e-6)
    host = Medium(FREQ, 4, 0.008)
    sheet = solve(host, 168)
    np.testing.assert_allclose(sheet.admittance, solve(host, 168, order=22).admittance, rtol=1e-9)
    if host.k.imag >= 0 or not 0 < sheet.flux(OUTER, 16) < sheet.flux(INNER, 32) < sheet.accepted:
        raise AssertionError("expected a passive solution")
    np.testing.assert_allclose(shell(sheet, 32, 32, 14)[2], 0, atol=1e-8)
    reference = spectral(host, 64)
    np.testing.assert_allclose(1 / reference.admittance.item(), 93.296 + 22.737j, atol=0.01)
    np.testing.assert_allclose(measurements(sheet), measurements(reference), rtol=0.007)
    for sheet64, expected in [
        (reference, [0.147218, 0.050908, 0.002928, 0.001462]),
        (spectral(Medium(FREQ, 4, 0.08), 64), [0.577665, 0.177081, 0.009286, 0.004619]),
    ]:
        np.testing.assert_allclose(far_excess(sheet64), expected, atol=1e-6)
    coarse = np.array(shrink(0.008, 0.0005))
    fine = np.array(shrink(0.008, 0.00025))
    np.testing.assert_allclose(coarse / fine, 4, rtol=0.002)
    np.testing.assert_array_less(fine, [2.1e-4, 9e-8])
    z, dz, _, _ = differentiate(0, 168)
    np.testing.assert_array_less(zero_loss_step(1e-4, 168, z, dz), [2e-7, 8e-5])
    _, dz, _, dp = differentiate(0.008, 168)
    fd_z, fd_p = centered(1e-4, lambda h: solve(h, 168))
    np.testing.assert_allclose(fd_z, dz, rtol=2e-7)
    np.testing.assert_allclose(fd_p, dp[:2], rtol=2e-7)


def table(title, header, rows):
    def line(row):
        print("|", " | ".join(str(v) if isinstance(v, str) else f"{v:.9g}" for v in row), "|")

    print(f"\n## {title}\n")
    line(header.split("|"))
    line(["---"] * (1 + header.count("|")))
    for row in rows:
        line(row)


def resolution():
    for loss in (0, 0.008, 0.08):
        host = Medium(FREQ, 4, loss)
        for n in (168, 336, 672, 1344):
            yield (1e3 * loss, "hats", n, "—", *measurements(solve(host, n)))
        for modes, cutoff in ((64, 4096), (128, 4096), (256, 4096), (256, 8192)):
            s = spectral(host, modes, cutoff=cutoff)
            yield (1e3 * loss, "spectral", modes, cutoff, *measurements(s))


def balance():
    for loss in (0.008, 0.08):
        s = spectral(Medium(FREQ, 4, loss), 128)
        for orders in (
            (12, 12, 6),
            (36, 12, 6),
            (36, 36, 6),
            (36, 36, 12),
            (36, 36, 18),
            (48, 48, 24),
        ):
            yield (1e3 * loss, *orders, *shell(s, *orders))


def integration():
    host = Medium(FREQ, 4, 0.008)
    for order, axial, rings in [
        (8, 3, 5),
        (12, 3, 5),
        (16, 3, 5),
        (22, 3, 5),
        (22, 2, 3),
        (22, 4, 7),
    ]:
        s = solve(host, 168, order=order, axial=axial)
        yield (
            order,
            axial,
            rings,
            1 / s.admittance.item(),
            1e3 * s.flux(INNER, 40, rings=rings).item(),
        )


def slopes():
    for loss in (0, 0.008):
        for n in (168, 336, 672):
            _, dz, p, dp = differentiate(loss, n)
            yield (1e3 * loss, "hats AD", n, *dz, p, *dp)
    for modes in (64, 128, 256):
        dz, dp = centered(1e-4, lambda h: spectral(h, modes))
        s = spectral(Medium(FREQ, 4, 0.008), modes)
        p = (s.flux(OUTER, 16) / s.accepted).item()
        yield (8, "spectral FD", modes, *dz, p, *dp, "—")


def steps():
    z0, dz0, _, _ = differentiate(0, 168)
    _, dz, _, dp = differentiate(0.008, 168)
    for step in (0.01, 0.001, 0.0001):
        fd_z, fd_p = centered(step, lambda h: solve(h, 168))
        yield (
            step,
            *zero_loss_step(step, 168, z0, dz0),
            max(abs(fd_z / dz - 1)),
            max(abs(fd_p / dp[:2] - 1)),
        )


def king():
    # King and Harrison (1960), Table 1, p. 377. Wet earth, er = 10.
    for loss, published in [
        (0, 26.3 + 12.6j),
        (1e-4, 29.4 + 11.8j),
        (5e-4, 41.9 + 9.44j),
        (1e-3, 55.9 + 8.72j),
    ]:
        host = Medium(6e6, 10, loss)
        h = pi / (2 * host.k.item().real)
        for width in (1, 2, 4):
            tube = Tube(2 * h, h / 75, width * h / 75)
            z = [1 / solve(host, n, tube).admittance.item() for n in (600, 1200)]
            yield (1e3 * loss, h, width, published, *z)


def report():
    print("# Uniform medium calculations")
    print(
        "\nGenerated with `python -m experiments.physics.immersion.study`. "
        "See [the method and units](README.md)."
    )
    cases = [(240, 0.665), (150, 4), (100, 10), (30, 80)]
    table(
        "Lossless scaling on 84 intervals",
        "MHz|εr|Largest relative error",
        ((f, er, scaling(f * 1e6, er)) for f, er in cases),
    )
    table(
        "Open cylinder at 150 MHz",
        "σ (mS/m)|Basis|Intervals or modes|Cutoff|Z (Ω)|Accepted (mW)|At 0.35 m (mW)|At 0.80 m (mW)",
        resolution(),
    )
    table(
        "Direct quadrature on 168 intervals",
        "Matrix order|Axial order|Azimuth samples per half ring|Z (Ω)|At 0.35 m (mW)",
        integration(),
    )
    table(
        "Shell with 128 spectral modes",
        "σ (mS/m)|Surface order|Volume polar order|Radial order|Flux drop (mW)|Heat (mW)|Difference / heat",
        balance(),
    )
    table(
        "Shrinking prescribed current",
        "σ (mS/m)|Half length (mm)|Max field error|Max flux error",
        (
            (loss, h, *shrink(loss / 1000, h / 1000))
            for loss in (0, 8, 80)
            for h in (0.5, 0.25, 0.125, 0.0625)
        ),
    )
    table(
        "Gradients of Z and fraction Q crossing 0.80 m",
        "σ (mS/m)|Method|Size|∂Z/∂εr|∂Z/∂σ|Q|∂Q/∂εr|∂Q/∂σ|∂Q/∂r",
        slopes(),
    )
    table(
        "Relative slope errors on 168 intervals",
        "Step|Vacuum sweep|One-sided σ|Lossy Z|Lossy Q",
        steps(),
    )
    table(
        "King and Harrison comparison at 6 MHz",
        "σ (mS/m)|h (m)|Span / radius|Table 1 (Ω)|600 intervals (Ω)|1200 intervals (Ω)",
        king(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="run focused numerical checks")
    if parser.parse_args().check:
        checks()
        print("Uniform medium checks passed.")
    else:
        report()
