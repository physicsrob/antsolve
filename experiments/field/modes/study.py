"""Compare every electric basis column before computing reflection or power."""

from csv import writer
from pathlib import Path
import sys

import numpy as np
from scipy.special import ive, spherical_jn

from experiments.assembly.ground.panels import K, PANELS
from experiments.assembly.ground.spectrum import _panel_modes
from antsolve.solvers.joint import mesh, round
from antsolve.solvers.joint._ground_modes import transform
from tests.joint.fixtures import tetrahedron
from tests.joint.test_ground_modes import direct_sheet, direct_tube, rays, sheet


def bessel(tube, k, batch):
    """Horizontal single panel, tangent +x, e1=+z, e2=-y and d=+x.

    This uses Bessel functions on the whole circle. There is no numerical
    quadrature, even when the unobstructed line spans hundreds of cycles.
    """
    length = tube.length.item()
    h = tube.origin[0, 2]
    q = k * batch.u * length / 2
    z = -1j * k * batch.mu * tube.a
    n = np.arange(tube.m + 2)
    # AMOS returns exp(-|Re z|) I_n(z). Restore this factor only after
    # combining it with the decay from the wire centre to the interface.
    radial = ive(n, z[:, None]) * np.exp(abs(z.real) - 1j * k * batch.mu * h)[:, None]
    uniform = length * spherical_jn(0, q)
    bubble = np.divide(
        2 * length * spherical_jn(1, q), q, where=q != 0, out=np.full_like(q, 2 * length / 3)
    )
    out = np.zeros((len(q), 2, tube.n), complex)
    out[:, 0, 0] = -uniform * radial[:, 1]
    out[:, 1, -1] = -batch.mu * bubble * radial[:, 0]
    for m in range(1, tube.m + 1):
        factor = uniform * (tube.a * k / (2 * m))
        lo, hi = radial[:, m - 1], radial[:, m + 1]
        out[:, 1, 2 * m - 1] = batch.u * factor * (lo - hi)
        out[:, 0, 2 * m] = factor * (lo + hi)
    return out


def cases():
    zero = np.zeros(3)
    prop = np.array([1.0, 0.6, 0.0, -0.7])
    mu = np.r_[prop, -1j * np.array([1e-5, 0.2, 1.0, 3.0, 6.0, 10.0, 16.0])]
    b = rays(mu, np.arange(len(mu)) * 0.77)
    tet = tetrahedron()
    closed = mesh.surface(0.03 * tet.points, tet.triangles, closed=True)
    shift = np.array([0.005, -0.017, 0.002])
    for name, plate in (("fan", sheet()), ("closed", closed)):
        yield (
            name,
            plate,
            35.0,
            shift,
            b,
            direct_sheet(plate, 35.0, shift, b, 24),
            direct_sheet(plate, 35.0, shift, b, 40),
        )
    tube = (
        round.Path((0.0, 0.0, 0.005), (1.0, 0.0, 0.0), (0.0, 1.0, 2.0))
        .line(0.025, 1)
        .arc(0.005, (0.0, 1.0, 0.0), 1)
        .arc(0.008, (0.0, 0.0, 1.0), 1)
        .tube(0.004, m=4)
    )
    yield (
        "bend",
        tube,
        80.0,
        zero,
        b,
        direct_tube(tube, 80.0, zero, b, 24, 64),
        direct_tube(tube, 80.0, zero, b, 40, 96),
    )

    # Frozen 300 MHz panel geometry from the previous angular study.
    mu = np.r_[prop, -1j * np.array([1e-4, 0.2, 1.0, 3.0, 10.0, 50.0, 100.0, 150.0])]
    b = rays(mu, np.arange(len(mu)) * 1.035)
    for i, (origin, a, c) in enumerate(PANELS):
        plate = mesh.surface(
            [origin, origin + a, origin + a + c, origin + c], [[0, 1, 2], [0, 2, 3]]
        )
        # The original calculation returns a TE/TM tuple, each with
        # shape (panels, rays). Select one physical panel at a time.
        coarse, fine = (
            np.stack([pol[i] for pol in _panel_modes(b.mu, b.u, *b.d.T, order)], axis=1)[:, :, None]
            for order in (20, 32)
        )
        yield (("flat", "tilted")[i], plate, K, zero, b, coarse, fine)

    tube = (
        round.Path((-0.02, 0.0, 0.00102), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0))
        .line(0.04, 1)
        .tube(0.001, m=9)
    )
    mu = np.r_[prop, -1j * np.array([0.1, 2, 25, 175, 225, 238, 242, 400, 800, 3300, 10000])]
    b = rays(mu, 0.0)
    yield ("cylinder", tube, K, zero, b, None, bessel(tube, K, b))


def write(path):
    with path.open("w", newline="") as f:
        rows = writer(f, lineterminator="\n")
        rows.writerow(
            (
                "geometry",
                "order",
                "directions",
                "unknowns",
                "peak",
                "ref_step",
                "abs_error",
                "scaled_error",
            )
        )
        for name, body, k, shift, b, coarse, fine in cases():
            scale = abs(fine).max(axis=(1, 2))
            peak = scale.max()
            denominator = np.maximum(scale, peak * 1e-10)

            def error(z):
                return (abs(z - fine).max(axis=(1, 2)) / denominator).max()

            refine = "" if coarse is None else error(coarse)
            for order in (6, 10, 16) if name == "bend" else (10,):
                z = transform(body, k, shift, b, order)
                rows.writerow(
                    (name, order, len(scale), body.n, peak, refine, abs(z - fine).max(), error(z))
                )
                print(
                    name, order, "reference step", refine, "scaled difference", error(z), flush=True
                )


if __name__ == "__main__":
    write(Path(sys.argv[1]))
