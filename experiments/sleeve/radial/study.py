"""Compare radial resolution for localized charge and for driven dipoles."""

import csv
from argparse import ArgumentParser
from pathlib import Path
from unittest.mock import patch

import numpy as np
import torch

from necneo import Modern
from necneo.solvers.joint import Jacket, TubePath, _polarization, _shell

from .profiles import condensed, exact

# Length, span, metal and outer radius in m, then frequency in Hz and ε.
CASES = {
    "long": (20.0, 0.04, 1e-3, 1.5e-3, 7.1e6, 2.3 - 0.01j),
    "short": (0.5, 0.002, 1e-3, 1.5e-3, 285e6, 2.3 - 0.01j),
    "wide": (0.2032, 0.002, 0.315e-3, 1.85e-3, 0.422578 * 299.8e6 / 0.2032, 2.3 - 0.01j),
    "archive": (0.2032, 0.002, 0.315e-3, 1.85e-3, 0.435 * 299.8e6 / 0.2032, 2.3 - 0.1j),
}
HERE = Path(__file__).parent


def metrics(tube, b, full):
    """Keep all traces, axial functions, boundary conditions and couplings fixed."""
    yield "base", condensed(tube, b, 0)
    if full:
        for n in (1, 2, 4, 8):
            yield f"P{n}", condensed(tube, b, n)
        for n in (2, 4, 5, 6):
            yield f"R{n}", condensed(tube, b, n, rational=True)
    yield "limit", exact(tube, b)


def tip(d, h, n):
    """Unit opposite charges immediately under the open end, in metal radius units."""
    tube = (
        TubePath((0, 0, 0), (0, 0, 1))
        .line(h, n)
        .line(h, n)
        .line(64 - 2 * h, 4 * n, grading=3)
        .tube(1, m=0)
    )
    trace = _polarization.trace(tube).numpy()
    gram = _shell.gram(tube, d)
    q = np.zeros(len(gram))
    q[: 2 * n : 2], q[2 * n : 4 * n : 2] = 1 / h, -1 / h
    v = trace.T @ (gram @ q)
    air = q @ gram @ q
    interaction = trace.T @ gram @ trace
    values = {}
    for key, metric in metrics(tube, d, True):
        response = np.linalg.solve(metric + 1.3 * interaction, v)
        values[key] = 2 * np.pi * (air - 1.3 * v @ response)
    limit = values.pop("limit")
    print(f"d={d:.5g} h={h:g} n={n} E={limit:.9f} excess (%)", end=" ")
    for key, value in values.items():
        print(f"{key}={100 * (value / limit - 1):.6g}", end=" ")
    print(flush=True)


def target(name, folder):
    """Obtain the independent Maxwell controls from the archived outputs."""
    if name == "archive":
        with (HERE.parents[1] / "field/axial/levels.csv").open() as stream:
            rows = {r["case"]: r for r in csv.DictReader(stream) if r["level"] == "3"}

        def z(r):
            return 1000 / complex(float(r["G_mS"]), float(r["B_mS"]))

        heat = float(rows["lossy"]["heat_mW"]) / 1000
    else:
        grid = "quartic" if name == "long" else "fine"
        with (folder / f"{name}.csv").open() as stream:
            rows = {r["case"]: r for r in csv.DictReader(stream) if r["grid"] == grid}

        def z(r):
            return complex(float(r["stationary_R"]), float(r["stationary_X"]))

        heat = float(rows["lossy"]["heat_W"])
    return z(rows["bare"]), z(rows["lossy"]), heat


def driven(name, folder):
    length, span, a, b, hz, eps = CASES[name]
    metal, coat, watts = target(name, folder)
    for n, parts in ((12, 4), (24, 8), (40, 24)):
        path = TubePath((0, 0, -length / 2), (0, 0, 1))
        run = (length - span) / 4
        path.line(run, n, grading=3).line(run, n, grading=-3)
        path.line(span, parts, drive=True)
        path.line(run, n, grading=3).line(run, n, grading=-3)
        port = path.port(a, m=0)
        problem = Modern().prepare_surfaces(port, frequency_hz=hz, order=10)
        bare = problem.solve().impedance.item()
        print(f"{name} {port.surface.panels} panels, bare error {1000 * (bare - metal):.5f} mΩ")
        for key, metric in metrics(port.surface, b, n == 40):
            # Swap only the material matrix for the duration of one solve.
            with patch.object(_polarization, "material", return_value=torch.from_numpy(metric)):
                ans = problem.solve(jacket=Jacket(b, eps))
            z = ans.impedance.item()
            heat = ans.jacket_losses[0].item()
            accepted = ans.accepted_power.item()
            np.testing.assert_allclose(
                heat + ans.radiated_power(order=10).item(), accepted, rtol=1e-6
            )
            delta = z - bare
            error = (delta - (coat - metal)) * 1000
            ratio = (heat / accepted) / (watts / (0.5 * (1 / coat).real))
            print(
                f"  {key:>5} shift {delta:.7f} Ω, error {error:.5f} mΩ ({abs(error):.5f}), "
                f"heat {heat * 1e6:.7f} µW ({100 * (heat / watts - 1):+.6f}%), "
                f"per accepted watt error {100 * (ratio - 1):+.6f}%",
                flush=True,
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--targets", type=Path, default=HERE.parent / "axial")
    args = parser.parse_args()
    torch.set_num_threads(1)
    for d, h in ((1.5, 0.5), (1.5, 0.05), (1.85 / 0.315, 0.5), (1.85 / 0.315, 0.05)):
        for n in (12, 24):
            tip(d, h, n)
    for name in CASES:
        driven(name, args.targets)
