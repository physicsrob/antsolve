"""Independent outgoing fields from spectral and surface-integral formulations."""

import argparse
import csv
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.special import j0, jv, roots_legendre

from experiments.assembly.feed.geometry import ETA, GAP, K, RADII, Geometry
from experiments.assembly.feed.solve import experiment, sampled
from experiments.assembly.feed.study import GRIDS
from experiments.physics.jacket import spectral


def bare():
    """Open tube with the same 2 mm span. Exact modal transform of its current."""
    ratio = 0.435
    kappa = pi * ratio
    spectrum = spectral.Spectrum(192, 16384)
    matrix = spectrum.impedance(ratio)
    for modes, key in ((96, "span_96"), (192, "span")):
        _, coeff = spectral.response(matrix, 0.002, modes)
        n = spectrum.n[:modes]
        for mu in (0.0, 0.4, 0.8):
            x = kappa * mu
            along = pi * (coeff @ (n * jv(n, x))) / x if mu else pi * coeff[0] / 2
            sine = np.sqrt(1 - mu**2)
            ring = j0(kappa * spectral.RHO * sine)
            field = 1j * ETA * kappa / (4 * pi) * sine * ring * along
            yield [key, mu, field.real, field.imag]


def transform(g, result, mu):
    """Direct 3-D transform of one driven solution in millimetres and amperes."""
    i = 1
    z_in = result.impedance[i, i]
    points, j, m, _, _ = sampled(g, result.currents[:, i : i + 1], 10)
    r, z = points.reshape(-1, 2).T
    jr, jz = (j[:, :, 0, None] * g.tangent[:, None, :]).reshape(-1, 2).T
    s = np.sqrt(1 - mu**2)
    # Explicit 32-azimuth quadrature around every ring. The contribution
    # of a phi-directed magnetic current to the theta projection is cos(phi).
    c = np.cos(2 * pi * np.arange(32) / 32)
    phase = np.exp(1j * K * (mu * z[:, None] + s * r[:, None] * c))
    electric = mu * jr[:, None] * c - s * jz[:, None]
    metal_and_collar = (phase * (electric + m.ravel()[:, None] * c)).sum(axis=0).mean()

    # Integrate a unit current spread over the circular feed volume.
    u, w = roots_legendre(8)
    radial = RADII[i] * (u + 1) / 2
    area = w * (u + 1) / 2
    disk = area @ np.exp(1j * K * s * radial[:, None] * c).mean(axis=1)
    length = GAP / 2 * (w @ np.exp(1j * K * mu * u * GAP / 2))
    return -1j * K * ETA / (4 * pi * z_in) * (metal_and_collar - s * disk * length)


def main(grid):
    g = Geometry(GRIDS[grid])
    _, air, loaded, _ = experiment(g)
    folder = Path(__file__).parent
    control = json.loads((folder.parents[1] / "assembly" / "feed" / f"{grid}.json").read_text())
    rows = list(bare()) if grid == "nominal" else []
    for name, key, result in (("gap", "air", air), ("collar", "loaded", loaded)):
        recorded = complex(*control[key]["impedance"][1][1])
        np.testing.assert_allclose(result.impedance[1, 1], recorded, rtol=1e-8)
        for mu in (0.0, 0.4, 0.8):
            field = transform(g, result, mu)
            rows.append([name, mu, field.real, field.imag])
    output = "references.csv" if grid == "nominal" else "fine.csv"
    with (folder / output).open("w", newline="") as out:
        csv.writer(out, lineterminator="\n").writerows([["case", "mu", "real_V", "imag_V"], *rows])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grid", nargs="?", choices=("nominal", "fine"), default="nominal")
    main(parser.parse_args().grid)
