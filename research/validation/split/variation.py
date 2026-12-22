"""Independent Maxwell first variations for the two halves of a finite block."""

import csv
import sys

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import LayeredBox, round_dipole
from antsolve.solvers.joint.types import ETA

FREQUENCY = 300e6


def volume(bare, order):
    """At unit peak voltage the two slopes use E.E and E*.E respectively."""
    g, w = np.polynomial.legendre.leggauss(order)
    nodes = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
    weights = 0.02**3 * np.einsum("i,j,k->ijk", w, w, w).ravel()
    for center in (0.06, 0.10):
        xyz = 0.02 * nodes + (center, 0, 0)
        electric, _ = bare.near_field(xyz)
        e = electric.numpy()
        norm = bare.k / ETA
        yield 1j * norm * (weights @ (e * e).sum(1)), 0.5 * norm * (weights @ (abs(e) ** 2).sum(1))


def surface(solver, wire, subdivisions):
    """Differentiate the complete coupled calculation at zero contrast."""
    d = subdivisions
    panel = LayeredBox((0.08, 0, 0), (0.08, 0.04, 0.04), (2 * d, d, d), axis=0, interfaces=(0.08,))
    eps = torch.ones(2, dtype=torch.complex128, requires_grad=True)
    result = solver.solve_surfaces(
        wire, solid=panel, epsilon_r=eps, frequency_hz=FREQUENCY, order=8, mutual_order=7
    )
    # For holomorphic Y, torch's gradient of Re Y is the conjugate of dY/de.
    dy = torch.autograd.grad(result.current.real, eps, retain_graph=True)[0].conj()
    heat = -torch.autograd.grad(result.absorbed_power(order=10), eps)[0].imag
    yield from zip(dy.tolist(), heat.tolist(), strict=True)


def main():
    solver = DefaultSolver()
    wire = round_dipole((0, 0, -0.22), (0, 0, 0.22), radius=0.001, span=0.005, m=0, arm=7, parts=1)
    bare = solver.solve_surfaces(wire, frequency_hz=FREQUENCY, order=8, mutual_order=7)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("method resolution side dG_S dB_S heat_W".split())
    for method, rules in (("volume", (5, 7)), ("surface", (1, 2, 3))):
        for n in rules:
            values = volume(bare, n) if method == "volume" else surface(solver, wire, n)
            for side, (dy, heat) in zip(("near", "far"), values, strict=True):
                out.writerow((method, n, side, dy.real, dy.imag, heat))
                sys.stdout.flush()


if __name__ == "__main__":
    main()
