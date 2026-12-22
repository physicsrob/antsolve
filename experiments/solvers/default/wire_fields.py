"""Check both wire fields against an independent integration of the dyadic Green function."""

import numpy as np
import torch

from experiments.galerkin import flux
from experiments.solvers.validation.controls import write
from antsolve import DefaultSolver, parse_program
from antsolve.solvers.problem import Sampling, Wires


def dipole(n):
    """An explicit free-space image pair with a non-real drive, 1 mm radius."""
    model = parse_program(f"""CE
GW 1 {n} 0 0 0 0 0 .25 .001
GW 2 {n} 0 0 0 0 0 -.25 .001
GE
FR 0 1 0 0 299.792458
EX 0 1 1 0 1 .7
EX 0 2 1 0 -1 -.7
XQ
EN
""").executions[0].model
    sampling = Sampling.from_counts((n, n), 1)
    system = DefaultSolver().prepare(Wires.from_model(model), sampling, model.f * 1e6)
    return system.excite(
        (sampling.voltage_on_segment(1, 1 + 0.7j), sampling.voltage_on_segment(n + 1, -1 - 0.7j))
    )


def error(a, b):
    return float((np.linalg.norm(a - b, axis=-1) / np.linalg.norm(b, axis=-1)).max())


@torch.no_grad()
def study():
    z = np.r_[np.linspace(0.225, 0.26, 191), np.linspace(0, 0.08, 51)]
    for n in (5, 11, 31, 71):
        response = dipole(n)
        for radius in (0.00101, 0.002, 0.004, 0.0095, 0.02, 0.055):
            sites = np.column_stack((np.full_like(z, radius), np.zeros_like(z), z))
            ref, finer = [
                flux.project(response._geometry, [response._abc], sites, order)
                for order in (18, 26)
            ]
            row = dict(segments_per_arm=n, radius_m=radius, samples=len(z))
            for name, a, b in zip(("E", "H"), ref, finer, strict=True):
                row[f"{name}_reference_change"] = error(a[:, 0], b[:, 0])
                row[f"{name}_error"] = error(response.near_field(sites, name), b[:, 0])
            yield row


if __name__ == "__main__":
    write(study())
