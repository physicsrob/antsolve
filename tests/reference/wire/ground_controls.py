"""Independent wire-ground checks and an order sweep for the 1981 Guide 10."""

import numpy as np
import torch

from antsolve import parse_program
from antsolve.kernels import Plan, somnec
from antsolve.solvers import sinusoidal
from antsolve.solvers.integrals import assembly, soil
from antsolve.solvers.integrals.windows import pairs
from tests.fixtures import PUBLIC
from tests.reference.ground import (
    OBLIQUE,
    SCREEN,
    SOMMERFELD,
    _Horizontal,
    _Quadrature,
    horizontal,
)

from .overlap import horizontal_reference

GUIDE = PUBLIC / "guide10.nec"


def guide():
    event = parse_program(GUIDE.read_bytes()).executions[-1]
    table = somnec.generate(*event.model.soil, event.model.f)
    return Plan(event.model, kh=None, ground_table=table)


def single_radial(plan, order):
    g = plan.geometry()
    image = pairs(g, torch.tensor([0]), image=True)
    return soil.sommerfeld(plan, image, order)[0].numpy()


def matrix_errors(text, table=None, *, oblique=False):
    """Compare just the ground term after testing, holding the geometry fixed."""
    plan = Plan(parse_program(text).executions[0].model, kh=None, ground_table=table)
    g = plan.geometry()
    trial = sinusoidal._trial(plan, g)
    t = trial.flatten(0, 1)

    def independent(order):
        if oblique:
            return _Quadrature(g, plan.soil, trial, order).image_matrix()
        if table is not None:
            return horizontal_reference(plan, g, trial, order)
        return _Horizontal(plan, g, trial, order).image_matrix()

    ref = independent(36)

    def err(matrix):
        return np.linalg.norm(matrix - ref) / np.linalg.norm(ref)

    image = assembly.fields(plan, g, spectral=False)[1]
    return err(independent(24)), err((t.mH @ image @ t).numpy())


def controls():
    yield "oblique", "GN0", *matrix_errors(OBLIQUE, oblique=True)
    yield "screen", "GN0", *matrix_errors(horizontal(0.24, SCREEN))
    table = somnec.generate(13, 0.005, 299.8)
    for height in (0.24, 0.46, 0.58):
        yield f"horizontal-{height}", "GN2", *matrix_errors(horizontal(height, SOMMERFELD), table)
