"""Independent wire-ground checks and an order sweep for the 1981 Guide 10."""

import csv
import sys
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import torch

from necneo import Galerkin, parse_program
from necneo.kernels import Plan, somnec
from necneo.solvers import sinusoidal
from necneo.solvers.integrals import assembly, soil, source
from necneo.solvers.integrals.pairs import reactions
from necneo.solvers.integrals.windows import pairs
from tests.test_solver_ground_integrals import (
    SCREEN,
    SOMMERFELD,
    _Horizontal,
    horizontal,
)
from tests.test_solver_ground_reflection import OBLIQUE, _Quadrature

from .overlap import horizontal_reference, radial_reference

GUIDE = Path(__file__).resolve().parents[2] / "compatibility/models/free/guide10.nec"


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

    old = sinusoidal._local_fields(plan, g, trial, 12, 8)[1]
    new = assembly.fields(plan, g)[1]
    return err(independent(24)), err((t.mH @ old @ t).numpy()), err((t.mH @ new @ t).numpy())


def controls():
    yield "oblique", "GN0", *matrix_errors(OBLIQUE, oblique=True)
    yield "screen", "GN0", *matrix_errors(horizontal(0.24, SCREEN))
    table = somnec.generate(13, 0.005, 299.8)
    for height in (0.24, 0.46, 0.58):
        yield f"horizontal-{height}", "GN2", *matrix_errors(horizontal(height, SOMMERFELD), table)


def exchange():
    """Replace one contribution at a time in the 78-wire system of Guide 10."""
    plan = guide()
    g = plan.geometry()
    trial = sinusoidal._trial(plan, g)
    t = trial.flatten(0, 1)
    drive = sinusoidal.means(g, trial)[72]

    # The table and Norton correction are normally combined with the
    # constant image. Recover that image on the original receiver grid.
    s, w = sinusoidal._observation(g, 12, cuts=sinusoidal._receiver_cuts(plan, g, None))
    test = sinusoidal._weighted_tests(s, w).mT.to(t.dtype)
    chunks = []
    for i in sinusoidal._slices(plan.n, s.shape[1]):
        y = sinusoidal._response(g, i, s[i], 8, image_plan=plan)
        chunks.append(torch.bmm(test[i], y.flatten(2)))
    field_image = torch.cat(chunks).reshape(3 * plan.n, -1)
    direct, mirror, soil = {}, {}, {}
    for method in ("field", "edges"):
        if method == "field":
            h, extra = sinusoidal._local_fields(plan, g, trial, 12, 8)
            image, charge = field_image, sinusoidal._charge_potential
        else:
            h, extra = assembly.fields(plan, g)
            image, charge = reactions(g, image=True), source.charge_potential
        direct[method] = sinusoidal._reciprocal(plan, g, h, 12, charge)
        mirror[method] = -plan.sommerfeld.frati * image
        soil[method] = extra - mirror[method]

    for flags in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)):
        a, b, c = ("edges" if bit else "field" for bit in flags)
        matrix = t.mH @ (direct[a] + mirror[b] + soil[c]) @ t
        z = (1 / (drive @ torch.linalg.solve(matrix, drive.conj()))).item()
        if a == b == c:
            run = Galerkin(integration=a).simulate(
                GUIDE.read_bytes(), ground_table=plan.sommerfeld.table
            )
            restart = run.results[-1].impedances[0]
            np.testing.assert_allclose(restart, z, atol=1e-9, rtol=0)
        yield a, b, c, z.real, z.imag


def refinement():
    """Solve the joined geometry directly, keeping all coordinates and trial columns."""
    plan = guide()
    g = plan.geometry()
    trial = sinusoidal._trial(plan, g)
    drive = sinusoidal.means(g, trial)[72]
    ref = radial_reference(plan.sommerfeld.table, 48)
    for mode, orders in (("field", (12, 24)), ("edges", (8, 12, 16, 20, 24))):
        for order in orders:
            if mode == "field":
                tested, _ = sinusoidal.galerkin_map(plan, g, trial, order=order)
                # Recover the soil term alone for the first segment using
                # the exact receiver schedule of the complete geometry.
                s, w = sinusoidal._observation(
                    g, order, cuts=sinusoidal._receiver_cuts(plan, g, None)
                )
                i = slice(0, 1)
                _, extra = sinusoidal._tile(plan, g, i, s[i], 8)
                image = sinusoidal._response(g, i, s[i], 8, image_plan=plan)
                y = (extra + plan.sommerfeld.frati * image)[0, :, 0]
                local = sinusoidal._weighted_tests(s, w)[0].T.to(y.dtype) @ y
                radial = local.numpy()
            else:
                tested, _ = assembly.wire_map(plan, g, trial, order)
                radial = single_radial(plan, order)
            solution = torch.linalg.solve(tested @ trial.flatten(0, 1), drive.conj())
            z = (1 / (drive @ solution)).item()
            yield mode, order, z.real, z.imag, abs(radial - ref).max(), np.linalg.norm(
                radial - ref
            ) / np.linalg.norm(ref)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--guide", action="store_true")
    modes.add_argument("--exchange", action="store_true")
    rows = csv.writer(sys.stdout, lineterminator="\n")
    args = parser.parse_args()
    if args.exchange:
        rows.writerow(("direct", "image", "soil", "r_ohm", "x_ohm"))
        rows.writerows(exchange())
    elif args.guide:
        rows.writerow(
            ("method", "order", "r_ohm", "x_ohm", "max_radial_error_ohm", "radial_norm_error")
        )
        for row in refinement():
            rows.writerow(row)
            sys.stdout.flush()
    else:
        rows.writerow(("case", "ground", "reference_change", "field_error", "edges_error"))
        rows.writerows(controls())
