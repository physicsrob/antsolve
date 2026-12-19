"""Check a 26-variable gradient and the optimized 14-element Yagi.

Run python -m experiments.integration.yagi > yagi.json with one CPU thread.
"""

from argparse import ArgumentParser
import json

import torch

from examples import yagi_rejection as yagi
from necneo import Galerkin

from .study import Study


def derivatives(mesh, solver):
    """Central differences at three scales for each normalized design variable."""
    x = torch.zeros(26, dtype=torch.float64)

    def loss(at):
        return yagi.objective(at, mesh, solver=solver)[0]

    active = x.clone().requires_grad_()
    gradient = torch.autograd.grad(loss(active), active)[0]
    estimate = []
    for h in (2e-4, 1e-4, 5e-5):
        slopes = [
            (loss(x + h * d) - loss(x - h * d)) / (2 * h) for d in torch.eye(len(x), dtype=x.dtype)
        ]
        estimate.append(torch.stack(slopes))
    coarse = (4 * estimate[1] - estimate[0]) / 3
    fine = (4 * estimate[2] - estimate[1]) / 3
    torch.testing.assert_close(gradient, coarse, rtol=1e-7, atol=1e-6)
    torch.testing.assert_close(gradient, fine, rtol=1e-7, atol=1e-6)
    return dict(
        gradient=gradient.tolist(),
        centered=[e.tolist() for e in estimate],
        worst_relative=[((gradient - e) / gradient).abs().max().item() for e in (coarse, fine)],
    )


def compare(solver, dims, mesh, mhz, angles):
    """Match the full pattern ratios, forward gains and SWR on identical meshes."""

    def response(method):
        return yagi.response(*dims, mesh, mhz, angles, solver=method)

    candidate, installed = response(solver), response(Galerkin())
    difference = []
    for left, right in zip(candidate, installed, strict=True):
        torch.testing.assert_close(left, right, rtol=0, atol=1e-5)
        difference.append((left - right).abs().max().item())
    rejection, gain, swr = candidate
    return dict(
        segments=mesh.segment_count,
        frequencies=len(mhz),
        rear_angles=len(angles) - 1,
        min_rejection_db=rejection.min().item(),
        min_realized_dbi=gain.min().item(),
        max_swr=swr.max().item(),
        max_difference=difference,
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--edges", action="store_true", help="use installed analytical edge integration"
    )
    args = parser.parse_args()
    solver = Galerkin(integration="edges") if args.edges else Study()
    mesh = yagi.mesh(19)
    gradient = derivatives(mesh, solver)
    trials = []

    def trial(*metrics):
        trials.append([v.item() for v in metrics])

    design = yagi.optimize(mesh, on_trial=trial, solver=solver)
    rounded = tuple(d.round() for d in design)
    settings = mesh, yagi.TARGET_MHZ, yagi.TARGET_DEG
    sweep = torch.linspace(430, 440, 41, dtype=torch.float64)
    data = dict(
        torch=torch.__version__,
        **gradient,
        evaluations=len(trials),
        first=trials[0],
        last=trials[-1],
        position_mm=design[0].tolist(),
        length_mm=design[1].tolist(),
        original=compare(solver, (yagi.POSITION_MM, yagi.LENGTH_MM), *settings),
        optimized=compare(solver, design, *settings),
        rounded=compare(solver, rounded, *settings),
        sweep=compare(solver, rounded, yagi.mesh(23), sweep, [0, *range(90, 271)]),
    )
    print(json.dumps(data, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
