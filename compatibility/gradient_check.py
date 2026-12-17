"""Local differentiability checks on an ordinary, fixed-mesh three-element Yagi."""

import argparse
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import torch

from necneo import parse_program, simulate
from necneo.kernels import NEC2, Plan

# Same five lengths/gaps in metres as the earlier design study. Keep the
# topology and excitation fixed. No approximate quadrature or KH override.
INITIAL = (0.52, 0.49, 0.45, 0.2, 0.2)
TUNED = (0.478581856598, 0.456373981120, 0.449929927198, 0.283082433096, 0.249243558251)


def deck(q):
    lengths, gaps = q[:3], q[3:]
    wires = ["CE"]
    for tag, (length, x) in enumerate(zip(lengths, (0.0, gaps[0], sum(gaps)), strict=True), 1):
        wires.append(f"GW {tag} 21 {x:.12g} 0 {-length/2:.12g} {x:.12g} 0 {length/2:.12g} .001")
    wires += ["GE", "FR 0 1 0 0 299.792458", "EX 0 2 11 0 1", "RP 0 1 1 0 90 0", "EN"]
    return "\n".join(wires) + "\n"


def from_deck(q):
    (result,) = simulate(deck(q)).results
    (z,) = result.impedances
    gain = result.observations[0].pattern.total_db[0]
    return gain + 10 * math.log10(1 - abs((z - 50) / (z + 50)) ** 2)


def from_tensors(plan, q):
    lengths, gaps = q[:3], q[3:]
    x = torch.stack((q.new_zeros(()), gaps[0], gaps.sum()))
    starts = torch.stack((x, torch.zeros_like(x), -lengths / 2), -1)
    ends = torch.stack((x, torch.zeros_like(x), lengths / 2), -1)
    g = plan.geometry(starts=starts, ends=ends)
    _, _, _, abc = plan.solve(g)
    current = (abc[0] + abc[2])[plan.feeds[0]]
    z = 1 / current
    et, ep = plan.field(g, abc, q.new_tensor([90 * NEC2.radians_per_degree]), q.new_zeros(1))
    gain = NEC2.two_pi * (et.abs() ** 2 + ep.abs() ** 2) / (NEC2.eta * 0.5 * current.real)
    return 10 * torch.log10(gain[0] * (1 - abs((z - 50) / (z + 50)) ** 2))


def check_gradients():
    (task,) = parse_program(deck(INITIAL)).executions
    plan = Plan(task.model)
    q = torch.tensor(INITIAL, dtype=torch.float64, requires_grad=True)
    value = from_tensors(plan, q)
    (grad,) = torch.autograd.grad(value, q)
    # Reparse each perturbed deck and use the ordinary API including LU,
    # observations and power. Keep the independently printed decimal fields
    # out of finite differences so the check probes the unrounded solve.
    estimates = []
    for step in (1e-5, 3e-6):
        estimates.append(
            [
                (from_deck(INITIAL + dx) - from_deck(INITIAL - dx)) / (2 * step)
                for dx in step * np.eye(len(INITIAL))
            ]
        )
    return value.item(), grad.numpy(), np.array(estimates)


def _trial():
    """Repeat the bounded five-variable study with the current NEC-2 defaults."""
    (task,) = parse_program(deck(INITIAL)).executions
    plan = Plan(task.model)
    base = torch.tensor(INITIAL, dtype=torch.float64)
    bounds = base.new_tensor([0.045] * 3 + [0.1] * 2)
    q = torch.zeros_like(base, requires_grad=True)
    optimizer = torch.optim.LBFGS(
        [q], max_iter=50, line_search_fn="strong_wolfe", tolerance_change=1e-11
    )
    evaluations = 0

    def closure():
        nonlocal evaluations
        optimizer.zero_grad()
        gain = from_tensors(plan, base + bounds * q.tanh())
        loss = -gain * (math.log(10) / 10)
        loss.backward()
        evaluations += 1
        return loss

    optimizer.step(closure)
    return evaluations, (base + bounds * q.detach().tanh()).tolist()


def _printed_check(printed, q):
    """Only the internally generated three-wire example is sent to Fortran."""
    from experiments.reference.deck import fixed
    from .fortran.driver import invoke
    from .printed.replay import verify_build
    from .reports import read_report

    verify_build(printed)
    # Both programs see identical bytes, including the fixed-field rounding.
    lines = ["CE"]
    for tag, (length, x) in enumerate(zip(q[:3], (0.0, q[3], q[3] + q[4]), strict=True), 1):
        lines.append(fixed(("GW", tag, 21, x, 0, -length / 2, x, 0, length / 2, 0.001)))
    lines += [
        fixed(c)
        for c in (
            ("GE", 0, 0),
            ("FR", 0, 1, 0, 0, 299.792458),
            ("EX", 0, 2, 11, 0, 1),
            ("RP", 0, 1, 1, 0, 90, 0),
            ("EN",),
        )
    ]
    data = ("\n".join(lines) + "\n").encode("ascii")
    with TemporaryDirectory() as work:
        invoke(printed / "nec", data, Path(work), timeout=5)
        if (Path(work) / "nec.stderr").read_bytes():
            raise ValueError("unexpected Fortran diagnostic")
        native = read_report((Path(work) / "nec.stdout").read_text("ascii"))
    (feed,) = (t.rows[0] for t in native.tables if t.kind == "feed")
    (observation,) = (t.rows[0] for t in native.tables if t.kind == "RP")
    if feed[:2] != (2, 32) or observation[:2] != (90.0, 0.0):
        raise ValueError("unexpected feed or direction")
    z = complex(*feed[6:8])
    observed = observation[4] + 10 * math.log10(1 - abs((z - 50) / (z + 50)) ** 2)
    (result,) = simulate(data, dialect="fixed-bz").results
    (candidate,) = result.impedances
    gain = result.observations[0].pattern.total_db[0]
    if abs(candidate - z) > 0.001 or abs(gain - observation[4]) > 0.01:
        raise ValueError("fixed Yagi comparison outside printed precision")
    return dict(
        impedance_ohm=[z.real, z.imag], power_gain_dbi=observation[4], realized_dbi=observed
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--printed", type=Path, help="verified reconstruction build directory")
    args = parser.parse_args(argv)
    value, grad, differences = check_gradients()
    evaluations, final = _trial()
    data = dict(
        geometry_m=final,
        evaluations=evaluations,
        initial_realized_dbi=value,
        final_realized_dbi=from_deck(final),
        gradient_db_per_m=grad.tolist(),
        central_differences_db_per_m=differences.tolist(),
        worst_relative_errors=np.max(abs(differences / grad - 1), axis=1).tolist(),
    )
    if args.printed:
        data["native_initial"] = _printed_check(args.printed.resolve(), INITIAL)
        data["native_final"] = _printed_check(args.printed.resolve(), final)
    print(json.dumps(data, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
