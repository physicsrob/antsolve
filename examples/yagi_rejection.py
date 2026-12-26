"""Reduce the strongest rear lobe of a 14-element 70 cm Yagi on a 3 m boom.

The starting design uses Martin Steyer's 4 mm rod dimensions (DK7ZB).
https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm
"""

import sys
import time

import torch

from antsolve import DefaultSolver
from antsolve.design import Point, Voltage, mesh_for, wire

# Positions along the boom and tip-to-tip lengths, both in millimetres.
POSITION_MM = torch.tensor(
    [0, 140, 198, 355, 585, 840, 1105, 1380, 1655, 1935, 2215, 2490, 2760, 2980],
    dtype=torch.float64,
)
LENGTH_MM = torch.tensor(
    [336, 324, 306, 301, 295, 292, 288, 286, 284, 283, 283, 284, 286, 283],
    dtype=torch.float64,
)
TARGET_MHZ = torch.tensor([430, 435, 440], dtype=torch.float64)
# +x is forward. Reflection in the xz plane gives the other half of the pattern.
TARGET_DEG = [0, *range(90, 181, 3)]


def yagi(position_mm, length_mm):
    x, half = position_mm / 1000, length_mm / 2000
    rods = {}
    for i, (p, h) in enumerate(zip(x, half, strict=True)):
        if i != 1:
            rods[str(i)] = wire(Point(p, 0, -h), Point(p, 0, h), radius=0.002)

    # Split the driven element at the feed.
    a, b = Point(x[1], 0, -0.006), Point(x[1], 0, 0.006)
    rods["lower"] = wire(Point(x[1], 0, -half[1]), a, radius=0.002)
    rods["upper"] = wire(b, Point(x[1], 0, half[1]), radius=0.002)
    return rods, Voltage(minus=a, plus=b)


def mesh(segments):
    if segments < 3 or segments % 2 == 0:
        raise ValueError("use an odd number of segments per element, at least three")
    rods, feed = yagi(POSITION_MM, LENGTH_MM)
    counts = {name: (segments,) for name in rods}
    # The feed takes one segment. Each arm takes half the remaining segments.
    counts["lower"] = counts["upper"] = (segments // 2,)
    return mesh_for(rods, feed, counts=counts)


def dimensions(u):
    # The end positions stay fixed. Limit travel to keep adjacent elements in order.
    gaps = POSITION_MM.diff()
    travel = 0.36 * torch.minimum(gaps[:-1], gaps[1:])
    move = u.tanh()
    position_mm = POSITION_MM.clone()
    position_mm[1:-1] += travel * move[14:]
    length_mm = LENGTH_MM + 20 * move[:14]
    return position_mm, length_mm


def response(position_mm, length_mm, cuts, mhz, azimuth_deg, *, solver=DefaultSolver()):
    rods, feed = yagi(position_mm, length_mm)
    antenna = solver.solve(rods, feed, mesh=cuts, frequency_hz=mhz * 1e6)
    gain_dbi = 10 * antenna.gain(azimuth_deg=azimuth_deg, elevation_deg=0).log10()
    z = antenna.impedance_ohm
    rho = ((z - 50) / (z + 50)).abs()
    swr = (1 + rho) / (1 - rho)
    realized_dbi = gain_dbi[:, 0] + 10 * (1 - rho.square()).log10()
    rejection_db = gain_dbi[:, :1] - gain_dbi[:, 1:]
    return rejection_db, realized_dbi, swr


def objective(u, cuts, *, solver=DefaultSolver()):
    rejection, forward, swr = response(*dimensions(u), cuts, TARGET_MHZ, TARGET_DEG, solver=solver)
    # Smooth maximum of rear gain relative to forward gain over angles and frequencies.
    worst = 0.6 * torch.logsumexp(-rejection.flatten() / 0.6, dim=0)
    penalty = 30 * (16.45 - forward).clamp_min(0).square().sum()
    penalty = penalty + 25 * (swr - 1.28).clamp_min(0).square().sum()
    return worst + penalty, rejection.min(), forward.min(), swr.max()


def optimize(cuts, on_trial=None, *, solver=DefaultSolver()):
    u = torch.nn.Parameter(torch.zeros(26, dtype=torch.float64))
    optimizer = torch.optim.LBFGS([u], max_iter=44, line_search_fn="strong_wolfe")

    def closure():
        optimizer.zero_grad()
        loss, rejection, forward, swr = objective(u, cuts, solver=solver)
        loss.backward()
        if on_trial is not None:
            on_trial(loss, rejection, forward, swr)
        return loss

    optimizer.step(closure)
    return dimensions(u.detach())


def progress(message):
    print(message, file=sys.stderr, flush=True)


def main():
    start = time.monotonic()
    trial, due = 0, 0.0

    def report(loss, rejection, forward, swr):
        nonlocal trial, due
        trial += 1
        elapsed = time.monotonic() - start
        # Show the first trial, then at most one line every ten seconds.
        if elapsed >= due:
            due = elapsed + 10
            progress(
                f"Trial {trial} at {elapsed:.0f} s, min front/rear {rejection:.2f} dB,"
                f" min realized gain {forward:.2f} dBi, max SWR {swr:.2f}:1"
            )

    low, high = TARGET_MHZ.min(), TARGET_MHZ.max()
    progress(
        f"Searching 26 dimensions at {len(TARGET_MHZ)} frequencies from"
        f" {low:g} to {high:g} MHz. This can take several minutes."
    )
    progress(
        "Each trial is one design the optimizer evaluates and may reject."
        " Min and max are taken over the search frequencies."
    )
    position, length = optimize(mesh(19), on_trial=report)
    progress(
        f"Search ended after {trial} trials at {time.monotonic() - start:.0f} s."
        " The accepted design follows."
    )
    rounded = position.round(), length.round()
    names = ["Reflector", "Driven", *(f"Director {i}" for i in range(1, 13))]
    print("Millimetres from the reflector and tip to tip (driven length includes a 12 mm feed)")
    print("Element        Position    Length")
    for name, x, size in zip(names, *rounded, strict=True):
        print(f"{name:12} {x:10.0f} {size:9.0f}")

    # Check the rounded dimensions on a finer mesh across the design band.
    sweep = torch.linspace(low, high, 41, dtype=torch.float64)
    step_khz = (high - low) * 1000 / (len(sweep) - 1)
    print(f"\n{low:g} to {high:g} MHz in {step_khz:g} kHz steps, horizontal pattern at 1 degree intervals")
    print("Design       Min front/rear    Min realized gain    Max SWR (50 ohms)")
    for label, dims in (("DK7ZB", (POSITION_MM, LENGTH_MM)), ("Redesign", rounded)):
        progress(f"Checking {label} at {len(sweep)} frequencies on the finer mesh")
        rejection, forward, swr = response(*dims, mesh(23), sweep, [0, *range(90, 271)])
        print(
            f"{label:10} {rejection.min():12.2f} dB"
            f" {forward.min():16.2f} dBi {swr.max():13.2f}:1"
        )


if __name__ == "__main__":
    torch.set_num_threads(1)
    main()
