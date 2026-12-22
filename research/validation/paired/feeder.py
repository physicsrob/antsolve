"""Infer reflection at the arm plane in Iizuka and King's 1962 two-wire case."""

from argparse import ArgumentParser
from math import pi
from pathlib import Path

import numpy as np
import torch

from experiments.lab.bench.model import (
    FREQUENCY,
    NOMINAL,
    RADIUS,
    SPACING,
    STATIONS,
    WAVELENGTH,
    waves,
)
from antsolve import DefaultSolver
from antsolve.solvers._conventions import K_PER_HZ
from .native import emit, run, verify, wire
from .wires import program


def antenna(phase, count):
    h = phase * WAVELENGTH / (2 * pi)
    x, d = SPACING / 2, NOMINAL.depth
    arm = round((h - x) * count / d)
    cards = [
        wire(1, arm, (-h, 0, 0), (-x, 0, 0), RADIUS),
        wire(2, count, (-x, 0, 0), (-x, 0, -d), RADIUS),
        wire(3, 1, (-x, 0, -d), (x, 0, -d), RADIUS),
        wire(4, count, (x, 0, -d), (x, 0, 0), RADIUS),
        wire(5, arm, (x, 0, 0), (h, 0, 0), RADIUS),
        "GE 0",
        f"FR 0 1 0 0 {FREQUENCY / 1e6}",
        "EX 0 3 1 0 1",
        "XQ",
    ]
    return program(cards)


def leg_currents(report, count):
    """Read physical ampere currents in the orientation of each leg."""
    block = report.split("CURRENTS AND LOCATION")[1].split("***** DATA CARD")[0]
    data = {2: [], 4: []}
    for line in block.splitlines():
        f = line.split()
        if len(f) == 10 and f[0].isdigit() and f[1] in {"2", "4"}:
            data[int(f[1])].append((-float(f[4]), complex(*map(float, f[6:8]))))
    s = NOMINAL.depth * (np.arange(count) + 0.5) / count
    result = []
    for leg in data.values():
        centers, current = zip(*sorted(leg), strict=True)
        if len(centers) != count or not np.allclose(
            centers, s * FREQUENCY / 299.8e6, rtol=0, atol=5.01e-5
        ):
            raise ValueError(
                f"expected {count} centers in wavelengths, got {centers[:3]}"
            )
        result.append(np.array(current))
    return s, result


def terminal(report, count):
    s, (left, right) = leg_currents(report, count)
    if not np.allclose(left, right, rtol=2e-4, atol=1e-8):
        raise ValueError("broken line symmetry")
    current = 0.5 * (left + right)

    def fit(lo, hi):
        use = (s >= lo - 1e-10) & (s <= hi + 1e-10)
        a, b, residual = waves(K_PER_HZ * FREQUENCY, s[use], current[use])
        return -b / a, residual

    gamma, residual = fit(0.090, 0.360)
    near, _ = fit(0.090, 0.270)
    far, _ = fit(0.180, 0.360)
    return dict(
        gamma_re=gamma.real,
        gamma_im=gamma.imag,
        residual=residual,
        window_change=max(abs(near - gamma), abs(far - gamma)),
    )


@torch.no_grad()
def compare(build, smoke=False):
    torch.set_num_threads(1)
    verify(build)
    for count in (36, 24, 45):
        for phase in STATIONS:
            data = antenna(phase, count)
            for method in ("dx", "ek", "default"):
                if method == "default":
                    text = DefaultSolver().simulate(data).listing
                else:
                    text = run(
                        build,
                        [
                            data.replace("\nEX ", "\nEK 0\nEX ")
                            if method == "ek"
                            else data
                        ],
                    )
                yield dict(
                    leg=count, beta_h=phase, solver=method, **terminal(text, count)
                )
            if smoke:
                return


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    emit(compare(args.build, args.smoke))
