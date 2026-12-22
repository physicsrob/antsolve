"""Global PEC power check using both deck solvers and the complex RP fields."""

from argparse import ArgumentParser
from itertools import product
from math import pi

import numpy as np

from experiments.integration.study import LineControl
from antsolve import NEC2
from antsolve.kernels import NEC2 as constants

from .controls import collect, write
from .cube import deck

LOCATIONS = (("center", 1140), ("corner", 1180), ("corner", 1200))


def hemisphere(observation, stride):
    """Simpson in polar angle and periodic trapezoids in azimuth. Return W."""
    theta = np.arange(73) * 1.25
    phi = np.arange(144) * 2.5
    np.testing.assert_array_equal(observation.points[:, 0], np.tile(theta, len(phi)))
    np.testing.assert_array_equal(observation.points[:, 1], np.repeat(phi, len(theta)))
    values = observation.values.reshape(len(phi), len(theta), 2)[::stride, ::stride]
    density = (abs(values) ** 2).sum(2).mean(0) / (2 * constants.eta)
    weights = np.ones_like(density)
    weights[1:-1:2] = 4
    weights[2:-1:2] = 2
    angles = np.deg2rad(theta[::stride])
    return 2 * pi * angles[1] / 3 * (weights @ (density * np.sin(angles)))


def measure(case, methods=(NEC2(), LineControl())):
    position, mhz, top, segments = case
    text = deck(position, mhz, top, segments, pattern=True)
    rows = []
    for solver in methods:
        (result,) = solver.simulate(text).results
        solution = result.solution
        if solution.loss or solution.network_loss or solution.accepted <= 0:
            raise ValueError("expected a passive PEC example")
        (obs,) = result.observations
        y = 1000 * sum(p.current * p.voltage.conjugate() for p in solution.ports)
        rows.append(
            dict(
                position=position if top else "bare",
                frequency_mhz=mhz,
                solver=solver.name,
                top=top,
                segments=segments,
                G_mS=y.real,
                B_mS=y.imag,
                accepted_w=solution.accepted,
                **{f"ratio_{72//s}": hemisphere(obs, s) / solution.accepted for s in (4, 2, 1)},
            )
        )
    return rows


def cases():
    for (position, mhz), top, segments in product(LOCATIONS, (0, 11, 21), (8, 16)):
        yield position, mhz, top, segments


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, help="use one BLAS thread per worker")
    write(collect(measure, cases(), parser.parse_args().jobs))
