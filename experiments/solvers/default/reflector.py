"""Probe the first frequency of the public open reflector with original RP points."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np

import antsolve
from experiments.solvers.default.programs import programs
from experiments.solvers.validation.controls import write
from antsolve.kernels import NEC2 as constants

CASE = "xnec2c-3c6dfb928ae9b3f1"


def sphere_power(observation, stride):
    # The archived points include both azimuth endpoints. Drop 360 degrees.
    theta = observation.points[:37:stride, 0]
    values = observation.values.reshape(73, 37, 2)[:-1:stride, ::stride]
    u = np.cos(np.deg2rad(theta))
    a = np.polynomial.legendre.legvander(u, len(u) - 1)
    target = np.zeros(len(u))
    target[0] = 2
    weights = np.linalg.solve(a.T, target)
    density = np.square(abs(values)).sum(-1).mean(0)
    return np.pi / constants.eta * (weights @ density)


def observations(cache):
    _, _, path, digest = next(item for item in programs(cache) if item[1] == CASE)
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError("unexpected archive digest")
    for n in (0, 8, 16, 24):
        if n:
            sample = data.replace(b"SM 16 16 ", f"SM {n} {n} ".encode())
        else:
            sample = b"".join(
                row for row in data.splitlines(keepends=True) if row[:2] not in (b"SM", b"SC")
            )
        program = antsolve.parse_program(sample)
        if len(program.executions[0].model.patches) != n * n:
            raise ValueError("unexpected reflector size")
        for method in (antsolve.NEC2(), antsolve.DefaultSolver()):
            action = next(method.execute(program))
            (rp,) = action.observations
            a, b = (sphere_power(rp, k) for k in (2, 1))
            (z,) = action.impedances
            yield dict(
                solver=method.name,
                patches=n * n,
                r_ohm=z.real,
                x_ohm=z.imag,
                accepted_w=action.solution.accepted,
                air_w=b,
                angular_change=abs(a / b - 1),
                error=b / action.solution.radiated - 1,
            )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    write(observations(p.parse_args().cache))
