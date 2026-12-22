"""The 2019 manual's box antenna with wire and surface refinement varied separately."""

from argparse import ArgumentParser
from itertools import product

from antsolve import DefaultSolver
from experiments.solvers.validation import cube, cube_power
from experiments.solvers.validation.controls import collect, write


def admittance(case):
    return cube.measure(case, (DefaultSolver(),))


def power(case):
    return cube_power.measure(case, (DefaultSolver(),))


def cases():
    return product(cube.measurements(), (11, 21), (8, 16))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--power", action="store_true")
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    if args.power:
        write(collect(power, cube_power.cases(), args.jobs))
    else:
        write(collect(admittance, cases(), args.jobs))
