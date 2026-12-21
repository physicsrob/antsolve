"""Vary only the angular resolution in the existing rounded line experiment."""

from argparse import ArgumentParser
from dataclasses import replace
import torch

from experiments.lab.bench.model import NOMINAL, STATIONS, solve
from .native import emit


def predictions(order):
    torch.set_num_threads(1)
    for station in STATIONS:
        result = solve(station, replace(NOMINAL, angular=order))
        yield dict(order=order, beta_h=station, **result)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("order", choices=(0, 1), type=int)
    args = parser.parse_args()
    emit(predictions(args.order))
