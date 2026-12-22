"""A local wire check using the installed example's 200 mm air clearance."""

from argparse import ArgumentParser
from pathlib import Path

import torch

from examples.ladder_fed_doublet import installation
from .cuts import WALL, save
from .site_run import read


@torch.no_grad()
def run(folder, factors):
    folder.mkdir(exist_ok=True, parents=True)
    for factor in factors:
        path = folder / f"wire-{factor}.csv"
        if path.exists():
            raise FileExistsError(path)
        port, site, jacket = installation(wire_factor=factor)
        print(
            f"factor {factor}, {port.surface.panels} panels, {site.unknowns} unknowns", flush=True
        )
        result = site.solve(jacket=jacket, epsilon_r=WALL)
        save(path, f"wire_{factor}", "wall", *read(result, port.legs()))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--factors", nargs="+", type=int, default=[1, 2, 4])
    args = parser.parse_args()
    run(args.folder, args.factors)
