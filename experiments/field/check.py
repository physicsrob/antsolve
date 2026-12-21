"""Recompute comparisons and convergence decisions from stored numerical evidence."""

from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]

STUDIES = (
    "spectrum.replay",
    "modes.check",
    "reflection.replay",
    "reflection.images",
    "sky.replay",
    "axial.check",
    "gap.compare",
    "flux.check",
    "jacket.compare",
    "check_insulation",
    "wall.check",
    "low.replay",
    "check_earth",
    "check_panel",
)


def run(studies, *, verbose=False):
    """Each replay keeps its module command line and uses only the standard library."""
    for name in studies:
        result = subprocess.run(
            [sys.executable, "-B", "-S", "-m", "experiments.field." + name],
            cwd=ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if result.returncode or verbose:
            print(result.stdout, end="")
        result.check_returncode()
        print(name, "passed", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verbose", action="store_true", help="include all comparison tables")
    run(STUDIES, verbose=parser.parse_args().verbose)
