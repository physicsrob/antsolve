"""Replay saved records and diagrams. Some models disagree with measurements."""

from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys

from .partition.plot import draw
from .screen.plot import figure

ROOT = Path(__file__).resolve().parents[2]
STUDIES = (
    "balance.estimate",
    "partition.check",
    "sheet.check",
    "transition.check",
    "resistance.compare",
    "paper.read_plots",
    "fixture.read_plots",
    "fixture.check",
    "independent.study",
    "registration.study",
    "delta.check",
    "delta.compare",
    "delta.plot",
    "eight.check",
    "eight.plot",
    "blanking.check",
    "causality.axis",
    "causality.check",
    "terminal.bounds",
    "coax.check",
    "coax.plot",
    "grid.check",
    "screen.assess",
    "screen.holdout",
    "cut.compare",
    "belgrade.check",
    "bench.check",
    "bench.passive",
    "transverse.check",
    "cross.check",
    "guided.compare",
    "guided_ref.check",
    "guided_ref.ampere",
    "bend.check",
    "ring.compare",
    "local.assess",
    "static.replay",
    "loops.replay",
    "loops.guides",
)
ARGUMENTS = {"cross.check": ("experiments/lab/transverse/results.csv",)}


def run(studies, *, verbose=False):
    if (ROOT / "docs/figures/jacket-loading.svg").read_text(encoding="utf-8") != draw():
        raise ValueError("regenerate the figure with python -m experiments.lab.partition.plot")
    if (
        Path(__file__).with_name("screen").joinpath("edge.svg").read_text(encoding="utf-8")
        != figure()
    ):
        raise ValueError("regenerate the figure with python -m experiments.lab.screen.plot")
    for name in studies:
        result = subprocess.run(
            [sys.executable, "-B", "-S", "-m", "experiments.lab." + name, *ARGUMENTS.get(name, ())],
            cwd=ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if result.returncode or verbose:
            print(result.stdout, end="")
        result.check_returncode()
        print(name, "replayed", flush=True)
        if not verbose:
            # A reproducible disagreement is still a disagreement. Keep the
            # measured comparisons visible in the short report.
            for line in result.stdout.splitlines():
                if " misses " in line or line.endswith((" miss", " FAIL")):
                    print("   ", line)
    print("Replay complete. For the full comparison tables, run with --verbose.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verbose", action="store_true", help="show all comparison tables")
    run(STUDIES, verbose=parser.parse_args().verbose)
