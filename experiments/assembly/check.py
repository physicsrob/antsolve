"""Replay the numerical evidence without importing a solver or numerical libraries."""

import argparse
import json
from math import isclose
from pathlib import Path
import subprocess
import sys

from .figure import FILE, diagram

HERE = Path(__file__).resolve().parent

# Run each study's own checker, isolating its command line and imports.
STUDIES = (
    "singular.check",
    "mutual.compare",
    "route.assess",
    "route.local.assess",
    "ports.replay",
    "loss.check",
    "solids.compare",
    "energy.check",
    "ground.replay",
    "ground.lossy",
    "bond.check",
    "bond.displacement_check",
    "feed.compare",
    "peak.compare",
    "volume.check nominal",
    "volume.check reserved",
    "check_pairs",
    "check_site",
    "check_narrow",
    "check_blocks",
)


def round_current():
    saved = json.loads((HERE / "round/balance.json").read_text())
    lifts = saved["lifts"]
    if lifts != {"matrices": 24, "entries": 38988, "maximum_absolute_difference": 0.0}:
        raise ValueError("the current lift differs from the recorded basis")
    patch = saved["patch"]
    line = complex(*patch["net_outward_current_A"])
    area = complex(*patch["integrated_divergence_A"])
    error = abs(line - area) / abs(area)
    if not (
        isclose(error, patch["relative_error"])
        and error < 1e-9
        and patch["relative_error_omitting_side_currents"] > 1e-3
    ):
        raise ValueError("surface divergence check failed")


def run(studies, *, verbose=False):
    if FILE.read_text(encoding="utf-8") != diagram():
        raise ValueError(
            "regenerate the clearance diagram with python -m experiments.assembly.figure"
        )
    round_current()
    print("round tube continuity passed", flush=True)
    for study in studies:
        name, *args = study.split()
        command = [sys.executable, "-B", "-S", "-m", f"experiments.assembly.{name}", *args]
        result = subprocess.run(
            command,
            cwd=HERE.parents[1],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if result.returncode or verbose:
            print(result.stdout, end="")
        result.check_returncode()
        print(study, "passed", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verbose", action="store_true", help="include each comparison table")
    run(STUDIES, verbose=cli.parse_args().verbose)
