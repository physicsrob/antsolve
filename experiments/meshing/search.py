"""Record the registered mesh search and its two stopping rules on identical samples."""

import argparse
import csv
from dataclasses import replace
from itertools import product
from pathlib import Path

from experiments.design.problems import PROBLEMS
from experiments.design.rebuild import training
from .selection import _choose, _probes, _sweep


def cases():
    paths = dict(training())
    for original in PROBLEMS:
        (selected,) = (step.values for step in paths[original.name] if step.selected)
        problems = [original]
        if original.name == "doublet":
            problems = [
                replace(original, name="doublet_soil"),
                replace(original, name="doublet_free", ground=None),
            ]
        for problem in problems:
            for label, x in (("start", problem.start), ("selected", selected)):
                yield problem, label, x


def write_rows(path, records):
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def _limiting(name, change):
    return {
        f"{name}_change": change.fraction if change else "",
        f"{name}_hz": change.hz if change else "",
        f"{name}_factor": change.factor if change else "",
        f"{name}_parts": change.parts if change else "",
    }


def observations(key, direction, runs):
    for t, _ in runs:
        # A failed solve must invalidate the archive, never drop a row.
        if t.error:
            raise ArithmeticError(f"{key} {t}")
        for row in t.samples:
            yield dict(
                **key,
                factor=t.factor,
                parts=t.parts,
                segments=t.segments,
                hz=row.hz,
                azimuth=direction[0],
                elevation=direction[1],
                resistance_ohm=row.impedance_ohm.real,
                reactance_ohm=row.impedance_ohm.imag,
                accepted_w=row.accepted_w,
                gain=row.gain[0],
            )


def record(path):
    samples, decisions = [], []
    for case, label, x in cases():
        key = dict(family=case.name, geometry=label)
        direction = case.direction or (0.0, 0.0)
        runs = list(
            _sweep(
                *case.layout(*x),
                case.mesh(),
                case.frequency_hz,
                case.ground,
                (direction,),
                _probes(4),
            )
        )
        samples.extend(observations(key, direction, runs))

        for target, request, rule in product(
            (0.01, 0.05), ("joint", "impedance"), ("together", "separate")
        ):
            separate = rule == "separate"
            sequence = runs if separate else runs[::3]
            study = _choose(
                sequence,
                target,
                (direction,) if request == "joint" else (),
                "max_solves",
                separate=separate,
            )
            selection = study.selected
            decisions.append(
                dict(
                    **key,
                    rule=rule,
                    request=request,
                    target=target,
                    factor=selection.candidate.factor,
                    segments=selection.candidate.segments,
                    solves=len(study.trials),
                    met=int(study.met),
                    **_limiting("impedance", selection.impedance),
                    **_limiting("gain", selection.gain),
                )
            )
    write_rows(path / "search.csv", samples)
    write_rows(path / "choices.csv", decisions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="existing empty output directory")
    record(parser.parse_args().directory)
