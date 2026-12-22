"""Compare fixed and shrinking fractional steps on the same new initial cuts."""

import argparse
from dataclasses import replace
from itertools import chain
from pathlib import Path

from antsolve.design import mesh_for
from .search import _limiting, cases, observations, write_rows
from .selection import _choose, _probes, _sweep


def layouts():
    for problem, label, x in cases():
        limit = 0.85 if problem.name.startswith("doublet") else 0.030
        initial = mesh_for(*problem.layout(*problem.start), max_length_m=limit)
        yield replace(problem, counts=initial.counts), label, x


def record(path):
    schedules = dict(increment=tuple(_probes(4)), double=tuple(_probes(3, double=True)))
    probes = tuple(dict.fromkeys(chain.from_iterable(schedules.values())))
    samples, decisions = [], []
    for case, label, x in layouts():
        key = dict(family=case.name, geometry=label)
        direction = case.direction or (0.0, 0.0)
        seed = case.mesh()
        if 8 * len(seed.segments) > 512:
            raise ValueError("Registered comparison exceeds the segment limit")
        runs = _sweep(*case.layout(*x), seed, case.frequency_hz, case.ground, (direction,), probes)
        cache = {(t.factor, t.parts): (t, s) for t, s in runs}
        samples.extend(observations(key, direction, cache.values()))

        for name, schedule in schedules.items():
            sequence = [cache[1, 1], *(cache[index] for index in schedule)]
            for target in (0.01, 0.05):
                study = _choose(sequence, target, (direction,), "max_solves")
                check = study.selected
                decisions.append(
                    dict(
                        **key,
                        rule=name,
                        target=target,
                        factor=check.candidate.factor,
                        segments=check.candidate.segments,
                        met=int(study.met),
                        solves=len(study.trials),
                        largest=max(t.segments for t in study.trials),
                        **_limiting("impedance", check.impedance),
                        **_limiting("gain", check.gain),
                    )
                )
    write_rows(path / "steps.csv", samples)
    write_rows(path / "paths.csv", decisions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="existing empty output directory")
    record(parser.parse_args().directory)
