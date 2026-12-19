"""Compare both Galerkin integration methods on the complete deck inventory."""

import csv
import sys
from argparse import ArgumentParser

import numpy as np

from compatibility.validation import nbs
from experiments.solvers import coverage
from necneo import Galerkin, Unsupported

from .decks import _errors


def check(case, parts):
    def solve(method):
        result = method.simulate(case.data, dialect=case.dialect, subdivisions=parts)
        if result.solver != method.name or result.subdivisions != parts:
            raise ValueError(f"incorrect solver or subdivisions for {case.name}")
        return result

    methods = Galerkin(), Galerkin(integration="edges")
    prefix = case.name, case.dialect, parts
    if case.name == "public/udel-wire08" and parts == 2:
        for method in methods:
            try:
                solve(method)
            except Unsupported as exc:
                if "new wire contact" in exc.reason:
                    continue
                raise
            raise AssertionError("bisection joined the unconnected crossing")
        return (*prefix, "new wire contact", *("",) * 8)
    a, b = map(solve, methods)
    current, absolute, scaled = _errors(a, b)
    saved = 0.0
    for x, y in zip(a.saves, b.saves, strict=True):
        prev, now = x.file.matrix(), y.file.matrix()
        saved = max(saved, np.linalg.norm(now - prev) / max(np.linalg.norm(prev), 1e-14))
    return (
        *prefix,
        "ok",
        len(a.actions),
        sum(len(r.impedances) for r in b.results),
        len(b.saves),
        " ".join(coverage.features(a.program)),
        current,
        absolute,
        scaled,
        saved,
    )


def audit():
    cases = list(coverage.cases())
    for case in cases:
        yield check(case, 1)
    for case in cases:
        for parts in coverage.refinements(case):
            yield check(case, parts)


HEADER = (
    "case",
    "dialect",
    "subdivisions",
    "status",
    "actions",
    "ports",
    "saves",
    "features",
    "max_current_ratio",
    "max_z_change_ohm",
    "max_scaled_change",
    "max_saved_ratio",
)


def measurements():
    """Compare the nominal Yagi gains with NBS TN 688 using each method's dipole."""
    methods = Galerkin(), Galerkin(integration="edges")
    a, b = (nbs.calculate(method) for method in methods)
    for field, edges in zip(a, b, strict=True):
        if field["elements"] != edges["elements"]:
            raise ValueError("measurement inputs changed")
        yield (
            field["elements"],
            field["NBS_dBd"],
            field["relative_dBd"],
            edges["relative_dBd"],
            edges["difference_db"],
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", action="store_true")
    rows = csv.writer(sys.stdout, lineterminator="\n")
    if parser.parse_args().measurements:
        rows.writerow(("elements", "NBS_dBd", "field_dBd", "edges_dBd", "edges_minus_NBS_dB"))
        rows.writerows(measurements())
        sys.exit(0)
    rows.writerow(HEADER)
    for row in audit():
        rows.writerow(row)
        sys.stdout.flush()
