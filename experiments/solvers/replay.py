"""Replay existing smoke kits, execution sequences and additional wire controls."""

import argparse
import csv
from dataclasses import replace
from difflib import unified_diff
from io import StringIO
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

from compatibility.reports import read_report
from compatibility.sequences import probes
import necneo

from . import Galerkin, NEC2

ROOT = Path(__file__).resolve().parents[2]


class _SharedNEC2(NEC2):
    """Test the shared wire path on the original cuts without historical delegation."""

    def _use_installed(self, subdivisions):
        return False


def decks():
    for dialect, name in (("fixed-bz", "nec1981"), ("free", "nec2dx")):
        with ZipFile(ROOT / f"compatibility/smoke/{name}-smoke.zip") as archive:
            for path in sorted(archive.namelist()):
                if path.endswith(".nec"):
                    yield "smoke", dialect, Path(path).stem, archive.read(path)
    for probe in probes():
        yield "sequence", "free", probe.name, probe.deck
    for name in ("yagi", "off_center", "crossed", "parallel_lines", "bend", "fan_60", "loop_16"):
        yield "wire", "free", name, (ROOT / f"benchmarks/models/{name}.nec").read_bytes()
    yield "wire", "free", "doublet", (
        ROOT / "compatibility/validation/evidence/doublet.nec"
    ).read_bytes()


def _untimed(listing):
    return [
        r
        for r in listing.splitlines()
        if not r.lstrip().startswith(("FILL=", "RUN TIME =", "CP TIME TAKEN FOR FACTORIZATION"))
    ]


def _tables(listing):
    report = read_report(listing)
    return (
        report.controls,
        report.segment_counts(),
        tuple((t.identity, len(t.rows), t.width, t.labels) for t in report.tables),
    )


def _same_measurements(result, other):
    if result.solution.multiply_loaded != other.solution.multiply_loaded:
        raise AssertionError("overlapping load warning changed")
    for name in ("currents", "patch_currents", "charge", "accepted", "loss", "radiated"):
        if getattr(result.solution, name) is None or getattr(other.solution, name) is None:
            if getattr(result.solution, name) is not getattr(other.solution, name):
                raise AssertionError(f"availability of {name} changed")
            continue
        np.testing.assert_allclose(
            getattr(result.solution, name),
            getattr(other.solution, name),
            rtol=1e-10,
            atol=1e-20 if name == "charge" else 1e-12,
        )
    np.testing.assert_allclose(result.impedances, other.impedances, rtol=1e-10, atol=1e-12)
    for a, b in zip(result.observations, other.observations, strict=True):
        np.testing.assert_array_equal(a.points, b.points)
        np.testing.assert_allclose(a.values, b.values, rtol=1e-10, atol=1e-12)


def _independent(solver, program, result):
    """Force a fresh system and drive, retaining only the same single action."""
    action = replace(
        result.execution,
        matrix_setup=True,
        new_solution=True,
        group_size=1,
        impedance_reference=None,
    )
    (cold,) = solver.execute(
        replace(program, executions=(action,)), subdivisions=result.subdivisions
    )
    _same_measurements(result, cold)


def _shared_nec2(original):
    """Run the same parsed program through the new preparation and drive boundary."""
    try:
        actions = tuple(_SharedNEC2().execute(original.program))
    except necneo.Unsupported as exc:
        return exc.reason
    # On supplied cuts the collocation calculation uses the historical banner.
    run = necneo.Run(original.program, actions, original.layout, 0.0)
    if _untimed(run.listing) != _untimed(original.listing) or run.artifacts != original.artifacts:
        raise AssertionError("shared wire path changed historical output")
    for a, b in zip(original.results, run.results, strict=True):
        _same_measurements(a, b)
    return "checked"


def replay(data, dialect, *, integration="field"):
    original = necneo.simulate(data, dialect=dialect)
    legacy = NEC2().simulate(data, dialect=dialect)
    if (
        _untimed(original.listing) != _untimed(legacy.listing)
        or original.artifacts != legacy.artifacts
    ):
        raise AssertionError("historical output changed")
    status = "checked"
    solver = Galerkin(integration=integration)
    try:
        trial = solver.simulate(data, dialect=dialect)
    except necneo.Unsupported as exc:
        status = exc.reason
    else:
        if legacy.program != trial.program or _tables(legacy.listing) != _tables(trial.listing):
            raise AssertionError("program or table identity changed")
        for a, b in zip(legacy.results, trial.results, strict=True):
            if [(p.tag, p.segment, p.voltage) for p in a.solution.ports] != [
                (p.tag, p.segment, p.voltage) for p in b.solution.ports
            ]:
                raise AssertionError("source moved")
            for x, y in zip(a.observations, b.observations, strict=True):
                np.testing.assert_array_equal(x.points, y.points)
            _independent(solver, trial.program, b)
    events = legacy.program.executions
    return (
        len(events),
        sum(e.matrix_setup for e in events),
        sum(e.new_solution for e in events),
        "unchanged",
        _shared_nec2(original),
        status,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check all recorded outcomes")
    parser.add_argument("--integration", choices=("field", "edges"), default="field")
    args = parser.parse_args()
    output = StringIO() if args.check else sys.stdout
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(
        (
            "suite",
            "dialect",
            "case",
            "actions",
            "setups",
            "drives",
            "nec2",
            "shared_nec2",
            "galerkin",
        )
    )
    for suite, dialect, name, data in decks():
        writer.writerow(
            (suite, dialect, name, *replay(data, dialect, integration=args.integration))
        )
        output.flush()
    if args.check:
        expected = Path(__file__).with_suffix(".csv").read_text()
        if expected != output.getvalue():
            diff = unified_diff(
                expected.splitlines(True),
                output.getvalue().splitlines(True),
                "replay.csv",
                "current",
            )
            raise SystemExit("".join(diff))
        print("Solver replay matches all recorded outcomes.")


if __name__ == "__main__":
    main()
