"""Checkout-only capability audit on a fixed collection of complete programs."""

import argparse
import csv
from dataclasses import dataclass, fields, is_dataclass
from difflib import unified_diff
from io import StringIO
from pathlib import Path
import sys

import numpy as np

from compatibility import frozen, lifetimes, patch_join, plot_reports
from compatibility.surface_reports import read_report
import necneo
from necneo.ngf import filename
from tests import (
    test_coupling_reference,
    test_excitation_fields,
    test_green_jobs,
    test_ground_wave,
    test_guide_controls,
    test_load_fields,
    test_mixed_combinations_reference,
    test_plot_reference,
    test_solver_circuits,
    test_solver_deck,
    test_terrain as terrain,
    test_wire_shapes_reference as shapes,
)

from . import Galerkin, controls
from .replay import ROOT, _SharedNEC2, _untimed


@dataclass(frozen=True)
class Case:
    name: str
    data: str | bytes
    dialect: str = "free"


def cases():
    """Retain complete decks, including NX, repeat observations and WG/GF."""
    for path in sorted((ROOT / "compatibility/models/free").glob("*.nec")):
        yield Case("public/" + path.stem, path.read_bytes())
    for path in sorted((ROOT / "benchmarks/networks/free").glob("*.nec")):
        yield Case("network/" + path.stem, path.read_bytes())
    for name in ("copper", "horizontal_g2", "manual3_g0", "skew"):
        yield Case("wire/" + name, (ROOT / f"benchmarks/models/{name}.nec").read_bytes())
    for control in shapes.cases():
        if control.name in {"arc_taper", "helix_cone"}:
            dialect = "free" if control.free_only else "fixed-bz"
            yield Case("wire/" + control.name, control.deck(), dialect)
    yield Case("wire/kernel", controls.deck("far", "EK\n" + controls.KH, load=True))
    yield Case("wire/cutoff", controls.deck("far", controls.KH))
    for name in ("rlc_0", "rlc_1", "rlc_2", "rlc_3", "fixed", "wire", "replace"):
        yield Case("load/" + name, test_load_fields.CASES[name][0], "fixed-bz")
    for mode in (1, 2, 3):
        ratio = 0 if mode == 1 else 0.5
        yield Case(
            f"receive/ex{mode}",
            test_guide_controls.DIPOLE
            + f"FR 0 1 0 0 200\nEX {mode} 3 2 0 10 30 20 20 10 {ratio}\nPT 2 1 4 4\nXQ\nEN\n",
        )
    yield Case("wire/ex5", test_excitation_fields.pairs()[5, "scale"][0], "fixed-bz")
    yield Case("ground/wave", test_ground_wave.DIPOLE + test_ground_wave.SCAN + "EN\n")
    for mode in range(7):
        if mode == 1:
            continue
        ground = terrain.SOIL if mode in (2, 3) else terrain.SCREEN
        step = (terrain.STEP,) if mode in (2, 3, 5, 6) else ()
        scans = (
            [f"{kind} 0 2 1 2 -.05 .1 .15 .45 0 .27" for kind in ("NE", "NH")] if mode == 0 else []
        )
        yield Case(
            f"ground/rp{mode}", terrain.deck(ground, *step, terrain.DRIVE, *scans, terrain.rp(mode))
        )
    for name in ("near", "nt", "soil"):
        yield Case("mixed/" + name, test_mixed_combinations_reference.deck(name))
    yield Case("mixed/contact", patch_join.deck("up", direct=True))
    yield Case("schedule/circuit", test_solver_circuits.MIXED)
    yield Case("schedule/cancel", lifetimes.deck("cancel_nt"), "fixed-bz")
    yield Case("schedule/reuse", test_solver_deck.SEQUENCE)
    for name, data, *_ in test_coupling_reference.probes(False):
        if name == "three":
            yield Case("schedule/coupling", data)
    for name, data in test_plot_reference.checked_inputs().items():
        if name in ("geometry_gain", "carry_change", "NH_2_4", "patch_4"):
            yield Case("plot/" + name, data)
    splice = test_green_jobs.splice
    yield Case("save/write", frozen.writer(False))
    yield Case("save/restart", splice(test_green_jobs.SAVE.encode(), test_green_jobs.READ.encode()))
    yield Case("save/extension", splice(frozen.writer(True), frozen.deck("nt_loaded")))
    yield Case("save/contact", splice(patch_join.WRITER, patch_join.deck("up")))


def features(program):
    """Use resolved requests for numerical choices. A cancelled card contributes nothing."""
    geometry = {"GA", "GC", "GH", "GM", "GR", "GS", "GX", "SP", "SC", "SM", "GF"}
    tags = {c.code for c in program.cards if c.code in geometry or c.code in {"NX", "PL", "GD"}}
    for a in program.executions:
        m = a.model
        tags.add("free" if m.ground < 0 else f"GN{m.ground}")
        tags.add("WG" if a.writes_green else f"EX{a.source_kind}")
        tags.update(f"LD{x[0]}" for x in m.loads)
        tags.update(x.kind for x in a.networks)
        tags.update(f"RP{x.mode}" if x.kind == "RP" else x.kind for x in a.requests)
        for label, active in (
            ("EK", m.ek),
            ("KH", a.kh_explicit),
            ("CP", a.coupling),
            ("screen", m.screen),
            ("mixed", m.patches and m.n),
            ("contact", m.patch_connections),
            ("PT2", a.receiving_segment),
            ("impedance", a.impedance_reference is not None),
            ("sweep", a.group_size > 1),
            ("reuse", not a.new_solution and not a.writes_green),
            ("redrive", a.new_solution and not a.matrix_setup),
        ):
            if active:
                tags.add(label)
    return sorted(tags)


def _require(test, message):
    if not test:
        raise ValueError(message)


def _values(a, b, historical, name="result"):
    """All result arrays and summaries must be finite with the expected shapes."""
    if is_dataclass(a):
        _require(type(a) is type(b), name)
        for f in fields(a):
            if f.name in {"fill_seconds", "factor_seconds"}:
                continue
            x, y = getattr(a, f.name), getattr(b, f.name)
            # Only pivots below a numerical threshold generate warnings.
            if not historical and f.name == "network_pivots":
                x = y
            _values(
                x,
                y,
                historical or f.name in {"geometry", "waves", "frequencies_mhz", "segment"},
                f.name,
            )
    elif isinstance(a, tuple):
        _require(isinstance(b, tuple) and len(a) == len(b), name)
        for x, y in zip(a, b, strict=True):
            _values(x, y, historical, name)
    elif isinstance(a, np.ndarray):
        _require(
            isinstance(b, np.ndarray) and a.dtype == b.dtype and a.shape == b.shape,
            f"{name} shape or type",
        )
        if a.dtype.kind in "fci":
            _require(np.isfinite(b).all(), f"nonfinite {name}")
            if historical:
                _require(
                    np.allclose(a, b, rtol=1e-9, atol=1e-20 if name == "charge" else 1e-12), name
                )
    elif isinstance(a, (int, float, complex, np.number)):
        _require(b is not None and np.isfinite(b), f"nonfinite {name}")
        if historical:
            _require(np.isclose(a, b, rtol=1e-9, atol=1e-12), name)
    else:
        _require(a == b, name)


def _output(run):
    """Read the listing and validate every plot against its own printed values."""
    report = read_report(run.listing)
    # Receiving headers contain the calculated peak current. Preserve its
    # label and the selected polarization without comparing peak amplitudes.
    tables = tuple(
        (
            t.identity,
            t.width,
            len(t.rows),
            tuple(label.partition("NORMALIZATION FACTOR=")[:2] for label in t.labels),
        )
        for t in report.tables
        if t.kind != "network_pivot"
    )
    products = []
    for name, data in sorted(run.artifacts.items()):
        products.append(name)
        if name == filename(run.program.dialect):
            _require(data == run.saves[-1].file.to_bytes(), "wrong WG side file")
            method = {
                "galerkin": Galerkin(),
                "galerkin_edges": Galerkin(integration="edges"),
                "nec2": _SharedNEC2(),
            }[run.solver]
            saved = method.read_green(data, dialect=run.program.dialect)
            _require(np.isfinite(np.asarray(saved.matrix())).all(), "nonfinite saved matrix")
            products.append((saved.model.n, len(saved.model.patches)))
            continue
        _require(name in ("fort.8", "PLTDAT.NEC"), "unexpected output file")
        rows = plot_reports._contents(data)
        for table, flags in plot_reports._sections(report, name, run.program.source):
            points, phasors, gains = plot_reports._columns(rows, table, flags)
            products.append((table.identity, flags, np.shape(phasors), np.shape(gains)))
            if points is not None:
                products.append(points.tobytes())
        _require(next(rows, None) is None, "extra plot rows")
    return report.controls, tables, products


def compare(expected, actual, *, historical):
    """Compare physical products in action order, before checking the rendering."""
    _require(actual.program == expected.program and actual.layout == expected.layout, "program")
    _require(len(actual.actions) == len(expected.actions), "action count")
    prior = None
    for left, right in zip(expected.actions, actual.actions, strict=True):
        _require(type(left) is type(right) and left.execution == right.execution, "action order")
        if isinstance(left, necneo.GreenResult):
            _values(left.geometry, right.geometry, True)
            continue
        _require(left.added_unknowns == right.added_unknowns, "added unknowns")
        a, b = left.solution, right.solution
        _require((prior is b) == (not right.execution.new_solution), "solution reuse")
        prior = b
        _require(a.networks == b.networks, "network declarations")
        for group in ("ports", "terminals"):
            _require(
                [(p.tag, p.segment) for p in getattr(a, group)]
                == [(p.tag, p.segment) for p in getattr(b, group)],
                group,
            )
        _require([p.voltage for p in a.ports] == [p.voltage for p in b.ports], "drive voltage")
        _require(
            [(c.first, c.second) for c in left.coupling]
            == [(c.first, c.second) for c in right.coupling],
            "coupling targets",
        )
        _values(a, b, historical)
        for name in ("impedances", "coupling", "receiving", "impedance_sweep"):
            _values(getattr(left, name), getattr(right, name), historical, name)
        _require(len(left.observations) == len(right.observations), "observation count")
        for x, y in zip(left.observations, right.observations, strict=True):
            _require(x.grid == y.grid and np.array_equal(x.points, y.points), "sample locations")
            _values(x, y, historical)
    if historical:
        _require(_untimed(expected.listing) == _untimed(actual.listing), "untimed listing")
        _require(expected.artifacts == actual.artifacts, "side file bytes")
    else:
        _require(_output(expected) == _output(actual), "report tables or plot layout")


def _trial(expected, solver, subdivisions):
    try:
        run = solver.simulate(
            expected.program.source, dialect=expected.program.dialect, subdivisions=subdivisions
        )
        _require(run.solver == solver.name, "wrong solver")
        _require(run.subdivisions == subdivisions, "wrong subdivisions")
        compare(expected, run, historical=solver.name == "nec2" and subdivisions == 1)
    except necneo.Unsupported as exc:
        return "unsupported: " + exc.reason.removeprefix("wire experiment does not support ")
    except (ValueError, ArithmeticError, RuntimeError) as exc:
        return "failed: " + str(exc).splitlines()[0][:110]
    return "ok"


def audit(case, *, subdivisions=1):
    program = necneo.parse_program(case.data, dialect=case.dialect)
    events = program.executions
    size = max(e.model.unknowns for e in events)
    row = [case.name, case.dialect, size, len(events), " ".join(features(program))]
    expected = necneo.simulate(case.data, dialect=case.dialect)
    compare(expected, expected, historical=True)
    _output(expected)
    files = " ".join(sorted(expected.artifacts))
    points = sum(len(o.points) for a in expected.results for o in a.observations)
    terminals = sum(len(a.solution.terminals) for a in expected.results)
    pairs = sum(len(a.coupling) for a in expected.results)
    return (
        *row,
        points,
        terminals,
        pairs,
        files,
        "ok",
        _trial(expected, _SharedNEC2(), subdivisions),
        _trial(expected, Galerkin(), subdivisions),
    )


HEADER = (
    "case",
    "dialect",
    "unknowns",
    "actions",
    "features",
    "points",
    "terminals",
    "pairs",
    "files",
    "installed",
    "shared_nec2",
    "galerkin",
)
CSV = Path(__file__).with_suffix(".csv")
REFINEMENT = CSV.with_name("refinement.csv")
REFINED_HEADER = ("case", "dialect", "subdivisions", *HEADER[-2:])


def refinements(case):
    """Always include bisection. Also try an odd count at the unjoined crossing."""
    yield 2
    if case.name == "public/udel-wire08":
        yield 3


def summary(refined=False):
    """Each feature counts whole decks, including explicit refusals."""
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if refined:
        with REFINEMENT.open() as stream:
            rows = list(csv.DictReader(stream))
        writer.writerow(["subdivisions", "programs", *HEADER[-2:]])
        for k in sorted({r["subdivisions"] for r in rows}):
            group = [r for r in rows if r["subdivisions"] == k]
            writer.writerow(
                [k, len(group), *(sum(r[f] == "ok" for r in group) for f in HEADER[-2:])]
            )
        return
    with CSV.open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["installed"] == "ok"]
    writer.writerow(["feature", *HEADER[-3:]])
    labels = sorted({tag for r in rows for tag in r["features"].split()})
    for tag in ["all", *labels]:
        group = [r for r in rows if tag == "all" or tag in r["features"].split()]
        writer.writerow([tag, *(sum(r[k] == "ok" for r in group) for k in HEADER[-3:])])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument(
        "--check", action="store_true", help="recompute and verify the saved audit"
    )
    parser.add_argument(
        "--refined", action="store_true", help="select the separate wire refinement audit"
    )
    options.add_argument(
        "--summary", action="store_true", help="group saved results by feature or subdivisions"
    )
    args = parser.parse_args()
    if args.summary:
        return summary(args.refined)
    recorded = REFINEMENT if args.refined else CSV
    stream = StringIO() if args.check else sys.stdout
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(REFINED_HEADER if args.refined else HEADER)
    for number, case in enumerate(cases(), 1):
        if args.check and number % 10 == 0:
            print(f"Checking program {number} ({case.name})", file=sys.stderr, flush=True)
        if args.refined:
            for k in refinements(case):
                row = audit(case, subdivisions=k)
                writer.writerow((case.name, case.dialect, k, *row[-2:]))
        else:
            writer.writerow(audit(case))
        stream.flush()
    if args.check:
        expected, actual = recorded.read_text(), stream.getvalue()
        if actual != expected:
            diff = unified_diff(
                expected.splitlines(True),
                actual.splitlines(True),
                recorded.name,
                "current",
            )
            raise SystemExit("".join(diff))
        print(f"Capability audit matches {recorded.name}.")


if __name__ == "__main__":
    main()
