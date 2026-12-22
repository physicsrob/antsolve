"""Bidirectional native WG/GF checks on a closed set of reviewed decks.

The module entry point requires locally verified Fortran builds. Normal
unit tests do not start external processes.
"""

import argparse
from contextlib import nullcontext
import csv
from dataclasses import replace
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
import torch

from compatibility import frozen, green_reports, ngf, patch_join
from compatibility.acceptance import compare
from compatibility.acceptance.inventory import fixtures
from compatibility.fortran import driver
from compatibility.fortran.build import sha
from compatibility.intermediates.stages import relative
from compatibility.printed.replay import records
from compatibility.surface_reports import read_report
from antsolve import parse_program
from antsolve.kernels import Plan, mixed
from antsolve.ngf import filename, read_green, save_green
from tests.test_kernels_variants import builds
from tests.test_mixed_combinations_reference import _card, deck

# The external builders are used only on these paired deck bytes and
# historical SOMNEC grids. The two guide 10 decks have different comments.
DECK_SHA = {
    "fixed": "ae41da105579534cbc3559ffe5fab30ef4978d0b122936869d8a5aeed8a2086b",
    "free": "65b4a588797a1a08392f81bde8dd483d9d218b43d6251d64a9459e03f0961fc8",
}
GRID = {
    "fixed": (
        "printed-guide/runs/nec/guide10/fort.21",
        "a0e27dbe25a106e8848ac5517a9b10166eba7f3e7f42b4b16fbcace00e685284",
    ),
    "free": (
        "models/dx/guide10/SOM2D.NEC",
        "83ce8cdee0342a11dedde5b887cb124a120fd843165b9c494f35be6a5fccea71",
    ),
}


# Printed R, X in ohms from each all-native pair. Both builds agree.
FEEDS = {
    "single": (51.2313, -159.317),
    "mirror": (51.1598, -159.115),
    "radial": (52.9245, -159.986),
    "disk": (51.0526, -159.344),
    "one_cell": (50.9913, -159.148),
    "split_cell": (50.9553, -159.154),
    "loaded": (109.893, 51.7434),
    "patch": (38.0901, -240.901),
    "mixed_free": (15.094, -178.3),
    "mixed_perfect": (16.6588, -179.474),
    "mixed_soil": (15.9356, -179.052),
    "guide10": (93.2739, 18.9954),
}


def probes(profile, runs):
    """Case name, writer job, reader job, expected saved matrix order."""
    for base, wires in (("single", 1), ("mirror", 2), ("radial", 4)):
        yield base, ngf.write_deck(base), ngf.deck(base + "_gs"), wires * 7

    # At the 1981 array limit, half the matrix is reserved for extensions.
    # These small wire models trigger storage cases 3, 4 and 5 respectively.
    for name, n, mirror in (("disk", 47, False), ("one_cell", 33, True), ("split_cell", 47, True)):
        wire = _card("GW", (1, n), 0.125, 0, -0.25, 0.125, 0, 0.25, 0.0005)
        cards = [wire] + (["GX  1  100"] if mirror else [])
        writer = ngf.encode([*cards, "GE", ngf.FR, "WG"])
        reader = ngf.encode(["GF", ngf.B, "GE", "EX  0   10    4    0        1.", ngf.RP])
        yield name, writer, reader, n * (2 if mirror else 1)

    frozen.preflight()
    yield "loaded", frozen.writer(True), frozen.deck("saved_broad"), 7
    patch_join.preflight()
    yield "patch", patch_join.WRITER, patch_join.deck("gap"), 12
    for name in ("free", "perfect", "soil"):
        # Two disjoint dipoles and a cube, then a third dipole nearby.
        writer = deck(name).split(b"\nEX")[0] + b"\nWG\nEN\n"
        reader = ngf.encode(
            [
                "GF",
                _card("GW", (3, 7), 0.20, 0.35, 0.45, 0.20, 0.35, 1.2, 0.002),
                "GE" if name == "free" else "GE  1",
                "EX  0    3    4    0        1.",
                ngf.RP,
            ]
        )
        yield "mixed_" + name, writer, reader, 26

    (case,) = fixtures("public", profile, ("guide10",))
    data, _ = case.load(runs)
    previous, continuation = data.split(b"\nNX\n")
    yield "guide10", previous + b"\nEN\n", continuation, 72


def preflight(profile, runs):
    tests = list(probes(profile, runs))
    if sha(b"".join(a + b for _, a, b, _ in tests)) != DECK_SHA[profile]:
        raise driver.Guarded("unreviewed NGF probes")
    grid, digest = GRID[profile]
    data = (runs / grid).read_bytes()
    if sha(data) != digest:
        raise driver.Guarded("unverified guide 10 ground grid")
    return tests, data


def _run(folder, executable, data, dialect, *, grid=None, saved=None):
    fixed = dialect == "fixed-bz"
    folder.mkdir()
    (folder / "case.nec").write_bytes(data)
    path = folder / filename(dialect)
    if grid is not None:
        (folder / ("fort.21" if fixed else "SOM2D.NEC")).write_bytes(grid)
    if saved is not None:
        path.write_bytes(saved)
    driver.invoke(executable, data if fixed else driver.INPUT, folder, timeout=10)
    if (folder / (executable.name + ".stderr")).read_bytes():
        raise AssertionError("unexpected native NGF diagnostic")
    text = (folder / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
    if " RUN TIME =" not in text or (folder / "case.nec").read_bytes() != data:
        raise AssertionError("incomplete native NGF job")
    if saved is not None and path.read_bytes() != saved:
        raise AssertionError("GF changed its input")
    return text, path.read_bytes()


def _candidate(writer, dialect):
    # Isolate the codec from interpreter scheduling. A plain plane-wave
    # request gives a source-free model, also on patch-only geometries.
    probe = writer.replace(b"\nWG\n", b"\nEX  1    1    1    0       30.\nXQ\n")
    program = parse_program(probe, dialect=dialect)
    (event,) = program.executions
    model = event.model
    plan = Plan(replace(model, patches=()), kh=event.kh)
    g = plan.geometry()
    basis = plan.basis(g)
    matrix = plan.assemble(g, basis) if plan.n else plan.voltage.new_empty((0, 0))
    if model.patches:
        surface = mixed.PatchGeometry.from_model(model.patches, g.wavelength, plan.alg)
        matrix = mixed.assemble(plan, g, basis, matrix, surface)
    comments = tuple(c.raw[2:] for c in program.cards if c.code in ("CM", "CE"))
    obj = save_green(model, matrix, dialect=dialect, comments=comments)
    return obj, matrix


def _difference(actual, reference):
    return relative(np.asarray(actual) - np.asarray(reference), np.asarray(reference))


def _check(native, saved, matrix, total):
    if (
        native.model.unknowns != total
        or saved.model.unknowns != total
        or saved.comments != native.comments
        or saved.model.patch_connections != native.model.patch_connections
        or (saved.case, saved.storage, saved.sections)
        != (native.case, native.storage, native.sections)
    ):
        raise AssertionError("NGF dimensions or labels differ")
    # Bound every Fortran read with the reference writer's record sizes,
    # incoming geometry indices and pivots. Reject any unexpected differences.
    a = list(records(native.to_bytes()))
    b = list(records(saved.to_bytes()))
    if list(map(len, a)) != list(map(len, b)) or a[0] != b[0]:
        raise AssertionError("NGF layout or header changed")
    matpar = 1 + 5 * bool(native.segments) + bool(native.loading) + 5 * bool(native.model.patches)
    if a[matpar] != b[matpar]:
        raise AssertionError("unexpected native storage partition")
    if native.segments and a[4:6] != b[4:6]:
        raise AssertionError("signed connection or tag records changed")
    for field in ("center", "direction", "length", "radius"):
        np.testing.assert_allclose(
            getattr(native.geometry, field), getattr(saved.geometry, field), rtol=1e-12, atol=1e-13
        )
    np.testing.assert_allclose(native.loading, saved.loading, rtol=1e-11, atol=1e-12)
    if saved.model.patches != native.model.patches:
        for p, q in zip(saved.model.patches, native.model.patches, strict=True):
            np.testing.assert_allclose(
                (*p.center, *p.t1, *p.t2, p.area, p.sign),
                (*q.center, *q.t1, *q.t2, q.area, q.sign),
                atol=1e-13,
                rtol=1e-12,
            )
    if native._factors.pivots != saved._factors.pivots:
        raise AssertionError("different native pivot sequence")
    # Three simultaneous RHS, including a deliberately asymmetric one.
    rhs = torch.randn(
        (total, 3), generator=torch.Generator().manual_seed(1981), dtype=torch.complex128
    )
    active = native.solve(rhs)
    values = dict(
        factor_rel=_difference(saved._factors.lu, native._factors.lu),
        matrix_rel=_difference(saved.matrix(), native.matrix()),
        solution_rel=_difference(saved.solve(rhs), active),
        residual=_difference(native.matrix() @ active, rhs),
        direct_rel=_difference(native.matrix(), matrix),
    )
    if any(not 0 <= v <= 1e-8 for v in values.values()):
        raise AssertionError(values)
    return values


def measure(base, runs, *, output=None):
    """Keep the native jobs in output/profile/name when a capture path is supplied."""
    if output is not None:
        output.mkdir(parents=True)

    for profile, engine, dialect in (("fixed", "nec", "fixed-bz"), ("free", "nec2dx", "free")):
        tests, grid = preflight(profile, runs)
        folder, _ = builds(base, runs, engine)
        executable = folder / engine
        for name, writer, reader, n in tests:
            if output is None:
                directory = TemporaryDirectory()
            else:
                capture = output / profile / name
                capture.mkdir(parents=True)
                directory = nullcontext(capture)
            with directory as work:
                p = Path(work)
                listing, raw = _run(
                    p / "writer",
                    executable,
                    writer,
                    dialect,
                    grid=grid if name == "guide10" else None,
                )
                native = read_green(raw, dialect=dialect)
                saved, matrix = _candidate(writer, dialect)
                values = _check(native, saved, matrix, n)
                # The artifact check interprets the records independently.
                # Both files here belong to the same native writer request.
                green_reports.compare(
                    raw,
                    saved.to_bytes(),
                    reference_text=listing,
                    candidate_text=listing,
                    deck=writer,
                )
                a, _ = _run(p / "native", executable, reader, dialect, saved=raw)
                b, _ = _run(p / "candidate", executable, reader, dialect, saved=saved.to_bytes())
                comparison = compare(a, b)
                if not comparison.passed:
                    raise AssertionError(f"{profile}/{name} {comparison.note}")
                (feed,) = [t.rows[0] for t in read_report(a).tables if t.kind == "feed"]
                if tuple(feed[6:8]) != FEEDS[name]:
                    raise AssertionError("native GF feed checkpoint changed")
                yield dict(
                    profile=profile,
                    name=name,
                    unknowns=n,
                    sections=saved.sections,
                    storage_case=saved.case,
                    file_bytes=len(raw),
                    **values,
                    feed_R=feed[6],
                    feed_X=feed[7],
                    fields=comparison.printed_fields,
                    different=comparison.different_fields,
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build"))
    parser.add_argument("--runs", type=Path, default=Path(".build/recovered-run"))
    parser.add_argument(
        "--output", type=Path, help="Keep all raw native runs under this new directory."
    )
    args = parser.parse_args()
    torch.set_num_threads(1)
    for i, row in enumerate(measure(args.build, args.runs, output=args.output)):
        if not i:
            output = csv.DictWriter(
                sys.stdout, fieldnames=tuple(row), lineterminator="\n", delimiter="\t"
            )
            output.writeheader()
        output.writerow(row)
