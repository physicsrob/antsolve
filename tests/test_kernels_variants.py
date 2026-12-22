"""Optional wire stress run against the pinned Fortran and diagnostic builds."""

import argparse
import csv
import json
from pathlib import Path
import sys
import tempfile

import numpy as np
import torch

from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from compatibility.historical import replay
from compatibility.intermediates.stages import relative
from compatibility.program import parse_program
from experiments.reference.challenge import sample
from experiments.reference.deck import real_token
from antsolve.kernels import Plan


def free_deck(name, model):
    """Cap precision uniformly within a job so repeated endpoints stay joined."""
    for digits in range(9, 4, -1):
        lines = ["CM " + name, "CE"]
        for card in model.cards():
            n = 2 if card[0] in {"GW", "GE"} else 4
            lines.append(
                " ".join(str(x) if i <= n else real_token(x, digits) for i, x in enumerate(card))
            )
        if max(map(len, lines)) <= 80:
            return ("\n".join(lines) + "\n").encode("ascii")
    raise ValueError(f"{name} exceeds card capacity")


def builds(base, runs, program):
    fixed = program == "nec"
    regular = base / ("printed" if fixed else "reference")
    traced = runs / ("trace-1981" if fixed else "intermediates") / "diagnostic"
    pins = Path(__file__).resolve().parents[1] / "compatibility"
    for folder, pin in [
        (regular, "printed" if fixed else "fortran"),
        (traced, "trace_1981" if fixed else "intermediates"),
    ]:
        manifest = json.loads((pins / pin / "build.json").read_text())
        if digest(folder / program) != manifest["executables"][program]["sha256"]:
            raise ValueError(f"unexpected executable {folder / program}")
    return regular.resolve(), traced.resolve()


def reference(program, binaries, directory, deck, n):
    """Guard generated wire inputs and verify that the extra writes preserve the report."""
    fixed = program == "nec"
    if fixed and replay.inspect(deck) != (n, None):
        raise ValueError("expected a wire case without a ground table")
    hashes = []
    for label, build in zip(("ordinary", "trace"), binaries, strict=True):
        folder = directory / label
        if fixed:
            report = replay.run(folder, build / program, deck, None, n, None).text
        else:
            report = driver.execute(build, folder, driver.DX, deck)
        if (folder / (program + ".stderr")).read_bytes() or (
            folder / "case.nec"
        ).read_bytes() != deck:
            raise ValueError("unexpected stderr or changed deck")
        hashes.append(listing_hash(report))
    if hashes[0] != hashes[1]:
        raise ValueError("trace changed a listing")
    return hashes[0]


def compare(folder, event):
    p = Plan(event.model, kh=event.kh)
    g = p.geometry()
    matrix, rhs, x, (a, b, c) = p.solve(g)
    currents = (a + c).numpy()
    (grid,) = event.requests
    points = np.asarray(list(grid.samples()))
    angles = p.alg.arr(points * p.profile.radians_per_degree)
    field = torch.stack(p.field(g, (a, b, c), *angles.T), dim=-1).numpy()
    n = p.n
    wave = g.wavelength.item()

    def read(unit, size):
        values = np.loadtxt(folder / f"fort.{unit}", ndmin=2)
        if values.shape != size or not np.isfinite(values).all():
            raise ValueError(f"unexpected unit {unit}")
        return values

    def pairs(values):
        return values[:, ::2] + 1j * values[:, 1::2]

    header = read(88, (1, 6))[0]
    if tuple(header) != (n, 0, n, event.model.f, wave, event.kh):
        raise ValueError("unexpected frequency or size")
    port = read(96, (len(p.feeds), 8))
    if not np.array_equal(port[:, :2], event.feeds) or not np.array_equal(port[:, 1] - 1, p.feeds):
        raise ValueError("unexpected source order")
    voltage, source, z = pairs(port[:, 2:]).T
    np.testing.assert_array_equal(voltage, p.voltage[p.feeds].numpy())
    segments = read(95, (n, 17))
    np.testing.assert_array_equal(segments[:, 0], event.tags)
    native_current = pairs(segments[:, -2:])[:, 0] * wave
    np.testing.assert_array_equal(source, native_current[p.feeds])
    patterns = read(97, (len(points), 8))
    np.testing.assert_array_equal(patterns[:, :2], points)
    np.testing.assert_allclose(patterns[:, 2:4], angles.numpy(), rtol=0, atol=1e-14)
    native_field = pairs(patterns[:, 4:]) * wave
    native_matrix = pairs(read(91, (n * n, 2))).reshape(n, n)
    native_rhs = pairs(read(92, (n, 2))).ravel()
    native_x = pairs(read(93, (n, 2))).ravel()
    if relative(native_matrix @ native_x - native_rhs, native_rhs) > 1e-8:
        raise ValueError("native solve residual or matrix orientation")
    dz = voltage / currents[p.feeds] - z
    return dict(
        segments=n,
        ports=len(z),
        directions=len(points),
        matrix_rel=relative(matrix.numpy() - native_matrix, native_matrix),
        rhs_rel=relative(rhs.numpy() - native_rhs, native_rhs),
        x_rel=relative(x.numpy() - native_x, native_x),
        current_rel=relative(currents - native_current, native_current),
        port_rel=np.max(abs(dz / z)),
        abs_dZ_ohm=np.max(abs(dz)),
        rE_rel=relative(field - native_field, native_field),
    )


def measure(base, runs, program, save=None):
    binaries = builds(base, runs, program)
    if save is not None:
        (save / program).mkdir(parents=True)
    for family, name, model in sample():
        if program == "nec":
            deck = model.deck(name, "fixed").encode("ascii")
            dialect = "fixed-bz"
        else:
            deck = free_deck(name, model)
            dialect = "free"
        (event,) = parse_program(deck, dialect).executions
        if not (
            1 <= model.n == event.model.n <= 93
            and 1 <= len(event.feeds) <= 2
            and event.model.ground in (-1, 0, 1)
            and len(event.model.loads) <= 1
        ):
            raise ValueError(f"unexpected challenge model {name}")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            listing = reference(program, binaries, path, deck, model.n)
            result = compare(path / "trace", event)
            if save is not None:
                output = save / program / name
                output.mkdir()
                source = path / "ordinary" / ("nec.stdout" if program == "nec" else "case.out")
                (output / "case.nec").write_bytes(deck)
                (output / "case.out").write_bytes(source.read_bytes())
        yield dict(
            program=program,
            family=family,
            name=name,
            input_sha256=sha(deck),
            listing_sha256=listing,
            **result,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build"))
    parser.add_argument("--runs", type=Path, default=Path(".build"))
    parser.add_argument("--program", choices=("nec", "nec2dx"), required=True)
    parser.add_argument(
        "--save", type=Path, help="retain ordinary decks and reports under PATH/PROGRAM"
    )
    args = parser.parse_args()
    torch.set_num_threads(1)
    results = list(measure(args.build, args.runs, args.program, args.save))
    if len(results) != 192:
        raise ValueError("incomplete variant set")
    writer = csv.DictWriter(sys.stdout, list(results[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
    for row in results:
        for key, value in row.items():
            if key.endswith("_rel") or key == "abs_dZ_ohm":
                limit = 1e-6 if key == "abs_dZ_ohm" else 1e-8
                if not value < limit:
                    raise ValueError(f"{row['name']} {key} = {value}")
