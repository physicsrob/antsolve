"""Replay ordinary CP controls against both diagnostic builds and guide example 6."""

import argparse
import csv
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import torch

from compatibility.acceptance import compare
from compatibility.acceptance.inventory import PROFILES, fixtures
from compatibility.fortran import driver
from compatibility.fortran.pilot import listing_hash
from experiments.reference.deck import fixed, free
from antsolve.compat import simulate
from antsolve.coupling import compute
from antsolve.listing.solution import coupling_records as records
from tests.test_kernels_variants import builds


def probes(printed):
    """Closed set of two to five isolated dipoles, 11 segments each.

    No user decks are passed to the native binaries. Each job ends after
    the last matching drive. A further solve would index past the CP list.
    """
    pair = ((1, 6), (2, 6))
    for name, spacing, ports in (
        ("pair", 0.2, pair),
        ("weak", 3.0, pair),
        ("strong", 0.05, pair),
        ("reverse", 0.2, pair[::-1]),
        ("absolute", 0.2, ((0, 6), (0, 17))),
        ("three", 0.2, ((1, 6), (3, 6), (2, 6))),
        ("five", 0.17, ((1, 6), (2, 6), (3, 6), (4, 6), (5, 6))),
    ):
        targets = tuple((tag, i, 11 * (tag - 1) + i if tag else i) for tag, i in ports)
        if not 2 <= len(ports) <= 5 or {s for _, _, s in targets} != {
            11 * i + 6 for i in range(len(ports))
        }:
            raise ValueError("unsafe CP order or size")
        # A wavelength other than one catches missing WLAM factors in CUR.
        wavelength = 2.0 if name == "absolute" else 1.0
        cards = []
        for i in range(len(ports)):
            x = round(i * spacing, 2) * wavelength
            z = round(0.25 - 0.01 * i, 2) * wavelength
            cards.append(("GW", i + 1, 11, x, 0, -z, x, 0, z, 0.001 * wavelength))
        cards.extend([("GE", 0), ("FR", 0, 1, 0, 0, 299.8 / wavelength, 0)])
        for i in range(0, len(ports), 2):
            # PT and PQ leave the current CP declaration group open.
            if name == "five" and i:
                cards.append(("PT", -2) if i == 2 else ("PQ", -1))
            other = ports[i + 1] if i + 1 < len(ports) else (0, 0)
            cards.append(("CP", *ports[i], *other))
        for i, (tag, ordinal) in enumerate(ports):
            voltage = (1.0, 0.25) if i % 2 == 0 else (-0.4, 0.75)
            cards.extend([("EX", 0, tag, ordinal, 0, *voltage), ("XQ", 0)])
        cards.append(("EN",))
        fmt = fixed if printed else free
        text = "\n".join([f"CM {name}", "CE", *map(fmt, cards)]) + "\n"
        yield name, text.encode("ascii"), targets, wavelength


def reference(engine, binaries, deck, targets, wavelength):
    """Verify diagnostic equivalence, then reconstruct CP's Y from units 95 and 96."""
    printed = engine == "nec"
    with TemporaryDirectory() as tmp:
        reports = []
        for label, build in zip(("ordinary", "trace"), binaries, strict=True):
            path = Path(tmp) / label
            path.mkdir()
            (path / "case.nec").write_bytes(deck)
            driver.invoke(build / engine, deck if printed else driver.INPUT, path)
            if (path / (engine + ".stderr")).read_bytes() or (
                path / "case.nec"
            ).read_bytes() != deck:
                raise ValueError("unexpected stderr or changed CP deck")
            reports.append((path / ("nec.stdout" if printed else "case.out")).read_text("ascii"))
        report, trace = reports
        if listing_hash(report) != listing_hash(trace):
            raise ValueError("CP diagnostics changed the listing")
        count = len(targets)
        n = 11 * count
        header = np.loadtxt(path / "fort.88")
        if tuple(header) != (n, 0, n, 299.8 / wavelength, wavelength, 1.0):
            raise ValueError("unexpected CP structure or frequency")
        feed = np.loadtxt(path / "fort.96")
        segments = np.loadtxt(path / "fort.95")
        indices = np.asarray([i - 1 for _, _, i in targets])
        if feed.shape != (count, 8) or segments.shape != (count * n, 17):
            raise ValueError("unexpected CP diagnostic dimensions")
        np.testing.assert_array_equal(feed[:, 1], indices + 1)
        voltage = feed[:, 2] + 1j * feed[:, 3]
        current = (segments[:, -2] + 1j * segments[:, -1]).reshape(count, n) * header[4]
        np.testing.assert_array_equal(
            current[np.arange(count), indices], feed[:, 4] + 1j * feed[:, 5]
        )
        y = current[:, indices] / voltage[:, None]
        rows = compute(targets, y)
        if "\n".join(records(rows)) not in report:
            raise ValueError("computed isolation differs from native listing")
        return report, y


def check(profile, name, deck, report, targets, reference_y=None):
    run = simulate(deck, dialect=PROFILES[profile][0])
    comparison = compare(report, run.listing)
    if not comparison.passed:
        raise ValueError(f"{profile}/{name}: {comparison.note}")
    if len(run.results) != len(targets) or any(r.coupling for r in run.results[:-1]):
        raise ValueError("unexpected CP drive sequence or early isolation data")
    pairs = run.results[-1].coupling
    if (
        len(pairs) != len(targets) * (len(targets) - 1) // 2
        or "\n".join(records(pairs)) not in report
    ):
        raise ValueError("missing or different CP rows")
    difference = None
    if reference_y is not None:
        indices = np.asarray([i - 1 for _, _, i in targets])
        y = np.stack(
            [r.solution.currents[indices] / r.solution.ports[0].voltage for r in run.results]
        )
        np.testing.assert_allclose(y, reference_y, rtol=1e-8, atol=1e-12)
        difference = float(np.max(abs(y - reference_y)))
    return dict(
        profile=profile,
        name=name,
        drives=len(targets),
        pairs=len(pairs),
        max_abs_dY_S=difference,
        first_db=pairs[0].db,
        listing_sha256=listing_hash(report),
    )


def measure(build, runs):
    for profile in PROFILES:
        printed = profile == "fixed"
        engine = "nec" if printed else "nec2dx"
        binaries = builds(build, runs, engine)
        for name, deck, targets, wavelength in probes(printed):
            report, y = reference(engine, binaries, deck, targets, wavelength)
            yield check(profile, name, deck, report, targets, y)
        (case,) = fixtures(profile=profile, names=("guide06",))
        deck, report = case.load(runs)
        yield check(profile, "guide06", deck, report, ((1, 1, 1), (2, 1, 5)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build"))
    parser.add_argument("--runs", type=Path, required=True)
    args = parser.parse_args()
    torch.set_num_threads(1)
    results = list(measure(args.build, args.runs))
    if len(results) != 16 or sum(row["pairs"] for row in results) != 38:
        raise ValueError("incomplete CP replay")
    writer = csv.DictWriter(sys.stdout, list(results[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
