"""Dual-reader wire controls. Only the explicit main program can start Fortran."""

import argparse
import csv
from dataclasses import dataclass
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

from compatibility.acceptance import compare
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from compatibility.reports import read_report
from antsolve.compat import simulate

ROOT = Path(__file__).resolve().parents[1]
PIN = "9a067257dc53a08aace9e1a86ff45b6f40af37f5fdb534fb90239790f94e5181"


def card(code, ints, *values):
    """Fixed 1981 I3, I5 and explicit F fields, also readable by NEC2DX."""
    fields = f"{ints[0]:3d}" + "".join(f"{v:5d}" for v in ints[1:])
    return code + fields + "".join(f"{v:10.5f}" for v in values).rstrip("0")


@dataclass(frozen=True)
class Case:
    name: str
    segments: int
    feed: tuple[int, int]
    geometry: tuple[str, ...]
    ground: bool = False
    ek: bool = False

    def deck(self):
        lines = [f"CE Wire control {self.name}", *self.geometry, card("GE", (int(self.ground), 0))]
        if self.ground:
            lines.append("GN  1")
        if self.ek:
            lines.append("EK")
        lines += [
            card("EX", (0, *self.feed, 0), 1),
            card("RP", (0, 4, 2, 1000), 15, 20, 20, 90),
            "EN",
        ]
        return ("\n".join(lines) + "\n").encode("ascii")

    @property
    def free_only(self):
        return any(c.startswith("GH") for c in self.geometry)


def cases():
    arc = card("GA", (1, 12), 0.16, 0, 180, 0.001)
    short = card("GA", (1, 9), 0.22, -35, 35, 0.001)
    taper = card("GW", (1, 7), 0, 0, -0.25, 0, 0, 0.25, 0)
    growth = card("GC", (0, 0), 1.1, 0.0005, 0.0015)
    yield Case("arc", 12, (1, 6), (arc,))
    yield Case("arc_ground", 12, (1, 6), (arc,), ground=True)
    yield Case("arc_reverse", 12, (1, 6), (card("GA", (1, 12), 0.16, 150, -45, 0.001),))
    yield Case("loop", 24, (1, 1), (card("GA", (1, 24), 0.16, 0, 360, 0.001),))
    yield Case("loop_reverse", 24, (1, 12), (card("GA", (1, 24), 0.16, 275, -85, 0.001),))
    yield Case("closed_arch", 21, (2, 5), (arc, card("GW", (2, 9), -0.16, 0, 0, 0.16, 0, 0, 0.001)))
    yield Case("arc_reflect", 18, (11, 5), (short, card("GX", (10, 100))))
    yield Case("arc_rotate", 27, (21, 5), (short, card("GR", (10, 3))))
    yield Case(
        "arc_move",
        18,
        (11, 5),
        (short, card("GM", (10, 1), 15, 0, 0, 0, 0.35, 0), card("GS", (0, 0), 0.8)),
    )
    yield Case("taper", 7, (1, 4), (taper, growth))
    yield Case("taper_ek", 7, (1, 4), (taper, growth), ek=True)
    yield Case("taper_radii", 7, (1, 4), (taper, card("GC", (0, 0), 1, 0.002, 0.0005)))
    yield Case("taper_lengths", 7, (1, 4), (taper, card("GC", (0, 0), 0.9, 0.001, 0.001)))
    yield Case(
        "taper_oblique",
        9,
        (1, 5),
        (
            card("GW", (1, 9), -0.12, 0.19, 0.4, 0.1, -0.1, 0.1, 0),
            card("GC", (0, 0), 0.91, 0.0017, 0.0007),
        ),
        ground=True,
    )
    yield Case("taper_copy", 14, (11, 4), (taper, growth, card("GM", (10, 1), 0, 0, 0, 0.3, 0, 0)))
    yield Case(
        "arc_taper", 19, (2, 4), (arc, card("GW", (2, 7), -0.16, 0, 0, -0.16, 0.28, 0, 0), growth)
    )
    yield Case(
        "unused_fields",
        19,
        (2, 4),
        (
            card("GA", (1, 12), 0.16, 0, 180, 0.001, 1.9, 2, 3),
            card("GW", (2, 7), -0.16, 0, 0, -0.16, 0.28, 0, 0),
            card("GC", (2, 7), 1.1, 0.0005, 0.0015, 4, 3, 2, 1),
        ),
    )
    for name, length, ry, rx2, ry2 in (
        ("helix", 0.2, 0.04, 0.04, 0.04),
        ("helix_reversed", -0.2, 0.04, 0.04, 0.04),
        ("helix_default", 0.2, 0, 0.04, 0),
        ("helix_ellipse", 0.2, 0.03, 0.04, 0.02),
        ("helix_ellipse_y", 0.2, 0.06, 0.04, 0.06),
        ("helix_cone", 0.2, 0.04, 0.06, 0),
        ("helix_cone_reversed", -0.2, 0.035, 0.02, 0.025),
        ("helix_cone_zero", 0.2, 0, 0.06, 0),
    ):
        yield Case(
            name, 20, (1, 10), (card("GH", (1, 20), 0.1, length, 0.04, ry, rx2, ry2, 0.001),)
        )
    yield Case(
        "coils",
        40,
        (2, 10),
        (
            card("GH", (1, 20), 0.1, 0.2, 0.04, 0, 0.04, 0, 0.001),
            card("GM", (0, 0), 0, 90, 0, 0.2, 0, 0),
            card("GH", (2, 20), 0.1, -0.2, 0.04, 0.04, 0.06, 0.06, 0.001),
        ),
    )


def _check_bytes(item, data):
    if not (0 < item.segments <= 40 and item.segments**2 <= 4000):
        raise driver.Guarded("wire dimension exceeds audited limit")
    rows = []
    for line in data.decode("ascii").splitlines()[1:]:
        code = line[:2]
        if len(line) > 79 or code not in (
            "GA",
            "GW",
            "GC",
            "GH",
            "GM",
            "GX",
            "GR",
            "GS",
            "GE",
            "GN",
            "EK",
            "EX",
            "RP",
            "EN",
        ):
            raise driver.Guarded("unexpected record")
        nints = 4 if code in ("GN", "EK", "EX", "RP", "EN") else 2
        pos = 2
        numbers = []
        for index, width in enumerate([3] + [5] * (nints - 1) + [10] * (6 if nints == 4 else 7)):
            field = line[pos : pos + width].strip()
            if index >= nints and field and "." not in field:
                raise driver.Guarded("implicit decimal")
            numbers.append(Decimal(field or "0"))
            pos += width
        tokens = [Decimal(token) for token in line[2:].split()]
        if numbers != tokens + [0] * (len(numbers) - len(tokens)):
            raise driver.Guarded("fixed and free records disagree")
        rows.append((code, *numbers))
    segments = 0
    for code, i, j, *_ in rows:
        if code in ("GW", "GA", "GH"):
            segments += j
        elif code == "GM":
            segments *= 1 + j
        elif code == "GR":
            segments *= j
        elif code == "GX":
            if j != 100:
                raise driver.Guarded("unexpected reflection")
            segments *= 2
    if segments != item.segments or not 1 <= item.feed[1] <= segments:
        raise driver.Guarded("wrong segmentation or feed")
    if (
        rows[-3][:5] != ("EX", 0, *item.feed, 0)
        or rows[-2][:5] != ("RP", 0, 4, 2, 1000)
        or rows[-1][0] != "EN"
    ):
        raise driver.Guarded("unexpected control cards")


def checked_inputs():
    controls = {item: item.deck() for item in cases()}
    if hashlib.sha256(b"".join(controls.values())).hexdigest() != PIN:
        raise driver.Guarded("review the wire controls before use")
    for item, data in controls.items():
        _check_bytes(item, data)
    return controls


def replay(printed, build, output):
    inputs = checked_inputs()
    output.mkdir(parents=True)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        (
            "solver",
            "case",
            "input_sha256",
            "reference_listing_sha256",
            "segments",
            "resistance",
            "reactance",
            "printed",
            "changed",
            "pass",
            "note",
        )
    )
    failed = []
    for folder, manifest, solver, dialect in (
        (printed, "printed", "nec", "fixed-bz"),
        (build, "fortran", "nec2dx", "free"),
    ):
        executable = folder.resolve() / solver
        guard = (ROOT / "compatibility" / manifest / "build.json").read_text()
        if digest(executable) != json.loads(guard)["executables"][solver]["sha256"]:
            raise driver.Guarded("unknown executable " + solver)
        for case, deck in inputs.items():
            fixed = dialect == "fixed-bz"
            if case.free_only and fixed:
                continue
            path = output / solver / case.name
            path.mkdir(parents=True)
            (path / "case.nec").write_bytes(deck)
            driver.invoke(executable, deck if fixed else driver.INPUT, path, timeout=5)
            if (path / (solver + ".stderr")).read_bytes():
                raise driver.Guarded("unexpected solver stderr")
            text = (path / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
            reference = read_report(text)
            if [(t.kind, len(t.rows)) for t in reference.tables] != [
                ("segment", case.segments),
                ("frequency", 1),
                ("feed", 1),
                ("current", case.segments),
                ("power", 5),
                ("RP", 8),
            ]:
                raise driver.Guarded(f"unexpected native tables for {solver} {case.name}")
            feed = reference.tables[2].rows[0]
            if not 1 <= feed[1] <= case.segments or feed[0] != case.feed[0]:
                raise driver.Guarded("native feed outside requested wire")
            run = simulate(deck, dialect=dialect)
            (path / "candidate.out").write_text(run.listing, "ascii")
            result = compare(text, run.listing)
            if not result.passed:
                failed.append((solver, case.name))
            writer.writerow(
                (
                    solver,
                    case.name,
                    sha(deck),
                    listing_hash(text),
                    case.segments,
                    *feed[6:8],
                    result.printed_fields,
                    result.different_fields,
                    int(result.passed),
                    result.note,
                )
            )
    if failed:
        raise SystemExit(f"failed wire control comparisons {failed}")


class WireControls(unittest.TestCase):
    def test_reviewed_wire_decks(self):
        controls = checked_inputs()
        self.assertEqual(sum(item.free_only for item in controls), 9)
        self.assertEqual(len(controls), 26)
        for item, deck in controls.items():
            with self.subTest(name=item.name), self.assertRaises(driver.Guarded):
                _check_bytes(item, deck.replace(b"RP  0", b"RP  2"))

    def test_changed_wire_requires_reaudit(self):
        from unittest.mock import patch

        with (
            patch.object(Case, "deck", return_value=b"CE\nEN\n"),
            self.assertRaises(driver.Guarded),
        ):
            checked_inputs()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--printed", type=Path, default=Path(".build/printed"))
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--output", type=Path, help="retain reports and decks in a new directory")
    args = parser.parse_args()
    if args.output:
        replay(args.printed, args.build, args.output)
    else:
        with TemporaryDirectory() as work:
            replay(args.printed, args.build, Path(work) / "cases")
