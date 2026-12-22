"""Replay small wire geometry and terrain examples through the two pinned builds.

The unittest path uses only the stored checkpoints. Only the explicit module
entry point runs Fortran. There is no option to supply an arbitrary deck.
"""

import argparse
import json
from pathlib import Path
import tempfile
import unittest

from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.lineage.cards import fixed_records
from compatibility.models import corpus
from compatibility.surface_reports import read_report
from tests.test_mixed_combinations_reference import _card as c, _grid

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = ROOT / "compatibility" / "joins" / "wire-controls.tsv"
INPUT_SHA = "ce2c8958a1e24fcd181d49dd9e052b6fc3b3a3aa22c53b85bc0a763be3bd7223"
NEAR = [c(key, (0, 2, 1, 2), -0.05, 0.1, 0.15, 0.45, 0.0, 0.27) for key in ("NE", "NH")]


def rp(mode, option=1000):
    return c("RP", (mode, 4, 2, option), 5.0, 15.0, 20.0, 100.0)


def _deck(label, lines):
    return ("\n".join([f"CE {label}", *lines, "EN"]) + "\n").encode("ascii")


def transformations():
    one = c("GW", (1, 7), 0.18, 0.13, -0.25, 0.18, 0.13, 0.25, 0.001)
    above = c("GW", (1, 7), 0.18, 0.13, 0.10, 0.18, 0.13, 0.60, 0.001)
    second = c("GW", (2, 7), 0.54, 0.06, -0.22, 0.54, 0.06, 0.22, 0.001)
    patch = c("SP", (0, 0), 0.42, 0.04, 0.10, 38.0, 24.0, 0.008)
    connected = c("SP", (0, 0), 0.18, 0.13, 0.10, 90.0, 0.0, 0.008)
    other_end = c("SP", (0, 0), 0.18, 0.13, 0.60, 90.0, 0.0, 0.008)
    gx = c("GX", (10, 100))
    gr = c("GR", (10, 3))
    copies = c("GM", (10, 2), 0.0, 0.0, 30.0, 0.27, -0.09, 0.01)
    cross = c("GW", (1, 8), -0.24, 0.0, 0.0, 0.24, 0.0, 0.0, 0.001)
    stem = c("GW", (2, 4), 0.0, 0.0, 0.0, 0.0, 0.24, 0.0, 0.002)
    radial = c("GW", (1, 4), 0.0, 0.0, 0.01, 0.24, 0.0, 0.01, 0.001)
    tower = c("GW", (2, 4), 0.0, 0.0, 0.01, 0.0, 0.0, 0.25, 0.001)
    # Deliberately invalid physical geometry, isolating TRIO's repeated
    # SBF calls when two single segments meet at both ends.
    bridge = c("GW", (1, 1), 0, 0, 0, 0.08, 0, 0, 0.001)
    reverse = c("GW", (2, 1), 0.08, 0, 0, 0, 0, 0, 0.001)
    arms = [
        c("GW", (3, 3), 0, 0, 0, 0, 0.24, 0, 0.001),
        c("GW", (4, 2), 0.08, 0, 0, 0.12, 0, 0.12, 0.001),
    ]
    for label, geo, ge, tag, seg, extra in [
        ("rotate", [one, gr], 0, 21, 4, []),
        ("mirror_xy", [one, c("GX", (10, 110))], 0, 31, 4, []),
        ("mirror_xz", [above, c("GX", (10, 101))], -1, 31, 4, []),
        ("mirror_ground", [above, gx], 1, 11, 4, []),
        ("move_copies", [one, copies], 0, 21, 4, []),
        (
            "move_subset",
            [
                one,
                second,
                c("GM", (10, 2), 0.0, 0.0, 90.0, 0.0, 0.0, 0.0, 2.0),
                c("GS", (0, 0), 0.75),
            ],
            0,
            22,
            4,
            [],
        ),
        ("move_all", [one, gx, c("GM", (20, 0), 0.0, 0.0, 20.0, 0.18, 0.0, 0.0)], 0, 31, 4, []),
        ("move_tilt", [one, gx, c("GM", (20, 0), 20.0, 0.0, 0.0, 0.0, 0.0, 0.0)], 0, 31, 4, []),
        ("rotate_and_add", [one, gr, second], 0, 2, 4, []),
        ("rotate_mixed", [one, patch, gr], 0, 21, 4, []),
        ("mirror_mixed", [one, patch, gx], 0, 11, 4, []),
        ("move_mixed", [one, patch, copies], 0, 21, 4, []),
        ("scale_all", [one, patch, second, c("GS", (2, 2), 0.75, 4)], 0, 1, 4, []),
        ("rotate_contact", [above, connected, gr], 0, 21, 4, []),
        ("mirror_contact", [patch, above, connected, gx], 0, 11, 4, []),
        ("rotate_two_contacts", [above, connected, patch, other_end, gr], 0, 1, 3, []),
        ("duplicate_reversed", [bridge, reverse, *arms], 0, 3, 1, []),
        ("duplicate_forward", [bridge, bridge, *arms], 0, 3, 1, []),
        ("tap", [cross, stem], 0, 2, 2, ["EK", *NEAR]),
        (
            "cross",
            [cross, c("GW", (2, 8), -0.06, -0.24, 0.0, 0.06, 0.24, 0.0, 0.002)],
            0,
            2,
            2,
            ["EK", *NEAR],
        ),
        (
            "near_tap",
            [cross, c("GW", (2, 4), 0.0, 0.00003, 0.0, 0.0, 0.24003, 0.0, 0.002)],
            0,
            2,
            2,
            ["EK", *NEAR],
        ),
        (
            "unequal",
            [
                c("GW", (1, 4), 0.0, 0.0, -0.24, 0.0, 0.0, 0.0, 0.001),
                c("GW", (2, 4), 0.0, 0.0, 0.0, 0.0, 0.0, 0.24, 0.002),
            ],
            0,
            1,
            4,
            ["EK", *NEAR],
        ),
        (
            "snap",
            [c("GW", (1, 4), 0.125, 0.035, 0.00003, 0.125, 0.035, 0.24003, 0.001)],
            1,
            1,
            1,
            ["EK"],
        ),
        ("explicit_screen", [radial, c("GR", (10, 6)), tower], 1, 2, 1, []),
    ]:
        lines = [*geo, c("GE", (ge, 0)), c("FR", (0, 1, 0, 0), 299.8)]
        if ge == 1:
            lines.append("GN  1")
        if extra:
            lines.append(extra[0])
        lines.extend([c("EX", (0, tag, seg, 0), 1.0), *extra[1:], rp(0)])
        yield label, _deck(label, lines)


def terrain():
    one = c("GW", (1, 7), 0.11, 0.04, 0.08, 0.15, 0.04, 0.56, 0.001)
    pole = c("GW", (1, 5), 0.0, 0.0, 0.0, 0.0, 0.0, 0.24, 0.001)
    patch = c("SP", (0, 0), 0.24, 0.19, 0.29, 38.0, 24.0, 0.008)
    screen = c("GN", (0, 32, 0, 0), 13.0, 0.005, 0.3, 0.001)
    soil = c("GN", (0, 0, 0, 0), 13.0, 0.005)
    cliff = c("GN", (0, 0, 0, 0), 13.0, 0.005, 4.0, 0.008, 0.26, 0.15)
    gd = c("GD", (0, 0, 0, 0), 4.0, 0.008, 0.26, 0.15)
    angled = c("GD", (0, 0, 0, 0), 6.0, 0.002, 0.29, -0.15)
    drive = c("EX", (0, 1, 4, 0), 1.0)
    base = [one, "GE  1", c("FR", (0, 1, 0, 0), 299.8)]
    fed_pole = [pole, "GE  1", c("EX", (0, 1, 1, 0), 1.0)]
    for label, lines in [
        ("ge_without_gn", fed_pole + [rp(0)]),
        ("late_screen", fed_pole + [c("FR", (0, 2, 0, 0), 200.0, 10.0), rp(0), screen]),
        ("screen_change", fed_pole + [rp(0), screen, rp(0)]),
        ("screen_pending", fed_pole + [rp(4), screen]),
        ("screen_off", fed_pole + [screen, "GN -1", rp(4)]),
        ("screen4", base + [screen, drive, rp(4)]),
        ("radials", base + [screen, drive, *NEAR, rp(0), rp(4)]),
        ("step", base + [cliff, drive, rp(2), rp(3)]),
        ("step_gd", base + [soil, gd, drive, rp(2), rp(3)]),
        ("step_change", base + [soil, drive, rp(0), gd, rp(2), angled, rp(3)]),
        ("composite", base + [screen, gd, drive, rp(5), rp(6)]),
        ("early_gd", base + [gd, screen, drive, rp(5), rp(6)]),
        ("surface", [one, patch, "GE  1", screen, gd, drive, *NEAR, rp(5), rp(6)]),
        ("pole", [pole, "GE  1", screen, gd, c("EX", (0, 1, 1, 0), 1.0), *NEAR, rp(4)]),
        ("finite", [pole, "GE  1", soil, c("EX", (0, 1, 1, 0), 1.0), rp(0)]),
        ("sweep", [one, "GE  1", c("FR", (0, 2, 0, 0), 170.0, 20.0), screen, gd, drive, rp(5)]),
        ("perfect", [one, "GE  1", c("GN", (1, 0, 0, 0)), gd, drive, rp(2), rp(3)]),
        (
            "perfect_inline",
            [one, "GE  1", c("GN", (1, 0, 0, 0), 0.0, 0.0, 4.0, 0.008, 0.26, 0.15), drive, rp(2)],
        ),
        ("norton", [one, "GE  1", screen, drive, c("RP", (1, 3, 2, 0), 1.0, 0.0, 0.2, 60.0, 20.0)]),
        ("directive", [one, "GE  1", screen, gd, drive, rp(5, 1011), rp(6, 1500)]),
        (
            "incident",
            [
                one,
                "GE  1",
                c("FR", (0, 1, 0, 0), 299.8),
                screen,
                gd,
                c("EX", (1, 1, 1, 0), 15.0, 30.0, 10.0),
                rp(5),
            ],
        ),
        (
            "step_som",
            [
                one,
                "GE  1",
                c("FR", (0, 1, 0, 0), 149.9),
                c("GN", (2, 0, 0, 0), 13.0, 0.005),
                gd,
                drive,
                rp(2),
                rp(3),
            ],
        ),
    ]:
        yield label, _deck(label, lines)


def segment_order():
    """Expose changes in vertex order through beta on vertical segments."""
    cross = [
        c("GW", (1, 4), 0.7, 0, 0.5, 0.5, 0, 0.5, 0.001),
        c("GW", (2, 3), 0.6, 0, 0, 0.6, 0, 0.5, 0.001),
        c("GW", (3, 2), 0.6, 0, 0.5, 0.6, 0.2, 0.5, 0.001),
    ]
    turn = [
        c("GW", (1, 5), 0, 0, 0, 0, 0.3, 0, 0.001),
        c("GM", (0, 0), 90, 0, 45, 0.12, 0.8, 0),
    ]
    radial = [
        c("GW", (1, 4), 0, 0, 0, 0.2, 0, 0, 0.001),
        c("GR", (1, 4)),
        c("GM", (0, 0), 90, 0, 45, 0.4, 0.6, 0),
    ]
    tap = c("GW", (2, 1), 0.12, 0.8, 0.24, 0.32, 0.8, 0.24, 0.001)
    for label, cards in (
        ("cross_axis", cross),
        ("move_axis", turn),
        ("radial_axis", radial),
        ("scale_axis", [*turn, c("GX", (1, 100)), c("GS", (0, 0), 0.3)]),
        ("tap_axis", [*turn, tap]),
    ):
        yield label, _deck(label, [*cards, "GE"])


def preflight():
    """Only run the reviewed controls, read identically by both dialects."""
    data = dict([*transformations(), *terrain(), *segment_order()])
    if len(data) != 51 or sha(b"".join(data.values())) != INPUT_SHA:
        raise driver.Guarded("wire controls changed")
    for item in data.values():
        if max(map(len, item.splitlines())) > 79 or corpus.fingerprint(
            list(fixed_records(item))
        ) != corpus.fingerprint(corpus.records(item)):
            raise driver.Guarded("wire control dialect mismatch")
    return data


HEADER = "case\tsegments\tpatches\tfeed_R_ohm\tfeed_X_ohm\tRP_first_dB\tRP_last_dB\tfields"


def checkpoint(name, report):
    """Record the first feed and total gain at the first and last directions."""
    tables = report.tables
    n, m = (sum(len(t.rows) for t in tables if t.kind == kind) for kind in ("segment", "patch"))
    r, x = next((t.rows[0][6:8] for t in tables if t.kind == "feed"), ("-", "-"))
    gains = [row[4] for t in tables if t.kind == "RP" for row in t.rows] or ["-"]
    count = sum(len(row) for t in tables for row in t.rows)
    return "\t".join(map(str, (name, n, m, r, x, gains[0], gains[-1], count)))


def _expected():
    heading, *rows = EXPECTED.read_text("ascii").splitlines()
    if heading != HEADER:
        raise ValueError("wrong wire checkpoints")
    return {line.split("\t", 1)[0]: line for line in rows}


def replay(printed, build, output, candidate):
    """Retain native logs, input bytes, and optional candidate comparisons."""
    inputs = preflight()
    expected = _expected()
    output.mkdir(parents=True)
    fixed = {}
    for base, manifest, solver, generator, dialect in (
        (printed, "printed", "nec", "somnec", "fixed-bz"),
        (build, "fortran", "nec2dx", "somnec2d", "free"),
    ):
        base = base.resolve()
        pinned = json.loads((ROOT / "compatibility" / manifest / "build.json").read_text())[
            "executables"
        ]
        for binary in (solver, generator):
            if digest(base / binary) != pinned[binary]["sha256"]:
                raise driver.Guarded("unverified executable " + binary)
        differences = fields = 0
        for name, data in inputs.items():
            folder = output / solver / name
            folder.mkdir(parents=True)
            (folder / "case.nec").write_bytes(data)
            if name == "step_som":
                _grid(base / generator, folder)
            driver.invoke(
                base / solver, data if solver == "nec" else driver.INPUT, folder, timeout=5
            )
            if (folder / (solver + ".stderr")).read_bytes():
                raise driver.Guarded("unexpected solver diagnostic")
            path = folder / ("nec.stdout" if solver == "nec" else "case.out")
            text = path.read_text("ascii")
            native = read_report(text)
            if checkpoint(name, native) != expected[name]:
                raise ValueError(f"{name} changed in {solver}")
            if solver == "nec":
                fixed[name] = native
            elif fixed[name].controls != native.controls or fixed[name].tables != native.tables:
                raise ValueError(f"native disagreement in {name}")
            if candidate:
                from compatibility.acceptance import compare
                from antsolve.compat import simulate

                listing = simulate(data, dialect=dialect).listing
                (folder / "candidate.out").write_text(listing, "ascii")
                result = compare(text, listing)
                if not result.passed:
                    raise ValueError(f"{solver} {name} did not match ({result.note})")
                differences += result.different_fields
                fields += result.printed_fields
        print(solver, len(inputs), "native controls verified", flush=True)
        if candidate:
            print(
                fields, "fields compared,", differences, "different at print precision", flush=True
            )


class WireControls(unittest.TestCase):
    def test_vertical_segment_azimuths(self):
        from antsolve.compat import simulate

        # Segment number and printed beta in both native listings.
        expected = {
            "cross_axis": (7, 0.0),
            "move_axis": (3, -45.01101),
            "radial_axis": (14, 45.47529),
            "scale_axis": (8, -134.99388),
            "tap_axis": (4, 135.00551),
        }
        for name, data in segment_order():
            for dialect in ("free", "fixed-bz"):
                with self.subTest(name=name, dialect=dialect):
                    report = read_report(simulate(data, dialect=dialect).listing)
                    rows = next(t.rows for t in report.tables if t.kind == "segment")
                    number, beta = expected[name]
                    self.assertEqual(rows[number - 1][6], beta)

    def test_read_identically(self):
        self.assertEqual(tuple(preflight()), tuple(_expected()))

    def test_printed_checkpoints(self):
        from antsolve.compat import simulate

        expected = _expected()
        for name, data in preflight().items():
            with self.subTest(case=name):
                report = read_report(simulate(data).listing)
                self.assertEqual(checkpoint(name, report), expected[name])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--printed", type=Path, default=Path(".build/printed"))
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--output", type=Path, help="store complete logs in a fresh directory")
    parser.add_argument("--candidate", action="store_true", help="also compare the local backend")
    args = parser.parse_args()
    if args.output:
        replay(args.printed, args.build, args.output, args.candidate)
    else:
        with tempfile.TemporaryDirectory() as directory:
            replay(args.printed, args.build, Path(directory) / "wire", args.candidate)
