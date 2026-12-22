"""Mutation controls for the independent native WG artifact comparator."""

import os
from pathlib import Path
import shutil
import struct
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from compatibility import frozen, green_reports, ngf, patch_join
from compatibility.acceptance.inventory import fixtures
from compatibility.printed.replay import records
from antsolve.compat import simulate


def _frame(parts):
    raw = bytearray()
    for part in parts:
        size = struct.pack("<i", len(part))
        raw += size + part + size
    return bytes(raw)


def _replace(raw, number, start, data):
    parts = list(records(raw))
    row = parts[number]
    parts[number] = row[:start] + data + row[start + len(data) :]
    return _frame(parts)


def _value(raw, number, start, fmt, value):
    return _replace(raw, number, start, struct.pack("<" + fmt, value))


def _pair(deck, dialect="free"):
    run = simulate(deck, dialect=dialect)
    (raw,) = run.artifacts.values()

    def check(candidate, *, reference=raw, text=run.listing, source=deck):
        green_reports.compare(
            reference, candidate, reference_text=run.listing, candidate_text=text, deck=source
        )

    check(raw)
    return check, raw, run.listing


class GreenReportTests(unittest.TestCase):
    def test_unrelated_model_has_no_public_product(self):
        self.assertEqual(green_reports.load_public(Path("unused"), "public/guide09", "fixed"), {})
        self.assertEqual(green_reports.load_public(Path("unused"), "guide10", "other"), {})

    @unittest.skipUnless(os.environ.get("ANTSOLVE_STUDY"), "needs the native replay")
    def test_authenticated_public_pair(self):
        study = Path(os.environ["ANTSOLVE_STUDY"])
        for profile, dialect, folder in (
            ("free", "free", "models/dx/guide10"),
            ("fixed", "fixed-bz", "printed-guide/runs/nec/guide10"),
        ):
            (case,) = fixtures("public", profile, ("guide10",))
            program, text = case.load(study)
            ((name, archive),) = green_reports.load_public(study, case.model, profile).items()
            run = simulate(program, dialect=dialect)
            green_reports.compare(
                archive,
                run.artifacts[name],
                reference_text=text,
                candidate_text=run.listing,
                deck=program,
            )
            # Verify that the source check still rejects a numerically
            # equivalent file with one unused COMMON byte changed.
            with TemporaryDirectory() as work:
                base = Path(work)
                for relative in {Path(case.report).parent, Path(folder)}:
                    shutil.copytree(study / relative, base / relative)
                path = base / folder / name
                modified = _value(archive, 9, len(list(records(archive))[9]) - 1, "B", 127)
                self.assertNotEqual(modified, archive)
                green_reports.compare(archive, modified, reference_text=text, candidate_text=text)
                path.write_bytes(modified)
                with self.assertRaisesRegex(ValueError, "unverified public"):
                    green_reports.load_public(base, "guide10", profile)

    def test_binary_records_and_active_storage(self):
        check, raw, _ = _pair(ngf.write_deck("single"))
        other = simulate(ngf.write_deck("single"), dialect="fixed-bz")
        for bad in (
            None,
            b"",
            raw[:-1],
            raw[1:],
            raw + raw,
            raw[:-4] + bytes(4),
            other.artifacts["fort.20"],
            _value(raw, 0, 0, "i", 6000),  # dimensions
            _value(raw, 0, 24, "d", float("nan")),  # frequency scale
            _value(raw, 1, 0, "d", 0.1250001),  # sub-display perturbation
            _value(raw, 2, 0, "d", 0),  # segment length
            _value(raw, 3, 0, "d", 1.0),  # orientation
            _value(raw, 4, 4, "i", -1),  # signed previous index
            _value(raw, 5, 4, "i", 6),  # tag
            _value(raw, 6, 0, "i", 5),  # storage case
            _value(raw, 6, 28, "i", 48),  # actual word count
            _value(raw, 7, 4, "i", 1),  # earlier pivot
            _value(raw, 7, 28, "B", ord("A")),  # first title byte
            _value(raw, 8, 0, "d", float("inf")),
            _value(raw, 8, 0, "d", 1.0),  # real part of first factor
            _value(raw, 8, 48 * 16 + 8, "d", 1.0),  # imaginary part of final factor
        ):
            with self.subTest(nbytes=len(bad or b"")), self.assertRaises(ValueError):
                check(bad)
        # Treat signed zero as equivalent. Ignore uninitialized partition
        # fields, the A4 padding and the fifth unused COMMON title line.
        check(_value(raw, 1, 7 * 8, "d", -0.0))
        check(_value(raw, 6, 20, "i", -999))
        check(_value(raw, 7, 28 + 4, "B", 255))
        check(_value(raw, 7, 28 + 4 * 19 * 8, "B", 255))

    def test_distinct_valid_pivots_same_operator(self):
        # Two legal factorizations of A=[[1,3],[2,4]]. The second exchanges
        # equations at step 1. Merely changing the pivot leaves a different A.
        deck = ngf.write_deck("single").replace(b"    7", b"    2")
        for dialect, integer in (("fixed-bz", "q"), ("free", "i")):
            check, raw, _ = _pair(deck, dialect)

            def factored(first, values):
                ip = struct.pack("<2" + integer, first, 2)
                data = np.array(values, dtype="<c16").tobytes(order="C" if integer == "q" else "F")
                return _replace(_replace(raw, 7, 0, ip), 8, 0, data)

            ordinary = factored(1, [[1, 3], [2, -2]])
            swapped = factored(2, [[2, 4], [0.5, 1]])
            check(swapped, reference=ordinary)
            check(_value(swapped, 8, 0, "d", 2 + 1e-9), reference=ordinary)
            with self.assertRaisesRegex(ValueError, "operator in mode 1"):
                check(_value(swapped, 8, 0, "d", 2 + 1e-6), reference=ordinary)
            with self.assertRaisesRegex(ValueError, "operator in mode 1"):
                check(_value(swapped, 7, 0, integer, 1), reference=ordinary)

    def test_later_mode_transform_and_individual_grid_samples(self):
        deck = b"""CE Three cells
GW 1 3 .125 0 .1 .125 0 .6 .001
GR 1 3
GE 1
FR 0 1 0 0 299.8
GN 2 0 0 0 4 .001
WG
EN
"""
        check, raw, _ = _pair(deck)
        check(_value(raw, 8, 0, "d", 123.0))  # GR leaves the first coefficient implicit
        for bad in (
            _value(raw, 0, 48, "d", 4.0001),  # permittivity in header
            _value(raw, 7, 1068 * 16, "d", 4.0001),  # embedded dielectric
            _value(raw, 7, 1069 * 16, "d", 0.021),  # radial interval
            _value(raw, 7, 17200, "i", 12),  # first grid count
            _value(raw, 8, 8 * 16, "d", 0.5),  # used complex transform entry
            _value(raw, 10, 26 * 16 + 8, "d", 2.0),  # final mode only
        ):
            with self.assertRaises(ValueError):
                check(bad)
        raw_grid = list(records(raw))[7]
        for sample in (0, 439, 440, 779, 780, 1067):
            # First and last samples of each of the three SOMNEC regions.
            offset = sample * 16 + 8
            (value,) = struct.unpack_from("<d", raw_grid, offset)
            check(_value(raw, 7, offset, "d", value + 1e-10))
            with self.assertRaisesRegex(ValueError, "grid differ"):
                check(_value(raw, 7, offset, "d", value + 1e-5))

    def test_disk_blocks_permutation_and_padding(self):
        deck = ngf.write_deck("single").replace(b"    7", b"   47")
        check, raw, _ = _pair(deck, "fixed-bz")
        # The second block holds 5 useful columns plus 37 inactive columns.
        check(_value(raw, 9, 47 * 5 * 16, "d", 1.5))
        with self.assertRaisesRegex(ValueError, "permutation"):
            check(_value(raw, 7, 0, "q", 0))
        bad = _value(raw, 9, 0, "d", 123.0)
        with self.assertRaisesRegex(ValueError, "reverse"):
            check(bad)
        with self.assertRaisesRegex(ValueError, "operator"):
            check(_value(bad, 10, 0, "d", 123.0))

    def test_saved_loads_and_surface_basis(self):
        check, raw, _ = _pair(frozen.writer(True))
        with self.assertRaisesRegex(ValueError, "loads differ"):
            check(_value(raw, 6, 3 * 16 + 8, "d", 0.001))
        check, raw, _ = _pair(patch_join.WRITER)
        with self.assertRaisesRegex(ValueError, "patches differ"):
            check(_value(raw, 5, 0, "d", 0.125))

    def test_bind_request_title_geometry_and_storage(self):
        deck = ngf.write_deck("single")
        check, raw, text = _pair(deck)
        check(raw, text=text.replace("\n", "\r\n"), source=None)
        for before, after in (
            ("Saved wire control", "Saved rank control"),
            ("  0.12500 ", "  0.22500 "),
            ("     49 COMPLEX NUMBERS", "     45 COMPLEX NUMBERS"),
            ("FREQUENCY= 2.9980E+02", "FREQUENCY= 2.9980E+01"),
            ("  WG  ", "  XQ  "),
        ):
            altered = text.replace(before, after)
            self.assertNotEqual(altered, text)
            with self.subTest(changed=before), self.assertRaises(ValueError):
                check(raw, text=altered)
        for change in (deck.replace(b"WG", b"XQ"), deck.replace(b"wire", b"rank")):
            with self.assertRaisesRegex(ValueError, "request or title"):
                check(raw, source=change)
