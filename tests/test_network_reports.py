"""Keep network card declarations, terminal currents and feed currents separate."""

from pathlib import Path
import unittest

from compatibility.network_reports import read_report
from antsolve.compat import simulate

BASE = Path(__file__).resolve().parents[1] / "benchmarks/networks"


class NetworkReports(unittest.TestCase):
    def test_profiles_and_power(self):
        for name in ("manual5", "direct", "crossed", "admittance", "shunts", "above_soil"):
            for style, dialect in (("fixed", "fixed-bz"), ("free", "free")):
                with self.subTest(case=name, dialect=dialect):
                    data = (BASE / style / (name + ".nec")).read_bytes()
                    run = simulate(data, dialect=dialect)
                    tables = {t.kind: t for t in read_report(run.listing).tables}
                    s = run.results[0].solution
                    card = s.networks[0]
                    declarations = tables[card.kind].rows
                    self.assertEqual(len(declarations), 11 if name == "manual5" else 1)
                    self.assertEqual(len(tables["terminal"].rows), len(declarations) + 1)
                    self.assertEqual(tables["terminal"].rows[-1][:2], tables["feed"].rows[0][:2])
                    self.assertNotEqual(
                        tables["terminal"].rows[-1][4:6], tables["feed"].rows[0][4:6]
                    )
                    self.assertAlmostEqual(tables["power"].rows[3][0], s.network_loss, delta=1e-7)
                    if card.kind == "TL":
                        self.assertGreater(declarations[0][5], 0)
                        self.assertEqual(declarations[0][-1], -1 if card.values[0] < 0 else 1)
                    emulated = name == "manual5" and style == "fixed"
                    self.assertEqual("storage layout emulated" in run.listing, emulated)
                    self.assertEqual("MATRIX FILE STORAGE" in run.listing, emulated)
                    self.assertEqual("CP TIME TAKEN" in run.listing, emulated)

    def test_reader_rejects_damaged_rows(self):
        text = simulate((BASE / "free/direct.nec").read_bytes()).listing
        for replacement in ("sideways", "CROSSED", " " * 8):
            with self.assertRaises(ValueError):
                read_report(text.replace("STRAIGHT", replacement))
        needle = next(row for row in text.splitlines() if "STRAIGHT" in row)
        with self.assertRaises(ValueError):
            read_report(text.replace(needle, needle[:40] + "*" * 12 + needle[52:]))

    def test_mixed_network_headers_preserve_group_order(self):
        data = (BASE / "free/direct.nec").read_text("ascii")
        data = data.replace("EX 0", "NT 1 11 2 11 .012 .006 -.01 -.005 .016 .003\nEX 0")
        run = simulate(data)
        kinds = [t.kind for t in read_report(run.listing).tables]
        self.assertEqual(kinds[2:6], ["TL", "NT", "terminal", "feed"])
