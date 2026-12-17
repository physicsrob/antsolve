"""The file adapter and the independent acceptance gate must agree on outputs."""

from io import BytesIO, StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from compatibility.acceptance.compare import compare
from necneo import simulate
from necneo.__main__ import main
from tests.test_green_jobs import READ, SAVE
from tests.test_plot_reference import CURRENT, GEOMETRY

BOTH = GEOMETRY + CURRENT + "EN\n"


def decision(run, **inputs):
    return compare(
        run.listing, run.listing, deck=run.program.source,
        reference_files=inputs.get("ref",run.artifacts),
        candidate_files=inputs.get("got",run.artifacts),
    )


class Effects(unittest.TestCase):
    def test_all_requested_files_are_mandatory(self):
        for deck in (BOTH, GEOMETRY+"XQ\nEN\n", SAVE):
            with self.subTest(deck=deck):
                run = simulate(deck)
                self.assertTrue(decision(run).passed, decision(run).note)
                self.assertFalse(decision(run,ref={},got={}).passed)
                self.assertFalse(decision(run,got={**run.artifacts,"extra":b"x"}).passed)
                for name,content in run.artifacts.items():
                    products=dict(run.artifacts)
                    del products[name]
                    self.assertFalse(decision(run,got=products).passed)
                    products[name]=content[:-2]
                    self.assertFalse(decision(run,got=products).passed)

    def test_unknown_files_use_byte_equality(self):
        run = simulate(GEOMETRY.replace("GE 0 1","GE")+"XQ\nEN\n")
        self.assertTrue(decision(run,ref={"a":b"x"},got={"a":b"x"}).passed)
        self.assertFalse(decision(run,ref={"a":b"x"},got={"a":b"y"}).passed)


class FileAdapter(unittest.TestCase):
    def setUp(self):
        root = TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.directory = Path(root.name)
        self.deck = self.directory/"antenna.nec"
        self.report = self.directory/"antenna.out"
        self.args = [str(self.deck),"-o",str(self.report)]

    def test_output_defaults_and_explicit_file_input(self):
        self.deck.write_text(SAVE,"ascii")
        self.assertEqual(main(self.args),0)
        saved=self.directory/"NGF2D.NEC"
        self.assertEqual(saved.read_bytes(),simulate(SAVE).artifacts[saved.name])
        self.assertIn("MATRIX STORAGE",self.report.read_text("ascii"))
        self.report.unlink()
        self.deck.write_text(READ,"ascii")
        with patch("sys.stderr",new_callable=StringIO) as stderr:
            self.assertEqual(main(self.args),1)
            self.assertIn("supplied file",stderr.getvalue())
            self.assertFalse(self.report.exists())
        self.assertEqual(main(self.args+["--green-file",str(saved)]),0)
        self.assertIn("ANTENNA INPUT PARAMETERS",self.report.read_text("ascii"))

    def test_no_clobber_or_partially_published_files(self):
        self.deck.write_text(BOTH,"ascii")
        for target in ("fort.8","PLTDAT.NEC",self.report.name):
            existing = self.directory/target
            existing.write_bytes(b"must survive")
            with self.subTest(target=target), patch("sys.stderr",new_callable=StringIO):
                self.assertEqual(main(self.args),1)
                self.assertEqual(set(self.directory.iterdir()),{self.deck,existing})
                self.assertEqual(existing.read_bytes(),b"must survive")
            existing.unlink()
        with patch("sys.stderr",new_callable=StringIO):
            self.assertEqual(main([*self.args[:-1],str(self.directory/"fort.8")]),1)
        self.assertEqual(set(self.directory.iterdir()),{self.deck})

    def test_stdout_after_artifacts_only(self):
        self.deck.write_text(BOTH,"ascii")
        products = self.directory/"data"
        args = [str(self.deck),"--artifact-dir",str(products)]
        with patch("sys.stdout") as stdout,patch("sys.stderr",new_callable=StringIO):
            stdout.buffer=BytesIO()
            self.assertEqual(main(args),1)
            self.assertEqual(stdout.buffer.getvalue(),b"")
            products.mkdir()
            self.assertEqual(main(args),0)
            self.assertIn(b"POWER BUDGET",stdout.buffer.getvalue())
        self.assertEqual(
            {p.name:p.read_bytes() for p in products.iterdir()},simulate(BOTH).artifacts
        )
