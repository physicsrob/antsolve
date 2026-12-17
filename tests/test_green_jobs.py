"""Saved systems are program actions and may be reused by later jobs."""

import unittest
from unittest.mock import patch

import numpy as np

from compatibility import frozen, ngf, patch_join
from compatibility.acceptance.compare import compare
from compatibility.surface_reports import read_report
from necneo import DeckError, GreenResult, Unsupported, parse_program, read_green, simulate
from necneo.kernels import Plan, somnec
from tests.test_ground_lifetime import WIRE as SOIL

DIPOLE = "CE Fixed source-free system\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE\nFR 0 1 0 0 299.8\n"
FEED = "EX 0 1 4 0 1\nXQ\n"
SAVE = DIPOLE + "WG\nEN\n"
READ = "CE Restart\nGF\nGE\n" + FEED + "EN\n"


def splice(first, second):
    return first.removesuffix(b"EN\n") + b"NX\n" + second


class Jobs(unittest.TestCase):
    def test_save_is_not_a_drive(self):
        run = simulate(SAVE)
        (save,) = run.actions
        self.assertIsInstance(save, GreenResult)
        self.assertEqual(run.results, ())
        self.assertEqual(run.saves, (save,))
        self.assertFalse(save.execution.new_solution)
        self.assertTrue(save.execution.matrix_setup)
        self.assertEqual(save.execution.model.sources, ())
        self.assertNotIn("POWER BUDGET",run.listing)
        self.assertNotIn("ANTENNA INPUT PARAMETERS",run.listing)
        self.assertEqual(dict(run.artifacts),{"NGF2D.NEC": save.file.to_bytes()})
        with self.assertRaises(TypeError):
            run.artifacts["test"] = b""
        self.assertEqual(save.file.comments, (" Fixed source-free system",))
        self.assertIs(run.listing,run.listing)
        self.assertFalse(compare(run.listing,run.listing).passed)
        with self.assertRaises(ValueError):
            read_report(run.listing.replace("FUNCTION FILE ON TAPE", "function file on tape"))

    def test_no_extension_does_not_refill(self):
        saved = simulate(SAVE)
        regular = simulate(DIPOLE+FEED+"EN\n")
        with patch.object(Plan,"assemble",side_effect=AssertionError):
            restart = simulate(READ,green=read_green(saved.artifacts["NGF2D.NEC"]))
            actual, = restart.results
            np.testing.assert_allclose(actual.impedances,regular.results[0].impedances)
            self.assertEqual(actual.added_unknowns,0)
            self.assertEqual(dict(restart.artifacts),{})
            self.assertIn("NUMBER OF NEW UNKNOWNS IS   0",restart.listing)

    def test_multiple_actions_cannot_reuse_earlier_file(self):
        before = ngf.write_deck("single")
        after = ngf.write_deck("mirror")
        first = ngf.deck("single_gr")
        second = ngf.deck("mirror_gr")
        self.assertEqual(first,second)
        program = splice(before,splice(first,splice(after,second)))
        for dialect,name in (("fixed-bz","fort.20"),("free","NGF2D.NEC")):
            run = simulate(program,dialect=dialect)
            self.assertEqual([a.execution.job for a in run.actions],[1,2,3,4])
            self.assertEqual([s.file.sections for s in run.saves],[1,2])
            self.assertEqual([r.added_unknowns for r in run.results],[28,28])
            self.assertEqual([r.solution.ports[0].segment for r in run.results],[32,39])
            self.assertEqual(run.artifacts[name],run.saves[-1].file.to_bytes())
            self.assertNotEqual(run.artifacts[name],run.saves[0].file.to_bytes())
            self.assertAlmostEqual(run.results[-1].impedances[0],44.4271-163.018j,delta=.001)
            self.assertEqual(run.listing.count("GREEN'S FUNCTION FILE ON TAPE"),2)

    def test_ordinary_factor_reused_by_writer_and_following_source(self):
        for controls, expected in ((FEED+"WG\n", [True,False]), ("WG\n"+FEED,[True,False]),
                                   ("WG\nWG\n"+FEED, [True,False,False])):
            with self.subTest(controls=controls):
                run = simulate(DIPOLE+controls+"EN\n")
                self.assertEqual([e.matrix_setup for e in run.program.executions],expected)
                self.assertEqual(len(run.results),1)
                read_report(run.listing)
                saved = read_green(run.artifacts["NGF2D.NEC"])
                restart = simulate(READ,green=saved)
                np.testing.assert_allclose(restart.results[0].impedances,run.results[0].impedances)

    def test_contract_rejections_precede_matrix_assembly(self):
        saved = simulate(SAVE).saves[0].file
        with patch.object(Plan,"assemble",side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError,"matching"):
                parse_program(READ,dialect="fixed-bz",green=saved)
            with self.assertRaisesRegex(DeckError,"supplied file"):
                simulate(READ)
            for x in ("FR 0 1 0 0 300", "GN 1", "WG", "LD 4 0 2 2 8", "LD 4 1 2 2 8"):
                with self.subTest(card=x), self.assertRaises(DeckError):
                    simulate(READ.replace("GE\n","GE\n"+x+"\n"),green=saved)
            with self.assertRaisesRegex(DeckError,"first geometry"):
                simulate(READ.replace("GF","GW 2 1 0 0 1 0 0 2 .01\nGF"),green=saved)
            with self.assertRaisesRegex(Unsupported,"one frequency"):
                simulate(SAVE.replace("FR 0 1 0 0 299.8","FR 0 2 0 0 290 10"))

    def test_loaded_wires_and_bridging_ports(self):
        for name,(loaded,_,_) in frozen.CASES.items():
            if name == "global":
                continue
            with self.subTest(case=name):
                job = splice(frozen.writer(loaded),frozen.deck(name))
                run = simulate(job)
                control = simulate(frozen.deck(name,True))
                r,c=run.results[0],control.results[0]
                self.assertEqual(r.added_unknowns,7)
                self.assertEqual(bool(run.saves[0].file.loading),loaded)
                np.testing.assert_allclose(r.impedances,c.impedances,atol=1e-9,rtol=1e-10)
                np.testing.assert_allclose(r.solution.currents,c.solution.currents,atol=1e-12)
                self.assertAlmostEqual(r.solution.loss,c.solution.loss,delta=1e-13)
                self.assertAlmostEqual(r.solution.network_loss,c.solution.network_loss,delta=1e-13)

    def test_ground_table_in_the_saved_file_overrides_unit_21(self):
        writer = SOIL.split("EX")[0]+"WG\nEN\n"
        gf = "CE Soil\nGF\nGE 1\nEX 0 1 6 0 1\nXQ\n"
        saved = simulate(writer).saves[0].file
        foreign = somnec.generate(2,.001,10)
        with patch.object(somnec,"generate",side_effect=AssertionError):
            run = simulate(gf+"NX\n"+SOIL+"EN\n",green=saved,ground_table=foreign)
            a,b = run.results
            np.testing.assert_allclose(a.impedances,b.impedances)
            with self.assertRaisesRegex(Unsupported, "single matching"):
                simulate(gf+"NX\n"+SOIL.replace("13 .005","10 .005")+"EN\n",green=saved)

    def test_added_wire_replaces_two_old_tests_and_appends_four_faces(self):
        for name in patch_join.CASES:
            with self.subTest(case=name):
                run = simulate(splice(patch_join.WRITER,patch_join.deck(name)))
                (result,) = run.results
                direct = simulate(patch_join.deck(name,direct=True)).results[0]
                np.testing.assert_allclose(result.impedances,direct.impedances,rtol=1e-9)
                m = result.execution.model
                if name == "gap":
                    self.assertEqual(m.suppressed_patches,())
                    self.assertEqual(result.added_unknowns,19)
                else:
                    self.assertEqual(m.suppressed_patches,(2,))
                    self.assertEqual(m.patches[1].center[2],10000)
                    self.assertEqual(result.added_unknowns,29 if name=="extra" else 17)
                    self.assertEqual(m.patch_connections[0][2],len(m.patches)-3)
                    np.testing.assert_array_equal(result.solution.patch_currents[1],[0.,0.,0.])
                    self.assertIn("   0.00000**********",run.listing)
                    bad=run.listing.replace("   0.00000**********","**********   0.00000",1)
                    with self.assertRaises(ValueError):
                        read_report(bad)
                current = {p.center:v for p,v in zip(m.patches,result.solution.patch_currents)}
                for p,v in zip(direct.execution.model.patches,direct.solution.patch_currents):
                    np.testing.assert_allclose(current[p.center],v,atol=1e-12)
                read_report(run.listing)

    def test_geometric_symmetry_replicates_first_cell_loads(self):
        start = "CE Mirror\nGW 1 7 .125 0 -.25 .125 0 .25 .001\n"
        end = "EX 0 11 4 0 1\nRP 0 5 2 1000 10 20 20 60\nEN\n"
        for expand,first,image in [
            ("GX 10 100",112.353+72.2091j,92.3539+77.5289j),
            ("GW 11 7 -.125 0 -.25 -.125 0 .25 .001",87.353+72.2091j,117.354+77.5289j)
        ]:
            for tag,z in ((1,first),(11,image)):
                deck = start+expand+f"\nGE\nFR 0 1 0 0 299.8\nLD 4 {tag} 4 4 25\n"+end
                with self.subTest(expand=expand,tag=tag):
                    r = simulate(deck).results[0]
                    self.assertAlmostEqual(r.impedances[0],z,delta=.001)
