"""Offline checks for the 1981 requirements, fixture inventory and native evidence."""

import struct
import unittest

from compatibility.contracts import audit, probes


def read(name):
    return audit.rows(audit.HERE / (name + ".tsv"))


def terms(rows):
    return set().union(*(r["selectors"].split() for r in rows))


class Requirements(unittest.TestCase):
    def test_coverage(self):
        reqs = read("requirements")
        manual = [row for row in reqs if row["target"] == "1981"]
        self.assertEqual((len(manual), len(reqs)), (142, 176))
        self.assertEqual(len(audit.BASE), 33)
        inventory = read("inventory")
        recipes = read("probe_inputs")
        audit.validate(reqs, read("diagnostics"), inventory + recipes)
        self.assertEqual(len(inventory), 150)
        self.assertEqual(sum(r["family"] == "public" for r in inventory), 39)
        self.assertEqual(audit.BASE - terms(inventory), {"GA", "GC", "GD"})
        accepted = [r for r in inventory if r["parse"] == "accepted"]
        self.assertEqual(len(accepted), 109)
        self.assertEqual(len(audit.BASE & terms(accepted)), 19)
        self.assertEqual({x for x in terms(accepted) if x.startswith("EX.")}, {"EX.0"})
        good = {
            r["case"]
            for r in read("probes")
            if r["profile"] == "nec2dx" and r["outcome"] == "complete"
        }
        seen = terms(inventory) | terms(r for r in recipes if r["name"] in good)
        self.assertFalse(audit.BASE - seen)
        self.assertFalse({r["selector"] for r in manual} - seen - {"-"})
        # An admitted deck can omit a supported option, and an unexecuted
        # request in a rejected deck still has a lexical selector.
        self.assertNotIn("RP.N2", terms(accepted))
        self.assertIn("RP.N2", seen)

    def test_reject_bad_matrices(self):
        reqs, diagnostics, inventory = read("requirements"), read("diagnostics"), read("inventory")
        for bad in (
            reqs + reqs[:1],
            [r for r in reqs if r["selector"] != "RP.D1"],
            [dict(reqs[0], sources="X12"), *reqs[1:]],
            [dict(reqs[0], sources="MO57-42"), *reqs[1:]],
            [dict(reqs[0], sources="NT0"), *reqs[1:]],
            [dict(reqs[0], cards="GH"), *reqs[1:]],
        ):
            with self.assertRaises(ValueError):
                audit.validate(bad, diagnostics, inventory)
        with self.assertRaises(ValueError):
            audit.validate(reqs, diagnostics[1:], inventory)

    def test_selectors_do_not_conflate_fields(self):
        self.assertEqual(audit.selectors(b"RP 1 1 1 0 0 0 0 0 10.0\n"), {"RP", "RP.1"})
        self.assertEqual(
            audit.selectors(b"RP 0,3,2,1512,0,0,15,90,100 ! ignored\n"),
            {"RP", "RP.0", "RP.X1", "RP.N5", "RP.D1", "RP.A2", "RP.norm", "RP.range"},
        )
        self.assertEqual(audit.selectors(b"SP 0 2\n"), {"SP", "SP.2"})
        self.assertIn("TL.cross", audit.selectors(b"TL 1 1 2 2 -50.\n"))
        self.assertIn("NT.cancel", audit.selectors(b"TL 0 -1\n"))
        for data in (b"ZZ", b"GW 0.5 2", b"RP 0 1 1 99999"):
            with self.assertRaises(ValueError):
                audit.selectors(data)

    @unittest.skipUnless(
        (audit.HERE.parent / "evidence/study/comparison.csv").is_file(),
        "comparison evidence is in the integrated checkout",
    )
    def test_paired_study(self):
        pairs = list(audit.paired(read("inventory"), audit.HERE.parent / "evidence"))
        self.assertEqual(len(pairs), 150)
        accepted = [b for a, b in pairs if a["parse"] == "accepted"]
        self.assertEqual(len(accepted), 109)
        for row in accepted:
            if row["candidate"] == "completed":
                self.assertEqual(row["identity"], "matched")
                self.assertIn(row["printed_values"], {"equal", "different"})
            else:
                self.assertTrue(row["candidate_note"] or row["reference_note"])


class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = read("probes")
        cls.by_profile = {
            profile: {r["case"]: r for r in cls.records if r["profile"] == profile}
            for profile in probes.PROFILES
        }

    def test_input_identity(self):
        programs = list(probes.programs())
        self.assertEqual(len(programs), 100)
        self.assertEqual(len(self.records), 300)
        recipe = {r["name"]: r for r in read("probe_inputs")}
        self.assertEqual(len(recipe), len(programs))
        for profile, records in self.by_profile.items():
            self.assertEqual(len(records), len(programs))
            for name, lines, _ in programs:
                data = probes.deck(name, lines, profile)
                self.assertEqual(probes.sha(data), records[name]["input_sha256"])
                if profile != "nec81":
                    self.assertEqual(probes.sha(data), recipe[name]["sha256"])
                    self.assertEqual(
                        audit.selectors(data, allow_bad_label=True),
                        set(recipe[name]["selectors"].split()),
                    )
        self.assertEqual(len(probes.record(probes.DIPOLE, True)), 81)
        self.assertEqual(len(probes.record("GN 0 0 0 0 13 0.005 6 0.001 0.2 0.1", True)), 80)
        for line in ("GW 10000 1", "GW 0 2 0.123456789", "RP 1 2 3 4 5 6 7 8 9 10 11"):
            with self.assertRaises(ValueError):
                probes.record(line, True)

    def test_completion_and_messages(self):
        numbers = {int(r["diagnostic"]) for r in self.records if r["diagnostic"].isdigit()}
        self.assertEqual(len(numbers), 24)
        self.assertTrue(numbers <= {int(r["number"]) for r in read("diagnostics")})
        for r in self.records:
            self.assertIn(r["channel"], {"-", "stdout", "stderr", "listing"})
            self.assertEqual(r["diagnostic"] == "-", r["channel"] == "-")
            self.assertEqual(r["status"] == "0", r["outcome"] != "runtime")
            self.assertEqual(
                r["echo_en"] == r["trailer"] == "1", r["outcome"] in {"complete", "nonfinite"}
            )
            self.assertEqual(r["input_en"] == "0", r["case"] == "no_en")
            self.assertEqual(r["nonfinite"] == "0", r["outcome"] != "nonfinite")
            self.assertRegex(r["listing_sha256"], r"^[0-9a-f]{64}$")
        for profile, r in self.by_profile.items():
            sun = profile == "nec81"
            self.assertEqual(r["no_en"]["outcome"], "runtime" if sun else "complete")
            self.assertEqual(r["no_action"]["feeds"], "-")
            self.assertEqual(r["existing_listing"]["status"], "2" if sun else "0")
            self.assertEqual(r["missing_gc"]["channel"], "stdout" if sun else "listing")
            self.assertEqual(r["overlap"]["diagnostic"], "28")
            self.assertEqual(r["overlap"]["feeds"], r["sum"]["feeds"])
            self.assertEqual(r["overlap"]["outcome"], "complete")

    def test_fields_and_geometry(self):
        for profile, r in self.by_profile.items():
            sun = profile == "nec81"
            self.assertEqual(r["loop"]["diagnostic"], "5" if sun else "-")
            self.assertEqual(r["arc"]["segments"], "12")
            self.assertEqual(r["copy_one"]["segments"], "28" if sun else "42")
            self.assertEqual(r["copy_pair"]["segments"], "35" if sun else "42")
            self.assertEqual(r["copy_all"]["segments"], "42")
            self.assertEqual(r["near_blank"]["near_rows"], "0")
            self.assertEqual(r["near_one"]["near_rows"], "1")
            self.assertEqual(r["ne_sphere"]["near_rows"], r["nh_sphere"]["near_rows"])
            self.assertEqual(r["ne_sphere"]["near_rows"], "8")
            self.assertEqual(r["cut1"]["directions"], "91")
            self.assertEqual(r["cut2"]["directions"], "91")
            self.assertEqual(r["average_only"]["directions"], "0")
            self.assertIn("average", r["average_only"]["sections"].split())
            self.assertEqual(
                [r[f"normalize{i}"]["normalizer"] for i in range(1, 6)],
                ["-0.55", "-1.69", "-1.31", "-0.87", "7.00"],
            )
            for i in (2, 3):
                row = r[f"receive{i}"]
                self.assertEqual(row["normalizer"], "0.0000E+00" if sun else "2.9226E-03")
                self.assertEqual(row["nonfinite"], "6" if sun else "0")
            for field in ("feeds", "total_db"):
                self.assertEqual(r["normal_soil"][field], r["signed_soil"][field])
                self.assertEqual(r["cliff_inline"][field], r["ground2"][field])
            self.assertEqual(r["ground2"]["feeds"], r["ground3"]["feeds"])
            self.assertNotEqual(r["ground2"]["total_db"], r["ground3"]["total_db"])

    def test_binary_side_files(self):
        grids = {(r["generator"], r["flag"]): r for r in read("grids")}
        self.assertEqual(len(grids), 4)
        for profile, r in self.by_profile.items():
            sun = profile == "nec81"
            generator = "somnec" if sun else "somnec2d"
            quiet, printed = grids[generator, "0"], grids[generator, "1"]
            self.assertEqual(quiet["binary_sha256"], printed["binary_sha256"])
            self.assertEqual((quiet["grid_titles"], printed["grid_titles"]), ("0", "1"))
            self.assertEqual(quiet["bytes"], "8632" if sun else "17232")
            self.assertEqual(r["soil"]["file_sha256"], quiet["binary_sha256"])
            self.assertIn("sommerfeld", r["grid_inside"]["sections"])
            self.assertEqual(r["grid_outside"]["diagnostic"], "11")
            self.assertEqual(r["no_grid"]["outcome"], "runtime" if sun else "early")
            self.assertEqual(r["no_grid"]["layout"], "empty" if sun else "-")
            self.assertEqual(r["write"]["bytes"], "1276" if sun else "2296")
            self.assertEqual(r["write_existing"]["role"], "replaced" if sun else "retained")
            self.assertEqual(r["write"]["file_sha256"], r["read"]["file_sha256"])
            self.assertEqual(r["write"]["file_sha256"], r["extended"]["file_sha256"])
            self.assertEqual(r["dipole"]["feeds"], r["read"]["feeds"])
            self.assertEqual(r["dipole"]["total_db"], r["read"]["total_db"])
            self.assertEqual(r["extended"]["feeds"] == r["direct"]["feeds"], not sun)
            self.assertEqual(r["extended"]["total_db"], r["direct"]["total_db"])
            self.assertEqual(r["frozen_ld"]["diagnostic"], "26")
            self.assertEqual(r["frozen_absolute"]["diagnostic"], "15")

    def test_plot_files(self):
        for profile, r in self.by_profile.items():
            self.assertEqual(r["plot_gain"]["layout"], "3x2")
            self.assertEqual(r["plot_gain"]["file_sha256"], r["plot_existing"]["file_sha256"])
            self.assertEqual(r["plot_near"]["layout"], "2x7")
            self.assertEqual(r["plot_current"]["layout"], "7x2")
            self.assertEqual(r["geometry1"]["layout"], "7x10")
            self.assertEqual(r["geometry2"]["layout"], "7x6" if profile == "nec81" else "7x10")
        for name, layouts in (
            ("plot_all", ["empty", "3x4", "6x5"]),
            ("plot_phi", ["empty", "3x4", "-"]),
            ("plot_sweep4", ["empty", "-", "3x6"]),
            ("plot_sweep5", ["empty", "-", "3x6"]),
            ("plot_wave", ["empty", "-", "2x3"]),
            ("plot_peak", ["empty", "-", "2x2"]),
        ):
            self.assertEqual([r[name]["layout"] for r in self.by_profile.values()], layouts)
        self.assertEqual(self.by_profile["nec2dx"]["plot_existing"]["extra"], "PLTDAT.NEC")

    def test_public_plots(self):
        plots = read("plots") + read("raw_plots")
        self.assertEqual(len(plots), 20)
        self.assertEqual(sum(int(p["rows"]) for p in plots), 9040)
        by_variant = {(p["variant"], p["case"]): p for p in plots}
        inputs = {r["name"]: r["sha256"] for r in read("inventory") if r["family"] == "public"}
        for p in plots:
            name = p["case"]
            self.assertLessEqual(float(p["max_abs_db"]), 0.005)
            self.assertEqual(int(p["over_half_digit"]), 0)
            if p["variant"] in ("dx", "free"):
                self.assertEqual(p["input_sha256"], inputs[name])
            if p["variant"] != "sun4":
                self.assertEqual(p["plot_sha256"], by_variant["dx", name]["plot_sha256"])

    def test_extractors(self):
        marker = struct.pack("<i", 3)
        block = marker + b"abc" + marker
        self.assertEqual(probes.lengths(2 * block), [3, 3])
        for bad in (block[:-1], block + b"x", block[:-4] + b"xxxx"):
            with self.assertRaises(ValueError):
                probes.lengths(bad)
        self.assertEqual(list(probes.values(b"1.0  (2.3,-4.0)\n")), [[1.0, 2.3, -4.0]])
        with self.assertRaises(ValueError):
            list(probes.values(b"1.0  NaN\n"))
        a = probes.normalized(" FILL= 0.020 SEC., FACTOR= 0.030 SEC.\n RUN TIME = 0.030\n")
        b = probes.normalized(" FILL= 0.010 SEC., FACTOR= 0.040 SEC.\n RUN TIME = 0.050\n")
        self.assertEqual(a, b)
        self.assertNotEqual(a, probes.normalized(b.decode().replace("SEC.", "MIN.")))


if __name__ == "__main__":
    unittest.main()
