"""Static historical array guards using only small synthetic programs."""

from decimal import Decimal
import unittest

from compatibility.acceptance.reserve_cards import calculation
from compatibility.acceptance.reserve_checks import screen
from compatibility.acceptance.reserve_geometry import dimensions
from compatibility.models.corpus import records

WIRE = "GW 1 7 0 0 .1 0 0 .6 .001"
FEED = "EX 0 1 4 0 1"
OBSERVE = "RP 0 3 1 0 0 0 15"


def rows(geometry=WIRE, commands=None, ge="GE"):
    controls = commands or [FEED, OBSERVE]
    return records(("\n".join(["CE", geometry, ge, *controls, "EN"]) + "\n").encode())


class ReferenceSafety(unittest.TestCase):
    def test_storage_allows_disk_blocks_and_rejects_overflow(self):
        for n in (7, 78, 300, 301, 5001):
            data = rows(WIRE.replace("1 7 ", f"1 {n} "))
            for profile, limit in (("fixed", 300), ("free", 5000)):
                with self.subTest(n=n, profile=profile):
                    self.assertEqual(bool(screen(data, profile).reasons), n > limit)

    def test_helix_is_free_only(self):
        data = rows("GH 1 24 .18 .4 .035 0 .035 0 .0005")
        self.assertTrue(screen(data, "fixed").reasons)
        self.assertFalse(screen(data, "free").reasons)

    def test_subset_moves_and_actual_address_resolution(self):
        geometry = WIRE + "\nGW 2 3 .2 0 .1 .2 0 .4 .001\nGM 5 2 0 0 0 .3 0 0 2"
        data = rows(geometry)
        result = screen(data, "fixed")
        self.assertFalse(result.reasons)
        self.assertEqual(result.sizes["segments"], 16)
        d = dimensions(calculation(data)[:3], "fixed", 0)
        self.assertEqual(d.locate(12, 3), 16)
        self.assertEqual(d.locate(0, 16), 16)
        self.assertTrue(screen(rows(geometry, [FEED, "TL 1 2 7 4 50", OBSERVE]), "free").reasons)

    def test_geometry_checks_both_ends_of_each_segment(self):
        # The two junctions below each fit CONECT. The central segment
        # requires 31 combined entries in TBF, including itself.
        wires = ["GW 1 1 0 0 0 1 0 0 .001"]
        for x in (0, 1):
            for k in range(15):
                wires.append(f"GW 2 1 {x} 0 0 {x} 1 {k} .001")
        data = rows("\n".join(wires), ["EX 0 1 1 0 1", OBSERVE])
        self.assertIn("TBF", " ".join(screen(data, "free").reasons))
        data = rows("\n".join(wires[:-1]), ["EX 0 1 1 0 1", OBSERVE])
        result = screen(data, "free")
        self.assertFalse(result.reasons)
        self.assertEqual(result.sizes["max_basis"], 30)

    def test_reflections_rotations_and_ground(self):
        normal = "GW 1 7 .1 0 .1 .1 0 .6 .001"
        for transform, n in (("GX 1 100", 14), ("GR 1 4", 28)):
            result = screen(rows(normal + "\n" + transform), "fixed")
            self.assertEqual(result.sizes["segments"], n)
        for extra in ("GX 1 100", "GR 1 17", "GM 2 7 0 0 0 1 0 0 8"):
            with self.subTest(extra=extra):
                self.assertTrue(screen(rows(WIRE + "\n" + extra), "free").reasons)
        self.assertTrue(screen(rows("GW 1 7 0 0 -.6 0 0 .5 .001", ge="GE 1"), "free").reasons)

    def test_mixed_geometry_and_patch_subdivision(self):
        mixed = WIRE + "\nSP 0 0 0 0 .1 90 0 .01"
        result = screen(rows(mixed), "fixed")
        self.assertFalse(result.reasons)
        self.assertEqual((result.sizes["patches"], result.sizes["equations"]), (4, 15))
        mesh = "\nSM 15 20 1 1 1 1 2 1\nSC 0 0 2 2 1"
        self.assertTrue(screen(rows(WIRE + mesh), "fixed").reasons)
        self.assertFalse(screen(rows(WIRE + mesh), "free").reasons)

    def test_missing_load_and_oversize_groups(self):
        for commands in (
            ["LD 0 1 2 8 5", FEED, OBSERVE],
            ["EX 0 0 8 0 1", OBSERVE],
            [FEED, "TL 1 2 1 9 50", OBSERVE],
            [FEED] * 31 + [OBSERVE],
            [FEED, "TL 1 2 1 4 0", OBSERVE],
            [FEED, "WG", OBSERVE],
        ):
            with self.subTest(commands=commands):
                self.assertTrue(screen(rows(commands=commands), "fixed").reasons)
        data = rows(commands=["LD 0 1 4 4 1"] * 31 + [FEED, OBSERVE])
        self.assertTrue(screen(data, "fixed").reasons)
        self.assertFalse(screen(data, "free").reasons)

    def test_drive_limit_at_network_ports(self):
        cmds = [f"EX 0 1 {k} 0 1" for k in range(1, 12)]
        cmds += [f"TL 1 {k} 1 {k+1} 50 .4" for k in range(1, 12)]
        data = rows(WIRE.replace("1 7", "1 17"), cmds + [OBSERVE])
        self.assertIn("VSRC", " ".join(screen(data, "fixed").reasons))
        self.assertFalse(screen(data, "free").reasons)

    def test_ground_requires_table_only_on_an_active_trigger(self):
        gn = "GN 2 0 0 0 12 .004"
        for commands in (
            [gn, FEED, "FR 0 1 0 0 140", OBSERVE],
            [gn, FEED, "FR 0 2 0 0 140 .0001", OBSERVE],
        ):
            result = screen(rows(commands=commands), "fixed")
            self.assertFalse(result.reasons)
            self.assertEqual(result.ground, {"eps": "12", "sigma": "0.004", "mhz": "140"})
        data = rows(commands=[FEED, "FR 0 2 0 0 140 50", OBSERVE, gn])
        self.assertIsNone(screen(data, "free").ground)
        data = rows(commands=[FEED, "FR 0 2 0 0 140 50", gn, OBSERVE])
        self.assertTrue(screen(data, "free").reasons)

    def test_normalized_sweep_storage_and_pending_requests(self):
        for n in (40, 41):
            data = rows(
                commands=[
                    "EX 0 1 4 1 1",
                    f"FR 0 {n} 0 0 100 .1",
                    "NH 0 2 3 1",
                    "NE 0 2 2 1",
                    OBSERVE,
                ]
            )
            result = screen(data, "free")
            self.assertEqual(bool(result.reasons), n > 40)
            self.assertEqual(result.sizes["observation_bound"], n * 7)

    def test_malformed_or_unsafe_jobs_do_not_produce_setup(self):
        for source in (
            rows(ge="GE 0 1"),
            rows(commands=[FEED]),
            rows()[:-1],
            rows() + [("EN",)],
            [("GE", Decimal("NaN")), ("EN",)],
        ):
            with self.subTest(source=source):
                result = screen(source, "free")
                self.assertTrue(result.reasons)
                self.assertIsNone(result.ground)
