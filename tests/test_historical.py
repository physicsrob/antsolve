"""Offline checks for the 1981 wire comparison and its native record audits."""

import csv
import struct
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from compatibility.fortran.driver import Ground, Guarded
from compatibility.historical import replay
from compatibility.lineage.cards import probes
from compatibility.reports import Report, Table


class Historical(unittest.TestCase):
    def test_inputs_and_guards(self):
        plans = Counter()
        for group, name, deck in replay.fixtures():
            try:
                n, ground = replay.inspect(deck)
            except Guarded as exc:
                self.assertRegex(str(exc), r"^(1066|338|380) segments outside 1\.\.300$")
                plans["guarded"] += 1
                continue
            plans["disk" if replay.blocks(n) else "memory"] += 1
            plans["grid"] += int(ground is not None)
            plans["public"] += int(group == "public")
        self.assertEqual(plans, dict(guarded=4, disk=11, memory=96, grid=11, public=15))

    def test_no_new_input_modes(self):
        deck = probes()["base"]
        self.assertEqual(replay.inspect(deck), (7, None))
        for card in (
            b"PL\n",
            b"GH\n",
            b"NX\n",
            b"RP  0    1    1  100\n",
            b"EX\n" * 10,
            b"NT\n" * 31,
        ):
            with self.subTest(card=card), self.assertRaises(Guarded):
                replay.inspect(deck.replace(b"XQ", card + b"XQ"))
        for name in ("implicit", "trailing", "exponent"):
            with self.assertRaisesRegex(Guarded, "ambiguous BZ"):
                replay.inspect(probes()[name])

    def test_two_grid_representations(self):
        soil = Ground(13.0, 0.005, 7.15)
        self.assertEqual(replay.somnec_input(soil), b"      13.0     0.005      7.15    0\n")
        with self.assertRaises(ValueError):
            replay.somnec_input(Ground(13.0, 0.005, 299.7924589))
        numbers = bytearray(2150 * 8)
        struct.pack_into("=dd", numbers, 2136 * 8, soil.eps, -soil.sigma * 299.8 / soil.mhz * 59.96)
        for printed, integer in [(True, "q"), (False, "i")]:
            data = numbers + struct.pack("=6" + integer, 11, 17, 9, 10, 5, 8)
            marker = struct.pack("=i", len(data))
            blob = marker + data + marker
            self.assertEqual(replay.grid_payload(blob, soil, printed), numbers)
            with self.assertRaises(ValueError):
                replay.grid_payload(blob, soil, not printed)
            with self.assertRaises(ValueError):
                replay.grid_payload(blob, Ground(4.0, 0.005, 7.15), printed)
            with self.assertRaises(ValueError):
                replay.grid_payload(
                    blob[:4] + struct.pack("=d", float("nan")) + blob[12:], soil, printed
                )

    def test_matrix_plan_and_record_markers(self):
        self.assertEqual(replay.blocks(63), ())
        self.assertEqual(replay.blocks(64), (3, 31, 2))
        self.assertEqual(replay.blocks(78), (4, 25, 3))
        report = (
            " MATRIX FILE STORAGE -  NO. BLOCKS=    3 COLUMNS PER BLOCK=   31"
            " COLUMNS IN LAST BLOCK=    2\n\n\n"
        )
        m = 16 * 64 * 31
        marker = struct.pack("=i", m)
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            for unit in replay.UNITS:
                (dest / f"fort.{unit}").write_bytes((marker + bytes(m) + marker) * 3)
            replay.check_storage(dest, report, 64, (3, 31, 2))
            with self.assertRaises(ValueError):
                replay.check_storage(dest, report, 64, ())
            broken = dest / "fort.14"
            broken.write_bytes(broken.read_bytes()[:-4] + bytes(4))
            with self.assertRaisesRegex(ValueError, "fort.14"):
                replay.check_storage(dest, report, 64, (3, 31, 2))

    def test_floor_transition_is_a_difference(self):
        def report(gain):
            fields = (0, 0, 0, gain, 0, 0, 0, 2, 1, 0, 0, 0)
            return Report((), (Table(1, 3, "RP", 100, "RP", 120, (fields,)),), (), ())

        result = replay.radiation(report(-999.99), report(-150.1))
        self.assertEqual((result["second_gain_diffs"], result["total_gain_diffs"]), (1, 0))
        self.assertEqual(result["floor_changes"], 1)
        self.assertEqual(result["strongest_changed_gain_dBi"], "-150.10")

    def test_recorded_counts_and_controls(self):
        with (replay.HERE / "results.csv").open(encoding="ascii", newline="") as f:
            rows = list(csv.DictReader(f))
        inputs = [(g, n, replay.sha(b)) for g, n, b in replay.fixtures()]
        self.assertEqual([(r["group"], r["case"], r["input_sha256"]) for r in rows], inputs)
        paired = [r for r in rows if r["path"] != "guarded"]
        self.assertEqual(len(paired), 107)
        for k, total in dict(
            feeds=126,
            current_rows=4639,
            directions=278939,
            fields=3446113,
            differences=3234,
            floor_changes=2156,
            first_gain_diffs=2,
            second_gain_diffs=2329,
            theta_mag_diffs=479,
            theta_phase_diffs=424,
            total_gain_diffs=0,
            other_diffs=0,
        ).items():
            self.assertEqual(sum(int(r[k]) for r in paired), total, k)
        self.assertEqual(sum(r["differences"] != "0" for r in paired), 7)
        self.assertTrue(all(r["path"] == "disk" or r["differences"] == "0" for r in paired))
        expanded = [r for r in paired if r["expanded_vs_control"] != "-"]
        self.assertEqual(len(expanded), 13)
        for r in expanded:
            self.assertEqual(r["expanded_vs_control"], "0")
            self.assertEqual(r["expanded_vs_printed"], r["differences"])
            self.assertEqual(r["expanded_body_equal"], "1")
        hf = next(r for r in paired if r["case"] == "hf_02_g2")
        self.assertEqual(hf["Z_ohm"], "77.5447 9.79095")
