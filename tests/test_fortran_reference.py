"""Regression checks for the archived reference experiment. No solver or compiler required."""

import csv
import json
import struct
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from compatibility.fortran import archived, build, driver, pilot
from compatibility.fortran.driver import CONTROL, FIXED, FREE, Ground, Guarded, prepare, verify_grid


class Acquisition(unittest.TestCase):
    def test_cache_requires_pinned_content(self):
        with tempfile.TemporaryDirectory() as local:
            path = Path(local) / "sources"
            with self.assertRaises(FileNotFoundError):
                build.obtain(path, "https://example.invalid", "", False)
            path.write_bytes(b"contents")
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                build.obtain(path, "https://example.invalid", "bad", True)
            self.assertEqual(build.obtain(path, "", build.sha(b"contents"), False), b"contents")

    def test_separate_capacity_control(self):
        for name, (old, new) in build.CAPACITY.items():
            text = f"C      DATA {old}\n      DATA {old}\n"
            self.assertEqual(build.portable(name, text.encode()), text.encode())
            altered = build.control_source(name, text.encode())
            self.assertEqual(altered.decode(), f"C      DATA {old}\n      DATA {new}\n")
            with self.assertRaises(ValueError):
                build.control_source(name, altered)

    def test_build_record(self):
        record = json.loads((pilot.HERE / "build.json").read_text())
        self.assertEqual(record["archives"], build.ARCHIVES)
        self.assertEqual(record["packages"], build.PACKAGES)
        targets = record["executables"]
        self.assertEqual(
            set(targets), {"nec2d", "nec2dx", "somnec2d", "nec81", "somnec", "nec81_30"}
        )
        for target, data in targets.items():
            self.assertRegex(data["sha256"], r"^[0-9a-f]{64}$")
            self.assertEqual(data["flags"][: len(build.FLAGS)], build.FLAGS)
            for flag in build.DOUBLE:
                self.assertEqual(flag in data["flags"], target in ("nec2d", "nec2dx", "somnec2d"))
            self.assertLessEqual(set(data["sources"]), set(record["sources"]))
        for name in ["nec2d", "nec2dx"]:
            self.assertIn(targets[name]["include"], record["sources"])
        self.assertNotEqual(targets["nec2d"]["include"], targets["nec2dx"]["include"])
        self.assertNotIn("overrides", targets["nec81"])
        self.assertEqual(set(targets["nec81_30"]["overrides"]), set(build.CAPACITY))
        self.assertNotEqual(targets["nec81"]["sha256"], targets["nec81_30"]["sha256"])


class Preflight(unittest.TestCase):
    def test_parsit_record_end_and_real_buffer(self):
        def line(n):
            return b"GW 1 3".ljust(n - 3) + b"1.0"

        for data in (
            line(79),
            line(79) + b",",
            line(79) + b" ",
            line(79) + b"!",
            line(77) + b"!xx",
        ):
            self.assertEqual(prepare(data, FREE), (data, None))
        with self.assertRaisesRegex(Guarded, "column 80"):
            prepare(line(80), FREE)
        self.assertEqual(prepare(line(80), driver.DX), (line(80), None))
        with self.assertRaisesRegex(Guarded, "over 80"):
            prepare(line(81), FREE)
        for allowed in [b"1" * 19, b"1." + b"0" * 18]:
            prepare(b"GW 1 3 " + allowed, FREE)
        for denied in [b"1" * 20, b"1." + b"0" * 19]:
            with self.assertRaisesRegex(Guarded, "20-byte"):
                prepare(b"GW 1 3 " + denied, FREE)
        with self.assertRaisesRegex(Guarded, "ASCII"):
            prepare(b"GW\t1 3", FREE)
        with self.assertRaisesRegex(Guarded, "field count"):
            prepare(b"GW 1 3 1 2 3 4 5 6 7 8", FREE)

    def test_capacity_and_profile_guards(self):
        prepare(b"GW 1 1000", FREE)
        for data in (b"GW 1 1001", b"GW 1 900\nGW 2 101", b"GW 1 0", b"GW 1 3\nSP"):
            with self.assertRaises(Guarded):
                prepare(data, FREE)
        with self.assertRaisesRegex(Guarded, "exceeds 30"):
            prepare(b"GW 1 3\n" + 31 * b"LD\n", FREE)
        with self.assertRaisesRegex(Guarded, "terminal"):
            prepare(
                b"GW 1 100\n" + b"".join(f"NT 1 {i} 1 {i + 1}\n".encode() for i in range(1, 33, 2)),
                FREE,
            )
        with self.assertRaisesRegex(Guarded, "network storage"):
            prepare(b"GW  1    3\nTL", FIXED)
        with self.assertRaisesRegex(Guarded, "capacity control"):
            prepare(b"GW  1    3", CONTROL)
        with self.assertRaisesRegex(Guarded, "NX"):
            prepare(b"GW  1    3\nNX", FIXED)
        prepare(b"GW 1 3\nPT\nKH\nNH\nNX\nCE\nGW 1 3", FREE)

    def test_geometry_widening(self):
        original = (pilot.BENCH / "fixed" / "half.nec").read_bytes().replace(b"\n", b"\r\n")
        widened, ground = prepare(original, FIXED)
        self.assertIsNone(ground)
        self.assertEqual(widened, original.replace(b"GW", b"GW ").replace(b"GE", b"GE "))
        self.assertEqual(len(widened.splitlines()[2]), 81)

    def test_grid_contract(self):
        soil = Ground(13.0, 0.005, 7.15)
        self.assertEqual(soil.stdin(FREE), b"13.0 0.005 7.15 0\n")
        self.assertEqual(soil.stdin(FIXED), b"13.0\n0.005\n7.15\n0\nfort.21\n")
        data = (pilot.BENCH / "heights" / "free" / "hf_02_g2.nec").read_bytes()
        self.assertEqual(prepare(data, FREE), (data, soil))
        for deck in (
            data.replace(b"FR 0 1", b"FR 0 2"),
            data + b"GN 0\n",
            data.replace(b"0.005", b"0."),
        ):
            with self.assertRaises(Guarded):
                prepare(deck, FREE)
        for profile, size in [(FREE, 17232), (FIXED, 8632)]:
            kind = profile.grid_kind
            payload = bytes(2136 * struct.calcsize(kind))
            payload += struct.pack("=2" + kind, 13, -0.005 * 299.8 / 7.15 * 59.96)
            payload += bytes(12 * struct.calcsize(kind)) + struct.pack("=6i", 11, 17, 9, 10, 5, 8)
            marker = struct.pack("=i", len(payload))
            blob = marker + payload + marker
            self.assertEqual(len(blob), size)
            verify_grid(blob, profile, soil)
            for broken in (
                blob[:-1],
                blob[:-8] + bytes(4) + marker,
                marker + struct.pack("=" + kind, float("nan")) + blob[4 + struct.calcsize(kind) :],
            ):
                with self.assertRaises(ValueError):
                    verify_grid(broken, profile, soil)
            with self.assertRaisesRegex(ValueError, "precision"):
                verify_grid(blob, FIXED if profile == FREE else FREE, soil)
            with self.assertRaisesRegex(ValueError, "soil"):
                verify_grid(blob, profile, Ground(13.0, 0.005, 7.20))

    def test_bad_executable_stale_directory_and_successful_stop(self):
        data = (pilot.BENCH / "models" / "half.nec").read_bytes()
        with tempfile.TemporaryDirectory() as temporary, patch.object(driver, "invoke") as invoke:
            root = Path(temporary)
            out = root / "run"
            binary = root / FREE.solver
            binary.write_bytes(b"changed")
            info = {"executables": {FREE.solver: {"sha256": build.sha(b"expected")}}}
            (root / "build.json").write_text(json.dumps(info))
            with self.assertRaisesRegex(ValueError, "hash"):
                driver.execute(root, out, FREE, data)
            binary.write_bytes(b"expected")
            with self.assertRaises(FileExistsError):
                driver.execute(root, root, FREE, data)
            invoke.assert_not_called()
            invoke.side_effect = lambda *args: (out / "case.out").write_text(" EARLY STOP\n")
            with self.assertRaisesRegex(ValueError, "early stop"):
                driver.execute(root, out, FREE, data)
            invoke.assert_called_once_with(binary, b"case.nec\ncase.out\n", out)


class ArchivedPilot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with (pilot.HERE / "results.tsv").open() as f:
            reader = csv.DictReader(f, delimiter="\t")
            cls.rows = list(reader)
        cls.index = {(r["profile"], r["group"], r["case"]): r for r in cls.rows}

    def test_published_benchmarks_carry_the_same_credit_in_both_formats(self):
        credits = {}
        for profile in (FREE, FIXED):
            current = pilot.fixtures(profile)
            historical = archived.fixtures(profile)
            for live, saved in zip(current, historical, strict=True):
                group, name, data, _ = live
                self.assertEqual(live[:2], saved[:2])
                original = saved[2]
                if data == original:
                    continue
                with self.subTest(profile=profile.solver, name=name):
                    self.assertTrue(data.endswith(original))
                    header = data[: -len(original)].splitlines()
                    self.assertTrue(all(s.startswith(b"CM ") and len(s) <= 78 for s in header))
                    self.assertTrue(any(s.startswith(b"CM https://") for s in header))
                    if profile == FREE:
                        credits[group, name] = header
                    else:
                        self.assertEqual(header, credits.pop((group, name)))
            self.assertEqual(len(credits), 47 if profile == FREE else 0)

    def test_all_decks_and_decisions_are_reproducible(self):
        self.assertEqual(len(self.rows), 294)
        self.assertEqual(len(self.index), len(self.rows))
        counts = Counter((r["profile"], r["status"]) for r in self.rows)
        self.assertEqual(
            counts,
            {
                ("nec2d", "completed"): 81,
                ("nec2d", "guarded"): 15,
                ("nec2dx", "completed"): 91,
                ("nec2dx", "guarded"): 5,
                ("nec81", "completed"): 88,
                ("nec81", "guarded"): 8,
                ("nec81_30", "completed"): 6,
            },
        )
        self.assertEqual(sum(r["grid_sha256"] != "-" for r in self.rows), 30)
        observed = set()
        for profile in (*driver.PROFILES, driver.DX, CONTROL):
            for group, name, original, checks in archived.fixtures(profile):
                key = profile.solver, group, name
                observed.add(key)
                with self.subTest(key=key):
                    r = self.index[key]
                    self.assertEqual(build.sha(original), r["original_sha256"])
                    try:
                        data, soil = prepare(original, profile)
                    except Guarded as exc:
                        self.assertEqual((r["status"], r["reason"]), ("guarded", str(exc)))
                        self.assertEqual(r["listing_sha256"], "-")
                        continue
                    self.assertEqual(r["status"], "completed")
                    self.assertEqual(build.sha(data), r["input_sha256"])
                    self.assertRegex(r["listing_sha256"], r"^[0-9a-f]{64}$")
                    self.assertEqual(r["grid_sha256"] != "-", soil is not None)
                    if checks:
                        ports = [p.split() for p in r["port_tag_segment_R_X"].split("|")]
                        errors = []
                        for (tag, seg, real, imag), expected in zip(ports, checks, strict=True):
                            self.assertEqual((tag, seg), (expected["tag"], expected["segment"]))
                            z = complex(float(real), float(imag))
                            zref = complex(float(expected["R_ohm"]), float(expected["X_ohm"]))
                            errors.append(abs(z / zref - 1))
                        self.assertEqual(f"{max(errors):.9g}", r["max_Z_rel_PyNEC"])
                        peak = abs(float(r["peak_dBi"]) - float(checks[0]["peak_dBi"]))
                        self.assertEqual(f"{peak:.9g}", r["peak_abs_PyNEC_dB"])
        self.assertEqual(observed, set(self.index))

    def test_free_port_control(self):
        shared, extra = 0, 0
        for row in self.rows:
            if row["profile"] != "nec2dx" or row["status"] != "completed":
                continue
            old = self.index["nec2d", row["group"], row["case"]]
            if old["status"] == "completed":
                shared += 1
                for field in ("input_sha256", "grid_sha256", "listing_sha256"):
                    self.assertEqual(old[field], row[field])
            else:
                extra += 1
                self.assertEqual(old["reason"], "token ends at column 80")
        self.assertEqual((shared, extra), (81, 10))

    def test_order_guide_and_ground(self):
        full = "200.0 250.0 300.0"
        for profile in (*driver.PROFILES, driver.DX):
            for seq, nsrc, pattern, near in [
                ("FR_RP", 3, full, 0),
                ("FR_XQ_RP", 3, "300.0", 0),
                ("FR_XQ_FR_RP", 6, full, 0),
                ("FR_NE_XQ_RP", 3, "300.0", 3),
            ]:
                r = self.index[profile.solver, "order", seq]
                self.assertEqual(
                    (r["source_rows"], r["pattern_MHz"], r["near_E_sections"]),
                    (str(nsrc), pattern, str(near)),
                )
        self.assertEqual(
            self.index["nec2d", "guide", "example1"]["port_tag_segment_R_X"],
            "0 4 82.6979 46.306 | 0 4 92.6979 41.9407",
        )
        self.assertEqual(
            self.index["nec2d", "heights", "hf_02_g2"]["port_tag_segment_R_X"],
            "1 11 77.5447 9.79095",
        )
        for r in self.rows:
            if r["profile"] == "nec81_30":
                self.assertEqual(r["group"], "networks")
                self.assertEqual(
                    r["peak_dBi"], self.index["nec2d", "networks", r["case"]]["peak_dBi"]
                )

    def test_listing_hash_ignores_time_only(self):
        ordinary = " BODY\n FILL= 1 SEC.\n RUN TIME = 2\n"
        self.assertEqual(pilot.listing_hash(ordinary), build.sha(b" BODY\n"))
        self.assertNotEqual(pilot.listing_hash(ordinary), pilot.listing_hash(" BODY  \n"))
