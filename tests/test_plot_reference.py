"""Audit PL and GE output with small fixed controls and archived public arrays.

Only the explicit main program launches Fortran. It accepts no user decks.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from compatibility import plot_reports
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from necneo import simulate
from necneo.plots import plot_artifacts
from tests.test_mixed_combinations_reference import deck as cube_deck

ROOT = Path(__file__).resolve().parents[1]
PUBLIC = ("funet-auerbach", "funet-ra10", "funet-ra20", "funet-ra20x4")
DIPOLE = "CE Plot control\nGW 1 7 0. 0. -0.25 0. 0. 0.25 0.001\nGE\nEX 0 1 4 0 1.\n"
GEOMETRY = DIPOLE.replace("GE\n", "GE 0 1\n")
RP = "RP 0 3 2 1000 15. 20. 30. 25.\n"
GAIN = "PL 3 1 0 3\n" + RP
CURRENT = "PL 1 1\nXQ\n"
PIN = "cdade2a2acffb83020e3bd64290d00cec01c4c1b237a0523609aee24bfd66d2a"


def controls():
    """Bounded, audited NEC2DX jobs, each in its own empty directory."""
    yield "geometry_one", GEOMETRY + "XQ\n"
    yield "geometry_two", DIPOLE.replace("GE\n", "GE 0 2\n") + "XQ\n"
    yield "geometry_gain", GEOMETRY + GAIN
    yield "geometry_next", DIPOLE + GAIN + "NX\n" + GEOMETRY + "XQ\n"
    yield "carry", DIPOLE + CURRENT + "NX\n" + DIPOLE + "XQ\n"
    yield "carry_change", DIPOLE + CURRENT + "NX\n" + DIPOLE + GAIN
    yield "reset", DIPOLE + GAIN + "NX\n" + DIPOLE + RP
    yield "twice", DIPOLE + CURRENT + GAIN + GAIN
    yield "late", DIPOLE + "XQ\nPL 1 1\n"
    yield "none", DIPOLE + "PL\nXQ\n"
    yield "continued_ex", DIPOLE + "PL 1 1\nEX 0 1 3 0 0.1 0.2\nXQ\n"
    yield "polar", DIPOLE + "PL 1 2\nXQ\n"
    yield "selected", DIPOLE + "PT 0 1 3 5\n" + CURRENT
    yield "suppressed", DIPOLE + "PT -1\n" + CURRENT
    yield "sweep", DIPOLE + "FR 0 3 0 0 200. 15.\n" + GAIN
    yield "repeated", DIPOLE + "PL 1 2\n" + RP + RP
    yield "extended", DIPOLE + "PL 3 2 2 3\n" + RP.replace("1000", "1511")
    yield "cylindrical", DIPOLE + "PL 3 1 1 3\nRP 1 2 1 0 1. 0. 2. 0. 1000.\n"
    for component in range(1, 5):
        cube = cube_deck("free").decode("ascii").split("RP")[0]
        yield f"patch_{component}", cube + f"PL 1 {component % 3} {component}\nXQ\n"
    for field in ("NE", "NH"):
        for polar in (1, 2):
            for component in (1, 2, 3, 4):
                axis = component % 4
                yield f"{field}_{polar}_{component}", (
                    DIPOLE
                    + f"PL 2 {polar} {component} {axis}\n"
                    + f"{field} 0 2 2 2 .11 .22 .33 .23 .34 .45\n"
                )
    for axis in (1, 2):
        for field in (0, 1, 2):
            for gain in (0, 1, 2, 3, 4):
                yield f"rp_{axis}_{field}_{gain}", (
                    DIPOLE + f"PL 3 {axis} {field} {gain}\n" + RP.rstrip() + " 5.5\n"
                )


def checked_inputs():
    decks = {name: (text + "EN\n").encode("ascii") for name, text in controls()}
    key = hashlib.sha256(b"".join(name.encode() + b"\0" + data for name, data in decks.items()))
    if key.hexdigest() != PIN:
        raise driver.Guarded("review plot controls before use")
    return decks


def _check(name, data, listing, reference_files):
    run = simulate(data)
    files = plot_artifacts(run.program, run.results)
    if files.keys() != reference_files.keys():
        raise AssertionError(f"{name} produced {files.keys()} instead of {reference_files.keys()}")
    for filename, ref in reference_files.items():
        check = plot_reports.compare if filename == "PLTDAT.NEC" else plot_reports.compare_geometry
        check(ref, files[filename], reference_text=listing, candidate_text=run.listing, deck=data)
    result = dict(name=name, input_sha256=sha(data), reference_listing_sha256=listing_hash(listing))
    for filename, key in (("fort.8", "geometry"), ("PLTDAT.NEC", "plot")):
        raw = reference_files.get(filename)
        result[key + "_rows"] = len(raw.splitlines()) if raw is not None else ""
        result[key + "_sha256"] = sha(raw) if raw is not None else ""
        result["candidate_" + key + "_sha256"] = sha(files[filename]) if raw is not None else ""
    result["resolved"] = result["max_abs_db"] = result["max_resolved_db"] = ""
    if name in PUBLIC:

        def gains(rows):
            return np.array([float(row.split()[1]) for row in rows.splitlines()])

        ref = gains(reference_files["PLTDAT.NEC"])
        got = gains(files["PLTDAT.NEC"])
        mask = np.maximum(ref, got) >= ref.max() - 60
        result.update(
            resolved=int(mask.sum()),
            max_abs_db=max(abs(ref - got)),
            max_resolved_db=max(abs(ref - got)[mask]),
        )
    return result


def public(study):
    for name in PUBLIC:
        path = study / "models" / "dx" / name
        yield _check(
            name,
            (path / "case.nec").read_bytes(),
            (path / "case.out").read_text("ascii"),
            {"PLTDAT.NEC": plot_reports.load_public(study, name)},
        )


def native(build):
    path = (build / "nec2dx").resolve()
    pinned = json.loads((ROOT / "compatibility/fortran/build.json").read_text())["executables"]
    if digest(path) != pinned["nec2dx"]["sha256"]:
        raise driver.Guarded("unexpected NEC2DX executable")
    for name, data in checked_inputs().items():
        with TemporaryDirectory() as folder:
            work = Path(folder)
            (work / "case.nec").write_bytes(data)
            driver.invoke(path, driver.INPUT, work, timeout=10)
            if (work / "nec2dx.stderr").read_bytes():
                raise driver.Guarded(f"unexpected solver stderr for {name}")
            listing = (work / "case.out").read_text("ascii")
            files = {
                f.name: f.read_bytes()
                for f in work.iterdir()
                if f.name
                not in (
                    "case.nec",
                    "case.out",
                    "nec2dx.stdin",
                    "nec2dx.stderr",
                    "nec2dx.status",
                    "nec2dx.stdout",
                )
            }
            yield _check(name, data, listing, files)


class PlotReference(unittest.TestCase):
    def test_inputs(self):
        self.assertEqual(len(checked_inputs()), 68)

    @unittest.skipUnless(os.environ.get("NECNEO_STUDY"), "needs audited native plot data")
    def test_public(self):
        rows = list(public(Path(os.environ["NECNEO_STUDY"])))
        self.assertEqual([r["plot_rows"] for r in rows], [722, 362, 362, 362])
        self.assertTrue(all(r["max_resolved_db"] < 0.01 for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--study", type=Path, default=Path(".build/recovered-run"))
    args = parser.parse_args()
    rows = [*public(args.study), *native(args.build)]
    writer = csv.DictWriter(sys.stdout, list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
