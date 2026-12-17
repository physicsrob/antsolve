"""NETWK pivot diagnostics on tiny parallel dipoles in free space."""

import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import torch

from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from necneo import simulate
from necneo.kernels.factr import factr
from necneo.networks import _network_pivots
from tests.test_mixed_combinations_reference import _card as c

PIN = "f2027a74efc22dd1c7c6d1cbba06e6cfe387299140928d1146790d4821b41fdf"
# Exact rows from both pinned programs, in print order.
FIRST = " PIVOT(  1)=  3.49625663E-11"
ROWS = {
    "small": [FIRST],
    "cut": [" PIVOT(  1)=  6.92417346E-11", FIRST],
    "large": [],
    "asymmetric": [FIRST],
    "pair": [" PIVOT(  1)=  3.77450697E-11", " PIVOT(  2)=  2.39869479E-11"],
    "swap": [" PIVOT(  1)=  6.94380921E-11"],
}


def _decks():
    def wire(tag, n, x, h):
        return c("GW", (tag, n), x, 0, -h, x, 0, h, 0.0005)

    drive = c("EX", (0, 1, 3, 0), 1)
    line = c("TL", (1, 3, 2, 2), 300, 0.25)
    single = [wire(2, 3, 0.15, 0.025)]
    pair = [*single, wire(3, 3, -0.15, 0.02)]
    inputs = {}
    for name, wires, cards in (
        ("small", single, [drive, line]),
        ("cut", single, [drive, line, c("FR", (0, 3, 0, 0), 249.8, 50)]),
        ("large", [wire(2, 3, 0.15, 0.2)], [drive, line]),
        ("asymmetric", single, [c("EX", (0, 1, 3, 10), 1), line]),
        ("pair", pair, [drive, c("NT", (2, 2, 3, 2), 0.0001, 0, -0.00004, 0, 0.0002, 0)]),
        ("swap", pair, [drive, c("NT", (2, 2, 3, 2), 0.0001, 0, -0.0005, 0, 0.004, 0)]),
    ):
        lines = [f"CE {name}", wire(1, 5, 0, 0.12), *wires, "GE", *cards, "XQ", "EN", ""]
        inputs[name] = "\n".join(lines).encode("ascii")
    if sha(b"".join(inputs.values())) != PIN:
        raise driver.Guarded("review the synthetic two-port controls before replay")
    return inputs


def _warnings(text):
    return [(i, line) for i, line in enumerate(text.splitlines()) if "PIVOT(" in line]


class NetworkPivots(unittest.TestCase):
    def test_recorded_rows_and_sweep_cutoff(self):
        for name, data in _decks().items():
            for dialect in ("fixed-bz", "free"):
                with self.subTest(name=name, dialect=dialect):
                    run = simulate(data, dialect=dialect)
                    self.assertEqual([line for _, line in _warnings(run.listing)], ROWS[name])
                    if name == "cut":
                        counts = [len(r.solution.network_pivots) for r in run.results]
                        self.assertEqual(counts, [1, 1, 0])
                    if name == "asymmetric":
                        lines = run.listing.splitlines()
                        i = lines.index(FIRST)
                        self.assertIn("RMS RELATIVE ASYMMETRY", lines[i - 1])
                        self.assertIn("NETWORK CONNECTION POINTS", lines[i + 4])

    def test_squared_modulus_and_last_tie(self):
        # Row one has larger complex modulus, row two larger L1 norm.
        block = torch.tensor([[5, 0], [3 + 3j, 7]], dtype=torch.complex128)
        lengths = torch.tensor([1e-6, 2e-6], dtype=torch.float64)
        ((step, value),) = _network_pivots(block, lengths)
        self.assertEqual(step, 1)
        self.assertAlmostEqual(value, 25e-12, delta=1e-25)
        block[1, 0] = 3 + 4j
        self.assertEqual(factr(block)[1], [2, 2])

    def test_diagnostic_leaves_solution_and_reused_observations_alone(self):
        data = _decks()["pair"].replace(b"XQ\n", b"XQ\nRP 0 1 1 0 90 0\n")
        with patch("necneo.networks._network_pivots", return_value=()):
            control = simulate(data)
        run = simulate(data)
        self.assertIs(run.results[0].solution, run.results[1].solution)
        self.assertEqual([line for _, line in _warnings(run.listing)], ROWS["pair"])
        self.assertEqual(run.results[0].impedances, control.results[0].impedances)
        np.testing.assert_array_equal(
            run.results[0].solution.currents, control.results[0].solution.currents
        )

    @unittest.skipUnless(os.environ.get("NECNEO_NATIVE"), "needs both pinned Fortran builds")
    def test_native_row_values_and_positions(self):
        root = Path(os.environ["NECNEO_NATIVE"]).resolve()
        for dialect, folder, solver, manifest in (
            ("free", "reference", "nec2dx", "fortran"),
            ("fixed-bz", "printed", "nec", "printed"),
        ):
            exe = root / folder / solver
            path = Path(driver.__file__).parents[1] / manifest / "build.json"
            pin = json.loads(path.read_text("ascii"))["executables"][solver]["sha256"]
            if digest(exe) != pin:
                raise driver.Guarded(f"unexpected {solver} executable")
            for name, data in _decks().items():
                with self.subTest(name=name, dialect=dialect), TemporaryDirectory() as folder:
                    work = Path(folder)
                    fixed = dialect == "fixed-bz"
                    (work / "case.nec").write_bytes(data)
                    driver.invoke(exe, data if fixed else driver.INPUT, work, timeout=5)
                    self.assertEqual((work / f"{solver}.stderr").read_bytes(), b"")
                    text = (work / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
                    self.assertIn(" RUN TIME =", text)
                    self.assertEqual([line for _, line in _warnings(text)], ROWS[name])
                    listing = simulate(data, dialect=dialect).listing
                    self.assertEqual(_warnings(listing), _warnings(text))
