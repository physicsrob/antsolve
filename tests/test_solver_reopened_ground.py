"""Reopen a saved ground image while keeping the GN 0 guard on added wires."""

import unittest

import numpy as np

from antsolve import NEC2, Galerkin, Unsupported
from tests.test_green_jobs import DRIVE, FINITE, MONOPOLE, PARASITIC, RESTART, splice

WRITER = MONOPOLE + FINITE + b"WG\nEN\n"
METHODS = ((Galerkin(), 1), (Galerkin(), 2), (NEC2(), 2))


class ReopenedGround(unittest.TestCase):
    def test_grounded_monopole_can_restart_with_an_open_end(self):
        # A fresh GE 0 deck must stay above finite ground. Lift the endpoint
        # by one nanometre to check the open-end limit without a checkpoint.
        control = b"CE Open end\nGW 1 9 0 0 1e-9 0 0 .25 .001\n"
        for method, k in METHODS:
            options = dict(subdivisions=k)
            saved = method.read_green(method.simulate(WRITER, **options).artifacts["NGF2D.NEC"])
            for extra in (b"", PARASITIC):
                with self.subTest(solver=method.name, cuts=k, extension=bool(extra)):
                    fresh = control + extra + b"GE\nFR 0 1 0 0 299.8\n" + FINITE + DRIVE
                    reference = method.simulate(fresh, **options).results[0]
                    reader = RESTART + extra
                    external = method.simulate(reader + b"GE\n" + DRIVE, green=saved, **options)
                    inline = method.simulate(splice(WRITER, reader + b"GE -1\n" + DRIVE), **options)
                    for run in (external, inline):
                        (result,) = run.results
                        np.testing.assert_allclose(
                            result.impedances, reference.impedances, rtol=2e-6
                        )
                        np.testing.assert_allclose(
                            result.solution.currents, reference.solution.currents, rtol=2e-6
                        )

    def test_new_wire_at_the_plane_still_requires_ge_1(self):
        added = PARASITIC.replace(b".05", b" 0.")
        for method, k in METHODS:
            with self.subTest(solver=method.name, cuts=k):
                data = splice(WRITER, RESTART + added + b"GE\n" + DRIVE)
                with self.assertRaisesRegex(Unsupported, "unverified ground contact"):
                    method.simulate(data, subdivisions=k)
