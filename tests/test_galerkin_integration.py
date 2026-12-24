"""Local and assembled checks of the opt-in Galerkin integration study."""

import csv
import json
from functools import partial
from pathlib import Path
import unittest

import numpy as np
import torch

from examples import yagi_rejection as yagi
from experiments.integration import contacts, validate
from experiments.integration.derivatives import audit, reference, stress
from experiments.integration.models import DOUBLETS, offset_pair
from experiments.integration.pairs import integrate
from experiments.integration.ports import cases
from experiments.integration.score_wire import fixtures
from experiments.integration.study import Study, hybrid
from antsolve import Galerkin
from antsolve.design import PerfectGround
from antsolve.solvers.problem import Conditions, Sampling, Wires

from .test_solver_radii import _mirror

DATA = Path(validate.__file__).parent / "evidence"


def real(x):
    return torch.as_tensor(x, dtype=torch.float64)


class Interactions(unittest.TestCase):
    def test_before_reciprocal_averaging(self):
        for name, inputs, target in fixtures():
            with self.subTest(name=name):
                m, dm = validate.evaluate(**inputs)
                np.testing.assert_allclose(m, target[0], rtol=2e-12, atol=3e-11)
                np.testing.assert_allclose(dm, target[1], rtol=2e-11, atol=3e-9)

    def test_tilt_through_parallelism(self):
        # A correct answer at zero tilt is insufficient. Compare the
        # endpoint derivative with the limit of the angled calculation.
        p = next(p for name, p, _ in fixtures() if name == "parallel")
        value, slope = validate.evaluate(**p)

        def m(angle):
            v, w = real(p["v"]), real(p["w"])
            axis = v * angle.cos() + w * angle.sin()
            return integrate(
                real([p["delta"]]),
                real([p["u"]]),
                axis[None],
                real([p["S"]]),
                real([p["T"]]),
                real([p["a"]]),
            )[0]

        h = real(1e-6)
        fd = (m(-2 * h) - m(2 * h) + 8 * (m(h) - m(-h))) / (12 * h)
        np.testing.assert_allclose(fd.numpy(), slope, atol=3e-8, rtol=1e-8)
        np.testing.assert_allclose(m(real(0.0)).numpy(), value, atol=1e-12, rtol=1e-12)
        self.assertGreater(abs(slope[0, 0]), 10)

    def test_coordinates_lengths_and_radius(self):
        if np.finfo(np.longdouble).nmant < 63:
            self.skipTest("regenerating independent derivatives needs extended precision")
        for label, err, _, axis, scaled in audit(validate.jacobians):
            with self.subTest(label=label, axis=axis):
                self.assertLess(err, 2e-10)
                self.assertLess(scaled, 1e-9)

    def test_joint_derivatives_in_rotated_frame(self):
        if np.finfo(np.longdouble).nmant < 63:
            self.skipTest("regenerating independent derivatives needs extended precision")
        # Rotate before integrating. At a shared endpoint, comparing with
        # rotated, precomputed gradients would ignore the small change in
        # displacement caused by rounding the three inputs separately.
        r = np.array([[0.8, 0, 0.6], [0.36, 0.8, -0.48], [-0.48, 0.6, 0.64]])
        u, S, T = np.array([0, 0, 1.0]), 0.25, 0.19
        cases = []
        for v in np.array([[1, 0, 0], [0.6, 0, 0.8], [0, 0, 1], [0, 0, -1]]):
            d = -S * u - (T if v[2] >= 0 else -T) * v
            cases.append(dict(delta=r @ d, u=r @ u, v=r @ v, S=S, T=T, a=0.0002))
        values, jac = validate.jacobians(cases)
        for i, p in enumerate(cases):
            with self.subTest(source=p["v"]):
                value, slopes = reference(**p, order=16)
                self.assertLess(abs(value - values[i]).max(), 2e-10)
                scale = np.maximum(1, abs(slopes).max(axis=(1, 2)))
                self.assertLess((abs(slopes - jac[i]).max(axis=(1, 2)) / scale).max(), 1e-9)

    def test_small_cosine_product(self):
        # On these feeds the dominant entry is huge relative to the
        # cosine product. A matrix norm alone would miss complete loss of it.
        for label, p in stress():
            if label not in ("very-short", "unequal"):
                continue
            with self.subTest(label=label):
                ref = reference(**p, order=20, derivatives=False)
                value, _ = validate.jacobians([p])
                self.assertLess(abs(value[0, 2, 2] - ref[2, 2]), 2e-9 * abs(ref[2, 2]))

    def test_rigid_motion_and_source_reversal(self):
        d, u, v, s, t, a = (
            real(x)
            for x in (
                [[0.012, 0.002, -0.12], [0.03, 0.05, 0.07], [10, 11, 12]],
                [[0, 0, 1]] * 3,
                [[0, 0, 1], [0.48, 0.64, -0.6], [0, 0, -1]],
                [0.11, 0.05, 0.23],
                [0.16, 0.14, 0.18],
                [0.0005, 0.001, 0.002],
            )
        )
        r = real([[0.8, 0, 0.6], [0.36, 0.8, -0.48], [-0.48, 0.6, 0.64]])
        m = integrate(d, u, v, s, t, a)
        reversed_axis = integrate(d @ r, u @ r, -v @ r, s, t, a)
        torch.testing.assert_close(reversed_axis, m * real([-1, 1, -1]), rtol=1e-11, atol=1e-11)
        swapped = integrate(-d, v, u, t, s, a)
        torch.testing.assert_close(swapped, m.mT, rtol=1e-11, atol=1e-11)


class Systems(unittest.TestCase):
    def test_fixed_mesh_impedances_and_slopes(self):
        with (DATA / "ports.csv").open() as file:
            results = [row for row in csv.DictReader(file) if row["method"] == "hybrid"]
        for name, impedance, x, _, steps in cases():
            with self.subTest(name=name):
                expected = [row for row in results if row["case"] == name]
                self.assertEqual(len(expected), len(steps))
                z = impedance(Study(), x.requires_grad_())
                grad = torch.autograd.grad(z.imag, x)[0]
                row = expected[0]
                reference_z = complex(float(row["reference_r_ohm"]), float(row["reference_x_ohm"]))
                self.assertLess(abs(z.item() - reference_z), 1e-6)
                target = [float(r["reference_dx_ohm_per_unit"]) for r in expected]
                np.testing.assert_allclose(grad.reshape(-1).numpy(), target, rtol=2e-7, atol=1e-7)

    def test_inference_and_both_ad_modes(self):
        model = DOUBLETS["routed"]

        def solve(x):
            return torch.view_as_real(model.impedance(Study(), x))

        x = model.start()
        with torch.inference_mode():
            base = solve(x)
        torch.testing.assert_close(solve(x.clone().requires_grad_()), base)
        torch.testing.assert_close(
            torch.func.jacfwd(solve)(x), torch.func.jacrev(solve)(x), atol=1e-8, rtol=1e-8
        )

    def test_grouped_contacts_keep_open_and_internal_charges(self):
        plan, g, trial, _ = contacts.fixture(DATA.parents[2] / "benchmarks" / "models" / "half.nec")
        generator = torch.Generator().manual_seed(724)
        # Deliberately introduce current jumps. Dropping the shared charges
        # altogether could pass a test using only continuous currents.
        jumps = torch.randn((plan.n, 3, 4), dtype=trial.dtype, generator=generator)
        for label, functions in (("connected", trial), ("discontinuous", jumps)):
            with self.subTest(label=label):
                plain = contacts.matrix(plan, g, functions, "endpoints")
                grouped = contacts.matrix(plan, g, functions, "grouped")
                torch.testing.assert_close(grouped, plain, atol=3e-10, rtol=2e-12)

    def test_image_and_joint_charges(self):
        ground, pair = _mirror("")
        reflected, explicit = (Study().simulate(deck).results[0] for deck in (ground, pair))
        upper = reflected.solution.currents
        np.testing.assert_allclose(explicit.solution.currents, np.r_[upper, -upper], rtol=1e-9)
        np.testing.assert_allclose(
            explicit.observations[0].values, reflected.observations[0].values, rtol=1e-8, atol=1e-10
        )

    def test_independent_radii_and_frequency(self):
        sampling = Sampling.from_counts((5, 5), 1)
        voltage = sampling.voltage_on_segment(3, 1.0)

        def z(x):
            radius, f = x.unbind()
            wires = Wires(
                (real([-0.15, 0, 0.17]), real([0, 0, 0.12]), real([0.06, 0.12, 0.14])),
                ((0, 1), (1, 2)),
                (radius * 0.001, real(0.001)),
            )
            antenna = Study().prepare(
                wires, sampling, f * 1e6, conditions=Conditions(ground=PerfectGround())
            )
            return 1 / antenna.excite((voltage,)).port_currents_a[0]

        for a in (0.7, 1.0):
            with self.subTest(radius=a):
                x = real([a, 299.8])
                base = z(x)
                torch.testing.assert_close(base, z(x.requires_grad_()), rtol=1e-12, atol=1e-12)
                self.assertTrue(
                    torch.autograd.gradcheck(
                        z, x, check_forward_ad=True, eps=1e-4, atol=2e-6, rtol=2e-6
                    )
                )

    def test_replace_rule_without_affecting_installed_solver(self):
        x = real(700.0)
        before = offset_pair(Galerkin(), x)
        candidate = offset_pair(Study(), x)
        graded = partial(integrate, endpoints=False)
        control = offset_pair(Study(partial(hybrid, rule=graded)), x)
        torch.testing.assert_close(candidate, control, rtol=1e-9, atol=1e-8)
        torch.testing.assert_close(before, offset_pair(Galerkin(), x), rtol=0, atol=0)

    def test_rounded_fortran_deck_and_live_design(self):
        # The deck drives the middle of the second element. The live
        # design puts the drive last and orders the passive rods first.
        record = json.loads((DATA / "yagi.json").read_text())
        dims = real(record["position_mm"]).round(), real(record["length_mm"]).round()
        station = Study().solve(*yagi.yagi(*dims), mesh=yagi.mesh(23), frequency_hz=435e6)
        sweep = (DATA / "rounded.nec").read_text()
        self.assertIn("Martin Steyer, DK7ZB", sweep.splitlines()[0])
        self.assertEqual(sweep.splitlines()[1], "CM https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm")
        center = sweep.replace("FR 0 41 0 0 430 0.25", "FR 0 1 0 0 435")
        (result,) = Study().simulate(center).results
        self.assertLess(abs(station.impedance_ohm.item() - result.impedances[0]), 1e-7)
        (pattern,) = result.observations
        e = station.far_field(azimuth_deg=pattern.points[:, 1], elevation_deg=0)
        np.testing.assert_allclose(np.column_stack(e), pattern.values, rtol=1e-7, atol=1e-9)

    def test_never_mix_research_and_saved_factors(self):
        base = "CE\nGW 1 7 0 0 -7 0 0 7 .001\nGE\nFR 0 1 0 0 7.1\n"
        with self.assertRaisesRegex(ValueError, "export"):
            Study().simulate(base + "WG\nEN\n")
        with self.assertRaisesRegex(ValueError, "reduced wires"):
            Study().simulate(base + "EK\nEX 0 1 4 0 1\nXQ\nEN\n")


if __name__ == "__main__":
    unittest.main()
