"""Optional NumPy and SciPy checks of geometry and the analytic comparator."""

from decimal import Decimal
import hashlib
from importlib.util import find_spec
import json
import math
import unittest

SCIENTIFIC = all(find_spec(name) is not None for name in ("numpy", "scipy"))
if SCIENTIFIC:
    from compatibility.validation.capture import model
    from compatibility.validation.native import deck, translated_loop
    from compatibility.validation.protocol import trials
    from compatibility.validation.score import ARCHIVE
    from compatibility.validation.wait_check import B0, audit, bessel_integral, primary


@unittest.skipUnless(SCIENTIFIC, "Optional comparator checks require NumPy and SciPy")
class ValidationScienceTests(unittest.TestCase):
    def test_trial_geometry(self):
        for t in trials():
            with self.subTest(case=t.name):
                m = model(t)
                self.assertEqual(m.n, t.segments)
                self.assertEqual(m.ground, -1)
                self.assertEqual(m.f, t.mhz)
                lengths = [math.dist(w.a, w.b) for w in m.wires]
                if t.family == "line":
                    a, b = m.wires
                    self.assertEqual(lengths, [10, 10])
                    self.assertAlmostEqual(math.dist(a.a, b.a) / (2 * a.radius), t.ratio)
                    self.assertEqual(m.sources, ((1, t.mesh // 2 + 1, 1), (2, t.mesh // 2 + 1, -1)))
                elif t.family == "feed":
                    self.assertAlmostEqual(sum(lengths), 0.475)
                    self.assertAlmostEqual(
                        lengths[1] / int(t.variant) / lengths[0] * t.mesh, t.ratio
                    )
                    self.assertAlmostEqual(lengths[0], lengths[2])
                elif t.family == "loop":
                    self.assertAlmostEqual(sum(lengths), 1)
                    self.assertEqual(m.wires[-1].b, m.wires[0].a)
                else:
                    self.assertAlmostEqual(
                        sum(lengths), (411.9 if t.variant.startswith("low") else 407) * 0.0254
                    )
                    self.assertEqual(bool(m.loads), "_al_" in t.variant)
                    target = m.wires[m.sources[0][0] - 1]
                    self.assertEqual(target.a[0], -target.b[0])
                    self.assertEqual(m.sources[0][1], target.n // 2 + 1)

    def test_native_decks_and_exact_translation(self):
        inputs, shifted_inputs = hashlib.sha256(), hashlib.sha256()
        for t in trials():
            original = deck(t)
            inputs.update(original)
            for line in original.splitlines():
                self.assertLess(len(line), 80)
            if t.family != "loop":
                continue
            shifted = translated_loop(original)
            shifted_inputs.update(shifted)
            for a, b in zip(original.splitlines(), shifted.splitlines(), strict=True):
                self.assertLess(len(b), 80)
                if not a.startswith(b"GW"):
                    self.assertEqual(a, b)
                    continue
                for i, (old, new) in enumerate(
                    zip(a.decode().split(), b.decode().split(), strict=True)
                ):
                    if i in (3, 6):
                        self.assertEqual(Decimal(new) - Decimal(old), 1)
                    else:
                        self.assertEqual(old, new)
        metadata = json.loads(ARCHIVE.with_name("nec2d.json").read_text())
        self.assertEqual(inputs.hexdigest(), metadata["ordered_decks_sha256"])
        self.assertEqual(shifted_inputs.hexdigest(), metadata["translated_decks_sha256"])

    def test_elliptic_conventions(self):
        for b in (1, 0.3, 0.05, 0.001, B0):
            eq4, eq5, wrong = primary(b)
            direct = bessel_integral(b, 16)
            self.assertLess(abs(eq4 - direct), 1e-10)
            self.assertLess(abs(eq5 - direct), 1e-10)
            self.assertGreater(abs(wrong - direct), 0.3)

    def test_reference_curve_replay(self):
        archived = json.loads((ARCHIVE.parent / "wait.json").read_text())
        fresh = audit()
        self.assertLess(fresh["max_dimensionless_difference"], 1e-10)
        for a, b in zip(archived["points"], fresh["points"], strict=True):
            self.assertEqual(a["height_lambda"], b["height_lambda"])
            for key in ("R_ohm", "X_ohm", "X_control_wrong_parameter_ohm"):
                self.assertAlmostEqual(a[key], b[key], places=7)
