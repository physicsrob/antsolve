"""Verify the research controls, accounting and provenance independently of qualification."""

import csv
from hashlib import sha256
import math
import unittest

import numpy as np

from antsolve import parse_program
from antsolve.kernels import Plan

from compatibility.validation.mesh import compare, drive, evaluate, fixtures, regions
from compatibility.validation.mesh import replay, sensitivity, subdivision


def evidence(name):
    with (fixtures.HERE / "evidence" / f"{name}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


def ends(model, tag, number):
    """Resolve a local source without relying on the subdivision code."""
    for w in model.wires:
        if w.tag == tag:
            if number <= w.n:
                step = (np.asarray(w.b) - w.a) / w.n
                return np.asarray(w.a) + (number - 1) * step, np.asarray(w.a) + number * step
            number -= w.n
    raise ValueError("invalid source index")


class MeshStudyTests(unittest.TestCase):
    def test_all_budgets_preserve_endpoints_and_drive(self):
        total = 0
        for name, original in fixtures.cases().items():
            groups = fixtures.groups(name)
            ((tag, local, v),) = original.sources
            drive_ends = ends(original, tag, local)
            for ids in evaluate.interventions(name):
                total += 1
                model = subdivision.refined(name, selected=ids)
                self.assertEqual(model.n, original.n + len(ids) * len(groups[0]))
                ((new_tag, index, voltage),) = model.sources
                self.assertEqual((new_tag, voltage), (tag, v))
                np.testing.assert_allclose(ends(model, new_tag, index), drive_ends, atol=2e-15)
                for wire in original.wires:
                    parts = [w for w in model.wires if w.tag == wire.tag]
                    self.assertEqual((parts[0].a, parts[-1].b), (wire.a, wire.b))
                    self.assertTrue(all(w.radius == wire.radius for w in parts))
                    self.assertTrue(all(x.b == y.a for x, y in zip(parts, parts[1:])))
                    orig_len = math.dist(wire.a, wire.b) / wire.n
                    # Infer which original spans were actually bisected from physical lengths.
                    observed = []
                    for w in parts:
                        ratio = orig_len * w.n / math.dist(w.a, w.b)
                        k = round(ratio)
                        self.assertIn(k, (1, 2))
                        self.assertAlmostEqual(ratio, k)
                        self.assertEqual(w.n % k, 0)
                        observed.extend([k] * (w.n // k))
                    selected = {i for g in ids for t, i in groups[g - 1] if t == wire.tag}
                    self.assertEqual(observed, [1 + (i in selected) for i in range(1, wire.n + 1)])
        self.assertEqual(total, 1065)
        for bad in ((1, 1), (0,), (11,), (-1,)):
            with self.assertRaises(ValueError):
                subdivision.refined("half", selected=bad)

    def test_drive_support_amplitude_and_mesh(self):
        for name in fixtures.NAMES:
            data = {(k, key): model for k, key, model in drive.drives(name)}
            self.assertEqual(data[3, "narrow"].wires, data[3, "distributed"].wires)
            base = data[1, "single"]
            ((tag, number, _),) = base.sources
            a, b = ends(base, tag, number)
            length = math.dist(a, b)
            for (_, kind), model in data.items():
                plan = Plan(model)
                g = plan.geometry()
                size = length / (3 if kind == "narrow" else 1)
                points = [ends(model, t, i) for t, i, v in model.sources]
                np.testing.assert_allclose(
                    (points[0][0] + points[-1][1]) / 2, (a + b) / 2, atol=2e-15
                )
                self.assertAlmostEqual(math.dist(points[0][0], points[-1][1]), size)
                np.testing.assert_allclose(plan.rhs(g)[plan.feeds].numpy(), -1 / size, rtol=1e-13)
                self.assertAlmostEqual(plan.voltage.sum().item(), 1)

    def test_area_and_orientation_on_all_pierced_boxes(self):
        # Number of holes per face, rows ordered minus then plus, columns x,y,z.
        holes = {
            "half": [[0, 0, 1], [0, 0, 1]],
            "bend": [[0, 0, 1], [1, 0, 0]],
            "parallel_lines": [[2, 0, 0], [2, 0, 0]],
            "doublet": [[0, 0, 0], [0, 0, 2]],
            "yagi": [[0, 0, 1], [0, 0, 1]],
            "junction": [[1, 0, 2], [1, 0, 0]],
        }
        for name, counts in holes.items():
            junction = name == "junction"
            center, w = regions.JUNCTION if junction else regions.SOURCE[name]
            p, area = regions.samples("doublet" if junction else name, junction, 16)
            integrated = np.array([np.maximum(sign * area, 0).sum(axis=0) for sign in (-1, 1)])
            expected = 4 * w * w - np.pi * (0.001**2) * np.asarray(counts)
            np.testing.assert_allclose(integrated, expected, rtol=3e-10, atol=1e-15)
            r = p - center
            np.testing.assert_allclose(np.sum(r * np.sign(area), axis=1), w, atol=1e-15)
            self.assertLessEqual(abs(r).max(), w + 1e-14)
        self.assertAlmostEqual(evaluate.sphere(24)[2].sum(), 4 * np.pi)

    def test_frozen_rankings_and_exhaustive_join(self):
        p, o = evidence("predictions"), evidence("outcomes")
        rows = list(compare.comparisons(p[::-1], o[::-1]))
        self.assertEqual(len(rows), 20)
        for r, saved in zip(rows, evidence("comparisons"), strict=True):
            for key, v in r.items():
                self.assertEqual(f"{v:.12g}" if isinstance(v, float) else str(v), saved[key])
        self.assertEqual(
            [r["rank"] for r in rows if r["budget"] == 1], [2, 10, 3, 19, 2, 2, 24, 1, 2, 30]
        )
        for invalid in (o[:-1], o + o[-1:]):
            with self.assertRaises(ValueError):
                list(compare.comparisons(p, invalid))
        with self.assertRaises(ValueError):
            list(compare.comparisons(p[:-1], o))

    def test_regions_join_original_and_single_splits(self):
        outcomes = {
            (r["case"], r["g1"] or "0"): r
            for r in evidence("outcomes")
            if r["treatment"] in ("original", "split") and not r["g2"]
        }
        rows = evidence("regions")
        self.assertEqual(len(rows), 196)
        self.assertEqual(
            {(x["case"], x["group"], x["order"]) for x in rows},
            {(*key, k) for key in outcomes for k in ("8", "16")},
        )
        for r in rows:
            model = outcomes[r["case"], r["group"]]
            self.assertEqual((r["accepted_W"], r["far_W"]), (model["accepted_W"], model["far_W"]))
            pin, far, flux, a, b = (
                float(r[k])
                for k in (
                    "accepted_W",
                    "far_W",
                    "source_box_W",
                    "source_minus_input_W",
                    "far_minus_source_W",
                )
            )
            np.testing.assert_allclose([a, b], [flux - pin, far - flux], atol=1.1e-13, rtol=1e-10)
            self.assertEqual(bool(r["junction_W"]), r["case"] == "doublet")

    def test_check_native_input_bytes_without_a_fortran_dependency(self):
        models = {(name, label): m for name, label, m in replay.controls()}
        data = evidence("replay")
        self.assertEqual((len(models), len(data)), (59, 118))
        for r in data:
            m = models[r["case"], r["variant"]]
            data_bytes = replay.deck(m, r["dialect"] == "fixed-bz")
            self.assertEqual(sha256(data_bytes).hexdigest(), r["deck_sha256"])
            (job,) = parse_program(data_bytes, dialect=r["dialect"]).executions
            self.assertEqual((job.model.n, len(job.model.sources)), (m.n, len(m.sources)))
            self.assertEqual((r["behavior"], r["numerical"], r["layout"]), ("True",) * 3)
            self.assertEqual(r["native_ratio_pct"], r["candidate_ratio_pct"])

    def test_power_and_transfer_distances_on_selected_meshes(self):
        raw = evidence("outcomes")
        for name, ids in (("half", (10,)), ("doublet", (1,)), ("doublet", (1, 24))):
            result = evaluate.solve(subdivision.refined(name, selected=ids))
            (r,) = (
                x
                for x in raw
                if x["case"] == name
                and (x["g1"], x["g2"]) == (str(ids[0]), str(ids[1]) if len(ids) > 1 else "")
            )
            np.testing.assert_allclose(
                [result.z.real, result.z.imag, result.accepted, result.watts],
                [float(r[k]) for k in ("R_ohm", "X_ohm", "accepted_W", "far_W")],
                rtol=1e-8,
            )
            z, field = sensitivity.response(subdivision.refined(name, 4))
            dz, de, shape = sensitivity.distances((result.z, result.field), (z, field))
            np.testing.assert_allclose(
                [dz, de], [float(r["dZ4_ohm"]), float(r["dE4_relative"])], rtol=1e-7
            )
            self.assertLessEqual(shape, de)
            _, unscaled, fitted = sensitivity.distances((z, 2j * field), (z, field))
            self.assertAlmostEqual(unscaled, math.sqrt(5))
            self.assertLess(fitted, 1e-13)


if __name__ == "__main__":
    unittest.main()
