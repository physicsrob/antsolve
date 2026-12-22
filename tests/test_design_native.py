"""Check historical input bytes and printed measurements without requiring Fortran."""

from collections import defaultdict
import csv
from dataclasses import replace
from hashlib import sha256
import math
import unittest

from experiments.design import native, rebuild
from antsolve import parse_program
from antsolve.compat import simulate


def half_digit(x, places=5):
    """Half a printed E-format increment, using the displayed exponent."""
    exponent = int(f"{x:.{places}e}".split("e")[1])
    return 0.5 * 10 ** (exponent - places)


def gain_bound(row, sign):
    """Vary six-digit field magnitudes and individual powers in opposite directions."""
    fields = [float(row[f"native_rE_{pol}_V"]) for pol in ("theta", "phi")]
    powers = map(float, row["native_powers_W"].split())
    intensity = sum(max(0, x + sign * half_digit(x)) ** 2 for x in fields)
    accepted = sum(p - sign * half_digit(p) for p in powers)
    return 6.283185308 * intensity / (376.73 * accepted)


class NativeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.paths = dict(rebuild.training())
        with (rebuild.EVIDENCE / "native.csv").open(newline="") as stream:
            cls.rows = list(csv.DictReader(stream))
        cls.groups = defaultdict(list)
        for r in cls.rows:
            key = (
                r["problem"],
                int(r["factor"]),
                int(r["drive_parts"]),
                r["dialect"],
                int(r["step"]),
            )
            cls.groups[key].append(r)

    def test_every_frozen_deck_and_direct_measurement(self):
        direct = native.transfer()
        self.assertEqual((len(self.groups), len(self.rows)), (90, 150))
        self.assertEqual(len({r["deck_sha256"] for r in self.rows}), 150)
        for (name, factor, parts, dialect, step), rows in self.groups.items():
            trial = self.paths[name][step]
            self.assertTrue(trial.selected or step in (0, 1))
            self.assertIn((factor, parts), rebuild.MESHES)
            self.assertEqual(tuple(float(r["MHz"]) for r in rows), rebuild.frequencies(name))
            for r in rows:
                mhz = float(r["MHz"])
                m = rebuild.rebuild(name, trial.values, factor, parts, mhz)
                data = native.deck(name, m, dialect)
                self.assertEqual(sha256(data).hexdigest(), r["deck_sha256"])
                (job,) = parse_program(data, dialect=dialect).executions
                self.assertEqual(
                    (job.model.f, job.model.n, job.model.sources),
                    (mhz, int(r["segments"]), m.sources),
                )
                self.assertEqual(job.model.ground, 0 if name == "doublet" else -1)
                self.assertEqual(job.model.soil, (13, 0.005))
                if name == "dipole":
                    self.assertEqual((job.trigger.code, job.requests), ("XQ", ()))
                else:
                    (request,) = job.requests
                    angles = (90, 0) if name == "yagi" else (75, 60)
                    self.assertEqual(
                        (request.kind, request.directive, list(request.samples())),
                        ("RP", False, [angles]),
                    )
                for field in native.TRANSFER:
                    self.assertEqual(
                        r[f"transfer_{field}"], direct[name, step, factor, parts, mhz][field]
                    )

    def test_guard_mesh_excitation_and_ground(self):
        model = rebuild.rebuild("doublet", self.paths["doublet"][0].values, 1, 1, 7.1)
        for invalid in (
            replace(model, ground=2),
            replace(model, wires=(replace(model.wires[0], n=301), *model.wires[1:])),
            replace(model, sources=((7, 1, 1j),)),
            replace(model, sources=((7, 1, 0.5),)),
        ):
            with self.assertRaises(ValueError):
                native.deck("doublet", invalid, "fixed-bz")

    def test_archived_comparisons(self):
        self.assertEqual(sum(int(r["printed_fields"]) for r in self.rows), 399396)
        self.assertEqual(sum(int(r["different_fields"]) for r in self.rows), 3)
        for r in self.rows:
            for field in ("behavior", "numerical", "layout", "effects"):
                self.assertEqual(r[field], "True")
            self.assertEqual(r["note"], "")
            for field in r:
                if field.startswith("native_") and field != "native_untimed_sha256":
                    self.assertEqual(r[field], r[field.replace("native_", "candidate_")])

    def test_read_split_drive_listings(self):
        for name, path in self.paths.items():
            trial = next(t for t in path if t.selected)
            rows = self.groups[name, 2, 2, "fixed-bz", trial.step]
            for r in rows:
                m = rebuild.rebuild(name, trial.values, 2, 2, float(r["MHz"]))
                data = native.deck(name, m, "fixed-bz")
                listing = simulate(data, dialect="fixed-bz").listing
                for field, value in native.read(name, m, listing).items():
                    if field != "untimed_sha256":
                        text = f"{value:.13g}" if isinstance(value, float) else value or ""
                        self.assertEqual(text, r[f"candidate_{field}"])

    def test_accepted_power_and_effective_impedance(self):
        offsets = []
        for r in self.rows:
            currents = list(map(complex, r["native_currents_A"].split()))
            powers = list(map(float, r["native_powers_W"].split()))
            n = int(r["drive_parts"])
            self.assertEqual((len(currents), len(powers)), (n, n))
            for i, p in zip(currents, powers, strict=True):
                self.assertLessEqual(
                    abs(i.real / (2 * n) - p), half_digit(i.real) / (2 * n) + half_digit(p)
                )
            self.assertGreater(sum(powers), 0)
            self.assertEqual(f"{sum(powers):.13g}", r["native_accepted_W"])
            direct = float(r["transfer_accepted_W"])
            self.assertLessEqual(abs(sum(powers) - direct), sum(map(half_digit, powers)))
            budget = float(r["native_budget_W"])
            self.assertLessEqual(abs(budget - direct), half_digit(budget, 4))
            z = n / sum(currents)
            self.assertEqual(
                (f"{z.real:.13g}", f"{z.imag:.13g}"), (r["native_R_ohm"], r["native_X_ohm"])
            )
            expected = 1 / complex(float(r["transfer_R_ohm"]), float(r["transfer_X_ohm"]))
            for attr in ("real", "imag"):
                values = [getattr(i, attr) for i in currents]
                limit = sum(map(half_digit, values)) / n
                if abs(getattr(expected, attr) - sum(values) / n) > limit:
                    k, step = int(r["factor"]), int(r["step"])
                    self.assertEqual(
                        (r["problem"], step, r["dialect"], attr), ("dipole", 27, "fixed-bz", "imag")
                    )
                    offsets.append((k, n))
                    # Isolate the ten-column endpoint rounding on the same mesh.
                    m = rebuild.rebuild(
                        "dipole", self.paths["dipole"][step].values, k, n, float(r["MHz"])
                    )
                    data = native.deck("dipole", m, "fixed-bz")
                    (job,) = parse_program(data, dialect="fixed-bz").executions
                    _, real, imag, *_ = rebuild.readout("dipole", job.model, balance=False)
                    self.assertLessEqual(
                        abs((1 / complex(real, imag)).imag - sum(values) / n), limit
                    )
        self.assertCountEqual(offsets, rebuild.MESHES)

    def test_objectives_and_display_resolution(self):
        for (name, k, parts, dialect, step), rows in self.groups.items():
            metrics = []
            for r in rows:
                if name == "dipole":
                    z = parts / sum(map(complex, r["native_currents_A"].split()))
                    metric = -abs((z - 50) / (z + 50)) ** 2
                else:
                    gain = float(r["transfer_metric"])
                    db = float(r["native_total_dB"])
                    self.assertEqual(round(10 * math.log10(gain), 2), db)
                    self.assertLessEqual(gain_bound(r, -1), gain)
                    self.assertLessEqual(gain, gain_bound(r, 1))
                    metric = 10 ** (db / 10)
                metrics.append(metric)
                self.assertEqual(f"{metric:.13g}", r["native_metric"])
            score = sum(metrics) / len(metrics)
            for r in rows:
                self.assertEqual(f"{score:.13g}", r["native_score"])
            if step == 0:
                continue
            baseline = self.groups[name, k, parts, dialect, 0]
            start = float(baseline[0]["native_score"])
            for label in ("native_score", "transfer_score"):
                a, b = float(rows[0][label]), float(baseline[0][label])
                self.assertGreater(a - b, 1e-10 * max(1, abs(a), abs(b)))
            if name != "dipole":
                unresolved = score * 10 ** (-0.005 / 10) <= start * 10 ** (0.005 / 10)
                self.assertEqual(unresolved, name == "doublet" and step == 1)
                self.assertGreater(
                    sum(gain_bound(r, -1) for r in rows), sum(gain_bound(r, 1) for r in baseline)
                )
