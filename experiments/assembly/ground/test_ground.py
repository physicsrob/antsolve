"""Focused live checks, independent of the saved CSV."""

import unittest

import numpy as np

from . import panels, replay, spectrum


class GroundTests(unittest.TestCase):
    def test_unit_flux(self):
        for patch in panels.PANELS:
            _, a, b = patch
            _, f, div = panels.samples(patch, 4)
            np.testing.assert_allclose(div.reshape(2, -1).sum(1), [1, -1])
            np.testing.assert_allclose(f.sum(0), (b - a) / 3, atol=1e-16)

    def test_mirror_and_height(self):
        _, image = panels.weak(8)
        z = panels.spatial(None, 5, 10, 22)
        angular = spectrum.spectral(None, 10, 22, 16)
        np.testing.assert_allclose(z, image, rtol=1e-6)
        np.testing.assert_allclose([angular["reflected"], angular["slope"]], image, rtol=1e-6)
        np.testing.assert_array_equal(angular["prop"] + angular["evan"], 0)

    def test_transmission(self):
        free, _ = panels.weak(8)
        for name in ("air", "soil", "sea"):
            eps = panels.MEDIA[name]
            z, _ = panels.spatial(eps, 3, 8, 20)
            flux = spectrum.spectral(eps, 8, 20, 12)
            if name == "air":
                np.testing.assert_array_equal(z, 0)
                np.testing.assert_array_equal(flux["reflected"], 0)
            else:
                self.assertGreater(np.linalg.eigvalsh(flux["evan"])[0], 0)
            power = flux["sky"] + flux["prop"] + flux["evan"]
            np.testing.assert_allclose(power, (free + z.real) / 2, rtol=0.001, atol=1e-10)

    def test_weak_drive(self):
        # Independently diagonalize complex power forms, including the absolute floor.
        delta = np.array([[0.1, 0.1 - 0.3j], [0.1 + 0.3j, -0.2]])
        for cross in (0.0, 0.4j, -1j):
            work = np.array([[1, cross], [np.conj(cross), 1]])
            full, weakest = replay.quotients((work + delta).ravel(), work.ravel())
            values, vectors = np.linalg.eigh(work)
            scale = np.sqrt(np.maximum(values, replay.FLOOR))
            normalized = vectors.conj().T @ delta @ vectors / np.outer(scale, scale)
            maximum = np.max(abs(np.linalg.eigvalsh(normalized)))
            expected = abs(normalized[0, 0]) if cross else maximum
            np.testing.assert_allclose([full, weakest], [maximum, expected], rtol=1e-9)
