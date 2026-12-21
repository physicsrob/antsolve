"""Surface reactions for the physical dipole, with and without two finite jackets."""

import argparse
from dataclasses import asdict, replace
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.special import j0, j1

from ...assembly.feed.geometry import ETA, GAP, K, RADII, Resolution
from ...assembly.feed.operators import surface, volume
from ...assembly.feed.solve import _solve, sampled
from .geometry import EPSILON, SOURCE, contours

PILOT = Resolution(rim=0.01, growth=2.2, axial=3.0, local=0.20, order=14, volume=10)
GRIDS = {
    "pilot": PILOT,
    "quadrature": replace(PILOT, order=20, volume=16),
    "rim": replace(PILOT, rim=0.001),
    "spacing": replace(PILOT, growth=1.95, axial=1.8, local=0.13),
    "fine": Resolution(rim=0.001, growth=1.95, axial=1.8, local=0.13, order=20, volume=16),
}


def air_operator(domain):
    # The earlier collar had no magnetic unknowns on the rod outlines. Here
    # radial jacket faces DO carry M. Include every panel when testing the
    # cylinder. Zero M rows and radial J rows contribute nothing to volume().
    return surface(domain) + volume(replace(domain, collar=0))


def broadside(domain, result):
    """Complex z component of the far field on +x at one volt peak."""
    points, J, M, _, _ = sampled(domain, result.currents, 14)
    radius = points[:, :, 0]
    axial = J[:, :, SOURCE] * domain.tangent[:, 1, None]
    total = (j0(K * radius) * axial - 1j * j1(K * radius) * M[:, :, SOURCE]).sum()
    x = K * RADII[SOURCE]
    total += GAP * 2 * j1(x) / x
    return -1j * K * ETA / (4 * pi) * total / result.impedance[SOURCE, SOURCE]


def pair(z):
    return [float(z.real), float(z.imag)]


def metrics(domain, result):
    z = result.impedance[SOURCE, SOURCE]
    scale = abs(z) ** 2
    return {
        "impedance_ohm": pair(z),
        "accepted_W": float(0.5 * (1 / z).real),
        "radiated_W": float(result.radiated[SOURCE, SOURCE].real / scale),
        "heat_W": float(result.absorbed[SOURCE, SOURCE].real / scale),
        "flux_W": float(result.flux[SOURCE, SOURCE].real / scale),
        "Fz_V": pair(broadside(domain, result)),
        "solve_residual": float(result.residual),
        "matrix_balance": float(result.balance),
        "reciprocity": float(result.reverse),
    }


def sensitivity(domain, interior, exterior, solution, h):
    """Use both a reciprocal reaction and a centered difference in impedance."""
    changes = []
    voltages = []
    right = solution.currents[:, SOURCE]
    left = right.copy()
    # The magnetic cross terms are skew under an ordinary transpose.
    left[domain.M.getnnz(axis=0) > 0] *= -1
    for sign in (-1, 1):
        material = 2 * surface(interior, EPSILON + sign * h)
        changes.append(left @ material @ right)
        full = _solve(domain, exterior, material)
        voltages.append(full.impedance[SOURCE, SOURCE])
    return {
        "step": h,
        "reaction_ohm": pair((changes[1] - changes[0]) / (2 * h)),
        "centered_ohm": pair((voltages[1] - voltages[0]) / (2 * h)),
    }


def study(m, steps):
    bare, _ = contours(m, coated=False)
    plain = _solve(bare, air_operator(bare))
    domain, interior = contours(m, coated=True)
    print(
        "Panels",
        domain.count,
        "air,",
        interior.count,
        "material,",
        domain.unknowns,
        "unknowns",
        flush=True,
    )
    exterior = air_operator(domain)
    # Each annulus has its own bounded interior. Reflection gives equal
    # reaction in the other half. There is no material propagation between them.
    loaded = _solve(domain, exterior, 2 * surface(interior, EPSILON))
    same = _solve(domain, exterior, 2 * surface(interior, 1.0))
    diff = loaded.impedance - plain.impedance
    # A source mixture with zero outgoing amplitude stays inside the gap.
    # The identity from the bare-rod study also applies to a touching sleeve.
    x = K * RADII
    shape = 2 * j1(x) / x
    ratio = np.outer(shape, shape) / shape[SOURCE] ** 2
    expected = diff[SOURCE, SOURCE] * ratio
    error = np.linalg.norm(diff - expected) / np.linalg.norm(expected)
    return {
        "resolution": asdict(m),
        "air_panels": domain.count,
        "material_panels_per_arm": interior.count,
        "unknowns": domain.unknowns,
        "bare": metrics(bare, plain),
        "coated": metrics(domain, loaded),
        "transparent": metrics(domain, same),
        "change_ohm": pair(diff[SOURCE, SOURCE]),
        "source_null_error": float(error),
        "slope": [sensitivity(domain, interior, exterior, loaded, h) for h in steps],
    }


def save(name):
    steps = [0.01, 0.002] if name in ("pilot", "fine") else [0.002]
    data = study(GRIDS[name], steps)
    print(name, data["coated"], data["slope"], flush=True)
    text = json.dumps(data, indent=2, allow_nan=False)
    Path(__file__).with_name(name + ".json").write_text(text + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("names", nargs="+", choices=GRIDS)
    for grid in cli.parse_args().names:
        save(grid)
