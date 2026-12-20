"""Reproduce the transverse Galerkin benchmarks. All geometries are synthetic."""

import argparse
from dataclasses import astuple
from math import pi, sqrt

import numpy as np
import torch

from .diagnostics import diagnostics
from .reference import Values, common_moments, differenced, exact
from .section import solve

EDGE = ((0, 1),)
ALL = ((0, 1), (0, 2), (1, 2))


def geometry(x, case):
    """Vary the equal pair spacing about a fixed midpoint, keeping wire 3 fixed."""
    centers = [-x, x]
    radii = [1.0, 1.0]
    if case == "pair":
        currents = [1.0, -1.0]
    elif case == "triangle":
        centers.append(sqrt(3) * 1.1j)
        radii.append(1.0)
        currents = [1.0, -0.6, -0.4]
    elif case in ("return", "guard", "mixed"):
        centers.append(0.4 + 3j)
        radii.append(0.7)
        currents = {
            "return": [0.5, 0.5, -1.0],
            "guard": [1.0, -1.0, 0.0],
            "mixed": [1.5, -0.5, -1.0],
        }[case]
    else:
        raise ValueError(case)
    if torch.is_tensor(x):
        centers = torch.stack([torch.as_tensor(z, dtype=torch.complex128) for z in centers])
    return centers, radii, currents


def measure(x, case, order, edges=(), *, frozen=False, common_images=0):
    x = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    s = solve(*geometry(x, case), order, edges, frozen=frozen, common_images=common_images)
    dz = torch.autograd.grad(s.z, x, retain_graph=True)[0]
    dloss = torch.autograd.grad(s.loss, x)[0].item() if s.loss.requires_grad else 0.0
    return Values(s.z.item(), s.loss.item(), dz.item(), dloss), s


def errors(values, reference):
    return np.array(astuple(values)) / astuple(reference) - 1


def reference(case, x, count=255, step_scale=1.0):
    """Grade the facing points in the narrow-gap (x = 1.01) fixtures."""
    warp = 0.75 if x == 1.01 else 0.0
    step = 1e-4 * (x - 1) * step_scale
    return differenced(lambda u: geometry(u, case), x, count, step, warp)[0]


def remote(x, order, common_images):
    """Compare one member of an in-phase pair to its infinite-return limit."""
    s = solve([-x, x, 1e6j], [1, 1, 1], [1, 1, -2], order, EDGE, common_images=common_images)
    phi = torch.arange(2048, dtype=torch.float64) * (2 * pi / 2048)
    c = np.fft.ifft(s.profile(0, phi).numpy())[1:129].real
    ref = common_moments(x, 128)
    return 1 + 2 * (ref @ ref), np.linalg.norm(c - ref) / np.linalg.norm(ref), s.condition()


def _form(values, quantity):
    # Coefficients in the basis (differential pair, in-phase pair + return).
    terms = []
    for case in ("guard", "return", "mixed"):
        _, a, current = geometry(1.1, case)
        multiplier = sum(i**2 / r for i, r in zip(current, a)) if quantity == "loss" else 1
        terms.append(getattr(values[case], quantity) * multiplier)
    d, c, total = terms
    cross = 0.5 * (total - d - c)
    return np.array([[d, cross], [cross, c]])


def worst_ratio(values, references, quantity):
    """Maximum relative error over all real neutral drives on the return geometry."""
    ref = _form(references, quantity)
    change = _form(values, quantity) - ref
    factor = np.linalg.cholesky(ref)
    reduced = np.linalg.solve(factor, np.linalg.solve(factor, change).T)
    return np.max(abs(np.linalg.eigvalsh(reduced)))


def pair_table():
    print("Differential errors (%) in Z L dZ dL, then shape condition after scaling")
    for x in (5, 2, 1.1, 1.01, 1.001, 1.000001, 1.00000001):
        ref = exact(x)
        orders = (0, 1, 3, 7, 12, 24, 48, 96) if x in (1.1, 1.01, 1.001) else (1,)
        for p in orders:
            v, s = measure(x, "pair", p)
            print(x, f"F{p}", *format_errors(v, ref), f"{s.condition()[2]:.4g}")
        for frozen in (False, True):
            v, s = measure(x, "pair", 1, EDGE, frozen=frozen)
            name = "F1+D frozen" if frozen else "F1+D"
            print(x, name, *format_errors(v, ref), f"{s.condition()[2]:.4g}")
    print("In-phase limit, skin factor, cosine errors, Jacobi and self-energy condition")
    for x in (5.0, 2.0, 1.1, 1.01, 1.001):
        loss, e1, _ = remote(x, 1, 0)
        _, e2, (_, jacobi, scaled) = remote(x, 0, 48)
        _, e3, _ = remote(x, 0, 96)
        print(f"{x} {loss:.8f} {e1:.4g} {e2:.4g} {e3:.4g} {jacobi:.4g} {scaled:.4g}")


def format_errors(values, ref):
    return [f"{v:+.4g}" for v in (100 * errors(values, ref))]


def multiwire_table(check):
    for x in (1.1, 1.01):
        refs = {}
        compact = {}
        print(
            "x", x, "errors (%) in Z L dZ dL, tangential residual %, pressure mismatch %, condition"
        )
        for case in ("guard", "return", "mixed", "triangle"):
            ref = refs[case] = reference(case, x)
            print(case, "reference", *(f"{v:.9g}" for v in astuple(ref)))
            close = ALL if case == "triangle" else EDGE
            forms = [
                (1, EDGE, 0),
                (8, (), 0),
                (0, close, 48),
                (1, close, 48),
                (2, ALL, 0),
                (4, close, 0),
                (4, close, 48),
            ]
            for p, edges, n in forms:
                val, s = measure(x, case, p, edges, common_images=n)
                tangent, pressure = diagnostics(s)
                print(
                    f"F{p} edges={len(edges)} images={n}",
                    *format_errors(val, ref),
                    f"{100 * tangent:.4g} {100 * (pressure / val.dz - 1):+.4g} {s.condition()[2]:.4g}",
                )
            compact[case] = val
            if check:
                verify(case, x, ref, val, s)
        for quantity in ("z", "loss"):
            err = worst_ratio(compact, refs, quantity)
            print("All neutral drives on off-axis return geometry,", quantity, f"{err:.6%}")
            if check:
                np.testing.assert_array_less(err, 5e-4)


def verify(case, x, ref, val, section):
    """Independent grid and derivative refinement, followed by compact checks."""
    grid = reference(case, x, 511)
    shorter = reference(case, x, step_scale=0.5)
    high = measure(x, case, 96)[0]
    changes = np.abs([errors(v, ref) for v in (grid, shorter, high)])
    print("Reference drift maxima", *[f"{v:.3g}" for v in changes.max(axis=0)])
    np.testing.assert_array_less(changes.max(axis=0), [1e-8, 1e-8, 5e-6, 5e-6])
    np.testing.assert_array_less(abs(errors(val, ref)), [0.001, 0.001, 0.005, 0.005])
    np.testing.assert_allclose(diagnostics(section), diagnostics(section, 2048), atol=1e-9)
    edges = ALL if case == "triangle" else EDGE
    more = measure(x, case, 4, edges, common_images=96)[0]
    print("Image doubling drift", *(f"{v:.3g}" for v in errors(more, val)))
    np.testing.assert_array_less(abs(errors(more, val)), 1e-4)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="also refine the independent controls")
    args = parser.parse_args()
    pair_table()
    multiwire_table(args.check)
