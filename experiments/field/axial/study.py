"""Recheck finite insulation against the open-dipole controls at fixed dimensions."""

import argparse
import csv
from dataclasses import replace
from math import pi
from pathlib import Path

import torch

from antsolve.solvers.axial import _meridian as fem
from antsolve.solvers.axial._types import Section

LIMIT = 4 << 30
BARE = Section(0.2032, 0.000315, 0.002)
FLUSH = replace(BARE, inner=BARE.radius, outer=0.00185, end=BARE.length / 2)
LOSSY = 2.3 - 0.1j
DIRECTION = 1 - 0.3j
JACKET = Path(__file__).resolve().parents[2] / "physics" / "jacket"


def evaluate(section, eps, level, ratio=0.435, rule=None):
    k = 2 * pi * ratio / section.length
    if not isinstance(eps, torch.Tensor):
        eps = torch.tensor(eps, dtype=torch.complex128)
    if rule is not None:
        return fem._solve(section, k, eps, rule, LIMIT, None)
    return fem.solve(section, k, eps, level, LIMIT)


def row(case, level, field):
    return dict(
        case=case,
        level=level,
        nr=len(field.r),
        nz=len(field.z),
        residual=field.residual,
        G_mS=field.current.real.item() * 1000,
        B_mS=field.current.imag.item() * 1000,
        heat_mW=field.heat.item() * 1000,
    )


def levels():
    for level in (1, 2, 3):
        for label, section, eps in [
            ("bare", BARE, 1.0),
            ("transparent", FLUSH, 1.0),
            ("flush", FLUSH, 2.3),
            ("lossy", FLUSH, LOSSY),
        ]:
            yield row(label, level, evaluate(section, eps, level))
    base = fem._rule(2)
    for label, rule in (
        ("corner", replace(base, corner=base.corner / 5)),
        ("degree", replace(base, degree=base.degree + 1)),
        ("absorber", replace(base, reach=1.4, pml=round(base.pml * 1.4))),
    ):
        yield row(label, 2, evaluate(FLUSH, LOSSY, 2, rule=rule))


def spot():
    """Check the direct inverse-permittivity assembly against earlier records."""
    from ..gap.study import LOSSY as collar
    from ..gap.study import RODS, WAVE

    for label, eps in (("transparent", 1), ("lossy", LOSSY)):
        yield row(label, 1, evaluate(FLUSH, eps, 1))
    epsilon = torch.tensor(collar, dtype=torch.complex128)
    yield row("collar", 1, fem.solve(RODS, WAVE, epsilon, 1, LIMIT))


def crossings():
    with (JACKET / "resonance.csv").open(newline="") as handle:
        for entry in csv.DictReader(handle):
            if float(entry["drive_mm"]) != 2:
                continue
            if entry["model"] == "bare spectral":
                yield "bare", BARE, 1.0, entry
            if entry["model"] == "finite FEM":
                stripped = float(entry["feed_stripped_mm"])
                short = float(entry["stripped_each_tip_mm"])
                if short in (0.0, 4.0):
                    label = "feed" if stripped else "tips" if short else "flush"
                    section = replace(FLUSH, start=stripped / 2000, end=FLUSH.end - short / 1000)
                    yield label, section, 2.3, entry


def roots():
    for label, section, eps, entry in crossings():
        reference = float(entry["length_over_lambda"])
        lo, hi = reference - 0.0002, reference + 0.0002
        left = evaluate(section, eps, 2, lo).current.imag.item()
        right = evaluate(section, eps, 2, hi).current.imag.item()
        if left * right >= 0:
            raise ValueError(f"No local crossing for {label}")
        ratio = lo - left * (hi - lo) / (right - left)
        for level in (2, 3):
            value = evaluate(section, eps, level, ratio)
            slope = (right - left) / (hi - lo)
            delta = -value.current.imag.item() / slope
            yield dict(
                **row(label, level, value),
                ratio=ratio,
                step_to_zero=delta,
                left_B_mS=left * 1000,
                right_B_mS=right * 1000,
            )


def gradients():
    # One direction changes both propagation and absorption.
    def result(method, gy, gh):
        return dict(method=method, dG_mS=1000 * gy.real, dB_mS=1000 * gy.imag, d_heat_mW=1000 * gh)

    for level in (2, 3):
        with torch.autograd.forward_ad.dual_level():
            live = torch.autograd.forward_ad.make_dual(
                torch.tensor(LOSSY, dtype=torch.complex128),
                torch.tensor(DIRECTION, dtype=torch.complex128),
            )
            field = evaluate(FLUSH, live, level)
            dy = torch.autograd.forward_ad.unpack_dual(field.current).tangent.item()
            dh = torch.autograd.forward_ad.unpack_dual(field.heat).tangent.item()
        yield result(f"forward_{level}", dy, dh)
    eps = torch.tensor(LOSSY, dtype=torch.complex128, requires_grad=True)
    field = evaluate(FLUSH, eps, 2)
    (dg,) = torch.autograd.grad(field.current.real, eps, retain_graph=True)
    (dh,) = torch.autograd.grad(field.heat, eps)
    # Y is holomorphic for fixed geometry, heat uses conjugated products.
    dy = dg.item().conjugate() * DIRECTION
    yield result("reverse", dy, (dh.item().conjugate() * DIRECTION).real)
    for step in (0.006, 0.003):
        plus = evaluate(FLUSH, LOSSY + step * DIRECTION, 2)
        minus = evaluate(FLUSH, LOSSY - step * DIRECTION, 2)
        dy = (plus.current - minus.current).item() / (2 * step)
        dh = (plus.heat - minus.heat).item() / (2 * step)
        yield result(f"central_{step}", dy, dh)


def save(folder, generate):
    with (folder / f"{generate.__name__}.csv").open("w", newline="") as handle:
        output = None
        for item in generate():
            if output is None:
                output = csv.DictWriter(handle, item.keys(), lineterminator="\n")
                output.writeheader()
            output.writerow(item)
            handle.flush()
            print(item, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    runs = {task.__name__: task for task in (levels, roots, gradients, spot)}
    parser.add_argument("part", choices=[*runs, "all"])
    args = parser.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    for name, task in runs.items():
        if args.part in (name, "all"):
            save(args.folder, task)
