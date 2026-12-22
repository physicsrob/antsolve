"""Run the three rod experiments. Report admittance for sleeves, image Z for York."""

import argparse
from functools import partial
from pathlib import Path

from ..paired.native import emit, rows
from .engines import C, HERE, LAB, WIRES, Deck, cover, impedance, vertical, zero

OSU = 8 * 0.0254
WIRE = OSU / 640
SLEEVE = 5.84 * WIRE


def rod(half, radius, mid, sides, center, jacket=None, all_tags=False):
    """Three collinear sections. Only the middle segment of the center is driven."""
    if center % 2 != 1:
        raise ValueError("feed must be centered")
    counts = (sides, center, sides)
    ends = (-half, -mid, mid, half)
    top = center // 2 + 1
    return Deck(
        tuple(
            vertical(i, n, ends[i - 1], ends[i], radius)
            for i, n in enumerate(counts, 1)
        ),
        2,
        top,
        sides + top,
        tuple(
            cover(i, n, *jacket)
            for i, n in enumerate(counts, 1)
            if jacket and (all_tags or i != 2)
        ),
    )


def ohio(sides=24, eps=2.3):
    return rod(OSU / 2, WIRE, 0.001, sides, 1, (eps, SLEEVE), True)


def belgrade(coated, sides=10):
    jacket = (2.1, 0.005) if coated else None
    return rod(0.1262, 0.003, 0.0261, sides, 5, jacket)


def york(height):
    # Odd count with segment length close to 3 radii. Use the full image.
    n = 2 * round(height / 0.009525 - 0.5) + 1
    return Deck(
        (vertical(1, n, -height, height, 0.003175),), 1, n // 2 + 1, n // 2 + 1
    ), n


def axial(mhz, length, radius, width, level, *, jacket=None, pin=None):
    import torch
    from antsolve import DefaultSolver
    from antsolve.solvers.axial import AirGap, VoltageSpan

    feed = VoltageSpan(width) if pin is None else AirGap(width, pin)
    with torch.no_grad():
        answer = DefaultSolver().solve_dipole(
            frequency_hz=mhz * 1e6,
            length=length,
            radius=radius,
            feed=feed,
            jacket=jacket,
            level=level,
        )
    return complex(answer.impedance.item()), float(answer.relative_residual)


def sleeve(paths, solver, case, mhz, level):
    if solver == "default":
        from antsolve.solvers.axial import Jacket

        jacket = Jacket(0.005, 2.1, 0.0261, 0.1262) if case == "coated" else None
        z, residual = axial(mhz, 0.2524, 0.003, 0.01044, level, jacket=jacket)
    else:
        deck = belgrade(case == "coated", 10 if level == 1 else 15)
        z, residual = impedance(paths, deck, solver, mhz), ""
    return 2000 / z, residual  # measured monopole, half the impedance of the image


def record(case, solver, level, mhz, y, residual="", *, x="", role="sample"):
    return dict(
        case=case,
        solver=solver,
        level=level,
        role=role,
        x=x,
        MHz=mhz,
        real=y.real,
        imag=y.imag,
        residual=residual,
    )


def dipole_samples(paths, solver, level):
    deck = ohio(24 if level == 1 else 50)

    def admittance(mhz):
        return 1000 / impedance(paths, deck, solver, mhz)

    for dot in rows(LAB / "eight/ordinates.csv"):
        x = float(dot["x"])
        mhz = C * x / OSU
        yield record("dipole", solver, level, mhz, admittance(mhz), x=x)
    mhz = zero(lambda f: admittance(f).imag, 550, 750)
    yield record(
        "dipole", solver, level, mhz, admittance(mhz), x=mhz * OSU / C, role="zero"
    )


def belgrade_samples(paths, solver, level):
    for case in ("bare", "coated"):
        solve = partial(sleeve, paths, solver, case, level=level)
        for item in rows(LAB / "belgrade/readings.csv"):
            if item["condition"] != case or item["quality"] != "clear":
                continue
            mhz = float(item["f_MHz"])
            y, residual = solve(mhz)
            yield record(case, solver, level, mhz, y, residual)
        mhz = zero(lambda f: solve(f)[0].imag, 445, 600)
        y, residual = solve(mhz)
        yield record(case, solver, level, mhz, y, residual, role="zero")


def york_samples(paths, solver, level):
    for item in rows(HERE.parent / "york/table.csv"):
        height, mhz = float(item["height_mm"]) * 0.001, float(item["MHz"])
        deck, n = york(height)
        if solver == "default":
            z, residual = axial(mhz, 2 * height, 0.003175, 2 * height / n, level)
        else:
            z, residual = impedance(paths, deck, solver, mhz), ""
        yield record("york", solver, level, mhz, z, residual, x=item["height_mm"])


def generate(paths):
    if not paths:
        import torch

        torch.set_num_threads(1)
    for solver in WIRES if paths else ("default",):
        for level in (1, 2):
            if solver != "default":  # existing axial calculations in lab/eight
                yield from dipole_samples(paths, solver, level)
            yield from belgrade_samples(paths, solver, level)
            if level == 1 or solver == "default":
                yield from york_samples(paths, solver, level)


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", nargs=2, type=Path, metavar=("BUILD", "ONEC"))
    return parser.parse_args().native


if __name__ == "__main__":
    emit(generate(arguments()))
