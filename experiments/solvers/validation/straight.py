"""Evaluate the installed methods against the single and paired cylinder references."""

from experiments.galerkin import compare, meshes
from experiments.integration.study import LineControl
from antsolve import NEC2

from .controls import solve, write


def samples():
    for hz in meshes.FREQUENCIES:
        for n, p in ((24, 3), (37, 3), (64, 6), (128, 12)):
            yield meshes.dipole(n, p, hz=hz)
        for move in ("drive", "tip"):
            yield meshes.dipole(hz=hz, move=move)
    for sample in meshes.graded():
        if sample.case == "pair" and sample.move == "uniform":
            yield sample


def rows():
    refs = compare.references()
    for sample in samples():
        family = "pair" if sample.case == "pair" else "single"
        reference = refs[family, sample.frequency_hz]
        for solver in (NEC2(), LineControl()):
            key = compare.Key(*sample.key, solver.name)
            g, _, read = solve(solver, sample)
            errors = compare.deviations(key, read, reference)
            yield {
                **key._asdict(),
                "segments": len(g.length),
                "native_i_real_a": read["native_i_real_a"],
                "native_i_imag_a": read["native_i_imag_a"],
                "r_ohm": read["r_ohm"],
                "x_ohm": read["x_ohm"],
                "reference_r_ohm": float(reference["r_ohm"]),
                "reference_x_ohm": float(reference["x_ohm"]),
                "accepted_w": read["accepted_w"],
                "radiated_w": read["radiated_w"],
                "angular_change_w": read["radiated12_w"] - read["radiated_w"],
                **errors,
            }


if __name__ == "__main__":
    write(rows())
