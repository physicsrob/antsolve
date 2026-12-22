"""Fixed-feed and equal-cut controls on two experiments with Sommerfeld ground."""

from argparse import ArgumentParser
from pathlib import Path

from .native import HERE, emit, rows, run, verify
from .wires import impedance, soil, vertical


def cases(mesh):
    for height in (6, 12, 48):
        yield "vertical", str(height), vertical(height, mesh), (1, 1, 1)
    for row in rows(HERE.parent / "liquid/measurements.csv"):
        deck = soil(
            row,
            float(row["axis_to_liquid_mm"]) / 1000,
            0.002,
            float(row["length_mm"]) / 2000,
            0.0018,
            12,
            mesh=mesh,
        )
        yield "liquid", row["MHz"] + "-" + row["liquid"], deck, (2, 13, 1)


def compare(build, mesh, case=None):
    if build:
        verify(build)
    else:
        import torch
        from antsolve import DefaultSolver

        torch.set_num_threads(1)
        torch.set_grad_enabled(False)
        default = DefaultSolver()
    for medium, name, deck, port in cases(mesh):
        if case and name != case:
            continue
        if build:
            result = {}
            if mesh != "original":
                result["dx"] = impedance(run(build, [deck]), [port])
            with_ek = deck.replace("\nEX ", "\nEK 0\nEX ")
            result["ek"] = impedance(run(build, [with_ek]), [port])
        else:
            (z,) = default.simulate(deck).results[0].impedances
            result = {"default": z}
        for solver, value in result.items():
            yield dict(
                medium=medium,
                case=name,
                mesh=mesh,
                solver=solver,
                R_ohm=value.real,
                X_ohm=value.imag,
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--build", type=Path, help="Fortran build directory")
    group.add_argument("--default", action="store_true")
    parser.add_argument(
        "--mesh", choices=("original", "graded", "equal"), required=True
    )
    parser.add_argument("--case", choices=[name for _, name, *_ in cases("original")])
    args = parser.parse_args()
    if args.default and args.mesh == "original":
        parser.error("use the stored Antsolve baseline for the original mesh")
    emit(compare(args.build, args.mesh, args.case))
