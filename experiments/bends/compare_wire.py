"""Compare complex patterns across solvers and check flux on the rounded filaments."""

from concurrent.futures import ProcessPoolExecutor
import argparse
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import torch

from antsolve.kernels import Plan
from experiments.galerkin import flux, observe, run

from . import fields, wire
from .tables import save


def _solutions(mesh):
    plan = Plan(mesh.model())
    g = plan.geometry()
    solved = {key: run.solve(plan, g, key).currents["abc"] for key in ("center", "galerkin")}
    return plan, g, solved


@torch.no_grad()
def patterns(out):
    theta, phi, _ = fields.sphere(12)
    with np.load(out / "patterns.npz") as data:
        for name, ref_level in [("bend", 12), ("doublet", 4)]:
            ref = data[f"{name}_{ref_level}_2"]

            def row(kind, level, m, pattern):
                return dict(
                    case=name,
                    ref_level=ref_level,
                    ref_m=2,
                    model=kind,
                    level=level,
                    m=m,
                    **fields.compare_patterns(pattern, ref),
                )

            for label in data.files:
                case, level, m = label.split("_")
                if case == name:
                    yield row("sheet", int(level), int(m), data[label])
            for mesh in (
                wire.Mesh(name, 1),
                wire.Mesh(name, 4),
                wire.refined(name, 4),
                wire.refined(name, 8),
            ):
                _, g, currents = _solutions(mesh)
                for method, abc in currents.items():
                    pattern = observe.field(g, theta, phi, abc=abc).numpy()
                    yield row(f"{method}_{mesh.grade}", mesh.factor, "", pattern)


@torch.no_grad()
def boxes(mesh):
    """Exterior boxes cut the nominal radius around each axis. No interior disks."""
    torch.set_num_threads(1)
    plan, g, solved = _solutions(mesh)
    power = [observe.metrics(plan, g, abc=abc)["accepted_w"] for abc in solved.values()]
    rows = []
    for side in (True, False):
        for half in flux.HALVES:
            for qo, qf in ((16, 12), (20, 18)):
                grid = flux.box(plan.m, side, half, qo)
                flow = flux.outward(g, list(solved.values()), grid, qf) * 1e-6
                for method, accepted, p in zip(solved, power, flow, strict=True):
                    rows.append(
                        dict(
                            factor=mesh.factor,
                            grade=mesh.grade,
                            chords=mesh.chords,
                            lower=mesh.lower,
                            drive=mesh.drive,
                            segments=plan.n,
                            method=method,
                            region="upper" if side else "drive",
                            half_m=half,
                            face_order=qo,
                            source_order=qf,
                            accepted_w=accepted,
                            outward_w=p,
                            error_w=p - (0 if side else accepted),
                        )
                    )
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--only", choices=("patterns", "boxes"))
    args = p.parse_args()
    torch.set_num_threads(1)
    if args.only != "boxes":
        save(args.out, "patterns", list(patterns(args.out)))
    if args.only != "patterns":
        meshes = (
            wire.Mesh("doublet", 1),
            wire.Mesh("doublet", 1, grade="upper"),
            wire.refined("doublet", 4),
        )
        with ProcessPoolExecutor(max_workers=args.jobs, mp_context=get_context("spawn")) as pool:
            save(args.out, "wire_flux", [r for batch in pool.map(boxes, meshes) for r in batch])


if __name__ == "__main__":
    main()
