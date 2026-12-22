"""Independent forward checks. Reconstruct the frozen designs without the new API."""

import csv
from dataclasses import dataclass
import hashlib
from pathlib import Path
import sys

import numpy as np

from antsolve import Model, Wire
from antsolve.kernels import Plan
from compatibility.validation.mesh.evaluate import far

EVIDENCE = Path(__file__).parent / "evidence"
TRAINING_SHA = "a92c4079081078d57161e838580d3950de53255d743a0752d5c0e7b6f346c604"
VARIABLES = {
    "dipole": ("length",),
    "yagi": ("reflector", "director", "spacing"),
    "doublet": ("arm", "guide_x"),
}
MESHES = ((1, 1), (2, 1), (4, 1), (2, 2), (4, 4))


@dataclass(frozen=True)
class Trial:
    step: int
    values: tuple[float, ...]
    training_score: float
    selected: bool


def training():
    data = (EVIDENCE / "training.csv").read_bytes()
    if hashlib.sha256(data).hexdigest() != TRAINING_SHA:
        raise ValueError("Use the frozen training set from commit 099c63a")
    rows = list(csv.DictReader(data.decode("ascii").splitlines()))
    for name, variables in VARIABLES.items():
        path = [
            Trial(
                int(r["step"]),
                tuple(float(r[v]) for v in variables),
                float(r["score"]),
                r["selected"] == "1",
            )
            for r in rows
            if r["problem"] == name
        ]
        if [t.step for t in path] != list(range(31)) or [t for t in path if t.selected] != [
            max(path, key=lambda t: t.training_score)
        ]:
            raise ValueError(f"inconsistent trajectory for {name}")
        yield name, path


def frequencies(name):
    return (7.1, 14.2, 28.4) if name == "doublet" else (299.792458,)


def rebuild(name, x, k, parts, mhz):
    """Lay out the physical coordinates again with a different ordering of spans."""
    wires = []

    def add(n, a, b):
        tag = len(wires) + 1
        wires.append(Wire(tag, n, tuple(a), tuple(b), 0.001))
        return tag

    if name == "doublet":
        arm, guide = x
        # Arms first, then both lower runs, then both diagonals.
        for sign in (-1, 1):
            y = sign * 0.05
            add(10 * k, (0.0, y, 15.0), (sign * arm, y, 15.0))
        for y in (-0.05, 0.05):
            add(9 * k, (3.0, y, 2.0), (guide, y, 11.0))
        for y in (-0.05, 0.05):
            add(5 * k, (guide, y, 11.0), (0.0, y, 15.0))
        tag = add(parts, (3.0, -0.05, 2.0), (3.0, 0.05, 2.0))
        options = dict(ground=0, soil=(13.0, 0.005))
    else:
        if name == "yagi":
            reflector, director, axis = x
            add(21 * k, (0.0, 0.0, -0.5 * reflector), (0.0, 0.0, 0.5 * reflector))
            length = 0.49
            edge = 0.49 / 42
        elif name == "dipole":
            (length,) = x
            axis = 0.0
            edge = 0.50 / 42
        else:
            raise KeyError(name)
        add(10 * k, (axis, 0.0, -0.5 * length), (axis, 0.0, -edge))
        tag = add(parts, (axis, 0.0, -edge), (axis, 0.0, edge))
        add(10 * k, (axis, 0.0, edge), (axis, 0.0, 0.5 * length))
        if name == "yagi":
            add(21 * k, (2 * axis, 0.0, -0.5 * director), (2 * axis, 0.0, 0.5 * director))
        options = {}
    return Model(
        tuple(wires),
        tuple((tag, j + 1, 1.0 / parts + 0j) for j in range(parts)),
        mhz,
        ge=0,
        **options,
    )


def readout(name, model, *, balance):
    plan = Plan(model)
    g = plan.geometry()
    abc = plan.solve(g)[-1]
    currents = (abc[0] + abc[2])[plan.feeds].numpy()
    # Unit total voltage. Sum the individual terminal powers independently.
    accepted = sum(
        0.5 * (current.conjugate() * v).real
        for current, (_, _, v) in zip(currents, model.sources, strict=True)
    )
    z = 1 / currents.mean()
    if not (accepted > 0 and np.isfinite(z)):
        raise ArithmeticError("invalid historical port")
    if name == "dipole":
        metric = -abs((z - 50) / (z + 50)) ** 2
    else:
        theta, phi = (75.0, 60.0) if name == "doublet" else (90.0, 0.0)
        et, ep = plan.field(g, abc, *np.deg2rad([theta, phi]))
        intensity = (abs(et.item()) ** 2 + abs(ep.item()) ** 2) / (2 * plan.profile.eta)
        metric = 4 * np.pi * intensity / accepted
    ratio = None
    if balance and model.ground == -1:
        ratio = far(plan, g, abc, 24)[1] / accepted
    if not np.isfinite(metric) or (ratio is not None and not np.isfinite(ratio)):
        raise ArithmeticError("nonfinite observation")
    return metric, z.real, z.imag, accepted, ratio


def evaluate(name, x, k, parts, *, balance=False):
    rows = []
    for mhz in frequencies(name):
        model = rebuild(name, x, k, parts, mhz)
        rows.append((mhz, model.n, *readout(name, model, balance=balance)))
    return sum(row[2] for row in rows) / len(rows), rows


def main():
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        (
            "problem step factor drive_parts selected score MHz segments metric R_ohm X_ohm "
            "accepted_W far_over_input"
        ).split()
    )
    for name, path in training():
        for k, parts in MESHES:
            for t in path:
                score, rows = evaluate(name, t.values, k, parts, balance=True)
                if k == 1 and not np.isclose(score, t.training_score, rtol=1e-7, atol=1e-10):
                    raise ValueError(f"training replay mismatch at {name} step {t.step}")
                for row in rows:
                    values = [score, *row]
                    out.writerow(
                        [
                            name,
                            t.step,
                            k,
                            parts,
                            int(t.selected),
                            *("" if v is None else f"{v:.13g}" for v in values),
                        ]
                    )
            print(f"Rebuilt {name} {k=}, {parts=}", file=sys.stderr)


if __name__ == "__main__":
    main()
