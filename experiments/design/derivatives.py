"""Cross-check fixed-mesh derivatives with two direct-model finite differences."""

import csv
import math
import sys

import torch

from .problems import PROBLEMS
from .rebuild import MESHES, VARIABLES, evaluate, training


def finite_differences(name, point, i, step, k, parts):
    def score(delta):
        values = list(point)
        values[i] += delta
        return evaluate(name, values, k, parts)[0]

    return (score(step) - score(-step)) / (2 * step)


def measurements():
    tasks = {p.name: p for p in PROBLEMS}
    for name, path in training():
        p = tasks[name]
        if p.variables != VARIABLES[name]:
            raise ValueError("coordinate order changed")
        first = path[1]
        (winner,) = (r for r in path if r.selected)
        for k, parts in MESHES:
            mesh = p.mesh(k, parts)
            for t in (path[0], winner):
                x = torch.tensor(t.values, device="cpu", dtype=torch.float64, requires_grad=True)
                score, _ = p.evaluate(x, mesh)
                (grad,) = torch.autograd.grad(score, x)
                direct = evaluate(name, t.values, k, parts)[0]
                if not math.isclose(score.item(), direct, rel_tol=1e-7, abs_tol=1e-10):
                    raise ValueError(f"objective mismatch for {p.name} at step {t.step}")
                for i, var in enumerate(p.variables):
                    h = (p.upper[i] - p.lower[i]) * 1e-4
                    a = finite_differences(name, t.values, i, h, k, parts)
                    b = finite_differences(name, t.values, i, h / 2, k, parts)
                    slope = grad[i].item()
                    if not all(map(math.isfinite, (slope, a, b))):
                        raise ArithmeticError("nonfinite slope")
                    yield dict(
                        problem=name,
                        step=t.step,
                        factor=k,
                        drive_parts=parts,
                        variable=var,
                        score=score.item(),
                        autograd_per_m=slope,
                        h_m=h,
                        fd_h_per_m=a,
                        fd_half_per_m=b,
                        first_move_term=(
                            slope * (first.values[i] - p.start[i]) if t.step == 0 else ""
                        ),
                    )
        print(f"Checked {name}", file=sys.stderr)


def main():
    out = None
    for row in measurements():
        if out is None:
            out = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            out.writeheader()
        out.writerow({k: f"{v:.13g}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
