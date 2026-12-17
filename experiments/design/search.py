"""Run the fixed-budget design searches and print every training point as CSV."""

import csv
import sys
from typing import NamedTuple

import torch

UPDATES = 30


class Trial(NamedTuple):
    x: tuple[float, ...]
    score: float


def search(evaluate, start, lower, upper):
    """Maximize a scalar score in a box, keeping the earliest best step."""
    box = torch.tensor((start, lower, upper), dtype=torch.float64, device="cpu")
    center, lo, hi = box
    if not torch.isfinite(box).all() or not ((lo <= center) & (center <= hi) & (lo < hi)).all():
        raise ValueError("Expected a finite start inside nondegenerate bounds")

    scale = (hi - lo) / 2
    floor, ceiling = (lo - center) / scale, (hi - center) / scale
    q = torch.zeros_like(center, requires_grad=True)
    optimizer = torch.optim.Adam([q], lr=0.08, betas=(0.9, 0.999), eps=1e-8, maximize=True)

    trials = []
    for step in range(UPDATES + 1):
        x = center + scale * q
        # Undo roundoff at a projected endpoint without masking its derivative.
        with torch.no_grad():
            x.clamp_(lo, hi)
        score = evaluate(x)
        if score.ndim != 0 or not score.is_floating_point():
            raise ValueError(f"Expected a real scalar score at step {step}")
        if not torch.isfinite(score):
            raise FloatingPointError(f"Nonfinite score at step {step}")
        trials.append(Trial(tuple(x.tolist()), score.item()))
        if step == UPDATES:
            break

        optimizer.zero_grad()
        score.backward()
        if not torch.isfinite(q.grad).all():
            raise FloatingPointError(f"Nonfinite gradient at step {step}")
        optimizer.step()
        with torch.no_grad():
            q.clamp_(floor, ceiling)

    best = max(range(len(trials)), key=lambda i: trials[i].score)
    return trials, best


def write_training(problems, stream):
    variables = dict.fromkeys(v for p in problems for v in p.variables)
    fields = ["problem", "step", "score", "feasible", "selected", *variables]
    writer = csv.DictWriter(stream, fields, lineterminator="\n")
    writer.writeheader()
    for p in problems:
        mesh = p.mesh()
        trials, best = search(lambda x: p.evaluate(x, mesh)[0], p.start, p.lower, p.upper)
        # Undefined evaluations raise. Every returned trial is feasible.
        for step, trial in enumerate(trials):
            writer.writerow(
                dict(
                    problem=p.name,
                    step=step,
                    score=trial.score,
                    feasible=1,
                    selected=int(step == best),
                    **dict(zip(p.variables, trial.x, strict=True)),
                )
            )


if __name__ == "__main__":
    from .problems import PROBLEMS

    torch.set_num_threads(1)
    write_training(PROBLEMS, sys.stdout)
