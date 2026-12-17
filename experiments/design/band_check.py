"""Follow-up on the frozen doublet. No additional optimizer evaluations."""

import sys

import torch

from .problems import PROBLEMS
from .rebuild import MESHES, training
from .station import report, sweep


def main():
    (p,) = (p for p in PROBLEMS if p.name == "doublet")
    path = dict(training())[p.name]
    (chosen,) = (t for t in path if t.selected)
    out = None
    for k, parts in MESHES:
        mesh = p.mesh(k, parts)
        for trial in (path[0], chosen):
            table = sweep(*p.layout(*trial.values), mesh=mesh)
            out = report(out, table, factor=k, drive_parts=parts, step=trial.step)
            print(f"Swept {k=}, {parts=}, step={trial.step}", file=sys.stderr)


if __name__ == "__main__":
    torch.set_num_threads(1)
    main()
