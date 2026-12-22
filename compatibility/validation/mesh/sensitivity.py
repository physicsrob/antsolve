"""How much does the engineering comparison depend on the chosen reference drive?"""

import csv
from itertools import groupby
import sys

import numpy as np

from antsolve.kernels import Plan

from .drive import work
from .evaluate import far, sphere
from .replay import controls


def response(model):
    plan = Plan(model)
    g = plan.geometry()
    abc = plan.solve(g)[-1]
    z, _, _ = work(plan, g, abc)
    field, _ = far(plan, g, abc, 24)
    return z, field


def distances(test, target):
    """Measure the unscaled field and the residual after fitting one complex scalar."""
    z, field = test
    z_ref, ref = target
    weights = sphere(24)[2][:, None]

    def dot(a, b):
        return np.vdot(a, weights * b)

    def norm(a):
        return np.sqrt(dot(a, a).real)

    scale = dot(field, ref) / dot(field, field)
    return (abs(z - z_ref), norm(field - ref) / norm(ref), norm(scale * field - ref) / norm(ref))


def main():
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("case variant reference dZ_ohm dE_relative dShape_relative".split())
    for name, items in groupby(controls(), key=lambda x: x[0]):
        responses = {
            label: response(m)
            for _, label, m in items
            if label not in ("single-2", "distributed-2", "narrow-3")
        }
        for label, value in responses.items():
            if label != "single-1" and not label.startswith("split-"):
                continue
            for ref in ("single-3", "single-4", "distributed-3", "distributed-4"):
                result = distances(value, responses[ref])
                if not np.isfinite(result).all():
                    raise ValueError((name, label, ref))
                out.writerow([name, label, ref, *(f"{x:.12g}" for x in result)])


if __name__ == "__main__":
    main()
