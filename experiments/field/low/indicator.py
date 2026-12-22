"""Can the uncorrected air solve flag sensitivity to its static loop defect?"""

import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.linalg import eigvalsh, lu_factor, lu_solve

from antsolve.solvers.joint import solid
from ..wall import control, study
from .projection import correction
from .study import COUNTS, FREQUENCIES


def cases(order, frequencies):
    body = study.wall(COUNTS, "uniform")
    n = body.n
    v, delta, _ = correction(body, [(frequencies[0] * control.K_PER_HZ, 1)], order)
    x = v[:, 1:]
    defect = 2 * (x.T @ delta @ x)
    sign = np.repeat([1.0, -1.0], n)
    for hz in frequencies:
        k = hz * control.K_PER_HZ
        b = study.incident(body, k, 14)[:, 0]
        a = solid.matrix(body, k, 1, order=order)
        fac = lu_factor(a)
        u = lu_solve(fac, b)
        # E is the signed change to A. The first-order reaction shift
        # needs no extra solve by reciprocity. The current shift needs one.
        eu = 2 * np.r_[-delta @ u[n:], delta @ u[:n]]
        du = -lu_solve(fac, eu)
        d_reaction = u @ (sign * eu)
        assert abs(d_reaction + b @ (sign * du)) < 1e-12
        # In electrically small air, the two loop reactance blocks are
        # the same positive definite matrix. This diagnostic uses that
        # metric only where it exists.
        reactance = x.T @ a[:n, :n].imag @ x
        largest = abs(eigvalsh(defect, reactance)).max()
        yield dict(
            order=order,
            hz=hz,
            indicator=largest,
            extra_residual=norm(eu) / norm(b),
            predicted_current=norm(du) / norm(u),
            predicted_reaction=[d_reaction.real, d_reaction.imag],
        )


if __name__ == "__main__":
    entries = [*cases(8, FREQUENCIES[-1:]), *cases(12, FREQUENCIES)]
    record = json.dumps(entries, indent=2, allow_nan=False)
    print(record)
    Path(__file__).with_name("indicator.json").write_text(record + "\n")
