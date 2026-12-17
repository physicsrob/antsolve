"""Static-environment elimination. The two coupling blocks need not be transposes."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import lu_factor, lu_solve


@dataclass
class Environment:
    factors: tuple

    @classmethod
    def factor(cls, block):
        return cls(lu_factor(block, check_finite=True))

    def solve(self, ea, ae, aa, rhs):
        m = len(ea)
        if len(rhs) != m + len(aa):
            raise ValueError("Inconsistent system dimensions")
        # For an antenna-only excitation, the full incident field on the
        # environment is zero. An external field needs one extra backsolve.
        driven = np.any(rhs[:m])
        forcing = rhs[m:]
        if driven:
            env = lu_solve(self.factors, rhs[:m], check_finite=False)
            forcing = forcing - ae @ env
        response = lu_solve(self.factors, ea, check_finite=False)
        effective = aa - ae @ response
        antenna = lu_solve(lu_factor(effective, check_finite=False), forcing, check_finite=False)
        induced = -(response @ antenna)
        if driven:
            induced += env
        return np.concatenate((induced, antenna))


def full_solve(matrix, rhs):
    return lu_solve(lu_factor(matrix, check_finite=False), rhs, check_finite=False)
