"""Match the logarithmic far field to independent electric and magnetic statics."""

from math import comb
import numpy as np


def potential(pair, materials, nmax=18):
    """Map two line charges to 2*pi*epsilon0 times potential.

    The axes are one unit apart and each angular origin faces the
    opposite wire. The exterior potential is -sum(Q)*log(r)+o(1).
    """
    a, b, e = np.array(pair.core), np.array(pair.outside), np.array(materials)
    n = np.arange(1, nmax + 1)
    tr = np.array([[comb(i + j - 1, i) for j in range(1, nmax + 1)] for i in range(1, nmax + 1)])
    u = b[:, None] ** n
    t = np.tanh(np.log(b / a)[:, None] * n)
    scatter = (t - e[:, None]) / (t + e[:, None])
    # A unit charge on the other wire produces b_i^n / n on circle i.
    mat = np.eye(2 * nmax, dtype=complex)
    rhs = np.zeros((2 * nmax, 2), complex)
    slices = (slice(0, nmax), slice(nmax, None))
    for i in range(2):
        j = 1 - i
        rhs[slices[i], j] = scatter[i] * u[i] / n
        mat[slices[i], slices[j]] = -(scatter[i] * u[i])[:, None] * tr * u[j]
    solution = np.linalg.solve(mat, rhs)
    result = np.diag(-np.log(b) + np.log(b / a) / e).astype(complex)
    for i in range(2):
        j = 1 - i
        result[i] += u[j] @ solution[slices[j]]
    if np.max(np.abs(result - result.T)) > 1e-12:
        raise ArithmeticError("nonreciprocal potential matrix")
    return result


def long_wave(pair, nmax=18):
    """Leading matched solution for the branch with opposite PEC currents."""
    electric = potential(pair, pair.materials, nmax)
    magnetic = potential(pair, (1.0, 1.0), nmax)
    diff = np.array([1.0, -1.0])
    transverse = np.sqrt((diff @ magnetic @ diff) / (diff @ electric @ diff))
    p = transverse
    for _ in range(30):
        # Scalar expansion of K0 at small transverse argument. Both
        # potentials gain this constant times the net source strength.
        common = np.log(2 / (pair.frequency * np.sqrt(p * p - 1))) - np.euler_gamma
        values, vectors = np.linalg.eig(np.linalg.solve(electric + common, magnetic + common))
        j = np.argmax(values.real)
        new = np.sqrt(values[j])
        if abs(new - p) < 1e-13:
            return transverse, new, vectors[1, j] / vectors[0, j]
        p = new
    raise ArithmeticError("long-wave iteration failed")
