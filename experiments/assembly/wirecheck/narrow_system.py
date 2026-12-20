"""Eliminate the passive cylinder one azimuthal order at a time."""

from dataclasses import replace

import numpy as np
from scipy.linalg.blas import zgemm

from .mast import RHO
from .system import Factor, measure
from .tables import columns


def blocks(rod, rule):
    """Small support self blocks shared by the sine and cosine phases."""
    moments = rod._moments(rule)
    for m in range(rod.angular + 1):
        axial, charge, hoop = moments[:, m]
        n = rod.axial
        z = np.zeros((2 * n + 1,) * 2, complex)
        if m == 0:
            z[:n, :n] = (axial - charge)[1:, 1:]
            z[n:, n:] = hoop
        else:
            w = hoop * (RHO / m) ** 2
            z[:n, :n] = (axial + w)[1:, 1:]
            z[n:, n:] = w - charge
            z[:n, n:] = -w[1:, :]
            z[n:, :n] = -w[:, 1:]
        if not np.all(np.isfinite(z)):
            raise ArithmeticError("overflow in spectral support operator")
        yield z


class Support:
    def __init__(self, full, rule, axial=None):
        self.rod = replace(full, axial=full.axial if axial is None else axial)
        self.operators = list(blocks(self.rod, rule))
        self.factors = [Factor(z) for z in self.operators]
        u, v = full.split(np.arange(full.size))
        n = self.rod.axial
        self.rows = np.column_stack((u[:, :n], v[:, : n + 1]))

    def corrections(self, x, orders):
        """Exactly accumulate X^T B^{-1} X and retain prescribed angular cuts."""
        size = x.shape[1]
        total = np.zeros((size, size), complex, order="F")
        for m in range(max(orders) + 1):
            for j in [0] if m == 0 else [2 * m - 1, 2 * m]:
                rows = self.rows[j]
                a = np.asfortranarray(x[rows])
                b = np.asfortranarray(self.factors[m].solve(a))
                total = zgemm(1, a, b, trans_a=1, beta=1, c=total, overwrite_c=1)
            if m in orders:
                yield m, total

    def response(self, feed, angular, correction, cross, gap, *, high=True):
        x, dx = cross
        rod = replace(self.rod, angular=angular)
        ir = np.arange(rod.size)
        u, v = rod.split(ir)
        storage = np.column_stack((u, v))
        cut = len(feed.cols) != x.shape[1]
        matrix = correction[np.ix_(feed.cols, feed.cols)] if cut else correction
        j = Factor(feed.a - matrix).solve(feed.b)
        jj = np.zeros(x.shape[1], complex)
        jj[feed.cols] = j
        j0 = jj.copy()
        j0[feed.cols] = feed.j0

        # Scatter only to the selected modes of the original operator.
        c = np.zeros(x.shape[0], complex)
        reduced = np.empty(rod.size, complex)
        y = x @ jj
        residual = 0.0
        for phase in range(rod.width):
            m = (phase + 1) // 2
            rows = self.rows[phase]
            b = y[rows]
            col = self.factors[m].solve(-b)
            c[rows] = col
            reduced[storage[phase]] = col
            residual += np.linalg.norm(self.operators[m] @ col + b) ** 2
        residual = np.sqrt(
            residual + np.linalg.norm(feed.a @ j + (x.T @ c)[feed.cols] - feed.b) ** 2
        )
        residual /= np.linalg.norm(feed.b)
        port = feed.currents(j)
        z, z0 = port.z, feed.z0
        delta = z - z0
        reaction = z * z0 * (c @ (x @ j0))
        slope = 2 * z**2 * (c @ (dx @ jj))
        dr = (slope * delta.conjugate()).real / (abs(z0) * abs(delta))
        extra = rod.elements(reduced, gap, extra=16 if high else 10)
        return dict(
            **measure(port, residual, extra=extra, high=high),
            **columns(Z0=z0, delta=delta, slope=slope),
            reaction_error=abs(delta - reaction),
            R=abs(delta / z0),
            dR=dr,
        )
