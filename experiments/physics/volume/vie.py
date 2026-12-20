"""A free-space dielectric volume integral equation on a uniform grid in SI.

Peak phasors use exp(+j omega t). The source is the contrast chi times the
total electric field. The operator returns the average scattered electric
field in every cell, including its own distributional depolarization term.
"""

from dataclasses import dataclass
from functools import cached_property, lru_cache
from itertools import combinations_with_replacement, product

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.sparse.linalg import LinearOperator, gmres


@lru_cache(maxsize=24)
def _rule(order, ndim, singular):
    """Nodes on [0,1]^d, with a Duffy map for an origin singularity."""
    t, w = np.polynomial.legendre.leggauss(order)
    coords = np.stack(np.meshgrid(*[(1 + t) / 2] * ndim, indexing="ij"), -1)
    weight = np.prod(np.meshgrid(*[w / 2] * ndim, indexing="ij"), axis=0).ravel()
    coords = coords.reshape(-1, ndim)
    if not singular:
        return coords, weight
    # Decompose the orthant into pyramids by the largest coordinate.
    r = coords[:, 0]
    points = np.column_stack((r, r[:, None] * coords[:, 1:]))
    return (
        np.concatenate([np.roll(points, i, axis=1) for i in range(ndim)]),
        np.tile(weight * r ** (ndim - 1), ndim),
    )


def _moments(d, q, order, fixed=None):
    """Integrals of exp(-j q r)/r over signed halves of the overlap tent.

    d is a batch of integer cell displacements in the nonnegative octant.
    For the pure second derivative, fix one coordinate at a knot of the tent.
    For mixed derivatives replace two tents by their (signed) derivatives.
    """
    axes = [i for i in range(3) if i != fixed]
    dim = len(axes)
    accum = np.zeros((len(d), 4 if dim == 3 else 1), complex)
    for signs in product((-1, 1), repeat=dim):
        s = np.array(signs)
        # A zero can occur only at the end of the integration domain.
        hit = ((d[:, axes] == 0) | (d[:, axes] == -s)).all(axis=1)
        if fixed is not None:
            hit &= d[:, fixed] == 0
        for singular in (False, True):
            pick = np.flatnonzero(hit == singular)
            if not len(pick):
                continue
            u, w = _rule(order, dim, singular)
            for block in np.array_split(pick, 1 + len(pick) * len(u) // 100000):
                x = d[block][:, None, axes]
                v = np.where(x != 0, 1 - u, u) if singular else u
                r2 = ((x + s * v) ** 2).sum(-1)
                if fixed is not None:
                    r2 += d[block, fixed, None] ** 2
                r = np.sqrt(r2)
                potential = np.exp(-1j * q * r) * w / r
                accum[block, 0] += (potential * (1 - v).prod(-1)).sum(-1)
                if dim == 3:
                    # yz, zx, xy derivatives. Only the complementary tent survives.
                    moment = (
                        np.einsum("bn,bni->bi", potential, 1 - v) if singular else potential @ (1 - v)
                    )
                    accum[block, 1:] += moment * (s * s.prod())
    return accum / (4 * np.pi)


def _dyads(offsets, q, order):
    """Weak dyadic interaction in cell units, q = k h."""
    x = _moments(offsets, q, order)
    values = np.zeros((len(x), 3, 3), complex)
    for i in range(3):
        j, l = (i + 1) % 3, (i + 2) % 3
        values[:, j, l] = values[:, l, j] = x[:, 1 + i]
        values[:, i, i] = q * q * x[:, 0]
        # d² max(0, 1-|x|) / dx² = delta(x+1) - 2 delta(x) + delta(x-1).
        for knot, factor in [(-1, 1), (0, -2), (1, 1)]:
            shifted = offsets.copy()
            shifted[:, i] = np.abs(shifted[:, i] + knot)
            values[:, i, i] += factor * _moments(shifted, q, order, fixed=i)[:, 0]
    return values


@dataclass(frozen=True)
class Cube:
    """n cubical cells per axis. Points are relative to the body's center."""

    n: int
    side: float
    k: float
    eta: float = 376.73
    order: int = 8

    def __post_init__(self):
        if self.n < 1 or self.side <= 0 or self.order < 2 or self.eta <= 0 or self.k < 0:
            raise ValueError("expected positive size, impedance, order >= 2, k >= 0")

    @property
    def h(self):
        return self.side / self.n

    @property
    def dv(self):
        return self.h**3

    @cached_property
    def _index(self):
        return np.indices((self.n,) * 3).reshape(3, -1).T

    @cached_property
    def points(self):
        return self.h * (self._index - (self.n - 1) / 2)

    @cached_property
    def _table(self):
        # Compute only the 1/48 wedge. Copy by axis permutations, then
        # reflections. Each reflected component contributes one sign.
        n = self.n
        offsets = np.array(list(combinations_with_replacement(range(n), 3)))
        wedge = _dyads(offsets, self.k * self.h, self.order)
        idx = np.empty((n, n, n), int)
        idx[tuple(offsets.T)] = np.arange(len(offsets))
        address = np.arange(2 * n)
        address[n:] -= 2 * n
        address[n] = 0  # unused plane in the zero-padded convolution
        d = np.stack(np.meshgrid(address, address, address, indexing="ij"), -1).reshape(-1, 3)
        absolute = np.abs(d)
        positions = idx[tuple(np.sort(absolute).T)]
        perm = absolute.argsort(axis=1).argsort(axis=1)
        values = wedge[positions[:, None, None], perm[:, :, None], perm[:, None, :]]
        sign = np.where(d >= 0, 1, -1)
        values *= sign[:, :, None] * sign[:, None, :]
        return values.reshape((2 * n,) * 3 + (3, 3))

    def green(self):
        """Dense G for E = E_inc + G @ (chi E), flattened in cell,x/y/z order."""
        if self.n > 10:
            raise ValueError("for n > 10 use apply() or solve(..., method='fft')")
        d = self._index[:, None, :] - self._index[None, :, :]
        blocks = self._table[tuple(np.moveaxis(d, -1, 0))]
        return blocks.transpose(0, 2, 1, 3).reshape((3 * self.n**3,) * 2)

    @cached_property
    def _spectrum(self):
        return fftn(self._table, axes=(0, 1, 2))

    def apply(self, field):
        """Matrix-free G applied to a single vector of shape (N,3) or (3N,)."""
        a = np.asarray(field)
        n = self.n
        spectral = fftn(a.reshape(n, n, n, 3), s=(2 * n,) * 3, axes=(0, 1, 2))
        product = np.einsum("...ij,...j->...i", self._spectrum, spectral)
        return ifftn(product, axes=(0, 1, 2))[:n, :n, :n].reshape(a.shape)

    def solve(self, incident, chi, *, method="auto", rtol=1e-11):
        """Return (J * dv in A m, total E in V/m) for voxel-mean incident E.

        Arrays have shape (N,3) or (N,3,R) for R excitations. Scalar or
        cellwise chi is relative permittivity minus one, including -j sigma eta/k.
        Cellwise (N,3,3) contrast tensors are also accepted.
        """
        inc = np.asarray(incident, complex)
        size = self.n**3
        if inc.ndim not in (2, 3) or inc.shape[:2] != (size, 3):
            raise ValueError("expected (N,3) or (N,3,R) average incident fields")
        contrast = np.asarray(chi, complex)
        tensor = contrast.shape == (size, 3, 3)
        if not tensor:
            contrast = np.broadcast_to(contrast, (size,)).repeat(3)

        def polarize(v):
            if tensor:
                return (contrast @ v.reshape(size, 3, -1)).reshape(v.shape)
            return (contrast[:, None] * v.reshape(3 * size, -1)).reshape(v.shape)

        b = inc.reshape(3 * size, -1)
        if method == "auto":
            method = "dense" if self.n <= 6 else "fft"
        if method == "dense":
            matrix = self.green()
            if tensor:
                blocks = matrix.reshape(3 * size, size, 3)
                matrix = -np.einsum("aib,ibc->aic", blocks, contrast).reshape(matrix.shape)
            else:
                matrix *= -contrast
            matrix.flat[:: 3 * size + 1] += 1
            e = np.linalg.solve(matrix, b)
        elif method == "fft":
            operator = LinearOperator(
                (3 * size, 3 * size), lambda v: v - self.apply(polarize(v)), dtype=complex
            )
            e = np.empty_like(b)
            for col, rhs in enumerate(b.T):
                e[:, col], flag = gmres(operator, rhs, rtol=rtol, restart=30, maxiter=25)
                if flag:
                    raise ArithmeticError(f"volume GMRES failed after {flag} restarts")
        else:
            raise ValueError("expected dense, fft or auto")
        m = (1j * self.k * self.dv / self.eta) * polarize(e)
        return m.reshape(inc.shape), e.reshape(inc.shape)
