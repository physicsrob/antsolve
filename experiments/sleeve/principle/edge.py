"""Bracket the cost of suppressing end-face charge, for a real dielectric."""

from dataclasses import dataclass

import numpy as np
from scipy import sparse

from ...lab.transition.variational import Mesh, Sleeve, _Axis, _lobatto


def _sum(axis, weight=1.0, gradient=False):
    cells = axis.form(weight, gradient=gradient)
    i, j = np.broadcast_arrays(axis.ids[:, :, None], axis.ids[:, None, :])
    return sparse.coo_matrix(
        (cells.ravel(), (i.ravel(), j.ravel())), shape=(axis.count,) * 2
    ).tocsr()


def _stiffness(r, z, stream):
    weight = r.inv if stream else r.r
    return sparse.kron(_sum(r, weight, True), _sum(z)) + sparse.kron(
        _sum(r, weight), _sum(z, gradient=True)
    )


def _rows(mask):
    return sparse.eye(mask.size, format="csr")[mask.ravel()]


def _quadratic(z, nodes):
    # Interpolate a continuous quadratic stream onto the cubics.
    shape = np.column_stack(
        ((1 - nodes) * (1 - 2 * nodes), 4 * nodes * (1 - nodes), nodes * (2 * nodes - 1))
    )
    i = np.repeat(z.ids[:, :-1], 3, axis=1)
    j = 2 * np.arange(len(z.ids))[:, None] + np.tile(np.arange(3), len(nodes) - 1)
    q = np.tile(shape[:-1].ravel(), (len(z.ids), 1))
    return sparse.csr_matrix(
        (np.r_[q.ravel(), 1], (np.r_[i.ravel(), z.count - 1], np.r_[j.ravel(), 2 * len(z.ids)])),
        shape=(z.count, 2 * len(z.ids) + 1),
    )


def _polarization(r, z, nodes, order, cap):
    # Stream vanishes at the artificial lower end. At the upper end it
    # is constant (no cap) or free across the entire radial interval.
    if order is None:
        radial = sparse.eye(r.count)
        axial = sparse.eye(z.count, format="csr")
    else:
        radius = np.r_[r.r[:, 0], r.r[-1, -1]]
        coord = np.r_[
            (radius[:-1, None] + np.diff(radius)[:, None] * nodes[:-1]).ravel(), radius[-1]
        ]
        t = (coord**2 - 1) / (radius[-1] ** 2 - 1)
        radial = sparse.csr_matrix(np.column_stack([np.ones_like(t), t])[:, : order + 1])
        axial = _quadratic(z, nodes)
    end = radial if cap else sparse.csr_matrix(np.ones((r.count, 1)))
    edge = axial[:, -1:]
    return sparse.hstack((sparse.kron(radial, axial[:, 1:-1]), sparse.kron(end, edge))).tocsr()


def _dual(r, z, trace, order, cap):
    """Relax the polarization in the dual problem, preserving its moments."""
    if order is None:
        # A gradient orthogonal to every admissible P in the shell.
        mask = np.zeros((r.count, z.count), bool)
        if not cap:
            mask[1:-1, 1:] = True
        diff = sparse.hstack((trace, -_rows(mask).T))
        return diff.T @ _stiffness(r, z, False) @ diff

    # In the restricted trial keep a scalar multiplier alpha(s) for
    # w' = d(w)/ds. The endpoint condition follows by parts.
    d = r.r[-1, -1]
    ell = np.log(d)
    span = d**2 - 1
    m = _sum(z)
    lo, hi = trace[: z.count], trace[-z.count :]
    dv = hi - lo
    if not order:
        return dv.T @ m @ dv / ell

    first = 0.5 - ell / span
    second = ((d**4 - 1) / 4 - span + ell) / span**2
    inverse = np.linalg.inv([[ell, -first], [-first, second]])
    extra = sparse.eye(z.count, format="csr")[:, 1:]
    endpoint = sparse.csr_matrix(hi.shape)
    if cap:
        extra = extra[:, :-1]
        integ = _sum(r, 2 * r.r / span).sum(axis=0)
        endpoint = (
            sparse.eye(z.count, format="csr")[:, -1:]
            @ sparse.csr_matrix(integ)
            @ trace[z.count - 1 :: z.count]
        )
    alpha = sparse.hstack((endpoint, extra))
    zeros = sparse.csr_matrix(extra.shape)
    test = sparse.vstack((sparse.hstack((dv, zeros)), alpha - sparse.hstack((hi, zeros))))
    return (
        test.T @ sparse.kron(inverse, m) @ test
        + (span / 2) * alpha.T @ _sum(z, gradient=True) @ alpha
    )


@dataclass(frozen=True)
class Case:
    """Triangular current supported on two intervals meeting at z=center."""

    width: float
    center: float
    d: float = 1.5
    eps: float = 2.3

    def bounds(self, *, cap, order=None, cuts=16, far=32):
        """Allow cap charge or forbid it. Use full, radial (0) or one axial (1) profile."""
        if order not in (None, 0, 1):
            raise ValueError("supported radial orders are 0, 1 and None")
        if not (self.width > 0 and 1 < self.d < far and self.eps > 1):
            raise ValueError("need distinct radii, positive width and real epsilon > 1")
        lo, hi = (self._solve(s, cap, order, cuts, far) for s in (False, True))
        if not 0 < lo <= hi:
            raise ArithmeticError("crossed energy bounds")
        return lo, hi

    def _solve(self, stream, cap, order, cuts, far):
        """Upper via displacement and polarization streams, lower via potentials."""
        wall = Sleeve(-np.inf, 0.0, self.d, self.eps)
        mesh = Mesh.build(self.center + self.width * np.arange(-1, 2), [wall], cuts=cuts, far=far)
        nodes = np.linspace(0, 1, 4)
        x, w = _lobatto(10)

        def axis(edges, core=False):
            return _Axis(edges, nodes, x, w, axis_factor=core and stream)

        r, z = axis(mesh.r, True), axis(mesh.z)
        ri, ro = np.searchsorted(mesh.r, [1.0, self.d])
        ze = np.searchsorted(mesh.z, 0.0)
        a, b = axis(mesh.r[ri : ro + 1]), axis(mesh.z[: ze + 1])
        inside = np.zeros((r.count, z.count), bool)
        inside[r.ids[ri, 0] : r.ids[ro, 0] + 1, : b.count] = True
        free = np.ones_like(inside)
        free[-1] = free[:, 0] = free[:, -1] = False
        if stream:
            free[0] = False

        field = _stiffness(r, z, stream)
        restrict = _rows(inside)
        outer = _rows(free)
        load = np.zeros_like(free, dtype=float)
        v, q = mesh.hats()
        chi = self.eps - 1
        if stream:
            shell = _stiffness(a, b, True)
            inner = _polarization(a, b, nodes, order, cap)
            # The assigned free charge fixes the jump of the displacement
            # stream on the outside of the metal. No axis or far-field flux.
            t = (1 - nodes) * v[:-1] + nodes * v[1:]
            load[r.ids[ri, 0], z.ids] = t
            lift = load.ravel()
            exterior = _stiffness(axis(mesh.r[ri:]), z, True)
            external = lift[-exterior.shape[0] :]
            force = np.zeros_like(lift)
            force[-len(external) :] = exterior @ external
            base = lift @ force
            rhs = -(outer @ force)
            link = shell @ inner
            mix = -(outer @ restrict.T @ link)
            system = sparse.bmat(
                [[outer @ field @ outer.T, mix], [mix.T, (self.eps / chi) * inner.T @ link]],
                format="csc",
            )
            rhs = np.r_[rhs, link.T @ (restrict @ lift)]
        else:
            base = 0.0
            integral = np.einsum("ex,exi->ei", z.w, z.v)
            np.add.at(load[r.ids[ri, 0]], z.ids, integral * q)
            rhs = outer @ load.ravel()
            dual = _dual(a, b, restrict @ outer.T, order, cap)
            n = dual.shape[0] - len(rhs)
            system = (
                sparse.block_diag((outer @ field @ outer.T, sparse.csr_matrix((n, n)))) + chi * dual
            )
            rhs = np.pad(rhs, (0, n))

        scale = 1 / np.sqrt(system.diagonal())
        d = sparse.diags(scale)
        sol = scale * sparse.linalg.spsolve(
            (d @ system @ d).tocsc(), scale * rhs, permc_spec="MMD_AT_PLUS_A"
        )
        value = sol @ (2 * rhs - system @ sol)
        return base - value if stream else value
