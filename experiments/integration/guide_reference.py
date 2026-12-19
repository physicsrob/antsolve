"""Reintegrate the full Guide 10 soil correction independently of both wire rules.

Use the same SOMNEC data, trial basis and feed, with the original Galerkin
direct and constant-image fields. The geometry here consists of horizontal
radials from a common point and one vertical monopole at that point.
"""

import csv
import sys
from argparse import ArgumentParser
from functools import lru_cache

import numpy as np
import torch

from necneo.kernels import NEC2, ground_wave
from necneo.solvers import sinusoidal
from necneo.solvers.integrals import assembly
from tests.test_solver_ground_integrals import _cubic
from tests.test_solver_ground_reflection import _ray

from .ground_controls import guide

K = NEC2.two_pi


@lru_cache(maxsize=None)
def _nodes(order):
    return np.polynomial.legendre.leggauss(order)


def _basis(s):
    return np.stack((np.ones_like(s), np.sin(K * s), -2 * np.sin(K * s / 2) ** 2), -1)


def _table(table, r, angle):
    """Four cylindrical fields using direct Lagrange weights in each region."""
    values = np.empty((4, len(r)), complex)
    regions = (
        (0, 0.02, 0, 0.1745329252),
        (0.2, 0.05, 0, 0.0872664626),
        (0.2, 0.1, 0.3490658504, 0.1745329252),
    )
    sector = np.where(r <= 0.2, 0, np.where(angle <= 0.3490658504, 1, 2))
    for n, (r0, dr, a0, da) in enumerate(regions):
        i = np.flatnonzero(sector == n)
        values[:, i] = _cubic(
            table.regions[n].numpy(), (r[i] - r0) / dr, (angle[i] - a0) / da, slice(None)
        )
    return values * np.exp(-1j * K * r) / r


def _source(x, y, z, vertical, T, order):
    """Gauss weights in asinh of the running coordinate divided by the closest radial distance."""
    # A horizontal image runs along x-t, a vertical image along z+t.
    # Solve for those coordinates at the stencil spheres and cones.
    center = np.where(vertical, z, x)
    off2 = np.where(vertical, x * x, z * z) + y * y
    scale = np.sqrt(np.where(vertical, off2, y * y)).clip(1e-12)
    radii = np.array([0.06, 0.12, 0.18, 0.2, 0.35, 0.5, 0.65, 0.8, 0.95])
    slopes = np.tan(0.0872664626 * np.array([3, 4, 6, 10, 12, 16]))
    sphere = radii**2 - off2[:, None]
    cone = np.where(
        vertical[:, None], off2[:, None] * slopes**2, (z[:, None] / slopes) ** 2 - y[:, None] ** 2
    )
    cuts = np.sqrt(np.maximum(0, np.hstack((sphere, cone))))
    lo, hi = center - T, center + T
    ends = np.column_stack((lo, cuts, -cuts, hi)).clip(lo[:, None], hi[:, None])
    ends.sort(axis=1)
    i, j = np.nonzero(np.diff(ends) > 0)
    a, b = np.arcsinh(ends[i, j] / scale[i]), np.arcsinh(ends[i, j + 1] / scale[i])
    # Bound the spacing in the transformed coordinate on long intervals.
    count = np.maximum(1, np.ceil((b - a) / 1.15).astype(int))
    half = (b - a) / count / 2
    start = np.repeat(np.cumsum(count) - count, count)
    i, left, h = (np.repeat(v, count) for v in (i, a, half))
    u, w = _nodes(order)
    mid = left + h * (2 * (np.arange(len(start)) - start) + 1)
    p = mid[:, None] + h[:, None] * u
    weight = (w * h[:, None] * scale[i, None] * np.cosh(p)).ravel()
    xi = (scale[i, None] * np.sinh(p)).ravel()
    i = np.repeat(i, order)
    return i, np.where(vertical[i], xi - center[i], center[i] - xi), weight


def _project(fields, x, y, c, s, up, vertical, taper):
    """Resolve each field along the physical receiver in a source-aligned frame."""
    erv, ezv, erh, eph = fields
    rho = np.hypot(x, y)
    cp, sp = x / rho, y / rho
    # For a horizontal image, c and s are the receiver's x and y projections.
    horizontal = cp * ((c * cp + s * sp) * erh - up * erv) + sp * (s * cp - c * sp) * eph
    # For a vertical image choose x along the receiving radial.
    axial = up * ezv + (1 - up) * taper * cp * erv
    return np.where(vertical, axial, horizontal)


def _norton(eps, x, y, z, c, s, up, vertical):
    """Use the separate RP 1 calculation and the point image dyad at the source center."""
    r = torch.from_numpy(np.sqrt(x * x + y * y + z * z))
    rk = -1j * K * r
    st = torch.from_numpy(z) / r
    ray = torch.exp(rk) / r, st, 1 - st**2, rk, (1 - 1 / rk) / rk
    zero = torch.zeros_like(r)
    a, b, d, _, e = ground_wave._gwave((zero,) * 5, ray, 1 / np.sqrt(eps))
    field = _project((q.numpy() for q in (a, b, d, e)), x, y, c, s, up, vertical, 1)
    v = np.stack((1.0 - vertical, np.zeros_like(x), -vertical.astype(float)), -1)
    u = np.stack((np.where(vertical, 1.0 - up, c), s, up), -1)
    image = _ray(v, np.stack((x, y, z), -1))[0]
    factor = 4.77134 / (NEC2.eta / (4 * np.pi * K))
    return field + factor * (eps - 1) / (eps + 1) * (u * image).sum(-1)


class Radials:
    """All ordered pairs. up describes the receiver and vertical describes the source."""

    def __init__(self, plan, g):
        radius = np.linalg.norm(g.center.numpy()[:, :2], axis=1)
        height = g.center.numpy()[:, 2]
        up = g.direction[:, 2].numpy()
        axis = g.direction[:, :2].numpy()
        self.a = g.radius[0].item()
        # The smallest horizontal image separation exceeds the taper region.
        if (
            plan.n != 78
            or plan.ek
            or plan.kh is not None
            or not np.allclose(up, np.r_[np.zeros(72), np.ones(6)])
            or not np.allclose(g.radius.numpy(), self.a)
            or not np.allclose(radius[:, None] * axis, g.center.numpy()[:, :2])
            or 2 * height.min() <= self.a * 0.95 / np.sqrt(1 - 0.95**2)
        ):
            raise ValueError("expected Guide 10 radials and monopole")
        i, j = np.indices((plan.n, plan.n)).reshape(2, -1)
        self.R, self.Z, self.up = radius[i], height[i], up[i]
        self.Rj, self.Zj, self.vertical = radius[j], height[j], up[j].astype(bool)
        self.c = (axis[i] * axis[j]).sum(-1)
        self.s = abs(axis[i, 0] * axis[j, 1] - axis[i, 1] * axis[j, 0])
        self.S, self.T = g.length.numpy()[i] / 2, g.length.numpy()[j] / 2
        self.table = plan.sommerfeld.table

    def _field(self, pair, position, order):
        # Orient y so the receiver is on the positive side of a radial.
        up, vertical = self.up[pair], self.vertical[pair]
        R = self.R[pair] + position * (1 - up)
        z = self.Z[pair] + position * up + self.Zj[pair]
        a, T = self.a, self.T[pair]
        c, s = self.c[pair], self.s[pair]
        x = np.where(vertical, R, R * c - self.Rj[pair])
        y = R * s
        table = x * x + y * y + z * z <= 0.95
        # Shift the test point one radius along the transverse normal.
        # For a vertical source only the axial component survives close to the axis.
        taper = R / np.hypot(R, a)
        taper = np.where(R <= 1e-5, 0.0, np.where(taper > 0.95, 1.0, taper))
        L = np.hypot(y, z)
        y, z = np.where(vertical, a, y - a * z / L), np.where(vertical, z, z + a * y / L)
        out = np.empty((len(pair), 3), complex)
        near = np.flatnonzero(table)
        if len(near):
            i, t, w = _source(x[near], y[near], z[near], vertical[near], T[near], order)
            k = near[i]
            xs = x[k] - np.where(vertical[k], 0.0, t)
            zs = z[k] + np.where(vertical[k], t, 0.0)
            rho = np.hypot(xs, y[k])
            fields = _table(self.table, np.hypot(rho, zs), np.arctan2(zs, rho))
            p = _project(fields, xs, y[k], c[k], s[k], up[k], vertical[k], taper[k])
            values = _basis(t) * (p * w)[:, None]
            out[near] = np.add.reduceat(values, np.r_[0, np.flatnonzero(np.diff(i)) + 1])
        k = np.flatnonzero(~table)
        if len(k):
            p = _norton(self.table.epsc, x[k], y[k], z[k], c[k], s[k], up[k], vertical[k])
            h = T[k]
            moments = np.stack((np.ones_like(h), np.zeros_like(h), np.sinc(K * h / np.pi) - 1), -1)
            out[k] = 2 * h[:, None] * p[:, None] * moments
        return -out

    def _integrate(self, ids, m, h, n, order):
        out = []
        x, w = _nodes(n)
        batch = 2048 // n
        for first in range(0, len(ids), batch):
            group = slice(first, first + batch)
            q = m[group, None] + h[group, None] * x
            field = self._field(np.repeat(ids[group], n), q.ravel(), order)
            test = (h[group, None] * w)[..., None] * _basis(q)
            out.append(test.swapaxes(1, 2) @ field.reshape(-1, n, 3))
        return np.concatenate(out)

    def _intervals(self, ids):
        S, R, Rj = self.S[ids], self.R[ids], self.Rj[ids]
        up, Z = self.up[ids], self.Z[ids] + self.Zj[ids]
        # The Norton boundary uses the unshifted image center.
        mid = np.where(up > 0, -Z, Rj * self.c[ids] - R)
        gap = np.where(up > 0, Rj**2, Z**2 + Rj**2 * self.s[ids] ** 2)
        half = np.sqrt((0.95 - gap).clip(0))
        axis = self.vertical[ids] & (up == 0)
        cutoff = np.where(axis, 1.0e-5 - R, S)
        taper = np.where(axis, self.a * 0.95 / np.sqrt(1 - 0.95**2) - R, S)
        ends = np.stack((-S, mid - half, mid + half, cutoff, taper, S), 1).clip(
            -S[:, None], S[:, None]
        )
        ends.sort(axis=1)
        i, j = np.nonzero(np.diff(ends) > 0)
        lo, hi = ends[i, j], ends[i, j + 1]
        return i, (lo + hi) / 2, (hi - lo) / 2

    def correction(self, ids, order, tol):
        """Bisect in receiver position based on discrepancies in all nine entries."""
        i, m, h = self._intervals(ids)
        out = np.zeros((len(ids), 3, 3), complex)
        for _ in range(30):
            coarse = self._integrate(ids[i], m, h, 8, order)
            fine = self._integrate(ids[i], m, h, 16, order)
            split = abs(fine - coarse).max((1, 2)) > tol
            np.add.at(out, i[~split], fine[~split])
            if not np.any(split):
                return out
            m, h, i = m[split], h[split] / 2, i[split]
            m, h, i = np.r_[m - h, m + h], np.tile(h, 2), np.tile(i, 2)
        raise ArithmeticError("receiver refinement did not converge")


def _fixed(plan, g):
    """Share the field method's two well-resolved terms, trial functions and drive."""
    trial = sinusoidal._trial(plan, g)
    t = trial.flatten(0, 1)
    s, w = sinusoidal._observation(g, 12)
    test = sinusoidal._weighted_tests(s, w).mT.to(t.dtype)

    def response(**kw):
        chunks = []
        for i in sinusoidal._slices(plan.n, s.shape[1]):
            y = sinusoidal._response(g, i, s[i], 8, **kw)
            chunks.append(torch.bmm(test[i], y.flatten(2)))
        return torch.cat(chunks).reshape(3 * plan.n, -1)

    direct = response()
    base = (direct + direct.mT) / 2 - plan.sommerfeld.frati * response(image_plan=plan)
    return base, t, sinusoidal.means(g, trial)[72]


def reference_feed(plan, g, order=18, tol=1e-10):
    base, t, drive = _fixed(plan, g)
    blocks = Radials(plan, g).correction(np.arange(plan.n**2), order, tol)
    extra = blocks.reshape(plan.n, plan.n, 3, 3).transpose(0, 2, 1, 3).reshape(base.shape)
    matrix = t.mH @ (base + torch.from_numpy(extra)) @ t
    return (1 / (drive @ torch.linalg.solve(matrix, drive.conj()))).item()


def controls(plan):
    g = plan.geometry()
    for order, tol in ((12, 1e-8), (18, 1e-10)):
        z = reference_feed(plan, g, order, tol)
        yield order, tol, z.real, z.imag


def moved(plan, step_mm):
    """Move the whole structure vertically and change every wire's radius together."""
    h, a = step_mm / 1000
    dz = h * step_mm.new_tensor([0.0, 0.0, 1.0])
    return plan.geometry(starts=plan.starts + dz, ends=plan.ends + dz, radii=plan.radius + a)


def gradients(plan):
    step = torch.zeros(2, dtype=torch.float64, requires_grad=True)
    g = moved(plan, step)
    trial = sinusoidal._trial(plan, g)
    tested, mean = assembly.wire_map(plan, g, trial)
    currents = torch.linalg.solve(tested @ trial.flatten(0, 1), mean[72].conj())
    z = 1 / (mean[72] @ currents)
    (dr,) = torch.autograd.grad(z.real, step, retain_graph=True)
    (dx,) = torch.autograd.grad(z.imag, step)
    return (dr + 1j * dx).numpy()


def control_slope(plan, axis):
    direction = torch.eye(2, dtype=torch.float64)[axis]
    result = []
    for h in (0.02, 0.005):
        plus = reference_feed(plan, moved(plan, h * direction))
        minus = reference_feed(plan, moved(plan, -h * direction))
        result.append((plus - minus) / (2 * h))
    return result


def slopes(plan):
    for axis, gradient in enumerate(gradients(plan)):
        coarse, fine = control_slope(plan, axis)
        extrapolated = (16 * fine - coarse) / 15
        for component, part in (("R", np.real), ("X", np.imag)):
            yield (
                ("height", "radius")[axis],
                component,
                part(gradient),
                part(coarse),
                part(fine),
                part(extrapolated),
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--slopes", action="store_true", help="make eight independent perturbed solves"
    )
    args = parser.parse_args()
    rows = csv.writer(sys.stdout, lineterminator="\n")
    if args.slopes:
        rows.writerow(
            ("variable_mm", "quantity_ohm", "edges_ad", "step_20um", "step_5um", "extrapolated")
        )
        series = slopes(guide())
    else:
        rows.writerow(("source_order", "receiver_panel_tolerance_ohm", "r_ohm", "x_ohm"))
        series = controls(guide())
    for row in series:
        rows.writerow(row)
        sys.stdout.flush()
