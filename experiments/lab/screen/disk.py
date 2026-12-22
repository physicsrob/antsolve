"""Axisymmetric Maxwell fields above and below a zero-thickness circular screen."""

from dataclasses import replace
from math import pi

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from experiments.lab.coax.fixture import Aperture, ETA, Fixture, _axis, _forms, _stamp, y_dipole
from antsolve.solvers.axial import _meridian as fem


def _subform(elements, edges, start, stop):
    mask = (edges[:-1] >= start) & (edges[1:] <= stop)
    return tuple(_axis(e, mask) for e in elements)


def _normal(nodes, cut, p):
    """Averaged derivative across an interior knot in ordinary vacuum."""
    t = np.arange(p + 1) / p
    weight = []
    for i in range(p + 1):
        b = np.polynomial.Polynomial.fromroots(np.delete(t, i))
        weight.append(b.deriv()(1) / b(t[i]))
    d = np.zeros(len(nodes))
    d[cut - p : cut + 1] += np.asarray(weight) / (nodes[cut] - nodes[cut - p])
    d[cut : cut + p + 1] -= np.asarray(weight[::-1]) / (nodes[cut + p] - nodes[cut])
    return d / 2


class Half:
    """Q = 2 pi r H_phi. z measures distance from the disk into this half-space."""

    def __init__(self, radius, geo, rule, *, top, shield):
        p = rule.degree
        k = 2 * pi * 0.435 / (2 * geo.height)
        first = rule.corner * geo.rod
        rs = [0, geo.rod, geo.pin, geo.jacket, geo.wall, radius] if top else [0, shield, radius]
        zs = [0, first, geo.height] if top else [0, first]
        if top and geo.exposed:
            zs.append(geo.end)
        re, air_r = fem._edges(rs, geo.rod, k, rule)
        ze, air_z = fem._edges(zs, geo.rod, k, rule)
        r, z = fem._nodes(re, p), fem._nodes(ze, p)
        self.r, self.z = r, z
        radial = fem._line(re, p, air_r, True)
        axial = fem._line(ze, p, air_z, False)
        shape = (len(r) * len(z),) * 2
        stiffness, mass = sparse.csr_matrix(shape), sparse.csr_matrix(shape)
        # The PEC boundary enforces zero normal derivative naturally.
        if top:
            parts = [
                (geo.rod, geo.jacket, 0, geo.end, geo.eps),
                (0, geo.jacket, geo.height, ze[-1], 1.0),
                (geo.jacket, re[-1], 0, ze[-1], 1.0),
            ]
            if geo.exposed:
                parts.append((geo.rod, geo.jacket, geo.end, geo.height, 1.0))
        else:
            parts = ((shield, re[-1], 0, ze[-1], 1.0),)
        for left, right, bottom, upper, eps in parts:
            a, b = _forms(
                *_subform(radial, re, left, right),
                *_subform(axial, ze, bottom, upper),
            )
            stiffness = stiffness + a / eps
            mass = mass + b
        free = mass.getnnz(axis=1) > 0
        free[: len(z)] = False  # Q vanishes on the symmetry axis
        self.keep = np.flatnonzero(free)
        self.a = stiffness[free][:, free].tocsc()
        self.b = mass[free][:, free].tocsc()
        lookup = np.full(len(free), -1, int)
        lookup[free] = np.arange(len(self.keep))
        labels = lookup.reshape(len(r), len(z))
        self.common = labels[r >= radius, 0]
        if min(self.common) < 0:
            raise ArithmeticError("missing interface node")
        if top:
            slot = np.flatnonzero((r >= geo.pin) & (r <= geo.wall))
            self.slot = labels[slot, 0]
            if min(self.slot) < 0:
                raise ArithmeticError("missing port node")
            pieces = _subform(radial, re, geo.pin, geo.wall)
            self.port = Aperture(geo, *(a.real[slot][:, slot] for a in pieces))
        elif shield:
            self.outer = labels[np.searchsorted(r, shield), 0]

        # Independently integrate the outward flux through a cylinder whose
        # end and side are each one whole cell inside the ordinary air.
        ir, iz = np.searchsorted(r, air_r) - p, np.searchsorted(z, air_z) - p
        self.ir, self.iz = ir, iz
        self.mr = _subform(radial, re, 0 if top else shield, r[ir])[1].real
        self.mz = _subform(axial, ze, 0, z[iz])[1].real
        self.dr = _normal(r, ir, p)
        self.dz = _normal(z, iz, p)

    def flux(self, k, values):
        q = np.zeros(len(self.r) * len(self.z), complex)
        q[self.keep] = values
        q = q.reshape(len(self.r), len(self.z))
        side = np.vdot(q[self.ir], self.mz @ (self.dr @ q)) / self.r[self.ir]
        cap = np.vdot(q[:, self.iz], self.mr @ (q @ self.dz))
        return -ETA / (4 * pi * k) * (side + cap).imag


class Disk:
    def __init__(self, radius, level=1, reach=1.0, shield=0.0, *, geometry=None):
        self.geo = geo = Fixture() if geometry is None else geometry
        if not 0 <= geo.exposed < geo.height:
            raise ValueError("tip exposure must leave some jacket above the disk")
        if geo.start or geo.step:
            raise ValueError("the jacket and pin must be flush at the counterpoise")
        if not 0 < geo.rod <= geo.pin < geo.wall:
            raise ValueError("wall must lie outside the pin")
        if not (geo.rod < geo.jacket < radius and min(geo.height, geo.eps, geo.fill, reach) > 0):
            raise ValueError("invalid jacket or meridian")
        if not (radius > geo.wall and (shield == 0 or geo.wall <= shield < radius)):
            raise ValueError("the aperture and shield must fit inside the disk")
        rule = replace(fem._rule(level), reach=reach)
        self.top = a = Half(radius, geo, rule, top=True, shield=shield)
        self.bottom = b = Half(radius, geo, rule, top=False, shield=shield)
        # Outside the rim the two domains have a common Q trace. Assembling
        # on these same indices enforces equal and opposite outward fluxes.
        np.testing.assert_array_equal(a.r[a.r >= radius], b.r[b.r >= radius])
        mapping = np.full(len(b.keep), -1, int)
        mapping[b.common] = a.common
        self.n = len(a.keep) + (mapping == -1).sum()
        mapping[mapping == -1] = np.arange(len(a.keep), self.n)
        self.mapping = mapping

    def solve(self, x, *, infinite=False, observe_shield=False):
        if observe_shield and (infinite or not hasattr(self.bottom, "outer")):
            raise ValueError("exterior current needs a shield below a finite disk")
        k = 2 * pi * x / (2 * self.geo.height)
        a, b = self.top, self.bottom
        port, drive = a.port.matched(k)
        op = a.a - k**2 * a.b + _stamp(port, a.slot, len(a.keep))
        if not infinite:
            op.resize(self.n, self.n)
            op = op + _stamp(b.a - k**2 * b.b, self.mapping, self.n)
        rhs = np.zeros(op.shape[0], complex)
        rhs[a.slot] = drive
        q = spsolve(op, rhs, permc_spec="MMD_AT_PLUS_A")
        residual = np.linalg.norm(op @ q - rhs) / np.linalg.norm(rhs)
        current = (a.port.weight @ q[a.slot]) / a.port.norm
        gamma = 1 - self.geo.z0 * current
        y = 1000 * y_dipole(gamma, self.geo.z0)
        accepted = (1 - abs(gamma) ** 2) / (2 * self.geo.z0)
        upper = a.flux(k, q[: len(a.keep)])
        lower = 0.0 if infinite else b.flux(k, q[self.mapping])
        result = dict(
            n=len(q),
            residual=residual,
            G_mS=y.real,
            B_mS=y.imag,
            accepted_mW=1000 * accepted,
            upper_mW=1000 * upper,
            lower_mW=1000 * lower,
            balance=(upper + lower) / accepted - 1,
        )
        if observe_shield:
            # Surface normal +r, so J_z = H_phi on the exterior shield.
            # Positive current is towards the disk. Normalize to TEM current.
            ratio = q[self.mapping[b.outer]] / current
            result.update(return_re=ratio.real, return_im=ratio.imag)
        return result
