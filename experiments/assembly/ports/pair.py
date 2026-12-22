"""Independent field and heat integration for the two straight tubes.

Uses solved coefficients and geometry. No calls to the field, loss or
basis assembly kernels enter the power forms.
"""

from math import pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss

from antsolve.solvers.joint.types import ETA, K_PER_HZ

from .assess import assess, mixture
from .forms import angular, hermitian, radiation


def resistances(tube, k, sigma):
    """Evaluate I_n(z)/I_(n+1)(z) by backward continued fraction."""
    z = (1 + 1j) * tube.a * sqrt(4e-7 * pi**2 * (k / K_PER_HZ) * sigma)
    inverse = 0j
    result = np.empty(tube.m + 1)
    for m in range(int(abs(z)) + 64 + tube.m, -1, -1):
        ratio = 2 * (m + 1) / z + inverse
        if m <= tube.m:
            result[m] = (z * ratio).real / (tube.a * sigma)
        inverse = 1 / ratio
    return result


def harmonics(group, k, u):
    """Rebuild axial I and hoop aH on every panel from the free coefficients."""
    t = group[0].surface
    j = np.column_stack([body.j.detach().numpy() for body in group])
    p = 2 * t.m + 1
    end = (t.panels - 1) * p
    values = j[:end].reshape(t.panels - 1, p, -1)
    boundary = np.pad(values, ((1, 1), (0, 0), (0, 0)))
    delta = np.diff(boundary, axis=0)
    axial = boundary[:-1, None] + u[None, :, None, None] * delta[:, None]
    axial[:, :, 0] += (4 * u * (1 - u))[:, None] * j[-t.panels :, None, :]
    hoop = np.zeros_like(delta)
    if t.m:
        extra = j[end : -t.panels].reshape(t.panels, p, -1)
        hoop[:, 0] = extra[:, 0]
        derivative = k * extra - delta / t.length[:, None, None]
        factor = t.a / np.arange(1, t.m + 1)[:, None]
        # dH/dphi = k D - dI/ds. Integrate the sine/cosine partners.
        hoop[:, 1::2] = -factor * derivative[:, 2::2]
        hoop[:, 2::2] = factor * derivative[:, 1::2]
    return axial, hoop


def integrate(group, k, sigma, directions, order):
    """Return Cartesian far fields and one heat matrix for this conductor."""
    t = group[0].surface
    if np.any(t.curvature) or t.panels < 2:
        raise ValueError("this check needs a straight tube split into at least two panels")
    shift = group[0].shift.detach().numpy()
    x, weights = leggauss(order)
    u = (x + 1) / 2
    ds = t.length[:, None] * (weights / 2)
    axial, hoop = harmonics(group, k, u)
    count = 2 * t.m + 3 * order
    phi = 2 * pi * (np.arange(count) + 0.25) / count
    angle = phi[:, None] * np.arange(1, t.m + 1)
    basis = np.empty((count, 2 * t.m + 1))
    basis[:, 0] = 1
    basis[:, 1::2] = np.cos(angle)
    basis[:, 2::2] = np.sin(angle)
    tangent = t.tangent[0]
    radial = np.cos(phi[:, None]) * t.e1[0] + np.sin(phi[:, None]) * t.e2[0]
    around = np.cross(tangent, radial)

    # The phase on a straight tube separates into a ring and an axis term.
    # Sum the ring once per direction even on highly refined axial meshes.
    center = t.origin[:, None] + (t.length[:, None] * u)[:, :, None] * tangent + shift
    along = np.exp((1j * k) * (directions @ center.reshape(-1, 3).T))
    along = along.reshape(len(directions), *ds.shape) * ds
    ring = np.exp((1j * k * t.a) * (directions @ radial.T)) / count
    axial_wave = np.einsum("dfu,fuhp->dhp", along, axial)
    hoop_wave = np.einsum("dfu,fhp->dhp", along, hoop)
    vector = np.einsum("dhp,dh,a->dpa", axial_wave, ring @ basis, tangent)
    vector += np.einsum("dhp,dha->dpa", hoop_wave, np.einsum("dn,nh,na->dha", ring, basis, around))
    normal = directions[:, None]
    field = (-1j * k * ETA / (4 * pi)) * np.cross(normal, np.cross(vector, normal))

    heat = np.zeros((len(group), len(group)), dtype=complex)
    if sigma is not None:
        resistance = resistances(t, k, sigma)
        axial_r = resistance[(np.arange(2 * t.m + 1) + 1) // 2]
        hoop_r = np.full_like(axial_r, resistance[0])
        if t.m:
            hoop_r[0] = resistance[1]
        # Integrate J_i* . Re(Z) J_j on the actual ring, including the
        # imaginary off-diagonal entries that cancel between the two bodies.
        for current, loss in ((axial, axial_r), (hoop[:, None], hoop_r)):
            j = np.einsum("fuhp,nh->funp", current, basis)
            e = np.einsum("fuhp,nh->funp", current, basis * loss)
            heat += np.einsum("funi,funj,fu->ij", j.conj(), e, ds) / (2 * pi * t.a * count)
    return field, hermitian(heat)


def audit(solutions, conductivity=None):
    """Take unit responses (1,0) then (0,1). Return a JSON-ready assessment."""
    if len(solutions) != 2 or not np.array_equal(
        np.stack([s.voltage.detach().numpy() for s in solutions]), np.eye(2)
    ):
        raise ValueError("supply the two unit responses in port order")
    k = solutions[0].k
    if solutions[1].k != k or any(len(s.currents) != 2 for s in solutions):
        raise ValueError("expected two straight tubes at one frequency")
    groups = tuple(zip(*(s.currents for s in solutions), strict=True))
    for first, other in groups:
        a, b = first.surface, other.surface
        if (
            (a.a, a.m) != (b.a, b.m)
            or any(
                not np.array_equal(getattr(a, name), getattr(b, name))
                for name in ("origin", "tangent", "length", "e1", "e2", "curvature")
            )
            or not np.array_equal(first.shift.detach().numpy(), other.shift.detach().numpy())
        ):
            raise ValueError("unit responses must have identical geometries")
    if conductivity is None:
        conductivity = (None, None)

    def forms(order):
        n, w = angular(2 * order)
        field, heat = zip(
            *(
                integrate(group, k, sigma, n, order)
                for group, sigma in zip(groups, conductivity, strict=True)
            ),
            strict=True,
        )
        return radiation(sum(field), w), heat

    y = np.column_stack([s.current.detach().numpy() for s in solutions])
    return assess(y, *forms(6), *forms(4))


def check_mixture(report, solution):
    """Compare the audit with a fresh solve for the given complex voltage."""
    return mixture(report, solution, solution.conductor_losses.detach().numpy())
