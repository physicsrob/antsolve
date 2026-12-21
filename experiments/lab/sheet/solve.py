"""Surface equivalence for an open PEC cylinder touching a finite dielectric.

Lengths in millimetres. Phasors exp(+jwt), uniform impressed Ez = -1/g V/mm
on both metal traces for |z| < g/2. No gap in the metal or dielectric.
"""

from dataclasses import dataclass, replace
from math import pi

import numpy as np
from scipy.sparse import eye, kron
from scipy.special import j0, j1, roots_legendre

from ...assembly.feed.geometry import ETA, K, Resolution
from ...assembly.feed.operators import surface
from ...assembly.feed.solve import sampled
from ...field.jacket.geometry import Contour, _matrix, at_r, at_z, connect, cuts

LENGTH = 203.2
A = 0.315
B = 1.85
EPSILON = 2.3
SPAN = 2.0
TIP = LENGTH / 2
COARSE = Resolution(rim=0.005, growth=2.25, axial=3.25, local=0.24, order=12)
GRIDS = {
    "coarse": COARSE,
    "order": replace(COARSE, order=18),
    "rim": replace(COARSE, rim=0.0002),
    "fine": Resolution(rim=0.0002, growth=1.9, axial=1.6, local=0.12, order=16),
    "close": Resolution(rim=0.00001, growth=1.75, axial=1.2, local=0.09, order=18),
}


@dataclass(frozen=True)
class Sheet:
    contour: Contour
    scale: float
    contact: np.ndarray
    weights: np.ndarray

    # The inner tangent runs along -z. 2 pi r E_t / eta is even in z.
    prescribed: float = 2 * pi * A / (ETA * SPAN)


def outline(m, x):
    """Common closed outline. Symmetry fixes the other half of the annulus."""
    # The inherited kernel uses fixed K. Scale all lengths together to give
    # the requested electrical length. The field fluxes and ohms are invariant.
    scale = 2 * pi * x / (LENGTH * K)
    outside = cuts(0.0, TIP, m, m.axial, first=0.35)
    edge = cuts(A, B, m, m.local)[::-1]
    feed = cuts(0.0, SPAN / 2, m, m.local, first=m.local)
    inner = np.r_[feed[:-1], cuts(SPAN / 2, TIP, m, m.axial)]
    path = connect(at_r(B, outside), at_z(edge, TIP), at_r(A, inner[::-1])) * scale
    half = len(path) - 1
    shared = half - len(inner) + 1
    # Even q, numbered in traversal order by vertex, bubble, vertex, ...
    q = np.arange(half)[:, None] * 2 + [0, 2, 1]
    source = 2 * half + 1 + 2 * shared
    magnetic = np.full((half, 2), -1)
    magnetic[:shared] = 2 * half + 1 + np.arange(2 * shared).reshape(-1, 2)
    magnetic[-(len(feed) - 1) :] = source
    # Reverse the other walk to preserve n = phi cross tangent into air.
    loop = np.vstack([path, path[-2::-1] * [1, -1]])
    q = np.vstack((q, q[::-1, [1, 0, 2]]))
    magnetic = np.vstack((magnetic, magnetic[::-1, ::-1]))
    segment = np.diff(loop, axis=0)
    ds = np.linalg.norm(segment, axis=1)
    j = _matrix(q, ds, source + 1)
    mphi = _matrix(magnetic, ds, source + 1)
    derivative = np.array([[-1, 1, 4], [-1, 1, -4]])
    d = kron(eye(len(ds)), derivative, format="csr") @ _matrix(q, np.ones_like(ds), source + 1)
    g = Contour(m, loop[:-1], ds, segment / ds[:, None], 0, j, d, mphi)
    # Voltage tests against q. Integral of [1-u, u, 4u(1-u)] on a panel.
    active = magnetic[:, 0] == source
    w = j.T @ (active[:, None] * [0.5, 0.5, 2 / 3]).ravel() / (scale * SPAN)
    # The vertex on the lip is common to both domains. Interior vertices
    # and bubbles on the metal have different H_phi on either side.
    contact = np.arange(2 * shared + 1, 2 * half + 1)
    return Sheet(g, scale, contact, w)


def balanced(a, b):
    """Congruence scaling keeps the source term in the same weak units."""
    s = 1 / np.sqrt(np.abs(a.diagonal()))
    return s * np.linalg.solve(s[:, None] * a * s[None, :], s * b)


def bare(sheet, z):
    """Direct open-surface EFIE in air. The net metal current is zero at both rims."""
    ids = sheet.contact
    coeff = np.zeros(len(z), complex)
    coeff[ids] = balanced(z[np.ix_(ids, ids)], sheet.weights[ids])
    return sheet.weights @ coeff, coeff


def transmission(sheet, air, dielectric):
    """Impose the trace half-jumps on both sides and solve shared interface rows."""
    n = len(air) - 1
    size = n + len(sheet.contact)
    lhs = np.zeros((size, size), complex)
    rhs = np.zeros(size, complex)
    outer = np.arange(n)
    inner = outer.copy()
    inner[sheet.contact] = np.arange(n, size)
    # Principal-value electric tests give -E_t/2 outside and +E_t/2
    # inside. Both half-jumps cancel wherever the tests are shared.
    for op, indices, sign in ((air, outer, -1), (dielectric, inner, 1)):
        lhs[np.ix_(indices, indices)] += op[:-1, :-1]
        rhs[indices] += sign * sheet.weights[:-1] / 2 - op[:-1, -1] * sheet.prescribed
    solution = balanced(lhs, rhs)
    residual = np.linalg.norm(lhs @ solution - rhs) / np.linalg.norm(rhs)
    ca = np.r_[solution[outer], sheet.prescribed]
    cd = np.r_[solution[inner], sheet.prescribed]
    return sheet.weights @ (cd - ca), ca, cd, residual


def power(sheet, c, epsilon=1):
    """Air radiation or spurious outgoing wave from interior equivalents."""
    g = sheet.contour
    k = K * np.sqrt(epsilon)
    points, j, m, _, w = sampled(g, c[:, None], 10)
    mu, weights = roots_legendre(24)
    side = np.sqrt(1 - mu**2)[:, None]
    r, z = points.reshape(-1, 2).T
    phase = np.exp(1j * k * mu[:, None] * z)
    b0 = phase * j0(k * side * r)
    b1 = phase * 1j * j1(k * side * r)
    jr, jz = ((j[..., 0] * g.tangent[:, axis, None]).ravel() for axis in range(2))
    radiation = mu * (b1 @ jr) - side[:, 0] * (b0 @ jz) + np.sqrt(epsilon) * (b1 @ m.ravel())
    field = -1j * ETA * K / (4 * pi) * radiation
    flux = (
        ETA
        / (4 * pi)
        * np.sum((j[..., 0].conj() * m[..., 0]).real / (points[..., 0] * g.length[:, None] * w))
    )
    return pi * np.sqrt(epsilon) / ETA * (weights @ abs(field) ** 2), flux


def solve(m, x):
    sheet = outline(m, x)
    air = surface(sheet.contour)
    dielectric = surface(sheet.contour, EPSILON)
    y, ca, cd, res = transmission(sheet, air, dielectric)
    ghost = transmission(sheet, air, air)[0]
    plain, current = bare(sheet, air)
    radiation, flux = power(sheet, ca)
    leak, loss = power(sheet, cd, EPSILON)
    return (
        dict(
            x=x,
            panels=sheet.contour.count,
            unknowns=len(air) - 1 + len(sheet.contact),
            G_mS=1000 * y.real,
            B_mS=1000 * y.imag,
            air_G_mS=1000 * plain.real,
            air_B_mS=1000 * plain.imag,
            transparent_error_mS=1000 * abs(ghost - plain),
            radiated_mW=1000 * radiation,
            air_balance=2 * radiation / y.real - 1,
            air_flux=2 * flux / y.real + 1,
            material_flux=2 * loss / y.real,
            material_leak=2 * leak / y.real,
            residual=res,
        ),
        sheet,
        ca,
        cd,
        current,
    )
