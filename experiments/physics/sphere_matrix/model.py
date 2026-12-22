"""Compare two homogeneous-sphere load operators on the same Antsolve wire."""

from dataclasses import dataclass, replace

import numpy as np
from scipy import sparse

from ..boundary import Body, sphere
from ..mie import fields, wire
from ..mie.sphere import _features
from ..reflector import model as reflector
from ..reflector.study import line_elements

RADIUS = wire.RADIUS
K = wire.K
ETA = wire.ETA
EPS = 4 - 0.2j
CENTERS = {
    "far": wire.CENTER,
    "side": np.array([-0.045, 0.025, 0.155]),
    "tip": np.array([0.0, 0.0, 0.300]),
}


def fixture(case, subdivisions=1, *, align=True, tilt=0.0):
    """Put the sphere at the origin. Return wire and direction of sphere motion."""
    metal = reflector.assemble(subdivisions, plate=0)
    center = CENTERS[case]
    if case == "tip":
        frame = np.diag([1.0, -1.0, -1.0])
        motion = np.array([0.0, 0.0, 1.0])
    else:
        p = np.r_[-center[:2] / np.linalg.norm(center[:2]), 0.0]
        axial = np.array([0.0, 0.0, 1.0])
        frame = np.stack((axial, np.cross(p, axial), p))
        motion = np.array([1.0, 0.0, 0.0])
    if not align:
        frame = np.eye(3)
    if tilt:
        c, s = np.cos(tilt), np.sin(tilt)
        frame = np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]]) @ frame
    # Rigid motion leaves the entire free-space wire equation and port unchanged.
    line = replace(
        metal.line,
        center=(metal.line.center - center) @ frame.T,
        tangent=metal.line.tangent @ frame.T,
    )
    return replace(metal, line=line), frame @ motion


def move(metal, displacement):
    """Translate the body at fixed orientation by moving the wire oppositely."""
    return replace(metal, line=replace(metal.line, center=metal.line.center - displacement))


def samples(metal, order):
    """Positions, real directions and weighted sinusoidal tests with lengths in m."""
    line = metal.line
    s = line.samples(metal.k, order)
    n = len(s)
    j = s[:, :, 3:12].reshape(n, order, 3, 3)
    w = np.einsum("iqpa,ia->iqp", j, line.tangent)
    local = sparse.bsr_matrix((w, np.arange(n), np.arange(n + 1)))
    test = (local @ line.trial).T.tocsr()
    return s[:, :, :3].reshape(-1, 3), np.repeat(line.tangent, order, axis=0), test


def ring_offsets(metal, rings):
    """Azimuthal samples on the 1 mm radius straight wire, or its centerline."""
    if rings < 1:
        raise ValueError("expected at least one sample")
    if rings == 1:
        return np.zeros((1, 3))
    u = metal.line.tangent[0]
    v = np.cross(u, np.eye(3)[np.argmin(abs(u))])
    v /= np.linalg.norm(v)
    phi = 2 * np.pi * np.arange(rings)[:, None] / rings
    return 0.001 * (np.cos(phi) * v + np.sin(phi) * np.cross(u, v))


def waves(metal, degree=48, order=12, rings=1):
    """Project outgoing waves first. rings=1 is the centerline in both directions."""
    p, u, test = samples(metal, order)
    offsets = ring_offsets(metal, rings)
    if rings > 1:
        p = (p[:, None, :] + offsets).reshape(-1, 3)
        u = np.repeat(u, rings, axis=0)

    def project(field):
        return test @ field.reshape(test.shape[1], rings, -1).mean(axis=1)

    return [(project(tm), project(te)) for tm, te in _features(K, RADIUS, p, u, degree, ETA)]


@dataclass
class Feed:
    bare: complex
    shift: complex
    frozen: complex
    current: np.ndarray
    left: np.ndarray

    def slope(self, derivative):
        return self.left @ derivative @ self.current


def solve(metal, correction):
    """Peak 1 V drive. Rescale left and right solutions to unit port current."""

    def pair(z):
        x = np.linalg.solve(z, metal.v)
        value = 1 / (metal.v @ x)
        return value, value * x, value * np.linalg.solve(z.T, metal.v)

    bare, x0, left0 = pair(metal.Z)
    loaded, x, left = pair(metal.Z + correction)
    return Feed(bare, loaded - bare, left0 @ correction @ x0, x, left)


def mie(metal, projected, eps=EPS):
    """Scattering part of the wire impedance matrix in ohms, plus its εr slope."""
    return wire.correction(projected, eps, len(metal.v))


def direct_far(metal, current, unit):
    """Wire r E exp(jkr) in volts, referred to the sphere center."""
    p, moments = line_elements(metal, current, 6)
    f = np.exp(1j * metal.k * (unit @ p.T)) @ moments
    transverse = f - unit * (unit * f).sum(axis=1, keepdims=True)
    return -1j * metal.k * ETA / (4 * np.pi) * transverse


def budget(metal, current, projected, eps=EPS):
    """Unscaled interface solution for the centerline current."""
    moments = [np.array([current @ tm, current @ te]) for tm, te in projected]
    return fields.observe(K, RADIUS, eps, ETA, moments, lambda u: direct_far(metal, current, u))


def mesh(level, *, stretch=2.0, shape="local", order=10, degree=5):
    """Grade a sphere toward +z and control the volume error of flat panels."""
    base = sphere(np.zeros(3), 1.0, level, K)
    u, faces = np.unique(base.xyz.reshape(-1, 3), axis=0, return_inverse=True)
    faces = faces.reshape(-1, 3)
    # tan(theta'/2) = tan(theta/2)/stretch. Connectivity stays fixed.
    z = u[:, 2].copy()
    a, b = stretch**2 + 1, stretch**2 - 1
    u[:, :2] *= (2 * stretch / (a + b * z))[:, None]
    u[:, 2] = (a * z + b) / (a + b * z)
    x, y, z = np.moveaxis(u[faces], 1, 0)
    det = (x * np.cross(y, z)).sum(axis=1)
    if (det <= 0).any():
        raise ValueError("inverted triangles")
    if shape == "local":
        # Match each triangle's desired radial scale in logarithms, averaged
        # over the incident spherical areas. No material or field data enter.
        omega = 2 * np.arctan2(det, 1 + (x * y + y * z + z * x).sum(axis=1))
        log_scale = np.log(2 * omega / det) / 3

        def sum_adjacent(values):
            return np.bincount(faces.ravel(), np.repeat(values, 3))

        scale = np.exp(sum_adjacent(omega * log_scale) / sum_adjacent(omega))
    elif shape in ("inscribed", "global"):
        scale = np.ones(len(u))
    else:
        raise ValueError("unknown shape")
    if shape != "inscribed":
        volume = (det @ np.prod(scale[faces], axis=1)) / 6
        scale *= (4 * np.pi / (3 * volume)) ** (1 / 3)
    return Body((RADIUS * scale[:, None]) * u, faces, K, order=order, degree=degree)


def incident(metal, body, order=12):
    """Test independently integrated wire E and H on the RWG basis."""
    e, h = reflector.fields(metal, body.points, order)
    return body.test(e.reshape(-1, 3, metal.nwire), h.reshape(-1, 3, metal.nwire))


def pmchwt(metal, body, eps=EPS, order=12, rings=1):
    """Schur correction, all incident tests and the two solved boundary currents."""
    if rings == 1:
        c = incident(metal, body, order)
    else:
        offsets = ring_offsets(metal, rings)
        c = sum(incident(move(metal, -x), body, order) for x in offsets) / rings
    q = body.solve(eps, c)
    return body.reaction(c, q), c, q


def direct(metal, body, q, order=14):
    """Return each solved column to the wire by electric potentials, no reciprocity."""
    p, u, test = samples(metal, order)

    def project(source):
        e, _ = body.potentials(source, p, cutoff=6)
        return -(test @ (u * e).sum(axis=1))

    return np.column_stack([project(column) for column in q.T])
