"""Open polygonal sheets and nested signed edge-current spaces."""

import numpy as np
from scipy import linalg, sparse

from ...bends import facets, fields, geometry, rwg


def elbow(level, sides, radius_mm):
    """Ring-major numbering keeps edge signs fixed when the radius moves."""
    if level < 1 or sides < 4 or sides % 4:
        raise ValueError("use a positive level and a multiple of four sides")
    t = geometry.bend(level, radius=radius_mm / 1000, arcs=4 * level)
    i = np.r_[np.arange(t.n), t.n - 1]
    p, _, a, b = t.frame(i, np.r_[np.zeros(t.n), 1.0])
    phi = 2 * np.pi * np.arange(sides)[:, None] / sides
    ring = p[:, None] + t.a * (a[:, None] * np.cos(phi) + b[:, None] * np.sin(phi))
    start = np.arange(t.n * sides).reshape(-1, sides)
    end = np.roll(start, -1, axis=1)
    cell = np.stack((start, end, end + sides, start + sides), axis=-1)
    triangles = cell[..., [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)
    drive = np.repeat(t.drive[:, None] * t.tangent, 2 * sides, axis=0)
    arc = np.flatnonzero(t.curvature[:, 0])
    return facets.Mesh(ring.reshape(-1, 3), triangles, drive, t.hz), arc


def fan(level, sides, angle):
    """Expose two nested interfaces, 1.5 and 3 mm down every branch."""
    sheet = facets._Sheet(level, sides, False, False)
    a = 0.0005
    x, _, z = np.eye(3)
    beta = np.deg2rad(angle)
    if not 0 < angle < 180 or a >= 0.0015 * np.tan(min(beta, np.pi - beta) / 2):
        raise ValueError("the seam must stop before the first perpendicular ring")
    bands, cuts = [], []
    for sign in (-1, 1):
        node = 0.010 * sign * x
        main = sign * x
        short = main * np.cos(beta) + z * np.sin(beta)
        arms = (main, short, -main)
        for j, (axis, length, count) in enumerate(zip(arms, (0.240, 0.115, 0.005), (10, 6, 1))):
            others = arms[:j] + arms[j + 1 :]
            rim = facets._seam(sheet.ring(node, axis, a), node, axis, others)
            if sign == 1:
                cuts.append(len(bands) + 2 * level)
            for zone, distance in enumerate((0.0015, 0.003, length)):
                end = sheet.ring(node + distance * axis, axis, a)
                n = count if zone == 2 else 1
                sheet.line(rim, end, n, graded=zone == 2 and j < 2)
                bands.extend([zone] * (n * level))
                rim = end
    sheet.line(sheet.ring(-0.005 * x, x, a), sheet.ring(0.005 * x, x, a), 2, field=x / 0.010)
    bands.extend([2] * (2 * level))
    return sheet.finish(), np.array(bands), np.array(cuts)


def projection(inc, sides, m, free=None):
    """Restrict intact groups only. Leave a unique column for every other edge."""
    m = np.asarray(m, int)
    if np.any((m < 0) | (2 * m >= sides)):
        raise ValueError("angular order aliases on this polygon")
    labels = (inc @ np.arange(1, inc.shape[1] + 1)).astype(int).reshape(-1, sides, 6)
    order = np.broadcast_to(m, (len(labels),))
    if free is not None:
        labels, order = labels[~free], order[~free]
    used = np.zeros(inc.shape[1], bool)
    groups = []
    blocks = []
    # The lower order wins at either end of an enriched interval.
    for band in np.argsort(order, kind="stable"):
        basis = fields.modes(2 * np.pi * np.arange(sides) / sides, order[band])
        basis /= np.linalg.norm(basis, axis=0)
        for row in labels[band].T:
            if not row.any():
                continue
            idx = abs(row) - 1
            if (idx < 0).any() or len(np.unique(idx)) != sides:
                raise ValueError("partial ring")
            if used[idx].all():
                continue
            if used[idx].any():
                raise ValueError("seams must remain free")
            groups.append(row)
            used[idx] = True
            blocks.append(basis)
    lift = sparse.block_diag(blocks + [sparse.eye((~used).sum())], format="csr")
    order = np.r_[np.ravel(groups), 1 + np.flatnonzero(~used)].astype(int)
    reverse = np.argsort(abs(order))
    return sparse.diags(np.sign(order[reverse])) @ lift[reverse]


def solve(system, p):
    """Use the identical real lift for trial, testing and excitation."""
    k, inc, matrix, rhs = system
    a = p.T @ (matrix @ p)
    b = p.T @ rhs
    coeff = linalg.solve(a, b, assume_a="sym")
    residual = np.linalg.norm(a @ coeff - b) / np.linalg.norm(b)
    edge = p @ coeff
    current = rwg.Currents(k, 1 / (b @ coeff), residual, len(coeff), (inc @ edge).reshape(-1, 3))
    return current, edge


def junction(mesh, current, sides, cuts, level):
    """Report outward branch currents and charge inside three 3 mm cuts."""
    out = current.outgoing.reshape(-1, sides, 2, 3)
    # The inward edge of a band's first triangle is opposite its last vertex.
    flows = -out[cuts, :, 0, 2].sum(axis=1)
    enclosed = cuts[:, None] - 1 - np.arange(2 * level)
    charge = -out[enclosed].sum() / (2j * np.pi * mesh.hz)
    return flows, charge
