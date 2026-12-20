"""Global radiation and local Poynting checks for three separated objects."""

import numpy as np
from scipy import sparse

from ...bends import rwg
from ..reflector import model
from ..reflector.study import line_elements
from ..volume import wave
from .coupling import Volume
from .interpolate import CENTER, ETA, SIDE, grid


def _metal_sources(m, current):
    if hasattr(m, "line"):
        yield line_elements(m, current[: m.nwire], 6)
        if m.sheet:
            edges = (m.sheet.inc @ current[m.nwire :]).reshape(-1, 3)
            yield rwg.elements(m.sheet.mesh, edges)
    else:
        yield rwg.elements(m.mesh, (m.inc @ current).reshape(-1, 3))


def metal_far(m, current, directions):
    """Integrate current with a separate quadrature from matrix assembly."""
    f = np.zeros_like(directions, complex)
    for x, j in _metal_sources(m, current):
        for i in range(0, len(f), 32):
            sl = slice(i, i + 32)
            f[sl] += np.exp(1j * m.k * (directions[sl] @ x.T)) @ j
    transverse = f - (directions * f).sum(axis=1)[:, None] * directions
    return (-1j * m.k * ETA / (4 * np.pi)) * transverse


def radiation(block, result, order=10):
    d, w = wave.sphere_rule(order)
    if isinstance(block, Volume):
        moment, _ = result.state
        scattered = wave.far(block.cube, moment, d)
        scattered *= np.exp(1j * block.cube.k * (d @ block.center))[:, None]
    else:
        scattered = block.body.far(result.state, d)
    reference = metal_far(result.metal.model, result.current, d)

    def watts(field):
        return w @ (abs(field) ** 2).sum(axis=1) / (2 * ETA)

    feed, absorbed = 0.5 * (1 / result.z).real, block.watts(result)
    metal, cube, total = (watts(f) for f in (reference, scattered, reference + scattered))
    return dict(
        feed_W=feed,
        metal_W=metal,
        cube_W=cube,
        cross_W=total - metal - cube,
        radiated_W=total,
        loss_W=absorbed,
        imbalance=(total + absorbed - feed) / feed,
    )


def box(n, half_width):
    """Gauss nodes and vector area weights on six outward-oriented faces."""
    x, w = np.polynomial.legendre.leggauss(n)
    pts, ds = [], []
    for sign in (1, -1):
        pos = grid([sign], x, x)
        weight = sign * np.outer(w, w).ravel()
        for axis in range(3):
            pts.append(np.roll(pos, axis, axis=1))
            ds.append(weight[:, None] * np.eye(3)[axis])
    return CENTER + half_width * np.vstack(pts), half_width**2 * np.vstack(ds)


def _moments(cube, moment, n):
    """One equivalent point-current rule per voxel, for exterior fields only."""
    offsets, weights = wave._sources(n)
    pts = cube.points[:, None, :] + cube.h * offsets
    samples = np.zeros((*pts.shape[:2], 15))
    samples[:, :, :3] = pts
    samples[:, :, 3:12] = weights[:, None] * np.eye(3).ravel()
    return [(samples, sparse.csr_matrix(moment.reshape(-1, 1)))]


def projected(k, sources, obs, *, separate=False):
    """Evaluate summed current on the physical metal or inside the cube."""
    n = sum(t.shape[1] for _, t in sources)
    e, h = model._project(k, sources, obs, n, True, True)
    if separate:
        return e.reshape(-1, 3, n), h.reshape(-1, 3, n)
    return e.sum(axis=1).reshape(-1, 3), h.sum(axis=1).reshape(-1, 3)


def flux(block, result, *, half_width=0.054, face=14, conductor=10, cell=2):
    """Raw inward flux. Report residual of the incident field separately."""
    if not SIDE / 2 < half_width < 0.074:
        raise ValueError("the closed surface must enclose only the block")
    x, ds = box(face, half_width)
    m = result.metal.model
    line = m.line
    sources = [
        (
            line.samples(m.k, conductor),
            sparse.csr_matrix((line.trial @ result.current[: m.nwire])[:, None]),
        )
    ]
    if m.sheet:
        t = m.sheet.inc @ result.current[m.nwire :]
        sources.append((m.sheet.samples(conductor), sparse.csr_matrix(t[:, None])))
    ep, hp = projected(m.k, sources, x, separate=True)
    e0, h0 = ep.sum(axis=2), hp.sum(axis=2)
    if isinstance(block, Volume):
        ev, hv = projected(m.k, _moments(block.cube, result.state[0], cell), x - block.center)
    else:
        ev, hv = block.body.potentials(result.state, x)

    def inward(e, h):
        return -0.5 * (ds * np.cross(e, h.conj()).real).sum()

    incident = inward(e0, h0)
    total = inward(e0 + ev, h0 + hv)
    return dict(
        half_m=half_width,
        face=face,
        conductor=conductor,
        cell=cell if isinstance(block, Volume) else "",
        incident_W=incident,
        scattered_W=inward(ev, hv),
        inward_W=total,
        omitted_sheet_W=inward(ep[:, :, 0] + ev, hp[:, :, 0] + hv),
    )


def interior(block, result, order):
    """Independent Joule integral using PMCHWT fields inside the block."""
    x, w = np.polynomial.legendre.leggauss(order)
    xyz = CENTER + (SIDE / 2) * grid(x, x, x)
    weight = np.prod(grid(w, w, w), axis=-1) * (SIDE / 2) ** 3
    e, _ = block.body.potentials(result.state, xyz, interior=1 + block.chi)
    sigma = -block.chi.imag * block.body.k / ETA
    return 0.5 * sigma * (weight @ (abs(e) ** 2).sum(axis=1))
