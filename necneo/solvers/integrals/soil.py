"""Receiver-dependent field corrections on a finite ground plane."""

from functools import partial

import torch

from ..sinusoidal import K
from . import table
from .edges import basis
from .source import field
from .windows import clipped, intersections, points, radial, roots


def _screen(plan, g, image):
    """Intersections of the specular point with the edge of a radial screen."""
    screen = plan.screen
    if screen is None:
        return ()
    r2 = screen.length**2 - (screen.count * screen.radius) ** 2
    if r2 <= 0:
        return ()
    r2 = r2 / g.wavelength.square()
    src = g.center[image.j]
    d, u = image.delta, image.u
    q = src[:, :2] * d[:, 2:] + src[:, 2:] * d[:, :2]
    v = src[:, :2] * u[:, 2:] + src[:, 2:] * u[:, :2]
    a = v.square().sum(-1) - r2 * u[:, 2].square()
    b = (q * v).sum(-1) - r2 * d[:, 2] * u[:, 2]
    c = q.square().sum(-1) - r2 * d[:, 2].square()
    return roots(a, b, c, image.S)


def _cuts(plan, g, pair):
    cuts = ()
    if plan.kh is not None:
        cuts += clipped(pair, plan.kh)
    if plan.ek:
        cuts += radial(pair, g.radius[pair.j])
    return cuts


def _test(count, owner, s, w, y):
    block = (basis(K * s) * w[:, None])[:, :, None] * y[:, None, :]
    return y.new_zeros(count, 3, 3).index_add(0, owner, block)


def reflection(plan, g, image, order=12):
    """GN 0. Apply the varying TE/TM coefficients to the test at each node."""
    d, u = image.delta, image.u
    axis = intersections(d[:, :2], u[:, :2], 1e-12, image.S)
    cuts = (*axis, *_screen(plan, g, image), *_cuts(plan, g, image))
    i, s, w = points(image, order, cuts=cuts, center=True)
    p = image.select(i)
    delta = p.delta + s[:, None] * p.u
    distance = (delta.square().sum(-1) + p.a.square()).sqrt()
    axis, tm, te = plan.image_factors(g, delta[None], distance[None], sources=p.j)
    tangent = tm[0, :, None] * p.u + ((te[0] - tm[0]) * (p.u * axis[0]).sum(-1))[:, None] * axis[0]
    y = field(plan, g, p, delta, tangent, cutoff=plan.kh, order=order)
    return -_test(len(d), i, s, w, y)


def _soil_cuts(image):
    """Receiver switches in EFLD and changes in the SOMNEC source panels."""
    d, u, v, S, _, a, _ = image
    cuts = list(intersections(d, u, 0.95, S))
    # The displacement perpendicular to the source axis controls both
    # the radius shift and the transverse taper of the table correction.
    normal = torch.linalg.cross(v, d)
    rate = torch.linalg.cross(v, u)
    az, cz = rate[:, 2], normal[:, 2]
    interior = cz.abs() < S * az.abs()
    cuts.append(torch.where(interior, -cz / torch.where(interior, az, 1.0), S))
    for gap in (1e-10, (0.95**2 / (1 - 0.95**2)) * a.square()):
        cuts.extend(intersections(normal, rate, gap, S))
    cuts.append(table.receiver_cuts(image, normal, rate))
    return cuts


def _opposite(delta, p):
    """Weight of the second radius sample, keeping its ray in the air.

    The EFLD shift is normal to both the image wire and the ray. Its
    vertical drop is constant along the source. Compare it with the
    clearance at *both* source ends. On the image axis the shift is
    horizontal, so a clamped normal length still bounds the drop.
    """
    normal = torch.linalg.cross(p.v, delta)
    drop = p.a * normal[:, 2].abs() / normal.norm(dim=1).clamp_min(1e-5)
    z, h = delta[:, 2], p.T * p.v[:, 2]
    clearance = torch.stack((z + h, z - h), dim=1)
    # Full weight above twice the drop, zero as the shifted ray meets
    # the ground. The first derivative vanishes at both limits.
    above = clearance > drop[:, None]
    ratio = drop[:, None] / torch.where(above, clearance, 1.0)
    t = torch.where(above, 2 * (1 - ratio), 0.0).clamp_max(1)
    return 0.5 * (t.square() * (3 - 2 * t)).prod(-1)


def sommerfeld(plan, image, order=12, *, paired=False):
    """GN 2. Integrate on the existing SOMNEC table and retain the Norton branch."""
    soil = plan.sommerfeld
    i, s, w = points(image, order, cuts=_soil_cuts(image), center=True, norton=True)
    p = image.select(i)
    delta = p.delta + s[:, None] * p.u
    integrate = partial(table.integrate, order=order)

    def sample(radius):
        # The radius is signed only for the transverse shift. Both rays
        # preserve the source projection and the same squared distance.
        return soil.correction(delta, p.v, radius, 2 * p.T, source_integral=integrate)

    y = sample(p.a)
    if paired:
        # One-sided EFLD selects the upward normal. At vertical-plane
        # alignment that choice flips with wire order. Sample both
        # normals to cancel the odd variation in the displacement.
        weight = _opposite(delta, p)
        other = sample(torch.where(weight > 0, -p.a, p.a))
        y = y + weight[:, None, None] * (other - y)
    a, b, c = (y * p.u[:, None, :]).sum(-1).unbind(-1)
    return -_test(len(image.S), i, s, w, torch.stack((a, b, c - a), -1))
