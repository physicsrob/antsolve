"""Historical NEC-2 wire and surface interactions.

The dense operator uses observation rows and source columns. Each patch adds
two columns in (T1,T2) order and two magnetic tests in (-T2,-T1) order,
including the orientation of the normal. Lengths inside the operator are
in wavelengths. Surface current coefficients are in A/m.
"""

from dataclasses import dataclass

import torch

from .near import _magnetic
from .wire import dot


@dataclass(frozen=True)
class PatchGeometry:
    center: torch.Tensor  # (m,3)
    tangent: torch.Tensor  # (m,2,3)
    area: torch.Tensor  # (m,)
    tests: torch.Tensor  # (m,2,3)
    aspect: tuple[float | None, ...] = ()

    @classmethod
    def from_model(cls, patches, wavelength, algebra):
        arr = algebra.arr
        t = arr([(p.t1, p.t2) for p in patches])
        sign = arr([p.sign for p in patches])
        return cls(
            arr([p.center for p in patches]) / wavelength,
            t,
            arr([p.area for p in patches]) / wavelength**2,
            -sign[:, None, None] * t.flip(1),
            tuple(p.aspect for p in patches),
        )

    def currents(self, coefficients):
        """CABC converts the last 2m solved coefficients to m Cartesian triples."""
        return (coefficients.reshape(-1, 2, 1) * self.tangent).sum(1)


def _direct_and_image(plan):
    yield 1, plan.alg.arr((1, 1, 1))
    if plan.ground != -1:
        yield -1, plan.alg.arr((1, 1, -1))


def _reflect(plan, g, delta, field, *, magnetic):
    """Finite-ground image before its minus sign. H interchanges TE and TM.

    UNERE, HINTG and HSFLD all use these reflection coefficients even when
    the wire-to-wire EFLD calculation uses a SOMNEC table. Field has shape
    (observations, sources, components, xyz).
    """
    x, y, z = delta.unbind(-1)
    xy2 = x * x + y * y
    off = xy2 > 1e-12
    radius = torch.sqrt(torch.where(off, xy2, 1.0))
    transverse = (torch.stack((-y, x, x * 0), -1) / radius[..., None]) * off[..., None]
    cosine = torch.where(off, z / torch.sqrt(radius**2 + z**2), 1.0)
    tm, te = plan.reflection(g, cosine, pairwise=True)
    along, across = (te, tm) if magnetic else (tm, te)
    v = transverse[..., None, :]
    return (
        along[..., None, None] * field
        + ((across - along)[..., None] * dot(field, v))[..., None] * v
    )


def _patch_fields(plan, g, p, points, *, magnetic):
    """Return direct and reflected patch responses to both tangents."""
    for sign, flip in _direct_and_image(plan):
        delta = points[:, None] - p.center * flip
        tangent = p.tangent * flip
        if magnetic:
            values = _patch_magnetic(delta, tangent[None], p.area, plan.profile)
        else:
            values = _patch_electric(delta, tangent, p.area, plan.profile)
        if sign < 0 and plan.ground != 1:
            values = _reflect(plan, g, delta, values, magnetic=magnetic)
        yield sign, values


def _patch_electric(delta, tangent, area, profile):
    """UNERE. Point-dipole E for both source tangents, including the area."""
    r2 = dot(delta, delta)
    valid = r2 > 1e-20
    r2 = torch.where(valid, r2, 1.0)
    r = torch.sqrt(r2)
    kr = profile.two_pi * r
    e = -1j * torch.exp(-1j * kr) * (profile.patch_electric_scale * area * valid) / (r2 * r)
    q1 = (kr**2 - 1 - 1j * kr) * e
    q2 = (3 - kr**2 + 3j * kr) * e / r2
    product = q2[..., None] * dot(delta[..., None, :], tangent)
    return q1[..., None, None] * tangent + product[..., None] * delta[..., None, :]


def _patch_magnetic(delta, tangent, area, profile):
    """HINTG. The direct self field is omitted here and tested separately."""
    r2 = dot(delta, delta)
    valid = r2 >= 1e-20
    r2 = torch.where(valid, r2, 1.0)
    r = torch.sqrt(r2)
    kr = profile.two_pi * r
    gamma = -(1 + 1j * kr) * torch.exp(-1j * kr) * (area * valid) / (profile.four_pi * r2 * r)
    return gamma[..., None, None] * torch.linalg.cross(delta[..., None, :], tangent)


def _contact(plan, g, p, i, j):
    """PCINT. Integrate a joined face on NEC's 10 by 10 midpoint grid.

    j is the first of the four children in (+,+), (-,+), (-,-), (+,-)
    order. The regular weights interpolate both tangent currents. The ninth
    component multiplies the current at the connected end of the wire.
    """
    d = torch.sqrt(p.area[j]) / 2
    ds = 4 * d / 10
    shifts = 2 * d - (torch.arange(10, device=d.device, dtype=d.dtype) + 0.5) * ds
    u, v = (x.flatten() for x in torch.meshgrid(shifts, shifts, indexing="ij"))
    t1, t2 = p.tangent[j]
    centers = p.center[j] + (u - d)[:, None] * t1 + (v - d)[:, None] * t2
    field = _patch_electric(g.center[i] - centers, p.tangent[j], ds**2, plan.profile)
    tests = dot(g.direction[i], field)
    weights = (
        torch.stack(
            ((d + u) * (d + v), (d - u) * (d + v), (d - u) * (d - v), (d + u) * (d - v)), -1
        )
        / p.area[j]
    )
    scale = 1 / (2 * plan.profile.two_pi * d)
    denom = (u * u + v * v) * plan.profile.two_pi
    a, b, c, e = weights.unbind(-1)
    f1 = u / denom - (a - b - c + e) * scale
    f2 = v / denom - (a + b - c - e) * scale
    singular = (tests[:, 0] * f1 + tests[:, 1] * f2).sum()
    return (weights[:, :, None] * tests[:, None]).sum(0), singular


def _endpoint(plan, g, basis, i, side):
    """Value of the segment's own basis at the joined end, including self-links."""
    angle = plan.profile.pi * g.length[i] * side
    sn, cs = torch.sin(angle), torch.cos(angle)
    return side * sum((a[i] + b[i] * sn + c[i] * cs) * (j[i] == i) for j, a, b, c in basis)


def _wire_patch(plan, g, p, rows, basis, correction):
    """CMSW. Electric field of patches tested along wire directions."""
    result = 0
    for sign, field in _patch_fields(plan, g, p, g.center[rows], magnetic=False):
        block = dot(g.direction[rows, None, None], field)
        if sign == 1:
            for segment, side, first in plan.m.patch_connections:
                i, j = segment - 1, first - 1
                if rows.start <= i < rows.stop:
                    projections, singular = _contact(plan, g, p, i, j)
                    block[i - rows.start, j : j + 4] = projections
                    correction[i] = singular * _endpoint(plan, g, basis, i, side)
        result = result + sign * block
    return result.flatten(1)


def _patch_wire_fields(plan, g, p, rows):
    """Magnetic patch tests of unit constant, sine and cosine wire currents."""
    for sign, flip in _direct_and_image(plan):
        direction = g.direction * flip
        delta = p.center[rows, None] - g.center * flip
        z = dot(delta, direction)
        perp = delta - z[..., None] * direction
        rho = torch.linalg.vector_norm(perp, dim=-1)
        # HSFLD sets the three contributions to zero on a segment axis.
        off = rho > 1e-10
        radius = torch.where(off, rho, 1.0)
        unit = torch.linalg.cross(direction[None], perp / radius[..., None])
        if sign < 0 and plan.ground != 1:
            # A wire source uses HSFLD, including a radial screen. Patch
            # sources in HINTG/UNERE always use the underlying medium.
            transverse, tm, te = plan.image_factors(
                g, delta, torch.linalg.vector_norm(delta, dim=-1)
            )
            unit = (
                te[..., None] * unit + ((tm - te) * dot(unit, transverse))[..., None] * transverse
            )
        tests = dot(p.tests[rows, :, None], unit[:, None]) * (sign * off[:, None])
        a, b, c = (
            (tests * h[:, None]).flatten(0, 1)
            for h in _magnetic(z, radius, g.length / 2, plan.profile)
        )
        yield a, b, c


def _patch_wire(plan, g, p, rows, basis):
    """CMWS. Apply the same wire basis used in the electric equations."""
    result = 0
    for a, b, c in _patch_wire_fields(plan, g, p, rows):
        for j, aa, bb, cc in basis:
            result = result + a[:, j] * aa + b[:, j] * bb + c[:, j] * cc
    return result


def _patch_patch(plan, g, p, rows):
    """CMSS. Test H and apply the two opposite jump terms to each self block."""
    result = 0
    for sign, field in _patch_fields(plan, g, p, p.center[rows], magnetic=True):
        result = result + sign * dot(p.tests[rows, :, None, None], field[:, None])
    ids = torch.arange(len(p.center), device=p.center.device)
    jump = plan.alg.arr(((-0.5, 0), (0, 0.5)))
    result = result + (ids[rows, None] == ids)[:, None, :, None] * jump[:, None, :]
    return result.flatten(0, 1).flatten(1)


def assemble(plan, g, basis, wires, p, tile=64):
    """Complete the wire matrix with all three blocks for a mixed solve."""
    if tile < 1:
        raise ValueError("tile size must be positive")

    def slices(count):
        return (slice(i, i + tile) for i in range(0, count, tile))

    if not plan.n:
        return torch.cat([_patch_patch(plan, g, p, r) for r in slices(len(p.center))])
    basis = plan.matrix_basis(basis)
    correction = wires.new_zeros(len(g.center))
    upper = torch.cat(
        [_wire_patch(plan, g, p, r, basis, correction) for r in slices(len(g.center))]
    )
    if plan.m.patch_connections:
        wires = wires + torch.diag(correction)
    lower = torch.cat(
        [
            torch.cat((_patch_wire(plan, g, p, r, basis), _patch_patch(plan, g, p, r)), 1)
            for r in slices(len(p.center))
        ]
    )
    return torch.cat((torch.cat((wires, upper), 1), lower))


def field(plan, g, p, currents, theta, phi):
    """FFLDS patch contribution to complex rE, in volts, at each direction."""
    st, ct = torch.sin(theta), torch.cos(theta)
    sp, cp = torch.sin(phi), torch.cos(phi)
    radial = torch.stack((st * cp, st * sp, ct), -1)
    t = torch.stack((ct * cp, ct * sp, -st), -1)
    u = torch.stack((-sp, cp, sp * 0), -1)
    field = 0
    for sign, flip in _direct_and_image(plan):
        direction = radial * flip
        phase = torch.exp(1j * plan.profile.two_pi * (direction @ p.center.T))
        vector = (phase * p.area) @ currents
        transverse = dot(direction, vector)[..., None] * direction - vector
        if sign < 0 and plan.ground != 1:
            tm, te = plan.reflection(g, ct)
            transverse = (
                tm[..., None] * transverse + ((te - tm) * dot(u, transverse))[..., None] * u
            )
        field = field + sign * flip * transverse
    scale = 1j * plan.profile.patch_radiation_scale * g.wavelength
    return scale * dot(field, t), scale * dot(field, u)


def near_field(plan, g, p, currents, points, *, magnetic):
    """NEFLD or NHFLD contribution in V/m or A/m from Cartesian surface currents."""
    weights = dot(currents[:, None], p.tangent)
    positions = plan.alg.arr(points) / g.wavelength
    result = 0
    for sign, field in _patch_fields(plan, g, p, positions, magnetic=magnetic):
        result = result + sign * (field * weights[..., None]).sum((1, 2))
    return result
