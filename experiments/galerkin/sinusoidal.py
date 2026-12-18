"""Change only the tests on the NEC trial functions in a common reduced kernel."""

from dataclasses import dataclass
from functools import lru_cache
from math import ceil, pi

import numpy as np
import torch

from necneo.kernels import NEC2, Geometry, Plan
from necneo.kernels.electric import current_element, electric

K = NEC2.two_pi


@dataclass(frozen=True)
class Solution:
    matrix: torch.Tensor
    rhs: torch.Tensor
    coeff: torch.Tensor
    abc: tuple[torch.Tensor, torch.Tensor, torch.Tensor]


@lru_cache(maxsize=32)
def _legendre(order):
    # Cache quadrature values only. A tensor created during an inference-only
    # mesh search cannot be saved for backward on a later design step.
    return np.polynomial.legendre.leggauss(order)


def _rule(order, device):
    x, w = _legendre(order)
    return torch.as_tensor(x, device=device), torch.as_tensor(w, device=device)


def _line(z, rho, h, x0, x1, r0, r1, order):
    """Integral of exp(-ikR)/R along a straight source segment in wavelengths."""
    # Integrate 1/R and the first three odd powers of R exactly. This leaves
    # a smooth remainder even for the 2 m segments of the 1 mm radius doublet.
    rho2 = rho.square()
    static = torch.asinh(x1 / rho) - torch.asinh(x0 / rho)
    i1 = (x1 * r1 - x0 * r0 + rho2 * static) / 2
    i3 = (x1 * r1**3 - x0 * r0**3 + 3 * rho2 * i1) / 4
    i5 = (x1 * r1**5 - x0 * r0**5 + 5 * rho2 * i3) / 6
    exact = static - K**2 / 2 * i1 + K**4 / 24 * i3 - K**6 / 720 * i5
    nodes, weights = _rule(order, z.device)
    r = ((h[:, None] * nodes - z[..., None]).square() + rho2[..., None]).sqrt()
    q = K * r
    q2 = q.square()
    real = q2 * (0.5 + q2 * (-1 / 24 + q2 / 720)) - 2 * torch.sin(q / 2).square()
    remainder = torch.complex(real, -torch.sin(q)) / r
    return exact + h * (remainder * weights).sum(-1)


def _extended(g, plan, z, rho, h, p, b, perp, v, source_order, cutoff, constant):
    """Integrate the extended source kernel on the same graded receiving tests."""

    def line(z, r, h):
        left, right = -h - z, h - z
        return _line(
            z, r, h, left, right, torch.hypot(left, r), torch.hypot(right, r), source_order
        )

    pairs = electric(
        z,
        rho,
        h,
        False,
        cutoff,
        plan.profile,
        radius=g.radius,
        ek_ends=plan.ek_ends,
        line_integral=line,
    )
    a, sine, cosine = (-(p * ez + b / rho * er) for ez, er in pairs)
    tested = torch.stack((a, sine, cosine - a), -1)
    if constant:
        ez, er = pairs[0]
        return tested, ez[..., None] * v + (er / rho)[..., None] * perp
    return tested


def _response(g, i, s, source_order, *, image_plan=None, kernel=None, cutoff=None, constant=False):
    """Minus lambda E_t for unit local 1, sin(kt), cos(kt)-1 currents.

    s has one row of test coordinates per observed segment. Keep segment
    endpoint terms, including the small nonzero currents on NEC's open tips.
    For GN 2, also return positive lambda E in Cartesian components for
    the constant current. ROM2 uses its norm before tangential projection.
    """
    u = g.direction[i, None, None, :]
    src, v = g.center, g.direction
    if image_plan is not None:
        flip = src.new_tensor([1.0, 1.0, -1.0])
        src, v = src * flip, v * flip
    delta = g.center[i, None, None, :] - src + s[..., None, None] * u
    z = (v * delta).sum(-1)
    perp = delta - z[..., None] * v
    rho2 = perp.square().sum(-1) + g.radius[i, None, None].square()
    if image_plan is not None and image_plan.ground == 0:
        # The symmetric GN 0 reflection tensor acts on the receiving
        # tangent at each test point, after locating it on the actual wire.
        unit, tm, te = image_plan.image_factors(g, delta, (z.square() + rho2).sqrt())
        u = tm[..., None] * u + ((te - tm) * (u * unit).sum(-1))[..., None] * unit
    p = (u * v).sum(-1)
    b = (perp * u).sum(-1)
    h = g.length / 2
    if kernel is not None and kernel.ek:
        return _extended(
            g, kernel, z, rho2.sqrt(), h, p, b, perp, v, source_order, cutoff, constant
        )
    sin, cos = torch.sin(K * h), torch.cos(K * h)
    cm1 = -2 * torch.sin(0.5 * K * h).square()
    x0, x1 = -h - z, h - z
    r0, r1 = (x0.square() + rho2).sqrt(), (x1.square() + rho2).sqrt()
    line = _line(z, rho2.sqrt(), h, x0, x1, r0, r1, source_order)
    a = K**2 * p * line
    if constant:
        vector = (K**2 * line)[..., None] * v
    bs = 0
    dc = -a
    for side, x, r in ((-1, x0, r0), (1, x1, r1)):
        phase = torch.exp(-1j * K * r)
        green = phase / r
        d = -(1 + 1j * K * r) * green / r.square()
        radial = green + x.square() * d
        a = a + side * (p * x - b) * d
        if constant:
            vector = vector + side * (x[..., None] * v - perp) * d[..., None]
        bs = bs + p * (sin * x * d - side * K * cos * green)
        bs = bs + b / rho2 * (sin * radial - side * K * cos * x * green)
        # Rearrange cos(kt)-1 before summation to avoid cancellation in the
        # short-segment limit. G + R² d = -ik exp(-ikR).
        dc = dc + p * (K * sin * green + side * cm1 * x * d)
        dc = dc + b / rho2 * (K * sin * x * green + side * (cm1 * radial - 1j * K * phase))
    scale = 1j * NEC2.eta / (4 * pi * K)
    tested = scale * torch.stack((a, bs, dc), -1)
    if constant:
        vector = -scale * vector
    if cutoff is not None:
        # Replace the radiating source at each receiving location beyond KH.
        # A short current element has zero sine moment about its own center.
        rho = rho2.sqrt()
        r = (z.square() + rho2).sqrt()
        ez, er = current_element(z, rho, r, NEC2)
        moment = -(p * ez + b / rho * er)
        element = torch.stack(
            (moment * (2 * h), torch.zeros_like(moment), moment * (sin / NEC2.pi - 2 * h)), -1
        )
        far = (r >= cutoff)[..., None]
        tested = torch.where(far, element, tested)
        if constant:
            field = ez[..., None] * v + (er / rho)[..., None] * perp
            vector = torch.where(far, field * (2 * h[:, None]), vector)
    return (tested, vector) if constant else tested


def _cutoff_cuts(plan, g, cutoff):
    """Intersections of the observation lines with each source's KH sphere."""
    if cutoff is None:
        return None
    radius = g.radius[:, None]
    sources = [g.center]
    if plan.ground != -1:
        sources.append(g.center * g.center.new_tensor([1.0, 1.0, -1.0]))
    positions = []
    for src in sources:
        delta = g.center[:, None] - src
        u = g.direction[:, None]
        along = (delta * u).sum(-1)
        cross = (delta - along[..., None] * u).square().sum(-1) + radius.square()
        gap = cutoff**2 - cross
        valid = gap > 0
        root = torch.sqrt(torch.where(valid, gap, 1.0))
        for value in (-along - root, -along + root):
            positions.append(torch.where(valid, value, g.length[:, None]))
    return torch.cat(positions, dim=1)


def _tile(plan, g, i, s, source_order, *, cutoff=None):
    """Evaluate the wire field and separate finite-ground corrections."""
    soil = plan.sommerfeld
    direct = _response(g, i, s, source_order, kernel=plan, cutoff=cutoff, constant=soil is not None)
    if plan.ground == -1:
        return direct, None
    image = _response(
        g,
        i,
        s,
        source_order,
        image_plan=plan,
        kernel=plan,
        cutoff=cutoff,
        constant=soil is not None,
    )
    if plan.ground == 1:
        return direct - image, None
    if soil is None:
        return direct, -image

    # The image and the correction enter E with opposite signs.
    # Apply the historical source rule at *each* Galerkin quadrature point.
    direct, ed = direct
    image, ei = image
    flip = g.center.new_tensor([1.0, 1.0, -1.0])
    u = g.direction[i, None, None, :]
    delta = g.center[i, None, None, :] - g.center * flip + s[..., None, None] * u
    correction = soil.correction(
        delta,
        g.direction[None, None] * flip,
        g.radius[i, None, None],
        g.length,
        ed - soil.frati * ei,
    )
    # The correction supplies 1, sin, cos. Our last local function is cos − 1.
    a, b, c = (correction * u[..., None, :]).sum(-1).unbind(-1)
    return direct, -soil.frati * image - torch.stack((a, b, c - a), -1)


def _trial(plan, g):
    # Each column is a full NEC trial function. Normalize at its own center
    # so the expansion coefficients are in amperes and the tests are O(1).
    eye = torch.eye(plan.n, dtype=g.center.dtype, device=g.center.device)
    a, b, c = plan.currents(g, plan.basis(g), eye / g.wavelength)
    peak = (a + c).diagonal()
    return (torch.stack((a + c, b, c), -1).permute(1, 2, 0) / peak).to(torch.complex128)


def _ground_cuts(plan, g):
    """Signed receiver arclengths where the ground response changes branch."""
    if plan.sommerfeld is None and plan.screen is None:
        return None
    point = g.center[:, None]
    tangent = g.direction[:, None]
    if plan.sommerfeld is not None:
        # EFLD compares the squared distance to the image center before
        # shifting by the wire radius. Find both crossings, if present.
        ray = point - g.center * g.center.new_tensor([1.0, 1.0, -1.0])
        a = tangent.square().sum(-1)
        b = (ray * tangent).sum(-1)
        c = ray.square().sum(-1) - 0.95
    else:
        # The screen edge is a circle on the plane. The specular point
        # on a ray to receiver p is (source.z*p.xy + p.z*source.xy) / D,
        # with D = p.z + source.z. Clear D² before solving for p(s).
        screen = plan.screen
        radial2 = screen.length**2 - (screen.count * screen.radius) ** 2
        if radial2 <= 0:
            return None
        radial2 = radial2 / g.wavelength.square()
        xy, z = g.center[:, :2], g.center[:, 2:]
        q = point[..., :2] * z + point[..., 2:] * xy
        v = tangent[..., :2] * z + tangent[..., 2:] * xy
        d = point[..., 2] + g.center[:, 2]
        dz = tangent[..., 2]
        a = v.square().sum(-1) - radial2 * dz.square()
        b = (q * v).sum(-1) - radial2 * d * dz
        c = q.square().sum(-1) - radial2 * d.square()

    return _interior_roots(g, a, b, c)


def _ek_cuts(plan, g):
    """Signed receiver arclengths where EKSCX interchanges the two radii."""
    if not plan.ek or not plan.n or torch.all(g.radius == g.radius[0]):
        return None
    # All source segments of a straight span share one axis and radius.
    first = (plan.idx == 0) | (plan.wid != plan.wid.roll(1))
    center, axis = g.center[first], g.direction[first]
    sources = [(center, axis)]
    if plan.ground != -1:
        flip = center.new_tensor([1.0, 1.0, -1.0])
        sources.append((center * flip, axis * flip))
    gap = g.radius[first].square() - g.radius[:, None].square()
    cuts = []
    for center, axis in sources:
        # Project a receiver point p + s u normal to the source axis as
        # in _response. EK changes branch at |p_perp + s u_perp|² = gap.
        delta = g.center[:, None] - center
        tangent = g.direction[:, None]
        p = delta - (delta * axis).sum(-1, keepdim=True) * axis
        u = tangent - (tangent * axis).sum(-1, keepdim=True) * axis
        a, b, c = u.square().sum(-1), (p * u).sum(-1), p.square().sum(-1) - gap
        roots = _interior_roots(g, a, b, c, possible=gap > 0)
        if roots is not None:
            cuts.append(roots)
    return torch.cat(cuts, dim=1) if cuts else None


def _interior_roots(g, a, b, c, *, possible=True):
    """Solve a s² + 2 b s + c = 0 without subtractive cancellation."""
    # c / q also gives the single root in the linear screen case a = 0.
    disc = b.square() - a * c
    crossing = (disc > 0) & possible
    q = -b - torch.copysign(torch.sqrt(torch.where(crossing, disc, 1.0)), b)
    # Discard inactive roots before division, including a vanishing
    # quadratic coefficient or an axis tangent to the rim.
    outside = g.length[:, None]

    def internal(num, den):
        keep = crossing & (num.abs() < den.abs() * outside / 2)
        return torch.where(keep, num / torch.where(keep, den, 1.0), outside)

    first, second = internal(q, a), internal(c, q)
    roots = torch.cat((first, second), dim=1)
    return roots if (roots.abs() < outside / 2).any() else None


def _receiver_cuts(plan, g, cutoff):
    """Branch crossings that split panels for all sources on a receiver."""
    boundaries = (_ground_cuts(plan, g), _cutoff_cuts(plan, g, cutoff), _ek_cuts(plan, g))
    cuts = [c for c in boundaries if c is not None]
    return torch.cat(cuts, dim=1) if cuts else None


def _active_cuts(plan, geometry, count):
    """Distinct interior crossings on the saved receiving intervals."""
    cuts = _receiver_cuts(plan, geometry, plan.kh)
    if cuts is None:
        return {}
    cuts = cuts[:count]
    active = cuts.abs() < geometry.length[:count, None] / 2
    return {
        i: set(cuts[i, active[i]].tolist()) for i in active.any(dim=1).nonzero().flatten().tolist()
    }


def _grading(g):
    """Transformed half-lengths and the common number of panels per half."""
    upper = torch.asinh(0.5 * g.length[:, None] / g.radius[:, None])
    return upper, ceil(upper.detach().max().item() / 2.4)


def _observation(g, order, *, cuts=None):
    """Grade both ends and split quadrature panels at changes of kernel.

    Optional signed cut positions are measured from the center in wavelengths.
    Keep the original rule and node order for segments with no active cuts.
    """
    x, w = _rule(order, g.center.device)
    h = 0.5 * g.length[:, None]
    radius = g.radius[:, None]
    upper, panels = _grading(g)
    if cuts is not None:
        active = cuts.abs() < h
        if active.any():
            # Map the physical breakpoints into the same graded coordinate
            # as the original rule. Invalid entries pad with the last edge.
            positions = torch.where(active, cuts, h)
            signed = positions.sign() * (1 - torch.asinh((h - positions.abs()) / radius) / upper)
            edges = torch.arange(-panels, panels + 1, device=x.device, dtype=x.dtype) / panels
            edges = torch.cat((edges.expand(h.shape[0], -1), signed), dim=1).sort(1).values
            # Repeated crossings (e.g. coplanar sources) need only one panel.
            # Bound the working set by the largest number of distinct cuts.
            width = edges[:, 1:] - edges[:, :-1]
            keep = width > 0
            count = int(keep.sum(1).max())
            slot = keep.long().cumsum(1) - 1
            row = torch.arange(h.shape[0], device=x.device)[:, None].expand_as(keep)[keep]
            idx = row, slot[keep]
            mid = edges.new_zeros((len(h), count))
            half = torch.zeros_like(mid)
            half[idx] = width[keep] / 2
            mid[idx] = edges[:, :-1][keep] + half[idx]
            point = (mid[..., None] + half[..., None] * x).flatten(1)
            v = (1 - point.abs()) * upper
            s = point.sign() * (h - radius * torch.sinh(v))
            weights = (half[..., None] * w).flatten(1) * upper * radius * torch.cosh(v)
            return s, weights
    v = (x + 1 + 2 * torch.arange(panels, device=x.device)[:, None]).flatten()
    v = v * upper / (2 * panels)
    s = h - radius * torch.sinh(v)
    weight = w.repeat(panels) * upper / (2 * panels) * radius * torch.cosh(v)
    return torch.cat((-s, s), 1), torch.cat((weight, weight), 1)


def _weighted_tests(s, weights, k=K):
    """Weight the local wire functions 1, sin(ks), cos(ks) − 1 at each point."""
    phase = k * s
    functions = torch.stack((torch.ones_like(s), phase.sin(), -2 * (phase / 2).sin().square()), -1)
    return weights[..., None] * functions


def _slices(n, points, *, sources=None):
    # Keep the temporary point/source tables bounded for the refinement runs.
    tile = max(1, 32768 // ((n if sources is None else sources) * points))
    for start in range(0, n, tile):
        yield slice(start, start + tile)


def _charge_potential(g, q, radius, trace, order):
    """Potential of the derivative of each zero-extended local current.

    With t = z + rho sinh(u), dt/R = du. This resolves the nearby source
    even for a receiving wire much thinner than its neighbor.
    """
    delta = q[:, None] - g.center
    z = (delta * g.direction).sum(-1)
    rho = ((delta - z[..., None] * g.direction).square().sum(-1) + radius[:, None].square()).sqrt()
    x = g.length[:, None] * q.new_tensor([-0.5, 0.5]) - z[..., None]
    lower, upper = torch.asinh(x / rho[..., None]).unbind(-1)
    panels = max(1, ceil((upper - lower).detach().max().item() / 2.4))
    nodes, weights = _rule(order, q.device)
    fraction = (nodes + 1 + 2 * torch.arange(panels, device=q.device)[:, None]).flatten()
    step = (upper - lower) / (2 * panels)
    u = lower[..., None] + step[..., None] * fraction
    phase = K * (z[..., None] + rho[..., None] * torch.sinh(u))
    wave = torch.exp(-1j * K * rho[..., None] * torch.cosh(u)) * weights.repeat(panels)
    sine = K * step * (wave * torch.cos(phase)).sum(-1)
    cosine = -K * step * (wave * torch.sin(phase)).sum(-1)
    integral = torch.stack((torch.zeros_like(sine), sine, cosine), -1)
    r = torch.hypot(x, rho[..., None])
    green = torch.exp(-1j * K * r) / r
    return integral - (green[..., None] * trace).sum(-2)


def _joint_traces(plan, g):
    """Return incident ends and common radii when a joint correction may be needed.

    Use the current basis connections. A reflected or patch endpoint has a
    self-link, and crossing wires need not be electrically connected.
    """
    # At a uniform radius the joint correction vanishes, but its derivative
    # can be nonzero if the radii can vary independently.
    if len(plan.m.wires) == 1 or (
        not g.radius.requires_grad
        and torch.autograd.forward_ad.unpack_dual(g.radius).tangent is None
        and torch.all(g.radius == g.radius[0])
    ):
        return plan.idx[:0], plan.idx[:0], g.radius[:0]
    own = g.radius.repeat_interleave(2)
    change, count = torch.zeros_like(own), torch.zeros_like(own)
    for j, side, _ in plan.conn:
        connected = (j != plan.idx) & (plan.wid[j] != plan.wid)
        end = (2 * plan.idx + (side == 1))[connected]
        diff = g.radius[j[connected]] - own[end]
        change = change.index_add(0, end, diff)
        count = count.index_add(0, end, torch.ones_like(diff))
    ends = torch.where(count > 0)[0]
    radius = own[ends] + change[ends] / (count[ends] + 1)
    return ends // 2, ends % 2, radius


def _reciprocal(plan, g, h, order):
    """Make the reduced kernel reciprocal after canceling interior traces.

    Integration by parts of the receiver derivative gives one signed end
    current times the source charge potential. With different radii that
    potential depends on the side from which the joint is approached. Use
    a common value so Kirchhoff's sum cancels before averaging the two
    radius kernels. Retain the physical open-end charges.
    """
    i, end, common = _joint_traces(plan, g)
    if len(i):
        side = g.center.new_tensor([-1.0, 1.0])
        offset = g.length[:, None] * side / 2
        phase = K * offset
        trace = side[:, None] * torch.stack(
            (torch.ones_like(phase), phase.sin(), -2 * (phase / 2).sin().square()), -1
        )
        q = g.center[i] + offset[i, end, None] * g.direction[i]

        def difference(point, rows):
            own = _charge_potential(g, point, g.radius[i[rows]], trace, order)
            shared = _charge_potential(g, point, common[rows], trace, order)
            return own - shared

        contrast = []
        for rows in _slices(len(i), order, sources=plan.n):
            value = difference(q[rows], rows)
            if plan.ground == 1:
                value = value - difference(q[rows] * q.new_tensor([1.0, 1.0, -1.0]), rows)
            contrast.append(value.flatten(1))
        scale = 1j * NEC2.eta / (4 * pi * K)
        correction = -scale * trace[i, end, :, None] * torch.cat(contrast)[:, None, :]
        h = h.view(plan.n, 3, -1).index_add(0, i, correction).reshape_as(h)
    # Reciprocity is complex symmetric, without conjugation.
    return (h + h.mT) / 2


def _system(plan, g, trial, testing, order, source_order):
    n = plan.n
    if testing == "center":
        s = torch.zeros_like(g.length[:, None])
        rhs = plan.voltage / g.length
        h = torch.cat([_response(g, i, s[i], source_order) for i in _slices(n, 1)])
        return h.reshape(n, 3 * n) @ trial.reshape(3 * n, n), rhs
    if testing != "galerkin":
        raise ValueError("expected 'center' or 'galerkin'")
    # Preserve the original free-space research comparison against direct
    # field integration, before reciprocal averaging of the two quadratures.
    h, _ = _local_fields(plan, g, trial, order, source_order)
    t = trial.flatten(0, 1)
    return t.mH @ h @ t, means(g, trial).mH @ plan.voltage


def galerkin_matrix(plan, g, trial, order=12, source_order=8, *, cutoff=None):
    """Return the drive-independent operator and mean-current map for each interval."""
    tested, mean = galerkin_map(plan, g, trial, order, source_order, cutoff=cutoff)
    return tested @ trial.flatten(0, 1), mean


def galerkin_map(plan, g, trial, order=12, source_order=8, *, cutoff=None):
    """Test the field of every local current before restricting it to the trial space."""
    h, extra = _local_fields(plan, g, trial, order, source_order, cutoff=cutoff)
    # Every ordinary reduced pair gets the same two-way quadrature, even
    # in a single-wire system or when all radii happen to be identical.
    if not plan.ek:
        h = _reciprocal(plan, g, h, order)
    if extra is not None:
        h = h + extra
    return trial.flatten(0, 1).mH @ h, means(g, trial)


def _local_fields(plan, g, trial, order, source_order, *, cutoff=None):
    """Return the local reactions and any separate KH or finite-ground terms."""
    if plan.sommerfeld is not None:
        plan.sommerfeld.check_wavelength(g.wavelength)
    n = plan.n
    s, weight = _observation(g, order, cuts=_receiver_cuts(plan, g, cutoff))
    test = _weighted_tests(s, weight).to(trial.dtype)
    reciprocal = not plan.ek
    blocks, extras = [], []
    for i in _slices(n, s.shape[1]):
        field, extra = _tile(plan, g, i, s[i], source_order, cutoff=cutoff)
        if reciprocal and cutoff is not None:
            # KH explicitly replaces a subset of source fields. Keep that
            # approximation separate from the reciprocal reduced kernel.
            full = _response(g, i, s[i], source_order)
            if plan.ground == 1:
                full = full - _response(g, i, s[i], source_order, image_plan=plan)
            delta = field - full
            extra = delta if extra is None else extra + delta
            field = full
        w = test[i].transpose(1, 2)
        if extra is not None:
            if reciprocal:
                extras.append(torch.bmm(w, extra.flatten(2)))
            else:
                field = field + extra
        blocks.append(torch.bmm(w, field.flatten(2)))
    h = torch.cat(blocks).reshape(3 * n, 3 * n)
    return h, torch.cat(extras).reshape_as(h) if extras else None


def means(g, trial):
    """Integrate the constant impressed field analytically on each segment."""
    return trial[:, 0] + trial[:, 2] * (torch.sinc(K * g.length[:, None] / (2 * pi)) - 1)


def solve(plan: Plan, g: Geometry, *, testing="galerkin", order=12, source_order=8):
    """Reproduce the free-space study with center or direct integral testing.

    The direct test keeps its original receiver quadrature. The checkout
    solver uses galerkin_map to average the reciprocal pair of quadratures.
    """
    if plan.ground != -1 or plan.m.loads or plan.ek or plan.profile != NEC2 or plan.m.ge == 1:
        raise ValueError("expected ordinary, unloaded NEC-2 wires in free space")
    if g.length.ndim != 1 or not torch.all(g.radius == g.radius[0]):
        raise ValueError("expected a single geometry with uniform wire radius")
    trial = _trial(plan, g)
    matrix, rhs = _system(plan, g, trial, testing, order, source_order)
    coeff = torch.linalg.solve(matrix, rhs)
    center, b, c = (trial @ coeff).unbind(1)
    return Solution(matrix, rhs, coeff, (center - c, b, c))
