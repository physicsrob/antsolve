"""One receiver point of the GN 2 soil correction, with an analytic VJP.

Scalar counterpart of ``soil.sommerfeld``'s ``sample`` (through
``Sommerfeld.correction``) and of ``soil._opposite``. The receiver basis,
quadrature weight, leading minus sign and the cos-1 combination stay with
the caller. All branches and thresholds follow the Torch code, and every
derivative is that of the formula as written, so d, u, v, T and a vary
independently (v is not assumed to stay unit).
"""

import math

from numba import njit

from .earth_norton import far_point
from .earth_point import source_axes
from .earth_source import integrate

_BAND = 64 * 2.220446049250313e-16  # relative rounding band of a switch argument


@njit(nogil=True)
def _opposite(d, v, T, a, grad):
    """Weight of the second radius sample and its gradient.

    Returns (w, wdx, wdy, wdz, wvx, wvy, wvz, wT, wa).
    """
    dx, dy, dz = d
    vx, vy, vz = v
    nx = vy * dz - vz * dy
    ny = vz * dx - vx * dz
    nz = vx * dy - vy * dx
    norm = math.sqrt(nx * nx + ny * ny + nz * nz)
    floor = norm if norm > 1e-5 else 1e-5
    drop = a * abs(nz) / floor
    h = T * vz
    c1 = dz + h
    c2 = dz - h
    above1 = c1 > drop
    above2 = c2 > drop
    t1 = 0.0
    if above1:
        t1 = 2.0 * (1.0 - drop / c1)
        if t1 > 1.0:
            t1 = 1.0
    t2 = 0.0
    if above2:
        t2 = 2.0 * (1.0 - drop / c2)
        if t2 > 1.0:
            t2 = 1.0
    q1 = t1 * t1 * (3.0 - 2.0 * t1)
    q2 = t2 * t2 * (3.0 - 2.0 * t2)
    w = 0.5 * (q1 * q2)
    if not grad or not (w > 0.0):
        return (w, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    # dq/dratio. The smoothstep slope vanishes at t = 0 and at the clamp.
    r1 = -6.0 * q2 * t1 * (1.0 - t1)
    r2 = -6.0 * q1 * t2 * (1.0 - t2)
    gdrop = 0.0
    gc1 = 0.0
    gc2 = 0.0
    if above1:
        gdrop += r1 / c1
        gc1 = -r1 * drop / (c1 * c1)
    if above2:
        gdrop += r2 / c2
        gc2 = -r2 * drop / (c2 * c2)

    wa = gdrop * abs(nz) / floor
    hx = 0.0
    hy = 0.0
    hz = 0.0
    if nz > 0.0:
        hz = gdrop * a / floor
    elif nz < 0.0:
        hz = -gdrop * a / floor
    if norm >= 1e-5:
        scale = -gdrop * drop / (floor * norm)
        hx += scale * nx
        hy += scale * ny
        hz += scale * nz
    # normal = v x d
    wvx = dy * hz - dz * hy
    wvy = dz * hx - dx * hz
    wvz = dx * hy - dy * hx
    wdx = hy * vz - hz * vy
    wdy = hz * vx - hx * vz
    wdz = hx * vy - hy * vx
    wdz += gc1 + gc2
    wvz += T * (gc1 - gc2)
    wT = vz * (gc1 - gc2)
    return (w, wdx, wdy, wdz, wvx, wvy, wvz, wT, wa)


@njit(nogil=True)
def _mirrored(d, v, u, axes):
    """soil._mirrored for one node: both radius samples test the same value."""
    if d[1] == 0.0 and u[1] == 0.0 and v[1] == 0.0:
        return True
    if not (d[0] == 0.0 and u[0] == 0.0 and v[0] == 0.0):
        return False
    # The aligned fallback of a vertical source shifts along y, in the plane.
    nx = v[1] * d[2] - v[2] * d[1]
    ny = v[2] * d[0] - v[0] * d[2]
    nz = v[0] * d[1] - v[1] * d[0]
    return not (nx * nx + ny * ny + nz * nz <= 1e-10 and axes[0] == 0.0)


@njit(nogil=True)
def _sample(d, u, v, axes, T, a, sigma, par, grad, seed, cuts):
    """Tested correction for the radius sigma*a. Same 15-tuple as ``ray``."""
    dx, dy, dz = d
    ux, uy, uz = u
    vx, vy, vz = v
    radius = sigma * a

    # _source_axes. A vertical source has sn == 0 and is never divided by it.
    sn, xsn, ysn = axes
    vertical = sn == 0.0

    # _shift
    nx = vy * dz - vz * dy
    ny = vz * dx - vx * dz
    nz = vx * dy - vy * dx
    norm2 = nx * nx + ny * ny + nz * nz
    aligned = norm2 <= 1e-10
    cross = math.sqrt(norm2)
    root = 1.0
    scale = 0.0
    side = sigma
    if aligned:
        sx = dx - radius * ysn
        sy = dy + radius * xsn
        sz = dz
    else:
        root = cross
        if nz < 0.0:
            side = -sigma
        scale = side * a / root
        sx = dx + scale * nx
        sy = dy + scale * ny
        sz = dz + scale * nz
    shifted = (sx, sy, sz)

    # EFLD tests squared distance before moving the observation point.
    r2 = dx * dx + dy * dy + dz * dz

    # The remaining switches jump, and PyTorch rounds their arguments in
    # another order (a batched or fused cross product, a vector norm). Flag
    # each one inside the rounding of its own argument: the products of the
    # normal cancel at |v||d|, a sum of squares keeps its relative accuracy.
    flat = math.sqrt(vx * vx + vy * vy)
    edge = (
        abs(cross - 1e-5) <= _BAND * math.sqrt((vx * vx + vy * vy + vz * vz) * r2)
        or abs(flat - 1e-5) <= _BAND * flat
        or abs(r2 - 0.95) <= _BAND * r2
    )

    gsx = 0.0
    gsy = 0.0
    gsz = 0.0
    gdx = 0.0
    gdy = 0.0
    gdz = 0.0
    gux = 0.0
    guy = 0.0
    guz = 0.0
    gvx = 0.0
    gvy = 0.0
    gvz = 0.0
    gT = 0.0
    ga = 0.0

    if r2 <= 0.95:
        # Near the image axis EFLD reduces the transverse field. Tested
        # with u, dm*I + (1-dm)*(I.v)v equals I.p for the direction below.
        zp = dx * vx + dy * vy + dz * vz
        rh = r2 - zp * zp
        a2 = radius * radius
        dm = 0.0
        tapered = False
        # rh cancels at r2, and dm inherits that through its slope in rh.
        band = _BAND * (r2 + zp * zp)
        edge = edge or abs(rh - 1e-10) <= band
        if rh > 1e-10:
            dm = math.sqrt(rh / (rh + a2))
            rate = 0.5 * dm * a2 / (rh * (rh + a2))
            edge = edge or abs(dm - 0.95) <= _BAND * dm + band * rate
            if dm > 0.95:
                dm = 1.0
            else:
                tapered = True
        uv = ux * vx + uy * vy + uz * vz
        if dm == 1.0:
            p = (ux, uy, uz)
        else:
            rest = (1.0 - dm) * uv
            p = (dm * ux + rest * vx, dm * uy + rest * vy, dm * uz + rest * vz)
        y0, y1, y2, gsx, gsy, gsz, gvx, gvy, gvz, gpx, gpy, gpz, gT, near = integrate(
            shifted, v, axes, p, T, par, grad, seed, cuts
        )
        if grad:
            if dm == 1.0:
                gux = gpx
                guy = gpy
                guz = gpz
            else:
                pv = gpx * vx + gpy * vy + gpz * vz
                rest = (1.0 - dm) * pv
                gux = dm * gpx + rest * vx
                guy = dm * gpy + rest * vy
                guz = dm * gpz + rest * vz
                rest = 1.0 - dm
                gvx += rest * (pv * ux + uv * gpx)
                gvy += rest * (pv * uy + uv * gpy)
                gvz += rest * (pv * uz + uv * gpz)
                if tapered:
                    gdm = (gpx * ux + gpy * uy + gpz * uz) - uv * pv
                    total = rh + a2
                    half = 0.5 * gdm / (dm * total * total)
                    grh = half * a2
                    ga -= 2.0 * half * rh * a
                    # rh = d.d - (d.v)^2
                    gdx += 2.0 * grh * (dx - zp * vx)
                    gdy += 2.0 * grh * (dy - zp * vy)
                    gdz += 2.0 * grh * (dz - zp * vz)
                    slope = -2.0 * grh * zp
                    gvx += slope * dx
                    gvy += slope * dy
                    gvz += slope * dz
    else:
        # Lumped Norton ray: (f L, 0, f L sin(pi L)/(pi L)).
        (f, fdx, fdy, fdz, fvx, fvy, fvz, fpx, fpy, fpz), near = far_point(
            shifted, v, (ux, uy, uz), par, grad
        )
        length = 2.0 * T
        phase = par[1] * length
        sinc = length * math.sin(phase) / phase
        y0 = f * length
        y1 = 0j * f
        y2 = f * sinc
        if grad:
            s0 = seed[0].conjugate()
            s2 = seed[2].conjugate()
            bar = s0 * length + s2 * sinc
            gsx = (bar * fdx).real
            gsy = (bar * fdy).real
            gsz = (bar * fdz).real
            gvx = (bar * fvx).real
            gvy = (bar * fvy).real
            gvz = (bar * fvz).real
            gux = (bar * fpx).real
            guy = (bar * fpy).real
            guz = (bar * fpz).real
            # d/dL of L sin(pi L)/(pi L) is cos(pi L), without cancellation.
            gT = 2.0 * ((s0 + s2 * math.cos(phase)) * f).real

    near = near or edge
    if grad:
        gdx += gsx
        gdy += gsy
        gdz += gsz
        if aligned:
            ga += sigma * (xsn * gsy - ysn * gsx)
            if not vertical:
                gx = radius * gsy
                gy = -radius * gsx
                gvx += (gx * ysn - gy * xsn) * ysn / sn
                gvy += (gy * xsn - gx * ysn) * xsn / sn
        else:
            ex = nx / root
            ey = ny / root
            ez = nz / root
            along = ex * gsx + ey * gsy + ez * gsz
            ga += side * along
            hx = scale * (gsx - along * ex)
            hy = scale * (gsy - along * ey)
            hz = scale * (gsz - along * ez)
            # normal = v x d
            gvx += dy * hz - dz * hy
            gvy += dz * hx - dx * hz
            gvz += dx * hy - dy * hx
            gdx += hy * vz - hz * vy
            gdy += hz * vx - hx * vz
            gdz += hx * vy - hy * vx

    return (y0, y1, y2, gdx, gdy, gdz, gux, guy, guz, gvx, gvy, gvz, gT, ga, near)


@njit(nogil=True)
def ray(d, u, v, T, a, par, grad, seed, mirror, cuts):
    """Tested soil correction at one receiver point, both radius samples.

    d is the unshifted image delta at the receiver node, u the receiver
    tangent, v the reflected source direction, T the source half length
    and a the positive receiver radius, all in wavelengths. Returns

        (y0, y1, y2, gdx, gdy, gdz, gux, guy, guz, gvx, gvy, gvz, gT, ga, near)

    with complex y for the (1, sin, cos) source currents and the real VJP
    Re(sum(conj(seed) * dy)) for seed = (s0, s1, s2). The gradient is zero
    when grad is false. ``near`` is set when rounding can decide a source
    tangency, an FBAR switch or an EFLD switch of a sample (aligned shift,
    vertical source, table range, transverse taper), so the PyTorch result
    may lie on the other side. ``mirror`` lets a value call skip the second radius
    sample of mirrored nodes, whose flag equals the first. ``cuts`` is the
    caller's reusable ``earth_source.scratch(par)``, one per thread.
    """
    d = (float(d[0]), float(d[1]), float(d[2]))
    u = (float(u[0]), float(u[1]), float(u[2]))
    v = (float(v[0]), float(v[1]), float(v[2]))
    axes = source_axes(v)
    first = _sample(d, u, v, axes, T, a, 1.0, par, grad, seed, cuts)
    # Mirrored samples agree in value only, never in their derivatives.
    if mirror and not grad and _mirrored(d, v, u, axes):
        return first
    w, wdx, wdy, wdz, wvx, wvy, wvz, wT, wa = _opposite(d, v, T, a, grad)
    # A zero weight removes the second sample and its derivatives.
    if not (w > 0.0):
        return first
    y0, y1, y2, gdx, gdy, gdz, gux, guy, guz, gvx, gvy, gvz, gT, ga, near = first
    z0, z1, z2, hdx, hdy, hdz, hux, huy, huz, hvx, hvy, hvz, hT, ha, other = _sample(
        d, u, v, axes, T, a, -1.0, par, grad, seed, cuts
    )
    near = near or other
    e0 = z0 - y0
    e1 = z1 - y1
    e2 = z2 - y2
    y0 = y0 + w * e0
    y1 = y1 + w * e1
    y2 = y2 + w * e2
    if not grad:
        return (y0, y1, y2, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, near)
    gw = (seed[0].conjugate() * e0 + seed[1].conjugate() * e1 + seed[2].conjugate() * e2).real
    return (
        y0,
        y1,
        y2,
        gdx + w * (hdx - gdx) + gw * wdx,
        gdy + w * (hdy - gdy) + gw * wdy,
        gdz + w * (hdz - gdz) + gw * wdz,
        gux + w * (hux - gux),
        guy + w * (huy - guy),
        guz + w * (huz - guz),
        gvx + w * (hvx - gvx) + gw * wvx,
        gvy + w * (hvy - gvy) + gw * wvy,
        gvz + w * (hvz - gvz) + gw * wvz,
        gT + w * (hT - gT) + gw * wT,
        ga + w * (ha - ga) + gw * wa,
        near,
    )
