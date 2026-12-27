"""Scalar SOMNEC table field of one image ray, projected on a testing direction.

``prepare`` turns a GroundTable into bicubic coefficients on INTRP's own
stencils. ``near_point`` and ``project`` reproduce ``_cartesian`` and the
near field of ``kernels/ground.py`` for one point, with the analytic partial
derivatives that Torch autograd gives for independent d, v and p. Nothing
here allocates per point.
"""

import math

import numpy as np
from numba import njit

from ....kernels.somnec.table import _ANGULAR, _RADIAL, DR, DT, NR, NT, R0, T0

# One coefficient row per possible stencil start (i, j) of each region.
_WIDTH = tuple(n - 3 for n in NT)
_OFFSET = (0, (NR[0] - 3) * _WIDTH[0], (NR[0] - 3) * _WIDTH[0] + (NR[1] - 3) * _WIDTH[1])
_ROWS = _OFFSET[2] + (NR[2] - 3) * _WIDTH[2]


def prepare(table):
    """Coefficients of x^m y^n as float64 [row, component, m, n, (re, im)].

    x and y are INTRP's local radius and angle in grid steps from the second
    stencil sample. The weights are the rounded NEC cubics of
    ``kernels/somnec/table.py``, applied as there.
    """
    weights = np.kron(np.array(_RADIAL, dtype=np.float64), np.array(_ANGULAR, dtype=np.float64))
    coeff = np.empty((_ROWS, 4, 4, 4, 2), dtype=np.float64)
    for k, region in enumerate(table.regions):
        grid = np.ascontiguousarray(region.detach().cpu().numpy(), dtype=np.complex128)
        for i in range(NR[k] - 3):
            for j in range(NT[k] - 3):
                samples = np.ascontiguousarray(grid[i : i + 4, j : j + 4]).reshape(16, 4)
                parts = np.stack((samples.real, samples.imag), axis=-1).reshape(16, 8)
                block = (weights @ parts).reshape(4, 4, 4, 2)  # m, n, component, part
                coeff[_OFFSET[k] + i * _WIDTH[k] + j] = block.transpose(2, 0, 1, 3)
    return np.ascontiguousarray(coeff)


@njit(nogil=True)
def _stencil(x, origin, delta, n):
    """Start of INTRP's four-sample group and the local coordinate."""
    start = (int((x - origin) / delta) // 3) * 3
    start = min(max(start, 0), n - 4)
    return start, (x - ((start + 1) * delta + origin)) / delta


@njit(nogil=True)
def _poly(coeff, row, c, part, x, y, grad):
    """Bicubic value and local x and y derivatives by Horner's rule."""
    val = dx = dy = 0.0
    for m in range(3, -1, -1):
        c0 = coeff[row, c, m, 0, part]
        c1 = coeff[row, c, m, 1, part]
        c2 = coeff[row, c, m, 2, part]
        c3 = coeff[row, c, m, 3, part]
        if grad:
            dx = dx * x + val
            dy = dy * x + ((3.0 * c3 * y + 2.0 * c2) * y + c1)
        val = val * x + (((c3 * y + c2) * y + c1) * y + c0)
    return val, dx, dy


@njit(nogil=True)
def _component(coeff, row, c, x, y, factor, log_r, r_step, th_rho, th_z, grad):
    """One SFLDS field with its partials in independent r, rho and z."""
    re, re_x, re_y = _poly(coeff, row, c, 0, x, y, grad)
    im, im_x, im_y = _poly(coeff, row, c, 1, x, y, grad)
    e = factor * complex(re, im)
    if not grad:
        return e, 0j, 0j, 0j
    e_theta = factor * complex(re_y, im_y)
    return (
        e,
        factor * complex(re_x * r_step, im_x * r_step) + e * log_r,
        e_theta * th_rho,
        e_theta * th_z,
    )


@njit(nogil=True)
def source_axes(v):
    """(sn, xsn, ysn) of a source along v, constant over all of its rays.

    Vertical sources use the x axis and carry no horizontal derivative.
    They are marked by sn == 0.
    """
    sn = math.sqrt(v[0] * v[0] + v[1] * v[1])
    if sn < 1e-5:
        return 0.0, 1.0, 0.0
    return sn, v[0] / sn, v[1] / sn


@njit(nogil=True)
def project(d, v, p, fields, grad):
    """``_project`` of a single ray, as the Norton branch calls it."""
    x, y, z = d
    rho = math.sqrt(x * x + y * y)
    r = math.sqrt(x * x + y * y + z * z)
    return _project(d, rho, r, v, source_axes(v), p, fields, grad)


@njit(nogil=True)
def _project(d, rho, r, v, axes, p, fields, grad):
    """dot(p, _cartesian(d, axes(v), fields)) and its partials in d, v, p.

    rho and r are the horizontal and full lengths of d, and axes is
    ``source_axes(v)``. ``fields`` holds erv, ezv, erh, eph, then their
    partials in r, in rho and in z as independent variables. The chain
    through r, rho, the ray azimuth and the source axes is applied here.
    """
    x, y, z = d
    px, py, pz = p
    erv, ezv, erh, eph = fields[0], fields[1], fields[2], fields[3]

    on_axis = not rho > 0
    if on_axis:
        rx, ry = 1.0, y
    else:
        rx, ry = x / rho, y / rho

    sn, xsn, ysn = axes
    vertical = sn == 0.0
    vert = -v[2]

    cp = rx * xsn + ry * ysn
    sp = ry * xsn - rx * ysn
    cp_free = not abs(cp) < 1e-10
    sp_free = not abs(sp) < 1e-10
    if not cp_free:
        cp = 0.0
    if not sp_free:
        sp = 0.0

    snc = sn * cp
    sns = sn * sp
    radial = vert * erv + snc * erh
    azimuth = sns * eph
    axial = vert * ezv - snc * erv
    cx = rx * radial - ry * azimuth
    cy = ry * radial + rx * azimuth
    f = px * cx + py * cy + pz * axial
    if not grad:
        return f, 0j, 0j, 0j, 0j, 0j, 0j, 0j, 0j, 0j

    # f = A radial + B azimuth + pz axial.
    A = px * rx + py * ry
    B = py * rx - px * ry
    w_erv = A * vert - pz * snc
    w_ezv = pz * vert
    w_erh = A * snc
    w_eph = B * sns
    f_r = w_erv * fields[4] + w_ezv * fields[5] + w_erh * fields[6] + w_eph * fields[7]
    f_rho = w_erv * fields[8] + w_ezv * fields[9] + w_erh * fields[10] + w_eph * fields[11]
    f_z = w_erv * fields[12] + w_ezv * fields[13] + w_erh * fields[14] + w_eph * fields[15]

    # Clipped cp and sp are constants.
    g = A * erh - pz * erv
    h = B * eph
    f_cp = sn * g if cp_free else 0j
    f_sp = sn * h if sp_free else 0j
    f_rx = px * radial + py * azimuth + f_cp * xsn - f_sp * ysn
    f_ry = py * radial - px * azimuth + f_cp * ysn + f_sp * xsn

    # Torch norms have zero derivative at the origin. On the axis rx is the
    # constant 1 and ry is y itself.
    inv_r = 1.0 / r if r > 0 else 0.0
    if on_axis:
        f_dx = f_r * (x * inv_r)
        f_dy = f_r * (y * inv_r) + f_ry
    else:
        cross = (f_rx * ry - f_ry * rx) / rho
        f_dx = f_r * (x * inv_r) + f_rho * rx + cross * ry
        f_dy = f_r * (y * inv_r) + f_rho * ry - cross * rx
    f_dz = f_r * (z * inv_r) + f_z

    f_vz = -(A * erv + pz * ezv)
    if vertical:
        f_vx = f_vy = 0j
    else:
        f_sn = cp * g + sp * h
        f_xsn = f_cp * rx + f_sp * ry
        f_ysn = f_cp * ry - f_sp * rx
        turn = (f_xsn * ysn - f_ysn * xsn) / sn
        f_vx = f_sn * xsn + turn * ysn
        f_vy = f_sn * ysn - turn * xsn
    return f, f_dx, f_dy, f_dz, f_vx, f_vy, f_vz, cx, cy, axial


@njit(nogil=True)
def near_point(d, v, axes, p, par, grad):
    """Tested SOMNEC table field at shifted ray d from a source along v.

    axes is ``source_axes(v)``, which the caller computes once per source.
    """
    k = par[0]
    coeff = par[4]
    x, y, z = d
    rho = math.sqrt(x * x + y * y)
    r = math.sqrt(x * x + y * y + z * z)

    # The angle is constant on the axis branch.
    axial = rho < 1e-12
    theta = 1.570796327 if axial else math.atan2(z, rho)

    if r <= R0[1]:
        region = 0
    elif theta <= T0[2]:
        region = 1
    else:
        region = 2
    i, xl = _stencil(r, R0[region], DR[region], NR[region])
    j, yl = _stencil(theta, T0[region], DT[region], NT[region])
    row = _OFFSET[region] + i * _WIDTH[region] + j

    phase = k * r
    factor = complex(math.cos(phase) / r, -math.sin(phase) / r)
    # Chain factors of the partials. Value calls leave them unused.
    log_r = 0j
    r_step = th_rho = th_z = 0.0
    if grad:
        log_r = complex(-1.0 / r, -k)
        r_step = 1.0 / DR[region]
        if not axial:
            q = rho * rho + z * z
            th_rho = (-z / q) / DT[region]
            th_z = (rho / q) / DT[region]

    erv, erv_r, erv_rho, erv_z = _component(
        coeff, row, 0, xl, yl, factor, log_r, r_step, th_rho, th_z, grad
    )
    ezv, ezv_r, ezv_rho, ezv_z = _component(
        coeff, row, 1, xl, yl, factor, log_r, r_step, th_rho, th_z, grad
    )
    erh, erh_r, erh_rho, erh_z = _component(
        coeff, row, 2, xl, yl, factor, log_r, r_step, th_rho, th_z, grad
    )
    eph, eph_r, eph_rho, eph_z = _component(
        coeff, row, 3, xl, yl, factor, log_r, r_step, th_rho, th_z, grad
    )
    fields = (
        erv, ezv, erh, eph,
        erv_r, ezv_r, erh_r, eph_r,
        erv_rho, ezv_rho, erh_rho, eph_rho,
        erv_z, ezv_z, erh_z, eph_z,
    )  # fmt: skip
    return _project(d, rho, r, v, axes, p, fields, grad)
