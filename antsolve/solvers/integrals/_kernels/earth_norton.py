"""Scalar Norton far field with analytic first partials.

Mirrors ``kernels.ground._norton`` and ``kernels.ground._fbar`` for one ray.
The derivatives differentiate the same truncated series, stopping rules,
clamp and branch selections that PyTorch autograd sees; the selections
themselves are treated as locally constant. The two FBAR expansions differ
where they meet, so a ray is reported when rounding can pick either.
"""

import numpy as np
from numba import njit

from .earth_point import project

_ROOT_PI = 1.772453851
_TWO_OVER_ROOT_PI = 1.128379167
_SWITCH = 3.0  # |sqrt(p)| where FBAR changes from its series to its asymptote
_BAND = _SWITCH * 64 * 2.220446049250313e-16  # rounding band around it, at c2 = 1


@njit(nogil=True)
def _fbar(p):
    """FBAR, its derivative in the numerical distance p, and |sqrt(p)|."""
    x = 1j * np.sqrt(p)
    square = x * x
    size = abs(x)
    if size <= _SWITCH:
        power = x
        total = x
        dpower = 1.0 + 0.0j
        dtotal = 1.0 + 0.0j
        for i in range(1, 101):
            power = -power * square / i
            dpower = -dpower * square / i
            term = power / (2 * i + 1)
            total = total + term
            dtotal = dtotal + dpower
            if not (abs(term) >= 1e-6 * abs(total)):
                break
        e = np.exp(square)
        bracket = 1.0 - total * _TWO_OVER_ROOT_PI
        value = 1.0 - bracket * x * e * _ROOT_PI
        dx = _ROOT_PI * e * (_TWO_OVER_ROOT_PI * dtotal * x - bracket * (1.0 + 2.0 * square))
    else:
        factor = 0.5 / square
        term = 1.0 + 0.0j
        total = 0.0j
        weighted = 0.0j
        for i in range(1, 7):
            term = -term * (2 * i - 1) * factor
            total = total + term
            weighted = weighted + i * term
        value = -total
        dx = 2.0 * weighted / x
        if x.real < 0.0:
            # Reversed root -x; its square equals x * x.
            e = np.exp(square)
            value = value - 2.0 * _ROOT_PI * x * e
            dx = dx - 2.0 * _ROOT_PI * e * (1.0 + 2.0 * square)
    if x == 0.0j:
        return value, 0.0j, size
    return value, -0.5 * dx / x, size


@njit(nogil=True)
def _fields(r, rho, z, k, u, frati, grad):
    """(erv, ezv, erh, eph) and their partials in r, rho and z, then the switch flag.

    The flag is set when either numerical distance is within rounding of
    the FBAR switch. Both scale as 1/c2, which amplifies the rounding of
    c2 = 1 - s*s near the vertical.
    """
    s = z / r
    s2 = s * s
    c2 = 1.0 - s2
    dc2 = -2.0 * s
    if not (c2 >= 1e-20):
        c2 = 1e-20
        dc2 = 0.0
    c = np.sqrt(c2)
    jk = -1j * k
    rk = jk * r
    inv = 1.0 / rk
    phase = np.exp(rk)
    u2 = u * u
    t1 = 1.0 - u2 * c2
    t2 = np.sqrt(t1)
    ut = u * t2
    us = u * s
    t4 = (1.0 - inv) * inv
    rvd = 1.0 / (s + ut)
    rv = (s - ut) * rvd
    omr = 1.0 - rv
    rhd = 1.0 / (t2 + us)
    rh = (t2 - us) * rhd
    rh1 = 1.0 + rh
    fnum = 2.0 * rk * u2 * t1
    fden = c2 * omr * omr
    pf = fnum / fden
    gnum = 2.0 * rk * t1
    gden = u2 * c2 * rh1 * rh1
    pg = gnum / gden
    f, df, xf = _fbar(pf)
    g, dg, xg = _fbar(pg)
    band = _BAND / c2
    near = abs(xf - _SWITCH) <= band or abs(xg - _SWITCH) <= band

    omf = omr * f
    a = 1.0 - u2 * (1.0 + rv) - u2 * omf
    common = t4 * a
    bk = u2 * t1 - s2 - inv
    b = f * bk + inv
    transient = u2 * omr * b
    scale = -188.367j * phase / r
    zt = c2 * (rv + omf) - 2.0 * ut * s * inv - t4 * (1.0 - 3.0 * s2)
    vt = rv * s - ut * omf + omr * (s + 0.5 * ut) * inv - 3.0 * s * t4
    ht = -rv * s2 - u2 * t1 * omf + (1.0 - 3.0 * c2) * common + c2 * (1.0 - inv) * transient
    pt = -rh + rh1 * g + common + 0.5 * transient * inv
    ezv = scale * zt
    erv = -scale * c * vt
    erh = scale * ht
    eph = -scale * pt

    ir2 = 1.0 / (r * r)
    et0 = -4.77134j * frati * phase * ir2 / r
    erad = 2.0 * et0 * (1.0 - rk)
    etan = et0 * (1.0 + rk * rk - rk)
    both = erad + etan
    z2 = z * z
    rho2 = rho * rho
    hrv = both * rho * z * ir2
    hzv = (z2 * erad - rho2 * etan) * ir2
    hrh = (rho2 * erad - z2 * etan) * ir2

    o0 = erv - hrv
    o1 = ezv - hzv
    o2 = erh + hrh
    o3 = eph + etan
    if not grad:
        return (o0, o1, o2, o3, 0j, 0j, 0j, 0j, 0j, 0j, 0j, 0j, 0j, 0j, 0j, 0j), near

    ir = 1.0 / r
    # Partials in s at fixed r.
    dc = 0.5 * dc2 / c
    dt1 = -u2 * dc2
    dt2 = 0.5 * dt1 / t2
    dut = u * dt2
    drv = 2.0 * (ut - s * dut) * rvd * rvd
    domr = -drv
    drh = 2.0 * u * (s * dt2 - t2) * rhd * rhd
    dpf = (2.0 * rk * u2 * dt1 * fden - fnum * (dc2 * omr * omr + 2.0 * c2 * omr * domr)) / (
        fden * fden
    )
    dpg = (2.0 * rk * dt1 * gden - gnum * u2 * (dc2 * rh1 * rh1 + 2.0 * c2 * rh1 * drh)) / (
        gden * gden
    )
    fs = df * dpf
    gs = dg * dpg
    domf = domr * f + omr * fs
    das = -u2 * (drv + domf)
    commons = t4 * das
    bs = fs * bk + f * (u2 * dt1 - 2.0 * s)
    transients = u2 * (domr * b + omr * bs)
    zs = dc2 * (rv + omf) + c2 * (drv + domf) - 2.0 * inv * (dut * s + ut) + 6.0 * s * t4
    vs = (
        drv * s
        + rv
        - dut * omf
        - ut * domf
        + (domr * (s + 0.5 * ut) + omr * (1.0 + 0.5 * dut)) * inv
        - 3.0 * t4
    )
    hs = (
        -drv * s2
        - 2.0 * s * rv
        - u2 * (dt1 * omf + t1 * domf)
        - 3.0 * dc2 * common
        + (1.0 - 3.0 * c2) * commons
        + (1.0 - inv) * (dc2 * transient + c2 * transients)
    )
    ps = -drh + drh * g + rh1 * gs + commons + 0.5 * transients * inv
    ezv_s = scale * zs
    erv_s = -scale * (dc * vt + c * vs)
    erh_s = scale * hs
    eph_s = -scale * ps

    # Partials in r at fixed s.
    dinv = -inv * ir
    dt4 = dinv * (1.0 - 2.0 * inv)
    fr = df * pf * ir
    gr = dg * pg * ir
    dar = -u2 * omr * fr
    commonr = dt4 * a + t4 * dar
    br = fr * bk + dinv * (1.0 - f)
    transientr = u2 * omr * br
    dscale = scale * (jk - ir)
    zr = c2 * omr * fr - 2.0 * ut * s * dinv - dt4 * (1.0 - 3.0 * s2)
    vr = -ut * omr * fr + omr * (s + 0.5 * ut) * dinv - 3.0 * s * dt4
    hr = (
        -u2 * t1 * omr * fr
        + (1.0 - 3.0 * c2) * commonr
        - c2 * dinv * transient
        + c2 * (1.0 - inv) * transientr
    )
    pr = rh1 * gr + commonr + 0.5 * (transientr * inv + transient * dinv)

    # Total partials in r and z through s = z / r.
    sr = -s * ir
    ezv_r = dscale * zt + scale * zr + ezv_s * sr
    erv_r = -c * (dscale * vt + scale * vr) + erv_s * sr
    erh_r = dscale * ht + scale * hr + erh_s * sr
    eph_r = -(dscale * pt + scale * pr) + eph_s * sr

    # Image subtraction terms.
    det0 = et0 * (jk - 3.0 * ir)
    derad = 2.0 * (det0 * (1.0 - rk) - et0 * jk)
    detan = det0 * (1.0 + rk * rk - rk) + et0 * jk * (2.0 * rk - 1.0)
    hrv_r = (derad + detan) * rho * z * ir2 - 2.0 * hrv * ir
    hzv_r = (z2 * derad - rho2 * detan) * ir2 - 2.0 * hzv * ir
    hrh_r = (rho2 * derad - z2 * detan) * ir2 - 2.0 * hrh * ir

    return (
        o0,
        o1,
        o2,
        o3,
        erv_r - hrv_r,
        ezv_r - hzv_r,
        erh_r + hrh_r,
        eph_r + detan,
        -both * z * ir2,
        2.0 * rho * etan * ir2,
        2.0 * rho * erad * ir2,
        0j,
        erv_s * ir - both * rho * ir2,
        ezv_s * ir - 2.0 * z * erad * ir2,
        erh_s * ir - 2.0 * z * etan * ir2,
        eph_s * ir,
    ), near


@njit(nogil=True)
def far_point(d, v, p, par, grad):
    """Projected Norton field of one far ray, and its FBAR switch flag.

    The field is the value and nine local partials. d is the shifted ray,
    v the reflected source direction and p the testing direction. Source
    length and the sinc factor are applied by the caller.
    """
    x = d[0]
    y = d[1]
    z = d[2]
    h2 = x * x + y * y
    rho = np.sqrt(h2)
    r = np.sqrt(h2 + z * z)
    fields, near = _fields(r, rho, z, par[0], par[2], par[3], grad)
    return project(d, v, p, fields, grad), near
