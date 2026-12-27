"""Compiled pair loops of the tabulated Sommerfeld correction.

One loop per ordered pair replaces the batched source integration, the
testing and their replayed derivatives, always with both radius samples.
The loops index without bounds checks and run on the calling thread.
``integrals._earth_batch`` validates every shape before it calls them.
"""

import numpy as np
from numba import njit

from .earth_ray import ray
from .earth_source import scratch


@njit(nogil=True)
def values(lo, hi, start, perm, delta, u, v, T, a, s, w, kr, par, mirror, out, near):
    """Fill out[m] and near[m], the pairs where rounding can pick a branch."""
    zero = (0j, 0j, 0j)
    cuts = scratch(par)  # one per call, so thread ranges never share it
    for m in range(lo, hi):
        dx, dy, dz = delta[m, 0], delta[m, 1], delta[m, 2]
        ux, uy, uz = u[m, 0], u[m, 1], u[m, 2]
        uu = (ux, uy, uz)
        vv = (v[m, 0], v[m, 1], v[m, 2])
        half, radius = T[m], a[m]
        a00 = a01 = a02 = a10 = a11 = a12 = a20 = a21 = a22 = 0j
        flag = False
        for q in range(start[m], start[m + 1]):
            n = perm[q]
            sn = s[n]
            r = ray(
                (dx + sn * ux, dy + sn * uy, dz + sn * uz),
                uu,
                vv,
                half,
                radius,
                par,
                False,
                zero,
                mirror,
                cuts,
            )
            flag = flag or r[14]
            x = kr * sn
            h = np.sin(0.5 * x)
            b1, b2 = np.sin(x), -2.0 * h * h
            z0 = -w[n] * r[0]
            z1 = -w[n] * r[1]
            z2 = -w[n] * (r[2] - r[0])
            a00 += z0
            a01 += z1
            a02 += z2
            a10 += b1 * z0
            a11 += b1 * z1
            a12 += b1 * z2
            a20 += b2 * z0
            a21 += b2 * z1
            a22 += b2 * z2
        out[m, 0, 0], out[m, 0, 1], out[m, 0, 2] = a00, a01, a02
        out[m, 1, 0], out[m, 1, 1], out[m, 1, 2] = a10, a11, a12
        out[m, 2, 0], out[m, 2, 1], out[m, 2, 2] = a20, a21, a22
        near[m] = flag


@njit(nogil=True)
def adjoint(
    lo,
    hi,
    start,
    perm,
    delta,
    u,
    v,
    T,
    a,
    s,
    w,
    kr,
    par,
    seed,
    gdelta,
    gu,
    gv,
    gT,
    ga,
    gs,
    gw,
):
    """Pullback of ``values``. The caller keeps the pairs it flagged out."""
    cuts = scratch(par)
    for m in range(lo, hi):
        dx, dy, dz = delta[m, 0], delta[m, 1], delta[m, 2]
        ux, uy, uz = u[m, 0], u[m, 1], u[m, 2]
        uu = (ux, uy, uz)
        vv = (v[m, 0], v[m, 1], v[m, 2])
        half, radius = T[m], a[m]
        g00, g01, g02 = seed[m, 0, 0], seed[m, 0, 1], seed[m, 0, 2]
        g10, g11, g12 = seed[m, 1, 0], seed[m, 1, 1], seed[m, 1, 2]
        g20, g21, g22 = seed[m, 2, 0], seed[m, 2, 1], seed[m, 2, 2]
        pdx = pdy = pdz = pux = puy = puz = pvx = pvy = pvz = pT = pa = 0.0
        for q in range(start[m], start[m + 1]):
            n = perm[q]
            sn, wn = s[n], w[n]
            x = kr * sn
            h = np.sin(0.5 * x)
            b1, b2 = np.sin(x), -2.0 * h * h
            # Seed of the tested columns z = (y0, y1, y2 - y0) before -w.
            c0 = g00 + b1 * g10 + b2 * g20
            c1 = g01 + b1 * g11 + b2 * g21
            c2 = g02 + b1 * g12 + b2 * g22
            r = ray(
                (dx + sn * ux, dy + sn * uy, dz + sn * uz),
                uu,
                vv,
                half,
                radius,
                par,
                True,
                (-wn * (c0 - c2), -wn * c1, -wn * c2),
                False,
                cuts,
            )
            z0, z1, z2 = r[0], r[1], r[2] - r[0]
            gw[n] = -(
                (c0.real * z0.real + c0.imag * z0.imag)
                + (c1.real * z1.real + c1.imag * z1.imag)
                + (c2.real * z2.real + c2.imag * z2.imag)
            )
            # Receiver basis slope: d/ds (1, sin, cos - 1)(K s).
            f1, f2 = kr * np.cos(x), -kr * b1
            e0 = f1 * g10 + f2 * g20
            e1 = f1 * g11 + f2 * g21
            e2 = f1 * g12 + f2 * g22
            moved = -wn * (
                (e0.real * z0.real + e0.imag * z0.imag)
                + (e1.real * z1.real + e1.imag * z1.imag)
                + (e2.real * z2.real + e2.imag * z2.imag)
            )
            qx, qy, qz = r[3], r[4], r[5]
            gs[n] = moved + qx * ux + qy * uy + qz * uz
            pdx += qx
            pdy += qy
            pdz += qz
            pux += r[6] + sn * qx
            puy += r[7] + sn * qy
            puz += r[8] + sn * qz
            pvx += r[9]
            pvy += r[10]
            pvz += r[11]
            pT += r[12]
            pa += r[13]
        gdelta[m, 0], gdelta[m, 1], gdelta[m, 2] = pdx, pdy, pdz
        gu[m, 0], gu[m, 1], gu[m, 2] = pux, puy, puz
        gv[m, 0], gv[m, 1], gv[m, 2] = pvx, pvy, pvz
        gT[m] = pT
        ga[m] = pa
