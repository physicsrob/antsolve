"""Experimental double precision thin-wire MoM, NumPy and PyTorch.

No PyNEC calls or reference arrays in the computation. Linear wire pieces
are uniform within a wire. Endpoint joins are explicit (coincident endpoints).
The final two matrix dimensions are observer x unknown. Leading dimensions
are independent simulations with common topology.
"""

from dataclasses import dataclass
from math import pi

import numpy as np

from .quadrature import K, fixed, legacy, moment

C0 = 299795637.69272923  # wavelength convention measured on PyNEC 2.4.1
ETA = 4e-7 * pi * C0
FIELD_SCALE = 4.771341189j


def dot(a, b):
    return (a * b).sum(-1)


class Algebra:
    def __init__(self, device=None):
        self.device = device
        if device is None:
            self.xp = np
        else:
            import torch

            self.xp = torch

    def arr(self, a, kind="float64"):
        if self.xp is np:
            return np.asarray(a, dtype=kind)
        return self.xp.as_tensor(a, dtype=getattr(self.xp, kind), device=self.device)


def links(model):
    """Return for each basis its attached segments, sides and end orientations."""
    points = {}
    index = 0
    for w in model.wires:
        for j in range(w.n):
            for side in (-1, 1):
                m = j + (side == 1)
                key = w.a if m == 0 else w.b if m == w.n else (index - j, m)
                points.setdefault(key, []).append((index, side))
            index += 1
    columns = [[] for _ in range(index)]
    for key, node in points.items():
        for i, s in node:
            for j, u in node:
                if i != j:
                    columns[i].append((j, s, u))
            if len(node) == 1 and model.ground == 1 and len(key) == 3 and key[2] == 0:
                # Reflected extension. Mirror current is evaluated at this end.
                columns[i].append((i, s, -s))
    width = max(map(len, columns))
    return [
        np.asarray(
            [col[k] if k < len(col) else (i, 0, 0) for i, col in enumerate(columns)], dtype=np.int64
        ).T
        for k in range(width)
    ]


@dataclass
class Geometry:
    center: object
    direction: object
    length: object
    radius: object
    wavelength: object


class SegmentOperator:
    """Unbatched topology indices with graph-independent interaction formulas.

    The default describes the free-space operator. A full Plan adds wire
    topology, source mappings, ground and extended-kernel end corrections.
    """

    def __init__(self, alg, idx, *, kh=1.0, uniform=False, ground=-1, ek=False, soil=None):
        self.alg = alg
        self.idx = idx
        self.n = len(idx)
        self.kh = kh
        self.uniform = uniform
        self.ground = ground
        self.ek = ek
        self.soil = soil

    def reflection(self, g, cosine):
        eps, sigma = self.soil
        wave = g.wavelength[(...,) + (None,) * (cosine.ndim - g.wavelength.ndim)]
        relative = eps - 1j * (ETA / K) * sigma * wave
        xp = self.alg.xp
        root = xp.sqrt(relative - 1 + cosine**2)
        return (
            (relative * cosine - root) / (relative * cosine + root),
            (root - cosine) / (root + cosine),
        )

    def interactions(self, g, rows, order=6, image=False):
        """Fields of three segment functions projected onto each test direction.
        Boundary terms follow from integrating the axial derivatives by parts.
        """
        xp = self.alg.xp
        src = g.center
        v = g.direction
        if image:
            flip = self.alg.arr([1, 1, -1])
            src = src * flip
            v = v * flip
        obs = g.direction[..., rows, None, :]
        displacement = g.center[..., rows, None, :] - src[..., None, :, :]
        z = dot(displacement, v[..., None, :, :])
        perp = displacement - z[..., None] * v[..., None, :, :]
        rho = xp.sqrt(dot(perp, perp) + g.radius[..., rows, None] ** 2)
        if image and self.ground == 0:
            # Apply the TE/TM dyadic to the test vector (symmetric transpose).
            x, y, dz = (displacement[..., i] for i in range(3))
            off_axis = x * x + y * y > 1e-12
            den = xp.sqrt(xp.where(off_axis, x * x + y * y, 1 + 0 * x))
            unit = xp.stack((-y, x, 0 * x), -1) / den[..., None] * off_axis[..., None]
            cosine = xp.where(off_axis, dz / xp.sqrt(z * z + rho * rho), 1 + 0 * z)
            tm, te = self.reflection(g, cosine)
            obs = tm[..., None] * obs + ((te - tm) * dot(obs, unit))[..., None] * unit
        axial = dot(obs, v[..., None, :, :])
        radial = dot(obs, perp) / rho
        h = g.length[..., None, :] / 2
        diag = (self.idx[rows, None] == self.idx[None, :]) & (not image)
        if order == "legacy":
            integral = legacy(xp, z, rho, h, diag)
        elif order == "moment":
            integral = moment(xp, z, rho, h, 6)
        else:
            integral = fixed(xp, z, rho, h, order)
        sin, cos = xp.sin(K * h), xp.cos(K * h)
        radius = g.radius[..., None, :]
        correction = (pi * radius) ** 2 if self.ek else 0
        a = -axial * K * K * integral * (1 - correction)
        b = c = 0
        for side in (-1, 1):
            x = side * h - z
            r = xp.sqrt(x * x + rho * rho)
            green = xp.exp(-1j * K * r) / r
            deriv = -green * (1 + 1j * K * r) / (r * r)
            if self.ek:
                # Second-order azimuthal average for observation outside the
                # source cylinder. Valid here for a single uniform wire.
                q = K * r
                p1 = 1 + 1j * q
                p2 = 3 * p1 - q * q
                p3 = (6 + 1j * q) * q * q - 15 * p1
                u = (radius / r) ** 2 / 2
                w = u * (rho / r) ** 2 / 2
                fr = green * (1 + w * p2)
                fz = fr - green * u * p1
                dr = deriv + green * w * p3 / (r * r)
                adjust = green * u * p2 / (r * r)
                dz = (dr + adjust) * x
                extended = self.ek_ends[side]
                da = radial * rho * (dr + 2 * adjust) - axial * (dz - correction * x * deriv)
                a = a + side * xp.where(extended, da, deriv * (radial * rho - axial * x))
                deriv_weight = xp.where(
                    extended,
                    axial * fz + radial * x * fr / rho,
                    axial * green + radial * x * green / rho,
                )
                value_weight = xp.where(
                    extended,
                    -axial * dz - radial * (fr + x * x * dr) / rho,
                    -axial * x * deriv - radial * (green + x * x * deriv) / rho,
                )
            else:
                a = a + side * deriv * (radial * rho - axial * x)
                deriv_weight = axial * green + radial * x * green / rho
                value_weight = -axial * x * deriv - radial * (green + x * x * deriv) / rho
            b = b + side * K * cos * deriv_weight + sin * value_weight
            c = c - K * sin * deriv_weight + side * cos * value_weight
        a, b, c = a * FIELD_SCALE, b * FIELD_SCALE, c * FIELD_SCALE
        if self.kh is not None:
            # At the historical KH cutoff the moment is collapsed to its center.
            r = xp.sqrt(z * z + rho * rho)
            kr = K * r
            factor = ETA * xp.exp(-1j * kr) / (K * r**4)
            longitudinal = (axial * z + radial * rho) * z * (1 - 1j / kr)
            transverse = (radial * z - axial * rho) * rho * (1 + 1j * (kr - 1 / kr)) / 2
            field = factor * (longitudinal + transverse)
            far = r >= self.kh
            a = xp.where(far, field * 2 * h, a)
            b = xp.where(far, 0j * b, b)
            c = xp.where(far, field * sin / pi, c)
        return (-a, -b, -c) if image else (a, b, c)

    def block(self, g, basis, rows, order, loads=None):
        if self.uniform:
            # The three bare interactions are Toeplitz before the endpoint
            # basis and loads. Even legacy integration can differ by sign.
            xp = self.alg.xp
            edge = self.interactions(g, self.idx[[0, -1]], order)
            offsets = self.idx[None, :] - self.idx[rows, None] + self.n - 1
            a, b, c = (
                xp.concatenate((x[..., 1, :-1], x[..., 0, :]), -1)[..., offsets] for x in edge
            )
        else:
            a, b, c = self.interactions(g, rows, order)
        if self.ground in (0, 1):
            m, n, o = self.interactions(g, rows, order, True)
            a, b, c = a + m, b + n, c + o
        if loads is not None:
            delta = (
                loads[..., rows, None]
                / g.length[..., rows, None]
                * (self.idx[rows, None] == self.idx[None, :])
            )
            a, c = a - delta, c - delta
        result = 0
        for j, aa, bb, cc in basis:
            result = (
                result
                + a[..., j] * aa[..., None, :]
                + b[..., j] * bb[..., None, :]
                + c[..., j] * cc[..., None, :]
            )
        return result


class Plan(SegmentOperator):
    """Fixed wire topology. Recompute electrical lengths and shape weights on demand."""

    def __init__(self, model, device=None, kh=1.0, uniform=False, *, fill=None):
        self.fill = fill
        if uniform and (len(model.wires) != 1 or model.ground != -1):
            raise ValueError("Offset reuse is proved here only for one straight free-space wire")
        if model.ground not in (-1, 0, 1):
            raise ValueError("Sommerfeld ground is reference-only")
        if model.ek and len({w.radius for w in model.wires}) != 1:
            raise ValueError("Extended kernel requires equal radii in these experiments")
        self.m = model
        alg = Algebra(device)
        super().__init__(
            alg,
            alg.arr(np.arange(model.n), "int64"),
            kh=kh,
            uniform=uniform,
            ground=model.ground,
            ek=model.ek,
            soil=model.soil,
        )
        self.conn = [tuple(alg.arr(a.copy(), "int64") for a in group) for group in links(model)]
        self.starts = alg.arr([w.a for w in model.wires])
        self.ends = alg.arr([w.b for w in model.wires])
        self.radius = alg.arr([w.radius for w in model.wires])
        self.count = alg.arr([w.n for w in model.wires])
        self.wid = alg.arr(
            np.repeat(np.arange(len(model.wires)), [w.n for w in model.wires]), "int64"
        )
        self.offsets = alg.arr(
            np.concatenate([(np.arange(w.n) + 0.5) / w.n - 0.5 for w in model.wires])
        )
        voltage = np.zeros(self.n, complex)
        self.feeds = []
        for tag, segment, v in model.sources:
            indices = [
                k
                for k, wtag in enumerate(
                    np.repeat([w.tag for w in model.wires], [w.n for w in model.wires])
                )
                if wtag == tag or tag == 0
            ]
            self.feeds.append(indices[segment - 1])
            voltage[self.feeds[-1]] += v
        self.voltage = alg.arr(voltage, "complex128")
        if model.ek:
            self.ek_ends = {}
            for sign in (-1, 1):
                # At sharp bends use ordinary end terms. Only the equal-radius,
                # non-branching test geometries are covered by this experiment.
                ordinary = 0 * self.idx
                direction = self.ends - self.starts
                direction = direction / alg.xp.sqrt(dot(direction, direction))[:, None]
                u = direction[self.wid]
                for j, edge, _ in self.conn:
                    ordinary = ordinary + ((edge == sign) & (abs(dot(u, u[j])) < 0.999999))
                self.ek_ends[sign] = ordinary == 0

    def geometry(self, frequency=None, starts=None, ends=None, radii=None):
        alg = self.alg
        wavelength = C0 / (alg.arr(self.m.f * 1e6 if frequency is None else frequency))
        a = self.starts if starts is None else starts
        b = self.ends if ends is None else ends
        v = b - a
        ll = alg.xp.sqrt(dot(v, v))
        direction = (v / ll[..., None])[..., self.wid, :]
        center = (0.5 * (a + b))[..., self.wid, :] + v[..., self.wid, :] * self.offsets[..., None]
        r = self.radius if radii is None else radii
        return Geometry(
            center / wavelength[..., None, None],
            direction,
            (ll / self.count)[..., self.wid] / wavelength[..., None],
            r[..., self.wid] / wavelength[..., None],
            wavelength,
        )

    def basis(self, g):
        """Two endpoint sums give every A+B sin(ks)+C cos(ks) coefficient.
        Return sparse columns in a padded list of (source index, A,B,C).
        """
        xp = self.alg.xp
        d = pi * g.length
        s, c = xp.sin(d), xp.cos(d)
        u = pi * g.radius
        beta = 1 / (-xp.log(u) - 0.577215664)
        cap = u * (1 - 0.5 * u * u) / (1 - u * u)
        ends = []
        for side in (-1, 1):
            adm = 0 * d
            for j, edge, _ in self.conn:
                adm = adm + (edge == side) * (beta * s / c)[..., j] / beta
            ends.append(xp.where(adm == 0, cap, adm))
        left, right = ends
        sn = 2 * s * c
        den = sn * (1 - left * right) + (c * c - s * s) * (left + right)
        hl = (2 * s * s + right * sn) / den
        hr = (2 * s * s + left * sn) / den
        terms = [(self.idx, 0 * hl - 1, (hl - hr) / (2 * c), (hl + hr) / (2 * s))]
        for j, side, other in self.conn:
            h = xp.where(side < 0, hl, hr)
            a = -side * other * h * (beta / sn)[..., j] / beta
            terms.append(
                (j, a, xp.where(j == self.idx, side, other) * a * s[..., j], -a * c[..., j])
            )
        return terms

    def model_loads(self, g):
        tags = np.repeat([w.tag for w in self.m.wires], [w.n for w in self.m.wires])
        omega = (1.883698955e9 / g.wavelength)[..., None]
        out = g.length * 0j
        for kind, tag, lo, hi, r, inductance, c in self.m.loads:
            indices = np.flatnonzero(tags == tag) if tag else np.arange(self.n)
            mask = np.zeros(self.n)
            mask[indices[(lo or 1) - 1 : hi or len(indices)]] = 1
            if kind == 0:
                z = r + 1j * omega * inductance - (1j / (omega * c) if c else 0)
            elif kind == 5:
                sigma_lambda = r * g.wavelength[..., None]
                if not bool(((2368.705 * sigma_lambda) ** 0.5 * g.radius > 110).all()):
                    raise ValueError("Only high skin-depth-parameter branch implemented")
                z = (1 + 1j) * 0.70710678 * (60 / sigma_lambda) ** 0.5 * g.length / g.radius
            else:
                raise ValueError("Unsupported load")
            out = out + self.alg.arr(mask) * z
        return out

    def assemble(self, g, basis, order="legacy", tile=None, loads=None):
        if self.m.loads and loads is None:
            loads = self.model_loads(g)
        if self.fill is not None:
            return self.fill(self, g, basis, order, tile, loads)
        if tile is None or tile >= self.n:
            return self.block(g, basis, slice(None), order, loads)
        pieces = [
            self.block(g, basis, slice(i, i + tile), order, loads) for i in range(0, self.n, tile)
        ]
        return self.alg.xp.concatenate(pieces, -2)

    def rhs(self, g, voltage=None):
        return -(self.voltage if voltage is None else voltage) / (
            g.length * g.wavelength[..., None]
        )

    def currents(self, g, basis, coeff):
        """Project expansion weights back to three local functions in amperes."""
        result = []
        for k in (1, 2, 3):
            term = coeff * basis[0][k]
            for group in basis[1:]:
                j = group[0]
                values = coeff * group[k]
                if self.alg.xp is np:
                    np.add.at(term, (..., j), values)
                else:
                    term = term.index_add(-1, j, values)
            result.append(term * g.wavelength[..., None])
        return tuple(result)

    def field(self, g, abc, theta, phi):
        """Complex rE components at infinity, theta/phi vectors in radians."""
        xp = self.alg.xp
        st, ct = xp.sin(theta), xp.cos(theta)
        sp, cp = xp.sin(phi), xp.cos(phi)
        er = xp.stack((st * cp, st * sp, ct), -1)
        et = xp.stack((ct * cp, ct * sp, -st), -1)
        ep = xp.stack((-sp, cp, sp * 0), -1)

        def contribution(v, pos):
            u = er @ v.swapaxes(-1, -2)
            phase = xp.exp(1j * K * (er @ pos.swapaxes(-1, -2)))
            d = g.length[..., None, :]
            a, b, c = [value[..., None, :] for value in abc]
            plus = xp.sinc(d * (u + 1))
            minus = xp.sinc(d * (u - 1))
            moment = (
                d
                * phase
                * (a * xp.sinc(d * u) + 0.5 * ((c - 1j * b) * plus + (c + 1j * b) * minus))
            )
            return moment @ (v + 0j)

        f = contribution(g.direction, g.center)
        if self.m.ground in (0, 1):
            flip = self.alg.arr([1, 1, -1])
            reflected = contribution(g.direction * flip, g.center * flip)
            if self.m.ground == 0:
                tm, te = self.reflection(g, ct + 0 * g.wavelength[..., None])
                reflected = (
                    tm[..., None] * reflected + ((te - tm) * dot(reflected, ep))[..., None] * ep
                )
            f = f - reflected
        return -1j * ETA / 2 * dot(f, et), -1j * ETA / 2 * dot(f, ep)

    def solve(self, g=None, voltage=None, **options):
        if g is None:
            g = self.geometry()
        basis = self.basis(g)
        matrix = self.assemble(g, basis, **options)
        rhs = self.rhs(g, voltage)
        coeff = self.alg.xp.linalg.solve(matrix, rhs[..., None])[..., 0]
        abc = self.currents(g, basis, coeff)
        return matrix, rhs, coeff, abc
