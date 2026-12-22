"""Double-precision wire method of moments for a fixed topology.

Coordinates and wire radii in the model are in metres. Assembly has one
row per observation and one column per expansion coefficient. Leading
batch dimensions can share topology, source mappings and EK end choices.
"""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
import torch

from . import domain, terrain
from .arrays import SnapshotRecord
from .electric import electric
from .loads import impedance
from .profile import NEC2


def dot(a, b):
    return (a * b).sum(-1)


class Algebra:
    """Convert input values without depending on PyTorch's default float type."""

    xp = torch

    def __init__(self, device):
        self.device = device

    def arr(self, a, kind="float64"):
        return torch.as_tensor(a, dtype=getattr(torch, kind), device=self.device)

    def real_override(self, value, name="geometry"):
        """Do not silently discard an imaginary component when casting."""
        complex_input = value.is_complex() if torch.is_tensor(value) else np.iscomplexobj(value)
        if complex_input:
            raise ValueError(f"expected real {name} values")
        try:
            return self.arr(value)
        except (TypeError, OverflowError) as error:
            raise ValueError(f"expected real {name} values") from error


def links(model):
    """Return for each basis its attached segments, sides and end orientations."""
    points = {}
    grounded = domain.grounded(model)
    index = 0
    for w in model.wires:
        for j in range(w.n):
            for side in (-1, 1):
                m = j + (side == 1)
                key = w.a if m == 0 else w.b if m == w.n else (index - j, m)
                if grounded and len(key) == 3 and key[2] == 0:
                    # GE 1 supersedes connections between wires on the plane.
                    key = (index, side, 0)
                points.setdefault(key, []).append((index, side))
            index += 1
    columns = [[] for _ in range(index)]
    for key, node in points.items():
        for i, s in node:
            for j, u in node:
                if i != j:
                    columns[i].append((j, s, u))
            if len(node) == 1 and grounded and len(key) == 3 and key[2] == 0:
                # Reflected extension. Mirror current is evaluated at this end.
                columns[i].append((i, s, -s))
    for segment, side, _ in getattr(model, "patch_connections", ()):
        # TBF/SBF replace a patch connection code by the segment itself.
        # The mixed operator adds the singular endpoint term separately.
        columns[segment - 1].append((segment - 1, side, -side))
    width = max(map(len, columns), default=0)
    return [
        np.asarray(
            [col[k] if k < len(col) else (i, 0, 0) for i, col in enumerate(columns)], dtype=np.int64
        ).T
        for k in range(width)
    ]


def _repeated_supports(connections):
    """Locate two distinct segments sharing both ends, once per fixed mesh."""
    for left, (j, side, _) in enumerate(connections, 1):
        on_left = (side == -1) & (j != np.arange(len(j)))
        if not on_left.any():
            continue
        for right, (k, end, _) in enumerate(connections, 1):
            both = on_left & (end == 1) & (j == k)
            if both.any():
                yield left, right, both


@dataclass(frozen=True)
class Geometry(SnapshotRecord):
    """Segment positions, dimensions in wavelengths, direction cosines and wavelength in m."""

    center: object
    direction: object
    length: object
    radius: object
    wavelength: object


class Plan:
    """A fixed topology with frequency-dependent basis and interactions.

    GN 2 uses one plan per frequency. Pass a matching SOMNEC GroundTable
    to reuse a grid or let the plan generate it at first assembly.
    """

    def __init__(self, model, device="cpu", kh=1.0, *, profile=NEC2, ground_table=None):
        if getattr(model, "patches", ()):
            raise ValueError("Plan handles wires only. Use antsolve.simulate for decks with patches.")
        if model.ground not in (-1, 0, 1, 2):
            raise ValueError("unsupported ground model")
        self.screen = getattr(model, "screen", None)
        if self.screen is not None:
            if (
                model.ground != 0
                or min(self.screen.count, self.screen.radius, self.screen.length) <= 0
            ):
                raise ValueError("a radial screen needs GN 0 and positive count, radius and length")
        self.sommerfeld = None
        if model.ground == 2:
            if any(min(w.a[2], w.b[2]) <= 0 for w in model.wires):
                raise ValueError("GN 2 requires wires above ground")
            from .ground import Sommerfeld

            self.sommerfeld = Sommerfeld(model, profile, device, ground_table)
        elif ground_table is not None:
            raise ValueError("a ground table requires GN 2")
        self.m = model
        self.profile = profile
        self.kh = kh
        self.ground = model.ground
        self.soil = model.soil
        self.ek = model.ek
        self.ek_ends = None
        self.n = model.n
        self.alg = alg = Algebra(device)
        self.idx = torch.arange(self.n, device=device)
        connections = links(model)
        self.conn = [tuple(alg.arr(a.copy(), "int64") for a in group) for group in connections]
        self._repeated = tuple(
            (left, right, alg.arr(mask, "bool"))
            for left, right, mask in _repeated_supports(connections)
        )
        self.starts = alg.arr([w.a for w in model.wires]).reshape(-1, 3)
        self.ends = alg.arr([w.b for w in model.wires]).reshape(-1, 3)
        self.radius = alg.arr([w.radius for w in model.wires])
        self.count = alg.arr([w.n for w in model.wires])
        self.wid = alg.arr(
            np.repeat(np.arange(len(model.wires)), [w.n for w in model.wires]), "int64"
        )
        self.offsets = alg.arr(
            np.concatenate([(np.arange(w.n) + 0.5) / w.n - 0.5 for w in model.wires])
            if model.wires
            else []
        )
        self.tags = np.repeat([w.tag for w in model.wires], [w.n for w in model.wires])
        voltage = np.zeros(self.n, complex)
        self.feeds = []
        for tag, segment, v in model.sources:
            indices = self._selection(tag)
            if not 1 <= segment <= len(indices):
                raise ValueError("source outside geometry")
            self.feeds.append(int(indices[segment - 1]))
            voltage[self.feeds[-1]] += v
        self.voltage = alg.arr(voltage, "complex128")
        if model.ek:
            direction = self.ends - self.starts
            direction = direction / torch.sqrt(dot(direction, direction))[:, None]
            self.ek_ends = self._ek_masks(direction[self.wid], self.radius[self.wid])

    @torch.no_grad()
    def _ek_masks(self, u, r):
        masks = {}
        for sign in (-1, 1):
            # CMWW and NEFLD use ordinary terms at bends and multiple
            # junctions. A grounded segment points back to itself. Its
            # reflected continuation is straight only for a vertical wire.
            count = 0 * self.idx
            ordinary = torch.zeros_like(self.idx, dtype=torch.bool)
            for j, edge, _ in self.conn:
                attached = edge == sign
                count = count + attached
                tilted_image = (j == self.idx) & (u[..., 0] ** 2 + u[..., 1] ** 2 > 1e-8)
                change = (
                    (abs(dot(u, u[..., j, :])) < 0.999999)
                    | tilted_image
                    | (abs(r[..., j] / r - 1) > 1e-6)
                )
                ordinary = ordinary | (attached & change)
            masks[sign] = (~ordinary) & (count < 2)
        return masks

    @cached_property
    def _nodes(self):
        return domain.Nodes(self.m, self.alg)

    def _selection(self, tag):
        return np.flatnonzero(self.tags == tag) if tag else np.arange(self.n)

    def _load_indices(self, tag, lo, hi, start=0):
        indices = self._selection(tag)
        if start and (tag or not lo):
            # With GF, LOAD selects only added segments. Absolute ranges
            # keep their original numbers and may not target a saved row.
            indices = indices[indices >= start]
        selected = indices[(lo or 1) - 1 : hi or lo or len(indices)]
        if not len(selected):
            raise ValueError("load outside geometry")
        return selected

    @torch.no_grad()
    def _check_load_copies(self, g):
        """LOAD copies the first cell's impedance, including its geometric factors."""
        cell = getattr(self.m, "cell_n", self.n)
        if not 0 < cell < self.n:
            return
        for kind, tag, lo, hi, *_ in self.m.loads:
            if kind not in (2, 3, 5):
                continue
            indices = self._load_indices(tag, lo, hi)
            selected = indices[indices < cell]
            for name in (("length", "radius") if kind == 5 else ("length",)):
                cells = getattr(g, name).unflatten(-1, (-1, cell))[..., selected]
                if not torch.allclose(cells, cells[..., :1, :], rtol=1e-9, atol=0):
                    raise ValueError(
                        f"LD {kind} requires equal {name} across symmetric copies, "
                        "expand the geometry for independent changes"
                    )

    def geometry(self, frequency=None, starts=None, ends=None, radii=None, *, frequency_hz=None):
        """Normalize a fixed geometry. Both frequency keywords use Hz. Model.f uses MHz.

        Override arrays are in metres per resolved wire span. Batch dimensions
        broadcast. A different set of contacts or EK choices needs a new Plan.
        """
        if frequency_hz is not None:
            if frequency is not None:
                raise ValueError("specify either frequency or frequency_hz")
            frequency = frequency_hz
        moved = starts is not None or ends is not None
        checked = moved or radii is not None or frequency is not None
        alg = self.alg
        f_mhz = self.m.f if frequency is None else alg.real_override(frequency) / 1e6
        wavelength = alg.arr(self.profile.wavelength(f_mhz))
        a = self.starts if starts is None else alg.real_override(starts)
        b = self.ends if ends is None else alg.real_override(ends)
        r = self.radius if radii is None else alg.real_override(radii)
        if checked:
            domain.check_shapes(a, b, r, wavelength, len(self.m.wires))
        if self.sommerfeld is not None:
            self.sommerfeld.check_wavelength(wavelength)
            if moved and ((a[..., 2] <= 0).any() or (b[..., 2] <= 0).any()):
                raise ValueError("GN 2 requires wires above ground")
        v = b - a
        lengths = torch.sqrt(dot(v, v))
        direction = (v / lengths[..., None])[..., self.wid, :]
        center = (0.5 * (a + b))[..., self.wid, :] + v[..., self.wid, :] * self.offsets[..., None]
        segment_lengths = lengths / self.count
        segment_radii = r[..., self.wid]
        geometry = Geometry(
            center / wavelength[..., None, None],
            direction,
            segment_lengths[..., self.wid] / wavelength[..., None],
            segment_radii / wavelength[..., None],
            wavelength,
        )
        if checked:
            domain.check_dimensions(geometry)
            if moved:
                self._nodes.check(a, b, segment_lengths)
            if self.m.loads and (moved or radii is not None):
                self._check_load_copies(geometry)
            if self.ek_ends is not None and (moved or radii is not None):
                masks = self._ek_masks(direction, segment_radii)
                if any((value != self.ek_ends[side]).any() for side, value in masks.items()):
                    raise ValueError("EK endpoint choice changed, rebuild the plan")
        return geometry

    def basis(self, g):
        """Two endpoint sums give every A+B sin(ks)+C cos(ks) coefficient.
        Return sparse columns in a padded list of (source index, A,B,C).
        """
        d = self.profile.pi * g.length
        s, c = torch.sin(d), torch.cos(d)
        u = self.profile.pi * g.radius
        beta = 1 / (-torch.log(u) - 0.577215664)
        cap = u * (1 - 0.5 * u * u) / (1 - u * u)
        sn = 2 * s * c
        cs = c * c - s * s
        # SBF/TBF use a short polynomial for 1 - cos(2d) on short wires.
        q = 4 * d**2
        omc = torch.where(d <= 0.015, ((1.3888889e-3 * q - 4.1666666667e-2) * q + 0.5) * q, 1 - cs)
        junction = beta * omc / sn
        ends = []
        for side in (-1, 1):
            adm = 0 * d
            for j, edge, _ in self.conn:
                adm = adm + (edge == side) * junction[..., j] / beta
            ends.append(torch.where(adm == 0, cap, adm))
        left, right = ends
        den = sn * (1 - left * right) + cs * (left + right)
        hl = (omc + right * sn) / den
        hr = (omc + left * sn) / den
        terms = [(self.idx, 0 * hl - 1, (hl - hr) / (2 * c), (hl + hr) / (2 * s))]
        for j, side, other in self.conn:
            h = torch.where(side < 0, hl, hr)
            a = -side * other * h * (beta / sn)[..., j] / beta
            terms.append(
                (j, a, torch.where(j == self.idx, side, other) * a * s[..., j], -a * c[..., j])
            )
        return terms

    def reflection(self, g, cosine, *, pairwise=False):
        """TM and TE per far-field direction or per observer/source pair."""
        if self.sommerfeld is None:
            eps, sigma = self.soil
            # Reserve only the physical axes. All leading batch dimensions,
            # including independent geometries and angles, align on the right.
            wave = g.wavelength[..., None, None] if pairwise else g.wavelength[..., None]
            relative = eps - 1j * self.profile.soil_loss * sigma * wave
        else:
            self.sommerfeld.check_wavelength(g.wavelength)
            relative = self.sommerfeld.epsc
        root = torch.sqrt(relative - 1 + cosine**2)
        return (
            (relative * cosine - root) / (relative * cosine + root),
            (root - cosine) / (root + cosine),
        )

    def image_factors(self, g, displacement, distance, *, sources=slice(None)):
        """Horizontal polarization and EFLD/HSFLD reflection coefficients."""
        x, y, dz = displacement.unbind(-1)
        off_axis = x * x + y * y > 1e-12
        den = torch.sqrt(torch.where(off_axis, x * x + y * y, 1.0))
        unit = torch.stack((-y, x, 0 * x), -1) / den[..., None] * off_axis[..., None]
        cosine = torch.where(off_axis, dz / distance, 1.0)
        if self.screen is not None:
            return unit, *terrain.image(self, g, cosine, displacement, g.center[..., sources, :])
        return unit, *self.reflection(g, cosine, pairwise=True)

    def interactions(self, g, rows, order="legacy", image=False):
        """Project EFLD from each source onto the requested test directions."""
        return self._interactions(g, rows, order, image)[0]

    def _interactions(self, g, rows, order, image, direct=None, *, sources=slice(None)):
        """GN 2 also needs the unprojected constant-current field for ROM2."""
        if order != "legacy":
            raise ValueError("only legacy quadrature is supported")
        src = g.center[..., sources, :]
        v = g.direction[..., sources, :]
        if image:
            flip = self.alg.arr([1, 1, -1])
            src = src * flip
            v = v * flip
        obs = g.direction[..., rows, None, :]
        displacement = g.center[..., rows, None, :] - src[..., None, :, :]
        z = dot(displacement, v[..., None, :, :])
        perp = displacement - z[..., None] * v[..., None, :, :]
        rho = torch.sqrt(dot(perp, perp) + g.radius[..., rows, None] ** 2)
        if image and self.ground == 0:
            # Reflect the test vector. The reflection tensor is symmetric.
            unit, tm, te = self.image_factors(
                g, displacement, torch.sqrt(z * z + rho * rho), sources=sources
            )
            obs = tm[..., None] * obs + ((te - tm) * dot(obs, unit))[..., None] * unit
        axial = dot(obs, v[..., None, :, :])
        radial = dot(obs, perp) / rho
        h = g.length[..., None, sources] / 2
        diag = (self.idx[rows, None] == self.idx[None, sources]) & (not image)
        responses = electric(
            z,
            rho,
            h,
            diag,
            self.kh,
            self.profile,
            radius=g.radius[..., None, sources],
            ek_ends=(
                None if self.ek_ends is None else {k: v[sources] for k, v in self.ek_ends.items()}
            ),
        )
        sign = -1 if image else 1
        tested = tuple(sign * (axial * ez + radial * er) for ez, er in responses)
        if self.sommerfeld is None:
            return tested, None
        ez, er = responses[0]
        constant = ez[..., None] * v[..., None, :, :] + (er / rho)[..., None] * perp
        if not image:
            return tested, constant
        if direct is None:
            _, direct = self._interactions(g, rows, order, False, sources=sources)
        ground = self.sommerfeld
        ground.check_wavelength(g.wavelength)
        correction = ground.correction(
            displacement,
            v[..., None, :, :],
            g.radius[..., rows, None],
            g.length[..., None, sources],
            direct - ground.frati * constant,
        )
        projected = dot(correction, obs[..., None, :]).unbind(-1)
        return tuple(ground.frati * t + c for t, c in zip(tested, projected)), None

    def matrix_basis(self, basis):
        """TRIO visits both ends. SBF returns its last match on each visit.

        TBF instead keeps each contribution for current recovery. The two
        differ only for overlapping segments that share both junctions.
        """
        if not self._repeated:
            return basis
        terms = list(basis)
        for left, right, mask in self._repeated:
            j, *abc = terms[left]
            terms[left] = (
                j,
                *(torch.where(mask, y, x) for x, y in zip(abc, basis[right][1:], strict=True)),
            )
        return terms

    def block(self, g, basis, rows, order, loads=None, *, columns=None):
        """Test a set of rows against all or selected expansion columns.

        A basis column also radiates from its neighbours. Restrict EFLD to
        the union of those supports when filling a saved-system extension.
        """
        basis = self.matrix_basis(basis)
        sources = slice(None)
        if columns is not None:
            support = torch.stack([term[0][columns] for term in basis])
            sources, mapping = torch.unique(support, return_inverse=True)
            basis = [
                (j, a[..., columns], b[..., columns], c[..., columns])
                for j, (_, a, b, c) in zip(mapping, basis, strict=True)
            ]
        (a, b, c), direct = self._interactions(g, rows, order, False, sources=sources)
        if self.ground in (0, 1, 2):
            (m, n, o), _ = self._interactions(g, rows, order, True, direct, sources=sources)
            a, b, c = a + m, b + n, c + o
        if loads is not None:
            delta = (
                loads[..., rows, None]
                / g.length[..., rows, None]
                * (self.idx[rows, None] == self.idx[None, sources])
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

    def model_loads(self, g, *, start=0, repeat=True):
        """Sum LD 0–5 cards, returning per-segment loads in ohms.

        Host geometry is also accepted for diagnostics on overlapping cards.
        """
        length = self.alg.arr(g.length)
        radius = self.alg.arr(g.radius)
        wave = self.alg.arr(g.wavelength)[..., None]
        out = torch.zeros_like(length, dtype=torch.complex128)
        for kind, tag, lo, hi, r, inductance, capacitance in self.m.loads:
            selected = self._load_indices(tag, lo, hi, start)
            z = impedance(kind, r, inductance, capacitance, length, radius, wave, self.profile)
            mask = np.zeros(self.n)
            mask[selected] = 1
            out = out + self.alg.arr(mask) * z
        cell = getattr(self.m, "cell_n", self.n)
        if repeat and not start and 0 < cell < self.n:
            # LOAD fills ZARRAY first, then copies the first cell into every
            # image. Overlap diagnostics precede this step.
            out = out[..., :cell]
            out = torch.cat([out] * (self.n // cell), dim=-1)
        return out if torch.is_tensor(g.length) else out.cpu().numpy()

    def _segment_values(self, g, name, value):
        """Only the batch axes may broadcast. A single feed is not a uniform drive."""
        try:
            values = self.alg.arr(value, "complex128")
        except (TypeError, OverflowError, ValueError) as exc:
            raise ValueError(f"expected complex {name} per segment") from exc
        domain.check_segment_axis(name, values, self.n)
        if values.numel() == 0 or not torch.isfinite(values).all():
            raise ValueError(f"{name} must contain finite values in every batch")
        try:
            torch.broadcast_shapes(g.length.shape, g.radius.shape, values.shape)
        except RuntimeError as exc:
            raise ValueError(f"incompatible {name} and geometry batch dimensions") from exc
        return values

    def assemble(self, g, basis, order="legacy", tile=64, loads=None):
        """Assemble the complex matrix in observer rows and expansion columns."""
        if loads is not None:
            loads = self._segment_values(g, "loads", loads)
        elif self.m.loads:
            loads = self.model_loads(g)
        if tile is not None and tile < 1:
            raise ValueError("tile size must be positive")
        if tile is None or tile >= self.n:
            return self.block(g, basis, slice(None), order, loads)
        pieces = [
            self.block(g, basis, slice(i, i + tile), order, loads) for i in range(0, self.n, tile)
        ]
        return torch.cat(pieces, -2)

    def rhs(self, g, voltage=None):
        """Use the resolved drive or a complete vector of segment voltages in V."""
        drive = self.voltage if voltage is None else self._segment_values(g, "voltage", voltage)
        return -drive / (g.length * g.wavelength[..., None])

    def currents(self, g, basis, coeff):
        """Project expansion weights back to three local functions in amperes."""
        domain.check_segment_axis("expansion coefficient", coeff, self.n)
        result = []
        for k in (1, 2, 3):
            term = coeff * basis[0][k]
            for group in basis[1:]:
                j = group[0]
                values = coeff * group[k]
                term = term.index_add(-1, j, values)
            result.append(term * g.wavelength[..., None])
        return tuple(result)

    def field(self, g, abc, theta, phi, *, mode=0, cliff=None):
        """Complex rE components in V, with paired theta/phi angles in radians.

        Pass all three current arrays with one value per segment. The
        output's last axis indexes observations. A scalar pair keeps an axis of
        length one. Leading dimensions broadcast with the solution batch.
        """
        abc = domain.check_currents(abc, self.n)
        if mode not in (0, 2, 3, 4, 5, 6):
            raise ValueError("unsupported far-field mode")
        if mode == 4 and self.ground == -1:
            mode = 0
        if mode and (self.ground == -1 or (mode != 4 and cliff is None)):
            raise ValueError("missing far-field ground parameters")
        if mode >= 4 and self.screen is None:
            raise ValueError("missing radial screen")
        # A rank-one direction vector makes matmul drop the observation
        # axis. That can pair phases from one frequency with another's
        # currents when the solution has a leading batch dimension.
        angles = (self.alg.real_override(v, "angle") for v in (theta, phi))
        try:
            theta, phi = torch.broadcast_tensors(*torch.atleast_1d(*angles))
        except RuntimeError as exc:
            raise ValueError("incompatible theta and phi dimensions") from exc
        st, ct = torch.sin(theta), torch.cos(theta)
        sp, cp = torch.sin(phi), torch.cos(phi)
        er = torch.stack((st * cp, st * sp, ct), -1)
        et = torch.stack((ct * cp, ct * sp, -st), -1)
        ep = torch.stack((-sp, cp, sp * 0), -1)

        def sinc(x, small):
            return torch.where(small, 1 - x**2 / 6, torch.sin(x) / torch.where(small, 1, x))

        def contribution(v, pos, factors=None):
            # FFLD integrates the three segment functions analytically.
            u = er @ v.swapaxes(-1, -2)
            phase = torch.exp(1j * self.profile.two_pi * (er @ pos.swapaxes(-1, -2)))
            d = self.profile.pi * g.length[..., None, :]
            a, b, c = (value[..., None, :] for value in abc)
            plus, minus = d * (1 + u), d * (1 - u)
            sp = sinc(plus, abs(plus) < 1e-7)
            sm = sinc(minus, abs(minus) < 1e-7)
            moment = d * (2 * a * sinc(d * u, abs(u) < 1e-7) - 1j * b * (sp - sm) + c * (sp + sm))
            weight = phase * moment
            if factors is None:
                return weight @ (v + 0j)
            # FFLD can vary the coefficient and delay from one segment
            # to the next. Fold each polarization into the segment weights.
            tm, te = factors
            vector = (weight * tm) @ (v + 0j)
            across = (weight * (te - tm)) @ (v + 0j)
            return vector + dot(across, ep)[..., None] * ep

        f = contribution(g.direction, g.center)
        if self.m.ground in (0, 1, 2):
            flip = self.alg.arr([1, 1, -1])
            factors = terrain.far(self, g, theta, phi, mode, cliff) if mode >= 2 else None
            reflected = contribution(g.direction * flip, g.center * flip, factors)
            if self.m.ground in (0, 2) and factors is None:
                tm, te = self.reflection(g, ct)
                reflected = (
                    tm[..., None] * reflected + ((te - tm) * dot(reflected, ep))[..., None] * ep
                )
            f = f - reflected
        scale = -1j * self.profile.radiation_scale
        return scale * dot(f, et), scale * dot(f, ep)

    def solve(self, g=None, voltage=None, **options):
        """Solve one wire system or a broadcast batch.

        Explicit voltage (V) and loads (ohm) replace the deck values. Each
        has shape (..., n) in segment order, including undriven segments.
        """
        if g is None:
            g = self.geometry()
        rhs = self.rhs(g, voltage)
        basis = self.basis(g)
        matrix = self.assemble(g, basis, **options)
        if voltage is not None and options.get("loads") is not None:
            try:
                torch.broadcast_shapes(matrix.shape[:-2], rhs.shape[:-1])
            except RuntimeError as exc:
                raise ValueError("incompatible voltage and loads batch dimensions") from exc
        coeff = torch.linalg.solve(matrix, rhs[..., None])[..., 0]
        abc = self.currents(g, basis, coeff)
        return matrix, rhs, coeff, abc
