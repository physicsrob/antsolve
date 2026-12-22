"""Freeze Antsolve's box solution and vary only its current-to-field map."""

from dataclasses import dataclass
from fractions import Fraction
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss
import torch

from experiments.solvers.validation.cube import deck
from antsolve import DefaultSolver, parse_program
from antsolve.kernels import NEC2 as profile
from antsolve.solvers import contact, sinusoidal
from antsolve.solvers.deck import _conditions, _wires
from antsolve.solvers.problem import Sampling, Voltage


@dataclass(frozen=True)
class Case:
    position: str = "center"
    mhz: int = 1140
    top: int = 21
    sides: int = 11
    intervals: int = 16
    lifted_mm: int = 0

    def prepare(self, decompose=False, dipole_mm=None):
        text = deck(self.position, self.mhz, self.top, self.intervals, pattern=True)
        cards = text.splitlines()
        if self.top:
            # The last four grids in cube.deck are the side walls.
            grids = [j for j, card in enumerate(cards) if card.startswith("SM ")]
            for j in grids[-4:]:
                assert cards[j].startswith("SM 11 11 ")
                cards[j] = cards[j].replace("SM 11 11 ", f"SM {self.sides} {self.sides} ")
            if self.lifted_mm:
                values = cards[1].split()
                for i in (5, 8):
                    values[i] = str(float(values[i]) + self.lifted_mm / 1000)
                cards[1] = " ".join(values)
        if dipole_mm is not None:
            x = dipole_mm / 1000
            bottom = 0.115 if self.top else 0.015
            cards.insert(2, f"GW 2 16 {x} 0 {bottom} {x} 0 {bottom + 0.06} .0008")
        event = parse_program("\n".join(cards) + "\n").executions[0]
        m = event.model
        assert bool(m.patch_connections) == (bool(self.top) and not self.lifted_mm)
        cuts = Sampling.from_counts(tuple(w.n for w in m.wires), 1)
        system = DefaultSolver().prepare(
            _wires(m),
            cuts,
            m.f * 1e6,
            retain=decompose,
            conditions=_conditions(event, cuts, {}, "free"),
        )
        sources = tuple(Voltage(0, 1, Fraction(i, 8), Fraction(i + 1, 8)) for i in DRIVES)
        if dipole_mm is not None:
            sources += (Voltage(1, 1, Fraction(7, 16), Fraction(9, 16)),)
        ports = system.multiport(sources)
        rx = [ports.excite(v) for v in torch.eye(len(sources), dtype=torch.complex128)]
        y = ports.admittance_s.numpy()
        np.testing.assert_allclose(np.stack([r.port_currents_a.numpy() for r in rx], 1), y)
        terms = reactions(system, sources, y) if decompose else []
        return rx, y, terms


def endpoint(r):
    ((number, side, _),) = r._plan.m.patch_connections
    i = number - 1
    a, b, c = (complex(term[i]) for term in r._abc)
    phase = side * profile.pi * float(r._geometry.length[i])
    return side * (a + b * np.sin(phase) + c * np.cos(phase))


DRIVES = (0, 3, 5)


def _hemisphere(order):
    mu, w = leggauss(order)
    mu = (1 + mu) / 2
    n = 2 * order
    theta = np.arccos(np.repeat(mu, n))
    phi = np.tile(2 * pi * np.arange(n) / n, order)
    weights = np.repeat(w * pi / n, n)
    c, s, u, v = np.cos(theta), np.sin(theta), np.cos(phi), np.sin(phi)
    radial = np.stack((s * u, s * v, c), -1)
    t = np.stack((c * u, c * v, -s), -1)
    p = np.stack((-v, u, 0 * v), -1)
    return theta, phi, radial, np.stack((t, p), 1), weights


def _parent(d, frame, child, current, order):
    """Quadrature on four triangles. The Jacobian cancels the 1/r singularity."""
    q, w = leggauss(order)
    normals = np.array([[1, 0], [0, 1], [-1, 0], [0, -1]])
    rays = normals[:, None] + np.roll(normals, -1, 0)[:, None] * q[:, None]
    t = d * (1 + q)
    xy = (t[:, None, None] * rays.reshape(-1, 2)).reshape(-1, 2)
    areas = np.outer(t * d * w, np.tile(w, 4)).ravel()
    signs = np.array([[1, 1], [-1, 1], [-1, -1], [1, -1]])
    shape = (1 + xy[:, None] * signs / d).prod(-1) / 4
    bilinear = np.einsum("nc,cjp->njp", shape, child)
    flux = (2 / (xy**2).sum(-1) - 1 / d**2) / (4 * pi)
    singular = (flux[:, None] * (xy @ frame))[:, :, None] * current
    return xy @ frame, areas[:, None, None] * (bilinear + singular)


def _rings(half, frame, offsets, currents, current, order):
    """K(x) = K(center) + I_end [F(x) − F(center)] on each adjacent rectangle."""
    q, w = leggauss(order)
    samples = np.stack(np.meshgrid(q, q), -1).reshape(-1, 2)
    dr = (samples * half[:, None]) @ frame
    areas = np.outer(half.prod(1), np.outer(w, w).ravel())

    def spread(r):
        return r / (2 * pi * (r * r).sum(-1, keepdims=True))

    points = offsets[:, None] + dr
    radial = spread(points) - spread(offsets)[:, None]
    values = currents[:, None] + radial[..., None] * current
    return points, values * areas[..., None, None]


def _sum_phase(kvec, xyz, moments):
    """Integral of exp(+j k·r) K(r) dS for horizontal sources at one height."""
    out = []
    assert np.max(abs(moments[:, 2])) < 1e-16
    flat = moments[:, :2].reshape(len(xyz), -1)
    for start in range(0, len(kvec), 64):
        phase = np.exp(1j * (kvec[start : start + 64, :2] @ xyz[:, :2].T))
        out.append(phase @ flat)
    return np.concatenate(out).reshape(len(kvec), 2, -1)


def compare(rx, angular=12, spatial=8):
    """Upper hemisphere rE components (V) with passive PEC imaging."""
    r = rx[0]
    p = r._surface
    wl = float(r._geometry.wavelength)
    theta, phi, radial, axes, weights = _hemisphere(angular)
    kvec = radial * (profile.two_pi / wl)
    scale = -1j * profile.patch_radiation_scale / wl
    args = (torch.from_numpy(theta), torch.from_numpy(phi))

    def standard(f):
        return np.stack([np.stack(f(resp, *args), 1) for resp in rx], -1)

    baseline = standard(type(r).far_field)
    fields = {"point": baseline}
    if p is not None:
        # Independently match the stock point moments, then give all regular
        # cells finite extent. This isolates an unrelated center-rule error.
        centers = p.center.numpy() * wl
        area = p.area.numpy() * wl**2
        tangents = p.tangent.numpy()
        aspect = np.array(p.aspect, float)
        half = np.sqrt(area[:, None] * np.stack((aspect, 1 / aspect), 1)) / 2
        currents = np.stack([x.patch_currents_a_per_m.numpy() for x in rx], -1)
        moments = (currents * area[:, None, None]).reshape(len(area), -1)
        child = np.zeros(len(area), bool)
        joined = r._plan.m.patch_connections
        if joined:
            ((_, _, first),) = joined
            child[first - 1 : first + 3] = True

        def project(shape):
            vector = np.zeros((len(theta), 3, len(rx)), dtype=complex)
            for z in (1, -1):
                vec = kvec * [1, 1, z]
                phase = np.exp(1j * (vec @ centers.T))
                if shape:
                    extent = half * (vec @ tangents.reshape(-1, 3).T).reshape(len(vec), -1, 2)
                    factor = np.sinc(extent / pi).prod(-1)
                    factor[:, child] = 1  # substituted separately below
                    phase *= factor
                total = (phase @ moments).reshape(vector.shape)
                vector += total * np.array([z, z, 1])[:, None]
            return scale * (axes @ vector)

        base_patch = project(False)
        wire = standard(type(r)._wire_field)
        np.testing.assert_allclose(wire + base_patch, baseline, rtol=2e-10, atol=1e-11)
        full = wire + project(True)
        if joined:
            current = np.array([endpoint(x) for x in rx])
            j = first - 1
            origin = centers[child].mean(0)
            d = np.sqrt(area[j]) / 2
            offsets, values = _parent(d, tangents[j], currents[child], current, spatial)
            parent = _sum_phase(kvec, offsets + origin, values)
            parent -= _sum_phase(kvec, centers[child], currents[child] * area[child, None, None])
            assert np.max(abs(offsets[:, 2])) < 1e-14

            ((_, idx, center, h, blend),) = contact.regions(p, joined)
            idx = idx.numpy()
            blend = blend.numpy()
            np.testing.assert_allclose(center.numpy() * wl, origin, atol=1e-14)
            np.testing.assert_allclose(h.numpy() * wl, half[idx], atol=1e-14)
            points, values = _rings(
                half[idx], tangents[idx], centers[idx] - origin, currents[idx], current, spatial
            )
            assert np.max(abs(points[..., 2])) < 1e-14
            old = currents[idx] * (area[idx] * blend)[:, None, None]
            rect = (points + origin).reshape(-1, 3)
            near = _sum_phase(
                kvec, rect, (values * blend[:, None, None, None]).reshape(-1, 3, len(rx))
            )
            near -= _sum_phase(kvec, centers[idx], old)
            extent = half[idx] * (kvec @ tangents[idx].reshape(-1, 3).T).reshape(len(theta), -1, 2)
            phase = np.exp(1j * (kvec[:, :2] @ centers[idx, :2].T))
            finite = (phase * (np.sinc(extent / pi).prod(-1) - 1)) @ old[:, :2].reshape(
                len(idx), -1
            )
            radial_only = near - finite.reshape(near.shape)

            def correction(value):
                phase_z = np.exp(1j * kvec[:, 2] * origin[2])
                return scale * (phase_z - phase_z.conj())[:, None, None] * (axes[:, :, :2] @ value)

            fields["parent"] = baseline + correction(parent)
            fields["local"] = baseline + correction(parent + near)
            full += correction(parent + radial_only)
        fields["finite"] = full
    return {
        name: np.einsum("d,dtp,dtq->pq", weights / profile.eta, field.conj(), field)
        for name, field in fields.items()
    }


def measure(case, refine=False):
    rx, y, terms = case.prepare(decompose=refine)
    gram = compare(rx)
    data = dict(vars(case))
    for j, name in enumerate(("base", "raised", "high")):
        data[name + "_G_mS"] = 1e3 * y[j, j].real
        data[name + "_B_mS"] = 1e3 * y[j, j].imag
        for key in ("point", "parent", "local", "finite"):
            data[name + "_" + key] = gram[key][j, j].real / y[j, j].real if key in gram else ""

    def error(i, j):
        return abs(y[i, j] - y[j, i]) * 2 / (abs(y[i, j]) + abs(y[j, i]))

    data["exchange_0_22p5"] = error(0, 1)
    data["exchange_22p5_37p5"] = error(1, 2)
    accept = (y + y.conj().T) / 2
    eig, v = np.linalg.eigh(accept)
    data["min_G_uS"] = 1e6 * eig[0]
    data["P_rad_at_min_uW"] = 0.5e6 * (v[:, 0].conj() @ gram["point"] @ v[:, 0]).real
    data["passive_bond_min_G_uS"] = 1e6 * np.linalg.eigvalsh(accept[1:, 1:])[0]
    for key, overrides in (("angular", dict(angular=16)), ("spatial", dict(spatial=12))):
        data[key + "_delta"] = ""
        if refine:
            fine = compare(rx, **overrides)
            data[key + "_delta"] = max(
                np.max(abs((g - fine[name]).diagonal() / y.diagonal().real))
                for name, g in gram.items()
            )
    return data, terms


def reactions(system, sources, y):
    """Attribute the transfer-admittance asymmetry to tested terms at fixed currents."""
    n = system.plan.n
    matrix = system.matrix[:n, :]
    unit = system.plan.voltage.new_zeros((n, len(sources)))
    for j, (s, weights) in enumerate(system._ports(sources)):
        unit[s, j] = weights
    rhs = system.mean.mH @ unit
    c, p = system._coefficients(system._voltage_rhs(rhs))
    np.testing.assert_allclose((rhs.T @ c).numpy(), y, atol=1e-12)
    tested, _ = system._wire_map()
    wire = sinusoidal.restrict(system.plan, system.trial, tested.mH).mH
    ((_, _, first),) = system.plan.m.patch_connections
    j = first - 1
    ((_, idx, *_),) = contact.regions(system.surface, system.plan.m.patch_connections)
    # The left block contains only direct wire reactions and the signed
    # radial column. The other columns multiply the two patch coefficients.
    terms = {"wire": wire @ c, "spreading": (matrix[:, :n] - wire) @ c}
    mask = torch.zeros(len(system.surface.area), dtype=torch.int64)
    mask[j : j + 4] = 1
    mask[idx] = 2
    for i, key in enumerate(("other", "split", "neighbors")):
        take = (mask == i).repeat_interleave(2)
        terms[key] = matrix[:, n:][:, take] @ p[take, :]
    np.testing.assert_allclose(sum(terms.values()).numpy(), rhs.numpy(), atol=1e-11)

    rows = []
    for key, term in terms.items():
        reaction = (c.T @ term).numpy()
        gap = (reaction.T - reaction)[0, 1]
        power = 0.5 * (c.mH @ term).numpy().diagonal().real
        rows.append(
            dict(
                term=key,
                real_gap_mS=1000 * gap.real,
                imag_gap_mS=1000 * gap.imag,
                base_mW=1000 * power[0],
                raised_mW=1000 * power[1],
            )
        )
    np.testing.assert_allclose(
        sum(row["real_gap_mS"] + 1j * row["imag_gap_mS"] for row in rows),
        1000 * (y[0, 1] - y[1, 0]),
        atol=1e-10,
    )
    return rows


def exchange(case, dipole_mm):
    """Place a separate 60 mm wire alongside the box and exchange unit drives."""
    rx, y, _ = case.prepare(dipole_mm=dipole_mm)
    power = compare(rx)["point"]
    ratios = power.diagonal().real / y.diagonal().real
    for i, start in enumerate(DRIVES):
        # The other two impressed voltages vanish. Inverting this two-port
        # gives open-circuit transfer impedances for the selected pair.
        sub = y[np.ix_([i, 3], [i, 3])]
        z = np.linalg.inv(sub)
        yield dict(
            top=case.top,
            lifted_mm=case.lifted_mm,
            x_mm=dipole_mm,
            drive_start_mm=7.5 * start,
            rod_ratio=ratios[i],
            dipole_ratio=ratios[3],
            rod_from_dipole_R_ohm=z[0, 1].real,
            rod_from_dipole_X_ohm=z[0, 1].imag,
            dipole_from_rod_R_ohm=z[1, 0].real,
            dipole_from_rod_X_ohm=z[1, 0].imag,
            exchange=2 * abs(z[0, 1] - z[1, 0]) / (abs(z[0, 1]) + abs(z[1, 0])),
            condition=np.linalg.cond(sub),
        )
