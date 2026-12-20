"""Compare Fourier restrictions on the same triangular metal and drive."""

import argparse
from pathlib import Path

import numpy as np

from ...bends import fields, geometry, rwg, surface, tables
from . import flux, model


def _solve(mesh, order):
    return rwg.equation(mesh, order=order, degree=6 if order > 10 else 5)


def _power(mesh, currents):
    """Independent sphere integral, sharing radiation phases between solutions."""
    theta, phi, w = fields.sphere(10)
    n = np.column_stack((np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)))
    k = currents[0].k
    sources = [rwg.elements(mesh, c.outgoing) for c in currents]
    j = np.column_stack([y for x, y in sources])
    moment = np.empty((len(n), j.shape[1]), complex)
    for i in range(0, len(n), 32):
        sl = slice(i, i + 32)
        moment[sl] = np.exp(1j * k * (n[sl] @ sources[0][0].T)) @ j
    moment = moment.reshape(len(n), len(currents), 3)
    radial = np.einsum("tcd,td->tc", moment, n)
    transverse = moment - n[:, None] * radial[..., None]
    rad = (k / (4 * np.pi)) ** 2 * rwg.ETA / 2 * (w @ (abs(transverse) ** 2).sum(axis=-1))
    return rad


def _metrics(c, power, ref):
    accepted = 0.5 * (1 / c.z).real
    return dict(
        unknowns=c.unknowns,
        residual=c.residual,
        r_ohm=c.z.real,
        x_ohm=c.z.imag,
        dz_mohm=1000 * abs(c.z - ref.z),
        accepted_w=accepted,
        radiated_w=power,
        power_rel=abs(power / accepted - 1),
    )


def _bends(sides, arc, system):
    inc = system[1]
    n = inc.shape[0] // (6 * sides)
    # The arc and adjacent graded straight spans in geometry.bend.
    extra = len(arc) // 2
    local = np.ones(n, int)
    local[arc[0] - extra : arc[-1] + extra + 1] = 2
    for key, m in ((0, 0), (1, 1), ("local", local), (2, 2), (3, 3)):
        yield key, *model.solve(system, model.projection(inc, sides, m))
    c = rwg.unrestricted(system)
    yield "full", c, (inc.T @ c.outgoing.ravel()) / 2


def elbow(level, sides, radius, order):
    mesh, arc = model.elbow(level, sides, radius)
    system = _solve(mesh, order)
    modes, currents, edges = zip(*_bends(sides, arc, system))
    paths = flux.paths(arc, sides)
    f0, v0 = flux.traces(mesh, currents, paths, 6, 2)
    f, v = flux.traces(mesh, currents, paths, 10, 4)
    power = _power(mesh, currents)
    mid = arc[len(arc) // 2]
    for i, (name, c) in enumerate(zip(modes, currents)):
        worst = np.argmax(abs(f[:, i]))
        flow = -c.outgoing.reshape(-1, sides, 2, 3)[mid, :, 0, 2]
        phi = 2 * np.pi * (np.arange(sides) + 0.5) / sides
        first = 2 * (flow @ np.cos(phi)) / np.sinc(1 / sides)
        yield dict(
            level=level,
            sides=sides,
            radius_mm=radius,
            order=order,
            m=name,
            **_metrics(c, power[i], currents[-1]),
            mean_real_a=flow.sum().real,
            mean_imag_a=flow.sum().imag,
            c1_real_a=first.real,
            c1_imag_a=first.imag,
            patch=worst,
            flux_uv=1e6 * abs(f[worst, i]),
            trace_uv=1e6 * abs(v[:, i]).max(),
            flux_delta_uv=1e6 * abs(f[:, i] - f[:, -1]).max(),
            trace_delta_uv=1e6 * abs(v[:, i] - v[:, -1]).max(),
            flux_quad_uv=1e6 * abs(f[:, i] - f0[:, i]).max(),
            trace_quad_uv=1e6 * abs(v[:, i] - v0[:, i]).max(),
        )


def width(level, sides, radius, order):
    """Shrink the enhanced region while holding every triangle fixed."""
    mesh, arc = model.elbow(level, sides, radius)
    system = _solve(mesh, order)
    settings = [(m, extra) for m in (2, 3) for extra in (0, 1, 2, 2 * level)]
    currents = []
    for m, extra in settings:
        modes = np.ones(len(mesh.triangles) // (2 * sides), int)
        modes[arc[0] - extra : arc[-1] + 1 + extra] = m
        p = model.projection(system[1], sides, modes)
        currents.append(model.solve(system, p)[0])
    currents.append(rwg.unrestricted(system))
    f, v = flux.traces(mesh, currents, flux.paths(arc, sides), 10, 4)
    power = _power(mesh, currents)
    for i, (m, extra) in enumerate(settings):
        margin = (22 - radius) * (extra / (2 * level)) ** 2
        yield dict(
            level=level,
            sides=sides,
            radius_mm=radius,
            order=order,
            core_m=m,
            margin_mm=margin,
            **_metrics(currents[i], power[i], currents[-1]),
            flux_uv=1e6 * abs(f[:, i]).max(),
            trace_uv=1e6 * abs(v[:, i]).max(),
            flux_delta_uv=1e6 * abs(f[:, i] - f[:, -1]).max(),
            trace_delta_uv=1e6 * abs(v[:, i] - v[:, -1]).max(),
        )


def smooth(level, radius):
    t = geometry.bend(level, radius=radius / 1000, arcs=4 * level)
    pairs = surface.integrate(t, 3)
    currents = [surface.solve(pairs, m) for m in range(4)]
    for m, c in enumerate(currents):
        coeff, _ = fields.turn(c)
        first = coeff[1] if m else 0j
        yield dict(
            level=level,
            radius_mm=radius,
            m=m,
            r_ohm=c.z.real,
            x_ohm=c.z.imag,
            mean_real_a=coeff[0].real,
            mean_imag_a=coeff[0].imag,
            c1_real_a=first.real,
            c1_imag_a=first.imag,
            dz_mohm=1000 * abs(c.z - currents[-1].z),
        )


def fan(level, sides, angle, order):
    mesh, bands, cuts = model.fan(level, sides, angle)
    system = _solve(mesh, order)
    choices = [(m, width) for width in (1, 2) for m in (0, 1, 2)]
    currents = [
        model.solve(system, model.projection(system[1], sides, m, bands < width))[0]
        for m, width in choices
    ]
    choices.append(("full", 0))
    currents.append(rwg.unrestricted(system))
    power = _power(mesh, currents)
    ref, _ = model.junction(mesh, currents[-1], sides, cuts, level)
    for i, ((m, width), c) in enumerate(zip(choices, currents)):
        flows, charge = model.junction(mesh, c, sides, cuts, level)
        data = {}
        for j, name in enumerate(("main", "short", "bridge")):
            data[name + "_real_a"] = flows[j].real
            data[name + "_imag_a"] = flows[j].imag
            data[name + "_delta_ua"] = 1e6 * abs(flows[j] - ref[j])
        yield dict(
            level=level,
            sides=sides,
            angle_deg=angle,
            order=order,
            m=m,
            free_mm=1.5 * width,
            **_metrics(c, power[i], currents[-1]),
            **data,
            q_real_fc=1e15 * charge.real,
            q_imag_fc=1e15 * charge.imag,
            net_ua=1e6 * abs(flows.sum()),
            continuity_a=abs(flows.sum() + 2j * np.pi * mesh.hz * charge),
        )


def sensitivity(level, sides, radius, order):
    """Stationary derivative with a centered matrix difference, then re-solve."""
    mesh, arc = model.elbow(level, sides, radius)
    system = _solve(mesh, order)
    names, currents, edges = zip(*_bends(sides, arc, system))
    z = np.array([c.z for c in currents])
    x = np.stack(edges, axis=1)
    del system
    previous = None
    for h in (0.05, 0.025):
        gradients, direct = [], []
        for side in (-1, 1):
            moved, _ = model.elbow(level, sides, radius + side * h)
            if not np.array_equal(mesh.triangles, moved.triangles):
                raise ValueError("topology changed")
            system = _solve(moved, order)
            _, _, a, b = system
            gradients.append(z**2 * ((x * (a @ x)).sum(axis=0) - 2 * b @ x))
            direct.append(np.array([c.z for _, c, _ in _bends(sides, arc, system)]))
            del system, a
        g = (gradients[1] - gradients[0]) / (2 * h)
        fd = (direct[1] - direct[0]) / (2 * h)
        for i, name in enumerate(names):
            yield dict(
                level=level,
                sides=sides,
                radius_mm=radius,
                order=order,
                m=name,
                step_mm=h,
                dr_ohm_mm=g[i].real,
                dx_ohm_mm=g[i].imag,
                fd_r_ohm_mm=fd[i].real,
                fd_x_ohm_mm=fd[i].imag,
                fd_delta=abs(g[i] - fd[i]),
                step_change="" if previous is None else abs(g[i] - previous[i]),
                gradient_delta=abs(g[i] - g[-1]),
            )
        previous = g


RUNS = {
    elbow: [
        (1, 8, 2, 10),
        (2, 8, 2, 10),
        (2, 8, 2, 16),
        (1, 12, 2, 10),
        (2, 12, 2, 10),
        (3, 8, 2, 10),
        (2, 12, 4, 10),
    ],
    width: [(2, 12, 2, 10)],
    smooth: [(2, 2), (3, 2), (2, 4)],
    fan: [(1, 8, 60, 10), (1, 8, 60, 16), (2, 8, 60, 10), (1, 12, 60, 10), (2, 8, 75, 10)],
    sensitivity: [(1, 8, 2, 10), (2, 8, 2, 10)],
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--group", choices=[fn.__name__ for fn in RUNS])
    args = parser.parse_args()
    for fn, cases in RUNS.items():
        if args.group is not None and args.group != fn.__name__:
            continue
        rows = []
        for case in cases:
            print(fn.__name__, *case, flush=True)
            rows.extend(fn(*case))
        tables.save(args.out, fn.__name__, rows)


if __name__ == "__main__":
    main()
