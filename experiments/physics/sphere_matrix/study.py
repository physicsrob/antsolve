"""Print the checks or write reproducible wire and boundary convergence tables."""

import argparse
from pathlib import Path

import numpy as np

from ..boundary.reference import sphere_rule
from ..boundary.study import parts, write
from . import model as m


def relative(z, ref):
    return np.linalg.norm(z - ref) / np.linalg.norm(ref)


def reference(case, subdivisions=1, **options):
    a, direction = m.fixture(case, subdivisions, **options)
    projected = m.waves(a)
    z, de = m.mie(a, projected)
    return a, direction, projected, z, de, m.solve(a, z)


def wires():
    for case in m.CENTERS:
        a, direction, projected, z, de, f = reference(case)
        b = m.budget(a, f.current, projected)
        yield dict(
            case=case,
            subdivisions=1,
            dof=a.nwire,
            degree=48,
            order=12,
            rings=1,
            **parts("bare", f.bare),
            **parts("shift", f.shift),
            **parts("frozen", f.frozen),
            **parts("slope", f.slope(de)),
            **parts("translation", b.translation @ direction),
            norm_ohm=np.linalg.norm(z),
            radiation_W=b.radiation,
            loss_W=b.absorption,
            flux_error_W=abs(b.inward - b.absorption),
            power_residual_W=(f.bare + f.shift).real / 2 - b.absorption - b.radiation,
            slope_error=abs(f.slope(de) - b.material),
        )
        for subdivisions, degree, order, rings in [
            (1, 24, 12, 1),
            (1, 32, 12, 1),
            (1, 64, 12, 1),
            (1, 48, 6, 1),
            (1, 48, 16, 1),
            (1, 48, 12, 4),
            (1, 48, 12, 8),
            (2, 48, 12, 1),
            (4, 48, 12, 1),
            (8, 48, 12, 1),
        ]:
            if case == "far" and (subdivisions not in (4, 8) or rings > 1):
                continue
            line, _ = m.fixture(case, subdivisions)
            if degree <= 48 and subdivisions == rings == 1 and order == 12:
                p = projected[:degree]
            else:
                p = m.waves(line, degree, order, rings)
            y, dy = m.mie(line, p)
            result = m.solve(line, y)
            yield dict(
                case=case,
                subdivisions=subdivisions,
                dof=line.nwire,
                degree=degree,
                order=order,
                rings=rings,
                **parts("bare", result.bare),
                **parts("shift", result.shift),
                **parts("frozen", result.frozen),
                **parts("slope", result.slope(dy)),
                norm_ohm=np.linalg.norm(y),
                shift_change=relative(result.shift, f.shift),
                matrix_change=relative(y, z) if subdivisions == 1 else None,
            )


def panel_power(a, body, f, c, q, order=10):
    u, w = sphere_rule(order)
    scattered = body.far(q @ f.current, u)
    direct = m.direct_far(a, f.current, u)

    def power(field):
        return w @ np.sum(abs(field) ** 2, axis=1) / (2 * m.ETA)

    radiated = power(direct + scattered)
    loss = np.vdot(c @ f.current, q @ f.current).real / 2 - power(scattered)
    return radiated, loss, (f.bare + f.shift).real / 2 - radiated - loss


def translated(a, body, direction, c, q, f, h):
    """Both coupling derivatives plus a separate centered port difference."""
    cm, cp = (m.incident(m.move(a, step * direction), body) for step in (-h, h))
    dc = (cp - cm) / (2 * h)
    derivative = body.reaction(dc, q) + body.reaction(c, body.solve(m.EPS, dc))

    def shift(incident):
        return m.solve(a, body.reaction(incident, body.solve(m.EPS, incident))).shift

    return f.slope(derivative), (shift(cp) - shift(cm)) / (2 * h)


def audit(a, direction, body, c, q, y, f, exact_de, medium_derivative):
    dy = body.reaction(c, -body.solve(m.EPS, medium_derivative @ q))
    slope, diff = translated(a, body, direction, c, q, f, 0.000025)
    radiated, loss, residual = panel_power(a, body, f, c, q)
    return dict(
        **parts("slope", f.slope(dy)),
        slope_matrix_error=relative(dy, exact_de),
        **parts("translation", slope),
        diff_error=relative(diff, slope),
        radiation_W=radiated,
        loss_W=loss,
        power_residual_W=residual,
        wire_quad_change=relative(m.pmchwt(a, body, order=16)[0], y),
    )


def boundaries():
    targets = {case: reference(case) for case in m.CENTERS}
    # Defaults use fixed Antsolve wire, rotations toward +z and two rules for
    # the near and smooth panel integrals. Only the indicated inputs change.
    settings = [
        (2, 1, "global", 10, 5),
        (3, 1, "global", 10, 5),
        (4, 1, "global", 10, 5),
        (5, 1, "global", 10, 5),
        (3, 2, "global", 10, 5),
        (3, 2, "inscribed", 10, 5),
        (3, 2, "local", 10, 5),
        (4, 2, "local", 10, 5),
        (5, 2, "local", 10, 5),
        (4, 2, "local", 14, 5),
        (4, 2, "local", 10, 6),
    ]
    for n, stretch, shape, order, degree in settings:
        body = m.mesh(n, stretch=stretch, shape=shape, order=order, degree=degree)
        base = shape == "local" and order == 10 and degree == 5
        medium_derivative = body.medium(m.EPS, derivative=True) if base else None
        for case, (_, _, _, z, de, exact) in targets.items():
            if case == "far" and not base:
                continue
            frames = [("aligned", {})]
            if n == 2:
                frames.append(("original", {"align": False}))
            if base:
                frames.append(("tilted", {"tilt": 0.2}))
            for frame, options in frames:
                a, direction = m.fixture(case, **options)
                y, c, q = m.pmchwt(a, body)
                f = m.solve(a, y)
                row = dict(
                    case=case,
                    level=n,
                    unknowns=2 * body.n,
                    shape=shape,
                    stretch=stretch,
                    frame=frame,
                    order=order,
                    degree=degree,
                    volume_ratio=body.volume / (4 * np.pi * m.RADIUS**3 / 3),
                    **parts("shift", f.shift),
                    shift_error=relative(f.shift, exact.shift),
                    matrix_error=relative(y, z),
                    matrix_skew=relative(y, y.T),
                    **parts("frozen", f.frozen),
                )
                if base and frame == "aligned":
                    row.update(audit(a, direction, body, c, q, y, f, de, medium_derivative))
                    if case == "side" and n in (3, 4):
                        row["direct_matrix_change"] = relative(m.direct(a, body, q), y)
                        half, _ = translated(a, body, direction, c, q, f, 0.0000125)
                        slope = row["translation_re"] + 1j * row["translation_im"]
                        row["half_step_change"] = relative(half, slope)
                        fine_power = panel_power(a, body, f, c, q, order=14)
                        row["far_quad_change_W"] = abs(fine_power[0] - row["radiation_W"])
                yield row
        if base:
            # Keep the body in air to expose spurious zero-contrast scattering.
            a, _, p, z, _, _ = targets["side"]
            y, c, q = m.pmchwt(a, body, eps=1.0)
            derivative = body.reaction(c, body.derivative(1.0, c))
            yield dict(
                case="air",
                level=n,
                unknowns=2 * body.n,
                shape=shape,
                stretch=stretch,
                frame="aligned",
                order=order,
                degree=degree,
                **parts("shift", m.solve(a, y).shift),
                air_matrix_over_lossy=np.linalg.norm(y) / np.linalg.norm(z),
                slope_matrix_error=relative(derivative, m.mie(a, p, eps=1.0)[1]),
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--case", choices=("wire", "mesh", "all"), default="all")
    args = parser.parse_args()
    for name, study in [("wire", wires), ("mesh", boundaries)]:
        if args.case in (name, "all"):
            rows = list(study())
            if args.output:
                args.output.mkdir(parents=True, exist_ok=True)
                write(args.output, name + ".csv", rows)
                print(name, len(rows), "rows")
            else:
                for row in rows:
                    print(row)


if __name__ == "__main__":
    main()
