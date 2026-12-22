"""Compare telescoping dipoles at fixed work ports. See README.md for units."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np

from .cases import default, single, taper
from .observations import charge, default_samples, surface_samples
from .slopes import derivatives, sweep

HERE = Path(__file__).parent


def roots(start, nominal, compute):
    """Find rising reactance zeros versus frequency or half-length using shared secants."""
    samples = {start: nominal}
    first = next(iter(nominal))
    other = start * (0.9 if nominal[first].imag > 0 else 1.1)
    samples[other] = compute(other)
    lo, hi = sorted(samples)
    result = {}
    for key in nominal:
        assert samples[lo][key].imag < 0 < samples[hi][key].imag
        for _ in range(10):
            (x, f), (_, g) = sorted((abs(v[key].imag), k) for k, v in samples.items())[:2]
            if x < 1e-5:
                result[key] = f, samples[f][key].imag
                break
            u, v = samples[f][key].imag, samples[g][key].imag
            estimate = f - u * (g - f) / (v - u)
            if not lo < estimate < hi:
                raise ArithmeticError("Secant left its bracket")
            samples[estimate] = compute(estimate)
        else:
            raise ArithmeticError("Unresolved reactance zero")
    return result


def field_row(case, model, scale, radius, values):
    row = dict(case=case, model=model, scale=scale, rho_mm=radius)
    for label, value in zip(("Er", "Ez", "Hphi"), values, strict=True):
        row[label + "_re"], row[label + "_im"] = value.real, value.imag
    return row


def row(case, model, scale, size, z, root, power):
    f, residual = root
    return dict(
        case=case,
        model=model,
        scale=scale,
        unknowns=size,
        r_ohm=z.real,
        x_ohm=z.imag,
        zero_mhz=f,
        zero_x_ohm=residual,
        power_error=power / (0.5 * (1 / z).real) - 1,
    )


def measure(case, shape, summary, fields, edges):
    f = shape.mhz
    step = case.startswith("step")
    for scale, depth in ([(6, 7), (12, 10)] if step else [(3, 6), (6, 8)]):
        mesh = shape.mesh(scale, depth)
        states = mesh.solve(f)

        def solve(mhz):
            return {name: p[0] for name, p in mesh.solve(mhz).items()}

        zero = roots(f, {k: p[0] for k, p in states.items()}, solve)
        for name, (z, current) in states.items():
            samples = surface_samples(mesh, current, name)
            size = len(mesh.drive) if name == "shell" else mesh.axial.sum()
            summary.append(row(case, name, scale, size - 1, z, zero[name], samples.power(f)))
            if step:
                for rho in (4, 10):
                    value = samples.fields(f, shape.ends[-2], rho / 1000)
                    fields.append(field_row(case, name, scale, rho, value))
        if case == "step14":
            edges.append(edge_row(mesh, states["shell"], scale, depth, f))
    for name, scale in [("default", 1), ("default", 3), ("graded", 3)]:

        def wire(mhz):
            return default(shape, scale, mhz, name == "graded")

        z, response = wire(f)
        z = z.item()
        zero = roots(f, {name: z}, lambda mhz: {name: wire(mhz)[0].item()})
        samples = default_samples(response, f)
        line = replace(samples, a=np.zeros_like(samples.a))
        summary.append(row(case, name, scale, len(response._abc[0]), z, zero[name], line.power(f)))
        if step:
            for rho in (4, 10):
                site = [rho / 1000, 0.0, shape.ends[-2]]
                e, h = response.exterior_fields(np.array([site]))
                value = np.array([e[0, 0], e[0, 2], h[0, 1]])
                np.testing.assert_allclose(
                    line.fields(f, site[2], site[0]), value, rtol=1e-6, atol=1e-7
                )
                fields.append(field_row(case, name, scale, rho, value))
                rings = samples.fields(f, site[2], site[0])
                fields.append(field_row(case, name + "_rings", scale, rho, rings))


def edge_row(mesh, state, scale, depth, mhz):
    z, current = state
    q, change, axial, radial = charge(mesh, current, mhz)
    return dict(
        scale=scale,
        depth=depth,
        panels=len(mesh.drive),
        r_ohm=z.real,
        x_ohm=z.imag,
        q_re_fC=1e15 * q.real,
        q_im_fC=1e15 * q.imag,
        current_change=change,
        axial_exponent=axial,
        radial_exponent=radial,
    )


def slope_rows():
    for center in [2.0, 1.0]:

        def slope(key, scale, variable, h, value):
            return dict(
                left_mm=center,
                model=key,
                scale=scale,
                variable=variable,
                h_mm=h,
                dr_ohm_per_mm=value.real,
                dx_ohm_per_mm=value.imag,
            )

        for scale, depth, steps in [(6, 8, [0.01, 0.005]), (12, 10, [0.005])]:
            for key, axis, h, value in sweep(center, scale, depth, steps):
                yield slope(key, 3 if key == "default" else scale, axis, h, value)
        for variable, value in zip(("radius", "position"), derivatives(center)):
            yield slope("autograd", 3, variable, 0.0, value)


def tip_rows():
    """Zero reactance by moving only the two tips equally, drive and steps fixed."""
    for case, shape in [("step14", single()), ("step19", single(19)), ("high", taper("high"))]:
        half = shape.ends[-1]

        def change(length):
            return replace(shape, ends=(-length, *shape.ends[1:-1], length))

        def tip(key, scale, root):
            length, residual = root
            return dict(
                case=case,
                model=key,
                scale=scale,
                tip_extension_mm=1000 * (length - half),
                zero_x_ohm=residual,
            )

        schedules = [(3, 6), (6, 8)] if case == "high" else [(6, 7), (12, 10)]
        for scale, depth in schedules:
            mesh = shape.mesh(scale, depth)

            def axial(length):
                z = np.interp(mesh.nodes[:, 0], shape.ends, change(length).ends)
                stretched = replace(mesh, nodes=np.column_stack((z, mesh.nodes[:, 1])))
                return {key: s[0] for key, s in stretched.solve(shape.mhz).items()}

            for key, root in roots(half, axial(half), axial).items():
                yield tip(key, scale, root)

        def wire(length):
            return {"default": default(change(length), 3, shape.mhz)[0].item()}

        yield tip("default", 3, roots(half, wire(half), wire)["default"])


def write(folder, name, rows):
    rows = list(rows)
    with (folder / (name + ".csv")).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for rowdata in rows:
            writer.writerow(
                {k: format(v, ".11g") if isinstance(v, float) else v for k, v in rowdata.items()}
            )


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    summary, fields, edges = [], [], []
    for at in [14, 11, 19]:
        measure("step" + str(at), single(at), summary, fields, edges)
    for label in ["low", "high"]:
        measure(label, taper(label), summary, fields, edges)
    shape = single()
    mesh = shape.mesh(16, 11)
    edges.append(edge_row(mesh, mesh.solve(shape.mhz)["shell"], 16, 11, shape.mhz))
    write(folder, "comparison", summary)
    write(folder, "fields", fields)
    write(folder, "edge", edges)
    write(folder, "slopes", slope_rows())
    write(folder, "tips", tip_rows())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path, metavar="DIR", help="regenerate the five CSVs")
    parser.add_argument(
        "--check", action="store_true", help="audit evidence and run focused live controls"
    )
    args = parser.parse_args()
    if args.write:
        run(args.write)
    if args.check or not args.write:
        from .checks import check

        check(args.write or HERE)
