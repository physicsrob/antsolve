"""Focused checks and reproducible evidence for the Sommerfeld study."""

import argparse
import csv
from pathlib import Path

import numpy as np

from .kernel import image, residual
from .reference import contour, interface_trace
from .tube import RADIUS, axial, static_image, tube
from .wire import PAIRS, differences, spatial


MEDIA = {
    "lossless": 4.0,
    "low-loss": 4 - 1e-8j,
    "soil": 13 - 0.2998j,
    "sea": 81 - 299.8j,
    "conductive": 80 - 5064j,
}
SEPARATIONS = (
    (0.1, 0),
    (0.005, 0.005),
    (0.3, 0.5),
    (0.0002, 20),
    (0, 0.01),
    (0, 0.1),
    (0, 1),
    (0, 20),
)


def require(test, message):
    if not test:
        raise AssertionError(message)


def rows(z, ref):
    return np.linalg.norm(z - ref, axis=-1) / np.linalg.norm(ref, axis=-1)


def point_case(eps, a, b):
    def ref(e):
        return contour(a, b, e, order=52)

    reference = ref(eps)
    change = rows(contour(a, b, eps, order=44), reference).max()
    full = contour(a, b, eps, order=52, image_removed=False)
    pec = image(a, b)
    gamma = (eps - 1) / (eps + 1)
    radius = np.hypot(a, b)
    fixed = dict(order=24, cutoff=128)
    adapted = dict(order=24, cutoff=max(32, 320 / radius), taper=14)
    short = dict(order=24, cutoff=max(32, 64 / radius), taper=14)
    scale = min(1, 6 / np.sqrt(abs(eps)))
    extract = radius * np.sqrt(abs(eps)) < 6
    sub = residual(a, b, eps, **adapted, scale=scale)
    one = residual(a, b, eps, **adapted, scale=None)
    z = sub if extract else one
    error = rows(z, reference)
    total = rows(z + gamma * pec, full).max()

    # Freeze numerical choices in the derivative. The reference re-integrates
    # at six distinct physical permittivities and has no second subtraction.
    step = abs(eps) * (0.002 / (1 + 0.1 * b) if eps.real < 80 else 0.003)

    def diff(n):
        return ref(eps + n * step) - ref(eps - n * step)

    dr = (45 * diff(1) - 9 * diff(2) + diff(3)) / (60 * step)
    dz = residual(a, b, eps, **adapted, scale=scale if extract else None, material=True)
    mat = rows(dz, dr).max()
    trace = None
    if a == 0:
        direct = pec[0] * np.array([-1, -1, 1, 0])
        combined = z[0] + gamma * pec[0] + direct
        trace = abs(combined @ np.array([1, 1, 1 / eps, 0]) / interface_trace(b, eps) - 1)
        require(trace < 5e-8, f"interface identity {eps} {b} {trace}")
    require(change < 2e-8 and total < 1e-7, f"reference {eps} {a} {b} {change} {total}")
    require(error.max() < 2e-8 and mat < 3e-7, f"kernel {eps} {a} {b} {error} {mat}")
    return dict(
        a=a,
        b=b,
        raw128=rows(residual(a, b, eps, **fixed, scale=None), reference).max(),
        sub128=rows(residual(a, b, eps, **fixed), reference).max(),
        sub128_taper=rows(residual(a, b, eps, **fixed, taper=14), reference).max(),
        raw_short=rows(residual(a, b, eps, **short, scale=None), reference).max(),
        sub_short=rows(residual(a, b, eps, **short, scale=scale), reference).max(),
        cutoff=adapted["cutoff"],
        raw_adapt=rows(one, reference).max(),
        sub_adapt=rows(sub, reference).max(),
        extracted=int(extract),
        value=error[0],
        height=error[1],
        radial=error[2],
        material=mat,
        contour_change=change,
        full=total,
        trace=trace,
    )


def points(quick=False):
    require(not residual(0, 0.1, 1).any(), "matched medium")
    for a, b in [(0, 0), (-1, 2)]:
        try:
            residual(a, b, 4)
        except ValueError:
            continue
        raise AssertionError("invalid geometry accepted")
    for name, eps in MEDIA.items():
        for a, b in SEPARATIONS:
            if quick and (name, a, b) not in (
                ("low-loss", 0.1, 0),
                ("conductive", 0, 20),
                ("soil", 0.005, 0.005),
            ):
                continue
            yield dict(medium=name, **point_case(eps, a, b))


def wires(quick=False):
    def rel(z, ref):
        return np.linalg.norm(z - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2))

    for name, pair in PAIRS.items():
        if quick and name != "cross":
            continue
        ref, plus, minus = differences(pair, order=22, tail=50)
        changed, left, right = differences(pair, order=18, tail=44, step=2)
        coarse = spatial(pair, order=9)
        z = spatial(pair, order=19, spec_order=20)
        fine = spatial(pair, order=23, spec_order=24, cutoff=40)
        error = rel(z, ref)
        sided = max(rel(z, plus).max(), rel(z, minus).max())
        require(sided < 1e-7, f"one-sided differences {name} {sided}")
        per_entry = abs((z[0] - ref[0]) / ref[0]).max()
        require(error.max() < 5e-8 and per_entry < 1e-7, f"wire {name} {error} {per_entry}")
        require(rel(fine, z).max() < 1e-8 and rel(changed, ref).max() < 5e-8, f"refine {name}")
        yield dict(
            pair=name,
            z00_real=ref[0, 0, 0].real,
            z00_imag=ref[0, 0, 0].imag,
            coarse=rel(coarse, ref).max(),
            block=error[0],
            max_entry=per_entry,
            height=error[1],
            yaw=error[2],
            logf=error[3],
            slide=error[4],
            one_sided=sided,
            coarser_sides=max(rel(z, left).max(), rel(z, right).max()),
            reference_change=rel(changed, ref).max(),
            spatial_change=rel(fine, z).max(),
        )


def tube_case(eps, h, default):
    z, delta, pic, ray = axial(h, eps, order=24)
    static = static_image(h, eps)
    v = tube(h, eps, order=24, tail=32, resolve=2.25)
    low = tube(h, eps, order=18, tail=26, resolve=2.6)
    energy = abs(v.work(v.ring) / v.transmitted - 1)
    ref_change = max(
        abs(v.transmitted / low.transmitted - 1),
        abs(v.ring / low.ring - 1).max(),
        abs(v.ring.real[1] / low.ring.real[1] - 1),
    )
    axis_change = abs(z / v.axis - 1).max()
    static_change = abs(static / v.static_delta - 1).max()
    require(min(v.air, v.soil_prop, v.soil_evan) > 0 and energy < 1e-10, f"flux {energy}")
    require(ref_change < 5e-7, f"tube refinement {eps} {h} {ref_change}")
    require(max(axis_change, static_change) < 1e-7, f"tube controls {eps} {h}")

    def errors(candidate):
        return dict(
            reaction=abs(candidate[0] / v.ring[0] - 1),
            work=abs(v.work(candidate) / v.transmitted - 1),
            slope=abs(candidate[1].real / v.ring[1].real - 1),
        )

    row = dict(
        h_radius=h / RADIUS,
        air=v.air,
        soil_prop=v.soil_prop,
        soil_evan=v.soil_evan,
        work=v.work(v.ring),
        z_real=v.ring[0].real,
        z_imag=v.ring[0].imag,
        slope_real=v.ring[1].real,
        flux_error=energy,
        refine=ref_change,
        axis_check=axis_change,
        static_check=static_change,
        shifted_real=ray[0].real,
        resid_real=(z[0] - pic[0]).real,
    )
    for name, candidate in [("axis", z), ("static", z + static), ("dynamic", z + static + delta)]:
        row.update({f"{name}_{key}": value for key, value in errors(candidate).items()})
    require(row["dynamic_work"] < 1e-4 and row["dynamic_slope"] < 2e-4, f"correction {eps} {h}")
    if default:
        from .default import prescribed

        current, sampled, finer = prescribed(h, eps, check_order=20)
        row.update({f"default_{key}": value for key, value in errors(current).items()})
        row.update(
            default_order=abs((finer - current[0]).real) / (2 * v.transmitted),
            table_real=sampled.real,
            local_bias=(current[0] - sampled - pic[0] - static[0]).real,
        )
    return row


def tubes(quick=False):
    for name in ("soil", "sea", "conductive"):
        for h in (12, 3, 1.25, 1.05):
            if quick and (name, h) != ("conductive", 1.25):
                continue
            if name == "sea" and h not in (3, 1.05):
                continue
            yield dict(medium=name, **tube_case(MEDIA[name], h * RADIUS, not quick))


def main():
    studies = {"points": points, "wires": wires, "tubes": tubes}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", choices=[*studies, "all"], default="all", nargs="?")
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--check", action="store_true", help="small subset, no Torch needed")
    action.add_argument("--write", action="store_true", help="replace the local evidence CSVs")
    args = parser.parse_args()
    for name, run in studies.items():
        if args.part not in (name, "all"):
            continue
        data = list(run(args.check))
        if args.write:
            with Path(__file__).with_name(f"{name}.csv").open("w", newline="") as f:
                writer = csv.DictWriter(f, data[0].keys(), lineterminator="\n")
                writer.writeheader()
                for row in data:
                    writer.writerow(
                        {
                            k: f"{v:.10g}" if isinstance(v, (float, np.floating)) else v
                            for k, v in row.items()
                        }
                    )
        print(f"{name} passed {len(data)} cases")
        metrics = {
            "points": ("value", "height", "radial", "material", "trace", "full"),
            "wires": ("block", "max_entry", "height", "yaw", "logf", "slide", "one_sided"),
            "tubes": ("refine", "flux_error", "static_work", "dynamic_work", "default_work"),
        }
        for key in metrics[name]:
            if key not in data[0]:
                continue
            vals = [row[key] for row in data if isinstance(row[key], (float, np.floating))]
            if vals:
                print(f"  max {key} {max(vals):.4g}")


if __name__ == "__main__":
    main()
