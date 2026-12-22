"""Solved horizontal dipole checks with positive air clearance."""

from argparse import ArgumentParser
import csv
from pathlib import Path

import numpy as np

from ...galerkin import pair_reference as pair
from ...galerkin import reference as tube
from .solve import Result, free, matrix, modes_at, modes_far, reference, solve
from .spectrum import A, K, dielectric, reflected

CASES = (("soil", 3), ("sea", 3), ("stress", 3), ("soil", 1.05), ("stress", 1.05))
OUTPUT = Path(__file__).parent


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def guard():
    """Small check independent of saved data and Antsolve."""
    try:
        reflected(A, 1)
    except ValueError:
        pass
    else:
        raise ArithmeticError("contact should have been rejected")
    h = 1.05 * A
    matched = reflected(h, 1, cutoff=128)
    require(np.max(abs(matched.ring)) == 0, "matched medium")
    spec = reflected(h, None, cutoff=256, order=16)
    check = matrix(modes_at(spec.q, 24), spec.ring[0])
    image = pair.mutual(24, cutoff=256, k=K, spacing=2 * h)
    error = np.linalg.norm(check + image) / np.linalg.norm(image)
    require(error < 1e-9, f"PEC image {error}")

    # Perturb the actual solve, including the current redistribution.
    own = free(48, 2048)
    eps = dielectric("stress")
    h = 3 * A
    delta = 1e-4
    results = []
    for step in (-delta, 0, delta):
        hh = h * np.exp(step)
        spec = reflected(hh, eps, cutoff=2048, order=16, step=2)
        (r,) = reference(hh, eps, spec, own)
        require(min(r.air, r.soil, r.near) > 0 and abs(r.balance) < 1e-6, f"flux {r.balance}")
        results.append(r)
    lo, mid, hi = results
    slope = abs((hi.z - lo.z) / (2 * delta * mid.slope) - 1)
    require(slope < 1e-6, f"log-height slope {slope}")
    other = reflected(h, eps, cutoff=2048, order=20)
    (dense,) = reference(h, eps, other, own, order=24)
    move = max(map(abs, dense.errors(mid).values()))
    require(move < 1e-6, f"grid {move}")
    print(f"PEC {error:.3g}  slope {slope:.3g}  flux {mid.balance:.3g}  grid {move:.3g}")


def solve_case(name, height):
    h = height * A
    eps = dielectric(name)
    limit = 2048 if height >= 3 else 16384
    fine = reflected(h, eps, cutoff=limit, order=18, step=2)
    return h, eps, limit, fine


def values(r):
    return dict(
        r_ohm=r.z.real,
        x_ohm=r.z.imag,
        phi_real=r.field[0].real,
        phi_imag=r.field[0].imag,
        theta_real=r.field[1].real,
        theta_imag=r.field[1].imag,
        air_w=r.air,
        accepted_w=r.accepted,
        prop_w=r.soil,
        evan_w=r.near,
        slope_r=r.slope.real,
        slope_x=r.slope.imag,
        balance=r.balance,
    )


def read_reference():
    with (OUTPUT / "reference.csv").open() as source:
        for row in csv.DictReader(source):

            def z(r, x):
                return complex(float(row[r]), float(row[x]))

            ref = Result(
                z("r_ohm", "x_ohm"),
                np.array([z("phi_real", "phi_imag"), z("theta_real", "theta_imag")]),
                float(row["air_w"]),
                z("slope_r", "slope_x"),
                float(row["prop_w"]),
                float(row["evan_w"]),
            )
            yield (row["medium"], float(row["height_mm"])), ref


def anchor(own):
    """At 100 mm a polar grid already resolves the reflected reaction."""
    h = 0.1 / tube.HALF_LENGTH_M
    eps = dielectric("soil")
    spec = reflected(h, eps, cutoff=128, order=18)
    (r,) = reference(h, eps, spec, own[:512, :512], order=24)
    old = OUTPUT.parents[1] / "solvers/default/evidence/earth-reference.csv"
    with old.open() as src:
        (row,) = [
            data
            for data in csv.DictReader(src)
            if data["ground"] == "soil"
            and data["height_mm"] == "100"
            and data["refined"] == "1"
            and data["modes"] == "512"
        ]
    names = (
        "r_ohm",
        "x_ohm",
        "air_w",
        "evanescent_w",
        "earth_w",
        "phi_real_v",
        "phi_imag_v",
        "theta_real_v",
        "theta_imag_v",
    )
    saved = np.array([float(row[k]) for k in names])
    here = np.array(
        [
            r.z.real,
            r.z.imag,
            r.air,
            r.near,
            r.near + r.soil,
            r.field[0].real,
            r.field[0].imag,
            r.field[1].real,
            r.field[1].imag,
        ]
    )
    error = max(abs(here / saved - 1))
    print(f"100 mm polar comparison {error:.3g}", flush=True)
    require(error < 1e-7, f"polar comparison {error}")


def references():
    own = free(1024)
    anchor(own)
    drive = tube.excitation(1024)
    last = None
    rows, corrections = [], []
    for name, height in CASES:
        h, eps, limit, spec = solve_case(name, height)
        coarse = reflected(h, eps, cutoff=limit // 2, order=14, step=1)
        if last != height:
            basis, low = modes_at(spec.q, 1024), modes_at(coarse.q, 512)
            last = height
        lower, best = solve(h, eps, spec, basis, own, drive, modes_far, levels=(512,), order=24)
        (alternate,) = solve(h, eps, coarse, low, own[:512, :512], drive, modes_far)
        errors = dict(
            **{f"modes_{k}": v for k, v in lower.errors(best).items()},
            **{f"grid_{k}": v for k, v in alternate.errors(lower).items()},
        )
        for r in (best, lower, alternate):
            require(min(r.air, r.soil, r.near) > 0 and abs(r.balance) < 1e-5, f"flux {r}")
        largest = max(map(abs, errors.values()))
        print(name, height, best.z, best.slope, best.balance, largest, flush=True)
        require(largest < 5e-4, f"reference refinement {name} {height} {errors}")
        rows.append(dict(medium=name, height_mm=height, **values(best), **errors))

        # Compare approximations within the *same* finite 512-mode system.
        for method in ("axis", "static", "dynamic"):
            (approx,) = solve(
                h, eps, spec, basis[:512], own[:512, :512], drive, modes_far, method, order=24
            )
            corrections.append(
                dict(
                    medium=name,
                    height_mm=height,
                    method=method,
                    ring_r=lower.z.real,
                    ring_x=lower.z.imag,
                    dr_ohm=(approx.z - lower.z).real,
                    dx_ohm=(approx.z - lower.z).imag,
                    balance=approx.balance,
                    **approx.errors(lower),
                )
            )
    write_table("reference", rows)
    write_table("correction", corrections)


def comparisons():
    from .splines import direct, default

    refs = dict(read_reference())
    for name, height in CASES:
        ref = refs[name, height]
        h, eps, _, spec = solve_case(name, height)
        runs = {}
        for arm in (12, 24, 48):
            methods = ("ring", "axis", "static", "dynamic") if arm == 48 else ("ring",)
            runs[arm] = {"default": default(arm, height, name)}
            runs[arm].update(direct(arm, h, eps, spec, methods))
        for arm, cases in runs.items():
            for method, result in cases.items():
                errors = result.errors(ref)
                drift = result.errors(runs[48][method]) if arm == 24 else {}
                print(name, height, arm, method, result.z, errors["z"], flush=True)
                yield dict(
                    medium=name,
                    height_mm=height,
                    arm=arm,
                    method=method,
                    **values(result),
                    **errors,
                    refine_z=drift.get("z", ""),
                    refine_field=drift.get("field", ""),
                    refine_air=drift.get("air", ""),
                )


def write_table(name, rows):
    data = list(rows)
    with (OUTPUT / f"{name}.csv").open("w", newline="") as stream:
        out = csv.DictWriter(stream, data[0].keys(), lineterminator="\n")
        out.writeheader()
        for row in data:
            out.writerow(
                {
                    k: (f"{v:.12g}" if np.isfinite(v) else "") if isinstance(v, float) else v
                    for k, v in row.items()
                }
            )


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("part", nargs="?", choices=("reference", "comparison", "all"), default="all")
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--check", action="store_true", help="short live numerical controls")
    action.add_argument("--write", action="store_true", help="regenerate CSVs in this directory")
    args = p.parse_args()
    if args.check:
        guard()
        return
    if args.part in ("reference", "all"):
        references()
    if args.part in ("comparison", "all"):
        write_table("comparison", comparisons())


if __name__ == "__main__":
    main()
