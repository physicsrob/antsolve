"""Reproduce the PEC disk decision tests. Run as a module from the repository root."""

import argparse
import csv
from pathlib import Path

import numpy as np
import torch

from antsolve.solvers.api import DefaultSolver, NEC2 as Legacy
from .controls import controls, pairs
from .efie import System
from .mesh import disk
from .reference import COEFFICIENTS, NEC2, patches, series, uniform

RADII = (0.1, 0.3, 0.6)
SMALL = (0.05, *RADII)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def reference():
    # Check the exact coefficients against the separately printed six-digit table.
    table = [
        0.480337,
        0.422697,
        0.191142,
        0.0198536,
        -0.0458650,
        -0.0443846,
        -0.0217365,
        -0.00349620,
        0.00419730,
        0.00460964,
    ]
    require([float(f"{n:.6g}") for n in COEFFICIENTS[:10]] == table, "series transcription")
    for x in SMALL:
        q, slope = series(x)
        q16, d16 = series(x, terms=16)
        flat, dflat = uniform(x)
        require(max(abs(q16 / q - 1), abs(d16 / slope - 1)) < 1e-9, "series tail")
        yield dict(
            ka=x,
            q=q,
            dq_da=slope,
            patch_limit=flat,
            dpatch_da=dflat,
            q_tail_rel=q16 / q - 1,
            slope_tail_rel=d16 / slope - 1,
        )


def historical():
    for sides, rings in ((12, 3), (32, 4), (64, 4)):
        mesh = disk(sides, rings)
        for solver in ((Legacy, DefaultSolver) if sides == 12 else (DefaultSolver,)):
            for x in SMALL:
                q, e, j, far = patches(mesh, x, solver=solver)
                target = np.zeros_like(j)
                target[:, 0] = 2 * NEC2.incident_admittance
                np.testing.assert_allclose(j, target, atol=1e-15, rtol=0)
                reverse_field_rel = reverse_extinction_rel = ""
                if sides == 12:
                    qr, er, jr, fr = patches(mesh, x, -1, solver)
                    np.testing.assert_allclose(jr, -j, atol=1e-15, rtol=0)
                    np.testing.assert_allclose(fr, -far, atol=1e-15, rtol=0)
                    np.testing.assert_allclose((qr, er), (q, -e), rtol=1e-14)
                    reverse_field_rel = abs(fr + far).max() / abs(far).max()
                    reverse_extinction_rel = er / e
                step = x * 1e-4
                higher = patches(mesh, x + step, solver=solver)[0]
                lower = patches(mesh, x - step, solver=solver)[0]
                slope = (higher - lower) / (2 * step)
                limit, dlimit = uniform(x)
                yield dict(
                    solver=solver.name,
                    sides=sides,
                    rings=rings,
                    ka=x,
                    q=q,
                    qext=e,
                    dq_da=slope,
                    patch_limit_rel=q / limit - 1,
                    slope_limit_rel=slope / dlimit - 1,
                    jx_a_per_m=j[0, 0].real,
                    reversed_field_sum_rel=reverse_field_rel,
                    reversed_extinction_ratio=reverse_extinction_rel,
                )


def results():
    # Independent cuts through the two mesh dimensions, a uniform-radius
    # control and a stronger near-pair rule for the primary comparison.
    cases = [
        (16, 4),
        (32, 8),
        (64, 16),
        (32, 20),
        (64, 20),
        (96, 10),
        (96, 20),
        (128, 24),
    ]
    settings = [(n, m, True, 12, 1.5) for n, m in cases]
    settings += [(96, 20, False, 12, 1.5), (96, 20, True, 24, 2.0)]
    for n, m, graded, order, cutoff in settings:
        mesh = disk(n, m, graded=graded)
        sys = System.build(mesh, n, order=order, cutoff=cutoff)
        area_ratio = np.sinc(2 / n)
        for x in (SMALL if (n, m) == (96, 20) and graded and order == 12 else RADII):
            q, slope, extinction = sys.evaluate(x)
            qr, dr = series(x)
            z = sys.matrix(x).numpy()
            yield dict(
                sides=n,
                rings=m,
                graded=int(graded),
                order=order,
                cutoff=cutoff,
                ka=x,
                q=q,
                dq_da=slope,
                q_rel=q / qr - 1,
                slope_rel=slope / dr - 1,
                equal_area_estimate_rel=area_ratio * series(x * np.sqrt(area_ratio))[0] / qr - 1,
                qext=extinction,
                power_rel=extinction / q - 1,
                reciprocity_rel=abs(z - z.T).max() / abs(z).max(),
            )


def verify(reference_rows, patch_rows, rows, blocks, checks):
    def ratio(case):
        values = {r["ka"]: r["q"] for r in case}
        return values[0.1] / values[0.05]

    def selected(n, m, order=12, graded=True):
        return [
            r
            for r in rows
            if (r["sides"], r["rings"], r["order"], r["graded"]) == (n, m, order, graded)
        ]

    compact = selected(64, 16)
    target = selected(96, 20)
    finer = selected(128, 24)
    uniform_mesh = selected(96, 20, graded=False)
    strong = selected(96, 20, order=24)
    for r in compact + target + finer + strong:
        require(abs(r["q_rel"]) < 0.01 and abs(r["slope_rel"]) < 0.02, f"disk series {r}")
    for r in rows:
        require(abs(r["power_rel"]) < 2e-8, f"energy {r}")
        require(abs(r["reciprocity_rel"]) < 1e-5, f"reciprocity {r}")
    for i in range(len(RADII)):
        for key in ("q_rel", "slope_rel"):
            err = abs(target[i + 1][key])
            require(abs(finer[i][key]) < err < abs(compact[i][key]), f"refinement {key}")
            require(err < abs(uniform_mesh[i][key]), f"rim grading {key}")
            require(abs(target[i + 1][key] - strong[i][key]) < 1e-6, f"quadrature {key}")
    actual = [r for r in patch_rows if r["sides"] == 64]
    require(max(abs(r["patch_limit_rel"]) for r in actual) < 0.004, "flat patch limit")
    require(max(abs(r["slope_limit_rel"]) for r in actual) < 0.004, "flat patch slope")
    require(
        abs(ratio(actual) - 4) < 0.01 and abs(ratio(target) / ratio(reference_rows) - 1) < 0.001,
        "small disk exponent",
    )
    for r in blocks:
        tol = 1e-6 if r["order"] == 12 else 5e-9
        require(max(r[key] for key in ("block_rel", "difference_rel", "reverse_rel")) < tol, str(r))
    for key, value in checks.items():
        tol = {
            "random_work_rel": 5e-7,
            "full_derivative_rel": 1e-7,
            "full_edge_rel": 1e-8,
            "full_field_rel": 1e-8,
            "full_scattering_rel": 1e-8,
        }.get(key, 1e-10)
        require(abs(value) < tol, f"{key} {value}")
    print(
        "Q(0.1) / Q(0.05) for series, patch and RWG",
        *(f"{ratio(r):.6f}" for r in (reference_rows, actual, target)),
    )
    print("sides rings    ka     Q error    slope error     relative power defect")
    for r in compact + target + finer:
        print(
            f"{r['sides']:5d} {r['rings']:5d} {r['ka']:5.2f} {r['q_rel']:11.4%}"
            f" {r['slope_rel']:13.4%} {r['power_rel']:25.3e}"
        )


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--write", action="store_true", help="verify and replace the small evidence tables"
    )
    mode.add_argument("--check", action="store_true", help="verify all decision tests (default)")
    args = parser.parse_args()
    torch.set_num_threads(1)
    tables = dict(
        reference=list(reference()),
        patches=list(historical()),
        convergence=list(results()),
        pairs=list(pairs()),
        checks=[controls()],
    )
    verify(
        tables["reference"],
        tables["patches"],
        tables["convergence"],
        tables["pairs"],
        tables["checks"][0],
    )
    if args.write:
        for name, rows in tables.items():
            write_csv(Path(__file__).with_name(name + ".csv"), rows)
    print("Disk checks passed")


if __name__ == "__main__":
    main()
