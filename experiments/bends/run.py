"""Refine along and around the same bent conducting sheets."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from multiprocessing import get_context
from pathlib import Path
import sys

import numpy as np

from . import fields, geometry, local
from .surface import integrate, solve
from .tables import save


@dataclass(frozen=True)
class Case:
    name: str
    level: int
    max_m: int
    radius: float = 10
    kind: str = "base"
    order: int = 8
    spacing: float = 50

    def shape(self, offset=0.0):
        kw = dict(radius=self.radius * 0.001, move=self.kind == "move")
        if self.kind == "arcs":
            kw.update(arcs=6 * self.level)
        if self.name == "doublet":
            return geometry.doublet(
                self.level, reach=10 + offset, spacing=0.001 * self.spacing, **kw
            )
        return geometry.bend(self.level, reach=0.25 + offset, **kw)

    def key(self):
        return dict(
            case=self.name,
            study=self.kind,
            radius_mm=self.radius,
            spacing_mm=self.spacing if self.name == "doublet" else 0,
            level=self.level,
            max_m=self.max_m,
            order=self.order,
        )

    @property
    def baseline(self):
        return self.kind == "base" and self.radius == 10


def primary():
    for name in ("bend", "doublet"):
        levels = (
            [(1, 4), (2, 4), (4, 4), (6, 3), (8, 3), (12, 2)]
            if name == "bend"
            else [(1, 3), (2, 3), (3, 2), (4, 2), (6, 1), (8, 0)]
        )
        for q, m in levels:
            yield Case(name, q, m)
        for r in (2, 5, 20):
            if name == "bend":
                for q, m in [(2, 4), (4, 6 if r == 2 else 4), (8, 3)]:
                    yield Case(name, q, m, r)
            else:
                for q, m in [(2, 4 if r == 2 else 3), (3, 2), (4, 1)]:
                    yield Case(name, q, m, r)
        for kind in ("move", "arcs"):
            for q in (1, 2, 4):
                yield Case(name, q, 2 if q < 4 or name == "bend" else 1, kind=kind)
        for r in (2, 10):
            for order in (8, 12):
                yield Case(name, 2, 3 if name == "bend" else 2, r, "integration", order)


def holdout():
    # Intermediate radius and a line spacing absent from the primary study.
    for q, m in ((1, 3), (2, 3), (3, 2), (4, 2)):
        yield Case("doublet", q, m, 7.5, "reserved", spacing=75)


def cases_for_slope():
    for name in ("bend", "doublet"):
        settings = [(2, 2), (4, 2), (8, 2)] if name == "bend" else [(1, 2), (2, 2), (3, 2), (4, 1)]
        for q, m in settings:
            yield Case(name, q, m)
        yield Case(name, 2, 2, kind="move")


def _slope(case, threads):
    step = 0.00025 if case.name == "bend" else 0.010
    rows = []
    for h in (step, step / 2):
        z = []
        for dx in (-h, h):
            pairs = integrate(case.shape(dx), case.max_m, threads=threads)
            z.append([solve(pairs, j).z for j in range(case.max_m + 1)])
            del pairs
        for m, (lo, hi) in enumerate(zip(*z, strict=True)):
            d = (hi - lo) / (2 * h)
            rows.append(
                dict(
                    **case.key(),
                    m=m,
                    step_m=h,
                    low_r_ohm=lo.real,
                    low_x_ohm=lo.imag,
                    high_r_ohm=hi.real,
                    high_x_ohm=hi.imag,
                    dr_ohm_m=d.real,
                    dx_ohm_m=d.imag,
                )
            )
    return rows


def _power(sol, case, m, degree):
    if degree == 1:
        return
    if case.baseline and case.level <= 4 and m in (0, 1, 2):
        orders = (12, 18) if case.level == 2 and m == 2 else (12,)
    elif case.kind == "base" and case.radius == 2 and case.level == 2 and m in (0, 2):
        orders = (12,)
    elif case.kind == "reserved" and m in (0, 2):
        orders = (12,)
    elif case.kind in ("move", "arcs") and case.level == 2 and m == 1:
        orders = (12,)
    else:
        return
    for order in orders:
        for f in local.regions(sol, case.name, order=order):
            yield dict(
                **case.key(),
                m=m,
                cut_order=order,
                region=f.region,
                half_m=f.half,
                input_w=f.input,
                weak_w=f.weak,
                seam_w=f.seam,
                flux_w=f.flux,
                error_w=f.error,
            )


def _current(sol, case, m, degree):
    for i in range(1 if case.name == "bend" else 4):
        coeff, ends = fields.turn(sol, i)
        inner, outer = ends
        yield dict(
            **case.key(),
            degree=degree,
            m=m,
            turn=i + 1,
            mean_real_a=coeff[0].real,
            mean_imag_a=coeff[0].imag,
            inner_real_a=inner.real,
            inner_imag_a=inner.imag,
            outer_real_a=outer.real,
            outer_imag_a=outer.imag,
            ratio=abs(inner / outer),
            first_abs_a=np.linalg.norm(coeff[1:3]),
            tail_abs_a=np.linalg.norm(coeff[3:]),
        )


def _surface(case, threads):
    tube = case.shape()
    pairs = integrate(tube, case.max_m, order=case.order, threads=threads)
    scope = [(2, m) for m in range(case.max_m + 1)]
    if case.baseline:
        scope.insert(0, (1, 0))
    surface, turns, flux, angular, patterns = [], [], [], [], {}
    for degree, m in scope:
        sol = solve(pairs, m, quadratic=degree == 2)
        results, pattern = fields.measure(sol)
        key = dict(**case.key(), degree=degree, m=m)
        row = dict(
            **key,
            panels=tube.n,
            unknowns=sol.unknowns,
            residual=sol.residual,
            work_error=abs(sol.weak.sum() * sol.z.conjugate() - 1),
            **results,
        )
        surface.append(row)
        turns.extend(_current(sol, case, m, degree))
        flux.extend(_power(sol, case, m, degree))
        patterns[degree, m] = pattern
        if case.kind == "integration" and case.order == 12 and m == case.max_m:
            dense, _ = fields.measure(sol, polar=24, order=14, around=2 * (m + 10))
            angular.append(
                dict(
                    **key,
                    radiated_w=results["radiated_w"],
                    dense_w=dense["radiated_w"],
                    delta_rel=abs(dense["radiated_w"] / results["radiated_w"] - 1),
                    max_component_delta_v=max(
                        abs(dense[k] - results[k]) for k in results if k.endswith("_v")
                    ),
                )
            )
    return surface, turns, flux, angular, patterns


def _work(job):
    case, threads, slopes = job
    print(case, file=sys.stderr, flush=True)
    return _slope(case, threads) if slopes else _surface(case, threads)


def collect(out, results, reserved):
    surface, turns, flux, angular = [], [], [], []
    samples = {}
    for rows, current, windows, dense, patterns in results:
        for row in rows:
            key = row["degree"], row["m"]
            row.update(fields.compare_patterns(patterns[key], patterns[2, row["max_m"]]))
            if (
                row["study"] == "base"
                and row["radius_mm"] == 10
                and row["degree"] == 2
                and row["m"] in (0, 1, 2)
            ):
                label = f"{row['case']}_{row['level']}_{row['m']}"
                samples[label] = patterns[key]
        surface.extend(rows)
        turns.extend(current)
        flux.extend(windows)
        angular.extend(dense)
    prefix = "reserved_" if reserved else ""
    for name, rows in (("surface", surface), ("turns", turns), ("flux", flux), ("sphere", angular)):
        if rows:
            save(out, prefix + name, rows)
    if not reserved:
        # Transient inputs to the cross-environment wire-pattern comparison.
        np.savez(out / "patterns.npz", **samples)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", choices=("primary", "slopes", "reserved"))
    p.add_argument("out", type=Path)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    cases = dict(primary=primary, slopes=cases_for_slope, reserved=holdout)[args.study]()
    slopes = args.study == "slopes"
    jobs = [(case, args.threads, slopes) for case in cases]

    def write(results):
        if slopes:
            save(args.out, "slopes", [row for batch in results for row in batch])
        else:
            collect(args.out, results, args.study == "reserved")

    if args.jobs == 1:
        write(map(_work, jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs, mp_context=get_context("spawn")) as pool:
            write(pool.map(_work, jobs))


if __name__ == "__main__":
    main()
