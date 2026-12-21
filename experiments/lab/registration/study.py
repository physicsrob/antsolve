"""Compare graph coordinates and hypothetical sweep spacings. See protocol.md."""

import argparse
import csv
import io
import math
from dataclasses import dataclass
from functools import cache
from itertools import combinations
from pathlib import Path
from statistics import fmean

from experiments.lab.fixture.check import HERE as FIXTURE
from experiments.lab.fixture.check import MHZ_PER_UNIT, read

HERE = Path(__file__).parent
PETERS = HERE.parent / "paper" / "peters_richmond.csv"
HOLDOUT = {"G4", "G5", "G6", "B7", "B8", "B9"}
PATTERN = {
    "G": (500, 550, 575, 600, 625, 637.5, 650, 675, 700, 750),
    "B": (350, 400, 450, 500, 550, 575, 600, 625, 637.5, 650, 675, 700, 750, 800, 850),
}
MAPS = ("identity", "shift", "scale", "affine")


def match(ref, data, factor):
    """Maximize the ordered match count, then minimize ordinate discrepancy."""

    @cache
    def best(i, j):
        if i == len(ref) or j == len(data):
            return 0, 0, ()
        options = [best(i + 1, j), best(i, j + 1)]
        dy = abs(ref[i].y - data[j].y)
        if dy <= 0.4 * factor and abs(ref[i].x - data[j].x) <= 0.03 * factor:
            count, error, pairs = best(i + 1, j + 1)
            options.append((count - 1, error + dy, ((j, i),) + pairs))
        return min(options)

    return dict(best(0, 0)[2])


def identify(plots):
    """Return Burke labels per edition and retain each unmatched symbol in the audit."""
    audit = []
    labelled = {year: {} for year in plots}
    for part, pattern in PATTERN.items():
        groups = {
            year: sorted((p for p in samples if p.part == part), key=lambda p: p.x)
            for year, samples in plots.items()
        }
        ref = groups[1989]
        if len(ref) != len(pattern):
            raise ValueError("Burke label count changed")
        for year, samples in groups.items():
            matches = [match(ref, samples, c) for c in (1, 0.5, 2)]
            for j, p in enumerate(samples):
                label, tight, loose = [f"{part}{m[j]}" if j in m else "" for m in matches]
                audit.append(
                    dict(year=year, part=part, index=j, label=label, half=tight, double=loose)
                )
                if label:
                    labelled[year][label] = p
    return labelled, audit


@dataclass(frozen=True)
class Marker:
    part: str
    held: bool
    u: float
    du: float
    v: float
    dv: float


def paired(earlier, later, axis, offset):
    """Match within component. In nulls hold out by source, protecting both centers."""
    for part in PATTERN:
        shared = [k for k in earlier if k in later and k[0] == part]
        for i, k in enumerate(shared):
            if not 0 <= i + offset < len(shared):
                continue
            target = shared[i + offset]
            if target in HOLDOUT and k not in HOLDOUT:
                continue
            p, q = earlier[k], later[target]
            if axis == "x":
                yield Marker(part, k in HOLDOUT, p.x, p.dx, q.x, q.dx)
            else:
                yield Marker(part, k in HOLDOUT, p.y, p.dy, q.y, q.dy)


def hypothetical(samples, control):
    for k, p in samples.items():
        f = PATTERN[p.part][int(k[1:])]
        held = 550 < f < 700
        if control == "interior+12.5" and held:
            f += 12.5
        elif control == "all+10":
            f += 10
        elif control == "all*1.02":
            f *= 1.02
        yield Marker(p.part, held, f, 0, p.x * MHZ_PER_UNIT, p.dx * MHZ_PER_UNIT)


def fit(points, family):
    """Regress on centers only, using no information about the held coordinates."""
    train = [p for p in points if not p.held]
    centered = family in ("shift", "affine")
    x = fmean(p.u for p in train) if centered else 0
    y = fmean(p.v for p in train) if centered else 0
    b = 1
    if family in ("scale", "affine"):
        b = math.fsum((p.u - x) * (p.v - y) for p in train) / math.fsum(
            (p.u - x) ** 2 for p in train
        )
    if b <= 0:
        raise ValueError("No positive regression slope")
    return y - b * x, b


def bounds(points, family):
    """Exact feasible range of shift a or slope b using all coordinate intervals."""
    # Each point gives lower and upper lines v_bound - b*u_bound on a.
    lowers = [(p.v - p.dv, p.u + p.du) for p in points]
    uppers = [(p.v + p.dv, p.u - p.du) for p in points]
    if family in ("identity", "scale"):
        lowers.append((0, 0))
        uppers.append((0, 0))
    if family in ("identity", "shift"):
        lo = max(v - u for v, u in lowers)
        hi = min(v - u for v, u in uppers)
    else:
        # Eliminate a by requiring each lower line <= every upper line.
        lo, hi = 0, math.inf
        for v, u in lowers:
            for w, t in uppers:
                if u > t:
                    lo = max(lo, (v - w) / (u - t))
                elif u < t:
                    hi = min(hi, (v - w) / (u - t))
                elif v > w:
                    return None
        if hi <= 0:
            return None
    return (lo, hi) if lo <= hi + 1e-12 else None


def rms(errors):
    return math.sqrt(fmean(e * e for e in errors))


def summary(series, axis, control, pairs):
    points = list(pairs)
    test = [p for p in points if p.held]
    for family in MAPS if control == "main" else ("affine",):
        a, b = fit(points, family)
        errors = [p.v - a - b * p.u for p in test]
        g, s = [rms(e for p, e in zip(test, errors) if p.part == part) for part in PATTERN]
        limits = bounds(points, family)
        yield dict(
            series=series,
            axis=axis,
            control=control,
            family=family,
            train=len(points) - len(test),
            held=len(test),
            a=a,
            b=b,
            bias=fmean(errors),
            rms=rms(errors),
            rms_G=g,
            rms_B=s,
            max_abs=max(map(abs, errors)),
            outside=sum(abs(e) > p.dv + b * p.du + 1e-12 for p, e in zip(test, errors)),
            feasible=int(limits is not None),
            low=limits[0] if limits else "",
            high=limits[1] if limits else "",
        )


def comparisons(labelled):
    for early, late in combinations(labelled, 2):
        for axis in ("x", "mS"):
            for i, control in ((0, "main"), (-1, "previous"), (1, "next")):
                pairs = paired(labelled[early], labelled[late], axis, i)
                yield from summary(f"{early}-{late}", axis, control, pairs)
    for year, data in labelled.items():
        for control in ("main", "interior+12.5", "all+10", "all*1.02"):
            yield from summary(year, "MHz", control, hypothetical(data, control))


def grids(plots, subset="all"):
    """Membership in each periodic grid, with one phase shared by all markers."""
    for year, samples in plots.items():
        data = [(p.x * MHZ_PER_UNIT, p.dx * MHZ_PER_UNIT) for p in samples]
        for step in (50, 25, 12.5):
            hits = [
                sum(abs(math.remainder(f - i * step / 200, step)) <= df for f, df in data)
                for i in range(200)
            ]
            yield dict(
                year=year,
                subset=subset,
                step_MHz=step,
                n=len(data),
                hits=hits[0],
                rms_MHz=rms(math.remainder(f, step) for f, _ in data),
                expected_hits=math.fsum(min(1, 2 * df / step) for _, df in data),
                phase_min=min(hits),
                phase_max=max(hits),
                phases_as_good=sum(n >= hits[0] for n in hits),
            )


def scales(plots, labelled):
    """Post hoc 203.2/200 comparison with reciprocal and neighboring factors."""
    ratio = 203.2 / 200
    factors = (1 / ratio, 1, 1.01, ratio, 1.02)
    alternatives = [i / 5000 for i in range(4850, 5151)]

    def scores(series, axis, metric, n, score, smaller=True):
        results = [score(f) for f in factors]
        sign = 1 if smaller else -1
        return dict(
            series=series,
            axis=axis,
            metric=metric,
            n=n,
            reciprocal=results[0],
            identity=results[1],
            x1010=results[2],
            x1016=results[3],
            x1020=results[4],
            as_good=sum(sign * (score(f) - results[3]) <= 1e-12 for f in alternatives),
        )

    def prescribed(series, axis, pairs):
        data = list(pairs)
        held = [p for p in data if p.held]
        yield scores(
            series, axis, "held_rms", len(held), lambda s: rms(p.v - s * p.u for p in held)
        )
        yield scores(
            series,
            axis,
            "all_misses",
            len(data),
            lambda s: sum(abs(p.v - s * p.u) > p.dv + s * p.du + 1e-12 for p in data),
        )

    for early, late in ((1989, 1991), (1982, 2001), (1989, 2001), (1991, 2001)):
        for axis in ("x", "mS"):
            pairs = paired(labelled[early], labelled[late], axis, 0)
            yield from prescribed(f"{early}-{late}", axis, pairs)

    for year, data in plots.items():
        yield from prescribed(year, "MHz", hypothetical(labelled[year], "main"))
        for step in (50, 25):
            yield scores(
                year,
                f"grid_{step}",
                "hits",
                len(data),
                lambda s: sum(
                    abs(math.remainder(p.x * MHZ_PER_UNIT, s * step)) <= p.dx * MHZ_PER_UNIT
                    for p in data
                ),
                smaller=False,
            )


def tables(peters):
    plots = {
        1982: read(peters),
        1989: read(FIXTURE / "burke.csv"),
        1991: read(FIXTURE / "miller_burke.csv"),
        2001: read(FIXTURE / "jiao.csv"),
    }
    labelled, audit = identify(plots)
    yield "labels", audit
    yield "comparisons", list(comparisons(labelled))
    extra = {
        year: [p for p in data if p not in labelled[year].values()]
        for year, data in plots.items()
        if len(data) > len(labelled[year])
    }
    yield "grids", [*grids(plots), *grids(extra, "unmatched")]
    yield "scales", list(scales(plots, labelled))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peters", type=Path, default=PETERS)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for name, rows in tables(args.peters):
        out = io.StringIO()
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(rows[0])
        for row in rows:
            writer.writerow(format(x, ".8g") if isinstance(x, float) else x for x in row.values())
        path = HERE / f"{name}.csv"
        if args.write:
            path.write_text(out.getvalue())
        elif path.read_text() != out.getvalue():
            raise SystemExit(f"{path.name} differs from the saved comparison")
        print(f"{path.name}: {len(rows)} rows")


if __name__ == "__main__":
    main()
