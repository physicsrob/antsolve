"""Verify the fixed clearance proposal without repeating either team's search."""

from math import fsum, isfinite

from . import check_site as site
from .check_site import HERE, WIRE, ensure, number, read
from .metrics import difference_pct

TARGET = 0.05
PROPOSAL = 0.00444
SIDES = {"fine": PROPOSAL, "nearer": 0.004218, "farther": 0.004662}
GRIDS = {
    "fine": (2, 2, 40, 9, 10, 7),
    "wire_axial": (3, 2, 40, 9, 10, 7),
    "wire_angular": (2, 3, 40, 9, 10, 7),
    "support_axial": (2, 2, 64, 9, 10, 7),
    "support_angular": (2, 2, 40, 8, 10, 7),
    "quadrature": (2, 2, 40, 9, 8, 6),
}


def search(directory=HERE):
    for label in ("narrow", "narrow4"):
        samples = site.rows("pec", label, directory)
        ensure(len(samples) == 5, "incomplete narrow survey")
        z0 = number(samples[0], "Z0")
        for i, r in enumerate(samples):
            ensure(float(r["gap_m"]) == 0.05 / 2**i and number(r, "Z0") == z0, "survey fixture")
            change = abs(number(r, "delta") / z0)
            ensure(
                abs(change - float(r["R"])) < 1e-12 and 0 <= float(r["residual"]) < 1e-8,
                "survey data",
            )
            ensure((change >= TARGET) == (label == "narrow4" and i == 4), "first observed bracket")
    steps = site.rows("pec", "search", directory)
    lo, hi = 0.05 / 16, 0.05 / 8
    z0 = number(steps[0], "Z0")
    h = (lo + hi) / 2
    for i, r in enumerate(steps):
        ensure(tuple(int(r[k]) for k in site.MESH) == (1, 1, 32, 7, 8, 6), "search mesh")
        actual = float(r["gap_m"])
        expected = (hi, lo)[i] if i < 2 else h
        ensure(abs(actual - expected) < 1e-13, "search did not follow the registered update")
        dz = number(r, "delta")
        residual = float(r["residual"])
        ensure(number(r, "Z0") == z0 and 0 <= residual < 1e-8, "changed baseline or solve residual")
        slope = (dz.conjugate() * number(r, "slope")).real / (abs(z0) * abs(dz))
        ensure(slope < 0 and abs(slope - float(r["dR"])) < 1e-9, "search derivative")
        error = abs(dz / z0) - TARGET
        ensure(abs(error + TARGET - float(r["R"])) < 1e-12, "search response")
        if i < 2:
            ensure((error > 0) == (i == 1), "failed bracket")
            continue
        if abs(error) < 1e-5:
            ensure(
                i == len(steps) - 1 and round(1000 * h, 2) == 1000 * PROPOSAL, "changed proposal"
            )
            return h
        if error > 0:
            lo = h
        else:
            hi = h
        new = h - error / slope
        h = new if lo < new < hi else (lo + hi) / 2
    raise ValueError("search failed")


def check_points(points):
    for tag, h in SIDES.items():
        ensure(abs(float(points[tag]["gap_m"]) - h) < 1e-14, "clearance changed")
        ensure(float(points[tag]["dR"]) < 0, "motion derivative changed sign")
    near, mid, far = (float(points[k]["R"]) for k in ("nearer", "fine", "farther"))
    ensure(near > mid > far and near > TARGET > far, "no longer straddles 5%")
    ensure(0.045 <= mid <= 0.055, "outside 4.5–5.5%")


def same_bare(rows, directory=HERE):
    """A support-only change cannot modify the unloaded solution."""
    expected = {
        "fine": "fine",
        "wire_axial": "wire_finer",
        "support_axial": "fine",
        "support_angular": "fine",
        "quadrature": "quadrature",
    }
    # The wire angular check here uses m=3, absent from the original sweep.
    for row in rows:
        if row["grid"] not in expected:
            continue
        baseline = site.rows(row["metal"], expected[row["grid"]] + "-bare", directory)[0]
        for key in ("Z", "Fp", "Fq"):
            ensure(
                abs(number(row, key + "0") - number(baseline, key)) < 1e-9,
                "unsupported antenna changed across searches",
            )


def candidate(directory=HERE):
    central = {}
    points = {}
    for grid in GRIDS:
        rows = read(directory / f"crossing-{grid}.csv")
        for row in rows:
            site.validate(row, grid, "pec", grids=GRIDS)
            if grid != "fine":
                ensure(float(row["gap_m"]) == PROPOSAL, "refinement moved the proposal")
        same_bare(rows, directory)
        if grid == "fine":
            points = dict(zip(SIDES, rows, strict=True))
            check_points(points)
        else:
            ensure(len(rows) == 1, "unexpected controls")
        central[grid] = rows[0]
    center = points["fine"]
    slope = float(center["dR"])
    uncertainty = fsum(abs(float(x["R"]) - float(center["R"])) for x in central.values()) / abs(
        slope
    )
    slope_spread = fsum(abs(float(x["dR"]) - slope) for x in central.values())
    ensure(isfinite(uncertainty) and uncertainty < 0.05 * PROPOSAL, "indeterminate crossing")
    ensure(slope < -slope_spread, "derivative unresolved")
    return central, points, uncertainty


def copper(directory=HERE):
    group = {}
    for label in GRIDS:
        (row,) = read(directory / f"crossing-copper-{label}.csv")
        site.validate(row, label, "copper", grids=GRIDS)
        ensure(float(row["gap_m"]) == PROPOSAL, "moved the copper support")
        group[label] = row
    same_bare(group.values(), directory)
    for r in site.review(group):
        ensure(r["passed"], f"unresolved copper {r['key']} on {r['grid']}")
    return group


def run():
    from .wirecheck.narrow_check import narrow_report

    root = search()
    group, points, uncertainty = candidate()
    reference = {r["grid"]: r for r in read(WIRE / "narrow.csv")}
    spreads, decision = narrow_report()
    check_points(reference)
    ensure(
        decision["status"] == "pass" and all(x["status"] == "resolved" for x in spreads),
        "independent convergence",
    )
    print(
        f"Search {1000 * root:.6f} mm, fixed test {1000 * PROPOSAL:.2f} mm, mesh equivalent {uncertainty * 1000:.5f} mm"
    )
    print("reference", decision)
    for tag, h in SIDES.items():
        x, y = points[tag], reference[tag]
        a, b = site.values(x), site.values(y)
        for key in a:
            limit, floor = site.reference.SCALES[key]
            ensure(
                difference_pct(a[key], b[key], b[key], floor) < limit, f"{tag} {key} disagreement"
            )
        print(
            f"{1000 * h:.3f} mm, candidate {100 * float(x['R']):.6f}%, reference {100 * float(y['R']):.6f}%"
        )
    for row in site.review(group, reference["fine"]):
        print(row["key"], row["grid"], f"mesh {row['mesh']:.5f}% reference {row['reference']:.5f}%")
        ensure(row["passed"], f"unresolved {row['key']}")
    cu = copper()["fine"]
    print(
        "Copper heat at 1 W accepted", [float(cu[k]) / float(cu["accepted_w"]) for k in site.HEAT]
    )
    for metal in ("pec", "copper"):
        cuts = read(HERE / f"crossing-{metal}-cuts.csv")
        original = site.rows(metal, "fine-cuts")
        for old, new in zip(original, cuts, strict=True):
            ensure(
                (old["plane"], old["angle_deg"]) == (new["plane"], new["angle_deg"])
                and abs(float(old["bare_gain"]) - float(new["bare_gain"])) < 1e-10,
                "changed bare pattern",
            )
        print(
            metal,
            "peak gain and changes",
            site.pattern_metrics(cuts),
        )


if __name__ == "__main__":
    run()
