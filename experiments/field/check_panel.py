"""Test the small changes caused by the wall, separately in air and above soil."""

from math import hypot, isclose, isfinite
from pathlib import Path

from ..assembly.wirecheck.audit import gap, unique
from ..assembly.wirecheck.tables import number, read
from .slab import check as volume
from .slab import currents, soil_check

HERE = Path(__file__).resolve().parent
PILOTS = ("first", "order", "medium", "long", "center")
FINAL = "center8"
AXES = ("center10", "center_y", "center_z", "center_q", "center_level", "center_m")
EXTRA = ("center8_spectrum", "center8_power")


def air_error(row):
    """Size of the fictitious ε=1 response in percent of the predicted dielectric effect."""
    z = abs(number(row, "vacuum_Z"))
    f = hypot(*(abs(number(row, "vacuum_" + p)) for p in "PQ"))
    dz = max(abs(number(row, "dZ")), volume.FLOORS["dZ"])
    df = max(hypot(*(abs(number(row, "d" + p)) for p in "PQ")), volume.FLOORS["dF"])
    return 100 * z / dz, 100 * f / df


def validate(row, *, ground):
    if not all(isfinite(float(v)) for k, v in row.items() if k != "refinement"):
        raise ValueError("nonfinite wall record")
    z = number(row, "air_Z")
    loaded = z + number(row, "dZ")
    bare = (0.5 / z).real
    feed = float(row["feed_W"])
    heat = float(row["heat_W"])
    out = float(row["outgoing_W" if ground else "radiated_W"])
    if not (min(feed, bare, out, heat) > 0 and isclose((0.5 / loaded).real, feed, rel_tol=1e-10)):
        raise ValueError("incorrect wall excitation or power signs")
    error = (out + heat - feed) / feed
    if not (abs(error) < 1e-3 and isclose(error, float(row["imbalance"]), abs_tol=1e-12)):
        raise ValueError("unbalanced outgoing power and wall heating")
    if not (0 <= float(row["residual"]) < 1e-8 and abs(float(row["vacuum_heat_W"])) < heat * 1e-4):
        raise ValueError("unresolved equation or fictitious vacuum heating")
    if not ground:
        return
    if abs(number(row, "bare_common_A")) >= 1e-10:
        raise ValueError("bare feeder breaks exchange symmetry")
    if any(abs(number(row, p + "differential_A")) == 0 for p in ("bare_", "")):
        raise ValueError("zero differential current on the driven feeder")
    for prefix, expected in (("bare_", bare), ("", out)):
        parts = [float(row[prefix + k + "_W"]) for k in ("sky", "prop", "evan")]
        if min(parts) <= 0:
            raise ValueError("nonpositive sky or soil power")
        discrepancy = sum(parts) / expected - 1
        target = float(row["bare_imbalance"]) if prefix else 0.0
        if not (abs(discrepancy) < 1e-3 and isclose(discrepancy, target, abs_tol=1e-12)):
            raise ValueError("wrong split of sky and transmitted powers")
    if not 0 <= float(row["reaction_error_ohm"]) < 1e-7:
        raise ValueError("inconsistent metal-to-wall reaction")
    label = row["refinement"]
    if (int(row["ground_order"]), int(row["power_order"])) != (
        14 if label.endswith("_spectrum") else 10,
        14 if label.endswith("_power") else 10,
    ):
        raise ValueError("ground and flux controls must be independent")
    if label == "first" and not 0 <= float(row["slope_error"]) < 1e-6:
        raise ValueError("wall displacement derivative disagrees with the public solve")


def load(label, *, ground):
    directory = HERE / ("panel_ground" if ground else "panel")
    rows = read(directory / f"{label}.csv")
    row = unique(rows, ("refinement",), {(label,)})[label,]
    validate(row, ground=ground)
    return row


def controls(pilot):
    (row,) = read(HERE / "panel/first_controls.csv")
    for name, column in (("dy_Z", "slope_error"), ("born_Z", "born_error")):
        delta = abs(number(row, name) / number(pilot, name) - 1)
        if not (delta < 1e-4 and isclose(delta, float(row[column]), abs_tol=1e-12)):
            raise ValueError("unresolved translation or material derivative")
    for pol in "PQ":
        tx = number(pilot, "air_" + pol) + number(pilot, "d" + pol)
        error = abs(number(row, "receive_" + pol) - tx)
        if not (error < 1e-9 and isclose(error, float(row["reciprocity_" + pol]), abs_tol=1e-15)):
            raise ValueError("receive and transmit responses differ")


def report(fine, variations, reference):
    match = volume.compare(fine, reference)
    changes = {k: volume.compare(row, fine) for k, row in variations.items()}
    for key, limit in volume.LIMITS.items():
        change, worst = max((r[key], k) for k, r in changes.items())
        yield dict(
            quantity=key,
            error_pct=match[key],
            change_pct=change,
            worst=worst,
            resolved=match[key] < limit and change < limit / 2,
        )


def current_report(fine, variations):
    """Compare the supplementary mid-line measurements outside the four primary tests."""
    _, loaded = currents.verify(volume.HERE / "soil-currents.csv")
    c, d = (number(fine, key + "_A") for key in ("common", "differential"))
    ref_c, ref_d = (number(loaded, key) for key in ("C", "D"))
    if not all(0 < abs(x) < float("inf") for x in (c, d, ref_c, ref_d)):
        raise ValueError("expected finite nonzero loaded currents")
    print(
        f"at 8 m, |C/D| {100 * abs(c / d):.6g}% surface and {100 * abs(ref_c / ref_d):.6g}% volume"
    )
    for label, value, reference in (("common", c, ref_c), ("differential", d, ref_d)):
        change = max(gap(number(row, label + "_A"), value, 1e-12) for row in variations.values())
        print(
            f"{label} phasor difference {gap(value, reference, 1e-12):.5g}%, "
            f"surface refinement change {change:.5g}%"
        )


def check(ground=False):
    if ground:
        soil_check.replay(volume.HERE)
        rows = volume.load(volume.HERE / "soil.csv")
        load("first", ground=True)
    else:
        rows = volume.load()
        volume.verify_bare(rows)
        volume.verify_controls(volume.HERE / "wall-controls.csv", rows["fine"])
        volume.check(rows)
        pilots = {t: load(t, ground=False) for t in PILOTS}
        controls(pilots["first"])
    fine = load(FINAL, ground=ground)
    variations = {k: load(k, ground=ground) for k in AXES + (EXTRA if ground else ())}
    results = list(report(fine, variations, rows["fine"]))
    dz, df = air_error(fine)
    born = gap(number(fine, "born_Z"), number(rows["fine"], "born_Z"), 0.01)
    print(
        f"air defect in impedance {dz:.4g}% and fields {df:.4g}% of wall signal, "
        f"Born derivative discrepancy {born:.4g}%"
    )
    for r in results:
        print(
            f"{r['quantity']:5} independent difference {r['error_pct']:.5g}%, "
            f"mesh change {r['change_pct']:.5g}% on {r['worst']}"
        )
    if not (dz < 1 and df < 2 and all(r["resolved"] for r in results)):
        raise AssertionError("unresolved wall response")
    if ground:
        current_report(fine, variations)


if __name__ == "__main__":
    check()
    check(ground=True)
