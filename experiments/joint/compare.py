"""Compare the separately committed predictions using the original numerical budgets."""

from argparse import ArgumentParser
import csv
from io import StringIO
from math import hypot, isclose, isfinite
from pathlib import Path

from .reference.check import EXPECTED, FLOORS, LIMITS, compare, load, metrics, number, validate

HERE = Path(__file__).resolve().parent
PREDICTIONS = HERE / "surface"
VOLUME = HERE / "reference"
MESHES = {
    # axial level, sides, plate cells, cube divisions
    "fine": (2, 12, 16, 6),
    "metal": (2, 8, 12, 6),
    "solid": (2, 12, 16, 4),
    "axial": (3, 12, 16, 6),
}


def read(file):
    with file.open(newline="") as f:
        return list(csv.DictReader(f))


def difference(a, b, scale):
    return 100 * hypot(*(abs(x - y) for x, y in zip(a, b, strict=True))) / scale


def comparisons(candidate, reference):
    """Apply each numerical limit and its half-size refinement budget separately."""
    for tag in EXPECTED:
        test = candidate[tag]
        ref = reference[tag]
        discrepancies = compare(test["fine"], ref["fine"])
        for name, limit in LIMITS.items():
            amplitude = hypot(*(abs(x) for x in metrics(ref["fine"])[name]))
            scale = max(amplitude, FLOORS[name])

            def largest(group):
                prediction = metrics(group["fine"])[name]
                return max(
                    (difference(metrics(row)[name], prediction, scale), case)
                    for case, row in group.items()
                    if case != "fine"
                )

            a, ac = largest(test)
            b, bc = largest(ref)
            err = discrepancies[name]
            if not all(map(isfinite, (a, b, err))):
                raise ValueError(f"invalid measurement for {tag} {name}")
            decision = "agree" if err <= limit else "disagree"
            if max(a, b) >= limit * 0.5:
                decision = "unresolved"
            yield dict(
                case=tag,
                quantity=name,
                limit_pct=limit,
                difference_pct=err,
                surface_step_pct=a,
                surface_control=ac,
                volume_step_pct=b,
                volume_control=bc,
                decision=decision,
            )


def verify_mesh(row, label):
    levels = tuple(int(row[k]) for k in ("level", "around", "plate", "divisions"))
    if levels != MESHES[label] or row["refinement"] != label:
        raise ValueError(f"unexpected {label} grid")
    level, sides, plate, divisions = levels
    # One unknown per shared conductor edge, two on each solid edge.
    count = sides * (3 * 26 * level - 1) + 3 * plate**2 - 2 * plate + 36 * divisions**2
    if count != int(row["edges"]):
        raise ValueError("unknown count does not match the recorded meshes")


def inputs(folder=PREDICTIONS):
    """Verify the geometry, normalization and fields of each lossy case."""
    result = {k: {} for k in EXPECTED}
    baselines = {}
    for label, mesh in MESHES.items():
        for row in read(folder / (label + ".csv")):
            tag = row["case"]
            if row["refinement"] != label or tag not in result or label in result[tag]:
                raise ValueError(f"unexpected case in {label}")
            validate(row)
            verify_mesh(row, label)
            air = tuple(number(row, k) for k in ("air_Z", "air_P", "air_Q"))
            previous = baselines.setdefault(mesh[:3], air)
            if any(abs(x - y) > 1e-10 for x, y in zip(air, previous, strict=True)):
                raise ValueError("different air baselines for the same two conductors")
            for key, value in zip(("x_m", "y_m", "z_m"), EXPECTED[tag], strict=True):
                if abs(float(row[key]) - value) > 1.0e-12:
                    raise ValueError("different cube placement")
            if complex(float(row["eps_re"]), float(row["eps_im"])) != complex(2, -0.2):
                raise ValueError("different material")
            # Check reciprocity and a separate balance on a surface in air.
            if label == "fine":
                for pol in ("p", "q"):
                    if not 0 <= float(row["receive_" + pol]) < 1.0e-7:
                        raise ValueError(f"receive check changed in {tag} {pol}")
                if not all(float(row[k]) > 0 for k in ("flux10_W", "flux16_W")):
                    raise ValueError("expected positive inward power at both orders")
            result[tag][label] = row
        if any(label not in v for v in result.values()):
            raise ValueError(f"missing {label} prediction")
    return result


def design_check(folder=PREDICTIONS, volume=VOLUME):
    """Inspect the gradient steps without solving the inverse problem again."""
    rows = read(folder / "design.csv")
    if not rows or float(rows[0]["mm"]) != 0:
        raise ValueError("search should start at the nominal placement")
    mm = 0.0
    for row in rows:
        if not isclose(float(row["mm"]), mm, rel_tol=1.0e-10, abs_tol=1.0e-10):
            raise ValueError("recorded motion does not follow its gradient")
        x = float(row["dX_ohm"])
        slope = float(row["slope_ohm_per_mm"])
        if not isfinite(x) or not (isfinite(slope) and slope > 0):
            raise ValueError("invalid slope or reactance")
        mm = max(0.0, min(10.0, mm + (4.5 - x) / slope))
    if abs(x - 4.5) >= 0.001:
        raise ValueError("missed the design target on the search mesh")
    final = float(rows[-1]["mm"])
    ref = load(volume, design_mm=final)["design"]
    independent = number(ref["fine"], "dZ").imag
    step = max(abs(number(r, "dZ").imag - independent) for r in ref.values())
    (candidate,) = read(folder / "design-fine.csv")
    verify_mesh(candidate, "fine")
    # A lossless discretization has a small signed power residual. Keep it
    # in the check against port work, even if its sign is negative.
    if not all(isfinite(float(v)) for k, v in candidate.items() if k not in {"case", "refinement"}):
        raise ValueError("invalid design record")
    feed, far, heat = (float(candidate[k]) for k in ("feed_W", "radiated_W", "heat_W"))
    if not (feed > 0 and far > 0 and abs((far + heat) / feed - 1) < 1e-3):
        raise ValueError("check design power")
    position = (float(candidate[k]) for k in ("x_m", "y_m", "z_m"))
    expected = (-0.075 + 0.001 * final, 0.025, 0.155)
    if candidate["case"] != "design" or any(
        abs(a - b) > 1e-10 for a, b in zip(position, expected, strict=True)
    ):
        raise ValueError("different design placement")
    if float(candidate["eps_im"]) != 0 or float(candidate["eps_re"]) != 2:
        raise ValueError("the design material must be lossless")
    resolved = number(candidate, "dZ").imag
    passed = abs(independent - 4.5) <= 0.05 and abs(resolved - 4.5) <= 0.05 and step <= 0.02
    print(
        f"{final:.5f} mm gives {x:.6f} Ω on the design mesh, "
        f"{resolved:.6f} Ω on finer surfaces and {independent:.6f} Ω by volume"
    )
    print(f"Largest independent mesh step {step:.6f} Ω")
    return passed


def report(rows):
    out = StringIO()
    writer = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: round(v, 8) if isinstance(v, float) else v for k, v in row.items()})
    return out.getvalue()


def evaluate(*, surface=PREDICTIONS, volume=VOLUME, write=False, lossy_only=False):
    data = inputs(surface)
    rows = list(comparisons(data, load(volume)))
    text = report(rows)
    print(text, end="")
    path = surface / "comparison.csv"
    if write:
        path.write_text(text)
    elif path.read_text() != text:
        raise AssertionError("regenerate the comparison")
    for case in EXPECTED:
        r = data[case]["fine"]
        print(
            case,
            "heat and inward flux at two orders (µW)",
            *(f"{1.0e6 * float(r[key]):.5f}" for key in ("heat_W", "flux10_W", "flux16_W")),
        )
    if not lossy_only and not design_check(surface, volume):
        raise SystemExit("placement unresolved or outside the agreed band")
    if any(r["decision"] != "agree" for r in rows):
        raise SystemExit("at least one numerical comparison remains open")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--surface", type=Path, default=PREDICTIONS)
    parser.add_argument("--volume", type=Path, default=VOLUME)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--lossy-only", action="store_true")
    args = parser.parse_args()
    evaluate(**vars(args))
