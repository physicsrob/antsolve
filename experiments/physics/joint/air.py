"""Air-contrast derivatives of the coupled wire, sheet and material system."""

import argparse
from dataclasses import dataclass, replace

import numpy as np

from ..volume.vie import Cube
from .coupling import Metal, Volume
from .evidence import HERE, complex_columns, number, read, save
from .interpolate import CENTER, Region, SIDE


@dataclass(frozen=True)
class Resolution:
    wire: int = 2
    plate: int = 16
    order: int = 12
    mutual: int = 6
    field: int = 8
    cheb: int = 10
    voxel: int = 32

    def assemble(self):
        from ..reflector import model

        return model.assemble(
            subdivisions=self.wire, plate=self.plate, order=self.order, mutual_order=self.mutual
        )


KEYS = ("S", "Tx", "Ty", "Tz")
PREDICTED = ("S", "Tx", "Tz")
STEPS = (0.001, 0.0005, 0.00025)


def slope(metal, samples, region, voxels, *, omit=False, differences=False):
    """Keep the internal electric field as an unknown even in air."""
    m = metal.model
    cube = Cube(voxels, SIDE, m.k)
    fields = samples[:, : len(m.v)]

    def block(center):
        return Volume(cube, region, fields, 0.0, center=center, nsource=m.nwire if omit else None)

    b = block(CENTER)
    values = dict(zip(KEYS, b.linearized(metal), strict=True))
    if differences:
        for step, name in zip(STEPS, ("1000", "500", "250"), strict=True):
            dx = np.array([step, 0.0, 0.0])
            a, c = (block(CENTER + d).linearized(metal)[0] for d in (dx, -dx))
            values["fd" + name] = (a - c) / (2 * step)
    return values


def study():
    from ..reflector import model

    base = Resolution()
    rows, fd = [], []
    for key, opts in (
        ("anchor", {}),
        ("wire", dict(wire=4)),
        ("plate", dict(plate=20)),
        ("assembly", dict(order=16)),
        ("mutual", dict(mutual=8)),
        ("field", dict(field=10)),
        ("interpolation", dict(cheb=12)),
    ):
        r = replace(base, **opts)
        if key == "anchor":
            main = r.assemble()
        m = main if key in ("anchor", "field", "interpolation") else r.assemble()
        region = Region(r.cheb)
        f = model.electric(m, region.points, order=r.field)
        for tag, metal in (("bare", Metal(m.bare())), ("plate", Metal(m))):

            def record(case, values):
                rows.append(dict(case=case, mode=tag, **complex_columns(**values)))

            values = slope(metal, f, region, r.voxel, differences=key == "anchor")
            record(key, {k: values[k] for k in KEYS})
            if key == "anchor":
                record("voxel", slope(metal, f, region, 2 * r.voxel))
                record("omit", slope(metal, f, region, r.voxel, omit=True))
                fd.append(
                    dict(
                        mode=tag,
                        **complex_columns(
                            **{k: v for k, v in values.items() if k.startswith("fd")}
                        ),
                    )
                )
        del f
    return rows, fd


def evaluate(rows, fd):
    """Absolute changes are added. Do not shrink spread by cancellation."""
    plate = HERE.parent / "plate"
    reference = read(plate / "metal.csv")
    totals = next(r for r in read(plate / "spread.csv") if r["case"] == "total")
    checks = []
    for name, target, allowed in zip(PREDICTED, (1.0, 3.0, 3.0), (0.3, 1.0, 1.0), strict=True):

        def value(data, case="anchor", mode="plate"):
            return number(
                next(row for row in data if row["case"] == case and row["mode"] == mode), name
            )

        def difference(data, case="anchor"):
            return value(data, case) - value(data, case, "bare")

        ref = difference(reference)
        approx = difference(rows)
        bias = abs(approx - ref)
        negative = difference(rows, "omit")
        terms = {
            key: abs(difference(rows, key) - approx)
            for key in ("wire", "plate", "assembly", "mutual", "field", "interpolation", "voxel")
        }
        terms["differencing"] = 0.0
        if name == "Tx":

            def center(label):
                a, b = (
                    number(next(r for r in fd if r["mode"] == t), label) for t in ("bare", "plate")
                )
                return b - a

            # Include both the final halving change and closing error.
            h, h2 = center("fd500"), center("fd250")
            terms["differencing"] = abs(h - h2) + abs(h2 - approx)
        terms["reference"] = float(totals[name])
        spread = sum(terms.values())
        resolved = abs(ref) > 10 * spread
        ratio = 100 / abs(ref)
        status = "unresolved"
        if resolved and spread * ratio < allowed:
            status = (
                "pass" if bias * ratio < target and abs(negative - ref) * ratio > target else "fail"
            )
        errors = {
            mode + "_pct": 100 * abs(value(rows, mode=mode) / value(reference, mode=mode) - 1)
            for mode in ("bare", "plate")
        }
        checks.append(
            dict(
                quantity=name,
                result=status,
                **complex_columns(reference=ref, candidate=approx, omission=negative),
                **errors,
                error_pct=ratio * bias,
                omit_pct=ratio * abs(negative - ref),
                combined_pct=ratio * spread,
                **{"spread_" + k + "_pct": v * ratio for k, v in terms.items()},
            )
        )
    return checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--assess", action="store_true", help="compare saved slopes and plate results"
    )
    flags = parser.parse_args()
    if flags.assess:
        result = evaluate(read(HERE / "air.csv"), read(HERE / "translation.csv"))
        for row in result:
            print(
                row["quantity"],
                row["result"],
                "error %",
                row["error_pct"],
                "spread %",
                row["combined_pct"],
                "omission %",
                row["omit_pct"],
            )
        save("comparison.csv", result)
    else:
        slopes, translation = study()
        save("air.csv", slopes)
        save("translation.csv", translation)
