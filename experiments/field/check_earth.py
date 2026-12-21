"""Audit the driven feeder, including the small change due to a floating mast."""

from math import isclose
from pathlib import Path

from ..assembly.wirecheck.audit import gap, unique
from ..assembly.wirecheck.tables import number, read
from .reference import check as ref

HERE = Path(__file__).resolve().parent
COMMON = (
    "fine",
    "wire_finer",
    "wire_angular",
    "support_finer",
    "support_modes",
    "quadrature",
    "power",
)
SOIL = (*COMMON, "projection", "spectrum")
SITES = ("free", "nominal", "lifted")


def pair(rows, site, label):
    medium = "free" if site == "free" else "soil"
    idx = unique(rows, ("grid", "medium", "support"), {(label, medium, str(i)) for i in (0, 1)})
    out = []
    for i in range(2):
        row = idx[label, medium, str(i)]
        if float(row["lift_m"]) != (1.25 if site == "lifted" else 0):
            raise ValueError("incorrect height of the support or antenna")
        q = ref.metrics(row)
        if not (
            q["balance_pct"] < 0.1 and 0 <= q["residual"] < 1e-8 and 0 <= q["reaction_error"] < 1e-6
        ):
            raise ValueError(f"unresolved work, linear residual or reaction on {site} {label}")
        value = ref.observables(row)
        signed = (value["sky_w"] + value["prop_w"] + value["evan_w"]) / value["accepted_w"] - 1
        if not isclose(signed, float(row["imbalance"]), abs_tol=1e-12):
            raise ValueError("recorded power error disagrees with the components")
        out.append(value)
    out[1].update(ref.differences(out[1], out[0]))
    return out


def original(control):
    """Repeat the previous free-space predictions, including both complex polarizations."""
    rows = read(HERE.parent / "assembly/predictions/site-pec-fine.csv")
    (archived,) = (r for r in rows if float(r["gap_m"]) == 0.05)
    for i, row in enumerate(control):
        suffix = "" if i else "0"
        expected = {
            "Z": number(archived, "Z" + suffix),
            # The clearance study used one accepted watt throughout.
            "F1": tuple(number(archived, "F" + p + suffix) for p in ("p", "q")),
        }
        if i:
            expected.update({k: number(archived, k) for k in ("delta", "slope")})
        if any(gap(row[k], v, ref.SCALES[k][1]) >= 1e-6 for k, v in expected.items()):
            raise ValueError("loss of the original free-space feeder result")


def predictions(directory=HERE / "soil"):
    values = {}
    for site in SITES:
        for grid in COMMON if site == "free" else SOIL:
            rows = read(directory / f"{site}_{grid}.csv")
            block = pair(rows, site, grid)
            if site == "nominal":
                label = grid if grid in COMMON else "fine"
                for i, value in enumerate(block):
                    value["earth"] = value["Z"] - values["free", label][i]["Z"]
            values[site, grid] = block
    original(values["free", "fine"])
    pair(read(directory / "nominal_example.csv"), "nominal", "example")
    return values


def reference():
    data = {}
    for lifted in (False, True):
        rows = ref.records(lifted=lifted)
        status = ref.reference_report(lifted=lifted)
        for site in ("lifted",) if lifted else ("free", "nominal"):
            medium = "free" if site == "free" else "soil"
            for i in (0, 1):
                values = ref.observables(rows["fine", medium, str(i)])
                if i:
                    values.update(ref.differences(values, data[site, 0][0]))
                if site == "nominal":
                    values["earth"] = values["Z"] - data["free", i][0]["Z"]
                by_key = {
                    r["quantity"]: r for r in status if r["medium"] == medium and r["support"] == i
                }
                if values.keys() != by_key.keys():
                    raise ValueError("unexpected comparison quantities")
                data[site, i] = values, by_key
    return data


def report(values, targets):
    for site in SITES:
        for i in (0, 1):
            independent, status = targets[site, i]
            current = values[site, "fine"][i]
            if current.keys() != independent.keys():
                raise ValueError("inconsistent support controls or measurement names")
            for key, expected in independent.items():
                limit, floor = ref.SCALES[key]
                changes = {
                    grid: gap(values[site, grid][i][key], current[key], floor)
                    for grid in (COMMON if site == "free" else SOIL)
                    if grid != "fine"
                }
                worst = max(changes, key=changes.get)
                error = gap(current[key], expected, floor)
                yield dict(
                    site=site,
                    support=i,
                    quantity=key,
                    error_pct=error,
                    worst=worst,
                    change_pct=changes[worst],
                    independent_pct=status[key]["maximum_pct"],
                    resolved=(
                        status[key]["status"] == "resolved"
                        and changes[worst] < limit / 2
                        and error < limit
                    ),
                )


def check():
    values = predictions()
    rows = list(report(values, reference()))
    for site in SITES:
        part = [r for r in rows if r["site"] == site]
        print(
            f"{site}: {len(part)} comparisons, maximum discrepancy "
            f"{max(r['error_pct'] for r in part):.5g}%, "
            f"maximum grid effect {max(r['change_pct'] for r in part):.5g}%"
        )
        for i, x in enumerate(values[site, "fine"]):
            print(
                "  " + ("with mast" if i else "bare") + f" {x['Z']:.7g} Ω, "
                f"evanescent fraction {x['evan_w'] / x['accepted_w']:.5%}"
            )
    unresolved = [r for r in rows if not r["resolved"]]
    if unresolved:
        raise AssertionError(f"unresolved soil measurements {unresolved}")


if __name__ == "__main__":
    check()
