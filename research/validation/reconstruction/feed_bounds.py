"""Can an unchanged passive connection account for both results at one frequency?"""

from math import atanh, isclose, isfinite, sqrt, tanh

from experiments.lab.bench.passive import distance

from .check import COLUMNS, audit, phasor
from .compare import BOX, TANK, comparison, read


def separation(a, b):
    """Same expression for two impedances or two admittances in common units."""
    if not (a.real > 0 and b.real > 0 and isfinite(abs(a)) and isfinite(abs(b))):
        raise ValueError("nonpassive or nonfinite observation")
    return abs(a - b) / abs(a + b.conjugate())


def span(a, b, radius):
    """Range of separations after moving both observations by at most radius."""
    if not 0 <= radius < min(a.real, b.real):
        raise ValueError("both disks must be inside the open right half-plane")

    def center(z):
        return complex(sqrt((z.real - radius) * (z.real + radius)), z.imag)

    delta = 2 * atanh(separation(center(a), center(b)))
    slack = atanh(radius / a.real) + atanh(radius / b.real)
    return tanh(max(0, delta - slack) / 2), tanh((delta + slack) / 2)


def floor(a, b, model, *, lossless=False):
    """Minimax error required by passivity alone, in units of the observations."""
    if not 0 <= model < 1:
        raise ValueError("invalid predicted separation")

    def possible(r):
        low, high = span(a, b, r)
        return low <= model and (not lossless or model <= high)

    if possible(0):
        return 0.0
    lo, hi = 0.0, min(a.real, b.real) * 0.999
    if not possible(hi):
        raise ValueError("required error reaches the right half-plane boundary")
    for _ in range(48):
        mid = (lo + hi) / 2
        if possible(mid):
            hi = mid
        else:
            lo = mid
    return lo


def line_floor(measured, prediction, reference):
    """Distance to the constant-reflection-magnitude circle of a lossless line."""
    g = abs((prediction - reference) / (prediction + reference))
    if not (0 <= g < 1 and reference > 0):
        raise ValueError("invalid reference or model")
    center = reference * (1 + g * g) / (1 - g * g)
    radius = reference * 2 * g / (1 - g * g)
    return abs(abs(measured - center) - radius)


def trials():
    data = comparison()
    audit(data)
    keys = {
        TANK: ("head", "body", 50.0, (835, 900, 2450)),
        BOX: ("center", "corner", 20.0, (1060, 1120, 1140, 1160, 1180, 1200, 1280, 1340)),
    }
    for source, (first, second, ref, hz) in keys.items():
        lookup = {}
        for row in data:
            if row["source"] != source:
                continue
            if source == TANK:
                if row["quantity"] != "Feed impedance":
                    continue
                f, side = row["case"].split(", ")
            else:
                if row["published_model"] != "NEC-5 model 1":
                    continue
                side, f = row["case"].split(", ")
            key = int(f.removesuffix(" MHz")), side
            if key in lookup:
                raise ValueError("duplicated pair member")
            lookup[key] = row
        if set(lookup) != {(f, side) for f in hz for side in (first, second)}:
            raise ValueError("incomplete frequency pairs")
        for f in hz:
            pair = (lookup[f, first], lookup[f, second])
            values = {}
            for name in ("measured", *COLUMNS):
                a, b = (phasor(row, name) for row in pair)
                d = separation(a, b)
                gamma = [(z - ref) / (z + ref) for z in (a, b)]
                if not isclose(d, distance(*gamma), abs_tol=1e-13):
                    raise ValueError("inconsistent reflection convention")
                values[name] = a, b
            yield source, f, ref, values


def repeats():
    rows = read("liquid/measurements.csv")
    z = {
        (int(r["MHz"]), r["liquid"]): complex(float(r["annual_R_ohm"]), float(r["annual_X_ohm"]))
        for r in rows
    }
    return {f: separation(z[f, "head"], z[f, "body"]) for f in (835, 900, 2450)}


def report():
    print("Repeat separation in 2014", repeats())
    print("MHz   separation: read, NEC-2, OpenNEC, earlier Antsolve, current Antsolve")
    print("      floors for Antsolve: passive, lossless, 50-ohm line on either case")
    for source, f, ref, values in trials():
        pair = values["measured"]
        model = values["default"]
        d = separation(*model)
        print(
            "tank" if source == TANK else "box ",
            f,
            *(f"{separation(*v):.6f}" for v in values.values()),
            "floors",
            *(f"{floor(*pair, d, lossless=flag):.5f}" for flag in (False, True)),
            *(f"{line_floor(m, p, ref):.4f}" for m, p in zip(pair, model)),
        )


if __name__ == "__main__":
    report()
