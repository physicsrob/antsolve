"""Check the two static shapes against freely solved angular currents."""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from ...bends import tables
from ..coupled.pair import common_shape

EVIDENCE = Path(__file__).resolve().with_name("evidence")


def shapes(x=25.0):
    """Cosine coefficients per unit mean, angle zero facing the other wire."""
    q = np.exp(-np.arccosh(x))
    return {"C": 2 * common_shape(12, x)[0][:2], "D": 2 * np.array([q, q * q])}


def phasor(row, prefix, unit="_a"):
    return complex(float(row[prefix + "_real" + unit]), float(row[prefix + "_imag" + unit]))


def trace(row):
    """A in +z. Rotate both facing frames about +z before taking sums."""
    side = np.sign(float(row["y_mm"]))
    return phasor(row, "iz") * np.array(
        [
            1,
            phasor(row, "c1", ""),
            phasor(row, "c2", ""),
            side * phasor(row, "s1", ""),
            side * phasor(row, "s2", ""),
        ]
    )


def rings(cuts=EVIDENCE):
    by_cut = defaultdict(dict)
    for folder, name in ((tables.EVIDENCE, "tem"), (cuts, "cuts")):
        for r in tables.read(folder, name):
            key = int(r["level"]), float(r.get("exchange_m", 0)), float(r["z_m"])
            by_cut[key][int(r["y_mm"])] = trace(r)
    for (level, step, z), wires in sorted(by_cut.items()):
        yield level, step, z, wires[25], wires[-25]


def modes(cuts=EVIDENCE):
    for level, step, z, plus, minus in rings(cuts):
        if step:
            yield level, step, z, "C", (plus + minus) / 2
        yield level, step, z, "D", (plus - minus) / 2


def profiles(cuts=EVIDENCE):
    """Relative RMS through order two and a held-out second-cosine check."""
    theory = shapes()
    for level, step, z, mode, amps in modes(cuts):
        mean = amps[0]
        a = amps[1:] / mean
        p, q = theory[mode]
        held_out = q * a[0] / p

        def rms(values):
            return np.linalg.norm(values) / np.sqrt(2)

        yield dict(
            level=level,
            exchange_m=step,
            z_m=z,
            mode=mode,
            mean_abs_a=abs(mean),
            c1_real=a[0].real,
            c1_imag=a[0].imag,
            c2_real=a[1].real,
            c2_imag=a[1].imag,
            s1_abs=abs(a[2]),
            s2_abs=abs(a[3]),
            uniform_rms=rms(a),
            differential_rms=rms(a - np.r_[theory["D"], 0, 0]),
            static_rms=rms(a - np.array([p, q, 0, 0])),
            first_rms=rms(a[[1, 3]]),
            tail_rms=rms([a[1] - held_out, a[3]]),
            c1_static_rel=abs(p / a[0] - 1),
            c2_static_rel=abs(q / a[1] - 1),
            c2_from_c1_rel=abs(held_out / a[1] - 1),
            c2_from_d_rel=abs(theory["D"][1] * a[0] / (theory["D"][0] * a[1]) - 1),
        )


def mean_currents():
    return {
        (int(r["level"]), int(r["m"]), float(r["exchange_m"])): r
        for r in tables.read(tables.EVIDENCE, "common")
    }


def midpoint(cuts=EVIDENCE):
    """Compare point samples and the integral response to 5 mm of exchange."""
    archived = mean_currents()
    for level, step, z, plus, minus in rings(cuts):
        if z != 8:
            continue
        row = archived[level, 2 if level < 3 else 1, 0.005]
        response = (phasor(row, "cm8") - phasor(row, "reversed_cm8")) / 2
        common = (plus + minus) / 2
        diff = (plus - minus) / 2
        same = common[0] - common[2] + diff[3]
        rotated = common[0] - common[2] + common[3]
        face = common[0] + common[1] + common[2]
        p, q = shapes()["C"]
        yield dict(
            level=level,
            exchange_m=step,
            cm_abs_a=abs(common[0]),
            same_x_abs_a=abs(same),
            matched_x_abs_a=abs(rotated),
            same_error_per_5mm=abs((same - common[0]) / response),
            matched_error_per_5mm=abs((rotated - common[0]) / response),
            facing_abs_a=abs(face),
            facing_static_error_a=abs(face - (1 + p + q) * common[0]),
        )


def sensitivity():
    """Separate angular and axial sensitivity of the signed common phasor."""
    data = mean_currents()
    for level, m in sorted({key[:2] for key in data}):

        def slope(h):
            row = data[level, m, h]
            return (phasor(row, "cm8") - phasor(row, "reversed_cm8")) / (2 * h)

        fine, coarse = slope(0.005), slope(0.01)
        estimate = (4 * fine - coarse) / 3
        yield dict(
            level=level,
            m=m,
            slope_real_a_m=estimate.real,
            slope_imag_a_m=estimate.imag,
            step_change_rel=abs(coarse / fine - 1),
            linear_1m_rel=abs(estimate / slope(1) - 1),
        )


def triangles():
    """At 1 m exchange, compare angular corrections across discretizations."""
    smooth = mean_currents()
    by_case = defaultdict(dict)
    for r in tables.read(tables.EVIDENCE, "rwg_line"):
        if float(r["exchange_m"]) == 1:
            key = int(r["level"]), int(r["sides"])
            by_case[key][r["m"]] = phasor(r, "cm8")
    for (level, sides), facet in sorted(by_case.items()):
        circle = [phasor(smooth[level, m, 1], "cm8") for m in range(3)]
        ref = facet["full"]
        yield dict(
            level=level,
            sides=sides,
            full_circle_rel=abs(ref / circle[2] - 1),
            full_uniform_rel=abs(facet["0"] / ref - 1),
            full_first_rel=abs(facet["1"] / ref - 1),
            full_second_rel=abs(facet["2"] / ref - 1),
            circle_uniform_rel=abs(circle[0] / circle[2] - 1),
            circle_first_rel=abs(circle[1] / circle[2] - 1),
            correction_rel=abs((ref - facet["0"]) / (circle[2] - circle[0]) - 1),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cuts", type=Path, default=EVIDENCE)
    args = parser.parse_args()
    tables.save(args.output, "profiles", list(profiles(args.cuts)))
    tables.save(args.output, "midpoint", list(midpoint(args.cuts)))
    tables.save(args.output, "sensitivity", list(sensitivity()))
    tables.save(args.output, "triangles", list(triangles()))


if __name__ == "__main__":
    main()
