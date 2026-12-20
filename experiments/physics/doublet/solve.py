"""Solve the unequal-arm doublet in several nested and paired angular spaces."""

import argparse
from pathlib import Path
import time

import numpy as np

from ...bends import fields, geometry, tables, tem
from . import reduced, study


def modes(sol, z):
    """Return modal vectors in A, same orientation as study.trace."""

    def sample(side):
        mean, cosine, sine = tem.sample(sol, z, side)
        return mean * np.r_[1, cosine, side * sine]

    plus, minus = sample(1), sample(-1)
    return np.array([(plus + minus) / 2, (plus - minus) / 2])


def rms(components):
    """Angular RMS in A after removing the complex mean."""
    return np.linalg.norm(components[..., 1:], axis=-1) / np.sqrt(2)


def spaces():
    for space in ("F3", "F2", "F1"):
        yield space, 0
    for bands in range(6):
        if bands in (0, 2, 3, 5):
            yield "local", bands
        if bands in (3, 5):
            yield "D", bands
        yield "CD", bands


def cases(level, *, audit=False):
    start = time.process_time()
    tube = geometry.doublet(level, exchange=1)
    equation = reduced.Equation(tube, 4, 12) if audit else reduced.Equation(tube)
    compare = (("F4", 0), ("F3", 0), ("local", 3), ("D", 3), ("CD", 2), ("CD", 3), ("CD", 5))
    heights = reduced.line(tube)[2]
    print(f"level {level} assembly {time.process_time() - start:.3f} CPU s", flush=True)
    for space, bands in compare if audit else spaces():
        sol = equation.solve(space, bands)
        obs, pattern = fields.measure(sol)
        line = np.array([modes(sol, z) for z in heights])
        mid, upper, lower = (modes(sol, z) for z in (8, 14.98, 1.01))
        if space == f"F{equation.order}":
            ref, far, zref = line, pattern, sol.z
            xref = sol.coeff
            center, top, bottom = mid, upper, lower
        if space in ("F1", "F2"):
            saved = study.mean_currents()[level, int(space[1]), 1]
            if (
                abs(tables.impedance(saved) - sol.z) > 1e-6
                or abs(study.phasor(saved, "cm8") - mid[0, 0]) > 1e-11
            ):
                raise ArithmeticError("nested solution disagrees with archived control")

        error = rms(line - ref)
        arc = np.array([fields.turn(sol, i)[0] for i in range(4)])
        if space == f"F{equation.order}":
            arc_ref = arc
        row = dict(
            level=level,
            space=space,
            bands=bands,
            upper_mm=290 * (bands / 5) ** 3,
            lower_mm=295 * (bands / 5) ** 3,
            unknowns=sol.unknowns,
            residual=sol.residual,
            r_ohm=sol.z.real,
            x_ohm=sol.z.imag,
            delta_z_ohm=abs(sol.z - zref),
            power_rel=obs["defect_pp"] / 100,
            pattern_rel=fields.compare_patterns(pattern, far)["pattern_rel"],
            arc_max_a=np.max(rms(arc - arc_ref)),
        )
        if audit:
            # The small reaction avoids subtracting almost equal impedances.
            difference = sol.coeff - xref
            shift = sol.z * zref * (difference @ (equation.a @ difference))
            row["reaction_ohm"] = abs(shift)
            row["subtraction_gap_ohm"] = abs(sol.z - zref - shift)
        for j, name in enumerate(("cm", "dm")):
            i = np.argmax(error[:, j])
            row.update(
                {
                    f"{name}8_real_a": mid[j, 0].real,
                    f"{name}8_imag_a": mid[j, 0].imag,
                    f"{name}8_mean_rel": abs(mid[j, 0] / center[j, 0] - 1),
                    f"{name}8_c2_rel": abs(mid[j, 2] / center[j, 2] - 1),
                    f"{name}8_a": rms(mid[j] - center[j]),
                    f"{name}_upper_a": rms(upper[j] - top[j]),
                    f"{name}_lower_a": rms(lower[j] - bottom[j]),
                    f"{name}_peak_a": error[i, j],
                    f"{name}_peak_z_m": heights[i] if error[i, j] else 0,
                }
            )
        print(
            f"{space:6s} {bands} {sol.unknowns:4d} {abs(sol.z-zref)*1e6:.4g} uOhm "
            f"{error[:,0].max()*1e9:.5g} nA C {error[:,1].max()*1e9:.5g} nA D "
            f"elapsed {time.process_time()-start:.2f} CPU s",
            flush=True,
        )
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    selector = parser.add_mutually_exclusive_group()
    selector.add_argument("--audit", action="store_true")
    selector.add_argument("--level", type=int, choices=(1, 2))
    args = parser.parse_args()
    if args.audit:
        tables.save(args.output, "audit", list(cases(1, audit=True)))
        return
    for level in (args.level,) if args.level else (1, 2):
        tables.save(args.output, f"solutions{level}", list(cases(level)))


if __name__ == "__main__":
    main()
