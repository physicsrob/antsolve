"""Follow up on fourth-harmonic peaks that disagree with order-three labels."""

import argparse
from pathlib import Path

import numpy as np

from ...bends import boundary, geometry, tables
from . import probe, reduced, solve, study


def direct_check(operator, sol):
    """Retest three supports with separate rectangular source/test integration."""
    tube = sol.tube
    test = probe.Probe(tube, 4)
    selected = [np.argmin(abs(test.z - z)) for z in (1.005, 14.92736, 14.99)]
    groups = np.stack(test.nodes, axis=1)[selected]
    ids = np.stack([groups, groups + 1], axis=-1).ravel()

    def subset(a):
        return a[ids]

    patches = geometry.Tube(
        tube.hz,
        tube.a,
        *map(
            subset,
            (
                tube.origin,
                tube.tangent,
                tube.e1,
                tube.e2,
                tube.curvature,
                tube.length,
                tube.drive,
                tube.section,
                tube.joint,
            ),
        ),
    )
    e = boundary.moments(patches, [sol], m=4, order=10)[0]
    # Assemble the continuous hat and apply the angular primitive to
    # the hoop tests. Scalar potential contributions cancel in this sum.
    axial = e[::2, 1, 1:] + e[1::2, 0, 1:]
    hoop = e[:, 2, 1:] / patches.length[:, None]
    diff = (hoop[::2] - hoop[1::2]).reshape(-1, 4, 2)
    add = tube.a * diff[..., ::-1] * [-1, 1] / np.arange(1, 5)[None, :, None]
    observed = axial + add.reshape(axial.shape)

    lift = reduced.projection(tube, "F3", order=4)
    residual = operator.b - operator.a @ (lift @ sol.coeff)
    fresh = np.zeros_like(residual)
    fresh[9 * groups.ravel()[:, None] + np.arange(1, 9)] = observed
    a = test.scores(residual)[1]
    b = test.scores(fresh)[1]
    for nodes, i in zip(groups, selected, strict=True):
        pos = 9 * nodes[:, None] + np.arange(1, 9)
        yield dict(
            z_m=test.z[i],
            max_reaction_v=np.max(abs(fresh[pos])),
            max_difference_v=np.max(abs(fresh[pos] - residual[pos])),
            matrix_cm_v_m=a[i, 0],
            direct_cm_v_m=b[i, 0],
            matrix_dm_v_m=a[i, 1],
            direct_dm_v_m=b[i, 1],
        )


def compare(operator, solutions):
    """Keep the original predictions and change only the target currents."""
    recorded = tables.read(study.EVIDENCE, "probe1")
    z = reduced.line(operator.tube)[2]
    full = operator.solve("F4")
    ref = np.array([solve.modes(full, h) for h in z])
    for bands, sol in solutions.items():
        values = np.array([solve.modes(sol, h) for h in z])
        # Insert zero cosine four and sine four into the solved traces.
        diff = ref.copy()
        diff[:, :, [0, 1, 2, 3, 5, 6, 7]] -= values
        errors = solve.rms(diff)
        for j, mode in enumerate(("cm", "dm")):
            (row,) = [
                r
                for r in recorded
                if r["test_order"] == "4"
                and r["space"] == "CD"
                and r["bands"] == str(bands)
                and r["mode"] == mode
            ]
            i = np.argmax(errors[:, j])
            yield dict(
                bands=bands,
                mode=mode,
                predicted_z_m=float(row["field_z_m"]),
                gap3_a=float(row["peak_a"]),
                ring3_m=float(row["peak_z_m"]),
                gap4_a=errors[i, j],
                ring4_m=z[i],
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    tube = geometry.doublet(1, exchange=1)
    original = reduced.Equation(tube)
    currents = {bands: original.solve("CD", bands) for bands in range(6)}
    check = reduced.Equation(tube, order=4)
    tables.save(args.output, "probe4", list(compare(check, currents)))
    tables.save(args.output, "rectangular", list(direct_check(check, currents[3])))


if __name__ == "__main__":
    main()
