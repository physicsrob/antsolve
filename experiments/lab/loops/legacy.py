"""Would a public-only switch break the existing bare and plate air check?"""

import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from antsolve.solvers.joint import solid
from ...joint.air.model import K, Mesh, System, signed


def closed_form(system, plate, d):
    """Solve the same blocks without iterative elimination or derivative tracing."""
    metal, v = system.metal(plate)
    x, dx = system.xw, system.xw_x
    if plate:
        x = np.hstack((x, system.xp))
        dx = np.hstack((dx, system.xp_x))
    full = np.block([[metal.a, signed(x).T], [x, d]])
    u = np.linalg.solve(full, np.r_[v, np.zeros(len(d))])
    z = 1 / (v @ u[: len(v)])
    j, q = z * u[: len(v)], z * u[len(v) :]
    return dict(Z=z, S=q @ signed(system.de @ q), Zx=2 * signed(q) @ (dx @ j))


def measure():
    # Match AirTest.test_direct_solve at the final mesh. The block used
    # for the comparison is recomputed only once per option.
    original = solid.matrix

    def prior(*args, **kwargs):
        return original(*args, **(kwargs | {"loop_correction": False}))

    with patch.object(solid, "matrix", prior):
        system = System(Mesh(5, 1, 5, 2, 8, 6)).assemble()
    fixed = solid.matrix(system.block, K, 1, order=8, loop_correction=True)
    for plate in (False, True):
        expected = system.evaluate(plate)
        first = closed_form(system, plate, system.d)
        second = closed_form(system, plate, fixed)
        for key in ("Z", "S", "Zx"):
            yield dict(
                plate=plate,
                key=key,
                expected=[expected[key].real, expected[key].imag],
                raw=[first[key].real, first[key].imag],
                corrected=[second[key].real, second[key].imag],
            )


if __name__ == "__main__":
    data = json.dumps(list(measure()), indent=2, allow_nan=False)
    Path(__file__).with_name("legacy.json").write_text(data + "\n")
    print(data)
