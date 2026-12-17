"""Intervene on KH for the same public reflector. Verify the cause of rank jumps."""

import csv

import numpy as np
from scipy.linalg import svdvals

from ..reference.engine import normrel, prepare
from ..reference.models import RESULTS, ROOT, reflector
from ..reference.probe import Probe
from ..tensor.wire import Plan


def experiment():
    p = Probe()
    for ground, name in [(-1, "reflector_free"), (2, "reflector_soil")]:
        m = reflector(25, 41, 0.2, ground)
        with np.load(ROOT / ".build/snapshots" / (name + ".npz")) as f:
            ref = f["matrix"]
            z0 = f["impedance"][0]
        for kh in (1.0, 999.0):
            p.start()
            c = prepare(p.api, m)
            c.kh_card(kh)
            c.xq_card(0)
            z = c.get_input_parameters(0).get_impedance()[0]
            a = p.arrays()["matrix"]
            if kh == 1:
                np.testing.assert_allclose(a, ref, rtol=1e-11, atol=1e-11)
            for method in ["pynec", "moment"] if ground == -1 else ["pynec"]:
                if method == "moment":
                    plan = Plan(m, kh=kh)
                    mat, _, _, (d, _, e) = plan.solve(order="moment", tile=64)
                    port = 1 / (d + e)[plan.feeds[0]]
                else:
                    mat, port = a, z
                for i in [4, 5, 8, 12, 16, 21]:
                    values = svdvals(mat[:164, i * 41 : (i + 4) * 41])
                    yield dict(
                        name=name,
                        method=method,
                        kh=kh,
                        closest_m=(i - 3) / 24,
                        rank6=(values > 1.0e-6 * values[0]).sum(),
                        rank9=(values > 1.0e-9 * values[0]).sum(),
                        reference_rel=normrel(mat, ref),
                        port_delta=abs(port - z0),
                    )


if __name__ == "__main__":
    with open(RESULTS / "cutoff.csv", "w") as f:
        for i, row in enumerate(experiment()):
            if i == 0:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
