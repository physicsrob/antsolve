"""Selected results from "Appreciating EK" by L. B. Cebik, W4RNL.

https://antenna2.github.io/cebik/content/amod/amod81.html
"""

import csv

import PyNEC

from ..tensor.wire import Plan
from .engine import run
from .models import RESULTS, published


def checks():
    published_z = {
        "dipole_0": (72.079 - 0.002j, 72.079 - 0.002j),
        "dipole_2": (92.039 + 33.316j, 90.677 + 31.667j),
        "dipole_5": (114.262 + 9.213j, 102.410 + 12.229j),
        "dipole_6": (54.146 - 58.430j, 86.345 - 31.830j),
        "square_0": (125.46 - 1.207j, 125.46 - 1.207j),
        "square_2": (107.84 - 83.170j, 108.21 - 83.076j),
    }
    for key, m in published():
        data, _ = run(PyNEC, m, False)
        zin = data["impedance"][0]
        shape = key.removeprefix("cebik_").split("_ek")[0]
        p = Plan(m)
        _, _, _, (a, _, c) = p.solve(order="legacy")
        z = 1 / (a + c)[p.feeds[0]]
        anchor = published_z.get(shape, (None, None))[m.ek]
        yield dict(
            name=key,
            radius_m=m.wires[0].radius,
            ek=m.ek,
            R=zin.real,
            X=zin.imag,
            tensor_rel=abs(z / zin - 1),
            printed_R=anchor.real if anchor else "",
            printed_X=anchor.imag if anchor else "",
            delta_ohm=abs(zin - anchor) if anchor else "",
        )


if __name__ == "__main__":
    with open(RESULTS / "cebik.csv", "w") as f:
        for i, r in enumerate(checks()):
            if not i:
                w = csv.DictWriter(f, r.keys())
                w.writeheader()
            w.writerow(r)
