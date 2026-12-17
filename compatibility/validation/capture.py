"""Run public validation probes against an unmodified PyNEC installation.

Use 'python -m compatibility.validation.capture NEW_DIRECTORY'. The archived
data is protected from accidental overwrite. No numerical kernel lives here.
"""

import argparse
import csv
import hashlib
import importlib.metadata
import importlib.util
import json
import math
import platform
from pathlib import Path

from experiments.reference.engine import prepare
from experiments.reference.models import Model, Wire

from .protocol import DIAMETER_M, LINE_LENGTH_M, TAPERS, trials
from .score import COLUMNS


def model(t):
    n, r = t.mesh, t.ratio
    if t.family == "line":
        # Same endpoint ordering. The two voltage sources have opposite signs.
        z, a = LINE_LENGTH_M / 2, DIAMETER_M / 2
        wires = tuple(
            Wire(i, n, (x, 0, -z), (x, 0, z), a) for i, x in enumerate((-a * r, a * r), 1)
        )
        return Model(wires, ((1, n // 2 + 1, 1), (2, n // 2 + 1, -1)), t.mhz, ek=t.variant == "ek")
    if t.family == "feed":
        center = int(t.variant)
        half = 0.2375  # 0.475 nominal wavelengths end to end
        d = half * center * r / (2 * n + center * r)
        edges = (-half, -d, d, half)
        wires = tuple(
            Wire(i, count, (0, 0, edges[i - 1]), (0, 0, edges[i]), 1e-6)
            for i, count in enumerate((n, center, n), 1)
        )
        return Model(wires, ((2, center // 2 + 1, 1),), t.mhz)
    if t.family == "loop":
        a = 0.5 / (n * math.sin(math.pi / n))  # one metre perimeter
        angles = (2 * math.pi * i / n for i in range(n))
        points = [(a * math.cos(u), a * math.sin(u), 0) for u in angles]
        wires = tuple(Wire(i + 1, 1, p, points[(i + 1) % n], 1.59e-4) for i, p in enumerate(points))
        return Model(wires, ((1, 1, 1),), t.mhz)
    if t.family == "taper":
        name, material, kernel = t.variant.split("_")
        pieces = TAPERS[name]
        y = (79.8 if name == "low" else 72) * 0.0254
        edges = [p[0] * 0.0254 for p in pieces]
        xs = [-x for x in reversed(edges)] + edges
        wires = []
        for i, (x1, x2) in enumerate(zip(xs, xs[1:]), 1):
            _, diameter, count = pieces[abs(i - len(pieces))]
            wires.append(Wire(i, n * count, (x1, y, 0), (x2, y, 0), diameter * 0.0127))
        # Impedance-equivalent applied voltage for the single source port.
        loads = ((5, 0, 0, 0, 25e6, 0, 0),) if material == "al" else ()
        source = (len(pieces), n * pieces[0][2] // 2 + 1, 1)
        return Model(tuple(wires), (source,), t.mhz, loads=loads, ek=kernel == "ek")
    raise ValueError(t.family)


def measure(api, t):
    c = prepare(api, model(t))
    db = current = None
    if t.needs_gain:
        # Axial symmetry. z-oriented feed test at phi=0, x-oriented taper
        # at phi=0 would be end-on at theta=90. Integrate the taper in its
        # xy plane at theta=90 as a function of angle from the x axis.
        if t.family == "taper":
            c.rp_card(0, 1, 361, 0, 0, 0, 0, 90, 0, 0, 0.5, 0, 0)
        else:
            c.rp_card(0, 361, 1, 0, 0, 0, 0, 0, 0, 0.5, 0, 0, 0)
        db = c.get_radiation_pattern(0).get_gain().reshape(-1)
    else:
        c.xq_card(0)
    if t.family == "loop":
        current = c.get_structure_currents(0).get_current()
    return observation(t, c.get_input_parameters(0).get_impedance(), current, db)


def observation(t, z, current, db):
    """Reduce one API result or parsed report to a common set of observables."""
    import numpy as np

    row = dict(case=t.name, segments=t.segments, frequency_mhz=t.mhz)
    if t.needs_gain:
        if len(db) != 361 or not np.all(np.isfinite(db)) or db.max() < -900:
            raise ValueError(f"Invalid power gain on {t.name}")
        row["peak_dbi"] = db.max()
        for stride, label in [(4, "power_2deg"), (2, "power_1deg"), (1, "power_05deg")]:
            angle = np.deg2rad(np.arange(0, 361, stride) * 0.5)
            gain = 10 ** (db[::stride] / 10)
            row[label] = np.trapezoid(gain * np.sin(angle), angle) / 2
    if len(z) != (2 if t.family == "line" else 1) or not np.all(np.isfinite(z)):
        raise ValueError(f"Invalid impedance on {t.name}")
    row.update(R_ohm=z[0].real, X_ohm=z[0].imag)
    if t.family == "line":
        row.update(R2_ohm=z[1].real, X2_ohm=z[1].imag)
    if t.family == "loop":
        if len(current) != t.segments or not current[0] or not np.all(np.isfinite(current)):
            raise ValueError(f"Invalid currents on {t.name}")
        row["max_current_deviation"] = np.max(abs(current / current[0] - 1))
    return row


def main():
    import numpy as np
    import PyNEC

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=False)
    table = args.directory / "pynec.csv"
    with table.open("x", newline="") as f:
        writer = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        writer.writeheader()
        for t in trials():
            writer.writerow(measure(PyNEC, t))
    binary = Path(importlib.util.find_spec("_PyNEC").origin)
    metadata = {
        "purpose": "Deferred physical diagnostics only",
        "engine": "PyNEC",
        "version": importlib.metadata.version("PyNEC"),
        "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "machine": platform.machine(),
        "pynec.csv": hashlib.sha256(table.read_bytes()).hexdigest(),
    }
    (args.directory / "run.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
