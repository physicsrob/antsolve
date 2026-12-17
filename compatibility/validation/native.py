"""Capture the validation probes through the NEC-2 Fortran free-field driver.

Use the trusted build and driver from compatibility/fortran. Each solver run
gets a fresh directory. Retain the raw files locally alongside the summary.
"""

import argparse
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import platform
import re

import numpy as np

from experiments.check_reports import input_rows
from experiments.reference.deck import real_token
from experiments.reference.pipeline import scan

from .capture import model, observation
from .protocol import trials
from .score import COLUMNS


def deck(t):
    lines = [f"CM {t.name}", "CE"]
    for card in model(t).cards():
        if card[0] == "RP":
            if t.family == "feed":
                card = ("RP", 0, 361, 1, 0, 0, 0, 0.5, 0)
            elif t.family == "taper":
                card = ("RP", 0, 1, 361, 0, 90, 0, 0, 0.5)
            else:
                card = ("XQ", 0)
        n = 2 if card[0] in ("GW", "GE") else 4
        # Use identical endpoint spellings on both sides of every junction.
        # Tiny nonzero trig residuals on the loop axes become exact zero.
        tokens = [
            str(x) if i <= n else real_token(0 if abs(x) < 1e-15 else x, 9)
            for i, x in enumerate(card)
        ]
        lines.append(" ".join(tokens))
    return ("\n".join(lines) + "\n").encode("ascii")


def translated_loop(original):
    """Rigid +1 m shift in x, exact in input decimals, before the NEC reader."""
    lines = original.decode("ascii").splitlines()
    for i, line in enumerate(lines):
        if line.startswith("GW"):
            tokens = line.split()
            for j in (3, 6):
                value = format(Decimal(tokens[j]) + 1, "f")
                tokens[j] = value if "." in value else value + "."
            lines[i] = " ".join(tokens)
    return ("\n".join(lines) + "\n").encode("ascii")


def extract(t, report):
    """Validate the one-frequency job before reducing its printed observables."""
    frequencies = re.findall(r"FREQUENCY=\s*(\S+)\s+MHZ", report)
    if len(frequencies) != 1 or not math.isclose(float(frequencies[0]), t.mhz, rel_tol=5.1e-5):
        raise ValueError(f"Unexpected frequency on {t.name}")
    m = model(t)
    _, currents, budget, pattern = scan(report)
    tags = np.repeat([w.tag for w in m.wires], [w.n for w in m.wires])
    np.testing.assert_array_equal(currents[:, 0], np.arange(1, m.n + 1))
    np.testing.assert_array_equal(currents[:, 1], tags)
    z = []
    for expected, actual in zip(m.sources, input_rows(report), strict=True):
        tag, local, drive = expected
        segment = np.flatnonzero(tags == tag)[local - 1] + 1
        if (tag, segment, drive) != actual[:3]:
            raise ValueError(f"Unexpected port on {t.name}")
        z.append(actual[4])
    db = None
    if t.needs_gain:
        if "POWER GAINS" not in report:
            raise ValueError(f"Expected power gain on {t.name}")
        axis = np.arange(361) * 0.5
        expected = (axis, np.zeros(361)) if t.family == "feed" else (np.full(361, 90), axis)
        np.testing.assert_array_equal(pattern[:, :2], np.column_stack(expected))
        db = pattern[:, 2]
    elif len(pattern):
        raise ValueError(f"Unexpected pattern on {t.name}")
    row = observation(t, z, currents[:, 2] + 1j * currents[:, 3], db)
    return row, budget["EFFICIENCY"]


def main():
    from compatibility.fortran.driver import FREE, execute

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    info = json.loads((args.build / "build.json").read_text())
    solver = info["executables"][FREE.solver]
    args.directory.mkdir(parents=True, exist_ok=False)
    table = args.directory / "nec2d.csv"
    inputs = hashlib.sha256()
    efficiency = {}
    translated = {}
    shifted_inputs = hashlib.sha256()
    with table.open("x", newline="") as f:
        writer = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        writer.writeheader()
        for t in trials():
            original = deck(t)
            inputs.update(original)
            report = execute(args.build, args.directory / t.name, FREE, original)
            row, percent = extract(t, report)
            writer.writerow(row)
            if t.needs_gain:
                efficiency[t.name] = percent
            if t.family == "loop":
                shifted = translated_loop(original)
                shifted_inputs.update(shifted)
                place = args.directory / "translated" / t.name
                other, _ = extract(t, execute(args.build, place, FREE, shifted))
                translated[t.name] = [other["R_ohm"], other["X_ohm"]]
    metadata = {
        "purpose": "Deferred physical diagnostics only",
        "engine": FREE.solver,
        "compiler": info["compiler"],
        "target": info["target"],
        "sources": {key: info["sources"][key] for key in ("nec2d.f", "NEC2DPAR.INC")},
        "flags_without_search_paths": [s for s in solver["flags"] if not s.startswith("-B")],
        "binary_sha256": solver["sha256"],
        "python": platform.python_version(),
        "numpy": np.__version__,
        "ordered_decks_sha256": inputs.hexdigest(),
        "nec2d.csv": hashlib.sha256(table.read_bytes()).hexdigest(),
        "printed_efficiency_percent": efficiency,
        "translated_decks_sha256": shifted_inputs.hexdigest(),
        "translated_loop_R_X_ohm": translated,
    }
    (args.directory / "nec2d.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(table, metadata["nec2d.csv"])


if __name__ == "__main__":
    main()
