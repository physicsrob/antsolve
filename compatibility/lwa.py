"""Run two read-only consumers from the pinned LWA Software Library source release.

Only module-level definitions needed for parsing are loaded. No telemetry,
package setup, other LSL dependencies, write-back or solver calls are needed.
"""

import argparse
import ast
from collections import Counter
import csv
from hashlib import sha256
import logging
import os
from pathlib import Path
import re
import tarfile
from types import SimpleNamespace

import numpy as np

from .reports import read_report

DIST = "lsl-4.0.1.tar.gz"
DIGEST = "2df60fb8a153cd53ef34eaf7aa20382cb50ad932d52474cb419e4cb154c3c823"
MODULE = "lsl-4.0.1/lsl/sim/necutils.py"


def readers(path):
    """Use exact function/class definitions, without importing the telemetry hook."""
    if sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("unexpected LSL distribution")
    with tarfile.open(path, "r:gz") as archive:
        source = archive.extractfile(MODULE).read().decode()
    names = {"close_to", "open_and_get_nec_freq", "NECImpedance", "NECPattern"}
    ast_module = ast.parse(source, filename=MODULE)
    definitions = [
        x
        for x in ast_module.body
        if isinstance(x, (ast.FunctionDef, ast.ClassDef)) and x.name in names
    ]
    if {x.name for x in definitions} != names:
        raise ValueError("missing LSL definitions")
    ns = dict(os=os, np=np, re=re, LSL_LOGGER=logging.getLogger("compatibility.lwa"))
    exec(compile(ast.Module(body=definitions, type_ignores=[]), MODULE, "exec"), ns)
    return SimpleNamespace(**{name: ns[name] for name in names})


def projection(report):
    """LSL reads the first port after each frequency banner, plus one pattern."""
    feed = False
    ports, patterns = [], []
    nfeeds = 0
    for table in report.tables:
        if table.kind == "frequency":
            feed = True
        elif table.kind == "feed":
            nfeeds += len(table.rows)
            if feed:
                ports.append((table.frequency_mhz, complex(*table.rows[0][6:8])))
                feed = False
        elif table.kind == "RP":
            patterns.append(table)
    if not ports:
        raise ValueError("missing per-frequency input data")
    expected = {}
    if patterns:
        for row in patterns[0].rows:
            phi, alt = int(row[1]), 90 - int(row[0])
            if 0 <= phi <= 359 and 0 <= alt <= 90:
                expected[phi, alt] = np.float32(row[4])
    return ports, expected, nfeeds, patterns


def probe(path, reader):
    """Check recovered values against the listing, not just the other reader call."""
    report = read_report(path.read_text("ascii"))
    ports, gain, nfeeds, patterns = projection(report)
    result = dict(
        ports=len(ports),
        omitted_feeds=nfeeds - len(ports),
        pattern_tables=len(patterns),
        directions=len(gain),
        omitted_directions=sum(len(t.rows) for t in patterns) - len(gain),
    )
    try:
        read = reader.NECImpedance(str(path))
        observed = list(zip(read.freqs, read.z, strict=True))
        result["impedance"] = "recovered" if observed == ports else "different"
    except (IndexError, ValueError, RuntimeError) as exc:
        result["impedance"] = type(exc).__name__
    if not patterns:
        result["pattern"] = "no_pattern"
    elif patterns[0].frequency_mhz != ports[0][0]:
        result["pattern"] = "first_pattern_at_different_frequency"
    else:
        expected = np.zeros((360, 91), dtype=np.float32)
        for key, value in gain.items():
            expected[key] = value
        try:
            read = reader.NECPattern(str(path), ports[0][0], rerun=False)
            matches = np.array_equal(read.antenna_pat_dB, expected)
            result["pattern"] = "recovered" if matches else "different"
        except (IndexError, ValueError, RuntimeError) as exc:
            result["pattern"] = type(exc).__name__
    return result


def study(directory, reader):
    with (directory / "comparison.csv").open() as f:
        pairs = [r for r in csv.DictReader(f) if r["identity"] == "matched"]
    if not pairs:
        raise ValueError("no paired reports")
    for case in pairs:
        row = {k: case[k] for k in ("profile", "family", "name")}
        folder = directory / case["profile"] / case["family"] / case["name"]
        a = probe(folder / "case.out", reader)
        b = probe(folder / "candidate.out", reader)
        for key in a:
            if key in ("impedance", "pattern"):
                row["reference_" + key] = a[key]
                row["candidate_" + key] = b[key]
            elif a[key] != b[key]:
                raise ValueError(f"projection differs in {key} for {folder}")
            else:
                row[key] = a[key]
        yield row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("--dist", type=Path, default=Path(".build/readers") / DIST)
    args = ap.parse_args()
    rows = list(study(args.directory, readers(args.dist)))
    with (args.directory / "lwa.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for key in ("impedance", "pattern"):
        pairs = Counter((r["reference_" + key], r["candidate_" + key]) for r in rows)
        print(key, dict(pairs))
        if any(a == "recovered" and b != a for a, b in pairs):
            raise SystemExit(1)


if __name__ == "__main__":
    main()
