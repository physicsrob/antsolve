"""Replay a small, pinned matrix of synthetic mixed wire and cube controls.

Unit tests run offline. Only the explicit module entry point launches Fortran.
"""

import argparse
import json
import math
from pathlib import Path
import struct
import tempfile
import unittest

from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.lineage.cards import fixed_records
from compatibility.models import corpus
from compatibility.patch_join import CORNERS
from compatibility.printed.replay import records
from compatibility.surface_reports import read_report
from compatibility.surfaces import clearance

ROOT = Path(__file__).resolve().parents[1]
CASES = (
    "free",
    "nt",
    "tl",
    "near",
    "perfect",
    "soil",
    "sommerfeld",
    "perfect_near",
    "soil_near",
    "sommerfeld_near",
)
INPUT_SHA = "9f4bcdfe641e8c41df3ca59868d7eec511dfd7163e89f2ebfd614c77ca246fcc"


# Recovered feed R and X in ohms, first |J1| in A/m and total gain at (15,20)°.
CHECKPOINTS = {
    "free": (81.2277, -16.8886, 0.00098612, -15.81),
    "nt": (40.0399, -19.9676, 0.00059700, -13.61),
    "tl": (14.0822, -2.43642, 0.0026343, -9.16),
    "perfect": (78.7539, -27.7433, 0.00084932, -10.51),
    "soil": (79.8877, -22.7722, 0.00091354, -13.64),
    "sommerfeld": (78.3015, -23.5023, 0.00091840, -13.44),
}
# First NE and NH X magnitudes and phases at (-.14, -.25, 1.08) m.
FIELDS = {
    "near": (0.8941, -86.64, 0.0025377, -9.71),
    "perfect_near": (0.85686, -76.99, 0.0024127, -1.44),
    "soil_near": (0.87405, -81.40, 0.0024706, -5.14),
    "sommerfeld_near": (0.89020, -80.22, 0.0025082, -4.58),
}
DX_SOMMERFELD = (0.89020, -80.22, 0.0025103, -4.29)


def _card(code, ints, *values):
    fields = f"{ints[0]:3d}" + "".join(f"{i:5d}" for i in ints[1:])
    # Keep a decimal point and end before column 80 in both input dialects.
    return code + fields + "".join(f"{v:10.5f}" for v in values).rstrip("0")


def deck(name):
    """Two seven-segment vertical dipoles around a closed cube at wavelength 2 m."""
    if name not in CASES:
        raise ValueError("unreviewed mixed control")
    ground = {"perfect": 1, "soil": 0, "sommerfeld": 2}.get(name.removesuffix("_near"))
    lines = [
        f"CE Mixed cube {name}",
        _card("GW", (1, 7), -0.42, -0.07, 0.3, -0.42, -0.07, 1.24, 0.002),
        _card("GW", (2, 7), 0.46, 0.11, 0.4, 0.46, 0.11, 1.34, 0.002),
    ]
    for face in CORNERS:
        a, b, c = [(x / 10, y / 10, 0.8 + z / 10) for x, y, z in face]
        lines.extend([_card("SP", (0, 1), *a, *b), _card("SC", (0, 1), *c)])
    lines.append(_card("GE", (int(ground is not None), 0)))
    if ground is not None:
        soil = () if ground == 1 else (13.0, 0.005)
        lines.append(_card("GN", (ground, 0, 0, 0), *soil))
    lines.append(_card("FR", (0, 1, 0, 0), 149.9))
    if name == "nt":
        lines.append(_card("NT", (1, 4, 2, 4), 0.012, 0.006, -0.01, -0.005, 0.016, 0.003))
    if name == "tl":
        lines.append(_card("TL", (1, 4, 2, 4), 50.0, 0.43))
    lines.append(_card("EX", (0, 1, 4, 0), 1.0))
    if name.endswith("near"):
        for code in ("NE", "NH"):
            lines.append(_card(code, (0, 2, 2, 1), -0.14, -0.25, 1.08, 0.27, 0.53, 0.0))
    lines.extend([_card("RP", (0, 4, 2, 0), 15.0, 20.0, 20.0, 90.0), "EN"])
    return ("\n".join(lines) + "\n").encode("ascii")


def preflight():
    """Restrict the native runner to these exact reviewed decks."""
    data = {name: deck(name) for name in CASES}
    if sha(b"".join(data.values())) != INPUT_SHA:
        raise driver.Guarded("mixed controls changed")
    for item in data.values():
        rows = list(fixed_records(item))
        if max(map(len, item.splitlines())) > 79 or corpus.fingerprint(rows) != corpus.fingerprint(
            corpus.records(item)
        ):
            raise driver.Guarded("mixed dialect disagreement")
        wires = [(int(r[2]), r[3:6], r[6:9]) for r in rows if r[0] == "GW"]
        faces = [(r[3:6], r[6:9], rows[i + 1][3:6]) for i, r in enumerate(rows) if r[0] == "SP"]
        clearance(wires, faces)
        n, m = sum(w[0] for w in wires), len(faces)
        if (n, m) != (14, 6) or n + m > 300 or n + 3 * m > 900 or (n + 2 * m) ** 2 > 4000:
            raise driver.Guarded("unsafe mixed geometry")
        for code, *fields in rows:
            if code in ("TL", "NT") and fields[:4] != [1, 4, 2, 4]:
                raise driver.Guarded("unexpected terminals")
            if code == "EX" and fields[:4] != [0, 1, 4, 0]:
                raise driver.Guarded("unexpected feed")
            if code in ("NE", "NH") and fields[:4] != [0, 2, 2, 1]:
                raise driver.Guarded("unexpected near-field grid")
            if code == "RP" and fields[:4] != [0, 4, 2, 0]:
                raise driver.Guarded("unexpected far-field grid")
    return data


def _grid(generator, folder):
    ground = driver.Ground(13.0, 0.005, 149.9)
    if generator.name == "somnec2d":
        driver.invoke(generator, ground.stdin(driver.DX), folder)
        driver.verify_grid((folder / driver.DX.table).read_bytes(), driver.DX, ground)
    else:
        driver.invoke(generator, b"    13.000     0.005   149.900    0\n", folder)
        (payload,) = records((folder / "fort.21").read_bytes())
        values = struct.unpack("<2150d6q", payload)
        if (
            not all(map(math.isfinite, values[:-6]))
            or values[-6:] != (11, 17, 9, 10, 5, 8)
            or abs(complex(*values[-20:-18]) - (13 - 0.5996j)) > 1e-9
        ):
            raise driver.Guarded("wrong January 1981 ground table")
    if (folder / (generator.name + ".stderr")).read_bytes():
        raise driver.Guarded("unexpected ground generator error")


def _reference(name, solver, text):
    """Check native results independently of candidate support or scoring."""
    report = read_report(text)
    expected = [("segment", 14), ("patch", 6), ("frequency", 1)]
    if name.startswith(("soil", "sommerfeld")):
        expected.append(("soil", 1))
    if name in ("nt", "tl"):
        expected += [(name.upper(), 1), ("terminal", 2)]
    expected += [("feed", 1), ("current", 14), ("patch_current", 6), ("power", 5)]
    if name in FIELDS:
        expected += [("NE", 4), ("NH", 4)]
    expected.append(("RP", 8))
    if [(t.kind, len(t.rows)) for t in report.tables] != expected:
        raise ValueError(f"unexpected sections in {solver} {name}")
    rows = {t.kind: t.rows for t in report.tables}
    base = "free" if name == "near" else name.removesuffix("_near")
    actual = (*rows["feed"][0][6:8], rows["patch_current"][0][4], rows["RP"][0][4])
    if actual != CHECKPOINTS[base] or rows["frequency"] != ((149.9, 2.0),):
        raise ValueError(f"changed checkpoints in {solver} {name}")
    if name in FIELDS:
        fields = (*rows["NE"][0][3:5], *rows["NH"][0][3:5])
        dx = name == "sommerfeld_near" and solver == "nec2dx"
        if fields != (DX_SOMMERFELD if dx else FIELDS[name]):
            raise ValueError(f"changed near fields in {solver} {name}")
    return report


def _cross_check(name, fixed, free):
    if fixed.controls != free.controls:
        raise ValueError(f"control disagreement for {name}")
    for a, b in zip(fixed.tables, free.tables, strict=True):
        if name == "sommerfeld_near" and a.kind == "NH":
            # Each build has its own magnetic field convention for this ground.
            if a.identity != b.identity or a.labels != b.labels or a.width != b.width:
                raise ValueError("GN 2 NH table mismatch")
            for x, y in zip(a.rows, b.rows, strict=True):
                if x[:3] != y[:3] or any(u == v for u, v in zip(x[3:], y[3:], strict=True)):
                    raise ValueError("unexpected GN 2 NH difference")
        elif a != b:
            raise ValueError(f"native disagreement for {name} in {a.kind}")


def _candidate(folder, data, solver, native):
    from compatibility.acceptance import compare
    from antsolve.compat import simulate

    try:
        dialect = "fixed-bz" if solver == "nec" else "free"
        listing = simulate(data, dialect=dialect).listing
        (folder / "candidate.out").write_text(listing, "ascii")
        score = compare(native, listing, reader=read_report)
    except (ValueError, ArithmeticError, RuntimeError) as exc:
        return f"{type(exc).__name__} {exc}"
    return "" if score.passed else score.note or "unverified"


def replay(printed, build, output, candidate=False):
    """Store each dual-readable deck and both complete native reports."""
    inputs = preflight()
    output.mkdir(parents=True)
    fixed = {}
    failed = []
    for base, manifest, solver, generator in (
        (printed, "printed", "nec", "somnec"),
        (build, "fortran", "nec2dx", "somnec2d"),
    ):
        base = base.resolve()
        pinned = json.loads((ROOT / "compatibility" / manifest / "build.json").read_text())[
            "executables"
        ]
        for binary in (solver, generator):
            if digest(base / binary) != pinned[binary]["sha256"]:
                raise driver.Guarded("unverified executable " + binary)
        for name, data in inputs.items():
            folder = output / solver / name
            folder.mkdir(parents=True)
            (folder / "case.nec").write_bytes(data)
            if name.startswith("sommerfeld"):
                _grid(base / generator, folder)
            driver.invoke(
                base / solver, data if solver == "nec" else driver.INPUT, folder, timeout=5
            )
            if (folder / (solver + ".stderr")).read_bytes():
                raise driver.Guarded("unexpected solver stderr")
            path = folder / ("nec.stdout" if solver == "nec" else "case.out")
            text = path.read_text("ascii")
            report = _reference(name, solver, text)
            if solver == "nec":
                fixed[name] = report
            else:
                _cross_check(name, fixed[name], report)
            status = "native pass"
            if candidate:
                note = _candidate(folder, data, solver, text)
                if note:
                    failed.append((solver, name))
                status += f" candidate failed {note}" if note else " candidate pass"
            print(solver, name, status, flush=True)
    if failed:
        raise SystemExit(f"{len(failed)} candidate failures across {2*len(inputs)} comparisons")


class MixedControls(unittest.TestCase):
    def test_reviewed_inputs(self):
        data = preflight()
        self.assertEqual(tuple(data), CASES)
        self.assertEqual({n for n in CASES if b"\nNH" in data[n]}, set(FIELDS))
        self.assertEqual(
            {n for n in CASES if b"\nGN  2" in data[n]}, {"sommerfeld", "sommerfeld_near"}
        )
        with self.assertRaises(ValueError):
            deck("unreviewed")

    def test_near_pairs_use_identical_geometry_and_drives(self):
        for name in FIELDS:
            base = "free" if name == "near" else name.removesuffix("_near")
            paired = [r for r in corpus.records(deck(name)) if r[0] not in ("NE", "NH")]
            self.assertEqual(paired, corpus.records(deck(base)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--printed", type=Path, default=Path(".build/printed"))
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument(
        "--output", type=Path, help="save all decks and traces in a fresh directory"
    )
    parser.add_argument("--candidate", action="store_true", help="also compare the local package")
    args = parser.parse_args()
    if args.output:
        replay(args.printed, args.build, args.output, args.candidate)
    else:
        with tempfile.TemporaryDirectory() as directory:
            replay(args.printed, args.build, Path(directory) / "runs", args.candidate)
