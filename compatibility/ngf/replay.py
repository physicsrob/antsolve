"""Check GF geometry transforms against explicit extension and whole-wire controls."""

import argparse
import json
import re
import struct
from pathlib import Path

from compatibility.changes.replay import binaries, block
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.lineage.replay import write_tsv
from compatibility.models.observations import shape
from compatibility.paper_tables import records as tables
from compatibility.printed.replay import records
from . import CASES, EVIDENCE, SAVED, deck, geometry, write_deck

FILES = {"nec": "fort.20", "nec2dx-bz": "NGF2D.NEC"}


def check_file(blob, base, program):
    """Decode only the small, unloaded, in-core wires written in this experiment."""
    flag, _, wires = SAVED[base]
    count = len(wires)
    n = 7 * count
    code = "q" if program == "nec" else "i"
    parts = list(records(blob))
    if len(parts) != 9 + int(count > 1):
        raise ValueError("wrong record count")
    info = struct.unpack(f"<4{code}2d4{code}4d2{code}", parts[0])
    if info != (n, 7, 0, 0, 1.0, 299.8, flag, 1, 0, 0, 0, 0, 0, 0, 0, 1):
        raise ValueError("unexpected saved structure or frequency")
    tags = struct.unpack(f"<{n}{code}", parts[5])
    if tags != tuple(i // 7 + 1 for i in range(n)):
        raise ValueError("unexpected saved tags")
    storage = struct.unpack(f"<8{code}", parts[6])
    if storage != (2 if flag else 1, 1, 7, 7, 0, 0, 0, 7 * n) or len(parts[-1]) != 16 * 7 * n:
        raise ValueError("saved factor dimensions changed")
    if flag and len(parts[7]) != 16 * count**2:
        raise ValueError("wrong symmetry matrix size")


def invoke(exe, folder, data, source=None):
    folder.mkdir(parents=True)
    saved = folder / FILES[exe.name]
    if source is not None:
        saved.write_bytes(source)
    (folder / "case.nec").write_bytes(data)
    original = exe.name == "nec"
    driver.invoke(exe, data if original else driver.INPUT, folder, timeout=5)
    if (folder / (exe.name + ".stderr")).read_bytes():
        raise ValueError("unexpected native diagnostic")
    report = (folder / ("nec.stdout" if original else "case.out")).read_text("ascii")
    if source is not None and saved.read_bytes() != source:
        raise ValueError("GF altered its input")
    return report


def segments(text, wires, cell, flag):
    n = 7 * len(wires)
    if shape(text, 1) != f"{n}/0":
        raise ValueError("unexpected geometry count")
    if re.findall(r"SYMMETRIC CELL= +(\d+) +SYMMETRY FLAG= +(-?\d+)", text) != [
        (str(cell), str(flag))
    ]:
        raise ValueError("unexpected segmentation symmetry")
    data = block(text, "SEGMENTATION DATA", "***** DATA CARD NO.", 12)
    if len(data) != n:
        raise ValueError("incomplete segment table")
    for j, wire in enumerate(wires):
        tag = int(wire[2:5])
        x, y, low, _, _, high, radius = map(float, wire[10:].split())
        for k, row in enumerate(data[7 * j : 7 * j + 7]):
            index = j * 7 + k + 1
            # Expected values at the five printed decimal places.
            length = (high - low) / 7
            center = round(low + length * (k + 0.5), 5)
            ends = (index - 1 if k else 0, index, index + 1 if k != 6 else 0)
            if tuple(row) != (index, x, y, center, round(length, 5), 90, 0, radius, *ends, tag):
                raise ValueError(f"wrong segment {index}: {row}")
    return data


def prepare(exe, base, folder):
    text = invoke(exe, folder, write_deck(base))
    flag, _, wires = SAVED[base]
    segments(text, wires, 7, flag)
    if "FUNCTION FILE ON TAPE 20" not in text or list(tables(text, 1)):
        raise ValueError("expected only a saved factorization")
    data = (folder / FILES[exe.name]).read_bytes()
    check_file(data, base, exe.name)
    return data


def solution(text, name, reuse):
    full = geometry(name)
    n = 7 * len(full)
    coords = segments(text, full, n, 0)
    base = name.partition("_")[0]
    count = len(SAVED[base][2]) if reuse else 0
    checks = {
        r"FREQUENCY= +([^ ]+) MHZ": ["2.9980E+02"],
        r"NO\. SEGMENTS = +(\d+)": [str(7 * count)] if reuse else [],
        r"NO\. SYMMETRIC SECTIONS = +(\d+)": [str(count)] if count > 1 else [],
        r"CORE STORAGE = +(\d+) COMPLEX NUMBERS,  CASE +(\d+)": (
            [(str(49 * count), "2" if count > 1 else "1")] if reuse else []
        ),
        r"NUMBER OF NEW UNKNOWNS IS +(\d+)": [str(n - 7 * count)] if reuse else [],
    }
    for label, expected in checks.items():
        if re.findall(label, text) != expected:
            raise ValueError(f"{name} unexpected NGF summary for {label}")
    out = []
    for (_, _, kind, _), fields in tables(text, 1):
        values = [v if kind == "pattern" and i == 7 else float(v) for i, v in enumerate(fields)]
        out.append((kind, values))
    if [k for k, _ in out] != ["feed"] + ["wire"] * n + ["pattern"] * 6:
        raise ValueError("incomplete or extra requested table")
    if [row[:2] for _, row in out[1 : n + 1]] != [[row[0], row[-1]] for row in coords]:
        raise ValueError("current table segment or tag mismatch")
    feed = out[0][1]
    if feed[:4] != [int(full[-1][2:5]), n - 3, 1, 0]:
        raise ValueError("incorrect drive")
    if [v[:2] for _, v in out[-6:]] != [[t, p] for p in (0, 45) for t in (30, 60, 90)]:
        raise ValueError("incorrect angular grid")
    # Keep all decoded columns. Normalize signed zero for the numeric digest.
    values = [*coords, *(v for _, v in out)]
    normalized = [[v if v else 0 for v in line] for line in values]
    return feed, sha(json.dumps(normalized, allow_nan=False).encode("ascii"))


def replay(printed, control, output):
    programs = binaries(printed, control)
    output.mkdir(parents=True)
    (output / "programs.json").write_text(
        json.dumps({e.name: digest(e) for e in programs}, indent=2) + "\n"
    )
    evidence = []
    for exe in programs:
        folder = output / exe.name
        files = {base: prepare(exe, base, folder / base) for base in SAVED}
        for name in CASES:
            base = name.partition("_")[0]
            saved = files.get(base)
            variants = ("probe", "explicit", "direct") if saved else ("probe", "direct")
            runs = []
            for variant in variants:
                source = saved if variant != "direct" else None
                text = invoke(exe, folder / name / variant, deck(name, variant), source)
                runs.append(solution(text, name, source is not None))
            if len({h for _, h in runs}) != 1:
                raise ValueError(f"explicit control mismatch for {name}")
            feed, result = runs[0]
            n = 7 * len(geometry(name))
            old = 7 * len(SAVED[base][2]) if saved else 0
            evidence.append(
                dict(
                    case=name,
                    program=exe.name,
                    saved=old,
                    saved_flag=SAVED[base][0] if saved else "-",
                    added=n - old if saved else "-",
                    total=n,
                    cell=n,
                    flag=0,
                    drive=int(feed[1]),
                    R_ohm=feed[6],
                    X_ohm=feed[7],
                    input_sha256=sha(deck(name)),
                    writer_sha256=sha(write_deck(base)) if saved else "-",
                    explicit_sha256=sha(deck(name, "explicit")) if saved else "-",
                    direct_sha256=sha(deck(name, "direct")),
                    file_sha256=sha(saved) if saved else "-",
                    decoded_sha256=result,
                )
            )
    path = output / EVIDENCE.name
    write_tsv(path, evidence)
    return path


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for option in ("printed", "control", "output"):
        p.add_argument("--" + option, required=True, type=Path)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    path = replay(args.printed, args.control, args.output)
    if args.check and path.read_bytes() != EVIDENCE.read_bytes():
        raise SystemExit(f"{path} differs from the recorded transform results")
    print(path)
