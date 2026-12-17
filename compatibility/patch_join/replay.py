"""Check saved-patch wire joins against direct construction on three NEC-2 builds."""

import argparse
from decimal import Decimal
import json
from pathlib import Path
import re

from compatibility.changes.replay import binaries
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from compatibility.lineage.replay import write_tsv
from compatibility.models.observations import shape
from compatibility.paper_tables import records
from . import PROGRAMS, CASES, EVIDENCE, WRITER, deck, preflight

# Exact reviewed six-patch WG files, including pivot order, tangents and factors.
DX_FILE = "e7d84e568c190ef798821d7a87ee80b7f9e4611d26c4daa6092ce25c9b2970e5"
SAVED = {
    "nec": "5053fd5249227cad3014b845e97f8c6b3b1bed4aedc31f049cc8e87c96b32941",
    "nec2dx-bz": DX_FILE,
    "nec2dx": DX_FILE,
}
STARS = "*" * 10
# Outward normal (also center on the original cube), T1, T2.
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
MX, MY, MZ = (-1, 0, 0), (0, -1, 0), (0, 0, -1)
FACES = [(MZ, Y, X), (Z, X, Y), (MY, X, Z), (X, Y, Z), (Y, MX, Z), (MX, MY, Z)]
CHILDREN = [
    (x, y, 1, *Z, 1, *X, *Y) for x, y in ((0.5, 0.5), (-0.5, 0.5), (-0.5, -0.5), (0.5, -0.5))
]


def faces(name, direct=False):
    """Expected rows by index, independent of the SP/SC corner specifications."""
    offsets = [(0, 0), (5, 3)] if name in ("extra", "gap") else [(0, 0)]
    rows = [
        (a + dx, b + dy, c, a, b, c, 4, *t1, *t2)
        for dx, dy in offsets
        for (a, b, c), t1, t2 in FACES
    ]
    if name not in ("gap", "writer"):
        if direct:
            rows[1:2] = CHILDREN
        else:
            rows[1] = (0, 0, STARS, *Z, 4, *X, *Y)
            rows.extend(CHILDREN)
    return rows


def block(text, heading, stop):
    _, section = text.split(heading)
    data, _ = section.split(stop, 1)
    return [s for s in data.splitlines() if re.match(r"^ +\d+ ", s)]


def patch_data(text, expected):
    lines = block(text, "SURFACE PATCH DATA", "***** DATA CARD NO.")
    for i, (line, row) in enumerate(zip(lines, expected, strict=True), 1):
        # F10.5 z may abut y. Retain the printed overflow as a distinct token.
        parts = (line[:25] + " " + line[25:]).split()
        seen = tuple(v if v == STARS else float(v) for v in parts)
        if len(line) != 120 or seen != (i, *row):
            raise ValueError(f"unexpected geometry of patch {i}")
    return lines[1][25:35].strip()


def connections(text, name, icon):
    lines = block(text, "SEGMENTATION DATA", "SURFACE PATCH DATA")
    if len(lines) != 7:
        raise ValueError("wrong segment count")
    reverse = name == "down"
    for i, line in enumerate(lines, 1):
        # DA294 has three adjacent I5 fields. Segment 7 followed by 10007 prints as 710007.
        left, mid, right, tag = (int(line[j : j + 5]) for j in (78, 83, 88, 95))
        z = 8.5 - i if reverse else i + 0.5 + (name == "gap")
        if (
            len(line) != 100
            or tuple(map(float, line[:78].split()))
            != (i, 0, 0, z, 1, -90 if reverse else 90, 0, 0.02)
            or (mid, tag) != (i, 1)
            or left != (icon if i == 1 and not reverse else i - 1)
            or right != (i + 1 if i < 7 else icon if reverse else 0)
        ):
            raise ValueError(f"unexpected wire connection at {i}")


def read(text, name, direct=False):
    expected = faces(name, direct)
    n = 0 if name == "writer" else 7
    if shape(text, 1) != f"{n}/{len(expected)}" or text.count("WAVELENGTH= 2.0000E+01 METERS") != 1:
        raise ValueError("unexpected shape or wavelength")
    z_field = patch_data(text, expected)
    data = [(k, tuple(map(Decimal, fields))) for (_, _, k, _), fields in records(text, 1)]
    if not n:
        if data or "FUNCTION FILE ON TAPE 20" not in text or "144 COMPLEX NUMBERS" not in text:
            raise ValueError("unexpected writer output")
        return
    joined = name != "gap"
    first = expected.index(CHILDREN[0]) + 1 if joined else 0
    icon = 10000 + first if joined else 0
    connections(text, name, icon)
    new = re.findall(r"NUMBER OF NEW UNKNOWNS IS +(\d+)", text)
    header = re.findall(r"NO\. SEGMENTS = +(\d+) +NO\. PATCHES = +(\d+)", text)
    if header != ([] if direct else [("0", "6")]):
        raise ValueError("unexpected saved patch count")
    if new != ([] if direct else [str(n + 2 * (len(expected) - 6) + 2 * joined)]):
        raise ValueError("wrong extension size")
    kinds = ["feed"] + ["wire"] * 7 + ["patch"] * len(expected)
    if [k for k, _ in data] != kinds or data[0][1][:4] != (1, 4, 1, 0):
        raise ValueError("unexpected drive or current table")
    if [r[:2] for _, r in data[1:8]] != [(i, 1) for i in range(1, 8)]:
        raise ValueError("wrong wire current indices")
    patches = [r for _, r in data[8:]]
    for row, face in zip(patches, expected, strict=True):
        xyz = tuple(Decimal(10000 if v == STARS else v) / 20 for v in face[:3])
        if row[:3] != xyz:
            raise ValueError("patch current coordinates differ from expected")
    return data[:8], patches, icon, new[0] if new else "-", z_field


def compare(name, saved, direct):
    a, patches, icon, new, z_field = read(saved, name)
    b, other, direct_icon, _, _ = read(direct, name, True)
    if a != b:
        raise ValueError("feed or wire currents differ from direct construction")
    old = patches[1]
    joined = name != "gap"
    live = {r[:3]: r[3:] for i, r in enumerate(patches, 1) if i != 2 or not joined}
    if len(live) != len(other) or set(live) != {r[:3] for r in other}:
        raise ValueError("cannot match active patches by center")
    currents = []
    phases = []
    at_phase = []
    for row in other:
        lhs, rhs = live[row[:3]], row[3:]
        for j, (x, y) in enumerate(zip(lhs, rhs, strict=True)):
            if x == y:
                continue
            if j in (1, 3):
                phases.append(abs(x - y))
                at_phase.extend([lhs[j - 1], rhs[j - 1]])
            else:
                currents.append(abs(x - y))
    return dict(
        old_index=2,
        z_field=z_field,
        z_lambda=old[2],
        old_t1_A_m=old[3],
        old_t2_A_m=old[5],
        new_unknowns=new,
        patches=len(patches),
        icon=icon,
        children=f"{len(patches)-3}-{len(patches)}" if joined else "-",
        direct_patches=len(other),
        direct_icon=direct_icon,
        R_ohm=a[0][1][6],
        X_ohm=a[0][1][7],
        current_diffs=len(currents),
        max_diff_A_m=max(currents, default=0),
        phase_diffs=len(phases),
        max_raw_deg=max(phases, default=0),
        max_at_phase_A_m=max(at_phase, default=0),
    )


def invoke(exe, folder, data, source=None):
    if exe.name not in PROGRAMS or (source is not None and sha(source) != SAVED[exe.name]):
        raise driver.Guarded("unreviewed saved-patch program or NGF file")
    allowed = (
        [deck(k) for k in CASES]
        if source is not None
        else [WRITER, *(deck(k, True) for k in CASES)]
    )
    if data not in allowed:
        raise driver.Guarded("unreviewed input or missing saved cube")
    folder.mkdir(parents=True)
    original = exe.name == "nec"
    path = folder / ("fort.20" if original else "NGF2D.NEC")
    if source is not None:
        path.write_bytes(source)
    (folder / "case.nec").write_bytes(data)
    driver.invoke(exe, data if original else driver.INPUT, folder, timeout=5)
    if (folder / (exe.name + ".stderr")).read_bytes() or (
        source is not None and path.read_bytes() != source
    ):
        raise ValueError("native stderr or changed NGF file")
    report = (folder / ("nec.stdout" if original else "case.out")).read_text("ascii")
    return report, path


def replay(printed, build, control, output):
    preflight()
    programs = (*binaries(printed, control), (build / "nec2dx").resolve())
    actual = {e.name: digest(e) for e in programs}
    manifest = json.loads((build / "build.json").read_text())
    if tuple(actual) != PROGRAMS or actual["nec2dx"] != manifest["executables"]["nec2dx"]["sha256"]:
        raise driver.Guarded("unverified programs")
    output.mkdir(parents=True)
    (output / "programs.json").write_text(json.dumps(actual, indent=2) + "\n")
    evidence = []
    for exe in programs:
        base = output / exe.name
        text, path = invoke(exe, base / "writer", WRITER)
        read(text, "writer")
        blob = path.read_bytes()
        for name in CASES:
            saved, _ = invoke(exe, base / name, deck(name), blob)
            direct, _ = invoke(exe, base / (name + "_direct"), deck(name, True))
            evidence.append(
                dict(
                    program=exe.name,
                    case=name,
                    **compare(name, saved, direct),
                    input_sha256=sha(deck(name)),
                    direct_sha256=sha(deck(name, True)),
                    file_sha256=sha(blob),
                    listing_sha256=listing_hash(saved),
                    direct_listing_sha256=listing_hash(direct),
                )
            )
    path = output / EVIDENCE.name
    write_tsv(path, evidence)
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("printed", "build", "control", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = replay(args.printed, args.build, args.control, args.output)
    if args.check and path.read_bytes() != EVIDENCE.read_bytes():
        raise SystemExit(f"{path} differs from recorded patch results")
    print(path)
