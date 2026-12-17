"""Run the historical listing and restored NEC2DX on the same fixed-column wires."""

import argparse
import csv
import json
import re
import struct
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from compatibility.fortran import driver, pilot
from compatibility.fortran.build import digest, sha
from compatibility.lineage.cards import fixed_records
from compatibility.models import corpus, observations
from compatibility.reports import Report, compare_reports, read_report

HERE = Path(__file__).resolve().parent
PILOT_SHA = "e8bbe17f296a35bcd394fc1e6fb3cdced4b47a4e6695b1f8465cd7b03edb5b56"
MODELS_SHA = "e26361257654d28b17cd02971581cb1a318eca57e1dcf2ea502e69c56ab3b2c0"
UNITS = range(11, 15)
STORAGE = re.compile(
    r"(?m)^ MATRIX FILE STORAGE -  NO\. BLOCKS= +(\d+) COLUMNS PER BLOCK= +(\d+)"
    r" COLUMNS IN LAST BLOCK= +(\d+)\n\n\n"
)


def fixtures():
    """Keep the pilot's I3 bytes and verify lossless I3 versions of 15 public files."""
    table = pilot.HERE / "results.tsv"
    if digest(table) != PILOT_SHA:
        raise ValueError("pilot inventory changed")
    with table.open(encoding="ascii", newline="") as f:
        pins = {
            (r["group"], r["case"]): r["original_sha256"]
            for r in csv.DictReader(f, delimiter="\t")
            if r["profile"] == "nec81"
        }
    for group, case, deck, _ in pilot.fixtures(driver.I3):
        if pins.pop((group, case)) != sha(deck):
            raise ValueError(f"unreviewed input {group}/{case}")
        yield group, case, deck
    if pins:
        raise ValueError("missing pilot cases")
    if digest(corpus.HERE / "cases.tsv") != MODELS_SHA:
        raise ValueError("public corpus inventory changed")
    names = {f"udel-wire{i:02}" for i in range(1, 11)}
    names.update("funet-" + s for s in ("monopole", "rhombic", "delta", "yagi", "w1jr"))
    for row in corpus.table("cases.tsv"):
        name = row["name"]
        if name not in names:
            continue
        names.remove(name)
        data = (corpus.HERE / "free" / (name + ".nec")).read_bytes()
        if sha(data) != row["free_sha256"]:
            raise ValueError(f"public deck changed: {name}")
        deck = re.sub(rb"(?m)^(GW|GE) ", rb"\1", corpus.sun4(data))
        if corpus.fingerprint(fixed_records(deck)) != row["records_sha256"]:
            raise ValueError(f"I3 serialization changed public records: {name}")
        yield "public", name, deck
    if names:
        raise ValueError("missing public examples")


def inspect(deck):
    """Check the subset of historical limits needed by these pinned wire-only decks."""
    records = []
    for line in deck.decode("ascii").splitlines():
        if line[:2] in {"CM", "CE"}:
            continue
        card, i, f = driver._fields(line, driver.I3)
        # Check BZ explicitly because driver.prepare decodes as blank-null.
        widths = [3, 5] if len(i) == 2 else [3, 5, 5, 5]
        off = 2
        for width in widths + [10] * len(f):
            part = line[off : off + width].ljust(width).lstrip()
            # Padding to the right of a decimal fraction only adds zeroes.
            if width == 10 and part and "." in part and not re.search("[EeDd]", part):
                part = part.rstrip()
            if " " in part or (part and width == 10 and "." not in part):
                raise driver.Guarded("ambiguous BZ field")
            off += width
        records.append((card, i))
    segments = sum(i[1] for card, i in records if card == "GW")
    ports = {
        tuple(i[start : start + 2])
        for card, i in records
        if card in {"NT", "TL"}
        for start in (0, 2)
    }
    feeds = [tuple(i[1:3]) for card, i in records if card == "EX"]
    if len(feeds) > 10 or len(ports.union(feeds)) > 30:
        raise driver.Guarded("network source or terminal limit")
    # Use only applied-voltage sources with impedance normalization off.
    # IAX and IAVP are allowed, INOR=0 on every RP. Thus 3,660 samples
    # can stream without storing them in the 1,200-element GAIN buffer.
    if any(
        (card == "EX" and (i[0] or i[3]))
        or (card == "RP" and (i[0] or i[3] not in (0, 1000, 1001)))
        or card in {"PT", "NX"}
        for card, i in records
    ):
        raise driver.Guarded("outside unnormalized single-job wire subset")
    if not 1 <= segments <= 300:
        raise driver.Guarded(f"{segments} segments outside 1..300")
    original, ground = driver.prepare(deck, driver.I3)
    if original != deck:
        raise ValueError("input bytes changed")
    return segments, ground


def somnec_input(soil):
    values = (soil.eps, soil.sigma, soil.mhz)
    fields = [str(v) for v in values]
    if any(len(f) > 10 or not re.fullmatch(r"\d+\.\d+", f) for f in fields):
        raise ValueError("soil fields do not fit 3E10.3")
    return ("".join(f.rjust(10) for f in fields) + "    0\n").encode("ascii")


def grid_payload(blob, soil, printed):
    """Verify each native grid, then compare all floating-point bytes."""
    if printed:
        marker = struct.pack("=i", 17248)
        if len(blob) != 17256 or blob[:4] != marker or blob[-4:] != marker:
            raise ValueError("unexpected 1981 grid framing")
        dims = struct.unpack("=6q", blob[-52:-4])
        if dims != (11, 17, 9, 10, 5, 8):
            raise ValueError("unexpected 1981 grid dimensions")
        # Reframe only a copy for the shared soil and finite-value checks.
        marker = struct.pack("=i", 17224)
        blob = marker + blob[4:-52] + struct.pack("=6i", *dims) + marker
    driver.verify_grid(blob, driver.DX, soil)
    return blob[4:-28]


def blocks(n):
    """FBLOCK, no symmetry and no input matrix. CMB holds 4,000 complex values."""
    if n * n <= 4000:
        return ()
    width = 4000 // (2 * n)
    count = (n - 1) // width + 1
    return count, width, n - (count - 1) * width


def check_storage(folder, report, n, expected):
    """No skipped or short Fortran records, even for a partial last block."""
    matches = [tuple(map(int, m)) for m in STORAGE.findall(report)]
    if matches != ([expected] if expected else []):
        raise ValueError(f"unexpected block plan {matches} for {n} equations")
    for unit in UNITS:
        file = folder / f"fort.{unit}"
        if not expected:
            if file.exists():
                raise ValueError("unexpected matrix file")
            continue
        count, width, _ = expected
        marker = struct.pack("=i", 16 * n * width)
        size = 16 * n * width + 8
        data = file.read_bytes()
        if len(data) != count * size or any(
            data[j : j + 4] != marker or data[j + size - 4 : j + size] != marker
            for j in range(0, len(data), size)
        ):
            raise ValueError(f"incomplete matrix records in {file.name}")


@dataclass(frozen=True)
class Listing:
    decoded: Report
    text: str
    grid: bytes | None


def run(folder, exe, deck, soil, n, generator):
    folder.mkdir(parents=True)
    (folder / "case.nec").write_bytes(deck)
    printed = exe.name != "nec2dx-bz"
    grid = None
    if soil:
        inp = somnec_input(soil) if printed else soil.stdin(driver.DX)
        driver.invoke(generator, inp, folder)
        table = folder / ("fort.21" if printed else driver.DX.table)
        grid = grid_payload(table.read_bytes(), soil, printed)
    driver.invoke(exe, deck if printed else driver.INPUT, folder)
    text = (folder / (exe.name + ".stdout" if printed else "case.out")).read_text(encoding="ascii")
    if observations.shape(text, 1) != f"{n}/0" or (soil and "SOMMERFELD SOLUTION" not in text):
        raise ValueError("unexpected geometry, ground or termination")
    check_storage(folder, text, n, blocks(n) if exe.name == "nec" else ())
    decoded = read_report(text)
    if [r[2] for r in decoded.controls] != [
        line[:2]
        for line in deck.decode("ascii").splitlines()
        if line[:2] not in {"CM", "CE", "GW", "GE"}
    ]:
        raise ValueError("unexpected control echo sequence")
    counts = [len(t.rows) for t in decoded.tables if t.kind == "current"]
    if not counts or any(k != n for k in counts):
        raise ValueError("missing current distribution")
    if any(t.kind == "RP" for t in decoded.tables) != (b"\nRP" in deck):
        raise ValueError("missing or unexpected radiation pattern")
    return Listing(decoded, text, grid)


def compare(left, right):
    # Table identities, labels, shapes, drive and observations must match.
    # Keep prose and disk diagnostics separate from this comparison.
    if left.grid != right.grid:
        raise ValueError("ground grid floating-point bytes differ")
    return compare_reports(replace(left.decoded, layout=()), replace(right.decoded, layout=()))


def body(text):
    """Retain fields and interior spacing after documented host differences."""
    _, sep, tail = text.partition("- - - STRUCTURE SPECIFICATION - - -")
    if not sep:
        raise ValueError("missing geometry section")
    lines = STORAGE.sub("", tail).splitlines()
    return "\n".join(
        line.rstrip()
        for line in lines
        if not line.lstrip().startswith(
            ("FILL=", "RUN TIME =", "CP TIME TAKEN FOR FACTORIZATION =")
        )
    )


def radiation(left, right):
    """Attribute discrepancies including exact -999.99 sentinel transitions."""
    rp = np.zeros(12, dtype=int)
    directions = floors = 0
    largest = None
    for x, y in zip(left.tables, right.tables, strict=True):
        if x.kind != "RP":
            continue
        directions += len(x.rows)
        a, b = np.asarray(x.rows), np.asarray(y.rows)
        rp += np.count_nonzero(a != b, axis=0)
        u, v = a[:, 2:4], b[:, 2:4]
        mask = u != v
        floors += np.count_nonzero((u == -999.99) != (v == -999.99))
        if mask.any():
            value = np.maximum(u, v)[mask].max()
            largest = value if largest is None else max(largest, value)
    return dict(
        directions=directions,
        total_gain_diffs=rp[4],
        first_gain_diffs=rp[2],
        second_gain_diffs=rp[3],
        floor_changes=floors,
        strongest_changed_gain_dBi="-" if largest is None else f"{largest:.2f}",
        polarization_diffs=rp[5:8].sum(),
        theta_mag_diffs=rp[8],
        theta_phase_diffs=rp[9],
        phi_diffs=rp[10:].sum(),
    )


def result(folder, group, name, deck, programs):
    row = dict(group=group, case=name, input_sha256=sha(deck))
    try:
        n, soil = inspect(deck)
    except driver.Guarded as e:
        return dict(row, path="guarded", reason=str(e))
    plan = blocks(n)
    row.update(
        path="disk" if plan else "memory",
        segments=n,
        blocks=" ".join(map(str, plan)) if plan else "-",
    )
    paper = run(folder / "printed", programs["nec"], deck, soil, n, programs["somnec"])
    dx = run(folder / "control", programs["nec2dx-bz"], deck, soil, n, programs["somnec2d"])
    errs = compare(paper, dx)
    feeds = [r for t in paper.decoded.tables if t.kind == "feed" for r in t.rows]
    row.update(
        grid_sha256=sha(paper.grid) if soil else "-",
        feeds=len(feeds),
        Z_ohm=" | ".join(f"{r[6]} {r[7]}" for r in feeds),
        current_rows=sum(len(t.rows) for t in paper.decoded.tables if t.kind == "current"),
        fields=errs["printed_fields"],
        differences=errs["different_fields"],
        body_equal=int(body(paper.text) == body(dx.text)),
        printed_sha256=pilot.listing_hash(paper.text),
        control_sha256=pilot.listing_hash(dx.text),
        max_Z_error_ohm=f'{errs["max_port_ohm"]:.9g}',
        max_current_rel=f'{errs["current_rel"]:.9g}',
        max_field_rel=f'{errs["RP_field_rel"]:.9g}' if "RP_field_rel" in errs else "-",
    )
    rp = radiation(paper.decoded, dx.decoded)
    row.update(
        rp,
        other_diffs=errs["different_fields"]
        - sum(v for k, v in rp.items() if k.endswith("_diffs")),
    )
    if plan or n == 63:
        big = run(folder / "expanded", programs["nec-in-core"], deck, soil, n, programs["somnec"])
        row.update(
            expanded_vs_printed=compare(big, paper)["different_fields"],
            expanded_vs_control=compare(big, dx)["different_fields"],
            expanded_body_equal=int(body(big.text) == body(dx.text)),
        )
    return row


def binaries(printed, build, control):
    programs = {k: (printed / k).resolve() for k in ("nec", "somnec", "nec-in-core")}
    programs.update({"nec2dx-bz": control.resolve(), "somnec2d": (build / "somnec2d").resolve()})
    historical = json.loads((printed / "build.json").read_text())["executables"]
    reference = json.loads((build / "build.json").read_text())["executables"]
    lineage = json.loads((control.resolve().parents[2] / "evidence" / "build.json").read_text())
    if lineage["parent_build_sha256"] != digest(build / "build.json"):
        raise ValueError("control and ground reference use different parent builds")
    for name, path in programs.items():
        if name == "nec2dx-bz":
            expected = lineage["readers"][name]["binary_sha256"]
        else:
            manifest = reference if name == "somnec2d" else historical
            expected = manifest[name]["sha256"]
        if path.name != name or digest(path) != expected:
            raise ValueError(f"unexpected executable {name}")
    return programs


def replay(printed, build, control, output):
    programs = binaries(printed, build, control)
    hashes = {k: digest(v) for k, v in programs.items()}
    output.mkdir(parents=True)
    (output / "programs.json").write_text(json.dumps(hashes, indent=2, sort_keys=True) + "\n")
    rows = []
    for group, case, deck in fixtures():
        try:
            rows.append(result(output / group / case, group, case, deck, programs))
        except Exception as exc:
            raise RuntimeError(f"{group}/{case}") from exc
    dest = output / "results.csv"
    with dest.open("w", encoding="ascii", newline="") as f:
        names = dict.fromkeys(k for r in rows for k in r)
        writer = csv.DictWriter(f, fieldnames=list(names), restval="-", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return dest


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("printed", "build", "control", "output"):
        p.add_argument("--" + arg, type=Path, required=True)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    table = replay(a.printed, a.build, a.control, a.output)
    if a.check and table.read_bytes() != (HERE / "results.csv").read_bytes():
        raise SystemExit("recorded results changed")
    print(table)


if __name__ == "__main__":
    main()
