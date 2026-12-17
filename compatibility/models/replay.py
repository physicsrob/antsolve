"""Replay only reviewed, hash-pinned public cases on archived builds."""

import argparse
import csv
import json
import re
import shutil
import subprocess
from pathlib import Path

from compatibility.fortran.driver import CONTROL, DX, FIXED, FREE, INPUT, Ground, invoke, verify_grid
from experiments.check_reports import ports

from .acquire import originals
from .corpus import HERE, records, sha, sun4, table
from .observations import NX, compare, numeric_body, shape

RUN = "name variant status input_sha256 segments_patches rp_tables ne_tables nh_tables ports body_sha256"
CHECK = "id variant observed imag error status"
SOIL = Ground(4.0, 0.001, 10.0)


def _write(path, columns, rows):
    with path.open("w", newline="", encoding="ascii") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def _checked(data, expected):
    if sha(data) != expected:
        raise ValueError(f"expected SHA-256 {expected}")
    return data


def _free(deck):
    if any(len(line) > 79 for line in deck.splitlines()):
        raise ValueError("unsafe NEC2D record length")
    for line in deck.splitlines():
        if line[:2] not in (b"CE", b"CM"):
            if any(len(token) >= 20 for token in line[2:].replace(b",", b" ").split()):
                raise ValueError("unsafe NEC2D token length")
    return deck


def _run(build, profile, dest, deck, *, grid=False, ngf=None):
    dest.mkdir(parents=True, exist_ok=False)
    (dest / "case.nec").write_bytes(deck)
    if grid:
        invoke(build / profile.generator, SOIL.stdin(profile), dest)
        verify_grid((dest / profile.table).read_bytes(), profile, SOIL)
    if ngf is not None:
        shutil.copyfile(ngf, dest / "fort.20")
    invoke(build / profile.solver, INPUT, dest)
    report = (dest / "case.out").read_text("ascii")
    if grid and "SOMMERFELD SOLUTION" not in report:
        raise ValueError("missing Sommerfeld solution")
    return report


def _summary(name, style, data, report, jobs):
    feeds = "|".join(f"{t}/{s}/{z.real}/{z.imag}" for t, s, z in ports(report))
    status = "nonfinite" if re.search(r"\b(?:nan|inf|infinity)\b", report, re.I) else "complete"
    return (
        name,
        style,
        status,
        sha(data),
        shape(report, jobs),
        report.count("RADIATION PATTERNS"),
        report.count("NEAR ELECTRIC FIELDS"),
        report.count("NEAR MAGNETIC FIELDS"),
        feeds,
        numeric_body(report),
    )


def _split(build, out, name, free, summaries):
    """Diagnostic only. Each process gets an EN and its own empty directory."""
    reports = []
    decks = free.split(b"NX\n")
    ngf = None
    for n, piece in enumerate(decks, 1):
        if n < len(decks):
            piece += b"EN\n"
        data = sun4(piece)
        part = f"{name}-{n}"
        dest = out / "split" / part
        report = _run(build, FIXED, dest, data, grid=b"\nGN 2 " in piece, ngf=ngf)
        summaries.append(_summary(part, "split", data, report, 1))
        if b"\nWG\n" in piece:
            ngf = dest / "fort.20"
        reports.append(report)
    return reports


def replay(build, out, cache=None):
    build = build.resolve()
    manifest = json.loads((build / "build.json").read_bytes())
    engines = []
    for profile in (FREE, DX, FIXED, CONTROL):
        for binary in (profile.solver, profile.generator):
            if any(row[0] == binary for row in engines):
                continue
            digest = manifest["executables"][binary]["sha256"]
            _checked((build / binary).read_bytes(), digest)
            engines.append((binary, digest, manifest["compiler"]))
    raw = originals(cache) if cache is not None else {}
    out.mkdir(parents=True, exist_ok=False)
    _write(out / "engines.tsv", "binary sha256 compiler", engines)
    shutil.copyfile(build / "build.json", out / "build.json")
    runs, checks = [], []
    published = table("published.tsv")
    for row in table("cases.tsv"):
        name = row["name"]
        jobs = int(row["jobs"])
        free = _checked((HERE / "free" / f"{name}.nec").read_bytes(), row["free_sha256"])
        fixed = _checked(sun4(free), row["sun4_sha256"])
        codes = {r[0] for r in records(free)}
        if codes != set(row["cards"].split()):
            raise ValueError(f"changed card inventory for {name}")
        variants = [("free", FREE, _free(free)), ("dx", DX, free), ("sun4", FIXED, fixed)]
        if codes.intersection({"TL", "NT"}):
            variants.append(("control", CONTROL, fixed))
        if raw and row["original_sha256"]:
            data = _free(raw[name + ".nec"])
            variants.extend([("original", FREE, data), ("dx-raw", DX, data)])
        reports = {}
        for style, profile, data in variants:
            if profile == FIXED and codes.intersection({"TL", "NT"}):
                runs.append((name, style, "guarded-network", sha(data), *["-"] * 6))
                continue
            dest = out / style / name
            try:
                report = _run(build, profile, dest, data, grid="WG" in codes)
            except subprocess.CalledProcessError:
                if not (
                    profile == FIXED
                    and "NX" in codes
                    and (dest / "nec81.stderr").exists()
                    and b"Cannot change STATUS parameter" in (dest / "nec81.stderr").read_bytes()
                    and NX.search((dest / "case.out").read_text("ascii"))
                ):
                    raise
                runs.append((name, style, "nx-reopen", sha(data), *["-"] * 6))
                continue
            runs.append(_summary(name, style, data, report, jobs))
            reports[style] = NX.split(report)
            partner = {"original": "free", "dx-raw": "dx"}.get(style)
            if partner and numeric_body(report) != numeric_body(reports[partner][0]):
                raise ValueError(f"raw and reserialized listings diverged for {name}")
        if "NX" in codes:
            reports["split"] = _split(build, out, name, free, runs)
        for item in published:
            if item["name"] == name:
                for style, parts in reports.items():
                    checks.append((item["id"], style, *compare(parts[int(item["job"]) - 1], item)))
    _write(out / "runs.tsv", RUN, runs)
    _write(out / "comparisons.tsv", CHECK, checks)
    print(f"Recorded {len(runs)} run decisions and {len(checks)} comparisons")
    print(
        f"{sum(r[2] != 'complete' for r in runs)} guarded, failed or nonfinite runs, "
        f"{sum(c[-1] != 'within' for c in checks)} checkpoints for review"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True, help="trusted reference build with build.json")
    parser.add_argument("--output", type=Path, required=True, help="new directory for run artifacts")
    parser.add_argument("--cache", type=Path, help="also audit original decks against verified sources")
    args = parser.parse_args()
    replay(args.build, args.output, args.cache)


if __name__ == "__main__":
    main()
