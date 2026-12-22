"""Exercise the package API against authenticated WG and GF programs."""

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
import sys

from compatibility import frozen, ngf, patch_join
from compatibility.acceptance.compare import compare
from compatibility.fortran.build import sha
from compatibility.fortran.pilot import listing_hash
from compatibility.frozen.replay import observe
from compatibility.ngf.replay import solution
from antsolve.compat import read_green, simulate
from antsolve.ngf import filename
from tests.test_ngf_interop import preflight

PROFILES = (("fixed", "nec", "fixed-bz"), ("free", "nec2dx", "free"))


@dataclass(frozen=True)
class Pair:
    group: str
    name: str
    writer: bytes
    reader: bytes
    original: str
    continuation: str
    saved: bytes


def _capture(folder, engine, data, name):
    if (
        (folder / "case.nec").read_bytes() != data
        or (folder / f"{engine}.stderr").read_bytes()
        or (folder / f"{engine}.status").read_text("ascii").strip() != "0"
    ):
        raise ValueError(f"wrong input or failed invocation at {folder}")
    path = "nec.stdout" if engine == "nec" else "case.out"
    return (folder / path).read_text("ascii"), (folder / name).read_bytes()


def _pairs(study, interop, profile, engine, dialect):
    def pair(group, name, origin, target, writer, reader):
        original, raw = _capture(origin, engine, writer, filename(dialect))
        continuation, saved = _capture(target, engine, reader, filename(dialect))
        if raw != saved:
            raise ValueError("reader did not retain the writer file")
        return Pair(group, name, writer, reader, original, continuation, raw)

    probes, _ = preflight(profile, study)
    for name, writer, reader, _ in probes:
        base = interop / profile / name
        yield pair("interop", name, base / "writer", base / "native", writer, reader)
    for group, catalog in (("ngf", ngf), ("frozen", frozen), ("patch_join", patch_join)):
        base = study / group / engine
        with catalog.EVIDENCE.open(encoding="ascii") as stream:
            cases = list(csv.DictReader(stream, delimiter="\t"))
        for pin in cases:
            if pin["program"] != engine or pin["file_sha256"] == "-":
                continue
            name = pin["case"]
            if catalog is ngf:
                prefix = name.split("_")[0]
                source, target, writer = (
                    base / prefix,
                    base / name / "probe",
                    ngf.write_deck(prefix),
                )
            elif catalog is frozen:
                loaded, *_ = frozen.CASES[name]
                source = base / ("loaded" if loaded else "plain")
                target, writer = base / name, frozen.writer(loaded)
            else:
                source, target, writer = base / "writer", base / name, patch_join.WRITER
            job = pair(group, name, source, target, writer, catalog.deck(name))
            if sha(job.saved) != pin["file_sha256"] or sha(job.reader) != pin["input_sha256"]:
                raise ValueError(f"archived input changed at {target}")
            if catalog is ngf:
                match = solution(job.continuation, name, True)[1] == pin["decoded_sha256"]
            elif catalog is frozen:
                match = (
                    observe(job.continuation, name, True)["tables_sha256"] == pin["tables_sha256"]
                )
            else:
                match = listing_hash(job.continuation) == pin["listing_sha256"]
            if not match:
                raise ValueError(f"archived listing changed at {target}")
            yield job


def measure(study, interop):
    for profile, engine, dialect in PROFILES:
        for job in _pairs(study, interop, profile, engine, dialect):
            output = simulate(job.writer, dialect=dialect)
            raw = output.artifacts[filename(dialect)]
            produced = compare(
                job.original,
                output.listing,
                deck=job.writer,
                reference_files={filename(dialect): job.saved},
                candidate_files=output.artifacts,
            )
            values = {}
            for source, content in (("native", job.saved), ("roundtrip", raw)):
                run = simulate(job.reader, dialect=dialect, green=read_green(content))
                result = compare(
                    job.continuation,
                    run.listing,
                    deck=job.reader,
                    reference_files={},
                    candidate_files=run.artifacts,
                )
                values[source] = result
            for part, score in (("writer", produced), *values.items()):
                if not score.passed:
                    raise AssertionError(f"{profile} {job.group}/{job.name} {part}: {score.note}")
            yield dict(
                profile=profile,
                group=job.group,
                case=job.name,
                native_file_sha256=sha(job.saved),
                bytes=len(raw),
                storage=output.saves[0].file.case,
                added=run.results[0].added_unknowns,
                writer_fields=produced.printed_fields,
                reader_fields=values["native"].printed_fields,
                native_differences=values["native"].different_fields,
                roundtrip_differences=values["roundtrip"].different_fields,
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--interop", type=Path, required=True)
    args = parser.parse_args()
    rows = list(measure(args.study, args.interop))
    if len(rows) != 67:
        raise AssertionError(f"expected 67 WG/GF pairs, got {len(rows)}")
    writer = csv.DictWriter(
        sys.stdout, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
