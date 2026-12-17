"""Separate column-reading effects from differences in serialized numbers.

Compare the same double-precision core through three input paths. A is the
original free file, B the original fixed file on the diagnostic I3 reader,
and C the same fixed numbers delimited for the unmodified free reader.
"""

import argparse
from collections import Counter
import json
from pathlib import Path

from experiments.check_reports import ports
from .cases import cases
from .fortran import driver
from .fortran.build import digest, sha
from .lineage.cards import fixed_records
from .models.corpus import records, fingerprint
from .models.observations import numeric_body
from .study import measure, write_table
from .scorecard import index
from .transport import delimited


def link_build(build, lineage, output):
    """Bind the diagnostic to its exact parent without changing either directory."""
    output.mkdir()
    source = lineage / "evidence/build.json"
    expected = Path(__file__).with_name("lineage") / "evidence/build.json"
    if source.read_bytes() != expected.read_bytes():
        raise ValueError("expected the audited fixed-reader build")
    record = json.loads(source.read_bytes())
    if record["parent_build_sha256"] != digest(build / "build.json"):
        raise ValueError("lineage build has a different parent")
    manifest = json.loads((build / "build.json").read_bytes())
    name = driver.I3.solver
    binaries = {
        name: (lineage / "build" / name / name, record["readers"][name]["binary_sha256"]),
        driver.I3.generator: (
            build / driver.I3.generator,
            manifest["executables"][driver.I3.generator]["sha256"],
        ),
    }
    hashes = {}
    for filename, (file, expected_hash) in binaries.items():
        if digest(file) != expected_hash:
            raise ValueError(f"binary mismatch for {file}")
        (output / filename).symlink_to(file.resolve())
        hashes[filename] = {"sha256": expected_hash}
    local = {"executables": hashes, "lineage_build_sha256": digest(source)}
    (output / "build.json").write_text(json.dumps(local, sort_keys=True, indent=2) + "\n")


def compare_ports(a, b):
    first, second = list(ports(a)), list(ports(b))
    if not first or [r[:2] for r in first] != [r[:2] for r in second]:
        raise ValueError("different port selection")
    return max(abs(x[2] - y[2]) for x, y in zip(first, second, strict=True))


def run(build, lineage, study, output):
    output.mkdir(parents=True, exist_ok=False)
    local = output / "engine"
    link_build(build, lineage, local)
    published = index(study / "comparison.csv")
    for fixed, free in zip(cases("fixed"), cases("free"), strict=True):
        key = (driver.DX.solver, fixed.family, fixed.name)
        expected = published[key]
        if (
            (free.family, free.name) != key[1:]
            or sha(free.data) != expected["original_sha256"]
            or sha(fixed.data) != published[("nec81", *key[1:])]["original_sha256"]
        ):
            raise ValueError(f"changed input for {key}")
        row = measure(local, output, driver.I3, fixed, "torch")
        same = fingerprint(fixed_records(fixed.data)) == fingerprint(records(free.data))
        trial = delimited(fixed.data)
        row.update(
            same_numbers=same,
            free_sha256=sha(free.data),
            respelled_sha256=sha(trial),
            original_free=expected["reference"],
            respelled_free="not_run",
        )
        if row["reference"] == "guarded":
            yield row
            continue
        if (
            row["reference"] != "completed"
            or row["candidate"] == "error"
            or row["identity"] == "different"
        ):
            raise ValueError(f"unexpected fixed-reader result for {key}: {row}")
        fixed_text = (output / driver.I3.solver / fixed.family / fixed.name / "case.out").read_text(
            "ascii"
        )
        if expected["reference"] == "completed":
            folder = study.joinpath(*key)
            if (folder / "case.nec").read_bytes() != free.data or digest(
                folder / "case.out"
            ) != json.loads((folder / "hashes.json").read_bytes())["case.out"]:
                raise ValueError("stale free-field evidence")
            canonical = (folder / "case.out").read_text("ascii")
            row.update(
                original_free_body_equal=numeric_body(fixed_text) == numeric_body(canonical),
                original_free_port_ohm=compare_ports(fixed_text, canonical),
            )
        try:
            control = driver.execute(
                build,
                output / "delimited" / fixed.family / fixed.name,
                driver.DX,
                trial,
                native_capacity=True,
            )
        except driver.Guarded as e:
            row.update(respelled_free="guarded", respelled_reason=str(e))
        else:
            row.update(
                respelled_free="completed",
                respelled_free_body_equal=numeric_body(fixed_text) == numeric_body(control),
                respelled_free_port_ohm=compare_ports(fixed_text, control),
            )
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("build", "lineage", "study", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    rows = list(run(args.build, args.lineage, args.study, args.out))
    write_table(rows, args.out / "comparison.csv")
    for key in (
        "reference",
        "candidate",
        "identity",
        "original_free_body_equal",
        "respelled_free_body_equal",
    ):
        print(key, dict(Counter(r.get(key, "unpaired") for r in rows)))
    if any(r.get("respelled_free_body_equal") is False for r in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
