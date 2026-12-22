"""Replay six synthetic GF continuations per profile using only native factor files."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from compatibility.acceptance import compare
from compatibility.fortran.build import sha
from antsolve.compat import read_green, simulate
from tests import test_green_jobs as jobs
from tests.test_kernels_variants import builds
from tests.test_ngf_interop import _run


def cases():
    writer = jobs.STRAIGHT + b"WG\nEN\n"
    reader = jobs.RESTART + b"GE\n" + jobs.NEAR
    prior = jobs.STRAIGHT + jobs.SHORT_KH + jobs.CENTER + b"XQ\nEN\n"
    yield "fresh", writer, reader
    yield "prior-kh", writer, jobs.splice(prior, reader)
    for name, ground in (("perfect", b"GN  1\n"), ("finite", jobs.FINITE)):
        writer = jobs.MONOPOLE + ground + b"WG\nEN\n"
        yield name + "-image", writer, jobs.RESTART + b"GE  1\n" + jobs.DRIVE
        yield name + "-open", writer, jobs.RESTART + b"GE\n" + jobs.DRIVE


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build"))
    parser.add_argument("--runs", type=Path, default=Path(".build/recovered-run"))
    args = parser.parse_args()
    tests = tuple(cases())
    digest = sha(b"".join(writer + reader for _, writer, reader in tests))
    if digest != "c4f3093d8b3a30d3e2daae8378c990a4d665477c0da9dfab8ce762f2ee29a9eb":
        raise ValueError("unreviewed GF continuation controls")
    print("dialect", "case", "fields", "different", sep="\t")
    for dialect, engine in (("fixed-bz", "nec"), ("free", "nec2dx")):
        folder, _ = builds(args.build, args.runs, engine)
        executable = folder / engine
        for name, writer, reader in tests:
            with TemporaryDirectory() as work:
                _, raw = _run(Path(work) / "writer", executable, writer, dialect)
                saved = read_green(raw, dialect=dialect)
                reference, _ = _run(Path(work) / "reader", executable, reader, dialect, saved=raw)
                run = simulate(reader, green=saved, dialect=dialect)
                result = compare(reference, run.listing, deck=reader, candidate_files=run.artifacts)
                if not result.passed:
                    raise AssertionError(f"{dialect}/{name}: {result.note}")
                print(dialect, name, result.printed_fields, result.different_fields, sep="\t")


if __name__ == "__main__":
    main()
