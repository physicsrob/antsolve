"""Replay the pinned compatibility experiments offline in a fresh directory.

This command compares exact evidence on the recorded host. See reproduce.md
for selective runs on other platforms or with a different Fortran compiler.
"""

import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

from .consumer import FILENAME, WHEEL_SHA256
from .lwa import DIST, DIGEST
from .scorecard import ARCHIVE, audit

HERE = Path(__file__).resolve().parent


def identical(actual, expected):
    a, b = actual.read_bytes(), expected.read_bytes()
    if a != b:
        x, y = a.splitlines(keepends=True), b.splitlines(keepends=True)
        line = next((n for n, (u, v) in enumerate(zip(x, y), 1) if u != v), min(len(x), len(y)) + 1)
        raise ValueError(f"{actual} differs from {expected} at line {line}, inspect both files")


def replay(args):
    build, output = args.build, args.output
    science = args.science_python
    identical(build / "build.json", HERE / "fortran/build.json")
    for filename, digest in ((FILENAME, WHEEL_SHA256), (DIST, DIGEST)):
        if sha256((args.readers / filename).read_bytes()).hexdigest() != digest:
            raise ValueError(f"unexpected reader download {filename}")
    output.mkdir(parents=True, exist_ok=False)
    env = dict(
        os.environ,
        MKL_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONHASHSEED="0",
        PYTHONDONTWRITEBYTECODE="1",
        MPLCONFIGDIR=str((output / "mpl").resolve()),
    )

    def run(module, *options, python=sys.executable, save=None):
        command = [str(python), "-m", "compatibility." + module, *map(str, options)]
        print("+", " ".join(command), flush=True)
        if save is None:
            subprocess.run(command, check=True, env=env)
        else:
            with save.open("xb") as stream:
                subprocess.run(command, check=True, env=env, stdout=stream)

    models, lineage = output / "models", output / "lineage"
    run("models.acquire", "--cache", args.cache)
    run("fortran.archived", "--build", build, "--output", output / "pilot", "--check")
    run("models.replay", "--build", build, "--output", models, "--cache", args.cache)
    for name in ("engines.tsv", "runs.tsv", "comparisons.tsv"):
        identical(models / name, HERE / "models/evidence" / name)
    run("lineage.replay", "--build", build, "--output", lineage, "--check")
    run("lineage.scan", args.cache / "original.pdf")
    printed, guide = output / "printed", output / "printed-guide"
    control = lineage / "build/nec2dx-bz/nec2dx-bz"
    run(
        "printed.build",
        "--build",
        build,
        "--pdf",
        args.part_ii,
        "--output",
        printed,
        "--check",
        python=science,
    )
    run("printed.replay", "--printed", printed, "--output", guide, "--check")
    reports = ("--guide", guide, "--lineage", lineage)
    run("paper_tables.compare", *reports, "--output", output / "paper-tables", "--check")
    run(
        "paper_tables.diagnose",
        *reports,
        "--printed",
        printed,
        "--build",
        build,
        "--output",
        output / "table-controls",
        "--check",
    )
    pair = ("--printed", printed, "--control", control)
    for suite in ("historical", "surfaces", "patch_join", "frozen"):
        run(suite + ".replay", *pair, "--build", build, "--output", output / suite, "--check")
    for suite in ("changes", "lifetimes", "ngf", "joins", "diagnostics"):
        run(suite + ".replay", *pair, "--output", output / suite, "--check")
    run("grammar.printed", *pair, "--output", output / "printed-grammar", "--check")
    run(
        "joins.ground",
        "--printed",
        printed,
        "--build",
        build,
        "--output",
        output / "ground-edges",
        "--check",
    )
    run("diagnostics", "--printed", printed, "--output", output / "diagnostic-audit", "--check")
    sources = ("--sources", args.xnec_sources) if args.xnec_sources else ()
    run("impedance.replay", *pair, *sources, "--output", output / "impedance", "--check")
    run(
        "printed_candidate.replay",
        "--build",
        build,
        "--study",
        output,
        "--output",
        output / "printed-candidate",
        "--check",
    )
    if args.ground_sources:
        run(
            "ground_reference.replay",
            "--build",
            build,
            "--cache",
            args.ground_sources,
            "--pilot",
            output / "pilot",
            "--output",
            output / "ground-reference",
            "--check",
            python=science,
        )
    run(
        "limits.replay",
        "--printed",
        printed,
        "--build",
        build,
        "--output",
        output / "limits",
        "--check",
    )
    run("intermediates.replay", "--build", build, "--output", output / "intermediates", "--check")
    run(
        "trace_1981.replay",
        "--printed",
        printed,
        "--build",
        build,
        "--output",
        output / "trace-1981",
        "--check",
    )
    run(
        "grammar.replay",
        "--build",
        build,
        "--lineage",
        lineage,
        "--output",
        output / "grammar",
        "--check",
    )
    run("sequences.reference", "--build", build, "--output", output / "sequences", "--check")
    for backend in ("numpy", "torch"):
        run("sequences.check", "--backend", backend)
    run(
        "contracts.probes",
        "--build",
        build,
        "--public",
        models,
        "--out",
        output / "contracts",
        "--check",
    )
    run("smoke.kit", "--build", build)
    run("smoke.fixed", "--printed", printed)

    study, public = output / "study", output / "public"
    run("study", "--build", build, "--out", study)
    run("qualification", study)
    run("public", models, "--out", public)
    for suite in (study, public):
        run("consumer", suite, "--wheel", args.readers / FILENAME, python=science)
        run("lwa", suite, "--dist", args.readers / DIST)
    run(
        "columns",
        "--build",
        build,
        "--lineage",
        lineage,
        "--study",
        study,
        "--out",
        output / "columns",
    )
    run("transport", "--build", build, "--out", output / "transport")
    run("boundaries", "--build", build, "--out", output / "boundary")
    run(
        "frequency.replay",
        "--build",
        build,
        "--paired",
        output,
        "--output",
        output / "frequency",
        "--check",
    )
    run("contracts.audit", "--live", "--paired", output)
    run("contracts.audit", "--live", "--probes")
    run("coverage")
    audit(output)
    run("recount", output, "--check")
    expected = sorted(ARCHIVE.glob("*/*.csv"))
    for file in expected:
        identical(output / file.relative_to(ARCHIVE), file)
    print(f"{len(expected)} paired listing and diagnostic tables reproduced exactly.", flush=True)
    if args.dispatch:
        run("dispatch", output, "--out", output / "dispatch.csv", "--check")

    prior = HERE / "validation/evidence"
    for subdir, module, inputs, files in (
        ("fortran-validation", "native", (build,), ("nec2d.csv", "nec2d.json")),
        ("pynec-validation", "capture", (), ("pynec.csv", "run.json")),
    ):
        destination = output / subdir
        run("validation." + module, *inputs, destination)
        for filename in files:
            identical(destination / filename, prior / filename)
        run("validation.score", destination / files[0], "--json", save=destination / "score.json")
    run("validation.wait_check", python=science, save=output / "wait.json")
    identical(output / "wait.json", prior / "wait.json")
    if args.nec5_pdf:
        run("validation.box_points", args.nec5_pdf, save=output / "box.csv")
        identical(output / "box.csv", prior / "box.csv")
    else:
        print("Optional NEC-5 figure extraction omitted. Supply --nec5-pdf to reproduce it.")
    print(
        "Pinned replay complete. The results include unsupported cases and numerical discrepancies."
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--cache", type=Path, default=Path(".build/model-sources"))
    parser.add_argument("--part-ii", type=Path, default=Path(".build/acquisition/nec2prt2.pdf"))
    parser.add_argument("--ground-sources", type=Path, help="optional pinned Python NEC-81 cache")
    parser.add_argument("--xnec-sources", type=Path, help="optional xnec2c source archives")
    parser.add_argument(
        "--dispatch",
        action="store_true",
        help="include the optional C++ extension and NumPy controls",
    )
    parser.add_argument("--readers", type=Path, default=Path(".build/readers"))
    parser.add_argument("--science-python", default=sys.executable)
    parser.add_argument("--nec5-pdf", type=Path, help="optional local 2019 validation manual")
    parser.add_argument("--output", type=Path, required=True, help="new directory")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("choose a fresh output directory to preserve prior runs")
    replay(args)


if __name__ == "__main__":
    main()
