"""Extract the pinned 1981 listing and compile research builds in a fresh directory."""

import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

from compatibility.fortran import build as tools
from . import HERE, LISTING, PDF, SOURCES
from . import host, scan

# Byte sizes under the equal-width GNU profile. In particular, the two tangent
# arrays overlay connectivity data in /DATA/. These checks supplement the flags.
BLOCKS = {
    "cmb": 64000,
    "data": 26488,
    "dataj": 248,
    "crnt": 28800,
    "ggrid": 17248,
    "scratm": 9600,
    "save": 5368,
    "netcx": 2248,
    "vsorc": 2184,
    "zload": 4816,
}
TARGETS = ("nec", "nec-gnu", "nec-in-core", "somnec", "somnec-gnu")
FILENAME = "nec2prt2.pdf"
HOST_FLAGS = tools.FLAGS + tools.DOUBLE + ["-fdefault-integer-8"]


def storage(program):
    expected = {"ggrid": BLOCKS["ggrid"]} if program.name.startswith("somnec") else BLOCKS.copy()
    if program.name == "nec-in-core":
        expected["cmb"] = 90000 * 16
    symbols = tools.output("nm", "--defined-only", "-S", "--radix=d", program)
    observed = {
        name: int(n)
        for n, name in re.findall(r"(?m)^\d+ +(\d+) +[BbDd] +(\w+)_$", symbols)
        if name in expected
    }
    if observed != expected:
        raise ValueError(f"unexpected COMMON sizes for {program.name} {observed}")
    return observed


def compiler_path(compiled, fc, noble, cache, directory, fetch):
    if compiled:
        record = json.loads((compiled / "build.json").read_text())
        local = compiled / "toolchain/usr/bin/x86_64-linux-gnu-gfortran-13"
        compiler = local if local.exists() else shutil.which("gfortran")
        if not compiler or tools.digest(Path(compiler)) != record["compiler_sha256"]:
            raise ValueError("cannot reuse the compiler from this native build")
        extra = record["executables"]["nec2dx"]["flags"]
        prefix = tools.FLAGS + tools.DOUBLE
        if extra[: len(prefix)] != prefix or any(
            not flag.startswith("-B") for flag in extra[len(prefix) :]
        ):
            raise ValueError("unexpected flags in native manifest")
        return Path(compiler).resolve(), extra[len(prefix) :]
    if noble:
        return tools.noble_compiler(cache, directory / "toolchain", fetch)
    program = shutil.which(fc or "gfortran")
    if not program:
        raise FileNotFoundError("provide a GNU Fortran compiler or use --build or --noble")
    return Path(program).resolve(), []


def build(directory, cache, pdf=None, fetch=False, fc=None, noble=False, compiled=None):
    directory = directory.resolve()
    directory.mkdir(parents=True)
    if pdf is None:
        pdf = cache / FILENAME
        tools.obtain(pdf, tools.FUNET + FILENAME, PDF, fetch)
    compiler, extra = compiler_path(compiled, fc, noble, cache, directory, fetch)
    source = scan.extract(pdf, directory / "transcription")
    flags = HOST_FLAGS + extra
    record = {
        "pdf_url": tools.FUNET + FILENAME,
        "pdf_sha256": PDF,
        "listing_sha256": LISTING,
        "source_sha256": SOURCES,
        "calibration_sha256": {
            file: tools.digest(HERE / file) for file in ("pages.tsv", "font.tsv", "corrections.tsv")
        },
        "compiler": tools.output(compiler, "--version").splitlines()[0],
        "compiler_sha256": tools.digest(compiler),
        "flags": flags,
        "executables": {},
    }
    for name, data in host.generate(source):
        filename = name + ".f"
        (directory / filename).write_bytes(data)
        log = directory / (name + ".log")
        with log.open("wb") as f:
            proc = subprocess.run(
                [compiler, *flags, filename, "-o", name],
                cwd=directory,
                stdout=f,
                stderr=subprocess.STDOUT,
                timeout=180,
                env={**os.environ, "LC_ALL": "C"},
            )
        if proc.returncode:
            raise RuntimeError(f"GNU Fortran failed. See {log}")
        path = directory / name
        logtext = log.read_text(encoding="ascii", errors="replace")
        record["executables"][name] = {
            "source_sha256": tools.sha(data),
            "sha256": tools.digest(path),
            "common_bytes": storage(path),
            "log_sha256": tools.digest(log),
            "rank_warnings": logtext.count("Warning: Rank mismatch"),
            "warnings": logtext.count("Warning:"),
        }
    if sorted(record["executables"]) != sorted(TARGETS):
        raise ValueError("incomplete build")
    (directory / "build.json").write_text(
        json.dumps(record, sort_keys=True, indent=2) + "\n", encoding="ascii"
    )
    return record


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path(".build/printed"))
    p.add_argument("--cache", type=Path, default=Path(".build/acquisition"))
    p.add_argument("--pdf", type=Path, help="path to the pinned Part II scan, if outside the cache")
    p.add_argument("--fetch", action="store_true", help="download missing pinned files")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--fc", help="GNU Fortran compiler name or path")
    group.add_argument(
        "--noble", action="store_true", help="extract pinned Ubuntu 24.04 compiler packages"
    )
    group.add_argument("--build", type=Path, help="reuse the compiler from a trusted native build")
    p.add_argument(
        "--check", action="store_true", help="compare the complete manifest with this host's record"
    )
    args = p.parse_args()
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ.setdefault(key, "1")
    record = build(args.output, args.cache, args.pdf, args.fetch, args.fc, args.noble, args.build)
    if args.check and record != json.loads((HERE / "build.json").read_text()):
        raise ValueError("build differs from the recorded compiler or executables")
    for name, x in record["executables"].items():
        print(f"{name}   {x['sha256']}   {x['warnings']} warnings")


if __name__ == "__main__":
    main()
