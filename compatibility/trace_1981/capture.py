"""Observe the recovered wire program without replacing any statements."""

import json
import os
from pathlib import Path
import subprocess

from ..fortran.build import digest, sha
from ..historical import replay as wire
from ..intermediates.capture import AFTER as DX
from ..printed import build, replay

HERE = Path(__file__).resolve().parent
PIN = build.HERE / "build.json"
PROGRAMS = ("nec", "nec-in-core")

# Host line -> WRITE statements. Reuse the DX trace format for units 88..99.
# Record the transposed matrix before leaving the loop over blocks in CMSET,
# excluding unused columns in a partial last block. Each EFLD call can visit
# several paths, once for the direct term and once more for an image.
AFTER = {
    507: DX[625],
    538: DX[663][:1],
    611: DX[739],
    1028: DX[1189],
    1058: DX[1219],
    1397: DX[1575],
    1410: DX[1588],
    1414: (
        "WRITE(86,'(5I6)') IXBLK1,I1,IN2,IT,NROW",
        "WRITE(91,'(2ES26.17E3)') ((CM(IIO,JIO),IIO=1,NROW),",
        "&JIO=1,IT)",
    ),
    1829: DX[2031],
    2594: ("WRITE(87,'(3I6,ES26.17E3)') IP,IJ,0,R",),  # lumped
    2616: ("WRITE(87,'(3I6,ES26.17E3)') IP,IJ,1,R",),  # EKSC
    2619: ("WRITE(87,'(3I6,ES26.17E3)') IP,IJ,2,R",),  # EKSCX
    3317: (  # FACTR, before the solution overwrites the drive.
        "WRITE(84,'(I6)') (IP(KIO),KIO=1,N)",
        "WRITE(85,'(2ES26.17E3)') ((A(IIO,JIO),IIO=1,N),",
        "&JIO=1,N)",
    ),
    5366: ("WRITE(84,'(2I6)') (IP(KIO),IX(KIO),KIO=1,NROW)",),  # LUNSCR
    5855: DX[6430],
    5882: DX[6457],
    6600: DX[7234],
}


def instrument(program, data, *, after=AFTER):
    if (
        program not in PROGRAMS
        or sha(data) != json.loads(PIN.read_bytes())["executables"][program]["source_sha256"]
    ):
        raise ValueError("unexpected hosted source")
    result = []
    for n, record in enumerate(data.splitlines(keepends=True), 1):
        result.append(record)
        for part in after.get(n, ()):
            added = ("     " if part.startswith("&") else "      ") + part
            if len(added) > 72:
                raise ValueError(f"truncated Fortran at {n}")
            result.append((added + "\n").encode("ascii"))
    return b"".join(result)


def compile_trace(printed, parent, output, *, after=AFTER, programs=PROGRAMS):
    if (printed / "build.json").read_bytes() != PIN.read_bytes():
        raise ValueError("expected the pinned 1981 build")
    replay.verify_build(printed)
    info = json.loads(PIN.read_bytes())
    compiler, extra = build.compiler_path(parent, None, False, None, None, False)
    if digest(compiler) != info["compiler_sha256"] or build.HOST_FLAGS + extra != info["flags"]:
        raise ValueError("unexpected compiler or flags")
    manifest = dict(parent_sha256=digest(PIN), insertions_after=sorted(after), executables={})
    output.mkdir(parents=True)
    for name in programs:
        src = name + ".f"
        (output / src).write_bytes(instrument(name, (printed / src).read_bytes(), after=after))
        with (output / (name + ".log")).open("wb") as log:
            subprocess.run(
                [compiler, *info["flags"], src, "-o", name],
                cwd=output,
                env={**os.environ, "LC_ALL": "C"},
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
                timeout=180,
            )
        build.storage(output / name)
        manifest["executables"][name] = dict(
            sha256=digest(output / name), source_sha256=digest(output / src)
        )
    (output / "build.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="ascii")


def observe(base, folder, program, case):
    n, soil = wire.inspect(case.data)
    if soil is not None:
        raise ValueError("unsupported ground table")
    listing = wire.run(folder, (base / program).resolve(), case.data, soil, n, None)
    if (folder / (program + ".stdin")).read_bytes() != case.data:
        raise ValueError("input changed")
    if (folder / (program + ".stderr")).read_bytes():
        raise ValueError("unexpected native stderr")
    return listing
