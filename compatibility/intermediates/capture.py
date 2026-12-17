"""Record unrounded arrays without changing NEC2DX's arithmetic or reference tree."""

import json
from pathlib import Path
import subprocess

from compatibility.fortran.build import digest, sha
from compatibility.fortran.driver import DX, execute
from compatibility.fortran.pilot import listing_hash
from compatibility.printed.build import compiler_path

HERE = Path(__file__).resolve().parent
PIN = HERE.parent / "fortran/build.json"
SOURCE = "dx/nec2dx.f"
INCLUDE = "dx/NEC2DPAR.INC"

# Insert after these lines of the checked host adaptation. The isolated GNU
# Fortran process writes to otherwise unused units in its own run directory.
# Each number gets 18 significant digits, with three exponent digits.
AFTER = {
    625: ("WRITE(99,'(2ES26.17E3)') EPSC",),
    663: (
        "WRITE(88,'(3I8,3ES26.17E3)') N,M,NPEQ,FMHZ,WLAM,RKH",
        "WRITE(91,'(2ES26.17E3)') (CM(KIO),KIO=1,N*N)",
    ),
    739: ("WRITE(92,'(2ES26.17E3)') (CUR(KIO),KIO=1,N)",),
    1189: (
        "WRITE(94,'(2I6,3ES26.17E3)') (JCO(KIO),I,",
        "&AX(KIO),BX(KIO),CX(KIO),KIO=1,JSNO)",
    ),
    1219: (
        "WRITE(95,'(I6,16ES26.17E3)') (ITAG(KIO),X(KIO),Y(KIO),",
        "&Z(KIO),ALP(KIO),BET(KIO),SALP(KIO),SI(KIO),BI(KIO),",
        "&AIR(KIO),AII(KIO),BIR(KIO),BII(KIO),CIR(KIO),CII(KIO),",
        "&CURX(KIO),KIO=1,N)",
    ),
    1575: (
        "WRITE(89,'(2I6,3ES26.17E3)') (J,JCO(KIO),",
        "&AX(KIO),BX(KIO),CX(KIO),KIO=1,JSNO)",
    ),
    1588: ("WRITE(98,'(I6,2ES26.17E3)') J,ZAJ",),
    2031: ("WRITE(90,'(2I6,6ES26.17E3)') I,J,ETK,ETS,ETC",),
    6430: ("WRITE(93,'(2ES26.17E3)') (EINC(KIO),KIO=1,N)",),
    6457: ("WRITE(96,'(2I6,6ES26.17E3)') IROW2,ISC1,VLT,CUX,ZPED",),
    7234: ("WRITE(97,'(8ES26.17E3)') THET,PHI,THA,PHA,ETH,EPH",),
}


def instrument(data):
    """Do not replace any line. Source digests protect the insertion points."""
    expected = json.loads(PIN.read_text())["sources"][SOURCE]["build_sha256"]
    if sha(data) != expected:
        raise ValueError("unexpected NEC2DX source")
    result = []
    for n, line in enumerate(data.splitlines(keepends=True), 1):
        result.append(line)
        for addition in AFTER.get(n, ()):
            added = ("     " if addition.startswith("&") else "      ") + addition
            if len(added) > 72:
                raise ValueError(f"truncated Fortran after line {n}")
            result.append((added + "\n").encode("ascii"))
    return b"".join(result)


def compile_trace(parent, destination):
    """Reuse only the original compiler, flags and checked source files."""
    if (parent / "build.json").read_bytes() != PIN.read_bytes():
        raise ValueError("expected the recorded reference build")
    pinned = json.loads(PIN.read_text())
    include = parent / "sources" / INCLUDE
    if digest(include) != pinned["sources"][INCLUDE]["build_sha256"]:
        raise ValueError("unexpected NEC2DX include")
    source = instrument((parent / "sources" / SOURCE).read_bytes())
    compiler, _ = compiler_path(parent, None, False, None, None, False)
    flags = pinned["executables"]["nec2dx"]["flags"]
    destination.mkdir(parents=True)
    (destination / include.name).write_bytes(include.read_bytes())
    (destination / "trace.f").write_bytes(source)
    with (destination / "compile.log").open("wb") as log:
        subprocess.run(
            [compiler, *flags, "trace.f", "-o", DX.solver],
            cwd=destination,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
            timeout=180,
        )
    manifest = {
        "parent_sha256": digest(PIN),
        "compiler_sha256": digest(compiler),
        "executables": {
            DX.solver: {
                "sha256": digest(destination / DX.solver),
                "source_sha256": sha(source),
                "flags": flags,
                "insertions_after": sorted(AFTER),
            }
        },
    }
    (destination / "build.json").write_text(json.dumps(manifest, indent=2) + "\n")


def compare_listings(parent, diagnostic, directory, data):
    """Require the identical deck and timing-independent output."""
    official = execute(parent, directory / "control", DX, data)
    traced = execute(diagnostic, directory / "trace", DX, data)
    original = listing_hash(official)
    if original != listing_hash(traced):
        raise ValueError(f"instrumentation changed output in {directory}")
    return original
