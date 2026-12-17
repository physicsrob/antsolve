"""Experimental readers in separate builds of the two archived double-precision ports."""

import json
from pathlib import Path
import re
import shutil
import subprocess

from compatibility.fortran import build

PORTS = ("nec2d", "nec2dx")
# Line numbers refer to the audited host-adapted sources in fortran/build.json.
READS = {"nec2d": [205, 206, 2490, 2523, 2607], "nec2dx": [214, 215, 2488, 2521, 2605]}
FORMATS = {"nec2d": [932, 2756], "nec2dx": [942, 2754]}
REFERENCE = Path(build.__file__).with_name("build.json")


def restore(source, port, bz):
    """Route four records to the existing statement labels 136 and 42.

    The shorter GC and SC reads consume three and six reals respectively.
    Their free-field calls pad the argument lists with dummy variables.
    """
    source = source.decode("ascii")
    changed = source.replace("CALL READMN(2,", "READ(2,136)").replace(
        "&TMP5,TMP6)\n", "&TMP5,TMP6\n"
    )
    changed = re.sub(r"CALL READGM\(2,(.*?)(?:,DUMMY)*\)", r"READ(2,42)\1", changed)
    if bz:
        changed = changed.replace("FORMAT (A2,I3,", "FORMAT (A2,BZ,I3,")
    lines = [
        n
        for n, (a, b) in enumerate(zip(source.splitlines(), changed.splitlines(), strict=True), 1)
        if a != b
    ]
    if lines != sorted(READS[port] + (FORMATS[port] if bz else [])):
        raise ValueError(f"unexpected edit locations in {port}")
    return changed.encode("ascii"), lines


def variants(base, output, fc=None):
    """Check the parent build and recompile in four private directories."""
    reference = json.loads(REFERENCE.read_text())
    manifest = json.loads((base / "build.json").read_text())
    for name in (*PORTS, "nec81", "somnec2d"):
        if build.digest(base / name) != manifest["executables"][name]["sha256"]:
            raise ValueError(f"parent executable changed for {name}")
    bundled = base / "toolchain/usr/bin/x86_64-linux-gnu-gfortran-13"
    compiler = shutil.which(fc or (bundled if bundled.exists() else "gfortran"))
    if not compiler or build.digest(Path(compiler)) != manifest["compiler_sha256"]:
        raise ValueError("use the GNU Fortran compiler from the parent build")
    compiler = Path(compiler).resolve()
    log = {"parent_build_sha256": build.digest(base / "build.json"), "readers": {}}
    for port in PORTS:
        record = reference["executables"][port]
        flags = manifest["executables"][port]["flags"]
        if flags not in (record["flags"], build.FLAGS + build.DOUBLE):
            raise ValueError(f"unexpected compiler arguments for {port}")
        (filename,) = record["sources"]
        source = base / "sources" / filename
        include = base / "sources" / record["include"]
        for key, path in [(filename, source), (record["include"], include)]:
            if build.digest(path) != reference["sources"][key]["build_sha256"]:
                raise ValueError(f"unexpected source for {key}")
        for reader in ("i3", "bz"):
            name = port + "-" + reader
            directory = output / name
            directory.mkdir(parents=True)
            shutil.copyfile(include, directory / include.name)
            code, lines = restore(source.read_bytes(), port, reader == "bz")
            (directory / source.name).write_bytes(code)
            with (directory / "compile.log").open("wb") as file:
                subprocess.run(
                    [compiler, *flags, source.name, "-o", name],
                    cwd=directory,
                    stdout=file,
                    stderr=subprocess.STDOUT,
                    check=True,
                    timeout=180,
                )
            log["readers"][name] = {
                "source": filename,
                "before_sha256": build.digest(source),
                "changed_lines": lines,
                "after_sha256": build.sha(code),
                "include_sha256": build.digest(directory / include.name),
                "binary_sha256": build.digest(directory / name),
            }
    return log
