"""Load optional C++17 kernels only on a surface calculation.

Use private temporary files and package resources, including from a zip
installation. Never search for binaries in a model or working directory.
"""

from ctypes import CDLL
from functools import lru_cache
from importlib.resources import files
import os
from pathlib import Path
import subprocess
import sys
import tempfile


@lru_cache(maxsize=None)
def library(stem: str) -> CDLL:
    if sys.platform not in ("linux", "darwin"):
        raise RuntimeError("Antsolve's surface reference requires Linux or macOS with C++17")
    if not stem.isidentifier():
        raise ValueError("invalid module name")
    compiler = os.environ.get("CXX") or "c++"
    if "/" in compiler and not os.path.isabs(compiler):
        raise RuntimeError("Set CXX to a C++17 compiler name or absolute path.")
    message = (
        f"Unable to stage surface kernel {stem}. "
        "Check package files and temporary directory permissions."
    )
    try:
        with tempfile.TemporaryDirectory(prefix="antsolve-surface-") as tmp:
            dest = Path(tmp) / "kernel.so"
            package = files(__package__)
            src = package.joinpath(stem + ".cpp").read_bytes()
            for entry in package.iterdir():
                if entry.name.endswith(".hpp"):
                    (Path(tmp) / entry.name).write_bytes(entry.read_bytes())
            message = (
                "Antsolve's surface reference requires a C++17 compiler. "
                f"Unable to compile {stem} with {compiler}."
            )
            subprocess.run(
                [
                    compiler,
                    "-std=c++17",
                    "-O3",
                    "-fno-math-errno",
                    "-fPIC",
                    "-shared",
                    "-x",
                    "c++",
                    "-",
                    "-o",
                    str(dest),
                ],
                cwd=tmp,
                input=src,
                check=True,
                capture_output=True,
                timeout=120,
            )
            message = (
                f"Unable to load surface kernel {stem}. "
                "Check that the temporary filesystem permits execution."
            )
            kernel = CDLL(str(dest))
            message = f"Unable to remove {tmp}. Check directory permissions."
            return kernel
    except (OSError, subprocess.SubprocessError) as exc:
        detail = (
            exc.stderr.decode(errors="replace") if getattr(exc, "stderr", None) else str(exc)
        )
        raise RuntimeError(f"{message} {detail[:1000]}") from exc
