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
    src = files(__package__).joinpath(stem + ".cpp")
    with tempfile.TemporaryDirectory(prefix="antsolve-surface-") as tmp:
        dest = Path(tmp) / "kernel.so"
        for entry in files(__package__).iterdir():
            if entry.name.endswith(".hpp"):
                (Path(tmp) / entry.name).write_bytes(entry.read_bytes())
        compiler = os.environ.get("CXX") or "c++"
        try:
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
                input=src.read_bytes(),
                check=True,
                capture_output=True,
                timeout=120,
            )
            return CDLL(str(dest))
        except (OSError, subprocess.SubprocessError) as exc:
            detail = (
                exc.stderr.decode(errors="replace") if getattr(exc, "stderr", None) else str(exc)
            )
            raise RuntimeError(
                f"Antsolve's surface reference requires a C++17 compiler. "
                f"Unable to load {stem} with {compiler}. {detail[:1000]}"
            ) from exc
