"""Shared observation conventions and optional per-operator study cache.

Run one study per process. Only raw numerical integration results go on
disk. Material loss, field observations, solves and AD graphs are fresh.
"""

from contextlib import ExitStack, contextmanager
from dataclasses import fields, is_dataclass
from functools import wraps
from hashlib import sha256
from math import sqrt
from pathlib import Path
import csv
import os
import platform
import tempfile
from unittest.mock import patch

import numpy as np
import torch

from antsolve.solvers.joint import _shell, coupling, curved, metal, mixed, solid

HERE = Path(__file__).resolve().parent
N = torch.tensor([2.0, -1.0, 2.0], dtype=torch.float64) / 3
P = torch.tensor([-4.0, 2.0, 5.0], dtype=torch.float64) / (3 * sqrt(5))
Q = torch.tensor([1.0, 2.0, 0.0], dtype=torch.float64) / sqrt(5)
ZERO = (0.0, 0.0, 0.0)


def far(solution):
    e = solution.far_field(N[None, :])[0]
    return torch.stack(((P * e).sum(), (Q * e).sum()))


def complex_columns(name, value):
    value = complex(value)
    return {name + "_re": value.real, name + "_im": value.imag}


def save(path, rows):
    """Replace complete observations atomically, including intermediate checkpoints."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f".{os.getpid()}.tmp")
    with tmp.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def _digest(h, x):
    """Include dtype, shape and order for every array, and all dataclass fields."""
    if isinstance(x, np.ndarray):
        h.update(str((x.dtype.str, x.shape)).encode())
        h.update(np.ascontiguousarray(x).view(np.uint8))
    elif is_dataclass(x):
        h.update(type(x).__name__.encode())
        for f in fields(x):
            _digest(h, (f.name, getattr(x, f.name)))
    elif isinstance(x, (tuple, list)):
        h.update(f"({len(x)})".encode())
        for y in x:
            _digest(h, y)
    else:
        raw = repr(x).encode()
        h.update(str(len(raw)).encode() + b":" + raw)


def _store(fn, folder, roots):
    base = sha256()
    _digest(
        base,
        (platform.machine(), os.environ.get("CXX"), np.__version__, fn.__module__, fn.__name__),
    )
    for p in roots:
        _digest(base, (p.name, sha256(p.read_bytes()).hexdigest()))

    @wraps(fn)
    def call(*args, **kwargs):
        h = base.copy()
        _digest(h, (args, sorted(kwargs.items())))
        path = folder / (h.hexdigest() + ".npy")
        if path.exists():
            # Private copy-on-write protects the PEC matrix when a
            # conductivity correction is applied in place.
            return np.load(path, mmap_mode="c", allow_pickle=False)
        result = fn(*args, **kwargs)
        with tempfile.NamedTemporaryFile(dir=folder, delete=False) as f:
            np.save(f, result, allow_pickle=False)
        Path(f.name).replace(path)
        return result

    return call


@contextmanager
def cache(folder):
    """Wrap fixed-input kernel calls during a single-process experiment.

    Use a private local directory. The public solver has no file cache.
    The two input bodies include their geometry and trial functions.
    A changed position, numerical order, material, frequency or kernel
    source selects a fresh array.
    """
    if folder is None:
        yield
        return
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    root = Path(metal.__file__).resolve().parent
    with ExitStack() as stack:
        for module, name, deps in (
            (metal, "matrix", ("integrals.py", "_integrals.cpp", "_triangles.hpp")),
            (solid, "matrix", ("integrals.py", "_integrals.cpp", "_triangles.hpp")),
            (
                curved,
                "matrix",
                (
                    "round.py",
                    "_curved.cpp",
                    "_curved.hpp",
                    "_swept.hpp",
                    "_separated.hpp",
                    "_radial.hpp",
                ),
            ),
            (
                _shell,
                "gram",
                (
                    "round.py",
                    "curved.py",
                    "_shell.cpp",
                    "_curved.hpp",
                    "_swept.hpp",
                    "_separated.hpp",
                    "_radial.hpp",
                ),
            ),
            (
                coupling,
                "mutual",
                ("integrals.py", "_coupling.cpp", "_radial.hpp", "_triangles.hpp"),
            ),
            (
                mixed,
                "mutual",
                (
                    "integrals.py",
                    "coupling.py",
                    "round.py",
                    "curved.py",
                    "_mixed.cpp",
                    "_cap.hpp",
                    "_tube_pair.hpp",
                    "_curved.hpp",
                    "_separated.hpp",
                    "_radial.hpp",
                ),
            ),
        ):
            files = [Path(module.__file__), *(root / x for x in ("types.py", "_native.py", *deps))]
            cached = _store(getattr(module, name), folder, files)
            stack.enter_context(patch.object(module, name, cached))
        yield
