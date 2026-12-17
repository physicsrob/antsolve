"""Opt-in PyNEC diagnostics for Linux x86-64, single simulation per capture."""

import ctypes as ct
import hashlib
import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SHA = "87ee3895a4cc0c86165d0d9ee6d8363bbb0e4e7b44f5ddb4ac3dd5fb42db5496"
PHASES = ["ground", "assembly", "factor", "backsolve", "pattern", "trio"]


class Probe:
    def __init__(self):
        if "_PyNEC" in sys.modules:
            raise RuntimeError("Create Probe before importing PyNEC")
        self.path = Path(importlib.util.find_spec("_PyNEC").origin)
        if hashlib.sha256(self.path.read_bytes()).hexdigest() != SHA:
            raise RuntimeError("Unsupported PyNEC build. Run plain reference mode instead.")
        self.lib = lib = ct.CDLL(str(ROOT / ".build/probe.so"), mode=ct.RTLD_GLOBAL)
        import PyNEC

        self.api = PyNEC
        lib.start_probe.argtypes = [ct.c_char_p, ct.c_int]
        lib.start_probe.restype = None
        for name in ["inspect_n", "inspect_calls", "inspect_basis", "copy_out"]:
            getattr(lib, name).restype = ct.c_long
        lib.copy_out.argtypes = [ct.c_int, ct.c_void_p, ct.c_long]
        lib.inspect_time.restype = lib.inspect_lambda.restype = ct.c_double
        self.start(False)

    def start(self, capture=True):
        self.lib.start_probe(bytes(self.path), capture)

    def profile(self):
        return {phase: self.lib.inspect_time(i) for i, phase in enumerate(PHASES)} | {
            phase + "_calls": self.lib.inspect_calls(i) for i, phase in enumerate(PHASES)
        }

    def arrays(self):
        lib = self.lib
        n = lib.inspect_n()
        if not n or self.profile()["factor_calls"] != 1:
            raise RuntimeError(f"Expected one full wire-only solve: {self.profile()}")
        result = {"wavelength": lib.inspect_lambda()}
        for i, (field, shape) in enumerate(
            [
                ("matrix", (n, n)),
                ("rhs", n),
                ("coeff", n),
                ("basis", (lib.inspect_basis(), 5)),
                ("geometry", (10, n)),
            ]
        ):
            a = np.empty(shape, dtype=np.complex128 if i < 3 else float)
            if lib.copy_out(i, a.ctypes.data, a.nbytes) != a.nbytes:
                raise RuntimeError(f"Missing {field} snapshot")
            result[field] = a
        return result
