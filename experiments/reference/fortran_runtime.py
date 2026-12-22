"""Internal formatted records using one pinned GNU Fortran runtime.

Diagnostic for this host only. Run in a dedicated worker. The exported
compiler/runtime interface is not a portable C API. Its ABI is documented in
the GCC 14 I/O parameter definitions and libgfortran headers (research/sources.md).
"""

import ctypes as ct
import hashlib
from pathlib import Path

RUNTIME = Path("/usr/lib/x86_64-linux-gnu/libgfortran.so.5")
SHA256 = "b924330a718cdb988190c60fc8b2a2924c3057f530739ed9d788f5b126810815"


class _Statement(ct.Structure):
    # A scalar character internal file, explicit format and IOSTAT. Reserve the
    # remainder (unused optional fields and private runtime workspace) as zeros.
    _fields_ = [
        ("flags", ct.c_int),
        ("unit", ct.c_int),
        ("file", ct.c_char_p),
        ("line", ct.c_int),
        ("message_size", ct.c_size_t),
        ("message", ct.c_void_p),
        ("status", ct.POINTER(ct.c_int)),
        ("unused", ct.c_uint64 * 4),
        ("spec", ct.c_char_p),
        ("spec_length", ct.c_size_t),
        ("advance", ct.c_uint64 * 2),
        ("record", ct.c_void_p),
        ("record_length", ct.c_size_t),
        ("remaining", ct.c_longdouble * 128),
    ]


def _bind(lib, symbol, *args):
    fn = getattr(lib, "_gfortran_" + symbol)
    fn.restype = None
    fn.argtypes = [ct.POINTER(_Statement), *args]
    return fn


class Format:
    """Preallocate the typed transfer list for repeated internal READ or WRITE."""

    def __init__(self, lib, spec, types, width, write):
        suffix = "_write" if write else ""
        op = "st_write" if write else "st_read"
        self.begin = _bind(lib, op)
        self.finish = _bind(lib, op + "_done")
        self.spec = spec
        self.width = width
        self.record = ct.create_string_buffer(width)
        self.status = ct.c_int()
        self.items = []
        self.write = write
        for kind in types:
            if kind == "i":
                name, buf = "integer", ct.c_int32()
            elif kind == "r":
                name, buf = "real", ct.c_double()
            else:
                name, buf = "character", ct.create_string_buffer(kind)
            size = ct.c_size_t if name == "character" else ct.c_int
            transfer = _bind(lib, f"transfer_{name}{suffix}", ct.c_void_p, size)
            self.items.append((transfer, buf, ct.byref(buf), ct.sizeof(buf)))

    def __call__(self, data):
        if self.write:
            for (_, buf, _, _), value in zip(self.items, data, strict=True):
                buf.value = value
            length = self.width
        else:
            length = len(data)
            if not 0 < length <= self.width:
                raise ValueError("Invalid internal record width")
            self.record.value = data
        self.status.value = 0
        state = _Statement(
            # IOSTAT, explicit FORMAT, default character INTERNAL UNIT.
            flags=(1 << 5) | (1 << 12) | (1 << 14),
            unit=-1,
            file=b"antsolve-format-test",
            line=1,
            status=ct.pointer(self.status),
            spec=self.spec,
            spec_length=len(self.spec),
            record=ct.addressof(self.record),
            record_length=length,
        )
        ptr = ct.byref(state)
        self.begin(ptr)
        for transfer, _, address, size in self.items:
            transfer(ptr, address, size)
        self.finish(ptr)
        if self.status.value:
            raise ValueError(f"Fortran IOSTAT {self.status.value}")
        if self.write:
            return self.record.raw
        return tuple(buf.value for _, buf, _, _ in self.items)


# Fixed descriptors equivalent to the selected card and numeric table widths
# in the double-precision listing. I means 32-bit, R 64-bit. Integers in the
# type list denote fixed-length ASCII character variables.
FORMATS = {
    "geometry": (b"(A2,I3,I5,7F10.5)", (2, *"iirrrrrrr"), 80),
    "control": (b"(A2,I3,3I5,6E10.3)", (2, *"iiiirrrrrr"), 80),
    "feed": (b"(1X,I5,1X,I5,1P,9E12.5)", "ii" + "r" * 9, 120),
    "wire": (b"(1X,2I5,3F9.4,F9.5,1X,1P,3E12.4,0P,F9.3)", "ii" + "r" * 8, 93),
    "pattern": (
        b"(1X,F7.2,F9.2,3X,3F8.2,F11.5,F9.2,2X,A6,1P,E15.5,0P,F9.2,1P,E15.5,0P,F9.2)",
        (*"rrrrrrr", 6, *"rrrr"),
        120,
    ),
}


class Runtime:
    def __init__(self, path=RUNTIME):
        if ct.sizeof(ct.c_void_p) != 8 or hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
            raise RuntimeError(
                "Unsupported GNU Fortran runtime. This test requires the pinned ABI."
            )
        lib = ct.CDLL(str(path))
        self.read = {k: Format(lib, *args, False) for k, args in FORMATS.items()}
        self.write = {
            k: Format(lib, *args, True)
            for k, args in FORMATS.items()
            if k in ("feed", "wire", "pattern")
        }
