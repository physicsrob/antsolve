"""Narrow C ABI for timing the free-space matrix fill, including array packing."""

import ctypes as ct
from functools import lru_cache

import numpy as np

from ..reference.models import ROOT
from .quadrature import rule


@lru_cache
def library():
    lib = ct.CDLL(str(ROOT / ".build/fused.so"))
    lib.assemble.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 6
    lib.assemble.restype = None
    return lib


def assemble(plan, g, basis, order=6, threads=1):
    if (
        plan.m.ek
        or plan.m.ground != -1
        or plan.m.loads
        or plan.kh != 1.0
        or plan.alg.xp is not np
        or g.center.ndim != 2
    ):
        raise ValueError("Single unloaded free-space thin-wire systems only")
    n = plan.n
    if n > 40000 or threads < 1 or (order != "legacy" and order < 1):
        raise ValueError("Invalid dimensions")
    segments = np.ascontiguousarray(
        np.column_stack([g.center, g.direction, g.length, g.radius]), dtype=np.float64
    )
    assert segments.shape == (n, 8)
    pairs = np.ascontiguousarray(np.column_stack(rule(1 if order == "legacy" else order)))
    src = np.concatenate([t[0] for t in basis])
    col = np.tile(plan.idx, len(basis))
    ix = np.argsort(src, kind="stable")
    targets = np.ascontiguousarray(col[ix], dtype=np.int64)
    weights = np.ascontiguousarray(
        np.vstack([np.column_stack(t[1:]) for t in basis])[ix], dtype=np.float64
    )
    start = np.concatenate(([0], np.cumsum(np.bincount(src, minlength=n)))).astype(np.int64)
    assert start.shape == (n + 1,) and weights.shape == (len(targets), 3)
    matrix = np.empty((n, n), np.complex128)
    library().assemble(
        n,
        0 if order == "legacy" else order,
        threads,
        *(x.ctypes.data for x in (pairs, segments, start, targets, weights, matrix)),
    )
    if not np.isfinite(matrix).all():
        raise ArithmeticError("Native integration failed")
    return matrix
