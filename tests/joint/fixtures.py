"""Tiny signed-edge examples to test individual blocks without the assembled solver."""

import numpy as np
import torch

from antsolve.solvers.joint import TubePath
from antsolve.solvers.joint.types import Surface


def tile():
    """Unit square. Only the shared diagonal carries current."""
    return Surface(
        np.array([[0.0, 0, 0], [1.0, 0, 0], [1.0, 1, 0], [0.0, 1, 0]]),
        np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64),
        np.array([[0, 1, 0], [0, 0, -1]], dtype=np.int32),
    )


def tetrahedron():
    return Surface(
        np.array([[0.0, 0, 0], [1.0, 0, 0], [0.0, 1, 0], [0.0, 0, 1]]),
        np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int64),
        np.array([[4, 1, -2], [-5, 3, -1], [6, 2, -3], [-6, 5, -4]], dtype=np.int32),
    )


def two_blocks(distance):
    """Two one-dimensional reciprocal blocks with a live displacement."""
    a = torch.tensor([[2.0 + 1j]], dtype=torch.complex128)
    b = torch.tensor([[1.0 + 2j]], dtype=torch.complex128)
    c = (0.1j * torch.exp(-distance)).to(torch.complex128).reshape(1, 1)
    return a, b, c, torch.tensor([1.0, 0.0], dtype=torch.complex128)


X, Y, Z = np.eye(3)
R = 0.006


def square(*, cut=0, refine=1):
    # Start at a line or arc boundary, keeping the physical feed fixed.
    spans = [
        (0.004, X, True),
        (0.018, X, False),
        (R, Y, False),
        (0.04, Y, False),
        (R, -X, False),
        (0.04, -X, False),
        (R, -Y, False),
        (0.04, -Y, False),
        (R, X, False),
        (0.018, X, False),
    ]
    origin, t = -0.002 * X, X
    for length, out, _ in spans[:cut]:
        origin = origin + length * (t if np.array_equal(t, out) else t + out)
        t = out
    path = TubePath(origin, t, Z)
    for length, out, drive in spans[cut:] + spans[:cut]:
        if np.array_equal(t, out):
            path.line(length, refine * (2 if length == 0.04 else 1), drive=drive)
        else:
            path.arc(length, out, refine)
        t = out
    return path
