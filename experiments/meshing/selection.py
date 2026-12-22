"""Compatibility imports for the original mesh studies."""

from antsolve.design.selection import (
    Change,
    Check,
    Direction,
    MeshStudy,
    Sample,
    StabilityWarning,
    Trial,
    _check as _check,
    _choose as _choose,
    _probes as _probes,
    _sample as _sample,
    _sweep as _sweep,
    optimize_mesh,
    relative,
)

__all__ = [
    "Change",
    "Check",
    "Direction",
    "MeshStudy",
    "Sample",
    "StabilityWarning",
    "Trial",
    "optimize_mesh",
    "relative",
]
