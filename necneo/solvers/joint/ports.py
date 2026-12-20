"""Reciprocal impressed fields and terminal currents on conducting bodies."""

import torch

from . import metal
from .types import Port, _shape, _tensor


def layout(port):
    """Preserve terminal order and group drives by identity of the original metal."""
    regions = tuple(port) if isinstance(port, (tuple, list)) else (port,)
    if not regions or not all(isinstance(p, Port) for p in regions):
        raise TypeError("expected a Port or a nonempty sequence of Port objects")
    surfaces = []
    indices = {}
    owners = []
    for region in regions:
        key = id(region.surface)
        if key not in indices:
            indices[key] = len(surfaces)
            surfaces.append(region.surface)
        owners.append(indices[key])
    return regions, tuple(surfaces), tuple(owners)


def drives(regions, owners, metals, *, test=metal.drive):
    """One real unit-voltage column per port, in each conductor's current space.

    Use the verified snapshot for the voltage test. Keep passive conductors
    in the layout with zero rows, so a single matrix product gives the
    excitation of each body and its transpose measures the terminal currents.
    """
    blocks = tuple(
        torch.zeros((body.n, len(regions)), dtype=torch.complex128, device="cpu") for body in metals
    )
    for column, (region, owner) in enumerate(zip(regions, owners, strict=True)):
        body = metals[owner]
        weights = _tensor(test(Port(body, region.drive)), "tested drive", real=True)
        if weights.shape != (body.n,) or not torch.isfinite(weights).all():
            raise ValueError("expected one finite voltage weight per metal coefficient")
        if not weights.abs().max() > 0:
            raise ValueError(f"port {column + 1} has zero projection on the metal")
        blocks[owner][:, column] = weights
    return blocks


def voltage(value, count):
    """One scalar drive or one complex amplitude per region, in peak volts.

    A scalar zero shorts all ports for reception. For nonzero excitation
    ask for each port amplitude explicitly, even if all drives are equal.
    """
    if _shape(value, "voltage") not in ((), (count,)):
        raise ValueError(f"expected {count} peak voltage values in port order")
    v = _tensor(value, "voltage")
    if not torch.isfinite(v).all():
        raise ValueError("voltage must be finite")
    if count == 1 and v.shape in ((), (1,)):
        return v.reshape(())
    if v.ndim == 0 and v == 0:
        return v.expand(count)
    if v.shape != (count,):
        raise ValueError(f"expected {count} peak voltage values in port order")
    return v


def measure(drives, parts):
    """Return Bᵀi for one solve, or BᵀX for multiple right hand sides.

    Ignore any dielectric rows following the metal. For one physical
    port retain the scalar convention in a single solve, but keep the
    admittance matrix two dimensional even for a one-by-one system.
    """
    measured = sum(
        block.T @ current for block, current in zip(drives, parts[: len(drives)], strict=True)
    )
    return measured[0] if measured.shape == (1,) else measured


def accepted(voltage, current):
    """Time-average work in watts, summed over the driven regions."""
    work = 0.5 * (voltage.conj() * current).sum().real
    if not torch.isfinite(work):
        raise ArithmeticError("nonfinite accepted power, rescale the excitation")
    return work
