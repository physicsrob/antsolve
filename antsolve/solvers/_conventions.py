"""Shared inputs and terminal work for the surface, axial and coated-line solvers.

Distances are metres and frequencies are Hz. Voltages and currents are
peak phasors with exp(+j omega t). Keep the historical numerical constants.
"""

from numbers import Integral

import numpy as np
import torch

ETA = 376.73
K_PER_HZ = 6.283185308 / 299.8e6


def _shape(value, name, *, depth=2):
    """Inspect small input dimensions before copying an expanded tensor.

    In particular a sequence can contain live scalar tensors or broadcast
    arrays. Converting it first can detach gradients or allocate the entire
    batch before the dense-solve budget has been checked.
    """
    if isinstance(value, (list, tuple)):
        if not depth:
            raise ValueError(f"too many dimensions in {name}")
        if not value:
            return (0,)
        shapes = (_shape(v, name, depth=depth - 1) for v in value)
        inner = next(shapes)
        if any(s != inner for s in shapes):
            raise ValueError(f"inconsistent dimensions in {name}")
        return (len(value), *inner)
    if isinstance(value, (torch.Tensor, np.ndarray)):
        return tuple(value.shape)
    return np.shape(value)


def _tensor(value, name, *, real=False):
    """Copy input values without detaching live scalars in Python sequences.

    A user can take an optimizer step and still sample the previous solution.
    In particular, a saved shift must stay in sync with the solved currents.
    """
    dtype = torch.float64 if real else torch.complex128
    if isinstance(value, torch.Tensor):
        if value.device.type != "cpu" or value.layout != torch.strided:
            raise ValueError(f"{name} requires dense CPU tensors")
        if value.is_quantized or value.dtype == torch.bool or (real and value.is_complex()):
            raise ValueError(f"invalid numeric type for {name}")
        return value.to(dtype, copy=True)
    if isinstance(value, (tuple, list)) and value:
        parts = [_tensor(t, name, real=real) for t in value]
        if any(p.shape != parts[0].shape for p in parts[1:]):
            raise ValueError(f"inconsistent dimensions in {name}")
        return torch.stack(parts)
    a = np.asarray(value)
    if a.dtype.kind not in ("fiu" if real else "fiuc"):
        raise ValueError(f"invalid numeric type for {name}")
    return torch.tensor(a.copy(), dtype=dtype, device="cpu")


def _positive(value, name):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    # Convert NumPy integer scalars before multiplication to prevent overflow.
    return int(value)


def _check_fixed(value, name):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} cannot contain booleans")
    if isinstance(value, torch.Tensor):
        if value.dtype == torch.bool:
            raise ValueError(f"{name} cannot contain booleans")
        if value.requires_grad or torch.autograd.forward_ad.unpack_dual(value).tangent is not None:
            raise ValueError(f"{name} must be fixed. Pass a live translation to the solve instead.")
    elif isinstance(value, np.ndarray) and value.dtype.kind == "b":
        raise ValueError(f"{name} cannot contain booleans")
    elif isinstance(value, (tuple, list)):
        for x in value:
            _check_fixed(x, name)


def _coordinates(points, *, name, limit):
    """Return finite real float64 coordinates, retaining scalar and vector shape."""
    _check_fixed(points, name)
    p = np.asarray(points)
    if p.dtype.kind not in "fiu":
        raise ValueError(f"{name} must be finite real coordinates")
    # Bound conversion before materializing a large broadcast view.
    if p.size > limit:
        raise ValueError(f"too many coordinates in {name}")
    with np.errstate(over="ignore"):
        p = np.asarray(p, dtype=np.float64, order="C")
    if not np.isfinite(p).all():
        raise ValueError(f"{name} must be finite real coordinates")
    return p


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


def accepted(voltage, current):
    """Time-average work in watts, summed over the driven regions."""
    work = 0.5 * (voltage.conj() * current).sum().real
    if not torch.isfinite(work):
        raise ArithmeticError("nonfinite accepted power, rescale the excitation")
    return work
