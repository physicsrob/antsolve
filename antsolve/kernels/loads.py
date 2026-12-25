"""LOAD and ZINT for uniform straight wire segments."""

import numpy as np
import torch


def load_indices(tags, tag, first, last, *, start=0):
    """Zero-based original wire segments selected by an LD card, before symmetry copies."""
    # After GF, tagged ordinals and "all" count only the added wires.
    # Explicit untagged ranges keep their absolute segment numbers.
    if tag:
        matches = np.flatnonzero(np.asarray(tags)[start:] == tag) + start
    elif first:
        if first <= start:
            raise ValueError("cannot change a load on a saved segment")
        matches = np.arange(len(tags))
    else:
        matches = np.arange(start, len(tags))

    if not len(matches) and start:
        raise ValueError("no added wire segments match this load after GF")
    if first == last == 0 and len(matches):
        return matches
    last = last or first
    if not 1 <= first <= last <= len(matches):
        raise ValueError("load outside geometry")
    return matches[first - 1 : last]


def _poly(x, *coefficients):
    value = coefficients[0]
    for c in coefficients[1:]:
        value = value * x + c
    return value


def _small(x):
    """ZINT's small-argument Kelvin functions and derivatives."""
    y = (x / 8) ** 2
    s = y**2
    ber = _poly(s, -9.01e-6, 1.22552e-3, -0.08349609, 2.6419140, -32.363456, 113.77778, -64, 1)
    bei = _poly(s, 1.1346e-4, -0.01103667, 0.52185615, -10.567658, 72.817777, -113.77778, 16) * y
    dber = _poly(s, -3.94e-6, 4.5957e-4, -0.02609253, 0.66047849, -6.0681481, 14.222222, -4) * y
    dbei = _poly(s, 4.609e-5, -3.79386e-3, 0.14677204, -2.3116751, 11.377778, -10.666667, 0.5)
    return (ber + 1j * bei) / (x * (dber + 1j * dbei))


def _intermediate(x):
    """ZINT's second approximation uses its own shorter values of pi."""

    def theta(d):
        return _poly(
            d,
            6e-7 + 1.9e-6j,
            -3.4e-6 + 5.1e-6j,
            -2.52e-5,
            -9.06e-5 - 9.01e-5j,
            -9.765e-4j,
            0.0110486 - 0.0110485j,
            -0.3926991j,
        )

    def phi(d):
        return _poly(
            d,
            1.6e-6 - 3.2e-6j,
            1.17e-5 - 2.4e-6j,
            3.46e-5 + 3.38e-5j,
            5e-7 + 2.452e-4j,
            -1.3813e-3 + 1.3811e-3j,
            -6.25001e-2 - 1e-7j,
            0.7071068 + 0.7071068j,
        )

    arg = (0.70710678 + 0.70710678j) * x
    d = 8 / x
    f = torch.sqrt(1.5707963 / x) * torch.exp(-arg + theta(-d))
    g = torch.exp(arg + theta(d)) / torch.sqrt(6.2831853 * x)
    tail = 1j * f / 3.1415926
    return (g + tail) / (g * phi(d) - tail * phi(-d))


def _internal(sigma_lambda, radius):
    x = torch.sqrt(2368.705 * sigma_lambda) * radius
    # Restrict each approximation to its range, including in unused tensor
    # lanes, to avoid overflow in the exponential and the polynomial.
    ratio = torch.where(
        x <= 8,
        _small(x.clamp(max=8)),
        torch.where(x <= 110, _intermediate(x.clamp(8, 110)), 0.70710678 - 0.70710678j),
    )
    return 1j * torch.sqrt(60 / sigma_lambda) * ratio / radius


def impedance(kind, r, inductance, capacitance, length, radius, wavelength, profile):
    """Per-segment impedance in ohms, before division by length in assembly."""
    jw = 1j * profile.load_scale / wavelength
    metres = length * wavelength
    if kind in (0, 2):
        scale = metres if kind == 2 else 1
        z = scale * (r + jw * inductance)
        if abs(capacitance) > 1e-20:
            z = z + 1 / (scale * jw * capacitance)
        return z
    if kind in (1, 3):
        scale = metres if kind == 3 else 1
        y = jw * capacitance * scale
        if abs(inductance) > 1e-20:
            y = y + 1 / (jw * inductance * scale)
        if abs(r) > 1e-20:
            y = y + 1 / (r * scale)
        if bool((y == 0).any()):
            raise ValueError("singular parallel load")
        return 1 / y
    if kind == 4:
        return complex(r, inductance)
    if kind == 5:
        if r <= 0:
            raise ValueError("conductivity must be positive")
        return _internal(r * wavelength, radius) * length
    raise ValueError(f"unsupported load type {kind}")
