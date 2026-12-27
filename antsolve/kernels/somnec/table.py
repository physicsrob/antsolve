"""The three NEC-2 SOMNEC regions and INTRP's bivariate cubic interpolant."""

import math
import struct
from dataclasses import dataclass
from pathlib import Path

import torch

# Region dimensions, increments and origins in wavelengths and radians.
NR = (11, 17, 9)
NT = (10, 5, 8)
DR = (0.02, 0.05, 0.1)
DT = (0.1745329252, 0.0872664626, 0.1745329252)
R0 = (0.0, 0.2, 0.2)
T0 = (0.0, 0.0, 0.3490658504)
CUBIC = 0.1666666667

# GNU sequential unformatted records use 4-byte framing markers. The two
# hosted builds differ only in the width of the six dimension integers.
_DIM_FORMATS = {17248: "<6q", 17224: "<6i"}
_METADATA = struct.Struct("<14d")


def matches(grid_eps: complex, solver_eps: complex) -> bool:
    """MAIN tests the relative complex dielectric discrepancy, strictly below 0.001."""
    return bool(solver_eps) and abs((grid_eps - solver_eps) / solver_eps) < 1e-3


@dataclass(frozen=True, eq=False)
class GroundTable:
    """Normalized ERV, EZV, ERH and EPH grids at one complex permittivity.

    Each complex128 region has axes (radius, elevation angle, component).
    """

    epsc: complex
    regions: tuple[torch.Tensor, torch.Tensor, torch.Tensor]

    def __post_init__(self):
        if not (math.isfinite(self.epsc.real) and math.isfinite(self.epsc.imag)):
            raise ValueError("nonfinite ground permittivity")
        if len(self.regions) != 3:
            raise ValueError("expected three SOMNEC regions")
        for a, n, m in zip(self.regions, NR, NT, strict=True):
            if a.shape != (n, m, 4) or a.dtype != torch.complex128 or not torch.isfinite(a).all():
                raise ValueError("invalid SOMNEC field region")


def read_grid(source: bytes | str | Path) -> GroundTable:
    """Decode a single GNU little-endian 1981 or NEC2DX unformatted grid record."""
    data = source if isinstance(source, bytes) else Path(source).read_bytes()
    size = len(data) - 8
    if size not in _DIM_FORMATS:
        raise ValueError("invalid SOMNEC record length")
    marker = struct.pack("<i", size)
    if data[:4] != marker or data[-4:] != marker:
        raise ValueError("invalid SOMNEC record framing")
    offset = 4
    regions = []
    for nr, nt in zip(NR, NT, strict=True):
        count = nr * nt * 4
        values = struct.unpack_from(f"<{count * 2}d", data, offset)
        raw = torch.tensor(values, dtype=torch.float64, device="cpu").reshape(4, nt, nr, 2)
        regions.append(torch.view_as_complex(raw).permute(2, 1, 0).contiguous())
        offset += 16 * count
    real, imag, *grid = _METADATA.unpack_from(data, offset)
    dims = struct.unpack_from(_DIM_FORMATS[size], data, offset + _METADATA.size)
    if tuple(grid) != DR + DT + R0 + T0 or dims != NR + NT:
        raise ValueError("unexpected SOMNEC grid spacing or dimensions")
    return GroundTable(complex(real, imag), tuple(regions))


# INTRP's cubic through four samples with origin at the second, as rows of
# weights for 1, x, x^2 and x^3. CUBIC is NEC's rounded 1/6. Along the radius
# INTRP uses exact 1 and 1/2 where along the angle it has 6 CUBIC and
# 3 CUBIC, so the two cubics differ slightly.
_RADIAL = (
    (0, 1, 0, 0),
    (-2 * CUBIC, -3 * CUBIC, 1, -CUBIC),
    (0.5, -1, 0.5, 0),
    (-CUBIC, 3 * CUBIC, -3 * CUBIC, CUBIC),
)
_ANGULAR = (
    (0, 1, 0, 0),
    (-2 * CUBIC, -3 * CUBIC, 6 * CUBIC, -CUBIC),
    (3 * CUBIC, -6 * CUBIC, 3 * CUBIC, 0),
    (-CUBIC, 3 * CUBIC, -3 * CUBIC, CUBIC),
)


def _stencil(x, origin, delta, n):
    # NEC uses groups of three intervals, with the last stencil shifted
    # back if needed. The second point of each group is the polynomial origin.
    cell = ((x - origin) / delta).trunc().to(torch.int64)
    start = (torch.div(cell, 3, rounding_mode="trunc") * 3).clamp(0, n - 4)
    centre = (start + 1).to(torch.float64) * delta + origin
    return start, (x - centre) / delta


def _powers(x):
    square = x * x
    return torch.stack((torch.ones_like(x), x, square, square * x), dim=-1)


def _region(region, r, theta, k):
    i, x = _stencil(r, R0[k], DR[k], NR[k])
    j, y = _stencil(theta, T0[k], DT[k], NT[k])
    device = region.device

    # Many points share few stencils. Group them by stencil start.
    key, order = (i * NT[k] + j).sort()
    starts, counts = torch.unique_consecutive(key, return_counts=True)
    offsets = torch.arange(4, device=device)
    rows = torch.div(starts, NT[k], rounding_mode="floor")[:, None, None] + offsets[:, None]
    columns = (starts % NT[k])[:, None, None] + offsets
    samples = torch.view_as_real(region[rows, columns]).reshape(-1, 16, 8)

    # The Kronecker product maps the 16 samples of each used stencil to the
    # coefficients of x^m y^n, as real and imaginary parts of each component.
    weights = torch.kron(
        torch.tensor(_RADIAL, dtype=torch.float64, device=device),
        torch.tensor(_ANGULAR, dtype=torch.float64, device=device),
    )
    coefficients = weights @ samples
    basis = (_powers(x[order])[:, :, None] * _powers(y[order])[:, None, :]).reshape(-1, 16)
    parts, stop = [], 0
    # One transfer of the counts avoids a device synchronization per stencil.
    for count, block in zip(counts.cpu().unbind(), coefficients.unbind(), strict=True):
        start, stop = stop, stop + count.item()
        parts.append(basis[start:stop] @ block)
    values = torch.view_as_complex(torch.cat(parts).reshape(-1, 4, 2))
    # Undo the sort without a second one.
    return torch.empty_like(values).index_copy(0, order, values)


def interpolate(table: GroundTable, r, theta):
    """Interpolate normalized ERV, EZV, ERH, EPH for broadcast radii and angles.

    Coordinates use wavelengths and radians. SFLDS applies exp(-jkr)/r
    to the interpolated values separately.
    """
    device = table.regions[0].device
    r, theta = torch.broadcast_tensors(
        torch.as_tensor(r, dtype=torch.float64, device=device),
        torch.as_tensor(theta, dtype=torch.float64, device=device),
    )
    shape = r.shape
    r, theta = r.reshape(-1), theta.reshape(-1)
    values = torch.empty((r.numel(), 4), dtype=torch.complex128, device=device)
    region_id = torch.where(r <= R0[1], 0, torch.where(theta <= T0[2], 1, 2))
    for k, region in enumerate(table.regions):
        index = torch.where(region_id == k)[0]
        if index.numel():
            values[index] = _region(region, r[index], theta[index], k)
    return values.reshape(*shape, 4).unbind(-1)
