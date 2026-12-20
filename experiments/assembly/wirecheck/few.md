# A separate check at a few millimetres

Keep [the first range and both endpoint calculations](README.md#a-separate-metal-support).
The follow-up uses the same perfect conductors in free space at 7.1 MHz.
The candidate team provides a single fixed clearance of **4.440 mm**.
The two checks either side are at 4.218 and 4.662 mm. Measure only these
three points. Keep the first predictions and do not fit another gap.

Apply [the original comparison limits](protocol.md#fixed-scales-and-decisions)
including both complex field components and the signed ring currents.
Use the full set of independent variations at the centre. At either side
use the same final settings as the centre. Require increasing relative
impedance change inward, the derivative to agree with both secants, a
central magnitude ratio between 0.045 and 0.055, and a sum of equivalent
gap changes below 5% of the proposal. Compute each equivalent change by
dividing the absolute change of the ratio by the magnitude of its
central derivative. Keep the central derivative larger than the sum
of its absolute refinement changes. A passing local check has no
implication for other installations, ground connections or global extrema.

## Resolution before prediction

Use the same [doublet and cylinder basis](support.md) and the same
positive real scaling to one accepted watt. The passive support has
both angular phases, both axial parities and mean hoop current. Retain
all doublet basis functions including every turn. Compare each lower
setting separately to the final calculation with everything else fixed.

| Change | Lower setting | Final setting |
| --- | --- | --- |
| Doublet panels | 196 | 294 |
| Doublet angular cutoff | 1 | 2 |
| Doublet self integration | 8 | 10 |
| Support axial cutoff | 64 | 96 |
| Support angular cutoff | 12 | 16 |
| Support spectral integration | 32 / 16 / 4 / 96 / 24 | 40 / 20 / 5 / 120 / 32 |
| Mutual angles on near leg, support × wire | 64 × 12 | 96 × 16 |
| Mutual angles on opposite leg, support × wire | 40 × 8 | 48 × 10 |
| Mutual polar Gauss order along the support | 8 | 10 |
| Mutual quadrature on the rest of the doublet | 6 / 8 / 18 / 18 | 8 / 10 / 20 / 22 |

Both leg angular rules change together. The support spectral settings are
the branch, ordinary panel, split, smooth and rotated parameters of the
[cylinder study](../../physics/coupled/method.md). The final row gives
the wire Gauss order, wire ring count, half the support ring count and
the axial alias exponent in [the earlier reaction](support.md).
