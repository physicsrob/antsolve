# Does the sphere turn the beam forward at 20 mm?

**The bare antenna already favors the forward direction at 8.70 GHz.**
The [measured dipole](https://arxiv.org/pdf/1309.6286#page=3) favors
0° over 180° by 1.50 dB. With [the sphere 20 mm away](https://arxiv.org/pdf/1309.6286#page=5),
that becomes 1.64 dB. The sign of the total contrast is clear. The
change of 0.14 dB lies within the color bins.

| GHz | Gap (mm) | Bare (dB) | Loaded (dB) | Change (dB) | Antsolve (dB) | Independent (dB) | Range in 45 cases (dB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 8.70 | 5 | +1.50 | +4.69 | +3.19 | +0.58 | +0.62 | −0.53 to +3.73 |
| 8.70 | 10 | +1.50 | ≥+14.53 | ≥+12.84 | +10.75 | +10.74 | −1.61 to +12.27 |
| 8.70 | 20 | +1.50 | +1.64 | +0.14 | −2.77 | −2.78 | −5.08 to −0.97 |
| 9.74 | 5 | −0.38 | −8.20 | −7.83 | −7.67 | −7.74 | −10.09 to −1.87 |
| 9.74 | 10 | −0.38 | −7.03 | −6.66 | −9.13 | −9.15 | −9.45 to −7.64 |
| 9.74 | 20 | −0.38 | +0.70 | +1.08 | +0.45 | +0.45 | −1.30 to +1.74 |

Use the [colors](axial.csv) at both ends of each measured half-plane.
Each bar has 64 bins spanning 12 dB bare and 15 dB loaded. Read bin
centers, allowing ±(12 + 15)/64 = 0.42 dB on the change from
quantization alone. Bound the clipped rear sample in the 10 mm case
using the top of its last bin. Moving the readout one pixel in either
frequency direction and up to one inward at both ends gives +1.50 to
+1.69 dB bare and +0.70 to +1.64 dB loaded at 8.70 GHz and 20 mm.
The dB change compares two measured ratios. Adding it to an ideal
prediction would ignore phase, interference and changes to feed current.

## Material, distance and numerical controls

Use the [same geometry as Antsolve](../expanded/sphere.md#how-to-reconstruct-the-experiment).
A separate [spectral tube](../../../experiments/galerkin/reference.md)
drives [spherical waves](../../../experiments/physics/mie/formulation.md)
and responds to the field scattered back. Keep the even axial currents
on the 18 × 1 mm tube and average each ring at eight azimuths. The SMA
connector and foam are absent. At relative permittivity 6 and zero
loss, increasing tube modes from 16 to 32 and sphere orders from 20
to 32 changes normalized field by at most 0.00001. Across all 114
[Fig. 2 readings](../expanded/sphere-map.csv), the largest difference
from Antsolve is 0.0075 of peak field. Both give 2.32 dB mean absolute
error on the visible scale.

For [each cut](sphere.csv), cross permittivities 5.70 to 6.30 by 0.15
with loss tangents 0, 0.01 and 0.02 and common gap shifts of −0.5, 0
and +0.5 mm. [Rolly et al.](https://www.nature.com/articles/srep03063.pdf#page=2)
give the material tolerances and describe submillimetre positioning.
The chosen offsets are illustrative. The table shows finite samples.
Every case at 20 mm and 8.70 GHz favors 180°, even though the measured
change is near zero. The largest positive change at 10 mm still
exceeds the entire sampled range.

At the [2 m receiver radius](https://www.nature.com/articles/srep03063.pdf#page=4),
use the full electric dipole fields of the tube elements and outgoing
spherical Hankel functions at the two axial receivers. Include the
different distances to the sphere center. The [contrast](receivers.csv)
changes by at most 0.14 dB at the nominal material value. The disputed
case moves from −2.78 to −2.69 dB. As a check, at 2 km all six
contrasts agree with their far-field limits within 0.0002 dB.

## Can any symmetric antenna reproduce the full cut?

At 10 mm pair opposite tilts across the sphere axis in
[Fig. 3](https://www.nature.com/articles/srep03063.pdf#page=4).
For any mirror-symmetric prediction, the sum of the two absolute
errors is at least the difference between the two measurements.
Sum these differences and divide by all 36 angles. Use the
[power interpretation](../expanded/sphere.md#what-does-the-radius-mean)
and average the two mast orientations where they overlap.

| GHz | Largest split | Angles | Minimum possible mean absolute error | Antsolve error |
|---|---:|---:|---:|---:|
| 8.70 | 0.126 | 10°, 350° | 0.020 | 0.130 |
| 9.74 | 0.249 | 140°, 220° | 0.047 | 0.053 |

At 9.74 GHz most of the absolute error is unavoidable under reflection
symmetry. Even within single scans the largest splits are 0.177 and
0.112. The effect exceeds the plotted stroke width of about 0.03.
A material adjustment alone preserves symmetry. A measured complex
bare pattern and the feed and holder geometry would help separate
source imbalance from chamber and mounting effects.

## Replay

Use the [preprint](https://arxiv.org/pdf/1309.6286) and Poppler
for a fresh color extraction. Only the fresh field solves need NumPy
and SciPy. Each command writes to standard output.

~~~sh
python -S -m unittest research.validation.patterns.test_sphere
python -S -m research.validation.patterns.axial miepaper.pdf
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.patterns.sphere
python -m research.validation.patterns.sphere --range
~~~
