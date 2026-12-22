# A wire dipole beside a dielectric sphere

[Comparison guide](README.md) · [Measured patterns](sphere-map.csv) · [Polar readings](polar.csv) · [Reproduction](replay.md)

A 19 mm sphere can make the same dipole point in opposite directions at
two nearby frequencies. [Rolly, Geffrin, Abdeddaim, Stout and Bonod](https://www.nature.com/articles/srep03063)
measured that reversal in an anechoic chamber. We can model both the
round wire and the sphere in Antsolve. This removes the need to substitute
a strip for the wire, as we did in the [loaded loop](materials.md#block-inside-a-loop).

**At the stated material value and a 10 mm gap, Antsolve gets the reversal
right.** It also predicts much stronger side lobes than the experiment
at 8.70 GHz. Changing the gap to 20 mm exposes an error in the direction
of the stronger of the two axial signals.

![Measured and predicted polar radii at the two frequencies. The strongest lobe changes sides and the calculated side lobes are too large on the left.](../../../docs/figures/sphere-beam.svg)

## Which side is stronger?

Use the difference in dB between the signal toward the sphere (0°)
and away from it (180°). A positive number favors the sphere side.
This compares two fixed directions. A stronger lobe can occur elsewhere.
Results come from the [Fig. 2 color scale](https://arxiv.org/pdf/1309.6286#page=5).
The calculated values below have been limited to that scale too.

| Frequency | Gap | Measured | NEC-2, sphere omitted | OpenNEC, sphere omitted | Antsolve | Authors' calculation |
|---|---:|---:|---:|---:|---:|---:|
| 8.70 GHz | 5 mm | +4.7 | 0 | 0 | +0.6 | +1.4 |
| 8.70 GHz | 10 mm | ≥+14.5 | 0 | 0 | +10.7 | +13.4 |
| 8.70 GHz | 20 mm | +1.6 | 0 | 0 | −2.8 | −2.3 |
| 9.74 GHz | 5 mm | −8.2 | 0 | 0 | −7.7 | −5.6 |
| 9.74 GHz | 10 mm | −7.0 | 0 | 0 | −9.1 | −9.1 |
| 9.74 GHz | 20 mm | +0.7 | 0 | 0 | +0.5 | +0.9 |

The color map stops at −15 dB. For the strongest forward case the two
endpoints reach opposite ends of its 64-color scale. Even allowing one
bin at each end, the difference is at least $15(1-2/64)$ dB on the graph.
Small differences require care. Moving the reading by one pixel in
frequency and one pixel toward the interior in angle puts the 20 mm
result at 8.70 GHz between +0.7 and +1.6 dB. The sign stays positive.

## How well does the whole pattern agree?

Take the top row of Fig. 2 as measured and the bottom as the authors'
prediction. Use angles from 0° through 180° every 10°, at 8.70 and
9.74 GHz for each of the three gaps. Each frequency and gap has its
own peak. Compare $20\log_{10}(|E|/|E|_\mathrm{max})$ in the E-plane.
The following are **mean absolute differences in dB**, across all 19
angles per cut.

| Frequency | Gap | NEC-2 and OpenNEC, sphere omitted | Antsolve | Authors |
|---|---:|---:|---:|---:|
| 8.70 GHz | 5 mm | 2.81 | 1.95 | 1.36 |
| 8.70 GHz | 10 mm | 5.64 | 3.13 | 2.81 |
| 8.70 GHz | 20 mm | 3.75 | 2.62 | 2.49 |
| 9.74 GHz | 5 mm | 5.56 | 2.14 | 2.78 |
| 9.74 GHz | 10 mm | 4.35 | 1.79 | 2.21 |
| 9.74 GHz | 20 mm | 3.72 | 2.26 | 2.27 |
| All 114 readings | | 4.30 | 2.32 | 2.32 |

Use [the preprint](https://arxiv.org/pdf/1309.6286#page=5) for its
lossless version of this plot. The [reader](polar.py) takes the bin
colors from the bar in the same image. [Raw colors](map.csv) run
from 0 at the top to 63 at the bottom. In the [comparison CSV](sphere-map.csv)
we use the center of each bin, about ±0.12 dB of quantization. Clip
the local predictions to the same displayed range. Nine measurements
are in the bottom bin. A perfect null and a signal 16 dB down would be
indistinguishable there. The means concern the visible part of each
pattern. They say nothing about absolute gain, phase or input match.

## What does the radius mean?

The [published PDF, Fig. 3 and Methods](https://www.nature.com/articles/srep03063.pdf#page=4)
describe the polar plot in terms of field magnitude. The preceding
derivation uses intensity. The choice matters. For example, a radius
of 0.1 relative to the peak would mean either −20 dB (field) or
−10 dB (power). We had planned to compare linear field amplitude.
Two checks changed that choice.

1. **Read both figures at the same angles.** For each of the 38
   overlapping points in Fig. 2b and Fig. 3, convert the plotted radius
   using $20\log_{10}r$ or $10\log_{10}r$ and apply the −15 dB floor.
   For measurements the mean disagreement falls from 3.30 to
   **0.41 dB** with the power interpretation. For the published
   calculations it falls from 3.69 to **0.30 dB**.
2. **Reproduce the authors' ideal source.** [Use 20 spherical wave
   orders](mie.py) for a point electric dipole tangential to the
   sphere. Our input is the geometry and material in the paper.
   Comparing to the red curve across both full circles, normalized
   field amplitude misses by 0.190 of full scale on average. Squaring
   the amplitude reduces the difference to **0.011**. This step uses
   the [independent Mie calculation](../../../experiments/physics/mie/README.md).
   It is independent of Antsolve's surface mesh.

We therefore interpret the [raw radii](polar.csv) as **fractions of
peak power**. The table preserves the alternate reading. These are mean
absolute differences between the plotted radius and the indicated
function of calculated field across 36 angles. The dB comparison above
stands independently of this interpretation.

| Frequency | Interpret radius as | NEC-2 and OpenNEC, bare | Antsolve, sphere present |
|---|---|---:|---:|
| 8.70 GHz | Power | 0.281 | 0.130 |
| 9.74 GHz | Power | 0.223 | 0.053 |
| 8.70 GHz | Field | 0.402 | 0.336 |
| 9.74 GHz | Field | 0.329 | 0.171 |

The [reader](polar.py) intersects rays every 10° with the published
vector curves. It uses the outer ring to find the center and scale of
each panel. The blue measurements trace two rotations of the antenna.
Use their mean at the 32 angles where they overlap. The largest
difference there is 0.065 of full scale. Near the origin, a few curves
double back within one percent of the radius. Keep the outer intersection
and flag that angle. The plotted stroke is about 3% of full scale wide.
In particular, a point very close to the origin can establish a deep
minimum without establishing its depth in dB.

## How to reconstruct the experiment

Use the geometry in [Fig. 1 and the text on page 2](https://www.nature.com/articles/srep03063.pdf#page=2).

* Put the feed at the origin. The two 9 mm arms lie along z. The
  sphere center is on +x at the stated gap plus 9.5 mm. Measure
  angle from +x toward +z. Project the radiated E onto the in-plane
  tangent. The experiment used a 2 m receiving arm. We use the far
  field with no SMA connector or supporting foam. The source span and
  wire radius below are assumptions.
* For the [bare wire](sphere-native.csv) use nine segments and drive
  the middle 2 mm. The wire radius is 0.5 mm. The two native
  programs agree at the printed resolution. A printed −999.99 dB
  at the axis represents a null. The [Antsolve run](sphere.py) uses
  the same dimensions with 16 panels per undriven arm, four on
  the source, and angular orders through 2. The bare control in Antsolve
  is also symmetric.
* Use relative permittivity 6 and lossless material for the main
  comparison. Approximate the sphere with triangles, matching its
  volume. Refine from 720 to 1,280 triangles. The maximum change in
  peak-normalized field on the 10° grid is below 0.0003 across all
  six patterns. The [one-degree curves](sphere-curves.csv) for the
  illustration match the coarser samples. The check covers the
  integral of radiated power compared with accepted power as well.
* Keep the 10 mm runs at [8.70](sphere-8700.csv) and
  [9.74 GHz](sphere-9740.csv) separate from the extra spacing tests
  at [8.70](gaps-8700.csv) and [9.74 GHz](gaps-9740.csv).
  The scope and change of scale are recorded in the [study plan](plan.md).

## How stable is the reversal?

Hold the 10 mm gap fixed. This table gives the calculated level toward
the sphere minus that away from it in dB on the 720-triangle mesh.
The wire itself, drive, sphere position and material stay fixed except
for the named change.

| Change | 8.70 GHz | 9.74 GHz |
|---|---:|---:|
| None | +10.75 | −9.13 |
| Refine wire to 24 panels per arm, six across drive and three angular orders above zero | +10.75 | −9.13 |
| Wire radius 0.25 mm | +10.82 | −9.19 |
| Wire radius 0.75 mm | +10.70 | −9.05 |
| Drive width 1 mm | +10.74 | −9.13 |
| Vertices on sphere, smaller enclosed volume | +11.53 | −9.13 |
| Relative permittivity 5.7 | +7.23 | −8.60 |
| Relative permittivity 6.3 | −0.32 | −9.10 |
| Loss tangent 0.02 | +6.42 | −8.42 |

The paper gives ±5% for permittivity and an upper bound of 0.02 on
loss tangent. At 6.3 and 8.70 GHz the strongest beam swings off axis.
The [1,280-triangle repeat](sphere-high.csv) confirms a maximum 62°
from the sphere direction on the 1° scan. This sensitivity is a reason
to know the material before relying on a design near resonance. It
does not identify the cause of the discrepancies in the experiment.
