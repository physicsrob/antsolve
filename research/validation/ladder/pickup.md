# What a shielded loop measures beside a second rod

[Morita and Faflick](https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1951-12.pdf#page=139)
moved a shielded loop in a slot along one rod. They exchanged the
driven and grounded rods to read the second current. A concentric ring
through the metal counts all the axial current. A small loop samples
the magnetic field on **one side** of the rod. The difference matters
most when two large, nearly opposing currents leave a small common
current.

## A controlled change to the observation

Use the three [rod models](measurement.md) without changing their
drives. Retain the solved currents for every probe orientation. In
[Morita’s 1950 apparatus description](https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1950-08.pdf#page=84)
the loop extends 2 mm outside the rod and spans 5 mm. Approximate it
by a rectangle of that size in an axial and radial plane. Integrate
the complex azimuthal magnetic field over its area. Orient the loop
toward the other rod, sideways or away. Match the bearing **relative
to the other wire** on both readings, as the slot stays put when
the excitation switches.

Let the two readings be $S_1(z)$ and $S_2(z)$. To reference the
signals to the driven current at the gap, multiply both by
$I_{\rm feed}/S_1(0)$ using the model’s own port current. The field
sample at zero uses the mirrored pair, with a loop centered on the
symmetry plane. Then take the complex half-sum and half-difference.
This keeps the normalization fixed for a pair of traces. It uses no
measured currents to set the scale.

At the first sample on the short open pair, 39.8 mm above the plane,
the finer model gives these magnitudes in mA per volt of applied drive.

| Observation | Common per rod | Differential |
| --- | ---: | ---: |
| Published traces, reconstructed | 6.77 | 41.95 |
| Metal current around a ring | 4.97 | 53.83 |
| Pickup toward the other rod | 3.48 | 54.45 |
| Pickup sideways | 5.11 | 53.74 |
| Pickup away | 6.65 | 53.02 |

The orientation effect on common current is comparable to the
discrepancy at this location. The differential current remains high
at all three bearings. On the long open pair the largest change in
common magnitude from the ring measurement is 0.087 mA/V. On the
folded pair it is 0.041 mA/V. Probe bearing alone cannot account
for the discrepancies across all three pairs.

The slot direction, detailed probe and drive geometry and monitor
response are unknown. The simulation neglects scattering by the probe.
Its three bearings illustrate sensitivity. They give no uncertainty
bound or evidence for selecting one bearing. The
[primary scores](comparison.csv) continue to use the ring integral.

## Independent and numerical checks

For an infinite air line with equal opposite currents the transverse
field outside the rods equals that of two line currents inside the
metal. With radius $a$ and spacing $d$ their positions from the
midline are $\pm\sqrt{(d/2)^2-a^2}$. The ratio of distances to the
two line currents is constant on each metal circle, so the field
is tangential there. A closed contour around one rod encloses exactly
its assigned current. The field integrated along a radial line is
the change of the logarithm of that distance ratio, times $I/(2\pi)$
up to sign. This gives an analytical check on sampling, signs and
orientation.

With the 3.175 mm radius and 40 mm spacing used here, divide each
signal by the response to an isolated straight wire, proportional
to $\log(1+2\,\mathrm{mm}/a)$. The exact factors for differential
excitation are 1.183, 0.985 and 0.847 for the three orientations.
[The test](test_pickup.py) integrates the exact field on both sides
and recovers the analytic factors to within a relative tolerance of
$10^{-12}$. This check has no feed or bends. Its isolated-wire
calibration differs from the driven calibration in the table.

The table uses twice the nominal number of axial panels and harmonics
through order two. Raising the angular order to three moved any
calibrated phasor by at most 0.0035 mA/V. Increasing the loop rule
from three to five Gauss nodes per direction moved it by less than
0.00007 mA/V. Changing from the nominal model to this finer one
moved the short pair’s differential phasor by up to 1.90 mA/V.
Doubling axial resolution again moved it by up to 1.07 mA/V.
At the first cut the three common readings then became 3.47, 5.09
and 6.63 mA/V. No common phasor moved by more than 0.031 mA/V in
that last comparison. Mesh stability differs between the two modes.

## Reproduce

The [recorded signals](pickup.csv) are complex mA/V. The two probe
columns use the isolated-wire scale before the common complex
calibration. The feed row supplies the reference and contains no
ring samples. The first command needs only the standard library.
The last regenerates the signals in a new file using Antsolve and
the optional C++17 kernels.

```sh
python -S -m research.validation.ladder.response
python -m unittest research.validation.ladder.test_pickup
python -m research.validation.ladder.pickup /tmp/pickup.csv
```
