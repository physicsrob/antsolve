# The coaxial feed and the ground screen

[Antsolve's monopole solver](../../../docs/coaxial-feed.md) accepts a
coaxial feed and either a disk or an infinite plane. The [calculations](predict.py)
use the public API and the dimensions of four previously examined
experiments. The measurements were known. We do not fit a feed delay,
pin size or electrical length to the data.

Every saved impedance is in **physical monopole ohms** at the coax
opening. An empty `screen_m` denotes an infinite conducting plane.
The other entries are radii in metres. Use level 1 for the comparisons
and level 2 for the indicated refinements. The ports are lossless,
the metal perfectly conducting and the jackets here lossless. At each
point we compare terminal work with the far-field integral at order 48.
Across 114 solves the largest relative power discrepancy was 8.04 parts
per million. That check concerns the numerical solution. A
measurement can still disagree with the assumed fixture.

## York resistance on twelve rods

[Mann's Table 2.3](../york/README.md) concerns a 1.22 m square sheet.
In [york.csv](york.csv), `station` gives the height in millimetres.
Use each measured frequency and double each calculated impedance for
the author's equivalent dipole convention. The 3.175 mm radius rod
continues as a flush pin, with an air-filled line and inner wall radius
$3.175\exp(50/60)$ mm. The BNC transition was not specified in full.

| Rod heights | Mean absolute R error with infinite plane | Equal-area disk |
|---|---:|---:|
| 74 to 295 mm, first six | 2.52 Ω | 7.34 Ω |
| 499 to 803 mm, last four | 33.22 Ω | 3.88 Ω |
| All twelve | 13.62 Ω | 5.99 Ω |

A disk helps on the long rods and hurts on the short ones. It cannot
represent the distinct distances to the sides and corners of the sheet.
The largest complex difference from the [earlier finite-element
calculation](../york/predictions.csv) is 0.025 Ω in equivalent dipole
units. This includes a change in wave speed from 299.792458 to
299.8 Mm/s, grading at the actual frequency, and a different linear
solver. These are comparisons at known frequencies, with no independent
prediction of the resonance.

## Four measured disks

[Hynes and Vaughan](../../../experiments/lab/screen/bare.md) measured a
125 mm rod of radius 0.5 mm at 599.6 MHz. The [calculation](hynes.csv)
uses a flush pin of radius 0.625 mm, wall radius 2.095 mm and a line
fill with relative permittivity 2.1. The pin is wider than the rod.
Here `station` gives the disk radius in millimetres. Compare with the
[derived measurements](../../../experiments/lab/screen/measured.csv)
under the original assumption of removing each supplied signed length
on a 50 Ω line at free-space velocity. The source leaves the sign
ambiguous. The chamber, solder, chokes, exterior cable and finite
thickness of the copper differ from the idealized geometry. This run
uses only the four measurements already opened.

| Radius | Measured Z | Antsolve Z | Change with refinement |
|---:|---:|---:|---:|
| 100 mm | 23.00 + j10.94 Ω | 23.64 + j12.29 Ω | 0.00079 Ω |
| 187 mm | 34.18 + j35.37 Ω | 33.90 + j34.60 Ω | 0.00093 Ω |
| 300 mm | 54.20 + j21.98 Ω | 52.39 + j19.06 Ω | 0.00052 Ω |
| 450 mm | 38.90 + j29.16 Ω | 38.76 + j28.57 Ω | 0.00085 Ω |

The largest resistance occurs on the 300 mm disk and the largest
reactance on the 187 mm disk, in both measurement and calculation.
The absolute complex differences average 1.59 Ω on each mesh. The
largest mesh change is less than 0.001 Ω. The maximum relative
power discrepancy over all eight solves is 3.43 parts per million.

**Reference plane sensitivity.** Use the reported signed offsets
1.9, 0, −3.0 and 0 mm in disk order. On the first mesh the mean
impedance discrepancy is 1.59 Ω with the stated de-embedding assumption,
1.19 Ω using the analyzer data directly, and 1.29 Ω with the sign
reversed. These results do not identify the correct sign. Refer both
impedances to 50 Ω, then compare $|(Z-50)/(Z+50)|$. The mean absolute
difference is 0.00969 and the maximum is 0.02573 in all three cases.
A matched line delay preserves reflection magnitude.

## Sleeve over a bare launch

The [Belgrade experiment](../../../experiments/lab/belgrade/README.md)
includes a 126.2 mm rod of radius 3 mm on the continuation of a 50 Ω
line. Use a 6.9 mm wall radius and air in the coax. For the coated rod,
cover 26.1 to 126.2 mm above the flange with a 5 mm outer radius sleeve
of relative permittivity 2.1. Both cases use an infinite conducting
plane. Each [Belgrade prediction](belgrade.csv) is a new solve at the frequency
in MHz in `station`. Test all 16 clear G or B markers whose complete
horizontal reading intervals fall between 405 and 625 MHz. Convert
$Z$ to $1000/Z$ in mS and take only the indicated component. Join
neighboring B samples by straight lines for both experiment and model.
The sparse marker interval is a limitation on the inferred zero.

| Condition | Measured B zero | Calculated B zero | Mean absolute error over eight G or B markers |
|---|---:|---:|---:|
| Bare | 546.80 MHz | 546.24 MHz | 1.48 mS |
| Sleeved | 528.35 MHz | 526.93 MHz | 1.59 mS |

The sleeve lowers the sampled zero by **18.45 MHz measured and
19.30 MHz calculated**. The [reading intervals](../../../experiments/lab/belgrade/reading.md)
and roughly 50 MHz marker spacing limit the precision of this comparison.
At 556.2 MHz the bare conductance marker reads 31.52 mS while Antsolve
gives 25.34 mS. The largest change in complex admittance after refining
all 16 calculations was 0.00052 mS.

## A projecting pin and a flat metal base

[Brown and Woodward](../expanded/metal.md#cylinders-over-a-screen)
used a 12-foot-diameter screen at 60 MHz. Their 0.25 inch diameter
pin projects one electrical degree above the screen to the underside
of a wider cylinder. We keep the stated 0.785 inch inside diameter of
the outer conductor and assume air inside the line. Use a solid rod
with a flat base and tip. Convert electrical degrees to metres by
multiplying by $299.8/(60\times360)$. The [earlier air-gap
calculation](../expanded/pipes-default.csv) used an imposed current in
place of the metal pin and coaxial opening.

At the printed 100° example, the measured impedance was **42 − j39.5 Ω**.
The previous air gap on an infinite plane gave 27.76 − j35.45 Ω.
Changing to the coaxial feed and pin on the same plane gives
27.71 − j35.69 Ω. Including the 1.8288 m radius disk changes this to
32.73 − j44.46 Ω. These level 1 results separate the two changes at
one height. The resistance remains low with the disk.

In [brown.csv](brown.csv) the `curve_a` stations are tip heights at
fixed diameter 20.6°. Compare the twelve complex impedances with the
same digitized values, including the authors' printed value at 100°.
For `figure_5` the stations are diameters. Evaluate X at the measured
height of the descending zero on the solid trace. This diagnostic
retains even the steepest crossings and has units of ohms. It does
not estimate a height error in degrees. Refine the two outer diameter
stations and the printed 100° case on both grounds.

| Geometry | Curve A mean complex distance from 12 measurements | Fig. 5 mean absolute X at 10 measured zeros |
|---|---:|---:|
| Air gap over infinite plane | 7.11 Ω | 86.09 Ω |
| Coax and pin over infinite plane | 6.95 Ω | 104.19 Ω |
| Coax and pin over disk | 6.74 Ω | 195.20 Ω |

The disk brings the model closer at five of the twelve curve A heights.
The mean improves only slightly. On the diameter sweep all three models
give negative X at every measured zero. The narrowest antenna contributes
strongly to the last column. At diameter 0.5° the disk gives −550.12 Ω
at the reported height. The largest complex change in the six mesh
checks is 0.026 Ω, also at this station. At the printed 100° example,
both changes are smaller than 0.001 Ω.

The [height scan](height.md) locates the actual downward crossing
for each feed and surface. An independent [reference-plane test](peak.md)
uses the peak resistance reported for three of these cylinders. On
all three, translating the coaxial disk result to force a zero at the
measured height would put its resistance above the measured peak.
That conclusion persists at both neighboring heights.

## Reproduce

Run from the checkout. All four saved comparisons need only standard Python.
New calculations require the project environment with NumPy and
PyTorch. The commands below leave the saved results intact.
To check a subset, append the names to the comparison command as
`--group york --group hynes`, for example.

```sh
python -S -m research.validation.coaxial.compare
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
for group in york hynes belgrade brown
do
    python -m research.validation.coaxial.predict "$group" > "$out/$group.csv" || break
done
python -S -m research.validation.coaxial.compare --folder "$out"
python -m unittest tests.axial.test_monopole
```

The [unit tests](../../../tests/axial/test_monopole.py) also check the
first coaxial cutoff against the Bessel equation, compare with a
separate integral equation and an explicit length of cable, translate
the terminal with the lossless line equations, and integrate the field
of a displaced electric current element with known phase.
