# Conductors, feeds and surroundings

[Comparison guide](README.md) · [Antenna CSV](comparisons.csv) · [Reproduction](replay.md)

## Cylinders over a screen

Brown and Woodward, [*Experimentally Determined Impedance Characteristics
of Cylindrical Antennas*, pp. 257–262](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=83),
measured at 60 MHz over a circular screen 12 feet in diameter. In the
paper's notation A is the electrical height from the ground plane to
the **top**, D the diameter and H the clearance of the metal base above
the screen. Multiply degrees by $λ/360$ to get metres. We used the NEC
convention of 299.8 Mm/s. One degree is about 13.88 mm.

The authors give H = 1°, a 0.25 inch inner conductor diameter and
0.785 inch inside diameter of the outer conductor. Keep the actual
6.35 mm pin diameter. Approximate the screen by an infinite conductor
and omit the aperture and line below it. The authors also compared
open and closed tops, with no observed change in impedance in their
test. These data cannot tell us how currents flow inside an open pipe.

* [Wire runs](pipes-native.csv) use a single driven segment from the
  ground to the flat base followed by a vertical conductor of radius
  D/2. The wire has no explicit flat base. [NEC-2's guidance](https://www.nec2.org/part_3/secii.html)
  warns about abrupt radius changes and the interval length relative
  to radius. `EK` changes the thin-wire kernel. The junction remains
  a change in radius. The incoming geometry is identical for OpenNEC.
* [Antsolve](pipes-default.csv) uses the cylindrical [`AirGap`
  formulation](../../../docs/insulation.md). Reflect in the ground
  plane, solve a dipole of length 2A and radius D/2 with a gap 2H,
  then halve the impedance. The imposed current fills a circular
  area of radius 3.175 mm. That idealized source differs from an
  excitation on a wire pin. Levels 1 and 2 control numerical resolution.
* The [digitized observations](brown.csv) come from printed traces.
  We knew the example on p. 261 and tried an Antsolve solve there before
  selecting the full sweep. We supplied no reactance correction or
  fitted feed dimensions.

### Vary the diameter

In [Fig. 5](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=85)
read the **solid** curve at D = 0.5°, 1° and each subsequent whole
degree through 9°. The dashed curve removes an estimated base reactance.
We want the actual impedance, including that reactance. This crossing
is where X decreases through zero near the resistance maximum, higher
in electrical length than the first quarter-wave resonance.

Keep 12 body segments at each height A, then repeat with 16 segments.
Scan A = 66° through 198° at 6° intervals. Bisect every descending
sign change 12 times, and retain the reactance at the measured height
even when the scan finds no crossing. Antsolve uses level 1 for the
crossings and both levels at the measured heights. The scan interval
can miss closely spaced crossings. A blank in this table means that
the scan did not bracket one.

| D (degrees) | Measured A | NEC-2 | OpenNEC | NEC-2 EK | Antsolve |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 163.9 | 161.5 | 161.5 | 161.5 | 161.1 |
| 3 | 145.2 | 143.1 | 143.1 | 143.1 | 140.3 |
| 6 | 128.1 | 122.9 | 122.9 | 122.0 | 121.4 |
| 8 | 117.5 | 105.9 | 105.9 | 101.5 | 110.4 |
| 9 | 111.7 | | | | 105.1 |

The first eight stations through D = 7° have crossings in every
variant. Mean absolute height errors on these eight are 3.51° with
NEC-2 and OpenNEC, 3.92° with EK and 5.12° with Antsolve. With 16
body segments the two wire results move to 5.65° and EK to 6.67°.
Antsolve puts all ten crossings too low. At D = 8° NEC-2 moves from
105.9° to 96.4° and EK loses the crossing. This experiment shows why
a thickness cutoff alone cannot grade an antenna model.

### Hold the diameter at 20.6 degrees

Read **curve A** in [Figs. 13 and 14](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=87)
at 12 heights, A = 20° to 240° in steps of 20°. For A = 100° take the
authors' printed 42 − j39.5 Ω. B through D use other feed arrangements
at 540 MHz, E is calculated. We use none of those curves.

| Representation | A = 100°, first run | A = 100°, second run | Mean absolute impedance difference, first / second (Ω) |
|---|---:|---:|---:|
| NEC-2 stepped wire | 391 − j397 | 296 − j1201 | 371 / 1049 |
| OpenNEC stepped wire | 391 − j397 | 296 − j1201 | 371 / 1049 |
| NEC-2 EK | 344 − j385 | 146 − j814 | 346 / 695 |
| Antsolve, flat ends | 27.76 − j35.45 | 27.76 − j35.44 | 7.11 / 7.11 |

Use max(1, round((A−1)/24)) body segments and double that count in
the second run. At A = 100° this means four and eight segments.
The radius jumps by a factor of 45. The instability is itself the
finding. The numbers are unsuitable as estimates of typical wire errors.

**Surface check.** Can the wire programs do better if we describe
the base explicitly? Both [NEC2DX](cylinder.csv) and [OpenNEC](onec-cylinder.csv)
also accept a closed conducting surface. The [patch generator](cylinder.py)
gives the cylindrical wall its outward radial normals, both disks
their outward axial normals, and the central wire its own attachment
at the center of the bottom face. Verify total area and the additional
three patches after the contact split. Use 12 and 16 cells around the
wall, respectively two and three rings around each central patch,
and axial pitch about 1.5 times the arc pitch. At A = 100°, these
give 189 and 341 patches. NEC-2 moves from −1.26 + j78 to 6.65 + j221 Ω,
and OpenNEC behaves similarly. All twelve coarse resistances are negative.
These two attempted meshes fail. A different surface discretization or
connector model might work.

### Reproduce the trace readings

From the complete April 1945 issue, use Poppler and pixel coordinates
referenced to the top left of each crop.

```sh
pdftoppm -singlefile -f 85 -l 85 -scale-to 4100 -x 242 -y 1188 -W 1185 -H 973 -png issue.pdf fig5
pdftoppm -singlefile -f 87 -l 87 -scale-to 5200 -x 2060 -y 3550 -W 1550 -H 800 -png issue.pdf fig13
pdftoppm -singlefile -f 88 -l 88 -scale-to 5200 -x 295 -y 365 -W 1600 -H 1300 -png issue.pdf fig14
```

In Fig. 5 the 1° tick is at x ≈ 580 with 258 pixels per decade.
Rows 38 and 840 represent A = 180° and 110°. In Figs. 13–14 use
the vertical grid lines at the specified heights. With $f=A/240$,
the zero rows are about $615+12f$ for R and $267-2f$ for X. The
[reader](pipes.py) uses 561 pixels per 200 Ω and 285 pixels per
100 Ω. Allow several pixels of stroke and tick uncertainty. Five
vertical pixels correspond to 0.44° or roughly 1.8 Ω. A horizontal
tick error on the steep part of Fig. 5 can matter more. At the shortest
height the resistance trace meets the axis. Its recorded 0 Ω only
means it is unresolved on this graph.

## Wire on a box

[Bhattacharya, Long and Wilton](https://doi.org/10.1109/TAP.1987.1144172)
measured the admittance of a 60 mm long, 0.8 mm radius monopole on a
100 mm metal cube. The wire is centered or offset diagonally by 51.5 mm.
We use G. J. Burke, *NEC-5 Validation Manual*, LLNL-SM-791163 (2019),
Section 3.1, Figs. 3.1.3–4, printed p. 33 (PDF p. 35). Burke read the
measurements from an earlier graph. We sample his [red replot](../../../compatibility/validation/box_points.py)
and [green and blue predictions](manual.py) independently. Interpolate
the drawn calculations at the eight measurement frequencies per
position using each panel's own tick marks. Round to 0.1 mS.
The author did not supply the original complex samples or reading errors.

| Mean distance to measurement (mS) | Center | Offset | Both |
|---|---:|---:|---:|
| NEC-2 | 22.07 | 6.19 | 14.13 |
| OpenNEC | 22.08 | 6.19 | 14.14 |
| NEC-5 model 1, published | 12.38 | 3.21 | 7.80 |
| NEC-5 model 2, published | 9.85 | 2.67 | 6.26 |
| Antsolve | 6.73 | 2.01 | 4.37 |

Our runs use 11 × 11 cells on the top and sides and eight wire
segments with a 7.5 mm drive. The [OpenNEC runs](onec-box.csv)
use the same cards. NEC-5 model 1 uses 10 × 10 divisions at the
center with triangles on the top and eight wire segments. Model 2
doubles the centered divisions and segment count. The corner meshes
adapt around the displaced wire. A different feed or mesh can affect
the comparison. See the [matched mesh controls](../paired/README.md#monopole-on-a-box)
and the independent power discrepancy before inferring anything about
efficiency. We did not run a local copy of NEC-5.

## Finite screens

[Mann, Table 2.3](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100)
gives measured resonance frequencies and **equivalent dipole**
resistances for a 6.35 mm diameter rod over a 1.22 m square metal
screen. Use all 12 heights and the reported frequency of each. The
[model](rods.py) uses the full image dipole over an ideal plane.
Take the odd segment count nearest the image length divided by
9.525 mm, and match the span in the axial tube solver.
The actual feed dimensions remain uncertain. We condition on each
measured frequency and compare resistance. The saved residual X is
a diagnostic. We neither divide these image resistances by two nor
claim an independent prediction of the frequency.

| Mean resistance error (Ω) | NEC-2 | OpenNEC | NEC-2 EK | Antsolve |
|---|---:|---:|---:|---:|
| Six shortest | 3.02 | 3.03 | 2.53 | 2.28 |
| All twelve | 13.94 | 13.94 | 13.63 | 13.46 |
| Four longest | 33.46 | 33.46 | 33.24 | 33.09 |

In a [separate finite-element study](../york/README.md), replacing
the infinite ground by an equal-area disk cut the last error from
33.2 to 3.9 Ω in that model. It also made the six shortest cases
worse. The screen and its edges deserve attention before tuning
the wire radius.

## Other wire experiments

The [paired study](../paired/README.md) preserves the geometry,
feeds and reference planes. [OpenNEC and EK reruns](replay.py)
share those generators. Keep each observable separate.

* **Arrays.** [NBS TN 688](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17)
  measured gain relative to a folded dipole. Each program supplies its
  own reference. [Beamwidths](beam.csv) use the first crossings 3 dB
  below forward gain on each side, sampled at quarter-degree intervals.
  Hundredth-dB printing changes interpolated angles slightly. The
  [rear-sector comparison](../yagi/sector.md) distinguishes a lobe
  anywhere behind the antenna from the exact back direction.
* **Range.** The [36 scans](onec-scan.csv) retain 12,036 transmitting
  and receiving configurations. Use the smallest loss in each scan
  and the graded arms of the [Fortran comparison](../paired/README.md).
  One receiving position is one calculation. The observed quantity
  is the minimum loss over the scan.
* **Two-wire line.** Use the [five lengths](onec-feeder.csv), 36
  intervals along each leg and the same wave fit as [the original
  comparison](../paired/README.md#two-wire-feed). RMS reflection
  differences are 0.147 for both wire programs, 0.146 for EK and
  0.112 for Antsolve wires. Identical Antsolve tubes give 0.117 with
  uniform circumferential current and 0.089 with orders through 3.
* **Broadband dipole.** On [Hertel's fixture](../dipole/README.md),
  the 66 complex impedance differences average 71.8, 71.8 and
  63.4 Ω for NEC-2, OpenNEC and Antsolve. Mean absolute differences
  in linear broadside gain are 0.085, 0.085 and 0.057. The first
  measured rising X zero is near 948 MHz. The models put it near
  930 MHz.
* **Ground and liquid.** The [graded vertical](../radials/README.md)
  uses the measured radial heights, assumed soil and a 100 mm feed.
  The [six liquid runs](../liquid/README.md) use measured permittivity
  and conductivity above a homogeneous half-space with a 2 mm drive.
  At 900 MHz, replacing head liquid by body liquid changed Z by
  −3.53 − j1.14 Ω measured, −3.50 − j1.76 Ω in Fortran, −3.50 − j1.77 Ω
  in OpenNEC and −3.56 − j1.99 Ω in Antsolve. The 2 mm tank wall
  is absent from these models. The [independent layer check](../liquid/README.md)
  estimates up to 8.32 Ω effect on absolute Z and up to 0.51 Ω on its
  change.
