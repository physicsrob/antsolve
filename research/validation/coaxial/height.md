# Upper resonance of a flat-ended cylinder on a coaxial pin

The [screen study](README.md#a-projecting-pin-and-a-flat-metal-base)
evaluated the reactance at the top height read from Brown and
Woodward's Fig. 5. A few centimetres can represent hundreds of ohms
near a narrow peak. This follow-up asks where the predicted reactance
actually passes through zero. The earlier results and the measurements
are known.

## Geometry and comparison fixed before the new height scans

Use the [same ten diameters and solid trace](../expanded/metal.md#vary-the-diameter)
and the [same coaxial pin](predict.py) as in the previous comparison.
First use the circular screen of radius 1.8288 m, then hold the entire
feed fixed and use an infinite conducting plane. The authors laid a
wire mesh on the earth, as described on [p. 257](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=83).
Use perfect metal, air inside the line and air below the disk. The
aperture model omits the soil, screen weave and exterior of the feed
line. The reference plane stays at the surface.

* Apply the [original search](../expanded/pipes.py) on each surface.
  At 60 MHz scan the electrical top height from 66° through 198° every
  6°. Bisect each interval where X falls from nonnegative to negative
  12 times. Evaluate once at the midpoint of the final bracket. Keep
  missing and multiple brackets visible. Never choose a root by
  looking at its distance from the measurement.
* Use level 1 throughout. At each level 1 crossing, evaluate level 2
  at heights 0.1° to either side to check that a downward crossing
  remains inside that interval. If this fails, inspect that station.
  Every solve must have positive resistance, relative residual below
  0.0001 and relative power discrepancy below 0.001 at order 48.
* Compare mean absolute height differences on the first eight
  diameters, where both original wire solvers bracketed a zero.
  Also show all ten for every model with an unambiguous crossing.
  Report the change due to a finite screen separately from the change
  due to replacing the uniform gap current with the pin and line.
  This additional check leaves the original overview selection intact.

## Measurements and predicted heights

The diameter is given as electrical degrees, as in Fig. 5, and as
millimetres. All heights are centimetres from the screen to the **top**
of the cylinder. The last three columns are three runs of Antsolve.
The [wire results](../expanded/metal.md#vary-the-diameter) and [report
data](../publication/README.md#html-and-data) include NEC-2, OpenNEC
and the extended NEC-2 wire kernel.

| D | Diameter, mm | Measured | Gap over plane | Coax over plane | Coax on disk |
|---:|---:|---:|---:|---:|---:|
| 0.5° | 6.9 | 227.5 | 223.5 | 220.9 | 217.8 |
| 1° | 13.9 | 221.4 | 216.3 | 214.8 | 211.8 |
| 2° | 27.8 | 211.0 | 204.8 | 204.1 | 201.8 |
| 3° | 41.6 | 201.5 | 194.8 | 194.3 | 192.7 |
| 4° | 55.5 | 193.1 | 185.5 | 185.1 | 184.4 |
| 5° | 69.4 | 185.0 | 176.7 | 176.4 | 176.7 |
| 6° | 83.3 | 177.8 | 168.5 | 168.2 | 169.6 |
| 7° | 97.2 | 170.4 | 160.7 | 160.4 | 163.0 |
| 8° | 111.0 | 163.1 | 153.2 | 152.9 | 156.8 |
| 9° | 124.9 | 155.0 | 145.9 | 145.6 | 151.1 |

| Mean absolute height error | NEC-2 | OpenNEC | Gap over plane | Coax over plane | Coax on disk |
|---|---:|---:|---:|---:|---:|
| First eight | **4.9 cm** | **4.9 cm** | 7.11 cm | 7.95 cm | 8.74 cm |
| All ten | — | — | **7.59 cm** | 8.32 cm | 8.01 cm |

The primary wire results have 12 segments in the body. At 16 segments
both first-eight means rise to 7.8 cm. The two wire programs miss a
bracket on the last diameter in the primary scan. Their means over
all ten are undefined. All means use the unrounded readings.

Changing just the gap to the pin and coax **lowers** every predicted
height, by 0.29 to 2.62 cm. With that same feed, changing the plane
to the disk lowers the crossing by 3.12 cm on the thinnest cylinder
and raises it by 5.51 cm on the thickest. All three Antsolve calculations
predict heights below the measured trace throughout. Relative to the
gap, the disk gives a smaller absolute error on the four widest rods.
The mean over the first eight increases by 1.63 cm.

This behavior differs from the [fixed-diameter impedance
sweep](README.md#a-projecting-pin-and-a-flat-metal-base), where the
disk reduced the mean error from 7.11 to 6.74 Ω. The impedance sweep
used a much wider cylinder, 286 mm in diameter. A [second check using
the resistance curves](peak.md) finds discrepancies too large to
explain by changing only the reference plane of the feed.

## Numerical checks

Each of the twenty scans found one downward crossing. Each finer
mesh retained a sign change inside ±0.1° (±1.39 mm). The 6° scan can
miss two closely spaced crossings. The bisection half-width is
0.0007325°, about 0.0102 mm. It describes the search on a given
mesh. Neither that width nor the power check measures the uncertainty
in the physical heights.

| Coaxial model | Solves | Max relative residual | Max power discrepancy | Max absolute X/R at crossing |
|---|---:|---:|---:|---:|
| [Plane](height-plane.csv) | 380 | 6.53 × 10⁻⁸ | 6.64 ppm | 2.99 × 10⁻⁵ |
| [Disk](height-disk.csv) | 380 | 6.62 × 10⁻⁸ | 4.76 ppm | 5.11 × 10⁻⁵ |

## Reproduce

The [replay](height.py) follows all 760 recorded trials in order.
It checks the direction of every bracket, all bisection steps, mesh
levels, resistance, residual and power balance. Run from a checkout
with standard Python.

```sh
python -S -m research.validation.coaxial.height
python -S -m unittest research.validation.coaxial.test_height
```

For fresh calculations use the Antsolve Python environment.

```sh
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in disk plane
do
    python -m research.validation.coaxial.height --solve "$s" > "$out/height-$s.csv" || break
done
python -S -m research.validation.coaxial.height --folder "$out"
```
