# Monopoles on finite conducting disks

[Hynes and Vaughan, Table 2 and Figure 8](https://doi.org/10.1029/2024RS008068)
and the [analyzer files](https://doi.org/10.17605/OSF.IO/PKE4B) describe 18
copper rods and screens measured in one chamber. The four 125 mm
measurements were already known to us. We saved predictions for the
remaining **14 configurations before reading their complex reflections**.
The published paper, the apparatus and the earlier data were known.

## Fourteen predictions compared with measurements

Each rod stands at the center of a horizontal copper disk. The measured
quantity is the magnitude of the **50 Ω voltage reflection coefficient**.
We interpolate the real and imaginary parts at the paper's frequency,
then take the magnitude. For instance, 0.25 indicates that 6.25% of
incident power returns to the source. A lossless change in the length
of the matched cable preserves this magnitude.

* **NEC-2 and OpenNEC** use a 15-segment rod driven at its base and a
  connected wire grid in place of the disk. The screen is finite in both
  models. [The mesh rule](extension.md#finite-grid-nec2dx-and-opennec-models)
  and the choice of the finer grid were fixed in advance. **Both wire
  models fail a power check** described below.
* **Antsolve** uses `DefaultSolver.solve_monopole`. It resolves the circular rod,
  the disk rim and a flush coaxial aperture in an axisymmetric field
  calculation. The assumed pin and inner shield radii are 0.625 and
  2.095 mm, with a lossless fill of relative permittivity 2.1. The model
  uses an ideal, infinitely thin metal screen. Actual disks were 0.8 mm
  thick. We omitted the solder joint, exterior cable, chokes and chamber.
* **Earlier model** is a separate research implementation of the same
  physical approximation. It is shown for reproducibility and excluded
  from the ranking. Both calculations use the same dimensions. Their
  wave speeds differ slightly.

Dimensions are in mm. Bold marks the smallest distance from the displayed
measurement among the three solvers. The two wire programs tie at this
precision. An error in a reflection magnitude is a dimensionless difference.

| MHz | Rod radius | Length | Disk radius | Measured | NEC-2 | OpenNEC | Antsolve | Earlier model |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 599.6 | 0.5 | 115 | 100 | 0.5538 | 0.5319 | 0.5319 | **0.5567** | 0.5566 |
| 599.6 | 0.5 | 130 | 100 | 0.4662 | **0.4679** | **0.4679** | 0.4612 | 0.4613 |
| 599.6 | 0.5 | 115 | 187 | 0.3292 | 0.2434 | 0.2434 | **0.3397** | 0.3396 |
| 599.6 | 0.5 | 130 | 187 | 0.5421 | 0.5552 | 0.5552 | **0.5392** | 0.5392 |
| 599.6 | 0.5 | 115 | 300 | 0.2088 | 0.2361 | 0.2361 | **0.2129** | 0.2128 |
| 599.6 | 0.5 | 130 | 300 | 0.3579 | 0.3151 | 0.3151 | **0.3324** | 0.3325 |
| 599.6 | 0.5 | 115 | 450 | 0.2874 | 0.1694 | 0.1694 | **0.2901** | 0.2900 |
| 599.6 | 0.5 | 130 | 450 | 0.4667 | **0.4708** | **0.4708** | 0.4607 | 0.4608 |
| 855.6 | 0.35 | 80.5 | 450 | 0.2891 | 0.2437 | 0.2437 | **0.3059** | 0.3058 |
| 855.6 | 0.35 | 87.5 | 450 | 0.2751 | 0.2533 | 0.2533 | **0.2565** | 0.2566 |
| 855.6 | 0.35 | 91 | 450 | 0.3907 | 0.4094 | 0.4094 | **0.3918** | 0.3919 |
| 1199.2 | 0.25 | 57.5 | 450 | 0.2490 | **0.2250** | **0.2250** | 0.2894 | 0.2893 |
| 1199.2 | 0.25 | 62.5 | 450 | 0.2822 | 0.2557 | 0.2557 | **0.2648** | 0.2649 |
| 1199.2 | 0.25 | 65 | 450 | 0.3952 | 0.4112 | 0.4112 | **0.4011** | 0.4012 |
| Mean absolute error | | | | | 0.03337 | 0.03337 | **0.01140** | 0.01134 |

At 599.6 MHz the 130 mm rod reflects less than the 115 mm rod on the
smallest disk. That ordering reverses on all three larger disks. All
three solvers predict the reversal. For the 115 mm rod the measured
minimum occurs with the 300 mm disk. Both wire models put it at 450 mm.
Antsolve places it at 300 mm. For the 130 mm rod all three locate the
minimum at 300 mm.

### Absolute errors by rod radius

Each cell gives the median and maximum. The rod radius, lengths and
frequency all change between groups. This experiment cannot isolate a
radius effect.

| Radius (mm) | Cases | NEC-2 | OpenNEC | Antsolve | Earlier model |
|---:|---:|---:|---:|---:|---:|
| 0.50 | 8 | 0.02460 / 0.11798 | 0.02460 / 0.11799 | **0.00452 / 0.02544** | 0.00443 / 0.02537 |
| 0.35 | 3 | 0.02183 / 0.04540 | 0.02183 / 0.04541 | **0.01679 / 0.01862** | 0.01669 / 0.01852 |
| 0.25 | 3 | 0.02397 / **0.02649** | 0.02398 / **0.02649** | **0.01738** / 0.04043 | 0.01728 / 0.04033 |

Antsolve's largest discrepancy is on the 57.5 mm rod. On the three thinnest
rods the mean errors are close, 0.02123 for Antsolve and about 0.02216 for
the wire programs. One campaign cannot establish accuracy across other
feeds and disk shapes.

### Dependence on the reference plane

We also convert complex reflection to impedance with a 50 Ω reference.
The original correction multiplies each complex measurement by
$e^{+4\pi j f d /c}$ using its signed published distance, with velocity
factor one. We report that choice first and apply each alternative to
every measurement. Choosing a separate delay for each case would hide
errors. The table gives **mean absolute complex error, mean signed
resistance error and mean signed reactance error**, in Ω. Signed errors
are prediction minus measurement.

| Correction | NEC-2 | OpenNEC | Antsolve | Earlier model |
|---|---:|---:|---:|---:|
| Published distance, positive exponent | 8.96 / +7.18 / +2.13 | 8.96 / +7.18 / +2.13 | **2.71** / +1.02 / +0.39 | 2.72 / +1.03 / +0.40 |
| None | 8.03 / +6.55 / +1.44 | 8.03 / +6.55 / +1.45 | **1.60** / +0.40 / −0.30 | 1.60 / +0.40 / −0.28 |
| Reversed | 7.10 / +5.83 / +0.78 | 7.10 / +5.83 / +0.78 | **1.34** / −0.33 / −0.96 | 1.33 / −0.32 / −0.95 |

For example, on the 65 mm rod Antsolve misses the magnitude by only
0.0059. With the original delay its resistance and reactance errors
are +6.81 and +5.13 Ω. The measurements alone leave substantial
uncertainty about the comparison plane.

### Energy, mesh and feed controls

[All 56 wire screens](grid.csv) miss the 1% energy criterion for a
lossless antenna. The integrated power gain accounts for **79.26–92.89%**
of input power on the primary screens and 77.46–91.27% on the coarser
screens. Doubling both angular steps changes any ratio by less than
0.00013. For each program, refining the grid changes complex impedance
by more than 1 Ω in eight cases and reflection magnitude by more than
0.01 in five. Nine exceed one or both thresholds. The largest changes
are 6.06 Ω and 0.0563. The programs agree to 0.0023 Ω with each other
on the same geometry. That agreement does not resolve the common
energy discrepancy.

Across the [70 Antsolve calculations](default.csv) the maximum relative
power imbalance is 0.0000054 and the maximum relative algebraic residual
is 0.00000011. Relative to the prescribed calculation, these are the
largest changes across the 14 rods.

| Change to Antsolve | Max change in Z (Ω) | Max change in magnitude | Mean absolute magnitude error |
|---|---:|---:|---:|
| Refine the mesh once | 0.00115 | 0.000006 | 0.01140 |
| Match the pin to the rod, preserving coax radius ratio | 0.344 | 0.00204 | 0.01188 |
| Use the filename frequency for both solve and measurement | 0.938 | 0.00663 | 0.01131 |

In particular the paper's 855.6 MHz group uses filenames marked 857 MHz.
The mean magnitude error in those three cases changes from 0.01215 to
0.01206. The table frequency remains primary. In the [infinite-plane
controls](plane.csv) the finite screen is absent. The respective mean
errors are 0.05968, 0.05968 and 0.05999 for NEC-2, OpenNEC and Antsolve.
Those controls cannot predict any variation with disk size.

## Four previously measured 125 mm rods

For this comparison we use the [earlier measurements and positive
exponent convention](../../../experiments/lab/screen/bare.md). These
rods have 0.5 mm radius and were measured at 599.6 MHz. Values are
physical monopole impedances in Ω. The [wire grids](open-grid.csv)
and [Antsolve circular screens](../coaxial/hynes.csv) follow the same
model choices as above. The two studies share a laboratory.

| Disk radius (mm) | Measured | NEC-2 | OpenNEC | Antsolve |
|---:|---:|---:|---:|---:|
| 100 | 23.00 + j10.94 | 25.50 + j14.25 | 25.50 + j14.25 | **23.64 + j12.29** |
| 187 | 34.18 + j35.37 | 40.10 + j40.81 | 40.10 + j40.81 | **33.90 + j34.60** |
| 300 | 54.20 + j21.98 | 58.67 + j15.35 | 58.67 + j15.35 | **52.39 + j19.06** |
| 450 | 38.90 + j29.16 | 48.91 + j33.93 | 48.91 + j33.93 | **38.76 + j28.57** |
| Mean absolute error | | 7.81 | 7.82 | **1.59** |

With no translation the three errors become 7.84, 7.84 and 1.19 Ω.
With the reversed translation they are 7.90, 7.90 and 1.29 Ω.

### Wire calculation on the same geometry

On the 100 mm disk we also supplied the same connected wire grids and
base drive to [Antsolve's wire solver](matched.csv). This separates the
effect of changing wire solver from the combined effect of changing
the disk and feed models. The last number in each cell is radiated
power divided by accepted power. The target is 100%.

| Segments | NEC-2 (Ω, %) | OpenNEC (Ω, %) | Antsolve wire (Ω, %) |
|---:|---:|---:|---:|
| 191 | 26.25 + j15.76, 91.091 | 26.25 + j15.76, 91.088 | 24.08 + j16.59, **100.005** |
| 319 | 25.50 + j14.25, 92.809 | 25.50 + j14.25, 92.808 | 23.79 + j14.96, **99.996** |

Antsolve warns about close conductors on both grids. Even on the finer
grid, the reactance is 4.01 Ω high. Agreement with the energy identity
can coexist with the wrong input impedance. The coaxial calculation
resolves the solid disk and the aperture together. These results cannot
assign the remaining difference to either change alone.

## Evidence and reproduction

The [plan](protocol.md) and [research predictions](predictions.csv)
were saved at `a67eccc` and `266651b`. The [extension](extension.md)
preserves the physical models and scoring rules. Commits `4470375`
and `3922660` saved the public API and wire predictions. We verified
the [file identities and offsets](reserve.csv) at `6fde8e6`. Only then
did we open the 14 files and save the [two frequency brackets](samples.csv)
per file at `08d01fd`. The printed 1.286 wavelength disk corresponds
to an entry marked 1286 in the offset file, as recorded before scoring.

Run these from the checkout. The first two commands need only standard
Python. The export contains 14 groups of 19 predictions and controls.
Each row carries signed component errors for all three delay conventions.
The group identifier is the OSF file ID. The 266 rows represent 14
geometries. A blank power column means the corresponding diagnostic
was not recorded. `power_ratio` and `coarse_power_ratio` use the two
angular strides, while `power_defect` is the total power ratio minus one
in the axisymmetric calculations.

~~~sh
python -S -m research.validation.monopole.score
python -S -m research.validation.monopole.score --csv > disk-comparisons.csv
python -S -m research.validation.monopole.samples .build/hynes --fetch > brackets.csv
~~~

The last command verifies the public files by SHA-256 before extracting
the complex samples. Omit `--fetch` to reuse the cache. For fresh solves,
set `ref` and `onec` as in the [build instructions](../expanded/replay.md#executables)
and use the project environment with SciPy. The last command solves
both full wire grids and can take several minutes.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.monopole.predict > research.csv
python -m research.validation.monopole.default > default.csv
python -S -m research.validation.monopole.default --native "$ref" "$onec" > plane.csv
python -S -m research.validation.monopole.grid --native "$ref" "$onec" > grid.csv
python -S -m research.validation.monopole.open_grids --native "$ref" "$onec" > open-grid.csv
python -m research.validation.monopole.open_grids --same-grid > matched.csv
~~~
