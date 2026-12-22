# Choosing the default wire solver

**Use Antsolve for new calculations.** On fresh wire geometries it predicted
impedance and fields more accurately than the historical solver at the same
requested segmentation. It also fixed large errors in passive power and
two-port reciprocity that survived the [first integrated formulation](../validation/README.md).
Keep `NEC2()` for an earlier calculation, an exact historical convention or a
second opinion. See [cost and accuracy limits](../../../docs/galerkin.md).

The [predictions and criteria](protocol.md) distinguish the two cylinders
used during development from the eight cases below. All results here use
CPU double precision. These are physical checks, independent of the
[historical report comparisons](../../../docs/validation.md).

## Eight predictions

Use a single 0.5 m tube at 250, 320, 450 and 560 MHz. At 270 and 315 MHz,
place a second passive tube 8 or 16 mm away. The radius is 1 mm and the
total impressed voltage is 1 V over the central 0.5/21 m. Vary the cuts
without changing the drive support. The [spectral reference](../../galerkin/reference.md)
solves for axial sheet currents uniform around each circumference using
global modes and a spectral integral. It has no dependency on Antsolve.
Doubling the basis from 512 to 1,024 modes changed impedance by at most
0.00160% and the field and power readings by less than 0.000001%.

Each entry is the **largest error in percent** over the eight cases.
Use the modulus of complex impedance, the Euclidean norm of two complex
far-field samples together, and the separately integrated sphere power.
Movement compares each middle result with its own refined result.

| Solver and passive cuts per arm / across drive | Impedance | Field | Power |
| --- | ---: | ---: | ---: |
| NEC-2 24 / 3 | 2.318 | 1.493 | 2.918 |
| NEC-2 48 / 6 | 1.501 | 1.466 | 2.881 |
| NEC-2 96 / 12 | 1.867 | 1.591 | 2.798 |
| Antsolve 24 / 3 | 0.0745 | 0.0091 | 0.0162 |
| Antsolve 48 / 6 | 0.0326 | 0.0066 | 0.0099 |
| Antsolve 96 / 12 | 0.0309 | 0.0091 | 0.0102 |
| Antsolve movement | 0.0189 | 0.0026 | 0.0032 |

All eight middle meshes pass the 1%, 1% and 2% targets and the
refinement limits. On every observation where the historical error exceeded
its budget, the new error more than halved and the movement was less than
a quarter of the improvement. Fields and power need not improve monotonically.
Both methods had the same physical inputs. Antsolve adds four cuts at each
free end, so these are not equal-cost solves.

[Independent values](evidence/spectrum.csv) · [All 48 predictions](evidence/band.csv)
· [Development controls](evidence/straight.csv)

At the original development frequency of 299.792458 MHz the [single and
paired cylinders](evidence/straight.csv) were evaluated at six resolutions
from 10/1 to 128/12. At 40/4 the single cylinder gave 0.0024% impedance
error and the 10 mm pair 0.0341%. All three errors stayed below 0.04% on
the four finest meshes. This includes a slight increase in the single
cylinder error after 40/4. These two controls informed the equations.

## Horizontal dipole over ground

The [ground protocol](ground-protocol.md) adds the same horizontal half-meter
tube at 300 MHz over a perfect conductor and over soil. The [second spectral
solution](../../galerkin/earth_reference.md) integrates power into the soil
separately from radiation into the sky. These are the worst percentage
errors on the middle mesh over the three heights.

| Ground and method | Complex impedance | Complex field | Air power |
| --- | ---: | ---: | ---: |
| Perfect, Antsolve | 0.0042% | 0.0031% | 0.0045% |
| Perfect, NEC-2 | 4.06% | 4.25% | 8.68% |
| Sommerfeld, Antsolve | 0.056% | 0.055% | 0.095% |
| Sommerfeld, NEC-2 | 5.06% | 5.34% | 10.84% |
| Reflection approximation, Antsolve | 11.98% | 11.74% | 2.94% |
| Reflection approximation, NEC-2 | 12.76% | 13.29% | 11.71% |

The [first run](evidence/earth-before.csv) missed the Sommerfeld budgets.
At 500 mm the impedance error was 1.18% and air power error was 2.02%.
The image lay beyond the range of the ground table. Refining the wire
converged to the Norton approximation. We replaced that term for elevated
pairs with a [Weyl integral](spectrum.md). At the same height, impedance
moved from 79.976 + j39.340 Ω to 81.029 + j39.202 Ω. The reference is
81.032 + j39.203 Ω.

In the [second run](evidence/earth.csv), all perfect-plane and Sommerfeld
cases passed. The largest changes on refinement in those six cases were
below 0.008% in impedance and 0.011% in air power. The reflection
approximation still misses the impedance of the lowest wire by 12%.
The test that drove the fix is now a regression case. It is no longer
an unseen prediction. To repeat the checks, run
`python -m experiments.galerkin.earth_reference` in the SciPy environment
and `python -m experiments.solvers.default.earth` in the PyTorch environment.

### Eight more predictions

We froze the spectral calculation before specifying [eight new
combinations of height and material](ground-protocol.md#predictions-after-selecting-the-spectral-integral).
The tube and frequency stayed fixed. The heights range from 55 to 900 mm,
with three synthetic media. The [independent estimates](evidence/earth-additional-reference.csv)
moved by less than 0.00006% on doubling the modes and increasing angular
orders. The [48 solves](evidence/earth-additional.csv) use the same mesh
ladder and budgets as before.

| Worst of eight | Complex impedance | Complex field | Air power |
| --- | ---: | ---: | ---: |
| Antsolve | 0.015% | 0.015% | 0.008% |
| NEC-2 | 4.31% | 4.50% | 9.20% |

All eight Antsolve cases passed. The largest change on refinement was below
0.013%. The difference between the remaining power and independently
calculated soil flux was at most 0.032% of reference input power. Those
are tests of this tube and half-space model. They do not calibrate the
ground at any particular installation. Append `--additional` to both
commands above to repeat the calculation.

## Wire equations

The solver uses three local currents, `1`, `sin(ks)` and `cos(ks) − 1`.
A compact [sinusoidal basis](../../../antsolve/solvers/sinusoidal.py) ties the
pieces together at junctions. Its free ends have zero current at the rim.
Current continuity and a radius-dependent slope relation determine the
adjoining pieces. The port current is the length-weighted mean over the
impressed field. Use identical weights to drive and measure an interval.

1. [Resolve the ends](../../../antsolve/solvers/ends.py) with cuts at 1/256,
   1/64, 1/16 and 1/4 of the adjacent child length. At a branch or a turn
   of at least 45 degrees the distances are 1/32 through 1/2 in powers of
   two. Keep these fractions and the original source extent fixed.
2. Use [analytical boundary terms](../../integration/README.md) and
   pair-specific quadrature for the reduced wire Green function. At
   a change in radius subtract the artificial jump in receiver-end potential
   before reciprocal averaging. Interior end terms then cancel by current
   continuity. The independently integrated tests exercise all three local
   currents and both ends.
3. Add a [short-range surface correction](../../../antsolve/solvers/integrals/cylinder.py)
   to the static part of the potential acting on currents and charges. For
   coaxial rings the angular mean is the reciprocal arithmetic-geometric
   mean of the two extreme distances. Near a singularity, integrate the
   axial overlap analytically for coaxial intervals. For smooth, separated
   rectangles use tensor Gauss quadrature. Guard both separation and
   electrical length. If the rectangle crosses an edge of the radial taper,
   keep the graded rule unless the combined half lengths are less than
   1/32 of the taper width. In that short case use at least 12 points
   per axis. Compare values and derivatives against 32 points per axis.
   Off axis, retain transverse terms through second order, or fourth order
   with `EK`. Fade the correction smoothly between 8 and 24 times the sum
   of the radii. The radiation model still uses line currents.
4. For electrically tiny pairs, evaluate the radiating part of the dyadic
   from the series for `(I + grad grad) sinc(R)` in radian coordinates
   through order eight. This avoids subtracting nearly equal endpoint
   terms. The [small-loop tests](../../../tests/test_solver_radiation.py)
   include resistances around 2 × 10⁻¹⁸ Ω. No estimated radiation power
   is fed back into the impedance.

An [independent check](../../../tests/test_solver_cylinder.py) integrates ring angle
and both axial coordinates on self and joined intervals. It exercises all
nine terms, reversal, unequal radii and a shape derivative. A separate
double angular sum checks the second and fourth moments for skew rings.
The [hypersensitive line-kernel cases](../validation/README.md#straight-wires)
motivated these choices. Independent checks matter because a symmetric
matrix alone guarantees neither a good impedance nor convergence to the
correct physical model.

## Large wire grids

Let `T` map the wire coefficients to three local basis weights on each
interval, and let `H` contain the nine interactions for each pair. For
blocks of intervals `I` and `J`, accumulate `T_Iᵀ H_IJ T_J` into the
global matrix. Each local basis has real coefficients. The transpose
uses reciprocity without complex conjugation of the field. Include every
spline meeting a block, including those centered just outside it.
The [implementation](../../../antsolve/solvers/integrals/blocked.py) stores
the spline support and the mean-current map sparsely. It computes only
the upper triangle and reflects the off-diagonal blocks.

The current implementation uses 256-interval blocks from 2,048 internal
wire intervals upward on unloaded wires in free space or over a perfect
conductor. It requires fixed geometry without active derivatives, equal
radii at each junction and no explicit `KH` switch, surface patches or
charge-discontinuity columns. Disconnected wires can have different
radii. Other problems retain the full assembly. The [comparison test](../../../tests/test_solver_blocked.py)
forces much smaller blocks on a four-way junction. It checks ordinary and
extended kernels, a perfect image, a two-port drive, plane-wave incidence,
a saved factorization and the unblocked path for radius steps and gradients.

The final complex matrix still uses 16 bytes per coefficient pair.
Allow space for the factors, field work and any derivative history as
well. Count intervals after end and corner refinement. The interpreter’s
4,096 input unknowns do not bound the memory of a solve. On the largest
[public replay](#public-models), 15,149 internal wire intervals required
about 7.2 GiB of peak process memory for the three-frequency program.

An electrically long interval also needs extra quadrature panels.
[Long-pair integration](../../../antsolve/solvers/integrals/pairs.py) works
in batches of at most 32,768 panel pairs inside a wire interaction tile.
A batch boundary may bisect one pair. This preserves the source span and
the current unknowns. On the three public cases that required splitting,
the earlier runs reached at least 7.9, 11.5 and 13.2 GiB. With the limit
the peaks were 1.45, 1.36 and 1.31 GiB respectively. Action counts, field
point counts and the two sphere integral errors were unchanged at the
precision in [the recorded output](evidence/programs.csv). These are
forward solves. A derivative can retain data from many batches.

## Feeder and bends

Place two 1 mm-radius wires 50 mm apart over a 14 m run to a 20 m doublet.
At 7.1 MHz, the 25 requested segments become 72 internal intervals. The
input power is 179.190 µW. In one-metre cubes the errors are −0.68524 µW
around the passive bends and −0.03246 µW around the drive. The previous
line calculation gave +60.78 µW at the bends.

For a similar number of unknowns, compare the upper boxes with half-sides
of 0.17 and 0.47 m. The previous calculation at 97 uniform intervals gave
+17.01% and −5.79%. Grading that same budget at both ends gave +0.25%
and +0.06%. Antsolve at 96 internal intervals gave +0.21% and −0.18%.
This isolates the important contribution of cut placement.

The [expanded check](evidence/feeder.csv) also tests 100 mm spacing and a
75 mm line with 11.5 and 8.5 m arms at 7.2 and 14.15 MHz. Use rectangular
and cubic boxes, always removing the metal disks. Subtract the input work
only where the drive is enclosed. Raising the surface/field integration
orders from 16/12 to 24/18 moved a residual by at most 0.000006 percentage
point. The entries below are the largest absolute residuals across the
chosen boxes, as percentages of accepted power.

| Requested | Internal | Bends | Drive |
| ---: | ---: | ---: | ---: |
| 25 | 72 | 0.3824% | 0.3793% |
| 49 | 96 | 0.3618% | 0.0693% |
| 97 | 144 | 0.4324% | 0.0241% |
| 193 | 240 | 0.2271% | 0.0234% |

These sampled regions do not bound every possible local error. The
[public diagnostic](../../../antsolve/design/diagnostics.py) uses a separate
charge and vector potential calculation with endpoint terms. Its
[tests](../../../tests/test_solver_flux.py) compare the fields with the direct
dyadic integral and check signed flux at both ends of this feeder.

## Would a wider feed line raise the resistance?

On the [routed doublet](../../../examples/routed_doublet.py) at 7.1 MHz,
widen the line from 100 to 101 mm. Move each conductor and its arm out by
0.5 mm. Keep both arms 10 m long and span the new gap with the voltage
source. Over soil (relative permittivity 13, conductivity 0.005 S/m),
Antsolve predicts a **0.196 Ω decrease** in feed resistance. NEC-2 predicts
a **0.625 Ω increase**. Both of these results use simple reflection
and 49 requested segments.

The [same change](evidence/widening.csv) gives opposite advice with
Sommerfeld ground, over a perfect conductor and in free space. In the
last two cases the antenna is lossless and there is a second way of
calculating resistance. Integrate radiated power and divide twice that
power by the squared magnitude of the peak feed current. Each entry
below is the change in ohms when widening the line by 1 mm.

| Free space | Requested segments | From feed voltage and current | From pattern and current |
| --- | ---: | ---: | ---: |
| NEC-2 | 49 | +0.5172 | −0.0287 |
| NEC-2 | 98 | +0.4939 | −0.0301 |
| Antsolve | 49 | −0.1775 | −0.1775 |
| Antsolve | 98 | −0.1774 | −0.1774 |

The two calculations must agree by conservation of energy. On the
original 49-segment layout the historical solution radiates 121% of its
input power. Doubling the cuts reduces that ratio to 111%. Antsolve
balances to within 0.000001% on both meshes. This gives a reason to
trust the direction of the change, without claiming a measured value
for a real line. Above soil a balance needs the energy entering the
ground as well.

**Do the gradients survive a change in cuts?** On the same antenna
over soil with simple reflection, we differentiated the complex input
impedance with respect to the common arm length and the spacing separately.
The [two meshes](evidence/trimming.csv) have the same physical spans and
use twice as many cuts on both the wires and the drive. The table gives
the magnitude of the difference between the two complex derivatives
as a fraction of the finer result.

| Parameter | NEC-2 | Antsolve |
| --- | ---: | ---: |
| Length of both arms | 12.19% | 0.0114% |
| Wire spacing | 7.98% | 0.0055% |

At fixed cuts both solvers closely reproduce their own centered
differences. The largest relative discrepancy on the smaller steps
(±0.25 mm on each arm or ±0.025 mm in spacing) was 2.82 × 10⁻⁶ for
NEC-2 and 3.07 × 10⁻⁸ for Antsolve. Checking only those differences
would miss the disagreement in the physical prediction. The
[release test](../../../tests/test_release_examples.py) also compares
the spacing derivative of feed resistance with independent power
integrals at two nearby spacings in free space.

```sh
python -m experiments.solvers.default.trimming
python -m experiments.solvers.default.trimming --ground
```

## Wire fields from the feed to the tip

The same projected current can be checked two ways. Antsolve integrates the
[vector potential and line charge](../../../antsolve/kernels/exterior.py),
including both endpoint charges of every interval. For an interval centered
at zero, evaluate the current as
`(a + c) + b sin(ks) − 2c sin²(ks/2)`. This keeps small currents near a rim
when the constant and cosine coefficients are large and opposite. The
[independent calculation](../../galerkin/flux.py) integrates the original
electric dyad and the curl of the Green function. Substituting
`s = z + ρ sinh(u)` resolves the rapid change near the observation point.

The [scan](evidence/wire-fields.csv) uses two 25 cm arms of 1 mm radius
in free space, with opposite drives and 5, 11, 31 or 71 segments per arm.
For each mesh, sample 242 axial positions around the feed and tip, at six
distances from the axis between 1.01 mm and 55 mm. The worst relative
complex vector errors across all 5,808 points were 1.77 × 10⁻¹² for E and
2.53 × 10⁻¹⁵ for H. Changing the reference rule from 18 to 26 nodes moved
E by up to 7.64 × 10⁻¹² and H by 9.63 × 10⁻¹⁶. These comparisons hold the
solved current fixed. They test the projection of a line current, without
testing the current solution itself or resolving the interior of a real
conductor. A [separate image test](../../../tests/test_solver_ground.py)
places a probe exactly on the axis of a tilted image, where the actual
wire still contributes a magnetic field.

```sh
python -m experiments.solvers.default.wire_fields
```

## Radius steps and small loops

The [54 work and reciprocity checks](evidence/steps.csv) cover two public
W4RNL taper designs, matched uniform controls and one change of radius at
three locations. Vary the width of the drive, subdivisions and `EK`.
The largest relative transfer difference was below 2 × 10⁻¹³ percent.
The largest relative power imbalance was 0.00330%. Doubling the angular
order changed the ratios by less than 10⁻¹². The tests also recover both
transfer terms through separate in-phase and opposing `EX` drives.

The [235 probes](evidence/manual.csv) use the same hashed decks as the
[Fortran study](../../../compatibility/validation/README.md). All 42 feed
models and eight lossless tapers pass the 0.1% power check. Each of the 33
polygonal loops remains inductive with positive resistance after
[translation](evidence/manual-controls.csv). Where the original reporting
floor permits comparison, the largest error relative to the leading magnetic
dipole term is 0.365%. This is an asymptotic check on lossless polygons.
It does not resolve losses in a physical winding.

## Closely spaced line

The same 235 probes include 144 open-line calculations. Use the slope of
differential admittance over ±250 ppm at 299.8 MHz on two parallel 10 m wires
of diameter 2 mm. Here are the 401-interval results in ohms.

| Axis spacing / diameter | Ideal TEM | Antsolve | Antsolve with EK |
| ---: | ---: | ---: | ---: |
| 1.1 | 53.23 | 101.90 | 99.75 |
| 2 | 158.03 | 167.73 | 167.07 |
| 5 | 275.09 | 276.86 | 276.83 |
| 10 | 359.19 | 359.77 | 359.77 |

Increasing resolution from 201 to 401 intervals changes these estimates by
less than 0.81%. The smallest gap still gives an error of **91%**. The model
cannot redistribute current around a circumference. Finite length and drive
width also differ from the ideal line. Antsolve warns for overlapping parallel
runs separated by less than four times the sum of the radii. That warning
threshold is a screening choice, not an accuracy boundary.

## Wire on a box

Use [16 approximate admittances](../../../compatibility/validation/evidence/box.csv)
from plots in G. J. Burke, *NEC-5 Validation Manual*, LLNL-SM-791163 (2019),
figures 3.1.3–4. These were transcribed twice. The [source notes](../../../compatibility/validation/README.md)
explain why their absolute uncertainty is unknown. Preserve the 7.5 mm
drive as the monopole goes from 8 to 16 intervals. The separate 3.75 mm
drive changes the physical problem.

[Mean absolute complex admittance errors](evidence/box.csv), in mS, over
eight frequencies per location, with 16 wire intervals and a 21 × 21 top.

| Placement | NEC-2 | Earlier integrated solver | Antsolve |
| --- | ---: | ---: | ---: |
| Center | 31.46 | 33.33 | 6.62 |
| Corner | 18.75 | 15.55 | 2.24 |

Antsolve integrates radial spreading around a contact on aligned, adjacent
rectangular cells. [Tests](../../../tests/test_solver_spreading.py) compare
these integrals with direct field quadrature. At 1140 MHz the center case
with eight wire intervals gave 45.34 + j11.37 mS with an 11 × 11 top and
44.90 + j11.31 mS on 21 × 21. The reference is about 44.5 + j0 mS.
The reactive bias is real. The coupled system radiates 1.5–4.8% too much
in [three lossless controls](evidence/box-power.csv), compared with less
than 0.009% for the bare monopoles. This warrants a warning for joined
wires and patches. The surface calculation still uses a magnetic field
equation on patches.

## Open reflector

The power check on `xnec2c-3c6dfb928ae9b3f1` found a 43% deficit. Its
reflector is one open sheet made of 16 × 16 patches. At 300 MHz we kept
the driven wires, original field directions and excitation, varying only
the patch count. The [integrated fields](evidence/reflector.csv) changed
the power ratio by less than 10⁻¹¹ when doubling angular resolution.

| Patches | Antsolve, radiated / accepted | NEC-2 |
| --- | ---: | ---: |
| No reflector | 100.003% | 105.77% |
| 8 × 8 | 56.47% | 59.81% |
| 16 × 16 | 56.58% | 59.93% |
| 24 × 24 | 56.59% | 59.93% |

The missing power remains with refinement. Both methods use the magnetic
field equation on patches. It needs a [closed conducting body](../../../docs/surfaces.md#which-surfaces-work).
Antsolve now flags surfaces that fail necessary area and volume tests.
The [driver](reflector.py) takes `--cache` pointing at the compatibility
archive and verifies the hash of the source deck before changing it.

## Receiving power

A receiving antenna takes power out of an incoming wave. Some goes into
the load or the conductor and the rest leaves as a scattered wave. In
a passive calculation we have no transmitter power reading to compare
against. Instead, the [optical theorem](https://www.institut-langevin.espci.fr/IMG/pdf/waves_in_complex_media_carminati_2024.pdf)
(section 2.2) gives that power from a **single complex field** in the
forward direction.

For peak phasors with the NEC time convention `exp(+jωt)`, let `E₀` be
the incident electric field at the origin, `F` the coefficient of
`exp(−jkr) / r` along the direction of travel, `λ` the wavelength and `η`
the free-space wave impedance. The removed power in watts is
`−(λ/η) Im(E₀* · F)`. The source angles on an `EX` card point back at the
transmitter. In the direction of travel the θ unit vector is unchanged
and the φ vector reverses. The complex conjugate matters for elliptical
polarization.

Our [test program](scattering.py) uses only the public deck interface.
It takes that one field sample and separately integrates both polarizations
over a sphere, using Clenshaw–Curtis weights in cos θ with uniformly
spaced azimuths. It adds any dissipated power to the integral. All
[24 Antsolve runs](evidence/scattering.csv) passed the [criteria set before
the study](protocol.md#passive-scattering). Doubling both angular orders
changed the integral by less than 2 × 10⁻¹³ of the removed power.

| Body at 287 MHz | Largest imbalance, Antsolve | Largest imbalance, NEC-2 |
| --- | ---: | ---: |
| Tilted wire | 0.00075% | 0.247% |
| Skew pair with a 47 Ω load | 0.00074% | 0.093% |
| Finite-conductivity loop | 0.00081% | 0.282% |
| Three-way junction with distributed loss | 0.00064% | 0.126% |

Each row covers three different incidences with linear and both elliptical
polarizations. For Antsolve the maximum includes the original and bisected
wire cuts. NEC-2 uses the original cuts. This checks energy balance
without a port. It cannot resolve the accuracy of individual lobes.

## Public models

These counts refer to the RC2 calculation. The [robustness follow-up](../robustness/follow-up.md#scope-of-the-comparison)
checks every program before assembly and repeats the finite-soil drives
affected by the updated wire calculation. It also distinguishes new
diagnostics from changes in which programs can run.

We ran the unedited free-field inputs from all three [registered public
sets](../../../compatibility/acceptance/check.md) with the default
`antsolve.execute`. This is an execution and power check. The separate
[compatibility comparison](../../../docs/validation.md#does-it-reproduce-nec-2)
checks the historical results with NEC-2.

| Set | Completed programs | Completed actions | Field points returned |
| --- | ---: | ---: | ---: |
| First | 103 / 105 | 2,802 / 2,899 | 3,410,902 |
| Second | 82 / 82 | 696 / 696 | 1,568,430 |
| Spot | 5 / 5 | 20 / 20 | 5,320 |
| Total | 190 / 192 | 3,518 / 3,615 | 4,984,652 |

The [runner](programs.py) checks archive hashes, scheduling, reuse, sample
coordinates, shapes and finite values in currents, impedances, fields,
gains and power. Every completed action had positive input power and
positive power after subtracting wire and network losses. The two rejected
decks contained duplicate metal. In `xnec2c-71f582bacaccfa0f` the geometry
transform repeats a Moxon array, with the first duplicate at resolved
wire spans 1 and 109. In `xnec2c-39eea34ab598c594` spans 117 and 118
cover the same conductor in opposite directions. Antsolve names both
spans and stops without removing metal.

### Does the pattern account for the source power?

We independently integrated the first driven pattern of all 149 completed
free-space and perfect-ground models. We used Gauss quadrature in cos θ
and uniform azimuth, then doubled the number of samples in both directions.
For a perfect plane we included the image in the field and integrated
the upper hemisphere. For the other 41 programs, finite soil absorbs part
of the power and this equality would be wrong.

The [observations](evidence/programs.csv) give the signed fraction
`air power / (accepted − wire loss − network loss) − 1` at both orders.
The largest change on doubling the angular order was 0.000022 percentage
points. The table reports absolute values at the higher order.

| Geometry | Programs | Median | Worst | Above 1% |
| --- | ---: | ---: | ---: | ---: |
| Wires without a warning | 121 | 0.00056% | 0.463% | 0 |
| All wire-only models | 139 | 0.00075% | 3.82% | 1 |
| Models containing patches | 10 | 11.69% | 96.66% | 9 |

31 programs issued an accuracy warning, including both rejected decks.
All ten power discrepancies above 1% were among the flagged cases.
The diagnostics were developed with these examples in view. They cannot
certify the answers on new inputs. Good power balance also cannot
establish the feed impedance or pattern shape.

* **Patches.** For each surface we summed the outward patch area vectors
  and divided the magnitude by total area. This fraction must vanish for
  a closed body in free space. It exceeded 4% on all ten examples. In
  eight it was 100%. The worst power error came from two sets of parallel
  patches with the same normal, `catalog-ccc462ccb11a2e16`. A [reflector
  study](../../../docs/surfaces.md#which-surfaces-work) tests refinement.
* **Wires.** In `xnec2c-f0165dd9d9ade3bf` an unused `FR` card specified
  0.98 MHz after the last action. The original deck ran at 299.8 MHz.
  We left that result in the table. In a [separate control](frequency.py)
  we moved each of the eight unused frequency cards ahead of the action
  and requested only the first frequency. The discrepancy for that model
  fell to 0.000033%. In [all eight controls](evidence/frequency.csv) it
  stayed below 0.021%.

To reproduce the tables, supply the cache used for `make check-compatibility`.
The full replay exits with status 1 after recording both expected rejections.
Each result row is keyed by a registered identifier. Only measurements
are stored here.

```sh
python -m experiments.solvers.default.programs --power --cache "$COMPAT_CACHE" > programs.csv
python -m experiments.solvers.default.frequency --cache "$COMPAT_CACHE" > frequency.csv
python -m unittest tests.test_solver_programs
```

## Cost

The [timing program](cost.py) ran on Linux, on one performance core of an
Intel Core Ultra 5 125H with Python 3.12.3, CPU PyTorch 2.13.0 and NumPy 2.5.5.
Start one fresh process per solver and case, warm the calculation once,
then time five evaluations. Peak RSS covers that whole process. The
[observations](evidence/cost.csv) include each time in milliseconds, peak
memory in KiB and a scalar control. The program requires the control to be
finite and repeat exactly within each process.

* The three-frequency dipole reads the entire deck and requests near and
  far fields. The control is resistance at 300 MHz.
* The 49-interval doublet uses the physical wires and soil of
  [the routed example](../../../examples/routed_doublet.py). The control
  is its linear gain at azimuth 90° and elevation 30°.
* The Yagi uses the fixed 19-interval-per-element optimization mesh on
  the original geometry. Each trial constructs the elements, solves for
  currents and evaluates gain, SWR and the objective. With a backward
  pass, the control is the norm of the gradient with respect to all 26
  variables. Without it, the control is the value of the objective.

These numbers compare identical inputs. The mesh, solver work and
error can differ. See [the timing table](../../../docs/galerkin.md#what-it-costs)
and [the complete search](../../../docs/yagi.md#what-gradients-bought-us).

## Reproduce

Use one numerical thread per worker and a new directory for each capture.
The spectral calculation needs SciPy and NumPy. The remaining commands
use the research checkout and the normal runtime dependencies.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir observations
python -m experiments.galerkin.band_reference --jobs 3 > observations/spectrum.csv
python -m experiments.solvers.default.band --jobs 4 > observations/band.csv
python -m experiments.solvers.default.straight --jobs 3 > observations/straight.csv
python -m experiments.solvers.default.steps --jobs 2 > observations/steps.csv
python -m experiments.solvers.default.scattering > observations/scattering.csv
python -m experiments.solvers.default.feeder --jobs 4 > observations/feeder.csv
python -m experiments.solvers.default.box --jobs 3 > observations/box.csv
python -m experiments.solvers.default.box --jobs 2 --power > observations/box-power.csv
python -m experiments.solvers.validation.manual observations/probes --default --jobs 4
python -m unittest tests.test_solver_default tests.test_solver_cylinder tests.test_solver_radiation tests.test_solver_flux
# Run this separately on an idle machine. Select a suitable CPU on your host.
taskset --cpu-list 3 python -m experiments.solvers.default.cost > observations/cost.csv
```

The band runs read the checked-in spectrum. Compare the fresh reference
with [that table](evidence/spectrum.csv) first. The tests recompute selected
predictions and score the complete tables. The [Yagi search](../../../docs/yagi.md)
checks gradients, whole-millimetre dimensions and the cost of one optimization.
