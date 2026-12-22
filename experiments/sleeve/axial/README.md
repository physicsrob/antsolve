# Straight open tubes with insulation across the feed

At 7.1 MHz the thin-jacket model predicts the impedance change of a
straight 20 m tube within **0.0016%** of an independent field calculation.
On a shorter dipole very near resonance the two methods also agree on
the sign of the reactance, even when a small material loss reverses it.

## Fixed reference cases

The [axial Maxwell solver](../../field/axial/method.md) resolves the
dielectric and both faces of the PEC sheet. Its fields and matrices are
independent of the routed tube solver.

The first two cases have metal and jacket radii of 1 and 1.5 mm. The
wide case uses the [archived dipole](../../lab/sheet/) with radii 0.315
and 1.850 mm. Air fills the bore and the space outside each jacket.
The dielectric touches the metal and ends flush with both open rims.
Both continue through the centered span. Impose a uniform 1 V peak rise in
$+z$, so the tangential field on both faces is $-1/g$ V/m over span $g$.
The terminal current is the mean net axial sheet current over that span.
This matches both [VoltageSpan](../../../docs/insulation.md) and a straight
[TubePath](../../../antsolve/solvers/joint/round.py) with one driven section.
The 500 mm case tests a drive only one metal diameter wide.

| Case | Length | Frequency | Span | Bare Z (Ω) | Lossless change (Ω) | Lossy change (Ω) | Heat (µW) | Heat (mW/W accepted) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [Long](long.csv) | 20 m | 7.1 MHz | 40 mm | 66.451 − j41.719 | 1.284 + j22.885 | 1.361 + j22.881 | 7.864 | 1.149 |
| [Short](short.csv) | 500 mm | 285 MHz | 2 mm | 72.371 + j1.167 | 4.009 + j24.043 | 4.091 + j24.027 | 6.970 | 1.182 |
| [Wide](wide.csv) | 203.2 mm | 623.468919 MHz | 2 mm | 49.569 − j107.180 | 9.222 + j107.182 | 9.613 + j107.131 | 58.295 | 6.900 |

Lossless means $\epsilon_r=2.3$, lossy $2.3-j0.01$ with positive-time
phasors. Subtract the bare impedance at the same frequency. Heat is
integrated in the dielectric. Far fields are Cartesian $F_z$ at $+x$
in volts, referred to the midpoint. All comparisons are simulations.

## Routed calculation

Use one straight, axially symmetric tube with angular order zero.
[Prepare each mesh once](routed.py) and vary only the jacket. The
51-panel control uses `round_dipole` with its usual 24 panels per arm
and three across the feed. For the other meshes, split each arm at its
midpoint and grade the cuts with a cubic power toward both the open
rim and the feed edge. Use 12, 24 and 40 panels per half arm, with
4, 8 and 24 uniform panels across the drive. These give 52, 104 and
184 panels. Raise integration order from 10 to 14 separately on the
104-panel mesh.

The [comparison](compare.py) uses the 184-panel results for the
lossy jacket at revision `188fd5e`. For complex quantities take the magnitude of the
difference divided by the reference magnitude. For heat retain
the sign of the relative error. The last column compares the
impedance derivative with respect to real permittivity at fixed loss.

| Case | Routed change (Ω) | Change error | Heat error | Heat per accepted watt error | Broadside error | Derivative error |
|---|---:|---:|---:|---:|---:|---:|
| [Long](routed_long.csv) | 1.361 + j22.882 | 0.00155% | +0.00216% | +0.00135% | 0.00158% | 0.00140% |
| [Short](routed_short.csv) | 4.091 + j24.027 | 0.00106% | +0.00089% | +0.00089% | 0.00027% | 0.00098% |
| [Wide](routed_wide.csv) | 9.612 + j107.132 | 0.00201% | +0.00306% | +0.00079% | 0.00402% | 0.00281% |

The largest change in coated impedance from 104 to 184 panels is
1.08 mΩ. Increasing quadrature order moves it less than 0.001 mΩ.
The table compares shifts. Each method subtracts its own bare control.

## How close is the wide dipole to resonance?

At $L/\lambda_0=0.422578$ the coating cancels almost all of the bare
reactance of −107.18 Ω. A relative error in the tiny remainder can
mislead. Compare the values directly in **milliohms**.

| Material | 184 panels | 296 panels | Axial Maxwell |
|---|---:|---:|---:|
| Lossless | +3.330 | +3.375 | +1.633 |
| Lossy | −47.700 | −47.655 | −49.402 |

The 296-panel check uses 64 panels per half arm, 40 across the drive
and order 12. Refinement changes the lossy reactance by 0.045 mΩ.
The residual of about 1.7 mΩ survives. On the lossless case the
184-panel shift also differs by $-1.373+j1.686$ mΩ from the
[600-panel two-medium integral calculation](../../lab/sheet/close.csv).

We can [account for the small remainder](../reaction/README.md)
on the lossy tube. On the same currents the approximate vector
reaction contributes +6.38 mΩ to the error in reactance. Allowing
the polarization to redistribute through the plastic cancels
4.74 mΩ of it. Including the static control and the change in
current along the tube leaves less than 0.004 mΩ unaccounted for
on each mesh. This closes the comparison for this particular
geometry. It does not set an accuracy limit for other antennas.

The first approximation to the jacket gave the wrong sign with loss.
It suppressed [charge at the annular ends](../endfaces/README.md)
and omitted [propagation in the jacket](../dynamic/README.md).
Each change separately moves the reactance by roughly half an ohm,
in opposite directions. The [current calculation](../README.md)
retains the annuli and includes the leading radiating moments and
local magnetic reactions. The comparison on a straight wire does
not establish accuracy on a bend.

## Numerical checks

On the long tube the standard levels 2 and 3 failed the equation residual
check. The lossy residuals were $1.08\times10^{-4}$ and
$5.49\times10^{-4}$ against a limit of $10^{-4}$. The tiny corner cells
extend across metre-scale axial cells in the tensor grid. To limit
the resulting cancellation, [the study](study.py) varies element
degree, grading, bulk resolution and the absorbing region with the
original residual and material checks intact.

| Long grid | Degree | Edge cell (µm) | Growth | Cells per wavelength | Absorber cells | Exterior reach factor |
|---|---:|---:|---:|---:|---:|---:|
| Public level 1 | 3 | 10 | 2.70 | 10 | 9 | 1 |
| Cubic | 3 | 10 | 2.10 | 18 | 15 | 1 |
| Edge | 3 | 6 | 1.80 | 24 | 18 | 1 |
| Quartic reference | 4 | 15 | 2.10 | 18 | 14 | 1 |
| Outer | 4 | 15 | 2.10 | 18 | 18 | 1.30 |

The CSV records the ordinary impedance as R and X. It also records a
stationary estimate to check sensitivity to roundoff. For the upper
meridian system $Aq=f$ and $c=2\pi jk/\eta_0$, the ordinary admittance is
$2f^Tq/c$. Evaluate $2(2f^Tq-q^TAq)/c$ on the same field. The linear
error cancels by symmetry of $A$. Before taking each directional
stiffness product, subtract a constant along that direction in every
element. Its derivative vanishes and the axis value is already zero.
This keeps the very large terms on thin cells from masking small
gradients. No conjugation enters this impedance estimate.

Use the stationary impedance for the table and the directly solved
fields for all powers. On the quartic reference, retaining the annular
mesh but filling it with air changes ordinary Z by 2.14 mΩ and stationary
Z by less than 0.001 mΩ. The edge and outer alternatives move the lossy
stationary Z by less than 0.05 mΩ and heat by less than 0.001%. On the
short and wide tubes use public level 3. Level 2 moves the same
quantities by less than 0.5 mΩ and 0.001%. On the wide tube, level 1
misses the 0.1 mΩ transparent-jacket check at 0.199 mΩ. Levels 2 and
3 give 0.087 and 0.029 mΩ. On all recorded meshes heat plus integrated
radiation agrees with terminal work to 6 parts per million. These checks
measure numerical sensitivity. They give no error bound for an
approximate coating model, a connector or a real sample.

## How much do the two ends of an arm matter?

[Split the same fields](regions.py) into radial and axial electric
components and into strips. On the short tube the last 1 mm of each arm
accounts for [5.70% of the heat](short_regions.csv). The 2 mm drive
plus 1 mm either side accounts for **2.20%**. The [same regions](long_regions.csv)
on the long tube give 0.274% and 0.00745%, respectively, with a 40 mm drive.
The [wide case](wide_regions.csv) uses its own metal radius of 0.315 mm
as the strip width.

Normalize the air and lossy magnetic fields to unit current, $u$ and $v$.
For one region with meridian stiffness $K_i$, the
[fixed-grid identity](../../lab/partition/method.md#a-check-using-only-the-endpoint-fields)
gives the complex impedance change and its derivative at fixed loss,

$$
\Delta Z_i=\frac{2(1/\epsilon_r-1)}{c} u^T K_i v,\qquad
(\partial_{\epsilon_r} Z)_i=-\frac{2}{c\epsilon_r^2}v^T K_i v.
$$

Use the identical material grid in air and dielectric. Sum the regions
to recover the stationary change within 0.05 mΩ on both reference and
alternate grids. Integrating squared magnitudes recovers total heat at
1 V. Axial electric field accounts for 1.92% of heat on the short tube
and 0.0264% on the long tube. On the short tube, the shift from all field
components is $0.081-j0.247$ Ω over the drive and adjacent millimetre
versus $0.341+j1.147$ Ω over the last millimetre. A small total error can
therefore coexist with larger local errors. This decomposition uses
fields from both complete tubes. Stripping any one region would require
a fresh solution.

## Replay

The first command checks all saved data using the standard library.
Recompute with PyTorch and NumPy in a fresh folder. The routed
calculation also needs the usual C++17 compiler. The original
two references preceded the routed comparison. The archived wide
case was added afterward to stress a jacket with $b/a=5.87$.
The replay checks the observed errors on these examples. Its limits
do not certify other antennas.

~~~sh
python -S -m experiments.sleeve.axial.compare
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.sleeve.axial.study long short wide --out .build/axial
python -S -m experiments.sleeve.axial.check --folder .build/axial
python -m experiments.sleeve.axial.routed long short wide --out .build/axial
python -S -m experiments.sleeve.axial.compare --folder .build/axial --targets .build/axial
~~~
