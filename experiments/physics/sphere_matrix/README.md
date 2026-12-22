# Returning a dielectric sphere’s field to a driven wire

At a 10.48 mm gap, an 80-triangle sphere predicts the feed shift within
1% yet gives **10.8% relative error in the full wire correction matrix**.
Grading the mesh and correcting its shape reduce the matrix error to
0.034% with 500 triangles. Testing every wire current against every
receiver exposes errors that cancel at one port.

This is [test 1 of the boundary proposal](../../../research/physics/dielectric-boundaries.md#tests-that-decide).
The [Mie experiment](../mie/) provides analytical sphere scattering and an
independent spectral open tube. Here [Antsolve’s wire equation](../../../antsolve/solvers/kernels.py#L520)
is held fixed while two different sphere calculations supply the entire
feedback matrix. The experiment makes no changes to Antsolve.

## Same wire in both calculations

Use the [common dipole without a plate](../../../research/physics/first-experiment.md#fix-the-experiment).
The open PEC tube of radius 1 mm runs from −250 to 250 mm on the z axis.
A 1 V peak rise uniformly distributed over the middle 0.5/21 m drives
continuous metal. The port measures the average current over that span.
Use 299.792458 MHz, 299.8 Mm/s, 376.73 Ω and peak $e^{j\omega t}$ phasors.
The sphere has radius 40 mm and $\epsilon_r=4-0.2j$. Air fills the exterior.

| Placement | Center (mm) | Surface gap (mm) | Antsolve with Mie, ΔZ (Ω) | Translation slope (Ω/m) |
| --- | --- | ---: | ---: | ---: |
| Far | (−75, 25, 155) | 38.057 | 0.57910 + j1.89225 | 13.13 + j72.76 |
| Side | (−45, 25, 155) | 10.478 | 1.39760 + j7.28498 | 60.71 + j423.64 |
| Tip | (0, 0, 300) | 10.010 | 2.58912 + j3.33244 | −129.73 − j272.94 |

Positive translation moves the sphere along +x in the first two rows and
+z in the last. The tip gap uses the nearest point on the open rim.
The default 21 reported intervals give 29 unknowns after end refinement.
The [line adapter](../reflector/model.py) retains Antsolve’s bare matrix
$W$, feed $v$ and actual sinusoidal basis. In each case solve

$$
(W+\Delta W)i=v,\qquad Z=1/(v^T i),\qquad
\Delta Z=Z-1/(v^T W^{-1}v).
$$

Use the wire axis for both coupling directions unless ring averaging is
specified. All matrix errors are relative Frobenius norms of $\Delta W$ on
identical wire tests. Feed errors use the magnitude of the complex change
$\Delta Z$ as denominator. Bare impedance here is 85.00021 + j49.34624 Ω.

* For [Mason’s sphere Green function](https://ntrs.nasa.gov/api/citations/19730012451/downloads/19730012451.pdf#page=12)
  project the [scaled outgoing waves](../mie/formulation.md) against each
  sinusoidal current in metres, then take outer products without conjugation.
  [Majic and Le Ru](https://doi.org/10.1364/AO.379694) give the stabilization.
  In both close cases raising degree 48 to 64 changes the matrix by less
  than $8\times10^{-10}$. Raising 12 axial Gauss points per interval to 16
  changes it by less than $4\times10^{-15}$.
* For the [tangential PMCHWT solver](../boundary/) integrate the wire fields
  against each triangular edge function. Stack the tested $E$ and $\eta H$
  into $C$. With boundary matrix $D$ and $Q=D^{-1}C$ for electric and
  scaled magnetic currents, the return is $\Delta W=-C_E^T Q_J+C_H^T Q_M$.
  A [second calculation](model.py) evaluates every solved column’s electric
  field directly from potentials and tests its negative on the wire using
  14 axial points. This checks the magnetic sign and both unit conversions.

## Why grading needs a shape check

Start with $20n^2$ triangles projected from an icosahedron. Aim its +z axis
toward the closest point on the wire axis, then halve $\tan(\theta/2)$
to concentrate vertices there. At $n=3$ a single scale factor restoring
the sphere volume pushes these fine faces out too far. The close side matrix
error reaches 21.5% even with the correct total volume.

For a triangle of unit vectors $a,b,c$ with determinant $d>0$, its flat
tetrahedron has volume $d/6$. Its spherical sector has volume $\Omega/3$,
using [the solid angle of van Oosterom and Strackee](https://doi.org/10.1109/TBME.1983.325207).
It would take a radial scale $(2\Omega/d)^{1/3}$ to match these volumes.
At each shared vertex average the log of that scale over incident faces,
weighted by $\Omega$, then exponentiate. Restore exact total volume once.
This approximates local volumes using only geometry.

| Triangles | Geometry | Side matrix | Side feed | Tip matrix | Tip feed |
| ---: | --- | ---: | ---: | ---: | ---: |
| 80 | Uniform, global scale | 18.93% | 1.04% | 28.29% | 3.64% |
| 180 | Uniform, global scale | 2.44% | 0.291% | 1.74% | 0.349% |
| 320 | Uniform, global scale | 1.52% | 0.185% | 4.09% | 0.338% |
| 500 | Uniform, global scale | 0.600% | 0.115% | 0.602% | 0.110% |
| 180 | Graded, vertices on sphere | 4.86% | 6.02% | 4.93% | 5.61% |
| 180 | Graded, global scale | 21.51% | 9.12% | 23.62% | 9.71% |
| 180 | Graded, local scales | 0.166% | 0.210% | 0.201% | 0.133% |
| 320 | Graded, local scales | 0.0665% | 0.0734% | 0.141% | 0.0426% |
| 500 | Graded, local scales | 0.0343% | 0.0327% | 0.0660% | 0.0182% |

The [mesh table](mesh.csv) also rotates the grid. In its original orientation
the 80-triangle mesh gives the 0.96% feed and 10.8% matrix errors at the
start. Tilting the graded 500-triangle mesh by 0.2 rad leaves both close
matrix errors below 0.076%. At 320 graded triangles, increasing near-panel
quadrature order from 10 to 14 or smooth triangle degree from 5 to 6 keeps
side matrix error between 0.0664% and 0.0666%. Direct field return differs
from reciprocal assembly by $3.35\times10^{-7}$ relative on that matrix.

## What the feed resolves

At the close side position, the [spectral tube](../mie/evidence.md#a-closer-sphere-exposes-missing-wire-feedback)
gives 1.39884 + j7.28561 Ω. Antsolve with Mie agrees within 0.019%. Freezing
the bare current misses 3.47% of the Antsolve shift. The 500-triangle
calculation gives 1.39790 + j7.28738 Ω. In the
[wire study](wire.csv), refining to 176 unknowns reduces the difference
from the spectral tube to 0.002%. This last difference is smaller than
the tube’s own reported change under refinement.

Averaging both coupling directions over eight samples around each 1 mm
ring changes the side and tip matrices by 0.210% and 0.548%. Their shifts
change by only 0.0024% and 0.120%. Thus the wire approximation matters
even at the finest dielectric resolution here. [Focused checks](checks.py) also
compare PMCHWT to Mie with the same four-point ring average and repeat
the spectral tube solve with 64 modes per parity. At 180 panels the side
and tip matrix errors are 0.166% and 0.198%. The spectral tip shift is
2.58878 + j3.32978 Ω, versus 2.58715 + j3.32775 Ω for Antsolve with Mie.
These models assume a current uniform around each ring.

## Derivatives and power

For fixed geometry differentiate $Q$ as $-D^{-1}(\partial D)Q$ with
respect to $\epsilon_r$. For translation, take a centered difference of
$C$ at ±25 µm with the mesh orientation fixed. Keep both terms in the
return. Apply the resulting matrix derivatives to left and right loaded
solutions normalized to 1 A at the port. Compare against the Mie material
derivative and an independent
[interface integral](../mie/formulation.md#field-checks)
for translation. With 500 graded triangles the close side translation
slope is 60.719 + j423.767 Ω/m. The side and tip slopes agree with Mie
within 0.031% for translation and 0.016% for material. Centered differences
of the port impedance agree with the translation slopes to 1.7 ppm at fixed
mesh. Halving the translation step changes the side slope by less than
0.03 ppm at 320 panels. The corresponding material derivative matrices
differ by 0.092% and 0.141%.

**Weak contrast still needs work.** Keeping an air sphere in PMCHWT gives
a false side shift of 0.000299 + j0.002295 Ω on 500 triangles, down from
0.00156 + j0.01151 Ω on 180. No subtraction was used. The material
derivative matrix at unity agrees with Mie within 0.088% at 500 triangles.
A weak target shift comparable to the air residual needs finer tests.

At 1 A peak on the close side, integrating the combined far field gives
43.06307 W for PMCHWT. Extinction minus scattered power gives 0.13634 W
of loss. Mie gives 43.06290 W and 0.13635 W, with inward flux and volume
loss agreeing within $10^{-13}$ W. Both calculations exceed accepted
power by about 0.347 mW. They share the same wire equation and centerline
radiation model. This check alone cannot establish correct feedback.
The local shape correction uses known spherical sectors. Sharp edges,
very small gaps and other shapes need separate checks.

## Reproduce

From the repository root with NumPy, SciPy, PyTorch and a C++17 compiler,
run the checks and write the two CSV tables to a scratch directory.
Use `--case wire` or `--case mesh` to reproduce one table.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.sphere_matrix.checks
python -m experiments.physics.sphere_matrix.study --output .build/sphere_matrix
~~~
