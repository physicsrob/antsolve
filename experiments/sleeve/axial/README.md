# Straight open tubes with insulation across the feed

Two fixed-frequency controls test how much a full jacket changes a dipole.
The [axial Maxwell solver](../../field/axial/method.md) resolves the
dielectric and both faces of the PEC sheet. Its fields and matrices are
independent of the routed tube solver.

Use air inside the 1 mm radius tube and outside the 1.5 mm radius jacket.
The dielectric touches the metal and ends flush with both open rims.
Both continue through the centered span. Impose a uniform 1 V peak rise in
$+z$, so the tangential field on both faces is $-1/g$ V/m over span $g$.
The terminal current is the mean net axial sheet current over that span.
This matches both [VoltageSpan](../../../docs/insulation.md) and a straight
[TubePath](../../../necneo/solvers/joint/round.py) with one driven section.
The shorter case tests a drive only one metal diameter wide.

| Case | Length | Frequency | Span | Bare Z (Ω) | Lossless change (Ω) | Lossy change (Ω) | Heat (µW) | Heat (mW/W accepted) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [Long](long.csv) | 20 m | 7.1 MHz | 40 mm | 66.451 − j41.719 | 1.284 + j22.885 | 1.361 + j22.881 | 7.864 | 1.149 |
| [Short](short.csv) | 500 mm | 285 MHz | 2 mm | 72.371 + j1.167 | 4.009 + j24.043 | 4.091 + j24.027 | 6.970 | 1.182 |

Lossless means $\epsilon_r=2.3$, lossy $2.3-j0.01$ with positive-time
phasors. Subtract the bare impedance at the same frequency. Heat is
integrated in the dielectric. Far fields are Cartesian $F_z$ at $+x$
in volts, referred to the midpoint. All comparisons are simulations.

## Numerical checks

On the long tube the standard levels 2 and 3 failed the equation residual
check. The lossy residuals were $1.08\times10^{-4}$ and
$5.49\times10^{-4}$ against a limit of $10^{-4}$. The tiny corner cells
extend across metre-scale axial cells in the tensor grid. Instead of
shrinking those corners further, [the study](study.py) varies element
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
short tube use public level 3. Level 2 moves the same quantities by
less than 0.5 mΩ and 0.001%. On all recorded meshes heat plus integrated
radiation agrees with terminal work to 6 parts per million. These checks
measure numerical sensitivity. They give no error bound for an
approximate coating model, a connector or a real sample.

## Replay

From the checkout, check saved data with the standard library. Recompute
with PyTorch and NumPy in a fresh folder.

~~~sh
python -S -m experiments.sleeve.axial.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.sleeve.axial.study long short --out .build/axial
python -m experiments.sleeve.axial.regions --out .build/axial
python -S -m experiments.sleeve.axial.check --folder .build/axial
~~~

## Comparison plan

Keep the above references fixed before evaluating routed insulation.
Run successive panel meshes with the same feed cuts, plus a quadrature
change. For each mesh solve the same metal system bare, with the
annulus filled with air, and with both listed materials. Compare
the complex change itself and the heat per accepted watt as well as
the total impedances, watts and broadside field. Check the bare error
and the mesh change alongside the discrepancy with the axial solver.

## How much do the two ends of an arm matter?

[Split the same fields](regions.py) into radial and axial electric
components and into strips. On the short tube the last 1 mm of each arm
accounts for **5.70% of the heat**. The 2 mm drive plus 1 mm either side
accounts for **2.20%**. The [same regions](regions.csv) on the long tube
give 0.274% and 0.00745%, respectively, with a 40 mm drive.

Normalize the air and lossy magnetic fields to unit current, $u$ and $v$.
For one region with meridian stiffness $K_i$, the
[fixed-grid identity](../../lab/partition/method.md#a-check-using-only-the-endpoint-fields)
gives the complex impedance change and its derivative at fixed loss,

$$
\Delta Z_i=\frac{2(1/\epsilon_r-1)}{c} u^T K_i v,\qquad
\partial_{\epsilon_r} Z_i=-\frac{2}{c\epsilon_r^2}v^T K_i v.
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
