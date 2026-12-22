# Does subtracting the bare admittance remove the feed?

**A fixed parallel correction cancels in $\Delta Y$.** Changing the
radius of an ideal current source between the same two rods changes
$\Delta Y$ by **2.17%** at 285 MHz
when a nearby dielectric collar is fitted. Both sources have the same
static capacitance. This experiment follows the
[feed proposal](../../../research/physics/feeds.md) and leaves the solvers unchanged.

## Ports and metal

Use cylindrical coordinates, peak phasors with $e^{j\omega t}$,
$c_0=299.8$ Mm/s, $\eta=376.73$ Ω and $\epsilon_0=1/(c_0\eta)$.
The radius is $a=1$ mm. Keep the two outer ends fixed at $z=\pm250$ mm
and call the central gap $g$.

* **Rods.** Two coaxial PEC cylinders have flat disks on all four ends.
  A uniform impressed current $J_z=I/A_s$ crosses the air gap along $+z$
  within a circle of radius $ba$ and area $A_s$, normally $b=0.5$.
  Use $V=-\int_{\text{source}} E_z\,d^3r/A_s$, including the source's own
  field. Then $\Re(VI^*)/2$ is the power delivered to the fields.
* **Span.** Close the outer ends as before. Keep a continuous cylindrical
  sheet through the center. Impose $E_z=-V/g$ on both faces for
  $|z|<g/2$, with zero tangential field elsewhere. The work current
  averages the axial sheet current over the span, as in
  [Antsolve's port pairing](../../../antsolve/solvers/problem.py#L224).
  The comparison uses a resolved surface. It isolates the feed from
  line-kernel or tip changes.
* **Open.** Remove only the outer disks of the span. This recovers the
  [independent spectral control](../../galerkin/reference.md).

## The static correction

The [charge and potential calculations](static.csv) give the following
capacitances for one volt between the terminals. Compare each gap
with a continuous span of the same width.

| $g/a$ | Rods (fF) | Span (fF) | Rods minus span (fF) | $\epsilon_0\pi a^2/g$ (fF) |
|---:|---:|---:|---:|---:|
| 0.1 | 1937.0 | 1715.7 | 221.25 | 278.16 |
| 0.5 | 1684.0 | 1658.9 | 25.10 | 55.63 |
| 2 | 1611.0 | 1610.7 | 0.343 | 13.91 |
| 23.81 | 1474.0 | 1491.8 | −17.79 | 1.17 |

The continuous span already stores substantial electric energy.
For the widest gap, removing metal reduces total capacitance. Both
ports still have positive capacitance. The separate potential calculation
shifts individual entries by up to 0.26 fF and the paired differences
by less than 0.003 fF.
At $g/a=0.1$, raising the element degree changes the difference by
0.0007 fF. The [low-frequency checks](low.csv) at each of the first
three gaps put $\Im(Y)/\omega$ within 9.2 ppm of the charge solution
at 1 MHz and 2 ppm at 0.5 MHz. These are observed changes, without
a bound on common bias.

As the gap shrinks, the large area term does emerge. For $g/a$ of
$10^{-2},10^{-3},10^{-4}$ the ratio of total rod capacitance to the
plate estimate falls through 1.611, 1.063 and 1.0064. A separate pair
of zero-thickness disks tests the fringe term. With $g/a=0.01$, in
units of $\epsilon_0 a$, the area term gives 314.159 and
[Reichert and Ristivojevic, Eq. 36](https://arxiv.org/pdf/2001.01142#page=5)
through quadratic order gives 321.738. The refined charge and energy
values are 321.734 and 321.743. The disk fringe term does not include
the fields on long shanks.

## A source-radius counterexample

Fit a concentric dielectric collar over $1.05<r/a<1.5$, $|z|<2a$ with
$\epsilon_r=2-j0.1$. Air remains between collar and metal. Keep
$g=2$ mm and $f=285$ MHz. The [direct volume-source solves](radius.csv)
give the following changes from air.

| $b$ | Bare $Z$ (Ω) | $\Delta Z$ (Ω) | $\Delta Y$ (µS) |
|---:|---:|---:|---:|
| 0.25 | 72.47107 + j2.68739 | −0.008455 − j0.139910 | 3.5234 + j26.4222 |
| 0.75 | 72.47075 + j1.90048 | −0.008455 − j0.139910 | 2.9513 + j26.5101 |

The complex change in $\Delta Y$ relative to the first row is 2.1714%
and was 2.1719% on the coarser mesh. The conductance change alone
drops by 16%. A fixed shunt would cancel exactly for any collar.
A finite injection radius also contributes a **series** impedance.

The [source-radius reduction](method.md#source-radius-reduction)
uses the driven, axially uniform mode in the gap. Write
$Z(b)=T_b^2Z_{\rm aperture}+Z_b^{\rm series}$. At small $ka$,
$T_b$ tends to one and
$Z_b^{\rm series}\sim j\omega\mu_0g[\log(1/b)+1/4]/(2\pi)$.
Eliminating the common aperture impedance predicts the larger
source's impedance from the smaller one's within 4.4 µΩ in both
collar states, down from 68 µΩ. The series terms survive through
$\Delta Y=-\Delta Z/(Z_{\rm air}Z_{\rm loaded})$.

[Wu's coaxial analysis](https://nvlpubs.nist.gov/nistpubs/jres/67D/jresv67Dn1p83_A1b.pdf)
supports a shunt for particular electrically thin transitions.
The ideal volume drive here specifies a different boundary-value
problem. [Stevens and Martens](https://backoffice.biblio.ugent.be/download/328395/562786)
prescribe an aperture field and include a physical fixture in their
measurements. Neither comparison calibrates a cable, balun or solder joint.

## A circuit to test

Put the static correction at the aperture, **before** the series
impedance. This step is a hypothesis. It approximates the aperture's
admittance by a driven span and a constant shunt. With
$\Delta C=C_{\rm rods}-C_{\rm span}$ evaluated once in air, take

$$
W=Y_{\rm span}+j\omega\Delta C,\qquad
Y_{\rm guess}=\frac{W}{T_b^2+Z_b^{\rm series} W}.
$$

For a dielectric slope multiply the span result by
$T_b^2/(T_b^2+Z_b^{\rm series}W)^2$. For a finite load apply the map
separately to the two admittances and subtract. No dynamic data enter
the correction.

[Dynamic solutions](dynamic.csv) use $b=0.5$. The following errors are
magnitudes of complex differences relative to the rod result. The first three columns
of errors concern **bare admittance**. The last two compare
**material slopes** from the uncorrected continuous span. A fixed
shunt alone leaves those two columns unchanged.

| MHz | $g/a$ | Bare span | With shunt | With circuit | Arm cube | Tiny feed cube |
|---:|---:|---:|---:|---:|---:|---:|
| 285 | 0.1 | 2.83% | 0.047% | <0.001% | 0.093% | 0.75% |
| 285 | 0.5 | 0.093% | 0.233% | <0.001% | 0.47% | 11.91% |
| 285 | 2 | 0.93% | 0.93% | <0.001% | 1.86% | 50.58% |
| 550 | 0.1 | 45.75% | 0.006% | <0.001% | 0.017% | 0.73% |
| 550 | 0.5 | 9.47% | 0.026% | <0.001% | 0.055% | 11.85% |
| 550 | 2 | 0.15% | 0.094% | <0.001% | 0.19% | 50.43% |

The [arm cube](../../../research/physics/first-experiment.md) has
side 80 mm and center $(−75,25,155)$ mm. The tiny cube has side
0.4 mm and center $(−1.28,0,0)$ mm, leaving 0.08 mm of air.
Each is considered separately in otherwise empty space. Axisymmetry
suffices for the initial material slope at zero contrast. A finite
cube would break it.

### Where the approximation works

For those six paired meshes the [circuit calculation](circuit.csv)
reproduces the arm cube's $\partial_\chi Y$ within 0.002%.
The smallest residuals are below changes under individual mesh
refinement. Treat them as close agreement of two calculations sharing
a mesh. They do not establish that level of absolute accuracy.

The wider $g=500/21$ mm at **299.792458 MHz** tests the actual span
width of the [proposed experiment](../../../research/physics/first-experiment.md).
Interpreting that width as empty space with the ideal source is a
deliberate change of physics.

| Port | Bare $Z$ (Ω) | Arm cube $\partial_\chi Y$ (µS) | $\partial_\chi Z$ (Ω) |
|---|---:|---:|---:|
| Open tube | 85.013 + j49.356 | −272.30 − j77.74 | 0.652 + j2.658 |
| Capped span | 85.121 + j49.733 | −270.97 − j75.72 | 0.652 + j2.656 |
| Rods | 84.988 + j58.396 | −254.52 − j33.61 | 0.637 + j2.654 |

Relative to the rods, the span's arm-cube slope differs by 17.61%
in admittance and only 0.56% in impedance. With $X^{\rm series}=8.46$
Ω the circuit lowers the admittance-slope error to 0.134% and bare
admittance error from 8.79% to 0.151%.

**Nearby dielectric defeats the correction.** At 285 MHz and $g=2$ mm
the tiny cube gives $\partial_\chi Y$ of $0.0015+j0.0970$ µS for the
rods and $0.00006+j0.1460$ µS for the span. The corrected error is
still 50.47%, and 122% for its derivative along $x$. The signal is
small, so also test the finite collar. Its $\Delta Y$ is $3.163+j26.480$
µS on the rods and $2.935+j29.181$ µS on the span. The circuit reduces
this 10.16% mismatch to 9.92%. A geometry correction calibrated in
air misses the change of fields at the dielectric.

### Numerical checks and limits

[Refinement](controls.csv) changes the finite-collar mismatch by under
0.001 percentage point. For the arm cube at $g=2$ and $500/21$ mm,
varying degree or rim resolution shifts individual material slopes by
under 0.05% and bare admittances by under 0.0014%. Moving the absorbing
boundary separately at $g=2$ mm changes the arm-cube mismatch by
less than 0.00001 percentage point. The [open-tube solution](../../galerkin/reference.md)
agrees within 0.002 Ω. Across the dynamic and control tables, integrated
radiation plus heat agrees with accepted power within 0.4 ppm.
On a smaller quadratic grid, centered differences check the gap,
collar-permittivity and cube-position derivatives to within
0.001% relative. The [field equations and tests](method.md) describe
the independent energy, radiation and derivative calculations.

Use this circuit as a candidate for a distant perturbation and this
specific source. A next test would move a finite dielectric through
the fringing field and compare the predicted susceptance against a
fixture with a measured reference plane. The axisymmetric calculation
omits a feed line, a reflector and finite-contrast off-axis scattering.

## Reproduce

Run from the repository root with NumPy and SciPy. The first command
checks both ports, power, source translation, and centered differences
of the gap, collar and cube-position derivatives. The second regenerates
all tables. Use the last command alone to recompute the circuit predictions
from the stored solutions.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.feed.study --check
python -m experiments.physics.feed.study --write
python -m experiments.physics.feed.study --write circuit
~~~

All tables are calculated here. Lengths without units are in radii.
Static and low-frequency results use $\epsilon_0 a$ as capacitance
unit. Dynamic columns use SI, with **collar** equal to one for the lossy
load, **stored** counting field-array entries before constraints,
**bead** denoting the tiny cube and **balance** giving relative excess
of radiation plus heat over accepted power. In the circuit table,
columns from **raw** onward are relative errors in percent. **Finite**
denotes the collar change at full contrast and **collar** its initial
slope. The other slope columns refer to air.
