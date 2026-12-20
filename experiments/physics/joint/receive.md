# Can the antenna receive the field it transmits?

**The two directions agree in phase and amplitude, including the
polarization that the straight wire cannot radiate on its own.** In that
polarization the lossy cube increases the field magnitude by about 52%.
Leaving out radiation from the cube itself misses 55% of the complex change.

[Protocol fixed before running](receive-protocol.md) ·
[Small mesh](receive-small.csv) · [Main results](receive.csv) ·
[Code](receive.py)

## What changes on adding the cube?

Use the [same plate, cube and dipole](README.md) at the original position
with $\epsilon_r=2-0.2j$. At a feed voltage of 1 V peak, report
$F=r e^{jkr} E$ in the far zone in millivolts. The direction from the
antenna to the observer is $(2,-1,2)/3$. Polarization $p$ is the transverse
projection of the vertical axis, normalized to unit length. Polarization
$q$ is horizontal and transverse. The table uses the finer volume mesh.

| Polarization | Without cube (mV) | With cube (mV) | Difference (mV) | Slope per unit real permittivity (mV) |
| --- | ---: | ---: | ---: | ---: |
| $p$ | −63.301 − j413.965 | −68.432 − j406.269 | −5.130 + j7.696 | −4.995 + j4.548 |
| $q$ | 5.821 − j2.078 | 9.353 − j0.637 | 3.532 + j1.440 | 2.356 + j1.599 |

In $p$ the cube's own radiation contributes $-6.219-j2.669$ mV.
Changes to current on the metal contribute the rest, including the
positive imaginary part. Excluding direct radiation from the block gives
**73%** error in the complex difference, even if its effect on the
metal is included. In $q$ the block radiates $1.988+j0.686$ mV.

The two solid models use the same conductor equation. Refinement goes
from 16 to 24 volume cells across the cube, or 4 to 6 cells along every
face of the boundary. These percentages use the fine volume prediction
of the indicated quantity as denominator.

| Quantity | Difference between fine models | Sum of absolute refinement steps |
| --- | ---: | ---: |
| $p$ change | 0.150% | 0.341% |
| $q$ change | 0.114% | 0.140% |
| $p$ slope | 0.056% | 0.243% |
| $q$ slope | 0.062% | 0.091% |

All four comparisons and spreads fall below the 2% targets. Agreement
on an oblique ray does not certify a complete radiation pattern.

## A second way to compute each entry

[Transmit–receive reciprocity](https://courses.ece.ucsb.edu/ECE594/594I_F09Brown/Notes4.pdf#page=8)
lets us change the source entirely. Pick either real analyzer $a$ and
observer direction $\hat n$. Illuminate all three objects with
$E_{\rm inc}=a\exp(jk\hat n\cdot x)$ V/m,
$H_{\rm inc}=-\hat n\times E_{\rm inc}/\eta$.
With zero impressed port voltage, find the mean axial current $I_R$
through the driven span. With applied voltage $V_T$ when transmitting
and peak amplitude $E_0$ when receiving, our signs give

$$
a\cdot F_T = \frac{-jk\eta}{4\pi}\frac{V_T}{E_0}I_R.
$$

To see the normalization, the far electric field in polarization $a$
is $-jk\eta/(4\pi)$ times the current moment tested by the unit incident
wave. The equivalent magnetic current has the opposite reaction sign.
The [reciprocal matrix](method.md#one-driven-system) exchanges these
tests with the port test $v$ by transposition, giving $V_T I_R/E_0$.

The transmit calculation iterates mutual scattering and sums the
outgoing fields. For reception, eliminate the solid and apply GMRES to
the equation for the remaining metal currents, preconditioned with the
unloaded metal factorization. This includes the incident field on the
solid in addition to the fields from the metal. At the prescribed unit
excitations the two paths agree within $1.6\times10^{-12}$ relative
on all eight main cases. They share reciprocal coupling blocks, so
this chiefly tests the excitations, signs, phasing and field projections.

**Material sensitivity.** Let $c=-jk\eta/(4\pi)$. With each source
normalized to unity, the derivative with respect to the real part of
relative permittivity is

$$
\partial_{\epsilon_r'} (a\cdot F_T)
=c\frac{jk h^3}{\eta}\sum_\ell E_{R,\ell}\cdot E_{T,\ell}
=c\,u_R^T R(\partial_{\epsilon_r'}L)u_T .
$$

The first expression uses the two total internal fields on the volume
grid. The second is its boundary counterpart with
$R=\operatorname{diag}(-I,+I)$ in the [boundary convention](method.md#represent-the-solid-by-its-boundary).
They approximate the same derivative in different spaces.
The volume summands also give derivatives for independently variable
cells. No conjugation enters these complex reactions. On the two small
grids, a centered difference of the transmitted field with step $10^{-4}$
agreed with each corresponding derivative within $1.3\times10^{-9}$
relative. Both reciprocity and differencing meet their 0.01% targets.

Run one calculation at a time with the [joint study dependencies](method.md#run-the-study).

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.joint.receive --small
python -m experiments.physics.joint.receive
python -m experiments.physics.check
~~~
