# Can we recover the copper example without eliminating the insulation?

## Comparison fixed before running

Use the [two copper surface calculations](../site/README.md) with
and without insulation. Repeat all four states with the volume panel,
using the same 1 V drive at 7.1 MHz, 58 MS/m conductor and soil. Keep
the metal current $J$ and the polarization coefficients $p$ as separate
unknowns in the wire factorization and each response to the wall.
Put the drive and internal surface impedance only on the metal rows.
Retain wall meshes of 7 and 8 cells through the thickness and the
196-panel wire mesh. The [perfect-conductor study](README.md)
already varies the other discretizations.

Keep the [surface protocol](../site/protocol.md) thresholds for the
complex wall shift (1%), wall-motion slope (3%), wall heat (1%),
common and differential currents (2% and 0.1%) and the change in wall
shift due to insulation (1%). Test these on the finer volume mesh
against the surface calculation and between the two volume meshes.
Compare copper and jacket heating within 0.5% and no-wall complex
impedance within 0.001% of the corresponding surface values. Require
power imbalance below 0.1%, reciprocal reconstruction of each shift
within 0.1 µΩ and agreement between sampled and matrix copper work
within $10^{-9}$ relative. Also report how much the wall shift changes
when perfect metal is replaced by copper, a much smaller difference.

This tests two implementations of the same projected wire physics.
Both retain the same surface impedance model, charge kernels and
leading moments on the jacket. The wall and soil are evaluated
separately by each implementation. Neither calculation represents
a connector or balun.

## Where the source acts

A voltage source does work on the electrons in the metal. The current
responsible for the field outside the jacket also includes moving charge
in the plastic. Put copper loss on that combined current by mistake and
a change in the insulation could appear as a change in metal resistance.

The [explicit calculation](copper.py) uses the same current coordinates
as the [reduced system](../README.md#elimination-drive-and-work).
Take $U$ and $B$ for **perfect metal**. Define $Z$ as the perfect
wire operator including soil, $A=j\eta_0 k$, $R$ as the internal
surface impedance matrix, $C=AU$ and $L=-A(M/\chi+B)$. In the
exterior current $H=J+Wp$ and polarization $p$ the perfect wire
has blocks $Z,C,C^T,L$. Change variables and then add $R$.

$$
\left[
\begin{array}{cc}
Z+R & ZW+C \\
W^TZ+C^T & L+W^T Z W+W^T C+C^T W
\end{array}
\right]
\begin{bmatrix}J\\p\end{bmatrix}
=
\begin{bmatrix}f+r\\ W^T r\end{bmatrix}.
$$

Here $f$ is the impressed drive and $r$ the field returned by the
wall. At each volume iteration solve this whole system with $f=0$
for the return field. Add it to the solution with $r=0$ by linearity.
All coefficients of $p$ remain in the factorization. As in the
production calculation, auxiliary profiles inside each cross section
have already been combined in the material matrix $M$. Only the first
block receives $f$ and $R$. Both blocks receive $r$.
An [independent sampled integral](../../../tests/joint/test_loss.py)
evaluates the complex conductor work on every solution. Its skin
impedance uses a continued fraction and its angular integral samples
128 azimuths on the tube.

The [bent-wire unit test](test_copper.py) first compares the two ways
of solving a common matrix. It checks $J$, $H$, jacket heat and copper
work both with and without a prescribed return field. In the installation
we also change the numerical representation of the panel and compute
the return field self-consistently.

## What changed?

The [volume solution](copper.csv) retains 1,369 metal and 1,971
polarization unknowns on the insulated tube. With the wall absent
its impedance differs from the [surface solution](../site/copper.csv)
by 0.17 µΩ. With the wall present compare the smaller signals directly.
Percent differences use the magnitude of the unrounded fine volume
result. Current is measured at the 8 m cut with both legs counted upward.

| Insulated copper at 1 V peak | Surface | Volume | Difference |
| --- | ---: | ---: | ---: |
| Wall shift, Ω | −0.241371 + j0.285012 | −0.240655 + j0.284074 | 0.317% |
| Wall motion, Ω/m | +2.64143 − j3.26781 | +2.63304 − j3.25590 | 0.348% |
| Common current, µA | −0.44254 + j2.13971 | −0.44129 + j2.13523 | 0.213% |
| Wall heat, nW | 11.5153 | 11.5199 | 0.040% |
| Copper heat, µW | 7.917905 | 7.917899 | 0.000074% |
| Jacket heat, µW | 0.6420779 | 0.6420771 | 0.00013% |

The [bare copper control](../site/copper_bare.csv) gives a larger
wall shift in both methods. The interaction $D$ from the
[measurement plan](../bench/README.md) is $0.148547-j0.097598$ Ω
on the surface mesh and $0.148092-j0.097323$ Ω in the volume.
Removing one cell through the thickness changes the latter by 0.096%.
The two methods differ by 0.299%.

Even the difference between copper and perfect metal is visible.
For the insulated doublet, replacing perfect metal by copper changes
the wall shift by $2.211-j10.047$ mΩ in the surface calculation
and $2.203-j10.017$ mΩ in the volume calculation. The discrepancy
is about 30 µΩ. The purpose of keeping more figures here is to test
the subtraction. Wall position, feed dimensions and materials would
need separate uncertainties for an actual measurement.

Across the eight volume states the largest power imbalance was below
$9\times10^{-11}$ of accepted power. The two evaluations of complex
copper work differed by less than $10^{-15}$ relative. Reconstructing
the wall shift by reciprocity differed from direct subtraction by
less than $3\times10^{-13}$ Ω. These three comparisons check internal
consistency. Both implementations still assume the same thin jacket.

## Reproduce

The first command uses only the Python standard library. Recomputing
the volume records requires the package, SciPy and a C++17 compiler.
Use a fresh output directory for the simulation.

~~~sh
python -S -m experiments.sleeve.volume.check_copper
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest experiments.sleeve.volume.test_copper
python -m experiments.sleeve.volume.copper "$out/copper.csv" --cache "$out/cache"
python -S -m experiments.sleeve.volume.check_copper "$out/copper.csv"
~~~
