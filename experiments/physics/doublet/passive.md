# Can a field check locate the worst feeder ring?

**Yes, for the paired profiles on this doublet.** A passive field test
picked the largest common and differential angular current errors at all
six margins on the reserved 12 m / 8 m antenna. Just taking the largest
voltage found 5 of the 12 peaks. With ordinary first harmonics on the
long span, the field test found 6 of 8. The test order also matters.
Adding a fourth harmonic revealed an error at the lower turn that the
third-order reference missed.

## Predict first, compare afterward

The [protocol](protocol.md) fixes the test, controls and reserved case.
Use the [reduced solutions](reduction.md) at 7.1 MHz. CD keeps both paired
shapes on the long straight span. Local keeps ordinary first harmonics
there. Both retain free harmonics through order three near the turns.
Test all rings along the straight pair, including the two tangencies.
The score uses the reduced solution and unprojected matrix. It has no
access to the margin, a richer solution or the current error.

The target is the location of the largest angular RMS difference from
free third order on the same mesh, removing each ring's complex mean.
Count exact ring matches for the two modes separately. The [code](probe.py)
ranks every ring before computing the reserved reference. The earlier
9 m / 11 m cases reuse the [saved peak locations](evidence/solutions2.csv).

| Reaches | Panels | Rings | CD field | CD raw voltage | Local field |
| --- | ---: | ---: | ---: | ---: | ---: |
| [9 m / 11 m](evidence/probe1.csv) | 98 | 25 | 12/12 | 11/12 | 7/8 |
| [9 m / 11 m](evidence/probe2.csv) | 196 | 49 | 12/12 | 5/12 | 3/8 |
| [12 m / 8 m, reserved](evidence/reserved_probe.csv) | 196 | 49 | 12/12 | 5/12 | 6/8 |

All 30 successive CD decreases in peak angular current error across
these three sets coincided with a decrease in maximum field score.
For CD, the first restricted ring below the upper turn was always the
peak. The reserved results give the maximum field projection and the
actual maximum angular error with the same 1 V excitation.

| Upper margin (mm) | Common (µV/m) | Common (nA) | Differential (µV/m) | Differential (nA) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 6.684 | 7,051 | 17.94 | 18,908 |
| 2.32 | 3.094 | 2,179 | 7.867 | 5,616 |
| 18.56 | 0.536 | 379 | 0.775 | 599 |
| 62.64 | 0.147 | 105 | 0.118 | 85.4 |
| 148.48 | 0.0384 | 27.5 | 0.0338 | 24.3 |
| 290 | 0.0113 | 8.06 | 0.0102 | 7.27 |

At 62.64 mm both raw voltage maxima were one ring too far down the
line, at 14.89053 instead of 14.92736 m. With Local at that margin the
common field score favored 11.15 m over the actual peak at 14.92736 m.
The top two field scores were within 0.11% of each other. No two leading
ring scores tied exactly. In the Local controls the differential current
error barely moved after 18.56 mm, even with more freedom near the ends.

## What does the test measure?

For a linear hat $u$ with unit value at a node and zero at the adjacent
nodes, take the [surface current coordinates](../../bends/methods.md#surface-equation)
$I=u f$ and $H=u' g$ with $f$ a sine or cosine of order 1 to 3 and $g$
its zero-mean angular primitive with $g'=-f$. Then $\partial_s I +
\partial_\phi H=0$. This circulation tests the tangential electric field
on two adjacent panels. It is insensitive to a pure potential gradient.

The nonconstant axial nodal rows of $b-Ax$ are precisely the reaction
voltages for these unit tests. The retained combinations vanish by
Galerkin testing. Rotate into the common facing convention and take
the half-sum or half-difference across wires to obtain $r$. The raw
score $\|r\|_2$ changes with panel length. Normalize using the physical
[projection norm](../../bends/boundary.md#what-is-being-measured).
For panel length $l$ and metric $h$, each side of a hat contributes

$$
M_l=\frac{l}{3}\langle h f f^T\rangle+
\frac{a^2}{l}\langle g g^T/h\rangle .
$$

Here $f,g$ collect all angular tests and brackets denote the angular
average. Sum over the two panels, rotate the Gram matrices and average
across the two wires. For support length $L$ per wire the field score
is $\sqrt{r^*M^{-1}r/L}$ in V/m. Exact integration gives a lower bound
on the tangential field RMS over the paired support. The computation
uses 64 angles for the metric. It supplies no current error bound and
does not test for errors in the angular mean.

## When the test sees more than the reference

Applying fourth-order tests to the **unchanged** 98-panel CD currents
found only 8/12 third-order peak locations. In a [follow-up](probe_audit.py)
we kept those predictions and compared the same currents against
[free fourth order](evidence/probe4.csv). All 12 locations matched.
With the 290 mm margin, the differential error against order three peaked
at 7.34 nA at $z=14.70$ m. Against order four it peaked at 252 nA at
the **lower** tangent, $z=1.005$ m. The fourth-order field projection
there stayed near 0.247 µV/m over the three widest margins. Extending
the third-order region cannot supply a missing fourth harmonic.

As a check, [reintegrating the two tangential components](evidence/rectangular.csv)
on three supports for the 62.64 mm case used [rectangular panel pairs](../../bends/boundary.py)
with integration order 10 instead of 8. The largest complex moment
difference was 0.191 pV. This uses separate testing and assembly with
the same Green function and integration kernel. It checks the reaction
calculation. A broader field check would also vary axial test spacing
and include tests sensitive to surface charge.

## Reproduce

Use NumPy, SciPy and a C++17 compiler with OpenMP. Run from the checkout.
The last command checks the stored tables and the field normalization.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.doublet.probe /tmp/doublet
python -m experiments.physics.doublet.probe /tmp/doublet --reserved
python -m experiments.physics.doublet.probe_audit /tmp/doublet
python -m unittest experiments.physics.doublet.test_probe
~~~

The follow-up reads the original fourth-order predictions from
`evidence/probe1.csv` so they stay fixed when the reference changes.
