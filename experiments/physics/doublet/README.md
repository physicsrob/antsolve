# Does the common-mode profile survive unequal antenna arms?

**Yes, in the middle of this ladder line.** With 9 m and 11 m arms,
the equal-charge shape reconstructs the common current at mid-height
with an RMS error of 0.00811% of its mean. Applying the differential
shape to both wires misses by 5.67%. Near the bends even the direction
of current crowding can change.
The [direct reduced solve](reduction.md) tests how far down the feeder
to keep extra angular harmonics. A [passive field check](passive.md)
locates the worst ring on a second doublet before computing its reference.

This tests the [close-wire](../../../research/physics/close-conductors.md)
and [bend](../../../research/physics/bends.md) proposals on the
[7.1 MHz doublet](../../bends/methods.md#geometry-and-drive). The 14 m
feeder consists of two perfectly conducting tubes in free space with 1 mm
radius and 50 mm between axes, or $x=25$ diameters. Changing the arm
reaches to $10-\delta$ and $10+\delta$ m leaves the bends, paired spans
and 1 V peak, 40 mm drive unchanged. The drive is on continuous metal.

## Predicting the current around each wire

The [new angular cuts](evidence/cuts.csv) come from two [surface
solutions](extract.py) with $\delta=5$ mm and $1$ m. They use the
[smooth tube](../../bends/surface.py) with 98 axial panels, a quadratic
mean and free sines and cosines through order two. The [equal-arm
controls](../../bends/evidence/tem.csv) use 98, 196 and 294 panels.
Multiply the stored normalized harmonics by each wire's own complex
mean before combining them.

Use axial current in $+z$ on both wires. Measure angle from the gap
about $+z$ on each, reversing the sine signs on the negative-$y$ wire
relative to the [stored frame](../../bends/tem.py). At each height let
$C$ and $D$ denote the half-sum and half-difference of these angular
profiles, positive-$y$ wire first. Each has the form

$$
2\pi a K_z = I + A_1\cos\phi + A_2\cos2\phi + B_1\sin\phi + B_2\sin2\phi .
$$

Use the [two electrostatic shapes](../coupled/method.md#two-transverse-shapes).
The D coefficients are $p_m=2\exp(-m\operatorname{acosh}x)$ and C uses
twice the equal-charge moments. Their first cosines are +0.040016 and
−0.039984 respectively. The static prediction sets $A_m=p_m I$ and
$B_m=0$. It needs the **solved means** for both modes. The transverse
model alone cannot determine the current split.

The [comparison](evidence/profiles.csv) shows angular RMS error through
order two divided by $|I|$, as a percentage, for $\delta=1$ m. First
order keeps the observed $A_1,B_1$ and drops order two. The last column
adds $A_2=(p_2/p_1)A_1$, leaving $B_2=0$. This tests whether the first
harmonic predicts a second harmonic held out of the fit.

| Height (m) | Mode | Uniform | Static | First order | First order with predicted second cosine |
| ---: | :---: | ---: | ---: | ---: | ---: |
| 1.01 | C | 0.578 | 3.40 | 0.123 | 0.112 |
| 8 | C | 2.84 | 0.00811 | 0.0567 | 0.000000724 |
| 8 | D | 2.84 | 0.0303 | 0.0568 | 0.00000124 |
| 14.89 | C | 2.69 | 0.187 | 0.0620 | 0.00846 |
| 14.98 | C | 4.35 | 4.00 | 0.171 | 0.132 |
| 14.98 | D | 5.21 | 4.92 | 0.0758 | 0.115 |

* **Between the bends** the prediction of $A_2$ misses by less than
  0.014% of $|A_2|$ for both modes at heights 4, 8 and 12 m and both
  exchanges. At 8 m the C ratio $A_1/I$ changes by less than $6\times10^{-8}$
  in absolute value from 5 mm to 1 m exchange. Its second-cosine error
  is 0.0013%. Using the D ratio on C gives 0.0794%. At this wide spacing
  the two ratios are close. The
  unscaled matrix of the two cosine columns has condition number 125,000.
  Fitting both columns freely to two cosines would reproduce any pair
  of values and would leave no independent test.
* **Near the upper turn** the C second-cosine error grows to 13.2%, 27.9%
  and 77.3% at 100, 50 and 10 mm below the tangent. At 10 mm the D ratio
  $A_2/I$ has negative real part. Adding the predicted positive correction
  makes it worse. The sign persists on all three equal-arm grids, while
  the magnitude relative to the mean moves from 0.107% to 0.063% to
  0.063%. At the lower turn, 5 mm above its tangent, the normalized C first
  cosine has positive real part, reversing the static prediction. The C mean
  there is only 3.86 µA at $\delta=1$ m.

These are reconstructions of a truncated angular solution. They give no
error bound for higher harmonics, a compressed solve or a physical antenna.
The [projected solutions](reduction.md) test this directly on two axial
grids with a fourth-order angular check. The largest common and differential
errors move with the boundary of the fully resolved region.

## A false common signal from point samples

A point value of $2\pi a K_z$ is in amperes. Taking one such value
on each wire and averaging them gives a tempting proxy for common
current. On the same physical $+x$ side of both wires the two angles
are $+\pi/2$ and $-\pi/2$. Their half-sum is
$I_C-A_{2,C}+B_{1,D}$. Instead pair the first point with its image under
a half-turn around the feeder axis. Both angles are now $+\pi/2$,
giving $I_C-A_{2,C}+B_{1,C}$.

At [8 m](evidence/midpoint.csv) with equal arms, same-side samples give
0.637, 0.640 and 0.641 µA across the three meshes. The matched points
cancel to numerical zero. With 5 mm exchange the ring mean is 2.130 µA
in magnitude. The complex error falls from 29.85% to 0.0802% with matching.
For these order-two currents, averaging four equally spaced angles on
each wire recovers its mean exactly. These are mathematical samples of
the solved sheet, without any probe hardware.

## Sensitivity to moving the tips

Use both arm orientations in the [archived currents](../../bends/evidence/common.csv).
Estimate the signed derivative at symmetry from centered differences
$S_h$ at 5 and 10 mm with $(4S_{5}-S_{10})/3$. At 196 panels and order
two the [midpoint slope](evidence/sensitivity.csv) is
$-24.556+j425.365$ µA/m. The step estimates differ by 2.3 parts per
million. Switching to uniform current changes the slope by 82 parts per
million, and dropping only order two changes it by 0.055. Extending the
linear estimate to a 1 m exchange misses the complex response by 3.11%.

An [independent check](evidence/triangles.csv) uses the [triangular
line](../../bends/evidence/rwg_line.csv) at 1 m exchange. With 196 axial
panels, first order differs from unrestricted current on 12-sided rings
by 0.043 parts per million at mid-height. First and second order differ
by 0.046 parts per million on circles. The two reference values differ
by 0.443% across the change in geometry and discretization. Their complex
corrections from uniform current differ by 5.46% relative to the smooth
correction. A stable common mean can coexist with large local angular errors.

## Reproduce

Run the table analysis and tests from the repository root with NumPy and
SciPy. These use the archived and newly saved cuts.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.doublet.study /tmp/doublet
python -m unittest experiments.physics.doublet.test_study
~~~

To repeat the two surface solves as well, use a C++17 compiler with OpenMP.

~~~sh
python -m experiments.physics.doublet.extract /tmp/doublet
python -m experiments.physics.doublet.study /tmp/doublet --cuts /tmp/doublet
~~~
