# Insulation near one wavelength of wire

At the five [square loop readings](../../lab/independent/landmarks.csv)
the jacket's electrical radius $k_0 b\sqrt{|\epsilon_r|}$ reaches
0.081–0.088. This exceeds the original 0.05 limit for routed jackets.
The [wave calculation](../README.md) retains propagation between charge
sheets, but approximates the vector potential in the plastic and
projects its leading radiating moments onto the metal. How much
difference do those approximations make at the higher frequencies?

## Straight controls

Keep the 203.2 mm length, 0.3175 mm metal radius, 1.8542 mm outer radius,
$\epsilon_r=2.3$ and a 2 mm voltage span. Straighten the loop and leave
the two tips open. Now [a Maxwell solver](../../../docs/insulation.md)
can resolve the fields throughout the insulation independently. Use
the five normalized perimeters as $L/\lambda_0$ for that dipole.

[Direct comparisons](straight.csv) use 1 V peak along $+z$.
The table takes the magnitude of the complex admittance difference.
Each maximum is over the stated group of straight dipoles.

| Case | Largest difference | Relative to Maxwell | Change from 104 to 184 panels |
| --- | ---: | ---: | ---: |
| 11 [dipole readings](../../lab/eight/predictions.csv) above the old limit | 0.000317 mS | 0.0484% | 0.0028% |
| 5 square loop frequencies, 1373–1500 MHz | 0.000976 mS | 0.0430% | 0.0015% |
| 5 controls at electrical radius 0.08999 | 0.003531 mS | 0.0544% | 0.0011% |

Use the [graded meshes](../axial/routed.py) with zero angular order and
integration order 10. Compare 184 panels with Maxwell level 2, except
for the 11 readings where the archived solutions use level 1. Raising
the axial level from 1 to 2 on the other ten cases changes admittance
by at most 0.0035%. The largest disagreement in complex broadside field
is 0.0368%, in jacket heat 0.123%. The power imbalance stays below six
parts per million.

For the five [limit controls](check.py) keep the metal radius and
drive. The first uses the same 203.2 mm dipole with $2.3-j0.01$.
The others take lengths of 0.42 or 0.45 wavelengths to test the
resonant region, with radius ratios of 1.5 or 6 and relative
permittivities of $3$, $2.3-j0.01$, $1.2-j0.05$ and $1-j2.8$.
The largest admittance discrepancy belongs to the last case.

These checks support a limit of **0.09** for continuous insulation
touching the metal with $b/a\le6$ and $|\epsilon_r|\le3$. Keep **0.05**
outside that range. They sample a range of material losses and
frequencies. They give no general error bound for other drives, bends
or nearby objects. Grade the mesh near the voltage span. For the lossy
203.2 mm limit case the 51-panel default layout at order 8 differs from
level 1 by 0.67% in admittance, against 0.042% on the finer pair.

## Local drive on a square

Keep the [perimeter and feed](../../../research/validation/roundloops/model.py)
and use four quarter turns of radius $2b$ joined by straight segments.
The highest reading puts $L/\lambda_0=1.01678$. Compute the bare metal
electric field $\mathbf E$ throughout the region that the jacket will
occupy. At air, with terminal current $I$, reciprocity and dissipated
work give the first derivatives

$$
\partial_{\Re\epsilon_r} Z
=-\frac{j k_0}{\eta_0 I^2}\int\mathbf E\cdot\mathbf E\,dV,\qquad
\partial_{-\Im\epsilon_r}P_{\rm jacket}
=\frac{k_0}{2\eta_0}\int|\mathbf E|^2\,dV.
$$

[Integrate](air.py) in arc length, log radius and azimuth. Check the
volume against $\pi(b^2-a^2)L$ and two reflection symmetries pointwise.
Compare the results to forward differentiation of the routed solve
with a jacket at $\epsilon_r=1$. Both methods use the same bare
currents. This tests the response to a small change in permittivity.

On the [62-panel mesh](air.csv), with angular order one, the direct
integral gives $21.482+j286.153$ Ω against the model's
$21.511+j286.275$ Ω, a 0.0435% difference in the impedance derivative.
The heating derivatives are 7.06040 and 7.06310 mW, within 0.0383%.
Raising the integration counts from 4 to 6 per half-panel, 6 to 8
through the annulus and 8 to 12 angles changes these integrals by
less than 0.000036%. On 34 panels the differences between the methods
are smaller, 0.0248% and 0.0116%. Mesh refinement affects the comparison
more than integration order.

For a separate [radiation check](../projection/README.md), keep the
currents from a solve at $\epsilon_r=2.3-j0.01$. Restore the six
interior profiles and integrate the volume polarization against
outgoing plane waves. Compare the sum of metal and volume fields
to the field from the solver's projected currents. The [probe set](far.csv)
uses both signs of the three axes and all eight cube diagonals.
The largest change in the complex electric vector is 0.0133% of the
total field. This isolates the current projection at fixed polarization.

## Uniform drive on a circle

The [circular reference](torus.md) solves the Maxwell transmission
problem with a 1 V peak drive distributed around every latitude of
the metal. Use $\epsilon_r=2.3-j0.01$ and electrical radius 0.08999
on the same wire. The [four major radii](circle.py) match the three
corner radii in the square study and the circle of equal perimeter.
For each control, subtract the matching bare impedance to obtain
the coating shift.

All currents circulate without building up charge. This gives a
particularly sensitive test of how the model treats magnetic
coupling across the plastic. It omits the strong charge response
excited by a short feed.

Compare cosine modes through 10 and 18 with integration orders 24 and
40 on the meridian, and routed angular orders 2 and 4 with integration
orders 8 and 12 on four quarter turns. Use the finer pair for the
comparison between methods. In the [results](circle.csv) each
percentage uses the matching Maxwell quantity as denominator.

| $R/b$ | Maxwell shift in Ω | Error in total $Z$ | Error in shift | Error in heat |
| ---: | ---: | ---: | ---: | ---: |
| 1.5 | $0.000706+j0.084337$ | 0.0218% | 19.29% | 18.90% |
| 2 | $0.001557+j0.173373$ | 0.0221% | 14.40% | 14.07% |
| 3 | $0.004814+j0.435148$ | 0.0174% | 7.91% | 7.57% |
| 17.442 | $3.235015+j12.726642$ | 0.0044% | 0.68% | 0.31% |

Bare impedances agree within $7\times10^{-12}$ relative. The refinement
changes each quantity by less than $4\times10^{-11}$ relative for the
meridian calculation and 0.039% for the routed calculation.
The routed model underestimates the magnitude of the coating shift
and the heat on all four circles.

**The square uses $R=2b$ on each corner.** On a full circle of this
radius the missing reactance is 24.96 mΩ and the missing heat is
7.36 nW for 1 V. The corresponding four turns on the square occupy
11.47% of its perimeter. The local current is different on each bend
and there is charge along the wire. Applying the 14% discrepancy to
the square's entire coating shift would have no physical basis.
The bare-field comparison above includes that charge but tests only
the slope at air. A full transmission solution on the coated square
would test the two effects together at finite contrast.

The [magnetic correction trial](curvature.md) traces this discrepancy
to the straight radial profile and to curvature. It predicts both
effects at a reserved radius. A separate scale estimate on the
square puts the change in its normalized resonance near
$-0.0000074$ if the magnetic discrepancy acts as a local series
impedance. The installed solver and the reported loop sweep use
neither adjustment.

## Reproduce

The first two commands check the archived comparisons with the standard
library. For new data use PyTorch, NumPy, SciPy and a C++17 compiler.

~~~sh
python -S -m experiments.sleeve.periodic.check
python -S -m experiments.sleeve.periodic.check_loop
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.sleeve.periodic.test_torus
out=$(mktemp -d)
python -m experiments.sleeve.periodic.study "$out/straight.csv"
python -m experiments.sleeve.periodic.air "$out/air.csv" coarse main --far "$out/far.csv"
python -m experiments.sleeve.periodic.circle "$out/circle.csv"
python -S -m experiments.sleeve.periodic.check "$out/straight.csv"
python -S -m experiments.sleeve.periodic.check_loop "$out"
~~~
