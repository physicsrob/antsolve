# Static magnetic coupling in a driven antenna assembly

[The single-body study](../static/README.md) found that at 71 kHz
quadrature error in a dielectric's static magnetic coupling can reverse
the sign of its material derivative. This study tests what a driven
metal antenna sees when that body scatters back onto it.

**Outcome.** Antsolve now enforces the static identity in dielectric
self reactions, and the live air comparison uses the same operator.
At 71 kHz, changing integration order moved the resistance of a strip
next to two lossy bodies by 27%. With the correction the same change
moved it by 0.009%. Power balanced in both calculations. A
[second projection and volume check](installed/README.md) follows the
correction through the installed placement, two-block and feeder examples.

## Setup

[check.py](check.py) uses the normal Antsolve surface preparation,
excitation, solve, fields and power accounting. The only substitution
is a scoped test wrapper around `solid.matrix` selecting
`loop_correction=False` or `True` in both fixed and differentiated
assemblies. The dielectric cache is cleared before each comparison.
All cases use the same metal mesh and mutual integration order 8.
These are numerical and analytical controls without measured data.

The 36 cm × 4 cm horizontal metal strip sits at $z=0.25$ m. Its
central 3 cm span carries a uniform impressed field for 1 V peak.
The 28 triangles give 33 metal unknowns. An offset dielectric box
measuring 130 × 64 × 150 mm is centered at (105, 125, 250) mm.
Its 2 × 1 × 2 surface subdivisions add 96 unknowns. A second,
separate solid in the finite-contrast cases is a polygonal torus
centered at (−100, −128, 245) mm, with major radius 35 mm and
minor radius 12.25 mm. Six sectors and four facets per cross section
add 144 unknowns. The ground cases use soil of relative permittivity
13 and conductivity 5 mS/m with spectral order 8.

## Transparent box

Remove the box and solve the driven strip on its own. Sample the
complex field $E_0$ throughout the volume the box will occupy, including
the reflected field in the ground case. With the peak drive held at 1 V,
the air-limit derivatives are

$$
 \left.\frac{\partial Y}{\partial\epsilon_r}\right|_1
  =\frac{i k}{\eta_0}\int_V E_0\cdot E_0\,dV,\qquad
 \left.\frac{\partial P_{\rm box}}{\partial\tau}\right|_0
  =\frac{k}{2\eta_0}\int_V |E_0|^2\,dV ,
 \quad \epsilon_r=1-i\tau .
$$

The sign of the first identity follows from reciprocity. The derivative
of the reaction under a fixed current drive has the opposite sign.
Changing from impedance to admittance introduces another minus sign
and the squared feed current. The field is already normalized to the
1 V drive. The second identity is the first-order volume loss.

The volume rule uses four and six Gauss nodes per axis. It shares the
strip solve with the tested model and bypasses the dielectric boundary
equations. In the complete model, forward differentiation with respect
to $\tau$ gives the heat slope and $-i\partial Y/\partial\epsilon_r$.

The table gives relative errors against the six-node volume rule.
Increasing the rule from four to six nodes changed either reference
by at most 0.10%. The order column refers to surface self reactions.

| Frequency | Order | Original admittance slope | Corrected admittance slope | Original heat slope | Corrected heat slope |
| --- | ---: | ---: | ---: | ---: | ---: |
| 71 kHz | 8 | 77.44% | 1.987% | 77.44% | 1.987% |
| 71 kHz | 12 | 0.600% | 1.983% | 0.600% | 1.983% |
| 7.1 MHz | 12 | 1.982% | 1.982% | 1.982% | 1.982% |
| 325 MHz | 12 | 1.389% | 1.391% | 0.613% | 0.614% |
| 325 MHz over soil | 12 | 2.309% | 2.311% | 0.677% | 0.677% |

At 71 kHz the original order 12 slopes are closer to the references.
The sensitivity to quadrature explains the recommendation. Changing
order from 8 to 12 shifts the original slopes by 78.51% and the
corrected slopes by 0.0046%, relative to order 12. The residual
scattering of the transparent box, measured by
$|Y-Y_{\rm bare}|/|\partial Y_{\rm volume}/\partial\epsilon_r|$,
falls from 61.96% to 1.37% at order 8 and from 3.50% to 1.38% at
order 12. The mesh still limits accuracy.

## Coupled losses and sensitivity

At 71 kHz set the box permittivity to $4-0.2i$ and the torus to
$2.3-0.08i$. The nearly $-995$ kΩ reactance dominates the complex
impedance. Reporting the real part separately reveals the large
change in accepted power.

| Self order | Correction | Resistance (Ω) | Box heat (pW) | Torus heat (pW) |
| ---: | --- | ---: | ---: | ---: |
| 8 | Off | 212.785 | 85.980 | 21.737 |
| 12 | Off | 291.164 | 51.072 | 95.461 |
| 8 | On | 109.031 | 50.616 | 4.43533 |
| 12 | On | 109.041 | 50.621 | 4.43564 |

Relative to order 12, the order change moves the original box and
torus losses by 68.35% and 77.23%. With the correction the changes
are 0.0092% and 0.0071%. The same comparison using the full complex
impedance alone would show just 0.292% and 0.00010% respectively.

At 325 MHz set the box to $25-i$ and keep the torus unchanged. At
order 12 in free space and over soil, enabling the correction moves
the complex impedance by at most 0.000025% and either heat by at most
0.00105%. Over soil, perturb the box permittivity by $(1-0.04i)x$
while translating the torus by $(0,0.020,0.008)x$ metres. Reverse
differentiation gives a corrected total heat slope of 1.211141 µW
per unit $x$. A centered difference with step 0.001 agrees to
$1.7\times10^{-8}$ relative. Applying the correction changes this
derivative by 2.46 parts per million.

Across all finite-contrast cases, input and both losses are positive.
The sum of radiated, ground and absorbed power agrees with accepted
power to $3.8\times10^{-10}$ relative. An $x$-polarized wave from
$(0,0.6,0.8)$ gives $-i k\eta_0 I_{\rm rx}/(4\pi)$ within
$1.6\times10^{-8}$ relative of the transmitted far field in that
direction. The solve residuals are below $1.7\times10^{-11}$.
Even the unstable solutions meet these checks. Changing quadrature
tests a distinct source of error.

The finite-contrast cases check consistency. Their absolute accuracy
still requires mesh refinement or an independent solution. The torus
exercises a body with a handle. The [separate period check](../static/README.md#global-cycles-and-high-frequencies)
explains why the correction acts only on local vertex currents and
why mixed local and global coupling can retain an error. At still
lower frequencies cancellation in other blocks can dominate.

## Existing evidence and integration

[legacy.py](legacy.py) uses the final mesh of the
[live air test](../../joint/air/test_air.py) with a driven dipole,
an air cube and an optional metal plate. It compares the original
iterative block elimination with a direct dense solve of the same
blocks. In the original formulation all six comparisons consume at
most 6.2% of the existing tolerance. Enabling the correction only in
the direct solve would move the translation derivative by
0.0000242 Ω/m without the plate and 0.0000264 Ω/m with it. Those
discrepancies would be 84 and 90 times the comparison tolerance.
The impedance and material derivative stay within tolerance. This is
a prediction of the impact of mismatched operators on a live test.

Use the same correction for cached and differentiated solutions in
[Antsolve's assembly](../../../antsolve/solvers/joint/assembly.py)
and for the live [air comparison](../../joint/air/model.py). Keep
the tolerance and the uncorrected low-level option for reproducing
prior studies. The direct material partial is unchanged. The static
term being removed vanishes exactly for the chosen currents at any
frequency, so the control needs no threshold in hertz.

The retained wall, low-frequency, single-body and solid comparisons
replayed successfully at `9295efd`. These replays check stored
records and do not recompute solutions.

## Reproduction

The [assembled measurements](systems.json) and
[air comparison](legacy.json) use the solver at `9295efd`. From the
repository root with the research environment, SciPy, a C++17
compiler and one BLAS thread, run

```sh
python -m experiments.lab.loops.check --refresh
python -m experiments.lab.loops.legacy
python -B -S -m experiments.lab.loops.replay
```

Use `--write` in place of `--refresh` to resume missing cases.
[replay.py](replay.py) requires only the standard library. The
existing evidence checks were

```sh
python -B -S -m experiments.field.wall.check
python -B -S -m experiments.field.low.replay
python -B -S -m experiments.lab.static.replay
python -B -S -m experiments.joint.solid.compare
```
