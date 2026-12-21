# Where the insulation stops matters

**A 203.2 mm dipole in air resonates near 702 MHz. A jacket flush with the
ends lowers the modeled resonance to 623 MHz. Expose 4 mm of metal at
each tip and it rises by 9.37 MHz.** Removing 2 mm of jacket around the
feed instead moves it by just −0.15 MHz.

The wire is an open PEC tube, 0.315 mm in radius. A concentric dielectric
of relative permittivity 2.3 extends out to 1.85 mm. The uniform 1 V peak
drive acts over 2 mm of continuous metal in every comparison. The dimensions
come from the [earlier insulation study](../../physics/jacket/README.md#what-shifts-the-dipole-resonance).
The drive width is an assumption. This tests a specified mathematical model.
The discrepancy with the published measurement remains unexplained.

## Four resonance checks

Locate a local zero of input susceptance by interpolation across the
known crossing. Check the resulting frequency directly and then repeat
on a finer mesh. Length is expressed in free-space wavelengths. The
[records](roots.csv) include both endpoint susceptances.

| Insulation | Level 2 length / wavelength | MHz | Conductance (mS) | Archived length / wavelength |
| --- | ---: | ---: | ---: | ---: |
| Bare | 0.475891 | 702.13 | 13.8994 | 0.475887 |
| Flush | 0.422578 | 623.47 | 17.0095 | 0.422578 |
| Removed at feed | 0.422477 | 623.32 | 17.0199 | 0.422477 |
| Removed at tips | 0.428926 | 632.83 | 17.0069 | 0.428927 |

The bare [reference](../../physics/jacket/resonance.csv) uses a
[spectral integral equation](../../physics/jacket/spectral.py).
The finite-jacket reference uses [independent assembly and a sparse
direct solver](../../physics/jacket/maxwell.py) with the same field
equation. Local brackets extend 0.0002 either side of each archived
crossing. The largest residual susceptance after interpolation is
0.0024% of conductance at level 2. At these same frequencies the finer
mesh moves the estimated zeros by at most 0.00000026, using the measured
bracket slopes. These checks establish local crossings only.

## Loss and material derivatives

At 0.435 wavelengths, changing the flush material to $2.3-j0.1$ puts
**385.18 µW of heat** into the annulus at one volt peak. Use the same
field for the port reaction and a separate positive integral of both
electric field components in the jacket.

| Level | Grid nodes, including both sheet faces | Admittance (mS) | Heat (µW) |
| ---: | ---: | ---: | ---: |
| 1 | 19,154 | 12.72714 − j4.60386 | 385.190 |
| 2 | 37,136 | 12.72698 − j4.60398 | 385.184 |
| 3 | 63,956 | 12.72692 − j4.60403 | 385.182 |

[Separate changes](levels.csv) to corner grading, element degree
and the absorbing region move the level-two admittance by at most
11 parts per million and heat by 9 parts per million. Giving the
annulus air properties agrees with removing it within 0.90 parts per
million in admittance, despite a change in radial mesh. The largest
original-system relative residual across both tables is
$6.12\times10^{-7}$. Stronger corner grading increases the spread of
matrix coefficients and can raise the residual even as the observables
converge.

Changing the material by $(1-0.3j)t$ gives a level-two
[directional derivative](gradients.csv) of $-6.75333-j3.64252$ mS
in terminal admittance and $+579.12$ µW in heat per unit $t$. Forward
and reverse PyTorch derivatives differ from extrapolated centered
differences by less than 0.84 parts per million for admittance and
0.15 for heat. The complex admittance derivative with respect to
permittivity differs from the [archived control](../../physics/jacket/power.csv)
by 0.0051%.

The original tables used the vacuum operator plus a correction
$(1/\epsilon_r-1)K$ to the stiffness. The current solver assembles
$K/\epsilon_r-k^2M$ directly to avoid cancellation at high contrast.
[Three level-one checks](spot.csv) retain this change separately.
Transparent results are identical. Relative changes in admittance
and heat stay below $1.5\times10^{-8}$ for the lossy wire and
$5.2\times10^{-11}$ for the [285 MHz collar](../gap/work-1.csv).

## Scope and reproduction

The [meridian solve](method.md) assumes rotational and midplane symmetry.
It resolves the air inside an open wire, or can instead model capped rods
and a [physical feed gap](../gap/). See the [radiation checks](../flux/)
for far fields. A nearby object breaking the symmetry, bends and a
physical connector need other models.

The mesh stays fixed as permittivity varies. The solver checks material
wavelength against actual jacket cells, the residual of the original
equations and passive power bounds. See the [resolution limits](method.md#mesh-and-exterior)
before using high-permittivity or strongly absorbing jackets.

The [protocol](protocol.md) sets the comparisons. The first command
uses saved data and the Python standard library. For the other checks
install the ordinary NumPy and CPU PyTorch dependencies.

~~~sh
python -m experiments.field.axial.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.axial.test_axial
python -m experiments.field.axial.study /tmp/axial-results all
python -m experiments.field.axial.check /tmp/axial-results
~~~
