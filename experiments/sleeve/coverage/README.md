# Where a routed jacket ends

[Cut the insulation without cutting the conductor](../../../docs/insulation.md#insulation-on-a-routed-tube).
For the [203.2 mm dipole](../../../docs/coated-dipole.md), exposing 4 mm of
metal at each tip reduces the reactance by about 12.74 Ω at 623.47 MHz.
Exposing 4 mm each side of the midpoint increases it by about 0.49 Ω.
The same amount of plastic comes off in both cases.

## How the cut enters the calculation

Measure distance in metres from the first ring along the centreline.
For these symmetric cuts on a path of length $L$, retain material where
$\mathrm{start}\leq |s-L/2|\leq \mathrm{end}$. A sleeve occupies
one contiguous interval, with a separate expansion on each interval.
The [mesh helper](../../../antsolve/solvers/joint/_coverage.py) inserts
cuts in straight or curved panels at those physical distances. It
preserves the transported frames and copies each parent's imposed
voltage gradient to its children.

An exposed waist on a closed loop leaves **one** sleeve across the first
ring. Its axial polarization is continuous through that ring. Two
fictitious annular ends there would leave the wrong field even if the
two faces had zero separation. A [change of starting ring](../../../tests/joint/test_coverage.py)
describes one bare length first at the origin and then halfway around
the same loop, keeping the drive and the physical cuts in place.

For each sleeve form the [divergence-free polarization basis](../README.md)
between the inner radius $c$ and the outer radius $b$. Every sleeve
has zero total bound charge, including both annular faces. The metal
of radius $a$ carries a separate continuous current through exposed and
covered panels. The projected polarization current vanishes on every
exposed panel. At a sleeve cut its endpoint flux is represented by a
bubble on the covered panel, with the same transverse correction on a
bend as at an open metal rim.

* At $c=a$ the inner trace shares the metal's charge sheet. For $c>a$
  there are three distinct cylindrical sheets. Only the material sheets
  have zero bound charge on the bare panels. Include every metal charge
  and every cut face in the [Green integrals](../../../antsolve/solvers/joint/_coverage_gram.py).
* Starting at each cut, integrate the cap against the side panels in
  **both directions**. The local kernel resolves the shared edge,
  an air layer between the cap and metal and changes in tangent.
  On a loop, the two integrations meet near the opposite ring. The
  [axial integral test](../../../tests/joint/test_cap_side.py) reverses
  the order of integration on a straight cylinder.
* Transfer the transverse dipole and first axial angular moment from
  the sleeve's inner cylinder to the metal by scaling their projected
  coefficients by $c/a$. This preserves $aD_1$ and $aI_1$. The axial
  mean current stays fixed. The Cartesian moment test uses two sleeves
  cut on bends with exposed metal and an air layer.
* Compute the [local radial magnetic reaction](../../../antsolve/solvers/joint/_jacket.py)
  over $c\leq r\leq b$. Average the axial potential drop from $a$ to $r$
  with weight $2r\,dr/(b^2-c^2)$. For the first harmonic divide the
  weighted average of $a/r$ by that of $r/a$. The two coefficients are

$$
\Lambda_0 = \frac{\log(c/a)+\log(b/c)/(1-c^2/b^2)-1/2}{2\pi},
\qquad
\Lambda_1 = \frac{1-3a^2/(c^2+cb+b^2)}{8\pi}.
$$

Use the same coupled elimination for all sleeves and all conductors.
Each jacket has one material. Heat sums over its sleeves, and the
metal current alone does terminal work and heats the conductor.

## Straight comparison with resolved fields

Use the [wide dipole](../axial/README.md) at $L/\lambda_0=0.422578$,
with radii 0.315 and 1.850 mm and a 1 V peak rise over 2 mm of unbroken
metal. Here $\epsilon_r=2.3-j0.01$. The electrical radius of the jacket
is 0.0367. The air layer, when present, is 50 µm thick. The tips and
centre cases remove 4 mm at the indicated end of each arm. The combined
case makes both cuts and leaves the air layer. The short collar retains
only the central 4 mm of loose insulation over the drive.

The [meridian solver](../../field/axial/method.md) resolves the material
and surrounding air independently. [Levels 2 and 3](axial.csv) agree
within 0.501 mΩ on all seven impedances.

Use the [same routed mesh](study.py) for all seven shapes.
Place edges on both sides of the midpoint at 1, 2, 4, 97.6 and 101.6 mm.
Split the drive into $n$ equal panels. Bisect each other interval and
grade with a cubic power toward its outer edges. Use $n$ panels per half
of the long interval and $n/2$ per half of the shorter ones. With
$n=12,24$ there are 132 and 264 panels. Use zero angular order and
integration order 10.

The [routed results](routed.csv) change by at most 3.472 mΩ between
the two meshes. Compare the fine mesh with level 3. Heat is power
deposited in the plastic at the same 1 V peak drive.

| Sleeve | Axial impedance (Ω) | Routed impedance (Ω) | Axial heat (µW) | Routed heat (µW) |
|---|---:|---:|---:|---:|
| Bare | 49.56862 − j107.17998 | 49.56858 − j107.18015 | 0 | 0 |
| Flush | 59.18183 − j0.04939 | 59.18048 − j0.04773 | 58.29460 | 58.29644 |
| Bare tips | 56.05318 − j12.79306 | 56.05182 − j12.79178 | 54.18871 | 54.19039 |
| Bare centre | 59.26203 + j0.43589 | 59.26221 + j0.43760 | 57.72125 | 57.72143 |
| Loose | 57.86026 − j9.87207 | 57.85885 − j9.87053 | 52.88619 | 52.88817 |
| Combined | 55.51513 − j20.98880 | 55.51507 − j20.98816 | 45.42794 | 45.42772 |
| Collar | 48.70091 − j106.39377 | 48.69901 − j106.38999 | 0.29297 | 0.29406 |

Subtract each method's own reference at fixed refinement. The routed
grid stays fixed. The meridian mesh follows each cut. For complex
quantities use the magnitude of the difference divided by the reference
magnitude. Retain the sign of the relative heat error. The field is the
broadside component $F_z$ along $+x$, referred to the midpoint.
The heat and field columns compare the first configuration in each
row at the same applied voltage.

| Change | Routed ΔZ (Ω) | ΔZ error | Heat error | Field error |
|---|---:|---:|---:|---:|
| Flush − bare | +9.61191 + j107.13242 | 0.0021% | +0.0032% | 0.0040% |
| Bare tips − flush | −3.12867 − j12.74405 | 0.0029% | +0.0031% | 0.0035% |
| Bare centre − flush | +0.08173 + j0.48533 | 0.3120% | +0.0003% | 0.0031% |
| Loose − flush | −1.32163 − j9.82280 | 0.0013% | +0.0038% | 0.0038% |
| Combined − flush | −3.66542 − j20.94043 | 0.0077% | −0.0005% | 0.0020% |
| Collar − bare | −0.86957 + j0.79016 | 0.3727% | +0.3742% | 0.0016% |

The short collar has the largest impedance discrepancy, 4.232 mΩ.
Refining the routed mesh changes the collar's impedance by 3.410 mΩ
but changes its shift from bare metal by only 0.068 mΩ. The bare and
collared impedances move together. For the bare centre the shift
moves by 0.014 mΩ, yet differs from the axial prediction by 0.312%.
The paired comparison separates the remaining error from the common
change with refinement.

## Two cuts inside each bend

[Cover only the middle three quarters](bends.py) of two quarter turns
of radius 10 mm, on opposite sides of a straight 10 mm drive. The two
90 mm end sections and the entire drive are bare. Each annulus extends
from 1.1 to 1.5 mm on a wire of radius 1 mm. At 300 MHz compare two
ways of finding the first change at air, with
$\epsilon_r=1+u-j\tau$.

1. Integrate the [bare electric field](../born/README.md) inside the
   prospective sleeves. Integrate $E\cdot E$ for the impedance slope
   with respect to $u$ and $|E|^2$ for the heat slope with respect to
   $\tau$. The two turns are related by a half turn and reversal.
2. Differentiate the complete routed calculation at zero contrast.
   Use the tangent in direction $-j$ and multiply the impedance tangent
   by $j$ to recover the permittivity derivative.

Use $n$ panels per turn before inserting the cuts and $n$ along
each end section. Use two panels over the drive, angular order $m$
and assembly order 8. Integrate the bare field with five Gauss nodes
per half panel, four in log radius and twelve equally spaced angles.
Reducing those counts to three, three and eight changes either
integral by less than 0.0018%.

| $n$ | $m$ | Field $Z_u$ (Ω) | Jacket $Z_u$ (Ω) | Relative error | Field $P_\tau$ (µW) | Jacket $P_\tau$ (µW) | Relative bias |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | −0.18128 + j7.13791 | −0.18124 + j7.13696 | 0.01326% | 12.68158 | 12.67990 | −0.01326% |
| 4 | 1 | −0.18181 + j7.06813 | −0.18179 + j7.06745 | 0.00964% | 12.65276 | 12.65154 | −0.00964% |
| 4 | 2 | −0.18181 + j7.06815 | −0.18179 + j7.06748 | 0.00950% | 12.65278 | 12.65157 | −0.00950% |

The [two methods](bends.csv) share a bare metal solution on each mesh.
Doubling the panel count changes the field estimate of $Z_u$ by
0.987%, much more than the discrepancy between methods on either
mesh. The agreement checks how the sleeves respond to a given metal
field.

At $\epsilon_r=2.3-j0.01$ the finest mesh gives a shift of
$-0.09683+j4.41726$ Ω and 29.854 nW of jacket heat. Increasing $n$
from 2 to 4 moves this shift by 0.833%. Raising $m$ from 1 to 2 then
moves it by 0.00044%. The accepted power equals radiation plus heat
within $10^{-12}$ relative on all three meshes. An independent solution
at finite contrast would still be needed to measure the error on bends.

## Replay

The first two commands check all saved results and test the comparison
using only the standard library. Regeneration uses PyTorch, NumPy and a
C++17 compiler. The finest meridian calculation has a 4 GiB workspace
budget. The routed and bend records use revision `eebc2ed`.

```sh
python -S -m experiments.sleeve.coverage.check
python -S -m unittest experiments.sleeve.coverage.test_check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.sleeve.coverage.study axial "$out/axial.csv"
python -m experiments.sleeve.coverage.study routed "$out/routed.csv"
python -m experiments.sleeve.coverage.bends "$out/bends.csv"
python -S -m experiments.sleeve.coverage.check --folder "$out"
```
