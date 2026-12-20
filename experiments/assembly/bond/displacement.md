# Resolving displacement current near the metal joint

**The original 53% change is mainly a local mesh effect.** At this
cut through the tube, about 35.7 mA flows on metal. Only **4.21 µA**
of displacement current crosses the aperture on the locally refined
mesh, about 145 parts per million of the 29.1 mA input current. A
small error in the current on the metal can exceed that entire signal.

## Which current changed?

The [original comparison](README.md#check-the-fields-across-a-cut)
changed the axial resolution on a three-ring roof. This follow-up
uses the same receiving dipole, ideal 1 V peak drive and observation
plane, 2.652 mm above the roof. Concentric octagons bound the tube
at 0.8 mm and the observation aperture at 2.4 mm circumradius.

For a common plane and positive normal along the rod, the two estimates
of displacement current are

$$
D_E=\frac{jk}{\eta}\int_A E_z\,dA,\qquad
D_H=\oint_{\partial A}\mathbf H\cdot d\ell-I_{\rm metal}.
$$

Five Gauss points per variable integrate each electric field sector,
with separate radial intervals inside and outside the tube. The nodes
cluster at the metal wall. Nine Gauss points per edge integrate magnetic
circulation. To find $I_{\rm metal}$ on a cut between mesh vertices,
intersect each triangle with the plane and integrate its linear current
across the resulting segment. The integrated divergence below the cut
provides another check. A triangle sliced at fraction $t$ of its height
from the lone vertex contributes $t^2$ of its area on that side.

Doubling from two to four axial intervals still moves the displacement
current by **51.0%** on the 24-ring roof.
That is 5.22 µA, or 0.018% of the terminal current. Increasing roof
resolution alone leaves the effect in place. The two estimates of
displacement agree to 0.13% or better over this sequence. The direct
electric field integral shows the same large shift even though it
never subtracts the two currents.

| Bottom intervals | Electric flux $D_E$ (µA) | Circulation minus metal $D_H$ (µA) | Change in $D_E$ |
| ---: | ---: | ---: | ---: |
| 2 | −8.649 − j5.449 | −8.639 − j5.448 | |
| 4 | −3.484 − j4.716 | −3.477 − j4.714 | 51.03% |
| 8 | −1.059 − j4.370 | −1.054 − j4.370 | 41.78% |
| 16 | −0.229 − j4.252 | −0.226 − j4.252 | 18.64% |
| 32 | +0.022 − j4.216 | +0.023 − j4.216 | 5.95% |

The dominant change comes from the current on the metal. Doubling from
16 to 32 intervals changes magnetic circulation by 0.009 µA and the metal
current by 0.246 µA. Both are about 35.7 mA. Their difference is
roughly 4.2 µA. The terminal power check has little sensitivity to a
change on this scale.

The integrated metal current $I(z)$ is continuous at a ring. Its
slope can jump because each triangle carries a constant surface
divergence. By charge continuity $dI/dz=-j\omega\lambda$, with
$\lambda$ the charge per metre integrated around the tube.
Between 2 and 32 intervals the jump in current slope at the observation
plane falls from 0.0297 to 0.00460 A/m. Over the same sequence, the
magnitude of displacement through just the hollow interior of the
tube falls from 3.10 to 0.047 µA.

## What the refinement tests

In the bottom 7.5 mm of both the rod and its PEC image, vertices
follow $z=7.5u^{3/2}$ mm measured from the seam, with $u$ uniformly
spaced between 0 and 1. The fixed cut is at $u=1/2$. Hold the
receiving dipole, tube diameter and octagonal approximation fixed.

Refine just the four intervals spanning $7/16\leq u\leq 9/16$ on
the 32-interval grid. The axial length of this region is 0.994 mm.
Bisecting these four intervals once changed displacement by 1.61%.
A second bisection gave **0.425%** by electric flux and **0.435%**
by subtraction. The 44 intervals are 28 original intervals outside
the strip plus 16 within it.

| Bottom mesh | Electric flux (µA) | Circulation minus metal (µA) |
| --- | ---: | ---: |
| 32 intervals | +0.0215 − j4.2164 | +0.0227 − j4.2162 |
| 36, first bisection | +0.0888 − j4.2068 | +0.0895 − j4.2067 |
| 44, second bisection | +0.1065 − j4.2042 | +0.1076 − j4.2041 |

The jump in current slope at the cut fell to 0.00126 A/m. During
the last bisection the circulation changed by less than 0.0001 µA.
Almost the whole 0.018 µA change by subtraction came from the metal
current. That change is only 0.62 parts per million of the terminal
current.

On this mesh, raising the electric field integration from five to
seven points per variable changed the result by 0.025%. The higher
order result, **0.1076 − j4.2041 µA**, agrees with the estimate from
magnetic circulation and current on the metal to about 0.0011%.

## Could the answer depend on where the mesh lines fall?

Shift the interior rows in the 0.994 mm strip by **half a local step**
in $u$. This puts the same physical cut within a panel and removes
the current-slope jump at that location. The change in displacement
is 0.256%. The other controls leave the locally refined strip fixed.

| Comparison | Change by electric flux | Change by subtraction |
| --- | ---: | ---: |
| 12 to 24 roof rings | 0.431% | 0.431% |
| Shift 15 internal rows | 0.256% | 0.233% |
| Double the 28 intervals outside the strip | 0.065% | 0.065% |

These checks passed the 1% limit for the complex displacement. The
real part alone still moved by about 0.018 µA in the last local
bisection, substantial beside its final value of 0.107 µA. These are
observed mesh changes with fixed octagonal tubes, distant panels and
idealized drive. They give no bound for peak electric field on the
metal or for a physical connector.

## Cross-check the calculation

The [sector solve](sector.py) uses [the earlier matrix](../../physics/bond/model.py)
to exploit reflection symmetry about the vertical plane containing
the rods and the PEC image below the ground plane. Expand its edge
fluxes back onto all physical and image triangles before sampling the
installed electric and magnetic fields. On locally refined meshes
the area integral doubles the contribution from one half of the
aperture by reflection symmetry. The nine-point line integral traverses
the full contour. A separate calculation uses
the [original full operator](model.py) at 24 roof rings and two axial
intervals. The two values of displacement inferred from circulation
and metal current differ by less than one part in a billion. Both
implementations share integration techniques. The
[replay](displacement_check.py) checks this comparison,
the original reciprocity, current continuity and three-port power tests
and the [additional displacement criteria](protocol.md#follow-up-on-displacement-current).

## Reproduce

The first command checks the [recorded observations](displacement.jsonl)
using the standard library. The other commands require the
[dependencies of the original study](README.md#scope-and-reproduction).
Operators are cached in the checkout under the same scratch directory.

~~~sh
python -m experiments.assembly.bond.displacement_check
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.assembly.bond.displacement --intervals 2 4 8 16 32
python -m experiments.assembly.bond.displacement --intervals 32 --focus 2 4
python -m experiments.assembly.bond.displacement --rings 12 --intervals 32 --focus 4
python -m experiments.assembly.bond.displacement --intervals 32 --focus 4 --shift
python -m experiments.assembly.bond.displacement --intervals 64 --focus 2
python -m experiments.assembly.bond.displacement_check .build/bond
~~~
