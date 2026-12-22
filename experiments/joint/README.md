# Place a dielectric block with one coupled field solution

**Move the block 6.55 mm toward the dipole.** For a target of +4.50 Ω of
added reactance, an independent volume calculation at that position gives
**+4.478 Ω**. The [search](../../examples/place_block.py) used the
gradient of the feed impedance, starting at the original position. It
took three moves. The volume calculation received the resulting position
and never adjusted it.

[Use the installed backend](../../docs/dielectrics.md) ·
[Original plan](protocol.md) · [Numerical limits](reference/protocol.md) ·
[Reproduce the calculations](surface/README.md#reproduce-in-a-fresh-directory)

This report gives the original blind comparison. A later
[rigid rotation test](rotation/README.md) found a dependence on which
edge the integration rule chose on symmetric triangles. The corrected
search moved the block another 0.000125 mm. The independent result
still rounds to +4.478 Ω.

![Side view of the antenna and the three steps in the gradient search](../../docs/figures/place_block.svg)

## What changed inside Antsolve

A conducting dipole, an open reflector and a dielectric block all
illuminate one another. A current on the back of the wire can differ
from a current on the side facing the block. [Antsolve](../../antsolve/solvers/api.py)
can now solve for those currents together on explicit triangular meshes.
This is an opt-in reference for small problems in air. Existing wire
designs and decks continue through their original solvers.

The [surface formulation](../../research/physics/joint.md#one-electromagnetic-problem)
places electric edge currents on the conducting tube and sheet. It places
both electric and magnetic equivalent currents on the dielectric boundary.
The [assembled matrix](../../antsolve/solvers/joint/_system.py) includes
all three pairs. PyTorch differentiates the solve and the observations,
using [operator derivatives](../../antsolve/solvers/joint/gradients.py)
for translation and permittivity. The [volume check](reference/README.md)
instead solves for electric fields throughout 13,824 cells inside the block
and computes heat from material loss there. It uses separate code for
metal assembly, coupling and sensitivities.

Both models apply a uniform voltage rise across a fixed span of continuous
metal. They share a conductor equation, some integration techniques and
an idealized feed. The comparison tests the dielectric representation and
its interaction with the metal. It cannot establish the accuracy of this
source model for a physical connector.

## Hold the chosen position fixed

In the [fixture](../../research/physics/first-experiment.md#fix-the-experiment)
a 500 mm dipole is 150 mm in front of a 500 mm square plate. The block
is an 80 mm cube with relative permittivity 2. All bodies remain separated.
Measure the impedance change against the **same metal without the solid**
in each calculation. The target band is 4.45–4.55 Ω.

| Calculation | Added reactance | Difference from target |
| --- | ---: | ---: |
| [Search, 1,600 coefficients](surface/design.csv) | 4.500009 Ω | +0.000009 Ω |
| [Finer surfaces, 3,892 coefficients](surface/design-fine.csv) | 4.486435 Ω | −0.013565 Ω |
| [Independent volume calculation](reference/design-fine.csv) | 4.477696 Ω | −0.022304 Ω |

The largest change among the independent metal, sampling and volume
refinements was **0.003235 Ω**, below the 0.02 Ω limit. The last digits
of the optimizer output describe the discrete search. The disagreement
between the models is much larger.

## Predict a second position before comparing results

Use relative permittivity $2-0.2j$ with a 1 V peak drive. The
[reserved case](reference/protocol.md) moves the block to the other arm
of the dipole and to the opposite side of the central plane in y.
The predicted heat changes by less than 2%. Yet the change in the
horizontal field component shifts from $3.54+j1.45$ mV to
$-6.33-j0.27$ mV. Checking the complex field catches changes that a
power total would hide.

**All 14 comparisons passed on the first reveal.** Differences below
use the magnitude of the complex change or the Euclidean norm of both
complex polarizations. Each denominator uses the fine volume solution
with a preselected floor. The largest individual mesh or integration
step in either method must also be less than half the corresponding
limit. The last column takes the maximum over both methods and positions.

| Quantity | Nominal difference | Reserved difference | Limit | Largest refinement |
| --- | ---: | ---: | ---: | ---: |
| Added impedance | 0.137% | 0.084% | 1% | 0.188% |
| Change in radiated field | 0.136% | 0.093% | 2% | 0.315% |
| Impedance slope with position | 0.404% | 0.127% | 3% | 0.669% |
| Field slope with position | 0.478% | 0.148% | 3% | 0.795% |
| Impedance slope with permittivity | 0.039% | 0.140% | 3% | 0.368% |
| Field slope with permittivity | 0.104% | 0.272% | 3% | 0.488% |
| Heat | 0.046% | 0.069% | 1% | 0.412% |

The [surface records](surface/README.md) and [volume records](reference/README.md)
retain both field components, air values, powers and derivatives. The
[comparison](surface/comparison.csv) identifies the largest refinement
in each method. Position means positive x at fixed material. The material
derivative changes the real part of relative permittivity at fixed loss.

The reference committed its lossy predictions at `75dea59`.
The search committed the position at `575ef49` and the volume check
recorded its design result at `87c6f91`. The surface predictions were
committed at `9766085` and the additional axial control at `9115606`.
The two branches first met with both sets of numerical results at
`d12a39e`. The earlier [feasibility study](../physics/joint/README.md)
made the nominal geometry familiar. The reserved placement tested a
fresh prediction.

## Where does the power go?

| 1 V peak, primary surface mesh | Nominal | Reserved |
| --- | ---: | ---: |
| Port work | 1.910446 mW | 1.912718 mW |
| Radiation after interference | 1.882222 mW | 1.884061 mW |
| Heat from extinction less scattering | 28.22427 µW | 28.65686 µW |
| Inward Poynting flux on a separate box | 28.22434 µW | 28.65684 µW |
| Loss integrated inside the volume cells | 28.21138 µW | 28.67670 µW |

The power discrepancy was below the 0.1% limit on every mesh. Reversing
transmission for two plane waves gave the same complex responses to
within $1.2\times10^{-13}$ relative on the primary mesh.

The first two estimates of heat share currents. A [lossless control](power/README.md)
produced 10.885 nW of apparent heating even when work and inward flux
agreed. The fictitious interior field leaked energy outside its intended
boundary on that mesh. Retain this residual and compare the lossy case
with an independent volume calculation.

## Which mistakes would the other tests catch?

| Check | What it showed |
| --- | --- |
| [Mesh](mesh/README.md) and [tube feed](tube/README.md) | A separate intersection test agreed on 8,192 triangle pairs. The drive recovers a prescribed axial current even with substantial circulating current. The isolated 12-sided tube was within 0.33% of the circular impedance. |
| [Rotation and translation](rotation/README.md) | Moving a dipole, two reflectors and a sphere together exposed an orientation error in heat and its contribution to a gradient. The corrected quadrature keeps equivalent edge choices equally weighted. |
| [Singular integrals](integrals/README.md) and [separated surfaces](coupling/README.md) | The shared-edge test agreed with independent integration to 0.74 ppm for an electric entry and 0.40 ppm for a curl entry. Separate field integrals test both directions of coupling. |
| [Radiation and reception](fields/README.md) | Extrapolated exterior E and H agreed with the outgoing field to within $6.5\times10^{-11}$ relative. Reversing one magnetic sign gave a 150% discrepancy. |
| [Conducting disk](metal/README.md) | Scattering and its finite-difference radius slope differed from the disk series by 0.90% and 0.93%. A coarser disk missed scattering by 7.7% despite balancing power. |
| [Tilted dipole and reflector](offset/README.md) | Impedance, both field components and their translation slopes met the four targets against a circular tube and rectangular sheet. Removing the extra reflector rim cuts missed the impedance target. |
| [Public Gray-Hoverman](metal/hoverman.md) | With the earlier line-current model and the installed sheet operator, radiation was 100.015% of accepted power. The complex field change fell from 6.68% to 0.68% on refinement. This hybrid experiment uses the original public wire geometry. |
| [Dielectric sphere](solid/README.md) | On the volume-matched 320-triangle sphere, the largest nonzero self-reaction and distance-derivative discrepancies from Mie theory were 0.192% and 0.413%. Putting all vertices on the sphere changed its volume and spoiled that accuracy. |
| [Air limit](air/README.md) | Turning off direct reflector–block coupling raised the errors in material response and its position slope from 0.088% and 0.274% to 96.67% and 62.80%. Both original spread tests passed. Material spread was 0.291% on a limit of 0.300%. |

## A limit that matters to optimization

**Keep the unrestricted currents as the reference.** For two 2 mm
diameter wires separated by 0.2 mm of air, [retaining three angular
harmonics](wire_modes/README.md) on the same 12-sided conductors changed
admittance by 0.90% but its spacing slope by 5.48%. Even the unrestricted
polygon missed the smooth cylinder slope by 29.08%. A [separate static
test](wire_modes/method.md) isolates a substantial contour effect.
Resolving the current around a polygon cannot make the polygon round.

The practical next test is a curved tube on this narrow-gap pair.
Vary the contour representation, angular current order and axial
resolution independently and keep the spacing derivative as a primary
observable. A power check alone cannot certify that derivative.
The [published one-metre dipole with a cube](../physics/figure6/README.md)
also has an unresolved resistance discrepancy near resonance. Neither
that discrepancy nor ground, welded joints, multiple solids or automatic
mesh selection is settled by the placement result.

## Recheck without repeating the large solves

~~~sh
make check-joint-evidence
make test-joint
~~~

The first command uses the [standard-library audit](check.py) and saved
numbers. The second runs live kernel, solver, gradient and regression tests
with the [installed dependencies](../../docs/dielectrics.md). To rebuild
and check the installed wheel in isolation, follow the
[release instructions](../../docs/release.md#verify-a-build). The
[full execution commands](surface/README.md#reproduce-in-a-fresh-directory)
keep the independent calculations in separate directories.
