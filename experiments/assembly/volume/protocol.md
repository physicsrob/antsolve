# Can two detached dielectric blocks be modeled independently?

Use the [500 mm dipole with reflector](../../../research/physics/first-experiment.md#fix-the-experiment)
at 299.792458 MHz. The tube is open, radius 1 mm, centered on the origin
along $z$. Use 1 V peak impressed uniformly along $+z$ over the central
$500/21$ mm of uninterrupted metal. Measure current as the average over
that same span. Use an $e^{j\omega t}$ convention, $\eta=376.73$ Ω,
$k=6.283185308 f_{\rm MHz}/299.8$ per metre and a centered 500 mm square
perfectly conducting sheet at $x=-150$ mm. No ground or metal loss.

Both blocks are axis-aligned, homogeneous, nonmagnetic cubes of side
80 mm. They are separated by 20 mm in $z$. Each 51 mm half-width flux
box encloses just its own cube.

| Placement | A center (mm), $\epsilon_r=2-0.2j$ | B center (mm), $\epsilon_r=3-0.1j$ |
| --- | --- | --- |
| Nominal, faceted tube | (−75, 25, 155) | (−75, 25, 55) |
| Reserved, circular tube | (−75, 25, 155) | (−65, −15, 55) |

Use the [previous unrestricted faceted metal](../../joint/reference/README.md#mesh-checks)
for the nominal reference. Use 52 axial intervals, 12 sides, a graded
20 × 20 plate and triangle integration order 12. Allow changing metal
resolution independently for each calculation. Use a smooth circular
wire reference with an independently assembled plate in the second case.
Keep the reserved predictions private until both groups have committed
theirs. Keep the initial predictions even if further refinement is needed.

## Observations

Solve the bare metal (0), A alone, B alone and both (AB). Keep the metal
and physical drive identical throughout each comparison. At both
placements record $Z$ and the two complex components of
$F=\lim_{r\to\infty}r e^{jkr}E$ using the global origin and
[the earlier direction and polarizations](../../physics/joint/receive-protocol.md).
At AB, compute feed work, coherent total radiation and separate heats.
Use volume loss integrals for the reference.

The nominal interaction and the extra impedance of adding B are
$$
Z_{\rm int}=Z_{AB}-Z_A-Z_B+Z_0,\qquad Z_{B|A}=Z_{AB}-Z_A .
$$

Disable only direct A-to-B and B-to-A propagation in a diagnostic
calculation. Keep each body's internal response and both feedback paths
through the metal. Compare the complex change $Z_{AB}-Z_{\rm omit}$ with
the changes on independent refinement. Require both that signal and
$Z_{\rm int}$ to exceed five times their respective largest reference
refinement change before claiming the test discriminates the models.
Do not require power balance in the deliberately incomplete calculation.

Differentiate the full AB result with respect to a **common** translation
of both blocks along positive $x$, in metres. Also differentiate it with
respect to each real relative permittivity, holding the other block and
both imaginary parts fixed. For separate motion, move B in $+x$ while
holding A fixed, integrating the interaction on its translated grid.
Check by centered perturbations on small meshes. Subtract this slope
from the common slope to recover A's motion.

## Comparison rules fixed before either prediction

For fields, compare both complex components as one Euclidean vector.
For impedance, compare complex differences by magnitude. Use the
larger of the fine volume norm and the floor in each row as scale.
For both formulations, compare each final mesh or quadrature change
against **half** the indicated discrepancy limit. A larger change leaves
the corresponding result unresolved. For the nominal test include the
three additional rows at the bottom. Retain those rows as diagnostics
in the reserved case. Use these criteria before examining candidate data.

| Observable | Limit | Minimum scale |
| --- | ---: | ---: |
| $Z_{AB}-Z_0$ | 1% | 0.01 Ω |
| $F_{AB}-F_0$ | 2% | 10 µV |
| Common $x$ and separate B $x$ slopes of $Z_{AB}$ | 3% | 0.1 Ω/m |
| Common $x$ and separate B $x$ slopes of $F_{AB}$ | 3% | 0.001 V/m |
| Individual material slopes of $Z_{AB}$ | 3% | 0.01 Ω per unit |
| Individual material slopes of $F_{AB}$ | 3% | 10 µV per unit |
| Heat of each block | 1% | 1 µW |
| $Z_B-Z_0$ | 1% | 0.01 Ω |
| $Z_{B\|A}$ | 1% | 0.01 Ω |
| $Z_{\rm int}$ | 1% | 0.01 Ω |

Require the discrepancy between accepted work and radiated plus absorbed
power to stay below 0.1% of accepted work for the physical calculation.
These are numerical thresholds for these separated models. Neither the
source geometry nor the physical permittivities have experimental
verification in this comparison.
