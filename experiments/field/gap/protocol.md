# Work at two different kinds of terminals

Keep the [existing direct current reference](../../assembly/feed/README.md)
and the [meridian finite elements](../../physics/feed/README.md) as
controls. Only the surface calculation provides an independent
formulation of scattering at the end disks. The old and new meridian
calculations share the magnetic-field equation.

Use 500 mm end to end, 1 mm rod radius, a 2 mm gap at the center and
285 MHz. Drive 0.25, 0.50 and 0.75 mm current radii and the entire
1 mm face. For the last case extrapolate the reference from 0.75 mm
by integrating the [analytic radius derivative](../../assembly/feed/method.md#differentiating-the-source-radius).
The air and loaded runs share the same stations at the collar boundaries.
The lossy collar covers radii 1.05 to 1.5 mm and heights −2 to 2 mm
with relative permittivity $2-j0.1$. Also remove the collar stations
entirely for the bare 0.5 mm source.

On the open tube use the historical 299.792458 MHz comparison with a
500/21 mm voltage span through continuous metal. Compare with the
open control alone. The capped span and the two rods impose different
boundary conditions.

## Numerical criteria

Compare the complex values at fixed geometry using the magnitude of the
difference divided by the magnitude of the reference. Use the following
limits for the refined calculations, retain each result and compare
the last refinement with half the external comparison budget.

| Quantity | Limit |
| --- | ---: |
| Impedance in each case, including the open tube | 1% |
| Loaded minus bare admittance at each radius | 1% |
| Change of that complex difference between 0.25 and 0.75 mm | 3% |
| Heat at 1 V peak with a 0.50 mm source | 1% |
| Work recovered with separate Gauss integration | 1e−8 |
| Gap-averaged flux profile inside the driven cylinder | 1e−4 |
| Source impedance recovered by integrating on the rim | 0.001 Ω |
| Material derivative of admittance at air and finite contrast | 1% |
| Current, magnetic flux variable and heat derivatives vs finite changes | 1% |
| Reverse vs forward directional derivative of the same scalar | 1e−7 |

For a 0.50 mm source change the real relative permittivity and positive
loss in direction $(0.6,0.8)$, giving $d\epsilon_r=0.6-j0.8$.
At finite contrast use a centered step of 0.005. At air use a one-sided
second-order formula with steps 0.005 and 0.010 to stay passive.
Compare the terminal current, $Q=2\pi r H_\phi$ at the outer upper
corner of the collar and total heat. Hold the geometric stations fixed
including at air contrast. The reverse test combines the five real
outputs with weights $(1,2,-1,0.25,10)$.
