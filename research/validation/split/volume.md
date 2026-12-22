# Two materials at finite contrast

The [measured loop](README.md) tests a physical fixture. The volume
integral for the change due to a small perturbation around air tests
the two material inputs separately. Neither isolates the field at a
boundary between materials with very different permittivities.

## Geometry and quantities set before calculation

Use a 60 mm cube centered on the origin. Divide it through the center
at x = 0, with relative permittivity $2.1-j0.02$ on the negative side
and $10-j0.2$ on the positive side. The real parts follow the measured
loop specimen. The size and small losses are chosen for this numerical
test of scattering and heat, without the conductor or feed.

At 1 GHz illuminate the cube along +z with a 1 V/m peak plane wave
polarized along x, then y. In the first case the incident electric
field is normal to the internal face. In the second, it is tangential.
Use the solver's wave speed and impedance for both calculations.
Compute the following separately for each polarization.

* Extinction from the work done by the incident wave, checked against
  the complex field in the forward direction.
* Scattering integrated over the whole sphere, with a quadrature check.
* Absorption from the volume integral of the actual material loss,
  compared with extinction minus scattering in the surface formulation.
* Complex vector fields in the six Cartesian and eight diagonal
  directions. Compute the norm of the difference over all 42 complex
  components, divided by the norm of the reference. Avoid divisions by
  a null in any one direction.

Use the existing [volume integral equation](../../../experiments/physics/volume/method.md)
on a **single** grid of 8, 12 and 16 cubical cells on each side. Assign
the two susceptibilities cell by cell. All field interactions across
the interface then use the same volume Green tensor as those inside a
single material. No triangle mesh or junction currents enter this
solution. Compare with 2, 4 and 6 divisions along each outer side in
the [surface solver](../../../necneo/solvers/joint/composite.py).
Use angular orders 8 and 12. Keep the full complex field and powers
from every resolution.

The first comparison asks whether the difference of the two paths
decreases with joint refinement. Report the last change of **each**
path beside the remaining difference. Investigate any discrepancy
above 2% or any channel where the discrepancy exceeds twice the sum
of both last changes. Agreement is independent numerical evidence
for this geometry. It cannot establish experimental accuracy.
