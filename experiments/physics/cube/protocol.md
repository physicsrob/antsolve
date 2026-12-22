# Bare-field prediction plan

Use the [fixed tube and cube](../../../research/physics/first-experiment.md).
Compute the complex impedance slope $S$ with respect to relative permittivity
at empty space. Compute $T_x$ from the two faces normal to x. Reserve
$T_z$ as a check after choosing the quadrature. Verify by successively
halved centered displacements starting at ±1 mm.

The independent current uses the global, azimuthally uniform
[cylinder solution](../../galerkin/reference.md). Its exterior projection
uses the axial Fourier transform of an outgoing ring. A second evaluation
integrates the dyadic Green function in physical space on the same cylinder.
A projection onto the axis using the same current isolates the error
from the radius of the emitter. Compare Antsolve's exterior field on three
axial meshes with fixed drive span.

Before running I expect the absolute complex differences on the prescribed
cube to have the following scales.

- For fixed cylinder currents, direct spatial and Fourier projections at
  off-metal sample points should agree within $10^{-6}$ relative vector error.
- At 34 mm clearance, two independent cube rules should agree to $10^{-5}$
  relative in each nonzero slope on the same current.
- At that clearance, Antsolve on 84 requested cuts should predict $S$ to
  0.5% and $T_x$ to 1% in magnitude of the complex error relative to the
  cylinder. I expect smaller clearance to degrade slopes faster than bare
  impedance, which is invariant. Test 10 mm, 4 mm and 1 mm clearance.
- Reject a comparison if the combined variation with retained cylinder modes,
  axial spectral tail and cube integration exceeds one quarter of its target.
  Report sensitivity to each refinement separately. Reserve the published
  1 m cube geometry as an optional extrapolation on a different source model.

These checks concern the derivative at *zero* contrast. The unperturbed
antenna is rotationally symmetric at every clearance. No higher angular
currents are needed to predict the first material derivative for this
specific excitation. A finite-contrast result needs the perturbed fields.
