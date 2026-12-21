# Fixed meridian controls

Use the open 203.2 mm PEC dipole and the 2 mm continuous voltage span
from the [insulation study](../../physics/jacket/README.md). The metal
radius is 0.315 mm. The touching jacket extends to radius 1.85 mm. Work
at one peak volt, with air on both sides of the bare sheet.

* Test the [archived crossings](../../physics/jacket/resonance.csv) of
  susceptance through zero. Use the independent spectral result in air
  and the finite-element results for the flush jacket, 2 mm stripped
  around the feed, and 4 mm stripped from each tip. Relative permittivity
  is 2.3. Bracket locally with two frequencies around each recorded value
  of length in wavelengths, interpolate and check the proposed crossing.
  Require each level-two crossing within 0.00005 in length over wavelength,
  conductance within 0.2%, and residual susceptance below 0.05% of
  conductance. These are local checks of known crossings.
* At 0.435 wavelengths, compare the flush complex admittance with the
  [refined meridian calculation](../../physics/jacket/convergence.csv)
  within 0.1%. For a [lossy jacket](../../physics/jacket/power.csv) at
  relative permittivity 2.3 − j0.1, compare accepted power, integrated heat
  and complex admittance derivative within 0.3% each. Check a transparent
  annulus against removing it, to 0.1% in admittance.
* Keep level one as a pilot. Compare levels two and three within half
  the corresponding budgets. Alter rim refinement, polynomial degree and
  absorber reach independently at level two. Compare complex admittance
  and heat to the unperturbed level within 0.05% and 0.15% respectively.
* Differentiate complex admittance and heat along a change in both
  permittivity and loss. Compare forward and reverse PyTorch products with
  Richardson differences to 0.1%, retaining the original discrepancies.
  Report the original-system residual separately from physical errors.

These observations concern the finite jacket and its terminations. The
archived finite-element calculations share a field equation and symmetry
assumptions. The air spectral calculation uses different integral equations.
The physical current source, capped rods and far fields have separate
controls under [gap](../gap/) and [flux](../flux/).
