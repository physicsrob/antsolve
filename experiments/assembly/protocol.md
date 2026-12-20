# What counts as agreement?

The [conductor protocol](wirecheck/protocol.md) fixes the two circular
pair tests, the feeder ring convention and the support decision. The
[dielectric protocol](volume/protocol.md) fixes the nominal faceted and
reserved round dipole tests. Both protocols precede the predictions.
The [multiport protocol](ports/protocol.md) distinguishes all-drive
power conservation from agreement on individual columns. They all
apply to peak phasors under $e^{+j\omega t}$.

The following choices specify how to perform the remaining checks.

* Use the last axial, angular and integration changes separately. A failed
  refinement stays in the record even if a later comparison passes.
  Each comparison needs a candidate change and an independent change
  below half the tolerance. Power mismatch stays below 0.1% of accepted
  power. A refinement change is evidence of convergence, not a rigorous
  error bound.
* For the finite **copper pair**, use 58 MS/m. Check each conductor's
  heating at fixed peak voltage (1% with a 1 nW scale floor) and its
  derivative per metre of axis separation (3% with a 1 µW/m scale floor).
  Use 1% for current, 3% for slopes, 2% for the complex field and 1% for
  work and radiation, using the [same floors](wirecheck/protocol.md#fixed-scales-and-decisions)
  as the perfect pair. These are candidate refinement tests. Independent
  power integration checks the solved currents. Independent diffusion
  [checks the local loss law](loss/README.md) with separate assumptions.
  Neither establishes the accuracy of the open rim or the actual wall.
* The preliminary symmetric support trial suggested a very small effect.
  Use 25 gaps spaced equally in log distance from 2 m down to 50 mm at
  the survey resolution. Keep the planned 5% threshold. If no sampled
  interval brackets that change, make independent predictions at 50 mm
  and 52.5 mm with a slope at 50 mm. State only what the sampled range
  shows. Use the same procedure for copper and compare against its own
  unsupported antenna. For copper report losses in each conductor at
  1 W accepted. Treat the copper result as a local surface-impedance
  estimate. Check numerical changes in heat separately for each metal
  with a 1% budget and 1 nW floor at fixed 1 V.
* The 12-angle probes approach straight sections from free space. Compare
  two extrapolations of tangential field to the exterior face of a PEC
  conductor. These are local diagnostics. They cannot bound the surface
  residual everywhere, especially at the voltage span and open rims.
* An additional mixed drive on the public pair is an internal consistency
  test. In the reserved pair the same physical excitation has an independent
  prediction. Keep the candidate records committed before unsealing that
  file. The reserved block case uses the same procedure.

## Follow-up after the two-block exchange

Keep the original blind comparison unchanged. On the final eight-division
offset model reverse both the object and material lists, tracking heat by
physical location. Compare full impedance, each complex polarization,
accepted power, radiation and each heat with the original order at
$10^{-8}$ relative tolerance. On that same reversed solution, compare
inward flux at orders 24 and 32 with each heat. Use the prior 1% heat
limit, 1 µW floor and 0.5% limit for the integration change. This checks
the actual refined example after a large quadrature error on the earlier
six-division model.
