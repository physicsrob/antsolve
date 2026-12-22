# Independent review of the physical wire API

**Follow-up in dev8.** The corrected physical wire interface now ships as [`antsolve.design`](../../docs/design.md). The example constructors, geometry searches and [mesh study](../meshing/README.md) stay in the checkout. The review below records the earlier state.

I reviewed `9af5531beefc03f13557c06aa164237f1d1ca6f7` on `research/design-review`, after the [training traces](evidence/training.csv) were frozen. The observations below describe that revision, before follow-up fixes. All 17 tests in `test_design_physical`, `test_design_search` and `test_architecture` passed. I also ran the probes below on CPU with one numerical thread.

**Keep this experiment separate from the installed API.** Named conductors, explicit shared points, one voltage rise, a reusable mesh and a bound solution suffice for the [station question](../../docs/architecture-review.md#design-brief-for-a-native-python-api). Keep the shack as the impedance reference. Give frequency, azimuth and elevation with linear accepted-power gain. A tuner match needs its operating limits. No balance constraint belongs on the two feeder currents.

## What I could break

| Probe | Observed result and recommendation |
| --- | --- |
| Change the sweep | Over `Soil(13, .005)`, the routed doublet gave 316.80 − j1125.44 Ω at 7.1 MHz alone and 406.35 − j1176.12 Ω at the same frequency with 14.2 and 28.4 MHz added. The default mesh follows the highest frequency. Save the sweep mesh and reuse it for spot checks and derivatives. |
| Translate a parallel run | At a 0.1 m limit, x intervals [0, 0.3] and [0.1, 0.4] at y = 0 and 0.2 m received three and four cuts through roundoff. Stabilize integer boundaries. Specify identical counts where alignment matters. |
| Reuse results | On the 299.792458 MHz dipole, `dataclasses.replace(s, voltage_v=2)` doubled impedance and halved gain by retaining the 1 V currents. Replacing the final route of a one-cut-per-arm mesh with its first route excited a duplicate lower arm. Guard solution construction and require unique wire routes followed by exactly one active route. |
| Check physical clearance | Two 1 mm radius branches from the origin to (0.5, 0, 0) and (0.25, 0.001, 0) passed despite the shorter branch lying inside the other's contact region. Horizontal wires of the same radius at height 0.2 mm passed over soil. Check buried tips at acute joints and wire surfaces against the plane. |
| Include the horizon | At 7.1 MHz, azimuth 60°, elevation 0°, the doublet over `Soil(1, 0)` returned NaN in both polarizations and gain. Catch undefined projections before a peak search. Use free space for vacuum. |

Rebuild the layout at **every** optimizer evaluation. After changing a length tensor from 0.50 to 0.47 m, reusing the original dipole points retained 84.82 + j48.01 Ω. Rebuilding on the same cuts gave 70.22 − j8.30 Ω. Mesh incidence also identifies terminals relative to ordered points. Reversing both a loop route and its drive preserves that incidence while reversing field phase. Keep orientation explicit in the layout.

## Checks worth retaining

* On the [14 m free-space pair](../../compatibility/validation/mesh/design.md#checks-with-todays-kernel) with 15 cuts per feeder, the midpoint current sum was below 10⁻¹⁶ A when centered and −60.27 − j131.32 µA at +3 m offset. The −3 m result reversed sign. Keep this as a diagnostic.
* On the routed doublet with 1 m cuts and three drive parts, a 3-frequency × 3-elevation × 513-azimuth field grid agreed with independent scalar-frequency solves within 10⁻¹⁵ V. Scaling the drive by −3 + 4j scaled both complex fields accordingly and multiplied accepted power by 25. A translation of (1.5, −0.5, 0) m gave the expected phase $\exp(+jk\hat{r}\cdot d)$ within 3 × 10⁻¹⁰ V in either component.
* At 9.8 m arms, guide x = 2.95 m and 63° azimuth, 14° elevation, I summed the real part of $r(E_\theta+jE_\phi)$ across those frequencies. On that fixed mesh the arm and guide derivatives agreed with 0.1 mm central differences within 0.001% relative. This checks a local slope only.
* Two parallel 0.5 m wires of radius 1 mm, axes 3 mm apart, gave **−9.612 mW** at 300 MHz. Place a 1 V drive from x = 0.22 to 0.28 m, with seven cuts on each side. Changing only the passive wire from nine cuts to fifteen gave **+1.083 mW**. Signed power and fields remained available. Gain correctly rejected negative power.

Keep the physical compiler thin. Build the existing wire plan directly for optimization. Leave decks, networks, restarts and historical output with the interpreter. Before migration, retain drive support, environment, cuts and numerical conventions with each result. Keep search policy and diagnostics outside the solver. This review proposes no UI, new physics, automatic refinement or claim of physical accuracy.

## Integration follow-up

The following changes were made on `main` after the independent review.

* The [mesh tests](../../tests/test_design_mesh.py) exercise translated pairs, invalid manual route records and clearance of cylindrical wires and drives above ground. Values within four floating-point spacings of a positive integer cut count use that integer. Specify identical counts directly where matching is required.
* [Physical checks](../../tests/test_design_physical.py) catch the buried tip and reject vacuum soil with guidance to use `ground=None`. The [result checks](../../tests/test_design_solver.py) cover nonfinite projections, the signed-power control, mirrored common mode, changing input tensors and attempts to replace public result properties independently.
* Sweeps still use their own highest frequency when no mesh or length is supplied. Reusing the sweep mesh recovers the same spot result. The [station example](README.md#what-will-the-tuner-see) states the initial length explicitly. Physical orientation and reconstruction at each evaluation remain the caller's responsibility.
