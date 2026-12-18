# What would settle the bend question?

This is a separate numerical study. The historical benchmark, compatibility tests, installed package and default physics stay fixed. We have seen the [sharp-corner checks](../galerkin/README.md), and pilot reduced-wire results on the rounded shapes. Here is the plan before the first mixed surface solve.

**Question.** How much error comes from excluding current variations around the wire, once the physical elbow, excitation, axial mesh and measurement are common? Our prediction is that bends concentrate axial surface current on their **inside**, with stronger variation as the bend radius shrinks. The effect on the feed impedance could be much smaller than the effect on local current. Test whether a single additional angular harmonic captures the terminal effect, rather than assuming that finer axial cuts will do it.

## Controls and physical problems

* Use free space, a perfectly conducting open sheet of circular cross section of radius 1 mm and a 1 V peak distributed electric drive on continuous metal. Reuse the wave and impedance constants of the [straight-cylinder comparison](../galerkin/methods.md). Keep the drive's physical extent fixed in all refinements.
* Check a straight dipole against the independent spectral reference and a curved, uniformly driven **closed ring** against a separate axisymmetric calculation. Check the restricted parallel pair on the previous axisymmetric reference before adding angular freedom.
* For a compact right angle begin with the tips and axes of [bend.nec](../../benchmarks/models/bend.nec). Replace the corner with a tangent quarter circle of centerline radius 10 mm. Move the +z drive to −50 through −25 mm so all of it stays on the straight part. Keep both tips at their original coordinates. Measure broadside along +y and obliquely at θ = 45°, φ = 0°.
* Use the [5 cm feeder](../../compatibility/validation/evidence/doublet.nec) with explicit terminals, a 10 mm upper bend radius and 5 mm lower bend radius. The two 14 m verticals are trimmed back at the tangent points. Drive the remaining straight 40 mm along +y at the base. There is no upper bridge. Keep the original 10 m horizontal reaches to each tip. This shape and drive differ from the original sharp-corner example. We cannot assign an accuracy score to that deck from this calculation.
* On both shapes vary the upper (single for the compact bend) centerline radius over 2, 5, 10 and 20 mm. Reserve **a different feeder spacing and an intermediate radius** as a check after the primary comparison. Do not use a personal model.

## Evidence and stopping criteria

1. Compare the same swept surface restricted to uniform axial current around each ring and with successively higher angular modes. Include a separate calculation using the earlier reduced wire equation and chordal arcs. Changing to that equation changes several assumptions at once.
2. Refine axial panels, angular bandwidth and numerical integration separately. Use at least three axial resolutions. Include a fixed-count move of the cuts. Examine complex impedance and transverse field vectors, independently integrated total power, axial current around a bend and power crossing several boundaries. Check symmetry, scales and a known straight limit. A power balance alone cannot establish accuracy.
3. Measure derivatives of **both** components of impedance by moving the two tips outward together, with the same number and ordering of panels. Halve the difference step. Use ±0.25 and ±0.125 mm per tip on the bend and ±10 and ±5 mm per arm on the doublet. Keep everything at the drive and elbows fixed.
4. Report absolute changes near zeros. Call an angular shift resolved only if its change on axial and integration refinement is materially smaller than the shift. Use the [research log](../../compatibility/validation/log.md) screen of a quarter of the improvement as a guide. Track the uncertainty in the **absolute answer** separately. If those checks disagree, keep the result open. No calibration to the old impedance or numerical tuning on the reserved geometry.
5. Document limitations. An idealized open conducting tube cannot verify a soldered junction, a real voltage source, ground or arbitrary branches. The study can select future validation targets. It has no bearing on the NEC-2 compatibility score.

## Before running the reserved case

The primary results suggest that the first angular harmonic captures nearly all the port change on the 50 mm feeder. The current ratio at the upper bend is more sensitive to angular order. Use a **75 mm** spacing and **7.5 mm** upper radius together on the reserved doublet. Keep the bottom radius at 5 mm and use the same construction for the drive (now 65 mm wide).

At levels 3 and 4 predict that the extra impedance change from order 1 to 2 will be **under 5%** of the change from the uniform surface to order 2. At fixed resolution, compare the complex pattern in the same way. Expect an order-2 inside/outside current ratio between 1.70 and 2.35. Check the order-2 versus order-3 difference at levels 1 and 2. Apply the quarter-change screen to the *shift* between models and state the remaining uncertainty in absolute impedance separately. These are checks on a new combination of dimensions in this family. The endpoints and other assumptions are shared.
