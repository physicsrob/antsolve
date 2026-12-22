# An implementation check for a dipole and an open reflector

This repeats the [original oblique-wire experiment](../../physics/offset/protocol.md)
in Antsolve using triangular surfaces on **both** objects. The two earlier
predictions are public. The circular tube and rectangular sheet give
the [reference](../../physics/offset_tube/results.csv). The original line
calculation supplies the [grid for the plate](../../physics/offset_line/mesh.py).
The tube has a distinct unknown on each interior edge.

Keep the original relative limits, two-component complex norms, physical
drive and phase origin. Use the same peak voltage for every calculation.
Increasing the 35 mm distance translates the plate along $-x$.
Compute the derivative with forward-mode automatic differentiation
through the entire solve and through the radiated field. Retain two
centered checks of the slope at ±0.2 and ±0.1 mm. Integrate radiated
power separately and require its difference from input below 0.1%.

Begin with 12 polygon sides, 78 axial intervals (36, 6, 36) and the
default 990-triangle plate. Use self quadrature order 10 and mutual
degree 5. Check the wire by changing one setting at a time to eight
sides and 52 axial intervals. For the plate, repeat with 20 mm steps
across the wire strip instead of 12 mm and separately omit the extra
cuts at 12% of the edge intervals. Compare the largest individual
change, including the tighter centered step, to the corresponding
limit. If a refinement is too large, report the result as unresolved.
Preserve the first predictions if further refinement is needed.
