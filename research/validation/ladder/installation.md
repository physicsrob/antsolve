# Insulated doublet beside a wall above soil

## Test fixed before the line and surface profiles

Use the [7.1 MHz jacketed copper doublet](../../../docs/insulated-doublet.md)
and its existing two meshes. The earlier calculation included a
[current at 8 m](../../../experiments/sleeve/volume/copper.md).
Both its wall methods used the same model of the conductor and
insulation. We want an additional calculation in which those
assumptions can change. Retain the earlier geometry and physical
constants. The second installation changes only one parameter. Reduce
the left arm reach by 1 m and increase the right by 1 m so they project
9 m and 11 m from the verticals. A 1 V peak differential drive acts
uniformly along the bottom 40 mm span.

With each antenna over the same soil, solve before and after adding
the wall. At 25 equally spaced cuts from z = 2 to 14 m inclusive,
read the **metal** currents on both verticals, counting upward.
Form the common current per wire C and differential current D from
their half-sum and half-difference, taking the +y leg first. Subtract
complex values across states on each method's own mesh to get the
wall effect ΔC. Compare the 25 complex entries as vectors. Use the
Euclidean norm of the difference divided by the norm of the reference
profile. This is a discrete set of samples. Do not interpret its RMS
as the continuous integral along the whole line.

* **Two methods.** Compare Modern's public tube and triangular wall
  solve with a separate calculation using a centreline current, static
  charge correction for insulation, a volume wall and independently
  integrated ground reflection. Compare C and D with the wall present
  and absent, and ΔC directly, using the finer line calculation as
  denominator. Use 2% as a practical comparison target for common
  current, 0.5% for differential, and 1% and 0.5% respectively for
  changes under mesh refinement within each method. The zero C control
  instead needs maximum magnitude below 0.1 nA. The targets are for
  these fixtures. A missed comparison should be retained.
* **Numerical controls.** Compare the guide and refined surface meshes.
  In the other method vary line discretization and wall cell size.
  Check accepted work against radiation, soil, copper, insulation and
  wall contributions to 0.1%. Require nonnegative dissipation. Estimate
  the fictitious wall response on the equal-arm guide case by giving
  the wall the permittivity of air. Rotate the unequal-arm guide case
  180 degrees about z and reverse excitation polarity to keep the drive
  along +y. This must preserve D and reverse C. Require less than
  0.1 nA maximum absolute discrepancy in the two profiles.
* **Drive control.** Excite just the inner 20 mm of the 40 mm bridge
  in the equal-arm installation, on the guide mesh. Keep all bends,
  metal and plastic in place. Compare C and ΔC directly. This tests one
  idealized drive parameter. No connector or tuner is present.

No measured values for the insulated installation are available.
This study cannot calibrate on-site current or quantify the accuracy
of a physical current clamp.
