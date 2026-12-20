# Comparing a forced gap current with the independent field solve

The [existing finite-element results](../../physics/feed/README.md) are
known controls. The independent calculation uses all four PEC disks and a
uniform axial current through the gap. Its [surface equations](operators.py)
include a lossy collar at finite contrast. The loaded and unloaded runs
use identical rod meshes. No impedance or field observation from the
finite-element calculation enters these equations.

Fix 285 MHz, 2 mm gap width, 1 mm rod radius, 500 mm overall length and
source radii 0.25, 0.5 and 0.75 mm. Use the collar at radii 1.05 to 1.5 mm
and heights −2 to +2 mm with relative permittivity 2 − j0.1. The two
off-axis cube checks use the original locations at air contrast with the
collar absent. The current source is the same in every test.

Following the initial probes, use these limits for the refined predictions.

| Quantity | Limit |
| --- | ---: |
| Each bare and loaded impedance vs FEM | 0.003 Ω |
| Complex loaded minus bare admittance vs FEM | 0.1% |
| Loaded heat at 1 V and 0.5 mm radius vs FEM | 0.2% |
| Each first material variation and its x slope at 0.5 mm vs FEM | 0.5% |
| Radiation plus absorbed power vs source work, three-source matrix | 1e−8 relative |
| Inward interface flux vs heat, lossy collar | 0.5% |
| Impedance with air replacing the collar vs removing it | 0.0001 Ω |
| Loaded minus bare impedance matrix vs source-radius ratios | 0.1% |

Apply half each external comparison limit when varying the rim resolution,
panel spacing and quadrature from the nominal solution. Check these three
controls independently and in combination. Compare the cube variations
on the nominal and final meshes with increased field sampling on the latter.
Record the results even if a comparison fails. Each discrepancy for a scalar
uses complex magnitude. Matrix errors use the Frobenius norm. The
transparent-collar check uses the largest individual entry change.
