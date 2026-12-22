# Test the square screen at Mann's measured frequencies

Use the [twelve published lengths and frequencies](../york/table.csv)
from the existing [York comparison](../york/README.md). We have seen
all the measured resistances. Keep the same partitions for the shortest
six rods (74–295 mm), longest four (499–803 mm) and all twelve. Report
the mean absolute error in equivalent dipole resistance. Save the residual
reactance at each measured frequency. No frequency search, dimensional fit,
impedance correction or selection of the best feed width.

1. Center a 6.35 mm diameter, open-ended tube on the measured 1.22 m
   square sheet. Use perfect conductors in air, no infinite ground and
   no reflection across the horizontal sheet. Use the [report](../expanded/rods.py)
   drive width on the physical half of the antenna. Check the change
   when halving and doubling that width on exactly the same mesh.
2. Change just the outer grid to an equal-area polygon approximating a
   disk. Use the same feed, rod, near-axis mesh, electrical constants,
   reference plane and numerical method. The earlier disk calculations
   instead resolve a coaxial aperture. Compare those results separately.
3. Require relative algebraic residuals below 1e-7, outgoing power
   within 0.1% of accepted power and transmit/receive reciprocity to
   0.01%. Integrate both hemispheres. Test illumination from below the
   plate, out of all mirror planes. Compare against an unrestricted
   Modern solution on a small mesh to check the symmetry reduction.
4. Repeat the square calculations on a coarser grid. Start finer and
   individual controls at 74, 295 and 803 mm. These cover the largest
   electrical sheet, the largest short-group disk resistance error and
   the smallest electrical sheet. Increase quadrature separately.
   Report complex shifts in ohms, including any over 0.5 Ω. A small
   residual or energy defect alone cannot establish grid accuracy.

The connector dimensions, shield continuation and detailed rod transition
are unresolved. Treat the impressed axial field as an idealized voltage
source. A contact in the computational mesh avoids constructing an
unmeasured physical gap. The doubled impedance is Mann's reporting
convention even when power radiates below the sheet.

## Choice of tube end

We first tried a flat cap in a pilot at 74, 295 and 803 mm. Checking
[§2.5.3 and Fig. 2.20](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=101)
revealed Mann's description of return current inside tubular brass
arms. Use an open tube for the comparison and a flat cap for a control.
Keep the reported lengths without Mann's separate 3 mm correction for
his applied EMF model.
