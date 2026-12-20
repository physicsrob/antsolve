# Supplemental search below 50 mm

The [original sweep](protocol.md) has no 5% bracket. It remains a complete
test with an independent endpoint check. This follow-up keeps all of its
antenna dimensions and the 7.1 MHz drive, and asks whether the criterion
becomes useful at smaller **positive** gaps. The floating support has no
earth connection.

1. Start with perfect metal. Continue from 50 mm down to 25, 12.5, 6.25
   and 3.125 mm. Stop at the first observed bracket. Use the original
   survey mesh to locate the signal. The round support has a 10 mm radius,
   so investigate its angular resolution separately before using a small
   clearance. Keep the survey answer even if the controlling angular order
   changes. End this exploratory search at 3.125 mm to bound its cost.
2. If a bracket is confirmed with increased angular and axial resolution,
   use the translation derivative to propose a profile crossing, stepping
   inside the measured bracket. Hold the proposed gap fixed. Repeat
   independently at 95%, 100% and 105% of the proposal. The same inward
   direction of increase, a central response of 4.5–5.5% and a change
   in inferred crossing below 5% of the gap under refinement are required.
   Report the impedance, displacement slope, fields, power residual and
   equivalent variations in millimetres. For these observables use the
   original [conductor limits](wirecheck/protocol.md#fixed-scales-and-decisions).
3. If those checks fail, keep the numerical evidence and leave the
   clearance unresolved. Candidate and independent teams must exchange
   a single fixed proposal. Neither should fit the gap to the other's
   response. This is a local numerical comparison for isolated perfect
   conductors. It cannot certify a minimum installation distance.

## Copper at the same gap

Hold the proposed 4.44 mm separation fixed. Change both metals to
58 MS/m. Use each antenna's own unsupported impedance. Compare heat
in each conductor and the radiated fields with the same refinements
and limits as [the original copper calculation](protocol.md). Inspect
the principal cuts at 1 W accepted. Keep this numerical estimate separate
from the independent perfect-conductor comparison.
