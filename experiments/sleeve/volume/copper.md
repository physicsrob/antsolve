# Can we recover the copper example without eliminating the insulation?

## Comparison fixed before running

Use the [two copper surface calculations](../site/README.md) with
and without insulation. Repeat all four states with the volume panel,
using the same 1 V drive at 7.1 MHz, 58 MS/m conductor and soil. Keep
the metal current $J$ and the polarization coefficients $p$ as separate
unknowns in the wire factorization and each response to the wall.
Put the drive and internal surface impedance only on the metal rows.
Retain wall meshes of 7 and 8 cells through the thickness and the
196-panel wire mesh. The [perfect-conductor study](README.md)
already varies the other discretizations.

Keep the [surface protocol](../site/protocol.md) thresholds for the
complex wall shift (1%), wall-motion slope (3%), wall heat (1%),
common and differential currents (2% and 0.1%) and the change in wall
shift due to insulation (1%). Test these on the finer volume mesh
against the surface calculation and between the two volume meshes.
Compare copper and jacket heating within 0.5% and no-wall complex
impedance within 0.001% of the corresponding surface values. Require
power imbalance below 0.1%, reciprocal reconstruction of each shift
within 0.1 µΩ and agreement between sampled and matrix copper work
within $10^{-9}$ relative. Also report how much the wall shift changes
when perfect metal is replaced by copper, a much smaller difference.

This tests two implementations of the same projected wire physics.
Both retain the same surface impedance model, charge kernels and
leading moments on the jacket. The wall and soil are evaluated
separately by each implementation. Neither calculation represents
a connector or balun.
