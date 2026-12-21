# Which errors can move the whole curve?

The [first screen](../delta/) already showed that the seven simulated
shapes fail after a uniform change in electrical length. Here we analyze
what else would have to change. The observations and initial residuals
are known. This is a diagnostic inverse problem. No parameter learned
from a plot becomes a new property of the simulated antenna.

**Primary record.** Use the older Burke printing, preserving each
ordinate at its original abscissa. Treat the 1991 reprint and 2001 redraw
as sensitivity tests on the readings. No pooling. Compare the first
downward zero of B, the maximum of G and the high side separately.

**Diagnostic.** Keep data with x in [0.30, 0.59]. Estimate all parameters
only on the low side and the peak ($x\leq 0.45$), at the central reading
of each graph point, then predict all held-out G and B ordinates above
0.45. Include the two most discrepant B values. Report the separate errors
for the two components and the overlap with each graph-reading box. Fit
in mS, giving each ordinate the same weight. No uncertainty distribution
is known. Check the rule on simulated controls with known perturbations.

Consider the initial 203.2 mm Maxwell calculation and these passive
changes to its port. Scale all dimensions by $s$ between 0.9 and 1.1.
A series resistance R between 0 and 25 Ω dissipates power. A series
inductance L between 0 and 10 nH stores magnetic energy. Place a
shunt capacitance C between 0 and 2 pF at the terminals of that series
combination. These are generous sensitivity ranges. Also test a common
delay on a 50, 75, 100 or 150 Ω lossless line, with one-way offset up
to ±100 ps. The negative offset represents a reference-plane change.
Check simpler nested hypotheses. A sign-indefinite reactance or resistance
can be an error in calibration but it cannot establish a passive parasitic.

For the nominal antenna, examine scale alone, scale with each of R, L,
or C, scale with R and C, and the full series/shunt model. For each line
impedance test a delay alone and delay with scale. A useful description
should transfer from one side of resonance to the other and account for
both kinds of measured data. Treat any unsuccessful predictions and
sensitivity to digitization as evidence against identification.
