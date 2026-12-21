# Holdout check on a different measured antenna

To test whether the finite-screen calculation captures a real radius
dependence, freeze this subset before extracting any measured impedance.
The article, the file names and analyzer header, and the separate
reference-plane offsets are known. The numerical sweeps have not
been inspected. The [coated study](protocol.md) is already complete.

Use [Hynes and Vaughan, 2024, Table 2 and Fig. 8](https://doi.org/10.1029/2024RS008068)
and the analyzer traces under Figure7Data in the
[companion dataset](https://doi.org/10.17605/OSF.IO/PKE4B).
At 599.6 MHz take the quarter-wave element, height 125 mm, radius
0.5 mm, over disks of radius 100, 187, 300 and 450 mm. These four
use the same stock at one frequency. The published copper disks are
0.8 mm thick. The cable was choked and the authors identified the
reference plane by shorting the adapter at the disk.

Approximate the hardware by a zero-thickness perfect conductor, bare
perfect rod, shielded feed and lossless PTFE coax with assumed
relative permittivity 2.1. Use pin and wall radii 0.625 and 2.095 mm,
consistent with the example proportions in Fig. 3 at 250 mm wavelength.
The wider pin ends flush at the base of the rod. These dimensions are
a feed hypothesis. Test a second aperture with the pin radius equal
to the wire radius and the same wall-to-pin ratio. Use the first and
second mesh levels at the smallest and largest disk for the main feed.
Compare the resistance and reactance of the actual monopole in ohms,
without the image factor of two.

After saving the predictions, interpolate complex S11 linearly to the
Table 2 frequency using the adjacent samples and a 50 Ω reference.
Assume the signed table distances refer to de-embedding a matched
line, multiplying reflection by exp(+2ikd) at the stated velocity
factor of 1. Report the other sign and zero correction too, since the
CSV does not specify its sign convention. Compare the radius ordering,
the change from the 450 mm disk and component discrepancies with
all four measurements. Do not fit a feed size or calibrate on these
data. This test checks a bare antenna in a different laboratory.
