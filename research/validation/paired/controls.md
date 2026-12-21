# Does the range result depend on how we divide the wire?

In the first paired scan, mean absolute loss error over the 36 measured
height scans was 1.12 dB with NEC2DX and 0.50 dB with Modern. Most of
the excess is at 97 and 210 MHz. At 97 MHz the arm intervals are nearly
nine times the width of the 10 mm central feed interval. This is a
known risk for point matching. A user of historical NEC-2 can usually
choose a more favorable mesh.

Before running the additional scans, keep all 36 measurements, locations,
receiver heights, lengths, radii and terminations. Keep 17 requested
intervals per dipole. Compare three choices in each solver.

1. Original 10 mm center and eight equal cuts on each arm.
2. Same 10 mm center, distribute the eight intervals geometrically away
   from the feed. For each antenna find the one positive ratio that
   fills the arm. This changes only the discretization.
3. Equal segments all the way across, including the drive. This changes
   its width as well. The connector dimensions are not fully specified
   in the experiment.

Run the original and graded 10 mm feed with NEC-2's extended wire kernel
as further controls. It has its own assumptions at junctions. Keep this
choice separate from the ordinary NEC-2 calculation. Do not select the
best variant for each individual measurement.

Report mean absolute error, maximum error, and the change between meshes
for each method. No mesh decision here is based on a fit to the measurements.
This test follows inspection of the first comparison. Its purpose is to
distinguish a persistent improvement in physical accuracy from better
tolerance of segmentation choices.

## Soil and liquid

The first comparisons on the vertical and the calibration dipoles also
favor Modern on the original mesh. Repeat them on both alternatives and
with the extended kernel, using the same half-space in every case.
Keep the original 100 mm drive on the vertical and 2 mm on the dipoles
when grading. Grade both the vertical and all four radials from the hub.
For the equal case, drive the first of 17 equal intervals up the vertical,
use 16 equal cuts on each radial, and drive the center of 25 equal
intervals on each dipole. Report all variants and the changes between
heights and between liquids. Avoid interpreting the homogeneous-medium
calculations as a test of the tank wall or soil profile.
