# Does the range result depend on how we divide the wire?

In the first paired scan, mean absolute loss error over the 36 measured
height scans was 1.12 dB with NEC2DX and 0.50 dB with Antsolve. Most of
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
favor Antsolve on the original mesh. Repeat them on both alternatives and
with the extended kernel, using the same half-space in every case.
Keep the original 100 mm drive on the vertical and 2 mm on the dipoles
when grading. Grade both the vertical and all four radials from the hub.
For the equal case, drive the first of 17 equal intervals up the vertical,
use 16 equal cuts on each radial, and drive the center of 25 equal
intervals on each dipole. Report all variants and the changes between
heights and between liquids. Avoid interpreting the homogeneous-medium
calculations as a test of the tank wall or soil profile.

## The terminal of a two-wire line

Compare the same five [Iizuka and King measurements](../../../experiments/lab/bench/protocol.md)
already used for the rounded-tube surface model. We know the experimental
readings and the surface predictions. The new question is how well two
ordinary wire solvers predict that same complex reflection.

* Keep tip reach, radius, spacing, 450 mm depth, 833.33 MHz and the arm
  plane. Use square bends on both wire models. Excite one 12.70 mm wire
  across the bottom. The surface model has rounded bends and a 3.50 mm
  bridge, so give it a separate column.
* Start with 36 equal segments on each leg. Use 24 and 45 as controls.
  Choose the nearest integer count for the same spacing on each arm.
  Run NEC2DX with the standard and extended kernels. These are difficult
  conditions for the thin-wire assumption. Centers are only two diameters
  apart. Making segments shorter also moves their lengths closer to a radius.
* Use the two-wave least squares fit on all actual segment centers in
  90–360 mm and the overlapping 90–270 and 180–360 mm windows. Use the
  solver wavelength. The surface study used 61 samples over the same
  interval. Report the RMS and maximum distance in complex reflection
  and the effect of the fit windows. A large fit residual challenges
  the interpretation of the inferred reflection.
* This uses one line with five different arm lengths. It cannot estimate
  performance across balanced feeders or validate common-mode currents.

The three main RMS distances are 0.147, 0.112 and 0.089. To isolate
one change, keep the rounded geometry, drive, axial mesh, quadrature,
wave fit and the same five stations. Repeat the tube calculation with
only the constant angular mode, then include the first angular harmonic.
Compare to the existing results with two and three. Report all four,
including any case where the less complete model is closer to the data.
