# Predictions for Modern and the two NEC implementations

This is an extension of the [original protocol](protocol.md). The 14
[amplitude traces](reserve.csv) remain unopened as we write this plan.
We know the publication, the four 125 mm measurements, one swept
monopole and the earlier [research calculation](predictions.csv).
The 14 configurations are new within this laboratory campaign.
There is no independent replication of the laboratory.

## Modern

Use `Modern.solve_monopole` with the **reported dimensions and
frequency** and its normal 299.8 Mm/s wave speed. Measure 50 Ω
reflection at the mouth. Include a flush feed with pin radius
0.625 mm, inner wall radius 2.095 mm and relative permittivity 2.1.
Use the measured disk radii and a perfect thin conducting disk in air.
The nominal calculation is level 1. Repeat the three prior controls
individually, using level 2, a pin radius matching the rod with constant
wall-to-pin ratio, and the frequency from the data filename. Integrate
power at order 48. Keep relative residual below 0.0001 and relative
power defect below 0.001 for a numerically resolved prediction. Retain
any failures. The numerical criteria concern these calculations only.

## Controls and scoring

Keep a fifth prediction with only the disk changed to an infinite
conducting plane. This is a control for the boundary condition. For
NEC2DX and OpenNEC use the same rod and the built-in conducting
plane, with 15 uniform wire segments and a drive on the first one.
Check sensitivity using 11 and 21 segments. A change in segmentation
also changes the source span. The plane is a physical omission in
all three programs. Report those control results without ranking them
against predictions of a finite disk. Record any additional finite
screen model and checks separately before opening the data.

Follow the [original scoring rules](protocol.md#when-opening-the-files)
at all stations, without discarding a case or picking a correction sign.
For the principal comparison use the magnitude of reflection. Separately
report the complex differences and the signs of the resistance and
reactance errors. Each group includes all available Table 2 disks and
lengths except the four configurations already used.
