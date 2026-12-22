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

## Finite-grid NEC2DX and OpenNEC models

Use both wire solvers' ordinary kernel. This represents the conducting
sheet as a physical wire mesh approximation. It has the same nominal
radius, material and return current path, with an ideal segment drive
on the actual rod in place of the coaxial opening. No effective wire
length, loading or jacket is inferred from the measurements.

* Center a Cartesian grid on the axis. Keep a square if its center is
  within radius $R$. Include each side once. Use pitch $R/n$ with
  $n=\max(6,\lceil10R/\lambda\rceil)$ for the primary calculation
  and $n=\max(4,\lceil8R/\lambda\rceil)$ for the coarser control.
  Record both the segment count and the area relative to the disk.
  The boundary is stepped. Cells are square all the way to the edge.
* Recursively quarter the four cells touching the rod until even the
  coarser central pitch is at most $4\pi$ times the rod radius. Use
  that same number of divisions in both grids. Split the adjoining
  edge at a T junction. The grid wire radius is the segment length
  over $2\pi$. This applies the [equal area rule for square cells,
  Rubinstein et al.](https://lso.fe.uni-lj.si/literatura/Razno/SRK2020/SRK2020.10/NEC2/EqualAreaRule.pdf#page=1).
  It is approximate at a pitch change and at the rim. The rule
  does not guarantee accurate input impedance. Use 15 uniform
  segments on the vertical wire, driven on the first, as in the
  plane control. No soil or additional infinite plane is present.
* Report all four predictions per geometry. Use the finer screen
  throughout for the main comparison. Quantify changes of complex
  impedance and reflection magnitude across screens. Record
  separately whether either exceeds 1 Ω or 0.01. Keep the same
  wires and source at both resolutions except for the screen.
* For a lossless one-port model the integral of linear power gain
  divided by $4\pi$ must equal one. Exploit the geometry's mirror
  symmetries. Integrate over all polar angles and 0°–45° azimuth
  with composite Simpson quadrature at 1.5° and 2.25° increments.
  Repeat the integral at twice both spacings. Check for power
  discrepancies above 1%. Both listings round gains to 0.01 dB.
  Keep numerically sensitive results visible. The wire programs
  share a formulation and their agreement is not independent
  experimental evidence.

The grid was checked first on an already open 125 mm example.
No reserved trace was opened to choose the pitch, thresholds or
feed. The comparison includes the limits of each model as implemented.
