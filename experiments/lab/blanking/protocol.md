# Interpreting the time-domain curve in Jiao et al., Figure 7

Compare with the [eleven existing line readings](../fixture/trace.csv),
not the stars. Keep $G$ and $B$ at their own horizontal coordinates.
Use $x=fL/c$ and $Y=G+jB$ for peak phasors with $e^{+j\omega t}$. Look
for the first descending zero of $B$ and compare $G$ as well. Use the
[existing calibration](../fixture/README.md) including its horizontal
and vertical reading allowances. No geometry or time parameter will be
selected by minimizing discrepancy to the graph.

Take $L=203.2$ mm, metal radius 0.315 mm, jacket radius 1.85 mm and
relative permittivity 2.3. Start with the
[meridian calculation](../../physics/jacket/maxwell.py) for a uniform
voltage across 2 mm on open metal, air on the inside, coating flush at
both ends. Keep the following probes separate.

* Evaluate both this span and $L/20$ on open metal and on closed PEC
  rods with a surface drive, using the same voltage convention. The
  second width comes from a different dipole on p. 5 of the paper.
  On a closed rod read $2\pi r H_\phi$ on the side and at several radii
  out to twice the outer jacket radius. Compare an average over the drive
  with the centre and the edge. Use the actual air and material in the
  enclosed disks.
* Probe radial resolution of the jacket, the axial extent of the feed,
  and the dispersion of the published characteristic difference stencil.
  Distinguish discretizing a fixed interface from changing which part of
  the physical section is represented by dielectric.
* Invert a broadband full-wave frequency response on a periodic grid
  with time measured in $L/c$. Use the Gaussian width of the bare dipole
  on p. 5. Start six time units before its peak. Truncate both voltage and
  current 5, 10, 15, 20, 30 and 40 units after the peak. Compare samples
  at two meridian and frequency resolutions. Check the long-window result
  against direct frequency solves and check exponential weighting against
  complex-frequency evaluation. Also test the phase shift that a constant
  current/voltage timing offset would require.
* A mechanism that reaches the graph's zero must also account for the
  shape of the two traces. Test all eleven readings with the same
  parameters, with a horizontal and a vertical reading allowance at each.
  Report disagreement as well as agreement. No measurement is used to
  establish numerical accuracy here.
