# Does the edge of a conducting fixture matter here?

This is a hypothetical sensitivity study. The [evidence chain](../fixture/)
does not establish how the coated dipole was mounted. Use a disk of
radius 609.6 mm to represent a four-foot-wide conductor. Take independently
specified radii of 457.2 and 762 mm to test whether the sign is robust.
None of these dimensions or shapes is assigned to the historical antenna.

[Hynes and Vaughan](https://doi.org/10.1029/2024RS008068) studied bare
cylindrical monopoles on finite circular planes experimentally and by FEM.
[FitzGerrell's measurements](https://usncursi.org/archive/PDFs/1987-01-12.pdf#page=25)
show that even the resistive part can vary nonmonotonically with disk
radius. These motivate testing an edge directly. Neither source is a
measurement of this coated antenna.

## Fixed source and geometry

Use the continuation case from the [coaxial aperture study](../coax/).
Pin radius 0.315 mm, jacket and coax wall radius 1.850 mm, pin
height 101.6 mm. The jacket reaches the top and fills the coax aperture.
All dielectrics are lossless with relative permittivity 2.3. All
conductors are perfect. Use the same modal aperture at the disk center
and the same TEM reference plane as the infinite-plane calculation.
Report half the simulated monopole admittance for comparison to the
dipole plot. Only the infinite plane gives an exact image interpretation.

Use a zero-thickness disk. The isolated edge experiment has a continuous
back face, with the aperture feeding only the upper half-space and no
external cable below the plane. If practical, allow current on the outside
of a straight cable of 2.5 mm radius extending downward through the
absorbing layer, keeping the interior port and wall unchanged.

## What to compare

* Use x = 203.2 mm divided by wavelength. First test the central disk
  around x = 0.42, with the infinite plane solved on the identical
  upper mesh. Inspect linear residuals and the net flow of real power
  through the exterior versus accepted power at the TEM terminal.
* If resolved at modest cost, use x = 0.36 to 0.51 in steps of 0.01
  on all three radii. Compare complex admittance and impedance at
  matched frequencies. Track the first descending zero of susceptance
  by local cubic interpolation in impedance. Check movement in MHz,
  conductance at the crossing and both shoulders. Compare with the
  separate graph readings at x = 0.42975 and 0.43707 without fitting.
* Test mesh refinement and greater absorbing-boundary distance on
  representative points. Check against the separately meshed
  infinite solution in the aperture study. Seek agreement within
  0.05 mS for discriminating changes on the order of a millisiemens.
  Report unresolved differences explicitly. Convergence of the disk
  model cannot identify historical hardware.

## Additional feed controls specified after the pilot

The 609.6 mm pilot showed substantial changes at x = 0.42 and 0.43.
At those x values test coax wall radii giving 50 Ω and twice the
original radius, holding every other dimension and material fixed.
These are the [narrow and wide cases](../coax/study.py). Compare
the disk and infinite-plane responses at each aperture size.
In the straight cable control record the exterior current at the
disk normalized by the TEM current. Refine the mesh and increase
the absorbing-boundary distance separately at x = 0.42.
