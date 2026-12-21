# What a transition model must preserve

Use the [published project controls](../../physics/jacket/transition.csv)
unchanged. A unit-height triangular current extends from $-h$ to $h$,
where all lengths are in metal radii. Its derivative prescribes two
opposite surface charges. The jacket has radius $1.85/0.315$ and relative
permittivity 2.3. Compare air, a complete jacket and one ending at zero.
The earlier Fourier integrals test the two uniform limits. The earlier
Poisson calculations give a separate numerical estimate for the step.

1. Compute a lower energy by testing potentials and an upper one by
   testing displacements. Keep every result. Resolve the two uniform
   energies and the earlier stepped estimates to 0.1% at every archived
   width. Test the order of the limits and bracket the Fourier answers,
   allowing $10^{-6}$ absolute for the old Fourier cutoff.
2. Move the insulation edge through the charge support. Measure the
   change while the entire charge remains on the bare side. Test
   monotonicity and quantify uncertainty by the two energy bounds.
3. Check **all** linear combinations of adjacent triangular currents
   with uniform and graded spacing. Test positivity, the material bounds,
   the response to a finite jacket and extension to angular modes.
   For a useful reduced operator target a worst relative energy interval
   below 1%. Test sensitivity to element size and the exterior boundary.
4. Keep the exact bare wire kernel when taking an air difference. Verify
   the combined energy on the full charge space, including modes that
   concentrate charge at the insulation edge. Report what the bounds
   imply when using this correction in a larger solver.

The calculations concern prescribed free charge on a cylindrical sheet.
They provide static matrix elements. Antenna resonance, loss and agreement
with measurement would need separate validation.
