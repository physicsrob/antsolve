# Reconstructing the one-metre cube calculation

This is an investigation of [Ilić et al., Fig. 6](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=6).
The [six original graph readings](../../physics/figure6/plot.csv),
[volume calculation](../../physics/ilic/README.md) and
[boundary calculation](../../physics/peak/README.md) are public to this study.
All represent numerical models.

## Decisions before checking the frequency dependence

The baseline is the previous open tube with six polynomial coefficients
after symmetry, a centre point generator, radius 0.5 mm and its axis
10 mm from the cube face. Keep the existing constants. The cube has
eight hexahedra with order-five curl-conforming fields and 24 square
panels with order-four divergence-conforming currents. Reconstruct the
hybrid equations on pp. 1454–1455. Compare first with the **filled**
hybrid symbols. Mesh and order of the authors' pure MoM curve are
unspecified for the wire example.

A first calculation at index 26 gave $2410.84-j463.95$ Ω. For an
artificial air boundary the same discretization gave
$\Delta Y=-32.97+j22.69$ µS. The first transverse cut, taken from the
[earlier local mesh](../../physics/peak/results.csv), moved loaded
$\Delta G$ from −5.55 to +27.64 µS. At this point the other hybrid
frequencies and controls below have yet to run here. Keep the original
prediction even if a variant fits the graph better.

1. Apply the existing [reader](../../physics/figure6/digitize.py) to all
   visible filled symbols. Use $10+n(590/60)$ MHz. Report both fixed-grid
   differences and the graph-reading allowance estimated in the
   [previous study](../../physics/figure6/README.md), ±9 Ω vertically plus
   the larger adjacent absolute secant slope times 0.6 MHz where both
   neighbours are visible. Keep every miss in view. No adjustment of the
   drive or material to the graph.
2. Report $\Delta Y=1/Z_\mathrm{loaded}-1/Z_\mathrm{bare}$ at indices
   25, 26, 27. The bare calculation has no cube. Compare with the six
   available bare trace readings, retaining the one obscured component.
   Report a separate transparent-boundary residual. The exact value is
   zero. Do not subtract it as a presumed correction.
3. Isolate the bare kernel and the generator by varying one at a time.
   Compare a ring kernel with the reduced kernel described by
   [Notaroš and Popović, §2](https://www.engr.colostate.edu/~notaros/Papers/EABE_Apr_2003.pdf#page=2).
   Compare point and 10 mm distributed drives on identical polynomial
   arms. Test an alternative 10 mm metal clearance. Keep the uniform
   boundary while changing interior order and quadrature separately.
4. Compare the hybrid interior to the boundary equation on the same
   surfaces. Add one cut across the wire, along the wire and in depth
   separately. Then refine in all directions and compare to the
   independent volume equations at all three peak samples. Check for
   nonmonotone steps, air residuals and changes in both conductance
   and susceptance. Distinguish the error attributable to a tested
   discretization from the unknown details of the original program.

## Follow-up after the planned controls

Doubling each axis separately identifies the transverse direction.
The first additional run separated the field and current grids. It
also increased depth resolution in the field alone at index 26. This
reduced the graded hybrid's distance to the volume answer from 8.32 Ω
to 0.36 Ω. Retain this run in [the separate controls](separate.csv).

Check whether that reduction persists at 25 and 27 with the same field
change. Also use matching 5 × 4 × 3 grids at all three frequencies.
Keep the earlier order-three surface and order-four field, the ring
model, point generator and both material values. Report both the
loaded distance and transparent residual, including any deterioration.
