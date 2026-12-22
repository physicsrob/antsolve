# A rod bonded to a box on a finite ground sheet

**The bonded model gave smaller errors at seven of eight offset readings
and larger errors at six of eight centered readings.** Across both
mountings, mean absolute admittance error rose from 4.372 to 4.845 mS.
The centered susceptance still crosses zero at a higher frequency than
the reading from the graph.

Bhattacharya, Long and Wilton measured a 60 mm rod of radius 0.8 mm on
a 100 mm cube. They mounted the rod at the center and 51.5 mm toward
a corner along a diagonal. The second mounting appears as `corner` in
the [digitized measurements](../../../compatibility/validation/evidence/box.csv).
The sixteen approximate admittances come from Burke's replot of the
[experiment](https://doi.org/10.1109/TAP.1987.1144172). See the
[source and reading method](../../../compatibility/validation/README.md).

## Comparison over eight frequencies per mounting

Errors below are means of $|Y_\mathrm{model}-Y_\mathrm{measured}|$ in
mS. Both calculations use the same 7.5 mm drive width. The tube, wall
mesh, bond and return conductor all change together between columns.

| Mounting | [Wire and patches](../expanded/comparisons.csv) | [Bonded tube and 780 mm sheet](sweep.csv) |
| --- | ---: | ---: |
| Center | 6.730 | 8.157 |
| Offset | 2.014 | 1.533 |
| Both | 4.372 | 4.845 |

The largest error is **13.94 mS** at the center at 1,140 MHz.
The measured susceptance reads zero there. The model gives +13.28 mS
and remains positive at 1,160 MHz. These readings have no published
uncertainty for the two stages of graph digitization.

## What effect does the finite sheet have?

The [full Antsolve solves](public.csv) keep the tube, box and ports
fixed and change just the return conductor. Admittances are in mS.

| Mounting | MHz | Measured | Infinite PEC plane | 780 mm square |
| --- | ---: | ---: | ---: | ---: |
| Center | 1,140 | 44.5 + j0.0 | 42.037 + j12.966 | 40.275 + j13.280 |
| Offset | 1,180 | 20.4 + j0.8 | 20.335 + j2.383 | 20.216 + j2.273 |

At the center the finite sheet changes conductance by −1.762 mS and
susceptance by +0.314 mS. This moves both components farther from the
measurement. The offset response changes by −0.119 − j0.110 mS.
These two control points do not isolate the sheet effect across the band.

## What changes in the calculation?

The [wire and patch comparison](../expanded/metal.md#wire-on-a-box) used an infinite
perfect ground plane. The [surface model](../../../docs/bond.md) joins
the tube rim to a hole in the roof and all four wall feet to an opening
in the 780 mm square ground sheet. The sheet and box are centered
together. The rectangular opening leaves the underside of the box open.
A flat PEC sheet beneath the interior would require a three-way junction
at the wall feet. The rod tip is open. All conductors have zero thickness.
The model omits the feed cable and connector.

The source is a 7.5 mm span of uniform axial field on continuous metal.
Compare the admittance at the base. Two other drives beginning 22.5
and 37.5 mm up the rod test the passive joint, passivity and reciprocity.
Each solve holds all dimensions fixed. No source location or reference
distance is fitted to the measured response.

## Mesh sensitivity

Each [control](controls.csv) changes one numerical setting from the
finite sheet calculation. Entries show the magnitude of the change in
base admittance in mS. The two positions use different frequencies.

| Refinement | Center at 1,140 MHz | Offset at 1,180 MHz |
| --- | ---: | ---: |
| Intervals per sheet margin, 8 to 12 | 0.123 | 0.010 |
| Roof rings, 12 to 24 | 0.079 | 0.006 |
| Axial intervals, 16 to 32 | 0.844 | 0.188 |
| Box grid, 4 × 4 to 6 × 6 per wall | 0.234 | 0.332 |
| Singular integration order, 8 to 12 | <0.001 | <0.001 |

Doubling the axial resolution moves the centered susceptance from
+13.280 to +12.511 mS, still far from zero. The finite sheet shifts
the centered admittance by 1.790 mS, more than any individual
refinement shown here. At the offset mounting both the box and the
rod refinements move the result more than the 0.162 mS shift from
the sheet. The box grid also changes the outer roof and the spacing
of sheet cells along the walls. Neither study bounds the mesh error.

The [small offset test](../../../tests/joint/test_bond.py) happens to
give 19.977 + j0.499 mS at 1,180 MHz, close to the graph. That mesh
has 728 edges, two cells per wall dimension, five intervals in each
sheet margin, eight axial intervals and three roof rings. The test
checks power balance to 0.1%. Refining the mesh and raising the
integration order moves the susceptance from +0.499 to +2.273 mS.

## Numerical checks

[study.py](study.py) uses an octagonal rod, 16 axial intervals, 12 roof
rings, four cells across each wall in both directions and eight intervals
in each margin of the sheet. The finite assembly has 2,032 signed edge
currents. The [mirror reduction](../square/sector.py) checks the images
of every triangle and impressed field before restricting the centered
problem to 212 coefficients or the diagonal mounting to 974. These
mirrors preserve the axial excitation. They use the same triangle
integrals as Antsolve.

- `sweep` solves all sixteen points. The smallest eigenvalue of the
  three-port conductance matrix across the sweep was +40.59 pS.
- `public` solves the full mesh with Antsolve at 1,140 MHz for the center
  and 1,180 MHz for the offset rod. It also replaces the sheet by an
  infinite PEC plane with a continuous image of the box below z=0.
  The radiation integral uses the full sphere for the finite sheet and
  the upper hemisphere for the infinite plane. It includes the
  interference between all triangle currents. The relative power
  imbalance on the base drive stayed below $8.5\times10^{-9}$. For the base and first
  raised port the largest difference between full and reduced
  admittances was below $1.8\times10^{-8}$ mS.
- `controls` runs the five refinements above for each mounting.

The [checker](check.py) requires positive minimum eigenvalue of
$(Y+Y^\dagger)/2$, maximum $|Y_{ij}-Y_{ji}|$ below $10^{-11}$ S
and relative solve residual below $10^{-9}$. It checks the full
calculations against the reduced admittances to $10^{-6}$ mS and
requires the independent radiation integral to agree with base-port
work to 0.1%. Reciprocity is built into the matrix. The
[earlier ordered-pair calculation](../../../experiments/physics/bond/README.md)
tests the exchange directions separately on a centered box.
These checks cannot bound spatial discretization or fixture errors.

## Reproduce

To check the saved rows offline with standard Python, run
`python -S -m research.validation.bond.check` from the checkout.

Use the checkout environment with NumPy, SciPy, PyTorch and a C++17
compiler. The calculation commands create new CSV files and flush
each solved row. Use an empty output directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p .build/box
python -m research.validation.bond.study sweep .build/box/sweep.csv
python -m research.validation.bond.study public .build/box/public.csv
python -m research.validation.bond.study controls .build/box/controls.csv
python -S -m research.validation.bond.check .build/box
```
