# A rod bonded to a box on a finite ground sheet

Bhattacharya, Long and Wilton measured a 60 mm rod of radius 0.8 mm on
a 100 mm cube. They mounted the rod at the center and 51.5 mm toward
a corner along a diagonal. The second mounting appears as `corner` in
the [digitized measurements](../../../compatibility/validation/evidence/box.csv).
The sixteen approximate admittances come from Burke's replot of the
[experiment](https://doi.org/10.1109/TAP.1987.1144172). See the
[source and reading method](../../../compatibility/validation/README.md).

## What changes in the calculation?

The [wire and patch comparison](../expanded/README.md) used an infinite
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

## Numerical checks

[study.py](study.py) uses an octagonal rod, 16 axial intervals, 12 roof
rings, four cells across each wall in both directions and eight intervals
in each margin of the sheet. The finite assembly has 2,032 signed edge
currents. The [mirror reduction](../square/sector.py) checks the images
of every triangle and impressed field before restricting the centered
problem to 212 coefficients or the diagonal mounting to 974. These
mirrors preserve the axial excitation. They use the same triangle
integrals as Modern.

- `sweep` solves all sixteen points. The score is the mean of
  $|Y_\mathrm{model}-Y_\mathrm{measured}|$ in mS.
- `public` solves the full mesh with Modern at 1,140 MHz for the center
  and 1,180 MHz for the offset rod. It also replaces the sheet by an
  infinite PEC plane with a continuous image of the box below z=0.
  The radiation integral uses the full sphere for the finite sheet and
  the upper hemisphere for the infinite plane. It includes the
  interference between all triangle currents.
- `controls` varies one choice at a time at the same two points.
  Increase the intervals in each sheet margin to 12, the roof rings
  to 24, the rod intervals to 32, the wall grid to six in each
  direction or the singular integration order from 8 to 12.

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
