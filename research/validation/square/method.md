# Solving the finite sheet

## Physical model

[Mann, §2.5.1 and Fig. 2.13](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=94)
places a bulkhead BNC connector beneath a 1.22 m square aluminium
sheet. The rod connects to its center conductor, and the sheet connects
to the outer conductor. Calibration with open, short and matched loads
puts the measurement plane at the antenna base. Mann gives a diameter of
6.35 mm, cut-length tolerance of 1 mm and the twelve resonant frequencies
and resistances in [Table 2.3](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100).
He discusses a tubular brass end in [§2.5.3 and Fig. 2.20](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=101).
The [source index](../documents.csv) records the PDF hash.

In the [model](model.py), both rod and sheet are thin perfect electric
conductors in air. The tube rises from a polygonal hole in the sheet.
Its vertices lie 3.175 mm from the axis. Antsolve's [bonded rod](../../../antsolve/solvers/joint/bond.py)
shares each hole edge between a rod facet and a sheet facet, with one
current coefficient across the pair. Current at an unpaired edge, such
as the top rim or the screen perimeter, has zero normal component in
the surface. The region below the sheet is free space.

The BNC dimensions, pin transition and cable routing are unresolved.
Use an ideal 1 V peak impressed axial field over continuous metal at
the base. Current is the reaction of this field with the solved current.
The same contact therefore carries current between the tube and the
screen, and the source supplies the potential rise. This idealization
does not resolve the coax fields. Follow the [image model](../expanded/rods.py)
by choosing the nearest odd segment count `n` to `2h / 9.525 mm`,
then taking `w = h / n`. The drive is uniform on `0 < z < w`.
Also excite widths `w/2` and `2w` in separate solutions sharing the
same matrix. The tube length is fixed for all three.

## Geometry checks

A Cartesian grid grades the outer edge intervals as distance raised to
the power 1.5. Inside its center cells the sheet is graded geometrically
from the tube radius out to 70% of the first grid spacing. The axial mesh
uses equal intervals over the first `2w`, equal intervals over the middle
and a power of 1.5 toward the tube tip. The stored `axial` count describes
the middle. Each end adds `foot` intervals. The angular resolution,
axial resolution and sheet resolution all increase from coarse to
nominal. Their difference measures the effect of that combined change.

| Grid | Sheet intervals per side | Around the tube | Center rings | Middle axial intervals | At each end |
|---|---:|---:|---:|---:|---:|
| Coarse, all twelve | 12–38 | 8 | 10 | 12–67 | 4 |
| Nominal, all twelve | 18–58 | 16 | 16 | 20–101 | 8 |
| Further refinement at 243 mm | 24 | 24 | 24 | 41 | 12 |

For a matched disk control move only the outer Cartesian vertices.
Keep their angles and set their radii proportional to `max(|x|, |y|)`.
Keep the center rings. For outer angles θᵢ, choose a common circumradius
R satisfying

$$
\frac{R^2}{2}\sum_i\sin(\theta_{i+1}-\theta_i)=(1.22\ \mathrm{m})^2.
$$

This fixes the area of the outer polygon. The hole and all drive
geometry are identical on each pair. The disk has straight edges between
the angular nodes. The [earlier disk](../york/README.md) uses a circular
boundary, a flat rod cap and a shielded coaxial aperture.

## Symmetry and the matrix

Holding the rod at the center leaves eight identical sectors under
four rotations and four reflections. The axial drive is even in the
two vertical mirror planes that bound `x ≥ y ≥ 0`. An even surface
current has zero transverse flux through each mirror cut. [Check the
geometry and drive](sector.py) of every reflected triangle, omit
crossing fluxes on the cuts and keep all the remaining signed edge
coefficients in this sector. The symmetry reduction only applies to
a mesh with triangles ending at the mirror cuts.

Let P copy the sector currents into all eight sectors, with the
appropriate signed edge conventions. For the full Antsolve PEC matrix
Z and drive b, the sector system is

$$
(P^T ZP/8)j=P^T b/8.
$$

The [assembly loop](sector.cpp) tests the first sector against every
source sector, using Antsolve's [triangle pair integrals](../../../antsolve/solvers/joint/_integrals.cpp)
with the same static subtraction, smooth rule and normalization.
A coefficient gives the outgoing flux from one triangle across an edge.
Reflection preserves this flux when the vertices are kept in corresponding
local order. Each inverse transformation also belongs to the group, so
the sum over transformed pairs is symmetric. Its transpose fills the
other half. The reported terminal current uses all eight physical sectors.
An [unrestricted test](test_model.py) checks the reduction against
`DefaultSolver.solve_surfaces` on a small fixture. The same method supports
a box with only the diagonal mirror, using two sectors.

## Energy and reciprocity

Use peak phasors and exp(+jωt). A one-volt source delivering current I
accepts Re(I)/2 watts. Independently [integrate the physical currents](observe.py)
with a 4 × 4 Gauss rule per triangle. In direction n, sum the eight
rotated currents with phase exp(+jk n·r) and project out the longitudinal
component. Call that moment F. The outgoing electric field with spherical
spreading and propagation removed is −jkη F/(4π). Its squared magnitude
integrated over solid angle and divided by 2η gives the radiated watts.
Integrate each hemisphere independently, with 18 Gauss nodes in |cos θ|
and 64 equally spaced azimuths. The `below` column gives lower-hemisphere
power divided by accepted power for the nominal drive. No factor of two
enters this power split.

For a different check, illuminate from the lower hemisphere along
n = (2,1,−3)/√14 with unit polarization p = (1,1,1)/√3. Antsolve's
[plane-wave test](../../../antsolve/solvers/joint/fields.py) supplies
the incoming voltages. Only their mirror-even part couples to the centered
terminal. Solve the projected receive problem at zero port voltage and
compare the complex short-circuit current with p·F for the unit transmit
drive in that direction. This tests the reciprocal terminal response,
field normalization, phase and geometry transformations. The underlying
PEC matrix uses reciprocity in assembly, so the comparison cannot by
itself establish the accuracy of every interaction.

Each record stores the worst power and reciprocity discrepancies across
the three separate widths. The worst normalized linear residual also
includes the receive solution. Report equivalent dipole impedance 2/I
for each 1 V transmit solution, following Mann even when a finite sheet
precludes an exact image.

The `coarse_rule` control on the 295 mm square increases the order
of the [outer Gauss rule](../../../antsolve/solvers/joint/integrals.py)
from 12 to 16 while holding the symmetric smooth rule at degree six.
It also increases the radiation quadrature to 6 × 6 per triangle,
24 polar nodes per hemisphere and 96 azimuths.
