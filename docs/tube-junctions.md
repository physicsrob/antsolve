# Stepped tubes and branched conductors

A telescoping element exposes a ring of metal where the diameter changes.
Current can flow radially across it and charge can accumulate there. To
resolve this path, give Antsolve the whole surface as one conductor.

```python
from antsolve import DefaultSolver
from antsolve.solvers.joint.junction import TubeProfile

w = 0.5 / 21
p = TubeProfile(0.002)
p.line(10*w, 12, graded=True).line(w, 2, drive=True)
p.line(3*w, 5, graded=True).step(0.001, 1).line(7*w, 9, graded=True)
tube = p.build((0, 0, -0.25), (0, 0, 1), around=8)
state = DefaultSolver().solve_surfaces(tube.ports, frequency_hz=300e6)
current = tube.current(state.currents[0])
print(state.impedance, current[19], current[20])
```

Lengths and **radii** are in metres. Each `.line(length, panels)` adds a
cylinder. Give `radius=` to taper linearly to a new radius over that
length. Use `graded=True` to concentrate cuts at both ends. Each
`.step(radius, panels)` adds an annulus in one plane with geometrically
spaced cuts. Polygons inscribe the specified circles. Both rims are open.

The drive impresses one peak volt along an intact section. Each
`drive=True` adds a separate port. The same voltage distribution tests the
mean current. Supply `tube.surface` as a passive metal to omit the drives.

`current` gives amperes at every cut, starting at index 0, positive along
the profile. Here 19 and 20 bracket the shoulder. Their difference divided
by $j2πf$ gives charge in coulombs under the solver's $e^{jωt}$ convention.

## Choose the joint geometry

Both builders take a center and a sequence of outward directions paired
with profiles. Each returns one conductor with ports in arm order. Use
`tube.current(state.currents[0], arm=i)` for the cuts on arm `i`. To measure
the enclosed charge, sum the **outward** currents at chosen cuts and divide
by $-j2πf$. Shared edges conserve current exactly. The sum at cuts a finite
distance down the arms can be nonzero.

```python
from antsolve.solvers.joint.junction import tube_hub, welded_tubes

lead = TubeProfile(0.002).line(0.008, 2).line(0.010, 2, drive=True)
lead.line(0.10, 6, graded=True)
arm = TubeProfile(0.002).line(0.008, 2).step(0.0015).line(0.11, 8)
tee = welded_tubes((0, 0, 0), [
    ((0, 0, 1), lead), ((-1, 0, 0), arm), ((1, 0, 0), arm)
])

radial = TubeProfile(0.001).line(0.11, 8, graded=True)
block = tube_hub((0, 0, 0), 0.010, [
    ((0, 0, 1), lead), ((-1, 0, 0), radial), ((1, 0, 0), radial)
], around=8, rings=3)
```

- `welded_tubes` trims equal-radius sections at the
  [bisectors](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/bends/facets.md#how-the-branches-meet). Use
  three or more coplanar directions with no gap exceeding 180°. Measure
  each length from the center. Start each arm with an undriven cylinder
  extending past the seam. For neighboring axes separated by angle β the
  farthest seam vertex lies at distance $a\cot(β/2)$ along each axis.
  Cut 0 follows this shared seam.
- `tube_hub` uses a hollow cube. Each tube starts at a hole in the center
  of a face. Measure lengths from that face. Three to six arms can have
  different radii, each below half the side. Their directions must be
  orthogonal or opposite. Cut 0 follows the hole. Increase `rings` to
  refine the transition from each hole to the edge of its square face.

These models use the [surface solver](assemblies.md) with a current
coefficient per shared edge. Use bare, perfectly conducting metal.
Each arm has an open tip. The models omit internal overlaps, finite
wall thickness, solder fillets, contact resistance and feed hardware.
Geometry is fixed for derivatives. Refine profile panels, sides and
quadrature order separately. Branches require a multiple of four sides.

## Numerical checks

Run [the example](../examples/tube_junctions.py) with the package installed.

```sh
python examples/tube_junctions.py step --level 2 --around 12
python examples/tube_junctions.py pin --level 2 --around 12
python examples/tube_junctions.py tee
python examples/tube_junctions.py radials --around 4
python examples/tube_junctions.py radials
python examples/tube_junctions.py radials --around 4 --order 18
```

Level 2 doubles every meridional panel count. Drive spans and physical
radii stay fixed. Integration order defaults to 12.

| Level | Sides | Step at 300 MHz, Ω | Shoulder charge, fC | Pipe at 60 MHz, Ω |
|---:|---:|---:|---:|---:|
| 1 | 8 | 83.809 + j29.854 | −2.58 − j11.36 | 33.411 − j36.499 |
| 2 | 8 | 83.991 + j30.369 | −2.58 − j11.28 | 33.051 − j36.599 |
| 2 | 12 | 84.100 + j30.384 | −2.66 − j11.70 | 30.465 − j35.732 |

The [independent circular-shell calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/physics/tube/README.md)
for step 14 gives 84.275 + j30.645 Ω and −2.59 − j11.36 fC.
The impedance difference falls from 1.02% to 0.35%. The last charge
differs by about 3%, more than the first estimate.

The `pin` case uses [Brown and Woodward's A = 100°, D = 20.6°](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/expanded/metal.md#hold-the-diameter-at-206-degrees).
Reflect the open pipe, flat base and 6.35 mm pin through an infinite
conducting plane. Drive the entire mirrored pin and halve the impedance.
The printed charge refers to 1 V across the pair.
The last change of side count moves impedance by 2.73 Ω. The measured
42 − j39.5 Ω used a finite screen. This model also omits the coaxial
aperture. Power agreed within $10^{-12}$ relative on all six solves.
That checks the work and radiation calculation, leaving both mesh
sensitivity and geometry assumptions to investigate.

The `tee` case exchanges two of three feeds on a welded joint at 600 MHz.
The two side arms narrow from 2 mm to 1.5 mm radius at 8 mm from
the weld. At level 1 with eight sides, drive the stem with 1 V and
short both other ports. The input impedance is 21.665 − j23.389 Ω.
Charge inside three cuts at 8 mm is −169.76 + j84.80 fC. Radiation
and port work agree within $4\times10^{-14}$ relative.

The stem-to-arm transfer is −10.424 − j11.058 mS. Swapping the driven
port and shorted probe changes it by less than $2\times10^{-15}$ relative.
The matrix is symmetric by construction. On a smaller mesh the
[tests](../tests/joint/test_junction.py) compare the outward sum with
integrated divergence and exchange every port with a plane wave.

### What does the four-radial control measure?

The `radials` case uses the [7.2 MHz vertical's](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/radials/README.md)
33.5 ft height and 33 ft radial reach, both from the block center. The
1 inch mast diameter comes from a [related 34 ft antenna](https://antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20Ground%20systems%20part-2.pdf#page=1).
A 40 mm cube replaces the [elevated base plate](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20ground%20systems%20part%201.pdf#page=3).
The assumed 100 mm drive starts 20 mm above the radial plane on the
upper face. The example runs in free space with bare PEC, excluding
soil, insulation, cable and choke.

The example reports complex radial-to-mast current ratios at the block
openings. Every current points outward. For four equal arms the ratio
is $-1/4-j2πf Q_{block}/(4I_{mast})$. Fourfold symmetry forces equal
division even when the block stores charge. The printed spread is the
largest deviation from the mean ratio. A second reading uses magnitudes
20 mm along the radials, divided by the mean current over the drive.

| Sides | Impedance, Ω | Mean radial / mast | Block charge, fC | Mean magnitude 20 mm out |
|---:|---:|---:|---:|---:|
| 4 | 20.969 − j14.401 | −0.249820 + j0.000150 | −784.97 + j221.30 | 0.249824 |
| 8 | 21.021 − j13.882 | −0.249827 + j0.000151 | −775.50 + j214.46 | 0.249828 |

At level 1 the spread stays below $3.1\times10^{-13}$ and radiation
agrees with accepted power within $3\times10^{-15}$ relative. Increasing
the side count changes impedance by 0.522 Ω. It changes both the
metal cross sections and the number of current coefficients. On the
four-sided mesh, raising integration order from 12 to 18 moves impedance
by just 0.000036 Ω. The remaining spatial error is unknown.

[Severns' Table 2](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2)
reports 0.235 to 0.271 A per ampere of base current at 48 inches above
ground. The [current transformers](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20ground%20systems%20part%201.pdf#page=5)
shared a common offset and could interact with cabling. The 20 mm cut
is illustrative. This tests current accounting and symmetry only.
