# Stepped tubes and branched conductors

A telescoping element exposes a ring of metal where the diameter changes.
Current can flow radially across it and charge can accumulate there. To
resolve this path, give Antsolve the whole surface as one conductor.
This [surface calculation](assemblies.md) requires Linux or macOS
and a C++17 compiler.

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
the profile. Here 19 and 20 bracket the shoulder. Divide the incoming
minus outgoing current `current[19] - current[20]` by $j2πf$ for
charge in coulombs under the solver's $e^{jωt}$ convention.

## Choose the joint geometry

Choose `welded_tubes` for coplanar branches that meet along a seam,
or `tube_hub` for arms on the faces of a hollow cube. Both take a
center and outward directions paired with profiles. Each returns one
conductor with ports in arm order. Continue from the imports above.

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

To measure branch currents, solve `tee.ports` or `block.ports` in place
of `tube.ports` in the first example. For the tee, read
`tee.current(state.currents[0], arm=i)` for `i` from 0 through 2.
Sum the **outward** currents at chosen
cuts and divide by $-j2πf$ for the enclosed charge. Shared edges
conserve current exactly. The sum at cuts farther down the arms can
be nonzero.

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

These models use one current coefficient per shared edge.
Use bare, perfectly conducting metal.
Each arm has an open tip. The models omit internal overlaps, finite
wall thickness, solder fillets, contact resistance and feed hardware.
Geometry is fixed for derivatives. Refine profile panels, sides and
quadrature order separately. Branches require a multiple of four sides.

## Numerical checks

With Antsolve installed, run [the example](../examples/tube_junctions.py)
from the root of the source archive or checkout.

```sh
python examples/tube_junctions.py step --level 2 --around 12
python examples/tube_junctions.py pin --level 2 --around 12
python examples/tube_junctions.py tee
python examples/tube_junctions.py radials --around 4
python examples/tube_junctions.py radials
python examples/tube_junctions.py radials --around 4 --order 18
```

For the shoulder, start with `step` alone, then add `--level 2`,
then `--around 12` as in the first command. Level 2 doubles the panel
counts along the profile. Drive spans and physical radii stay fixed.
Integration order defaults to 12.

| Level | Sides | Step at 300 MHz, Ω | Shoulder charge, fC |
|---:|---:|---:|---:|
| 1 | 8 | 83.809 + j29.854 | −2.58 − j11.36 |
| 2 | 8 | 83.991 + j30.369 | −2.58 − j11.28 |
| 2 | 12 | 84.100 + j30.384 | −2.66 − j11.70 |

The [independent circular-shell calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/physics/tube/README.md)
with the shoulder 83.33 mm from the center gives 84.275 + j30.645 Ω
and −2.59 − j11.36 fC.
The impedance difference falls from 1.02% to 0.35%. The last charge
differs by about 3%, more than the first estimate.

The `pin` case uses [Brown and Woodward's A = 100°, D = 20.6°](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/expanded/metal.md#hold-the-diameter-at-206-degrees).
The script mirrors the open pipe and pin through an infinite conducting
plane and halves the impedance. The measurement used a finite screen.
The model omits the coaxial aperture.

The script’s `tee` adds ports to both side arms of the welded tee
above. It swaps a drive and a shorted probe at 600 MHz. The matrix
is symmetric by construction, so agreement alone gives limited
evidence of accuracy.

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

[Severns' Table 2](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2)
reports 0.235 to 0.271 A per ampere of base current at 48 inches above
ground. The [current transformers](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20ground%20systems%20part%201.pdf#page=5)
shared a common offset and could interact with cabling. The 20 mm cut
is illustrative. This tests current accounting and symmetry only.
