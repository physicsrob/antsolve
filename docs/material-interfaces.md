# Materials in contact

A plastic enclosure may have a ceramic insert flush with its wall. A
dipole may sit just above a tank whose bottom touches the liquid. Both
geometries have an interface between two dielectrics. They differ in
whether the fields can go around the edges of the interface.

| Physical object | Model | What the solver resolves |
|---|---|---|
| Finite block made of adjoining slabs | `LayeredBox` | Fields around every edge and interaction across each internal face |
| Stack extending to the horizon | `LayeredGround` | Reflection and transmission at each angle, including evanescent fields |
| Two separate objects in air | `solids=(a, b)` | Scattering between both complete surfaces, with a real air gap |

## A finite block beside a dipole

The dipole lies along z at x = 0. The block spans x = 40 to 120 mm.
The material nearer the antenna occupies x = 40 to 80 mm. Change the
two permittivities independently without remeshing.

```python
from antsolve import DefaultSolver
from antsolve.solvers.joint import LayeredBox, round_dipole

antenna = round_dipole((0, 0, -0.22), (0, 0, 0.22),
                       radius=0.001, span=0.005, m=0, arm=7, parts=1)
panel = LayeredBox(center=(0.08, 0, 0), size=(0.08, 0.04, 0.04),
                   divisions=(4, 2, 2), axis=0, interfaces=(0.08,))
system = DefaultSolver().prepare_surfaces(antenna, frequency_hz=300e6, solid=panel,
                                   order=8, mutual_order=7)
for materials in ((2, 6), (6, 2)):
    state = system.solve(epsilon_r=materials)
    print(materials, state.impedance.item())
```

The two impedances are about 56.586 − j62.821 Ω and 56.555 − j62.823 Ω.
To check the calculation, make both layers identical and compare with
`box(panel.center, panel.size, panel.divisions)` at the same permittivity.
At εᵣ = 4 the artificial seam changes the impedance by 0.0041, 0.00033
and 0.00012 Ω on grids of 2 × 1 × 1, 4 × 2 × 2 and 6 × 3 × 3 respectively.
These are numerical controls on this small example. Check the change in
the observable you want to predict as you refine your own model.

* `axis=0, 1, 2` selects x, y, z. Give strictly increasing **coordinates**
  for the interfaces in metres, before applying any translation. An
  interface inserts a mesh cut where necessary.
* Give one permittivity per slab in increasing coordinate order. For
  several solids, concatenate their values in solid order. For example,
  `solids=(panel, cube)` takes `epsilon_r=(2, 6, 3)` when the second
  object is a homogeneous cube of relative permittivity 3.
* Use one displacement per solid. Moving the panel moves its interfaces
  too. Differentiate rigid translation and the real and imaginary parts
  of each permittivity on the fixed mesh. A passive dielectric has
  positive real part and nonpositive imaginary part under $e^{j\omega t}$.
* `absorbed_powers()` returns a total for the block. The exterior fields
  determine that total. There is no layer-resolved calorimetry or
  interior field sampler. For a lossless block compare radiation with
  accepted power directly, without folding the residual into heat.
  For a weakly lossy block, rerun the same mesh with the imaginary
  parts set to zero. If that residual is comparable to the heat of
  interest, refine the mesh and repeat both cases. Changing the loss
  changes the field, so keep the two results separate.
* Model a single rectangular stack of isotropic nonmagnetic materials.
  Embedded conductors, arbitrary interlocking solids, films that end
  partway across a face and a layer joined to an infinite ground
  require other geometries. Leave air between separately supplied bodies.

## An infinite wall in contact with a liquid

Here the upper face of a 2 mm slab is z = 0. A horizontal dipole whose axis
is 15 mm from the liquid has its axis at z = 13 mm.

```python
from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import GroundLayer, LayeredGround, round_dipole

tank = LayeredGround((GroundLayer(0.002, 3.7),), Soil(40.8, 0.94))
dipole = round_dipole((-0.0805, 0, 0.013), (0.0805, 0, 0.013),
                      radius=0.0018, span=0.002, arm=12, parts=2, m=2)
state = DefaultSolver().solve_surfaces(dipole, frequency_hz=835e6, ground=tank,
                                 order=10, ground_order=9)
print(state.impedance.item(), state.power_split(order=12))
```

Give slabs from top to bottom. The last medium is semi-infinite. Relative
permittivity must stay constant or increase with depth. A high-index
guiding slab can support additional modes outside this treatment. Use
nonnegative conductivity in S/m. Keep sources and observation points
above the top. `power_split()` gives upward radiation and downward power
in propagating and evanescent components across the top surface. The
[ground guide](feeder-site.md) describes its interpretation.

## How the finite interface enters the solution

Antsolve triangulates each material region with matching edges on both
sides of each contact. Equivalent electric and magnetic surface currents
represent tangential fields. At the line where three media meet, the
longitudinal field on the common edge has one value for each field.
Every touching region uses those two quantities with its local orientation.
An artificial air slit would instead add a spurious region with its own
fields. The construction follows the junction conditions of
[Ylä-Oijala, Taskinen and Sarvas, section 4.1, Eq. 29](https://www.jpier.org/ac_api/download.php?id=0407131#page=17).

Each closed region contributes a tested field equation. Antsolve adds these
contributions in common edge coordinates. Let $e$ collect currents on the
exterior and $i$ collect those confined to internal faces. External
antennas excite only the exterior equations. The reduced matrix seen by
the antenna is

$$A_{ee} - A_{ei} A_{ii}^{-1} A_{ie}.$$

Antsolve solves with $A_{ii}$ and keeps the reduced exterior response for
repeated drives. It includes the internal currents in its memory estimate.
As with a homogeneous object, refine the boundaries, increase integration
order and check both energy and reciprocity. When dielectric loss is
present, a power balance using the same surface work as the solve cannot
on its own verify the predicted loss.
