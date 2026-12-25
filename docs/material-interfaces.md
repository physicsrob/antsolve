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

These [surface calculations](assemblies.md) require Linux or macOS and
a C++17 compiler.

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
To check the calculation, import `box` from `antsolve.solvers.joint`.
Make both layers identical and compare with the homogeneous block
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

### How the finite interface enters the solution

Antsolve meshes both sides of the shared face with matching edges.
Where three media meet, the electric and magnetic fields each have a
single component along the common edge. Each region uses those values
with its own orientation, following [Ylä-Oijala, Taskinen and Sarvas,
section 4.1, Eq. 29](https://www.jpier.org/ac_api/download.php?id=0407131#page=17).
An air slit would introduce an extra region with its own fields.

The solver includes the internal currents in its memory estimate and
reuses the exterior response for repeated drives. Refine the boundaries
and increase integration order separately. A power balance that uses
the same surface work as the solve gives no independent check on heat.

## An infinite wall in contact with a liquid

For the [dipoles over liquid](accuracy.md#where-the-extra-detail-pays-off)
we model a 2 mm tank wall with assumed relative permittivity 3.7.
The upper face lies at z = 0 and the liquid begins at z = −2 mm.
Both examples omit the tank edges and feed hardware.

At **835 MHz**, the dipole axis sits 15 mm from the liquid.
Place it at z = 13 mm.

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
[feeder example](feeder-site.md#follow-the-power-into-the-ground)
explains both components. Ground power covers the whole stack.
Individual layer losses are unavailable.

At [2450 MHz](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/liquid/README.md),
a shorter dipole sits 10 mm from the liquid. Set its axis at **z = 8 mm**.

```python
from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import GroundLayer, LayeredGround, round_dipole

tank = LayeredGround(
    layers=(GroundLayer(thickness_m=0.002, epsilon_r=3.7),),
    substrate=Soil(epsilon_r=37.9, conductivity_s_per_m=1.85),
)
port = round_dipole(
    (-0.02575, 0, 0.008), (0.02575, 0, 0.008),
    radius=0.0018, span=0.002, m=0, arm=12, parts=2,
)
tx = DefaultSolver().solve_surfaces(port, frequency_hz=2450e6, ground=tank)
print(tx.impedance.item(), tx.power_split(order=12).ground.item())
```

Here `m=0` keeps the current uniform around the tube, matching the
[independent calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/liquid/tank.py).

**To isolate the effect of the wall**, repeat either example with
the same liquid and pass `ground=tank.substrate`. The liquid surface
now lies at z = 0. Raise both dipole endpoints by 2 mm to preserve
the distance to the liquid. That puts the axis at 10 mm for the
2450 MHz case and 15 mm for the 835 MHz case. Keep the cuts and
angular order fixed.
