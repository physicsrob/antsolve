# From a routed wire to a differentiable solve

**Vary the mesh with the antenna held fixed. Vary the antenna with the mesh held fixed.** The first experiment checks numerical sensitivity. The second gives a local design derivative.

This proposal follows the [native Python brief](../../../docs/architecture-review.md#design-brief-for-a-native-python-api). The two Python snippets sketch a future API. The [reproduction below](#checks-with-todays-kernel) uses the existing package. The interpreter, solver and compatibility score stay unchanged.

## What will my tuner see?

Two 10 m arms end at separate insulators 15 m up. The feeder has two bare conductors 100 mm apart. Each goes 9 m straight up from the shack, then 3 m across and 4 m up to its own arm. That makes 14 m of line. All coordinates and radii are in metres. The wires are perfect conductors over homogeneous soil.

```python
import torch

def station(arm=10., guide_x=3.):
    def pair(x, z):
        return Point(x, -.05, z), Point(x, .05, z)

    a, b = pair(3., 2.)
    ga, gb = pair(guide_x, 11.)
    left, right = pair(0., 15.)
    wires = {
        "line_a": wire(a, ga, left, radius=.001),
        "line_b": wire(b, gb, right, radius=.001),
        "left": wire(left, Point(-arm, -.05, 15.), radius=.001),
        "right": wire(right, Point(arm, .05, 15.), radius=.001),
    }
    return wires, Voltage(minus=a, plus=b, peak_v=1.)

windows = [(7., 7.3, 13), (14., 14.35, 15), (28., 29.7, 35)]
hz = 1e6 * torch.cat([torch.linspace(*window, dtype=torch.float64) for window in windows])
soil = Soil(epsilon_r=13., conductivity_s_per_m=.005)
base = solve(*station(), ground=soil, frequency_hz=hz)
z_shack = base.impedance_ohm

az = torch.arange(0, 360, 5)
el = torch.arange(91)
pattern = base.gain(azimuth_deg=az[:, None], elevation_deg=el[None, :])
peak, i = pattern.max(dim=-1)
peak_dbi, takeoff_deg = 10 * peak.log10(), el[i]
```

`z_shack` is complex, one value per frequency at the lower terminals. Matching requires the tuner's limits. The pattern is linear power gain relative to accepted power, indexed by frequency, azimuth from +x toward +y, then elevation above the horizon. The three sample windows cover the 40, 20 and 10 metre bands. Each azimuth has its own strongest sampled elevation. The first maximum wins a tie. Retain the other lobes and check angular and frequency resolution near peaks and nulls.

Each `wire` follows its points in order. Reusing a point makes a joint. The guides bend the conductors without joining them. There is no upper crosspiece. Both conductors point toward the antenna, have independent unknowns and participate in the same field calculation as the arms. No prescribed balance, line impedance or ideal transmission line enters the solve.

## What the mesh must preserve

* **Give each shared point one position tensor.** Reject coincident distinct points and unintended contacts, including intersections between nodes. A tap needs an explicit shared point along both routes. Check before constructing a [Model](../../../antsolve/model.py), where equal endpoint coordinates can connect implicitly. Keep the deck reader's [historical rules](../../../antsolve/topology.py) intact.
* **Specify the voltage rise from a to b at the shack.** The two terminals locate the reference plane. For the first calculation approximate the source by a straight active span between them, with the feeder radius. Add no passive connection across it. Record its endpoints, radius, orientation, voltage profile and power convention. Terminal separation alone tells us little about the internal fields of a tuner or a physical gap.
* **Cut first at joints, bends and drive boundaries.** Use identical fractional cuts on corresponding runs of this translated pair. A first reproducible trial divides each ordinary straight run evenly at an initial maximum length of 0.25 m and keeps the drive whole. This is the finest trial below. Save the actual fractions so moving a guide stretches the pieces continuously. A pair can share cuts without sharing a current.
* **Map every numerical span back to a named wire, leg, direction and fractional interval.** Retain the shared point identities, drive weights, physical coordinates, environment, frequencies and solver settings. Record the parent mesh and changed intervals after subdivision. A diagnostic can then name the bend on `line_a` and report distances in metres across several meshes.

An ordinary NEC-2 source puts voltage $V_i$ on length $\Delta_i$, giving the [right-hand side](../../../antsolve/kernels/wire.py) $-V_i/\Delta_i$. For the single active span use its center current. A separate experiment can distribute the same voltage over the same extent with $V_i=w_i V$, weights proportional to length in the drive direction. Use $I=\sum_i w_i^* I_i$ so $\tfrac12\mathrm{Re}(VI^*)$ equals the sum of the source powers. Compute $Z=V/I$. Putting all the voltage on one shorter child changes the extent. Keep these variants distinct.

The [drive study](drive.md) measures signed power error as $100(P_\text{far}/P_\text{in}-1)$ on lossless free-space controls. At fourfold subdivision with fixed drive extent, changing from one driven span to four changes the straight dipole's signed power error from −10.19% to −0.004%. On the centered doublet the same change takes −0.63% to +4.76%. This changes the basis and equations in the driven region as well as the sampling. Neither result selects a universal source approximation.

## What changes during optimization

```python
p = torch.tensor([9.9, 2.9], dtype=torch.float64, requires_grad=True)
s = solve(*station(*p), ground=soil, frequency_hz=hz, mesh=base.mesh)
score = s.gain(azimuth_deg=60., elevation_deg=15.).mean()
gradient, = torch.autograd.grad(score, p)
```

Here the arms move together and the guide slides in x. The shack stays put. Line length is free to change. Python can impose bounds, hold a length fixed or vary the two arms separately. The example differentiates a fixed direction, since a winning lobe can switch discontinuously.

1. Reconstruct the points on each evaluation. Match the frozen mesh by wire names, point order and sharing, including terminal polarity. Map the cuts to uniform `Wire` spans, assign internal tags and resolve the drive afresh on each mesh. Use a wire-only `Model` and [Plan](../../../antsolve/kernels/wire.py) with explicit soil and ground settings. Keep the tensor coordinates live through `Plan.geometry(starts=…, ends=…, radii=…, frequency_hz=…)`. Only the initial discrete layout needs detached values. `Model.f` takes MHz.
2. Rebuild geometry, matrix and solve for the trial. Bind that geometry, actual drive, frequency, coefficients and mesh record to the solution. Project impedance and fields from that solution. Changing the viewing angles only needs another projection. Convert elevation to polar angle and pass flattened pairs to `Plan.field` in radians. Evaluate large sweeps in blocks. Shape checks alone [miss stale geometry](../../../docs/review-tensors.md#keep-currents-with-their-geometry).
3. Keep the mesh fixed through a gradient, its finite differences and line search. Check the [domain](../../../docs/gradients.md#fixed-topology-input-checks) eagerly. Reject invalid contacts or changed discrete choices. Watch for integration and approximation switches even within a fixed topology. Remesh between steps, recompute the incumbent and candidate on the same new mesh and recheck the slope before accepting an improvement. Exclude nonfinite or nonpositive accepted power from passive design rankings.

Limit the first version to ordinary voltage-driven wires. Existing programs still use `parse_program`, `execute` and, where supported, `wire_plan`. A hand-built model omits restart, network and file state. Leave those jobs to the interpreter.

## Five regression cases for the mapping

Replay the [fixtures](fixtures.py) at their original subdivisions before varying any cuts. The recorded source supports reproduce the numerical experiments. They supply no evidence about a manufactured feed gap.

| Fixture | Preserve | Counterexample to test |
| --- | --- | --- |
| Straight dipole | Centered 0.5/21 m drive along +z, reflected cuts on either side | A new center index must still select the same interval. |
| Bend | Last 25 mm of the +z leg ending at the elbow, followed by +x | Centering on the corner moves part of the drive onto the wrong leg. |
| Parallel wires | Separate 0.5 m wires along +x, axes 10 mm apart, centered drive on the lower wire only | Match cuts including the passive interval opposite the source. Driving the pair changes the problem. |
| Doublet | Centered vertical 14 m pair at 7.1 MHz in free space, 100 mm lower drive | An upper bridge shorts the line at the antenna. Forcing opposite currents hides asymmetry. |
| Yagi | Separate 0.52, 0.49 and 0.45 m elements, driven interval 0.49/21 m on the middle one | Keep reflection per element. Locking the passive centers belongs only to the local trial. |

Compare complex impedance, signed accepted power and both complex field components with the same origin, directions and voltage. Reverse one wire and remap its orientation. Reversing the numerical drive span also requires negating its voltage. Check agreement within numerical precision. [Reversing each of the 13 original wires](../../../tests/test_mesh_design.py) separately changed impedance by up to 7.8 µΩ in this kernel. On a grid with 10° polar and 15° azimuthal steps, the largest absolute difference in either complex far-field component scaled by distance was below 1.4 × 10⁻⁷ V.

## Checks with today's kernel

Run [route.py](route.py) in the checkout with PyTorch and NumPy installed.

```sh
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  .venv/bin/python -m compatibility.validation.mesh.route
```

The routed example uses NEC-2 reflection-coefficient ground (`GN 0`), a 1 V peak source, and 1° elevation sampling. The script moves both guides in x and independently rebuilds the perturbed models at ±0.2 and ±0.1 mm. Here are the 7.1 MHz results at azimuth 90°.

| Initial ordinary length | Shack Z, Ω | Peak dBi | Elevation | ∂R/∂x, Ω/m |
| --- | --- | ---: | ---: | ---: |
| 1 m | 316.80 − j1125.44 | 6.92 | 39° | −117.98 |
| 0.5 m | 366.17 − j1146.75 | 6.42 | 39° | −137.39 |
| 0.25 m | 408.52 − j1177.84 | 6.05 | 39° | −154.39 |

Each derivative agrees with its own central differences within 0.00021% relative. The slopes still differ by 31% between the first and last meshes. At 28.4 MHz on the last mesh, the 60° cut peaks at 8.75 dBi at 10° elevation. The 90° cut peaks at −13.76 dBi at 11°. These are sensitivity checks. Neither mesh convergence nor absolute station performance has been established.

**Test common mode separately.** In [doublet(10, 15)](../ladder.py) the odd feeder count puts samples exactly halfway along both 14 m conductors. Sum the two complex currents oriented toward the antenna. Half this sum is the common-mode component per conductor. The centered free-space sum has magnitude below 4 × 10⁻¹⁷ A. Displacing the shack +3 m in x at fixed line length gives −60.27 − j131.32 µA. Displacing it −3 m reverses the sign. A 180° rotation exchanges the arms and reverses the source. Require a nonzero displaced result as well as sign reversal. A forced zero would obey the sign test trivially.

## Where to use diagnostics

Keep law checks as observations of a solution, outside both the physical description and the gradient loop. Check the full-sphere integral on a lossless free-space copy. Use both field polarizations. In the station example power can enter the earth. Retain signed local balances, quadrature sensitivity, complex impedance and fields side by side. The [99.94% doublet balance](../log.md#local-power-balance-at-the-feeder-bends) hides opposing regional errors. A [circumferential field](thin-wire.md) can persist through repeated axial splits.

Leave automatic refinement, stopping tolerances and a default physical feed model open. The [equal-cost comparisons](evidence/comparisons.csv) give a reason to hold off. Splitting the top-ranked tangential-field group on the doublet made the power error worse than every other single choice. Retest candidate rules on withheld geometries and compare the drive against an independent physical reference before making those decisions.
