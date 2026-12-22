# Wire API and mesh selection review

**Keep mesh selection separate from geometry optimization.** The review recommended keeping automatic refinement out of `solve`. The installed backend offers [mesh selection](meshing.md) as an explicit study with visible limits. The [research](../experiments/meshing/README.md) explains the caution. At a 2% request, one search rule passed all eight layouts. Extra checks with different cut placements and counts exposed larger changes on every one of them.

For a runnable example, see the [routed doublet](design.md). To follow the evidence, start with [the stopping rules](#when-does-a-small-change-mislead).

## What belongs in the backend?

| Boundary | What it owns | What can be reused |
| --- | --- | --- |
| [Physical layout](../antsolve/design/physical.py) | Named round wires, shared points, one voltage rise between distinct terminals | Python functions that construct new points from dimensions |
| [Mesh](../antsolve/design/mesh.py) | Oriented routes, joint relationships, counts on each leg and a separate count on the drive | The same fractional cuts on compatible geometry |
| [Solution](../antsolve/design/solver.py) | One validated geometry, drive, medium, frequency grid, mesh and current expansion | Additional field projections, port measurements and derivatives |
| [Diagnostics](../antsolve/design/diagnostics.py) | Signed changes between comparable solves, free-space power integrals and local surface measurements | The measurements at the sampled conditions |
| [Mesh study](../antsolve/design/selection.py) | What to compare, which change matters, budget, stopping rule, warning and fallback | A selected mesh for a fresh solve |

The [deck interpreter](backend.md) keeps its own geometry, source and output rules. The two entry points share the PyTorch wire kernels. A native doublet needs just two conductors down to the shack, each joined to its arm. A shared coordinate can move both conductors. A shared `Point` joins them electrically. This leaves the solver free to find a common-mode current. The separation between the shack terminals belongs to the physical input. Dividing the driven span changes how the historical calculation represents that voltage.

### Three decisions that affect users

1. **Make subdivision explicit.** `mesh.subdivide(wire_factor=2)` doubles each passive count. `mesh.subdivide(drive_factor=2)` splits each piece of the drive. Supply both to do both. Each returns a fresh mesh with the original joints and orientation. Inspect `segment_count` before paying for another solve. A finer mesh can give a worse result.
2. **Keep evidence with the comparison.** `mesh_change` requires the same named, oriented physical legs, drive, medium and frequencies. It records both meshes and the sampled frequencies and directions. It gives the second result minus the first in complex ohms, peak amperes, average watts, both complex rE components in volts and linear gain. Nonpositive accepted power at any frequency leaves gain unavailable for the comparison. The other deltas remain usable. Compare individual frequencies separately if needed.
3. **Handle a rejected mesh locally.** A [thin-wire example](../tests/test_meshing_client.py) has a tip 0.4 mm from a separate wire. At two segments a midpoint falls inside the 0.5 mm node tolerance. At four the tolerance is 0.25 mm. `solve` raises `MeshContactError`, a `ValueError`, on the rejected cuts. The research client records the failure. With four calls it warns and returns the usable seed with no completed comparison. With ten it can test the fourfold mesh against the eightfold mesh. An actual intersection still fails immediately.

### How a solve preserves the design

Each solve reads every joint once. It uses the live tensors for the kernel and copies their scalar values for validation, initial cuts and the physical snapshot. This removes two assumptions from dev8. The coordinates need no direct NumPy view into a PyTorch transform, and the caller's wire paths can be recovered without assuming a particular order of numerical spans.

On the [three-band doublet](../experiments/meshing/README.md#try-it-on-the-line-to-the-shack), the count of physical contact checks fell from two to one for automatic initial cuts and stayed at one with an explicit mesh. After building the seed, the ten-call search went from 19 checks to 10. Both builds returned 236 segments and the same impedances, with a worst change of 3.49% against a 1% request. These counts measure repeated validation work. Both runs still require ten batched solves.

The mesh checks names, joint incidence and terminal order. Preserve the point order of each route when rebuilding the geometry. Reversing a disconnected parasitic element can preserve its joint numbering while reversing the meaning of positive current. Coordinates alone cannot tell the solver whether the caller intended that change.

## Derivatives that mean what the caller asked for

* [Transform tests](../tests/test_design_transforms.py) compare `torch.func.grad`, `jacrev`, `jacfwd` and `jvp` with ordinary autograd and central differences. They cover dipole resistance as a function of length and radius, and three-band doublet gain as a function of arm length and guide position over soil. They exercise fixed cuts. They give no guarantee about batching different layouts or differentiating a discrete choice.
* [Radius tests](../tests/test_design_physical.py) cover a silent ambiguity. With two equal 1 mm radii, varying only the lower arm of a 0.5 m dipole previously gave either −6,564 or +10,582 Ω/m for the forward derivative of resistance, depending on wire order. Both orders gave the same impedance. The missing choice was whether the drive radius changed with that arm. Specify `Voltage(..., radius=r)` to follow it or a constant to hold it fixed. Sharing one radius tensor across both arms also resolves the choice. The solver now checks the original radius inputs for ambiguity, including forward-mode tangents.
* Use the mesh returned by a study in a fresh differentiable solve on the live geometry. The study itself runs in inference mode. Check finalists on common meshes and repeat comparisons after material changes to the geometry, drive, sweep or directions. A correct local derivative can still [change with the cuts](../compatibility/validation/mesh/design.md).

## When does a small change mislead?

We replayed the [second study](../experiments/meshing/confirmation.md) at five targets using its stored complex impedances and linear gains. The eight layouts cover the starting and selected geometries of a dipole, a Yagi and a doublet over soil, plus the two doublets in free space. Each comparison uses all the requested frequencies and one look direction per layout. The score is the largest `abs(b - a) / max(abs(a), abs(b))` over both measurements and every requested sample, with zero for two zeros.

The search checks finer passive cuts, a finer drive and both together. Increment tries successive multiples of the initial counts up to 5×. Doubling reaches 8×. A local pass requires all three comparisons to meet the target. For each returned mesh, including warned fallbacks, we then tested different cut placements and counts from a [separate reconstruction](../experiments/meshing/confirm.py) of the same antenna. Both paths share the NEC-2 calculation.

| Target | Increment passed locally | Increment returns passing extra checks | Doubling passed locally | Doubling returns passing extra checks |
| --- | ---: | ---: | ---: | ---: |
| 1% | 0/8 | 0/8 | 0/8 | 0/8 |
| 2% | 8/8 | 0/8 | 0/8 | 0/8 |
| 3% | 8/8 | 1/8 | 2/8 | 5/8 |
| 4% | 8/8 | 6/8 | 7/8 | 8/8 |
| 5% | 8/8 | 8/8 | 8/8 | 8/8 |

**A concrete failure occurred on the simple dipole.** At 299.792458 MHz, increment stopped at three times the initial counts after observing a worst change of 1.82% in impedance. Moving one passive boundary beside each terminal halved the adjacent segment lengths without adding any segments. Impedance changed by 3.33%. The terminal positions and total voltage stayed fixed.

You can see the problem even with uniform cuts. With three parts on the drive, compare 24 segments per arm to 32, then compare 24 to 37. The first comparison gives the 1.82% result. The second gives 2.62%. The [live dipole test](../tests/test_meshing_client.py) uses the public interface to reproduce both. Run `python -m unittest tests.test_meshing_client.MeshClientTests.test_dipole_pass_is_local_to_the_tested_counts` in the checkout.

The same move beside the drive exceeded 2% on both dipoles and both Yagis. On the four doublets, the larger of the two changes at the shack and at the arms ranged from 1.67% to 1.71%. Changing the ordinary counts to `floor(1.5n) + 1` with the drive unchanged exposed 2.08% to 2.66% changes. This [comparison](../experiments/meshing/evidence/placements.csv) gives a reason to test both local placement and overall count.

Doubling was conservative. Every local pass survived the extra checks. At 3%, three of its six warned fallbacks also passed the extra checks, giving five passes there. Doubling used up to 472 segments, versus 295 for increment. Fewer calls can still require substantially more memory.

The 1% and 5% targets were chosen before the follow-up. The intermediate targets are exploratory. The [80 rows](../experiments/meshing/evidence/thresholds.csv) reuse existing results, with no new antenna or independent qualification. [Replay the table](../experiments/meshing/thresholds.py) with `python -I -S experiments/meshing/thresholds.py "$out"` with an existing empty output directory. The script reads the two frozen CSVs from the checkout. The [tests](../tests/test_meshing_thresholds.py) recompute each choice and its limiting sample from the raw observations.

### What remains open

* Keep the target, budget and growth rule with the caller. On exhaustion, report the unresolved measurements and the best completed comparison. If none completed, return a usable solve with a warning and no assessed changes. If every solve failed, raise an error. Evidence belongs to the specific run.
* A public mesh currently divides each straight leg uniformly. If local moves become part of the package, store their fractions on the mesh so callers can move a cut without describing a fictitious bend or joint on the antenna.
* Before enabling a selector automatically, freeze one policy and a cost limit. Check it on a small, distinct set of standard wire layouts with withheld boundary moves and frequencies or directions chosen in advance. Count false reassurance and unnecessary warnings separately. Give special attention to near-null gain where relative change alone can dominate a decision.
* Keep conservation independent. In the [first study](../experiments/meshing/README.md#what-the-power-check-caught), a free-space doublet had at most 4.03% impedance change across additional meshes while integrated power exceeded accepted power by 12.83% at 28.4 MHz. Energy entering soil requires its own accounting. The [physics log](../compatibility/validation/log.md#ladder-line-on-a-doublet) tracks these questions separately from compatibility.
