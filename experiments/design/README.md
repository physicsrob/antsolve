# Designing an antenna in Python

The [installed wire API](../../docs/design.md) takes named physical wires and one voltage source. These example layouts, optimization runs and historical comparisons live in the checkout. The original experiment imports re-export `antsolve.design` so the archived scripts exercise the same double-precision CPU PyTorch implementation.

**[Three searches](results.md) found improvements that survived all four comparison meshes.** Some small steps reversed. Recheck a proposed design on the same mesh as its starting point, then repeat on other meshes. The [energy checks](balance.md) show why a better score alone is insufficient.

## Rear rejection on a 14-element Yagi

The [70 cm design](../../docs/yagi.md) has 14 independent lengths and 12 adjustable positions. The [search timings](../../benchmarks/results/yagi_default.json) compare L-BFGS and COBYQA at the same three frequencies. Run [the benchmark](../../benchmarks/yagi_search.py) with SciPy installed.

The [additional checks](yagi_checks.py) use the rounded free-field decks and the [local NEC2DX build](../../compatibility/fortran/README.md). They reproduce the [cutting and drilling study](../../docs/yagi.md#cutting-and-drilling-errors). To compare against the [recorded pairs](evidence/yagi-default.csv), run from the repository root.

```sh
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python -m experiments.design.yagi_checks --build .build/reference --workers 3 > yagi-default.csv
diff -u experiments/design/evidence/yagi-default.csv yagi-default.csv
```

The first eight rows vary mesh or solver, holding dimensions fixed. Subsequent rows keep 23 segments per element and give both antennas the same errors in length and position. Subtract `dk7zb_min_rejection_db` from `default_min_rejection_db` within each row. The median of those differences gives the reported advantage for each error range. The [41-frequency check](../../tests/readme_reference.py) separately compares both complete reports.

The [original mesh and error study](evidence/yagi_checks.csv) used the NEC-2 optimized cut list and an earlier integrated solver. The [construction study](yagi-builds.md) goes from the 26 physical SWR gradients to two tighter cuts and a second optimization with errors. It checks fresh builds in Fortran, including paired repeats on two other meshes.

## What will the tuner see?

The [station](antennas.py) has two 10 m arms 15 m above ground. Two bare wires 100 mm apart go up from the shack to a guide, then diagonally to separate joints on the arms. Moving both guides together changes the line length. The drive stays at the shack.

```python
import torch
from antsolve.design import Soil, solve
from experiments.design.antennas import doublet
from experiments.design.station import frequencies_hz

wires, drive = doublet(arm=10.0, guide_x=3.0)
soil = Soil(epsilon_r=13, conductivity_s_per_m=0.005)
station = solve(wires, drive, ground=soil, frequency_hz=frequencies_hz(), max_length_m=0.25)
z_shack = station.impedance_ohm

azimuth = torch.tensor([60, 90])
elevation = torch.arange(91)
pattern = station.gain(azimuth_deg=azimuth[:, None], elevation_deg=elevation)
peak, i = pattern.max(dim=-1)
peak_dbi, takeoff_deg = 10 * peak.log10(), elevation[i]
```

Run `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python -m experiments.design.station` from the checkout for the [same sweep](station.py) as CSV. There are 63 frequencies and two elevation cuts each. The output includes linear gain at 60° azimuth and 15° elevation, the peak of each cut in dBi and the elevation of each peak. Sampling is in 1° steps, with the lower elevation winning a tie. At 7.1 MHz this mesh predicts 408.52 − j1177.84 Ω at the shack and a 90° cut peak of 6.05 dBi at 39°. See the [sensitivity to mesh and routing](results.md#what-the-band-sweep-adds) before using either figure. A claim about matching needs tuner limits.

## How the station is connected

The two feeder wires participate in the same solve as the arms. They may carry common mode. The code below is equivalent to the starting layout returned by `doublet()`. Coordinates and radii are in metres.

```python
from antsolve.design import Point, Voltage, wire

a, b = Point(3, -0.05, 2), Point(3, 0.05, 2)
ga, gb = Point(3, -0.05, 11), Point(3, 0.05, 11)
left, right = Point(0, -0.05, 15), Point(0, 0.05, 15)
wires = {
    "line_a": wire(a, ga, left, radius=0.001),
    "line_b": wire(b, gb, right, radius=0.001),
    "left": wire(left, Point(-10, -0.05, 15), radius=0.001),
    "right": wire(right, Point(10, 0.05, 15), radius=0.001),
}
drive = Voltage(minus=a, plus=b, peak_v=1.0)
```

* Reuse the same `Point` to join conductors. Include a point at every bend or tap. Coincident independent endpoints, unmarked crossings, buried tips and unintended surface contacts are errors. The solver checks straight leg pairs and cylindrical ground clearance. It does not model the shape of a physical joint.
* `Voltage` supplies a peak phasor along the straight active span from minus to plus. Its radius defaults to a shared adjoining radius. Specify `radius=` for mixed or independently trainable radii. The source occupies the full span. There is no extra passive bridge.
* Wires are unloaded perfect conductors. Use `ground=None` for free space or `Soil` for the existing NEC-2 GN 0 reflection-coefficient model with wires above the plane. Deck execution still owns networks, restarts, surfaces and historical output.
* `solve` accepts a scalar or vector in Hz. Impedance and signed time-average accepted power follow that shape. Both complex components of `far_field` are distance times electric field in volts, in θ and φ order. The solver appends the broadcast angle shape after the frequency shape. Azimuth runs from +x toward +y and elevation is above the horizon. `gain` returns linear power gain relative to accepted power. Nonpositive power remains inspectable and prevents a gain ranking.

## Differentiate a physical move

Build a mesh once and reconstruct the physical points at each evaluation. Here a guide and both arm tips move. The three-frequency mean is in linear units. The search uses this direction even when the largest lobe points elsewhere.

```python
import torch
from antsolve.design import Soil, mesh_for, solve
from experiments.design.antennas import doublet

mesh = mesh_for(*doublet(), max_length_m=1.0)
x = torch.tensor([10.0, 3.0], dtype=torch.float64, requires_grad=True)
trial = solve(*doublet(arm=x[0], guide_x=x[1]), mesh=mesh,
              frequency_hz=[7.1e6, 14.2e6, 28.4e6], ground=Soil(13, 0.005))
score = trial.gain(azimuth_deg=60, elevation_deg=15).mean()
gradient, = torch.autograd.grad(score, x)
```

The two derivatives here are about +0.187 and −0.0312 per metre. [The search](search.py) uses PyTorch Adam with bounds supplied in [problems.py](problems.py). The gradient is local to the current geometry, numerical cuts and active kernel branches. A [one-wavelength switch](switch.md) affected finite differences even with a fixed mesh.

## What stays fixed

The [architecture review](../../docs/architecture-review.md#separating-mesh-optimization-from-antenna-design) separates initial meshing, the [mesh study](../meshing/README.md) and geometry optimization. The package supports initial cuts, fixed-mesh solves and [manual stability checks](diagnostics.md#what-a-mesh-study-can-establish).

* A [mesh](../../antsolve/design/mesh.py) records named, ordered wire legs, shared joints, the drive orientation relative to those legs, and uniform fractional cuts. `mesh.segments` maps numerical segments to names, zero-based legs and intervals. The final route (`wire=None`) is the voltage span. A new geometry stretches these intervals. Reversing an entire layout can preserve all joint numbers and still reverse the field phase. Keep physical orientation explicit.
* `max_length_m` sets the **initial** limit on ordinary legs. For aligned pairs, explicit `counts` takes a tuple per named wire, one positive integer per leg. The default drive has one part. With `drive_parts=k`, each part gets V/k across the same total extent. Averaging the child center currents gives the port current conjugate to the total voltage. [Power balance can change greatly](balance.md) between these choices.
* **Reuse `solution.mesh` for spot checks.** Without a mesh or length, a single call starts at 1/40 of the shortest wavelength in that call. Adding a higher frequency can change an earlier impedance. That convenience default gives no convergence guarantee. A gradient through a solve treats the discrete cuts as fixed.
* A [solution](../../antsolve/design/solver.py) binds each projection to the geometry, drive, frequency and currents of that solve. Mutating the original dimensions cannot retune it. Rebuild and solve again after a move. [Optional diagnostics](diagnostics.md) measure free-space power, fields on a passive wire surface and changes between meshes. They never adjust the mesh or objective.

## Reproduce the study

Use the repository root with NumPy and CPU PyTorch installed. The archived run used Python 3.12.3, NumPy 2.5.5 and PyTorch 2.13.0+cpu. The [protocol](protocol.md) was committed before optimization, and the [training paths](evidence/training.csv) were committed before comparisons. The direct rebuild checks their SHA-256. Replays read the committed paths so numerical drift in another installation cannot silently change the experiment.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py=.venv/bin/python
"$py" -m unittest discover -s tests -t . -p 'test_design*.py'
out=$(mktemp -d)
"$py" -m experiments.design.search      > "$out/training.csv"
"$py" -m experiments.design.rebuild     > "$out/transfer.csv"
"$py" -m experiments.design.derivatives > "$out/derivatives.csv"
"$py" -m experiments.design.band_check  > "$out/station.csv"
"$py" -m experiments.design.balance     > "$out/balance.csv"
"$py" -m experiments.design.switch      > "$out/switch.csv"
"$py" -m experiments.design.results     > "$out/summary.csv"
"$py" -m experiments.design.results --bands > "$out/bands.csv"
for f in "$out"/*.csv
do
    cmp "$f" "experiments/design/evidence/$(basename "$f")" || exit 1
done
```

Byte comparisons check reproduction in this environment. Portability across numerical builds is a separate question. The two `results` commands summarize the checked-in measurements. The [historical replay](native.md) additionally requires both pinned Fortran builds. See the [review and fixes](review.md) for the failure cases used to test the original prototype.
