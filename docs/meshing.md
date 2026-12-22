# Select a mesh before tuning geometry

How much does the answer change when you move the cuts along a wire? `optimize_mesh` holds the physical antenna fixed and checks the measurements you ask for. It returns a reusable `Mesh` and a record of every comparison. Each call to `solve` uses the cuts you supply. Mesh selection is a separate, explicit step.

## Start with the measurements

Place a horizontal half-metre dipole in free space. The feed terminals stay the same distance apart when the arms change length. Check complex impedance at three frequencies and linear gain in two directions. Run the Python blocks in order with the installed package.

```python
from antsolve.design import Point, Voltage, mesh_for, optimize_mesh, wire

def dipole(length):
    a = Point(-0.25 / 21, 0, 0.50)
    b = Point( 0.25 / 21, 0, 0.50)
    wires = {
        "left": wire(Point(-length / 2, 0, 0.50), a, radius=0.001),
        "right": wire(b, Point(length / 2, 0, 0.50), radius=0.001),
    }
    return wires, Voltage(minus=a, plus=b)

wires, source = dipole(0.50)
seed = mesh_for(wires, source, max_length_m=0.06)
hz = (290e6, 300e6, 310e6)
looks = ((90, 15), (90, 30))
study = optimize_mesh(
    wires, source, mesh=seed, frequency_hz=hz, directions=looks,
    stability=0.05, max_segments=72,
)
print(study.met, study.stop, study.mesh.segment_count)
print(study.selected.impedance, study.selected.gain)
```

`antsolve.design.solve` and `optimize_mesh` both use Antsolve. Pass `solve=method.solve` to choose another solver. The initial mesh has four segments on each arm and one across the voltage source. All **nine segments** suffice for this target. The largest change is 0.0495% for impedance and 0.00088% for gain, both at 310 MHz. These are changes on the cuts tested. They cannot establish absolute accuracy.

* Each direction is an (azimuth, elevation) pair in degrees. You can also pass a real CPU tensor of shape `(N, 2)`. The study records fixed values. Omit `directions` to check impedance alone. Azimuth runs from +x toward +y. Elevation runs from −90° to 90° in free space and from 0° to 90° over ground.
* Each comparison uses `abs(b - a) / max(abs(a), abs(b))`, with zero for two zeros. A change in reactance counts even if impedance magnitude stays constant. Relative changes near a radiation null can be large.
* The study changes the ordinary wire counts alone, the drive count alone, then both. Checking each separately catches changes that cancel when both are varied. The drive always spans the same terminals and divides the same total voltage equally among its parts.
* A candidate passes when the largest change across every requested frequency, direction and comparison is at most `stability`. A pass measures sensitivity to those cuts only. It gives no bound on physical error.

## Keep the solver, ground and loads together

Now put a perfect conductor at z = 0 and add a 7.5 Ω resistor in series with the source. Pass `loads` separately from the solver. Each component uses the same two `Point` objects as its wire leg or voltage span. Both methods also accept `Soil`. Keep the conductors, including the voltage span, clear of the plane.

```python
from antsolve import NEC2, DefaultSolver
from antsolve.design import PerfectGround, SeriesLoad

ground = PerfectGround()

def loads_for(drive):
    return (SeriesLoad(drive.minus, drive.plus, resistance_ohm=7.5),)

def select(method):
    return optimize_mesh(
        wires, source, mesh=seed, frequency_hz=hz, directions=looks,
        solve=method.solve, loads=loads_for(source), ground=ground,
        stability=0.01, max_solves=7, max_segments=36,
    )

methods = (NEC2(), DefaultSolver())
studies = {method.name: select(method) for method in methods}
for name, result in studies.items():
    print(name, result.met, result.unresolved, result.selected.worst)
```

Expect a `StabilityWarning` for NEC-2. With seven solves available, NEC-2 returns 18 segments and leaves impedance and gain unresolved. Antsolve meets the 1% request in the first four solves and returns nine segments.

## Challenge the result on unused cuts

Try 20 segments per arm and three in the drive. Keep the physical layout, frequencies, solver and components unchanged. Compare impedance to the selected result. Also integrate radiated power on the new mesh and check energy conservation. Here the residual is radiated power plus resistor loss minus accepted power.

```python
import torch
from antsolve.design.diagnostics import mesh_change, power_balance

other = mesh_for(wires, source, counts={"left": (20,), "right": (20,)}, drive_parts=3)

def check(method, result):
    fresh = method.solve(
        wires, source, frequency_hz=hz, mesh=other,
        loads=loads_for(source), ground=ground,
    )
    delta = mesh_change(result.solution, fresh, azimuth_deg=90, elevation_deg=30)
    scale = torch.maximum(result.solution.impedance_ohm.abs(), fresh.impedance_ohm.abs())
    change = delta.delta_impedance_ohm.abs() / scale
    power = power_balance(fresh)
    residual = power.residual_w.abs() / power.accepted_w
    return change.max().item(), residual.max().item()

checks = {method.name: check(method, studies[method.name]) for method in methods}
for name, (change, residual) in checks.items():
    print(name, f"{change:.2%}", f"{residual:.5%}")
```

| Solver | Largest impedance change in study | Largest gain change in study | Impedance change on 43 segments | Power residual on 43 segments |
| --- | ---: | ---: | ---: | ---: |
| NEC-2 | 6.67% | 5.45% | 6.19% | 2.205% |
| Antsolve | 0.0403% | 0.00515% | 0.0598% | 0.00095% |

The independent 43-segment mesh changes the Antsolve impedance a little more than the original trials predicted, still well within 1%. Keep a fresh comparison for the final design. A small power residual alone cannot establish convergence. Use [`power_balance`](design.md#check-the-numerical-result-separately) in free space and over perfect ground. Over soil, `air_power` checks whether the upper hemisphere receives more power than the antenna has available. A full balance would also need the power entering the earth.

## Use the result deliberately

* By default the factors are 1, 2, 4, 8. Set `growth="increment"` for 1, 2, 3, 4 and so on. Each complete check costs three new calls after the seed. The last probe becomes the next candidate. The default budgets are 10 solves and 512 segments per mesh, including comparison meshes. A frequency sweep counts as one solve.
* Inspect `study.trials` for samples and numerical failures, and `study.checks` for the limiting comparisons. A trial's `factor` multiplies each initial ordinary count. Its `parts` is the actual drive count. In a `Change`, those fields identify the comparison mesh.
* Check `study.met` before using a mesh. The first passing candidate wins. At a budget limit the study warns and chooses the smallest worst change among complete checks, preferring the smaller mesh on ties. A failed probe invalidates its comparison. Without a complete comparison, the earliest usable trial is returned with `selected.worst` set to `None`. If all trials fail, the study raises `ArithmeticError`. Invalid input raises directly.
* Use `study.solution` for inspection. The search runs in PyTorch inference mode. For gradients, rebuild the antenna and its loads from live parameters and call the same solver with `mesh=study.mesh`. Hold the cuts fixed while tuning. Check again at the final geometry, as illustrated in the [loaded dipole example](../examples/tune_loaded_dipole.py). The [routed doublet](../examples/routed_doublet.py) demonstrates a two-conductor feed line.
